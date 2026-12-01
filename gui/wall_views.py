# SPDX-License-Identifier: GPL-3.0-or-later
"""Patch-specific measurements on the written mesh for the GUI.

Both views return the standard viewer geometry. Scalar arrays are encoded as
Float32 and one polygon value is carried to every triangle it produces.
The response supplies each scalar's missing value separately from its range.

The fidelity map shows the maximum sampled unsigned distance to the matching
input tessellation, including wall vertices. The signed area difference is
mesh area minus reference area. The independent CAD wire uses Float32
positions and Uint32 segment indices.

The layer map uses the wall-normal audit and the kept-pass log. Signed error
is 100*(achieved/target - 1). Comparisons use the current saved meshDict;
native mesh metadata records original source patch names, not layer settings.
The summary flags when the meshDict was written after the mesh. A missing or
older log leaves untagged stacks unresolved.
"""
import base64
from pathlib import Path
import re

import numpy as np

from boundary_audit import (
    SAMPLES, TILT, Locator, edge_groups, indexed_polydata, load_surface, patch_mapping,
    patch_polydata, statistics, triangulate_polygons, vector_dot,
)
import layer_stack_audit as stack
from layer_report import Mesh, foamdict, polygon_geometry, read_patches
from layer_plan import mesher_scope, request, request_for
from surface_fidelity import read_faces_flat, read_list


_REFERENCE_TYPES = {'.fms', '.stl', '.obj', '.vtk'}
_PATCH_STATUS = ('not-requested', 'unsupported-patch', 'unsupported-mesher', 'mixed-request',
                 'unresolved-request')
_STATUS_IDS = {status: i for i, status in enumerate(stack.STATUS + _PATCH_STATUS)}
_MISSING_SIGNED = float(-np.finfo(np.float32).max)


def _patch_geometry(case, name):
    directory = case / 'constant/polyMesh'
    patches = read_patches(directory / 'boundary')
    patch = next((p for p in patches if p['name'] == name and p['n']), None)
    if patch is None:
        raise ValueError(f'no nonempty mesh patch named {name}')
    return directory, patches, patch


def _mesh_arrays(directory):
    points = read_list(directory / 'points', 'points')
    offsets, labels = read_faces_flat(directory / 'faces')
    return points, offsets, labels


def _encode(array, dtype):
    return base64.b64encode(np.ascontiguousarray(array, dtype=dtype).tobytes()).decode()


def _poly_payload(payload, polydata, fields):
    """Keep unknown measurements out of the viewer's data ranges."""
    values, missing, ranges = {}, {}, {}
    for name, (raw, sentinel) in fields.items():
        raw = np.asarray(raw, dtype=float)
        valid = np.isfinite(raw) & (np.abs(raw) < np.finfo(np.float32).max)
        values[name] = np.where(valid, raw, sentinel)
        if np.any(valid):
            ranges[name] = [float(raw[valid].min()), float(raw[valid].max())]
        missing[name] = sentinel
    geometry = payload(polydata, values)
    geometry['missingScalars'] = missing
    geometry['scalarRange'] = ranges
    return geometry


def _reference_path(case, settings):
    filename = str(settings.get('surfaceFile') or '').strip('"')
    return case / filename if filename else None


def _boundary_mapping(regions, patches, settings):
    return patch_mapping(regions, [(p['name'], p['start'], p['n']) for p in patches], settings, {})[0]


def _fms_edges(path):
    if path.suffix.lower() != '.fms':
        return np.empty((0, 2), dtype=int)
    # The first top-level list of integer pairs (after the patch names, XYZ
    # triples and indexed triangles) is the optional FMS feature-edge list.
    match = re.search(rb'\)\s*\d+\s*\(\s*((?:\(\s*\d+\s+\d+\s*\)\s*)*)\)', path.read_bytes())
    pairs = re.findall(rb'\(\s*(\d+)\s+(\d+)\s*\)', match[1]) if match else []
    return np.asarray(pairs, dtype=int).reshape(-1, 2)


def _reference_wire(path, points, triangles, regions):
    edges, faces, _, starts, counts = edge_groups(triangles)
    normals = np.cross(points[triangles[:, 1]] - points[triangles[:, 0]],
                       points[triangles[:, 2]] - points[triangles[:, 0]])
    lengths = np.linalg.norm(normals, axis=1)
    normals /= np.where(lengths > 0, lengths, 1)[:, None]
    manifold = counts == 2
    i, j = faces[starts[manifold]], faces[starts[manifold] + 1]
    wire = ~manifold
    wire[manifold] = (regions[i] != regions[j]) | (np.abs(vector_dot(normals[i], normals[j])) < TILT)

    declared = _fms_edges(path)
    if len(declared):
        declared.sort(axis=1)
        size = len(points)
        wire |= np.isin(edges[:, 0] * size + edges[:, 1], declared[:, 0] * size + declared[:, 1])
    selected = edges[wire]
    ids, local = np.unique(selected.ravel(), return_inverse=True)
    return {'positions': _encode(points[ids], '<f4'), 'edges': _encode(local, '<u4'),
            'nEdges': len(selected)}


def _distance_samples(points, triangles, face_ids, locator, start, count, areas):
    ids, local = np.unique(triangles.ravel(), return_inverse=True)
    vertex_distance, _, _ = locator.closest(points[ids])
    coords = points[triangles]
    queries = np.einsum('ij,tjk->tik', SAMPLES, coords).reshape(-1, 3)
    interior_distance, _, _ = locator.closest(queries)
    samples = interior_distance.reshape(-1, len(SAMPLES))
    peaks = np.maximum(samples.max(axis=1), vertex_distance[local].reshape(-1, 3).max(axis=1))
    per_face = np.full(count, -np.inf)
    np.maximum.at(per_face, face_ids - start, peaks)
    return per_face, {
        'distance': statistics(interior_distance, queries, np.repeat(face_ids, len(SAMPLES)),
                               np.repeat(areas / len(SAMPLES), len(SAMPLES))),
        'vertexDistance': statistics(vertex_distance, points[ids], ids),
        'maxDistance': float(peaks.max()),
    }


def _reference(case, name, patches, summary):
    settings = foamdict.load(case / 'system/meshDict')
    path = _reference_path(case, settings)
    if path is None or not path.is_file():
        summary['status'] = 'missing-reference'
        return None
    if path.suffix.lower() not in _REFERENCE_TYPES:
        summary['status'] = 'unsupported-reference'
        return None
    try:
        names, points, triangles, regions = load_surface(path)
        if triangles.min() < 0 or triangles.max() >= len(points):
            raise ValueError('reference triangle point index is out of bounds')
    except (OSError, ValueError, IndexError, AttributeError, TypeError) as exc:
        summary.update(status='invalid-reference', detail=str(exc))
        return None
    try:
        mapping = _boundary_mapping(names, patches, settings)
    except (ValueError, re.error) as exc:
        summary.update(status='ambiguous-mapping', detail=str(exc))
        return None
    ids = [i for i, region in enumerate(names) if mapping[region] == name]
    summary['sourceRegions'] = sorted({names[i] for i in ids})
    if not ids:
        summary['status'] = 'unmapped'
        return None
    selected = np.isin(regions, ids)
    triangles, regions = triangles[selected], regions[selected]
    xyz = points[triangles]
    areas = np.linalg.norm(np.cross(xyz[:, 1] - xyz[:, 0], xyz[:, 2] - xyz[:, 0]), axis=1) / 2
    summary['referenceArea'] = float(areas.sum())
    if not summary['referenceArea'] > 0:
        summary['status'] = 'degenerate-reference'
        return None
    return path, points, triangles[areas > 0], regions[areas > 0]


def fidelity(case, name, payload, from_input=False):
    """Compare a written patch only against its declared input-surface regions."""
    case = Path(case)
    directory, patches, patch = _patch_geometry(case, name)
    points, offsets, labels = _mesh_arrays(directory)
    start, count = patch['start'], patch['n']
    poly, point_ids = patch_polydata(points, offsets, labels, start, count)
    triangles, face_ids, polygon_h, dropped = triangulate_polygons(poly, points, point_ids, start, count)
    xyz = points[triangles]
    areas = np.linalg.norm(np.cross(xyz[:, 1] - xyz[:, 0], xyz[:, 2] - xyz[:, 0]), axis=1) / 2
    mesh_area = float(areas.sum())
    distances = np.full(count, np.nan)
    summary = {'status': 'ready', 'sourceRegions': [], 'meshFaces': count, 'meshArea': mesh_area,
               'omittedMeshFaces': dropped, 'referenceArea': None, 'areaDifference': None,
               'areaErrorPct': None, 'distance': None, 'vertexDistance': None, 'maxDistance': None}
    reference_wire = {'positions': '', 'edges': '', 'nEdges': 0}

    reference = _reference(case, name, patches, summary)
    if reference is not None:
        path, ref_points, ref_triangles, regions = reference
        reference_wire = _reference_wire(path, ref_points, ref_triangles, regions)
        difference = mesh_area - summary['referenceArea']
        summary.update(areaDifference=difference, areaErrorPct=100 * difference / summary['referenceArea'])
        if not mesh_area > 0:
            summary['status'] = 'degenerate-mesh'
        else:
            ref_ids, local = np.unique(ref_triangles.ravel(), return_inverse=True)
            ref_poly = indexed_polydata(ref_points[ref_ids], local.reshape(-1, 3))
            valid = (polygon_h > 0) & (areas > 0)
            if from_input:
                # Render the input triangles. A missing portion of a mesh patch
                # may have no mesh face on which its error could be drawn.
                mesh_ids, mesh_index = np.unique(triangles[valid].ravel(), return_inverse=True)
                locator = Locator(indexed_polydata(points[mesh_ids], mesh_index.reshape(-1, 3)))
                xyz = ref_points[ref_triangles]
                ref_areas = np.linalg.norm(np.cross(xyz[:, 1] - xyz[:, 0], xyz[:, 2] - xyz[:, 0]), axis=1) / 2
                n = len(ref_triangles)
                distances, measured = _distance_samples(ref_points, ref_triangles, np.arange(n),
                                                        locator, 0, n, ref_areas)
                poly = ref_poly
            else:
                distances, measured = _distance_samples(points, triangles[valid], face_ids[valid],
                                                        Locator(ref_poly), start, count, areas[valid])
            summary.update(measured)
    geometry = _poly_payload(payload, poly, {'cadDistance': (distances, -1)})
    return {'patch': name, 'patchType': patch['type'], 'summary': summary, 'geometry': geometry,
            'referenceWire': reference_wire}


def _source_regions(case, directory, patches, name, settings):
    if not settings.get('renameBoundary'):
        return [name]
    try:
        meta = foamdict.load(directory / 'meshMetaDict')
    except (OSError, ValueError):
        meta = {}
    original = (meta.get('surfaceMeta') or {}).get('patches') or {}
    if not original:
        path = _reference_path(case, settings)
        if path is None or path.suffix.lower() not in _REFERENCE_TYPES or not path.is_file():
            return []
        original = load_surface(path)[0]
    mapping = _boundary_mapping(original, patches, settings)
    return sorted(region for region, target in mapping.items() if target == name)


def _layer_request(case, directory, patches, patch, settings, scope):
    blank_target = dict.fromkeys(('first', 'stack', 'firstSource', 'stackSource'))
    if patch['type'] == 'empty' or patch['type'].startswith('processor'):
        return 'unsupported-patch', [], None, blank_target
    mesher = scope['mesher']
    if mesher is None:
        return 'unsupported-mesher', [], None, blank_target
    try:
        regions = _source_regions(case, directory, patches, patch['name'], settings)
        glob, per, excluded = request(settings)
        requests = [request_for(region, glob, per, excluded, mesher) for region in regions]
        targets = [stack.patch_targets(region, req, settings.get('boundaryLayers') or {},
                                       per, {}, {}, mesher == 'cartesianMesh')
                   for region, req in zip(regions, requests)]
    except (OSError, ValueError, TypeError, AttributeError, IndexError, re.error):
        return 'unresolved-request', [], None, blank_target
    if not requests:
        return 'unresolved-request', regions, None, blank_target
    counts = {req['nLayers'] for req in requests}
    count = max(counts) if len(counts) == 1 else None
    if count is not None and count <= 0:
        return 'not-requested', regions, 0, blank_target
    if count is None or any(target != targets[0] for target in targets[1:]):
        return 'mixed-request', regions, count, blank_target
    return 'ready', regions, count, targets[0]


def layers(case, name, payload):
    """Expose achieved normal heights only where the written stack can be traced."""
    case = Path(case)
    directory, patches, patch = _patch_geometry(case, name)
    mesh_dict = case / 'system/meshDict'
    settings = foamdict.load(mesh_dict)
    mesh_mtime = max((directory / f).stat().st_mtime_ns for f in ('points', 'faces', 'owner'))
    log = case / 'log.cartesianMesh'
    if log.is_file() and log.stat().st_mtime_ns < mesh_mtime:
        # An older log cannot confirm generation for this written mesh.
        outcome = {'scope': 'older-than-written-mesh', 'state': 'unknown'}
        empty = any(p['type'] == 'empty' and p['n'] for p in patches)
        scope = {'mesher': 'cartesian2DMesh' if empty else 'cartesianMesh',
                 'source': 'boundary-type-fallback', 'executable': None}
    else:
        outcome, scope = stack.generation(log), mesher_scope(log, patches)
    status, regions, requested, target = _layer_request(case, directory, patches, patch, settings, scope)

    start, count = patch['start'], patch['n']
    if status == 'ready' and outcome['state'] == 'completed' and requested >= 2:
        mesh = Mesh(case, area_centres=True)
        points, offsets, labels = mesh.P, mesh.fOff, mesh.fIdx
        report, _, entries, _ = stack.measure_patch(mesh, patch, requested, target, None, outcome['state'])
        statuses = report.pop('status')
    else:
        points, offsets, labels = _mesh_arrays(directory)
        _, area_vectors = polygon_geometry(points, offsets, labels, start, start + count)
        area = float(np.linalg.norm(area_vectors, axis=1).sum())
        reason = status
        if status == 'ready':
            reason = {'unsplit': 'rolled-back', 'no-layers': 'no-layers'}.get(outcome['state'],
                        'ambiguous-end' if requested < 2 else 'unconfirmed-generation')
        achieved = 0 if reason == 'no-layers' else None
        entries = [(reason, achieved, None, None)] * count
        statuses = {reason: {'faces': count, 'area': area}}
        report = {'faces': count, 'wallArea': area, 'requestedLayers': requested, 'targets': target,
                  'measuredAreaPct': 0. if area else None, 'layerCountAreaWeighted': None,
                  'firstNormalHeight': {'areaWeightedMetres': None},
                  'stackNormalHeight': {'areaWeightedMetres': None}}
    summary = dict(report, status=status, statuses=statuses, sourceRegions=regions, generation=outcome,
                   mesherScope=scope, statusIds={v: k for k, v in _STATUS_IDS.items()},
                   settingsSource='current-saved-meshDict',
                   settingsModifiedAfterMesh=mesh_dict.stat().st_mtime_ns > mesh_mtime)

    reasons, counts, first, full = zip(*entries)
    first, full = np.asarray(first, dtype=float), np.asarray(full, dtype=float)
    first_error = (first / target['first'] - 1) * 100 if target['first'] is not None else np.full(count, np.nan)
    full_error = (full / target['stack'] - 1) * 100 if target['stack'] is not None else np.full(count, np.nan)
    fields = {'layerCount': (counts, -1), 'firstNormalHeight': (first, -1), 'stackNormalHeight': (full, -1),
              'layerStatus': ([_STATUS_IDS[reason] for reason in reasons], -1),
              'firstErrorPct': (first_error, _MISSING_SIGNED), 'stackErrorPct': (full_error, _MISSING_SIGNED)}
    poly, _ = patch_polydata(points, offsets, labels, start, count)
    return {'patch': name, 'patchType': patch['type'], 'summary': summary,
            'geometry': _poly_payload(payload, poly, fields)}
