#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Measure boundary fidelity in both directions, using the corresponding patch.

Read a finished OpenFOAM case and write a JSON report and ParaView multiblock
surfaces. See docs/BOUNDARY_AUDIT.md for sampling, sign and interpretation.
"""
import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import re
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
import vtk
from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray, vtk_to_numpy

from layer_report import polygon_geometry
from surface_fidelity import load, read_boundary, read_faces_flat, read_list

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'mesher_mcp'))
from geometry import read_any  # noqa: E402


# The centre and three strictly interior samples of each triangle.
SAMPLES = np.array([[1 / 3, 1 / 3, 1 / 3], [.6, .2, .2], [.2, .6, .2], [.2, .2, .6]])
EDGE_SAMPLES = np.linspace(0, 1, 5)
TILT = np.cos(np.deg2rad(30))


def sha256(path):
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(2**20), b''):
            digest.update(block)
    return digest.hexdigest()


def vector_dot(v, w):
    return np.einsum('...i,...i->...', v, w)


def make_polydata(points, offsets, labels, lines=False):
    vertices = vtk.vtkPoints()
    vertices.SetData(numpy_to_vtk(np.ascontiguousarray(points), deep=True))
    cells = vtk.vtkCellArray()
    cells.SetData(
        numpy_to_vtkIdTypeArray(np.ascontiguousarray(offsets, dtype=np.int64), deep=True),
        numpy_to_vtkIdTypeArray(np.ascontiguousarray(labels, dtype=np.int64), deep=True),
    )
    poly = vtk.vtkPolyData()
    poly.SetPoints(vertices)
    if lines:
        poly.SetLines(cells)
    else:
        poly.SetPolys(cells)
    return poly


def indexed_polydata(points, cells, lines=False):
    count, size = cells.shape
    return make_polydata(points, np.arange(count + 1) * size, cells.ravel(), lines)


def add_field(attributes, name, values):
    array = numpy_to_vtk(np.ascontiguousarray(values), deep=True)
    array.SetName(name)
    attributes.AddArray(array)


def add_block(data, name, block):
    index = data.GetNumberOfBlocks()
    data.SetBlock(index, block)
    data.GetMetaData(index).Set(vtk.vtkCompositeDataSet.NAME(), name)


class Locator:
    def __init__(self, polydata):
        self.polydata = polydata
        self.locator = vtk.vtkStaticCellLocator()
        self.locator.SetDataSet(polydata)
        self.locator.BuildLocator()

    def closest(self, points):
        closest = np.empty_like(points)
        indices = np.empty(len(points), np.int64)
        squared = np.empty(len(points))
        location = [0., 0., 0.]
        cell = vtk.vtkGenericCell()
        index, sub, distance = vtk.reference(0), vtk.reference(0), vtk.reference(0.)
        find = self.locator.FindClosestPoint
        for i, point in enumerate(points):
            find(point, location, cell, index, sub, distance)
            closest[i], indices[i], squared[i] = location, int(index), float(distance)
        return np.sqrt(squared), closest, indices

    def closer_than(self, points, radius, measured=None):
        """Find a strictly closer support cell, excluding known-distance ties."""
        indices = np.full(len(points), -1, np.int64)
        squared = np.full(len(points), np.inf)
        location = [0., 0., 0.]
        cell = vtk.vtkGenericCell()
        index, sub, distance = vtk.reference(0), vtk.reference(0), vtk.reference(0.)
        find = self.locator.FindClosestPointWithinRadius
        for i in np.flatnonzero(radius > 0):
            if find(points[i], radius[i], location, cell, index, sub, distance):
                indices[i], squared[i] = int(index), float(distance)
        return np.sqrt(squared), indices


class PatchLocator:
    """Search for a closer patch using an index per target.

    A uniform grid covering the far field can put tens of thousands of
    near-wall triangles in one bin. Each grid below has the extent of
    just its own target, retaining original triangle IDs for the report.
    """
    def __init__(self, points, triangles, mapped):
        self.parts = []
        for name in np.unique(mapped):
            ids = np.flatnonzero(mapped == name)
            used, corners = np.unique(triangles[ids].ravel(), return_inverse=True)
            xyz = points[used]
            local = Locator(indexed_polydata(xyz, corners.reshape(-1, 3)))
            self.parts.append((name, ids, xyz.min(axis=0), xyz.max(axis=0), local))

    def closer_than(self, points, radius, measured=None):
        # The caller already has the exact closest distance on the named
        # target. No triangle of that target can beat it by the numeric floor.
        indices = np.full(len(points), -1, np.int64)
        best = np.full(len(points), np.inf)
        valid = np.flatnonzero(radius > 0)
        for name, ids, lower, upper, index in self.parts:
            if name == measured or not len(valid):
                continue
            # A box test can only discard candidates. The final search
            # still uses the actual input triangles at full precision.
            active = valid
            for k in range(3):
                x, r = points[active, k], radius[active]
                active = active[(x + r >= lower[k]) & (x - r <= upper[k])]
                if not len(active):
                    break
            if not len(active):
                continue
            d, ix = index.closer_than(points[active], radius[active])
            take = (ix >= 0) & (d < best[active])
            indices[active[take]] = ids[ix[take]]
            best[active[take]] = d[take]
        return best, indices


class Triangles:
    """A compact point buffer and triangulated cells with their original IDs."""

    def __init__(self, points, triangles, originals, sizes=None):
        point_ids, local = np.unique(triangles.ravel(), return_inverse=True)
        self.point_ids = point_ids
        self.points = points[point_ids]
        self.tri = local.reshape(-1, 3)
        self.coords = self.points[self.tri]
        normal = np.cross(self.coords[:, 1] - self.coords[:, 0], self.coords[:, 2] - self.coords[:, 0])
        magnitude = np.linalg.norm(normal, axis=1)
        self.area = magnitude / 2
        self.normal = normal / np.where(magnitude > 0, magnitude, 1)[:, None]
        self.ids = originals
        self.size = sizes if sizes is not None else np.sqrt(self.area)
        self.poly = indexed_polydata(self.points, self.tri)
        self.locator = Locator(self.poly)

    def samples(self):
        return np.einsum('ij,tjk->tik', SAMPLES, self.coords).reshape(-1, 3)

    def field(self, name, values):
        add_field(self.poly.GetCellData(), name, values)

    def point_field(self, name, values):
        add_field(self.poly.GetPointData(), name, values)


def read_mesh(case):
    directory = case / 'constant/polyMesh'
    points = read_list(directory / 'points', 'points')
    offsets, labels = read_faces_flat(directory / 'faces')
    patches = read_boundary(directory / 'boundary')
    if not patches or not any(n for _, _, n in patches):
        raise ValueError('mesh has no boundary faces')
    return points, offsets, labels, patches


def patch_polydata(points, offsets, labels, start, count):
    o = offsets[start:start + count + 1]
    point_ids, local = np.unique(labels[o[0]:o[-1]], return_inverse=True)
    mesh = make_polydata(points[point_ids], o - o[0], local)
    add_field(mesh.GetCellData(), 'face', np.arange(start, start + count))
    return mesh, point_ids


def triangulate_patch(points, offsets, labels, start, count):
    mesh, point_ids = patch_polydata(points, offsets, labels, start, count)
    return triangulate_polygons(mesh, points, point_ids, start, count)


def triangulate_polygons(mesh, points, point_ids, start, count):
    triangulator = vtk.vtkTriangleFilter()
    triangulator.PassVertsOff()
    triangulator.PassLinesOff()
    triangulator.SetInputData(mesh)
    triangulator.Update()
    tri_poly = triangulator.GetOutput()
    tri = point_ids[vtk_to_numpy(tri_poly.GetPolys().GetConnectivityArray()).reshape(-1, 3)]
    if not len(tri):
        return tri, np.empty(0, np.int64), np.empty(0), count
    ids = vtk_to_numpy(tri_poly.GetCellData().GetArray('face')).copy()
    coords = points[tri]
    area = np.linalg.norm(np.cross(coords[:, 1] - coords[:, 0], coords[:, 2] - coords[:, 0]), axis=1) / 2
    polygon_area = np.bincount(ids - start, weights=area, minlength=count)
    return tri, ids, np.sqrt(polygon_area[ids - start]), int((polygon_area == 0).sum())


def load_surface(path):
    names, points, triangles = read_any(path)
    # The shared loader uses the filename for a single-solid STL. Recover its
    # explicit label when present, also when the binary STL header starts "solid".
    if path.suffix.lower() == '.stl' and len(names) == 1:
        with path.open('rb') as stream:
            header = stream.read(84)
        is_binary = len(header) == 84 and 84 + int.from_bytes(header[80:84], 'little') * 50 == path.stat().st_size
        if not is_binary:
            match = re.match(rb'\s*solid[ \t]+(\S+)', header, re.IGNORECASE)
            if match:
                names = [match[1].decode()]
    if not len(triangles) or not np.isfinite(points).all():
        raise ValueError(f'invalid surface geometry in {path}')
    return names, points, triangles[:, :3], triangles[:, 3]


def patch_mapping(names, mesh_patches, settings, overrides):
    """Map reference-region names to declared output names without geometric guessing."""
    rename = settings.get('renameBoundary') or {}
    rules = rename.get('newPatchNames') or {}
    if isinstance(rules, list):
        if len(rules) % 2:
            raise ValueError('invalid renameBoundary.newPatchNames list')
        rules = list(zip(rules[::2], rules[1::2]))
    else:
        rules = list(rules.items())
    targets = {}
    for name in names:
        matches = {rule.get('newName', name) for key, rule in rules
                   if key.strip('"') == name or re.fullmatch(key.strip('"'), name)}
        if len(matches) > 1 and name not in overrides:
            raise ValueError(f'ambiguous renameBoundary for {name}: {sorted(matches)}')
        targets[name] = next(iter(matches), rename.get('defaultName') or name)
    unknown = set(overrides) - set(names)
    if unknown:
        raise ValueError('unknown --map reference names: ' + ', '.join(sorted(unknown)))
    targets.update(overrides)
    mesh_names = {name for name, _, count in mesh_patches if count}
    return targets, sorted(set(targets.values()) - mesh_names), sorted(mesh_names - set(targets.values()))


def edge_groups(tri, face_ids=None):
    """Triangle edge incidents sorted into undirected groups, preserving edge direction."""
    points = np.concatenate((tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]))
    faces = np.tile(np.arange(len(tri)) if face_ids is None else face_ids, 3)
    forward = points[:, 0] < points[:, 1]
    points.sort(axis=1)
    order = np.lexsort((points[:, 1], points[:, 0]))
    points, faces, forward = points[order], faces[order], forward[order]
    starts = np.r_[0, np.flatnonzero(np.any(np.diff(points, axis=0), axis=1)) + 1, len(points)]
    return points[starts[:-1]], faces, forward, starts[:-1], np.diff(starts)


def polygon_components(sizes, vertices):
    """Count surfaces joined along original polygon edges, across patch names."""
    faces = np.repeat(np.arange(len(sizes)), sizes)
    if not len(faces):
        return {'count': len(sizes), 'openEdges': 0, 'nonManifoldEdges': 0}
    ends = np.cumsum(sizes)[sizes > 0] - 1
    following = np.roll(vertices, -1)
    following[ends] = vertices[ends - sizes[sizes > 0] + 1]
    # Repeated consecutive vertices have no edge length in the index graph.
    used = vertices != following
    edges = np.column_stack((vertices[used], following[used]))
    edges.sort(axis=1)
    order = np.lexsort((edges[:, 1], edges[:, 0]))
    edges, faces = edges[order], faces[used][order]
    if not len(edges):
        return {'count': len(sizes), 'openEdges': 0, 'nonManifoldEdges': 0}
    starts = np.r_[0, np.flatnonzero(np.any(np.diff(edges, axis=0), axis=1)) + 1]
    counts = np.diff(np.r_[starts, len(edges)])
    # For a non-manifold edge, link all incident faces to its first face.
    left = np.repeat(faces[starts], counts - 1)
    right = faces[np.arange(len(faces)) != np.repeat(starts, counts)]
    graph = coo_matrix((np.ones(len(left), bool), (left, right)), shape=(len(sizes), len(sizes)))
    count = connected_components(graph, directed=False, return_labels=False)
    return {'count': int(count), 'openEdges': int(np.count_nonzero(counts == 1)),
            'nonManifoldEdges': int(np.count_nonzero(counts > 2))}


def boundary_components(source_triangles, offsets, vertices, patches):
    reference = polygon_components(np.full(len(source_triangles), 3), source_triangles.ravel())
    sizes, rings = [], []
    for _, start, count in patches:
        if count:
            sizes.append(np.diff(offsets[start:start + count + 1]))
            rings.append(vertices[offsets[start]:offsets[start + count]])
    mesh = polygon_components(np.concatenate(sizes), np.concatenate(rings))
    return {'reference': reference, 'mesh': mesh, 'difference': mesh['count'] - reference['count']}


def source_orientation(data):
    """Use input winding on locally coherent triangles away from non-manifold seams."""
    _, faces, forward, start, counts = edge_groups(data.tri)
    pair = start[counts == 2]
    bad = pair[forward[pair] == forward[pair + 1]]
    compatible = data.area > 0
    compatible[faces[bad]] = compatible[faces[bad + 1]] = False
    for s, n in zip(start[counts > 2], counts[counts > 2]):
        compatible[faces[s:s + n]] = False
    return compatible


def signed_offset(displacement, normal, allowed, smallest):
    distance = np.linalg.norm(displacement, axis=1)
    perpendicular = vector_dot(displacement, normal)
    signed = allowed & (np.abs(perpendicular) >= .95 * distance)
    return np.where(signed, np.where(distance > smallest, perpendicular, 0.), np.nan)


def triangle_interior(points, triangles):
    a, b = triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0]
    r = points - triangles[:, 0]
    aa, bb, ab = vector_dot(a, a), vector_dot(b, b), vector_dot(a, b)
    ra, rb = vector_dot(r, a), vector_dot(r, b)
    denominator = aa * bb - ab * ab
    u = np.divide(bb * ra - ab * rb, denominator, out=np.zeros(len(points)), where=denominator > 0)
    v = np.divide(aa * rb - ab * ra, denominator, out=np.zeros(len(points)), where=denominator > 0)
    return (u > 1e-6) & (v > 1e-6) & (u + v < 1 - 1e-6)


def statistics(values, locations, ids, weights=None):
    finite = np.isfinite(values)
    if not finite.any():
        return {'samples': 0}
    values, locations, ids = values[finite], locations[finite], ids[finite]
    peak = int(np.argmax(np.abs(values)))
    if weights is None:
        weights = np.ones(len(values))
    else:
        weights = weights[finite]
    order = np.argsort(values, kind='stable')
    cumulative = np.cumsum(weights[order])
    if cumulative[-1] <= 0:
        return {'samples': int(len(values)), 'weight': 0}
    p50, p95, p99 = values[order[np.searchsorted(cumulative, cumulative[-1] * np.array([.50, .95, .99]))]]
    mean = np.average(values, weights=weights)
    rms = np.sqrt(np.average(values ** 2, weights=weights))
    return {'samples': len(values), 'mean': float(mean), 'rms': float(rms),
            'min': float(values.min()), 'p50': float(p50), 'p95': float(p95), 'p99': float(p99),
            'max': float(values.max()), 'worstLocation': locations[peak].tolist(), 'worstCellId': int(ids[peak])}


def components(data, active, area, magnitude, locations, limit):
    selected = np.flatnonzero(active)
    if not len(selected):
        return {'count': 0, 'area': 0., 'largest': []}
    tri = data.tri[selected]
    _, faces, _, start, counts = edge_groups(tri)
    left = np.repeat(faces[start], counts - 1)
    right = faces[np.arange(len(faces)) != np.repeat(start, counts)]
    graph = coo_matrix((np.ones(len(left), np.uint8), (left, right)), shape=(len(tri), len(tri))).tocsr()
    count, labels = connected_components(graph, directed=False)
    tally = np.bincount(labels, weights=area[selected], minlength=count)
    peak = np.zeros(count)
    np.maximum.at(peak, labels, magnitude[selected])
    largest = []
    ranking = np.lexsort((np.arange(count), -peak, -tally))[:limit]
    for component in ranking:
        cells = selected[labels == component]
        worst = cells[np.argmax(magnitude[cells])]
        xyz = data.coords[cells].reshape(-1, 3)
        largest.append({'area': float(tally[component]), 'triangles': len(cells),
                        'originalCells': len(np.unique(data.ids[cells])), 'maxDistance': float(magnitude[worst]),
                        'worstLocation': locations[worst].tolist(), 'worstCellId': int(data.ids[worst]),
                        'bounds': [xyz.min(0).tolist(), xyz.max(0).tolist()]})
    return {'count': count, 'area': float(tally.sum()), 'largest': largest}


def triangle_reports(data, query, distance, relative, signed, cosines, thresholds, limit):
    shape = (len(data.tri), len(SAMPLES))
    peak_sample = distance.reshape(shape).argmax(axis=1)
    magnitude = distance.reshape(shape).max(axis=1)
    locations = query.reshape(-1, len(SAMPLES), 3)[np.arange(len(data.tri)), peak_sample]
    ids = np.repeat(data.ids, len(SAMPLES))
    weights = np.repeat(data.area / len(SAMPLES), len(SAMPLES))
    signed_shape = signed.reshape(shape)
    valid_count = np.isfinite(signed_shape).sum(axis=1)
    signed_mean = np.divide(np.nansum(signed_shape, axis=1), valid_count,
                            out=np.full(len(valid_count), np.nan), where=valid_count > 0)
    data.field('distance', magnitude)
    data.field('meanDistance', distance.reshape(shape).mean(axis=1))
    data.field('relativeDistance', relative.reshape(shape).max(axis=1))
    data.field('signedOffset', signed_mean)
    data.field('signedSampleCount', valid_count)
    data.field('tiltDegrees', np.rad2deg(np.arccos(np.clip(np.abs(cosines), 0, 1))).reshape(shape).max(axis=1))
    data.field('sourceCellId', data.ids)
    audit = {'interiorDistance': statistics(distance, query, ids, weights),
             'interiorRelativeDistance': statistics(relative, query, ids, weights),
             'signedOffset': statistics(signed, query, ids, weights),
             'signedSampleAreaPct': 100 * float(weights[np.isfinite(signed)].sum() / weights.sum()),
             'tiltedSampleAreaPct': 100 * float(weights[np.abs(cosines) < TILT].sum() / weights.sum()),
             'components': {}}
    for name, active in thresholds.items():
        fraction = active.reshape(shape).mean(axis=1)
        islands = components(data, fraction > 0, data.area, magnitude, locations, limit)
        islands['sampledArea'] = float(data.area @ fraction)
        islands['sampledAreaPct'] = 100 * float(data.area @ fraction / data.area.sum())
        audit['components'][name] = islands
        data.field(name, fraction)
    audit['topology'] = components(data, np.ones(len(data.tri), bool), data.area, magnitude, locations, limit)
    return audit


def point_report(data, target, h, all_source=None, floor=0., measured=None):
    distance, closest, matched = target.locator.closest(data.points)
    data.point_field('vertexDistance', distance)
    data.point_field('closestPointDisplacement', closest - data.points)
    data.point_field('originalPointId', data.point_ids)
    if h is not None:
        size = h[matched]
    else:
        # Mesh vertex scale from its incident triangulated original faces.
        size = np.zeros(len(data.points))
        counts = np.bincount(data.tri.ravel(), minlength=len(data.points))
        np.add.at(size, data.tri.ravel(), np.repeat(data.size, 3))
        size /= counts
    result = {'vertexDistance': statistics(distance, data.points, data.point_ids),
              'vertexRelativeDistance': statistics(relative_distance(distance, size), data.points, data.point_ids)}
    if all_source is not None:
        global_distance, _ = all_source.closer_than(data.points, distance - floor, measured)
        nearest = np.minimum(distance, global_distance)
        data.point_field('vertexDistanceToAnyPatch', nearest)
        result['vertexDistanceToAnyPatch'] = statistics(nearest, data.points, data.point_ids)
    return result


def relative_distance(distance, size):
    return np.divide(distance, size, out=np.full_like(distance, np.nan), where=size > 0)


def measure_patch(mesh, source, all_source, mapped_target, mapped_name, floor, absolute, limit):
    compatible = source_orientation(source)
    mq, sq = mesh.samples(), source.samples()
    md, mc, mi = source.locator.closest(mq)
    sd, sc, si = mesh.locator.closest(sq)
    gd, gi = all_source.closer_than(mq, md - floor, mapped_name)
    mr = relative_distance(md, np.repeat(mesh.size, len(SAMPLES)))
    sr = relative_distance(sd, mesh.size[si])
    mnormal = np.repeat(mesh.normal, len(SAMPLES), axis=0)
    snormal = np.repeat(source.normal, len(SAMPLES), axis=0)
    mcos = vector_dot(mnormal, source.normal[mi])
    scos = vector_dot(snormal, mesh.normal[si])
    msign = signed_offset(mq - mc, source.normal[mi], compatible[mi]
                          & triangle_interior(mc, source.coords[mi]) & (np.abs(mcos) >= TILT), floor)
    ssign = signed_offset(sc - sq, snormal, np.repeat(compatible, len(SAMPLES))
                          & triangle_interior(sc, mesh.coords[si]) & (np.abs(scos) >= TILT), floor)

    def thresholds(distance, relative, sign):
        d = {'offSurface10pctH': (distance > floor) & (relative > .1),
             'offSurface50pctH': (distance > floor) & (relative > .5)}
        if absolute is not None:
            d['offSurfaceAbsolute'] = distance > absolute
            d['positiveOffsetAbsolute'] = sign > absolute
            d['negativeOffsetAbsolute'] = sign < -absolute
        return d

    # A seam tie is normal. A foreign nearest region is only evidence when it
    # beats the named target by more than the numeric floor.
    foreign = (gi >= 0) & (mapped_target[gi] != mapped_name) & (md - gd > floor)
    mesh.field('wrongPatchAdvantage', np.maximum(md - gd, 0).reshape(-1, len(SAMPLES)).max(axis=1))
    mesh_thresholds = thresholds(md, mr, msign)
    mesh_thresholds['closerForeignPatch'] = foreign
    mesh_out = triangle_reports(mesh, mq, md, mr, msign, mcos, mesh_thresholds, limit)
    mesh_out.update(point_report(mesh, source, None, all_source, floor, mapped_name))
    nearest = np.minimum(md, gd)
    weights = np.repeat(mesh.area / len(SAMPLES), len(SAMPLES))
    mesh.field('distanceToAnyPatch', nearest.reshape(-1, len(SAMPLES)).max(axis=1))
    mesh_out['interiorDistanceToAnyPatch'] = statistics(nearest, mq, np.repeat(mesh.ids, len(SAMPLES)), weights)
    mesh_out['sampleAreaPctOffAnyPatch'] = 100 * float(weights[nearest > absolute].sum() / weights.sum())
    mesh_out['foreignPatchSampleArea'] = {
        name: float(weights[foreign & (mapped_target[gi] == name)].sum())
        for name in sorted(set(mapped_target[gi[foreign]]))
    }
    ref_out = triangle_reports(source, sq, sd, sr, ssign, scos, thresholds(sd, sr, ssign), limit)
    ref_out.update(point_report(source, mesh, mesh.size))
    return {'meshToReference': mesh_out, 'referenceToMesh': ref_out,
            'sourceIncoherentTriangles': int((~compatible).sum())}


def named_edges(tri, region):
    """Open edges and patch interfaces, keyed by the two incident patch names."""
    pairs = defaultdict(list)
    edges, faces, _, start, count = edge_groups(tri)
    for edge, index in zip(edges[count == 1], start[count == 1]):
        pairs[('open', str(region[faces[index]]))].append(edge)
    pair = start[count == 2]
    different = region[faces[pair]] != region[faces[pair + 1]]
    for edge, index in zip(edges[count == 2][different], pair[different]):
        names = tuple(sorted((str(region[faces[index]]), str(region[faces[index + 1]]))))
        pairs[('interface', *names)].append(edge)
    return {key: np.array(values) for key, values in pairs.items()}, int((count > 2).sum())


def line_report(points, edges, target, block, name):
    ids, local = np.unique(edges.ravel(), return_inverse=True)
    geometry = indexed_polydata(points[ids], local.reshape(-1, 2), lines=True)
    add_block(block, name, geometry)
    coords = points[edges]
    length = np.linalg.norm(coords[:, 1] - coords[:, 0], axis=1)
    out = {'edges': len(edges), 'length': float(length.sum())}
    if target is None:
        return out
    samples = (coords[:, :1] + EDGE_SAMPLES[None, :, None] * (coords[:, 1:] - coords[:, :1])).reshape(-1, 3)
    d, _, _ = target.closest(samples)
    # Trapezoidal weighting counts the endpoints without overrepresenting short edges.
    weights = np.ones(len(EDGE_SAMPLES))
    weights[[0, -1]] = .5
    weights /= weights.sum()
    out['distance'] = statistics(d, samples, np.repeat(np.arange(len(edges)), len(EDGE_SAMPLES)),
                                 (length[:, None] * weights).ravel())
    add_field(geometry.GetCellData(), 'distance', d.reshape(-1, len(EDGE_SAMPLES)).max(axis=1))
    return out


def interface_reports(sp, st, sr, mp, mt, mr, mesh_block, source_block):
    ref_edges, ref_n = named_edges(st, sr)
    mesh_edges, mesh_n = named_edges(mt, mr) if len(mt) else ({}, 0)
    report = []
    for key in sorted(set(ref_edges) | set(mesh_edges)):
        source, mesh = ref_edges.get(key), mesh_edges.get(key)
        name = ' / '.join(key)
        row = {'kind': key[0], 'patches': key[1:]}
        if source is not None:
            target = line_locator(mp, mesh) if mesh is not None else None
            row['referenceToMesh'] = line_report(sp, source, target, source_block, name)
        if mesh is not None:
            target = line_locator(sp, source) if source is not None else None
            row['meshToReference'] = line_report(mp, mesh, target, mesh_block, name)
        report.append(row)
    return {'edges': report, 'referenceNonManifoldEdges': ref_n, 'meshNonManifoldEdges': mesh_n}


def line_locator(points, edges):
    unique, local = np.unique(edges.ravel(), return_inverse=True)
    return Locator(indexed_polydata(points[unique], local.reshape(-1, 2), lines=True))


def sharp_reference_report(source, mesh, points, block, name):
    edges, faces, _, start, count = edge_groups(source.tri)
    pair = start[count == 2]
    cosine = vector_dot(source.normal[faces[pair]], source.normal[faces[pair + 1]])
    # Smooth triangles on an inconsistently oriented input are not a feature.
    selected = np.abs(cosine) < TILT
    sharp = edges[count == 2][selected]
    if not len(sharp):
        return None
    return line_report(points, source.point_ids[sharp], mesh.locator if mesh else None, block, name)


def existing_layers(case, mesh_patches, geometry=None):
    path = case / 'run_summary.json'
    if not path.exists():
        return None
    summary = json.loads(path.read_text())
    sizes = {name: (start, count) for name, start, count in mesh_patches}
    data = summary.get('layerReport') or {}
    if not data:
        return None
    out = {'source': str(path), 'patches': {}, 'faceCountMismatch': [], 'zeroAreaFacesExcluded': {}}
    for name, layer in data.items():
        start, count = sizes.get(name, (0, 0))
        measured = layer.get('faces')
        if count and count == measured:
            out['patches'][name] = layer
        elif count and isinstance(measured, int) and 0 <= measured < count:
            if geometry is None:
                geometry = read_mesh(case)[:3]
            _, areas = polygon_geometry(*geometry, start, start + count)
            eligible = int(np.count_nonzero(np.linalg.norm(areas, axis=1) > 0))
            if eligible == measured:
                out['patches'][name] = layer
                out['zeroAreaFacesExcluded'][name] = count - eligible
            else:
                out['faceCountMismatch'].append(name)
        else:
            out['faceCountMismatch'].append(name)
    return out


def write_surfaces(scene, path):
    writer = vtk.vtkXMLMultiBlockDataWriter()
    writer.SetInputData(scene)
    writer.SetFileName(str(path))
    # Inline XML binary loads in VTK 9.1 as well as recent ParaView.
    writer.SetDataModeToBinary()
    writer.SetCompressorTypeToZLib()
    if not writer.Write():
        raise RuntimeError(f'could not write {path}')


def probe_worst_samples(patches, locators, floor):
    """Find the closest triangulated patch at each named patch's worst input sample.

    Keep the named result in a tie. This is one point per region, never a
    substitute for the full distance distribution or proof of connectivity.
    """
    records = {name: row['referenceToMesh']['interiorDistance'] for name, row in patches.items()
               if 'worstLocation' in row.get('referenceToMesh', {}).get('interiorDistance', {})}
    if not records:
        return
    points = np.array([s['worstLocation'] for s in records.values()], dtype=float)
    distance = np.array([s['max'] for s in records.values()], dtype=float)
    nearest = np.array(list(records), dtype=object)
    for name, locator in locators.items():
        # Use the audit's existing per-patch locators. Keep the search radius
        # tight on cases with a very small body inside a large far field.
        radius = distance - floor
        radius[nearest == name] = 0
        d, ids = locator.closer_than(points, radius)
        better = (ids >= 0) & (d < radius)
        nearest[better] = name
        distance[better] = d[better]
    for name, support, value in zip(records, nearest, distance):
        patches[name]['referenceToMesh']['atWorstInteriorSample'] = {
            'nearestMeshPatch': support, 'distance': float(value)}


def audit(case, out, *, surface=None, overrides=None, absolute=.0005, components_limit=5, export=True, probe_worst=False):
    vtk.vtkSMPTools.Initialize(1)
    settings_path = case / 'system/meshDict'
    settings = load(settings_path)
    input_path = Path(surface or str(settings['surfaceFile']).strip('"'))
    if not input_path.is_absolute():
        input_path = case / input_path
    names, sp, st, sr = load_surface(input_path)
    mp, offsets, labels, mesh_patches = read_mesh(case)
    targets, missing, unmatched = patch_mapping(names, mesh_patches, settings, overrides or {})
    mapped_names = np.array([targets[n] for n in names])
    mapped = mapped_names[sr]
    floor = max(float(np.ptp(sp, axis=0).max()) * 1e-9, np.finfo(float).eps)
    mesh_blocks = vtk.vtkMultiBlockDataSet()
    source_blocks = vtk.vtkMultiBlockDataSet()
    mesh_edges = vtk.vtkMultiBlockDataSet()
    source_edges = vtk.vtkMultiBlockDataSet()
    source_creases = vtk.vtkMultiBlockDataSet()
    # For very fragmented inputs, scanning every box at every patch
    # costs more than a single spatial index. Keep a single index there.
    if len(st) >= 50000 and len(set(targets.values())) <= 64:
        all_source = PatchLocator(sp, st, mapped)
    else:
        all_source = Locator(indexed_polydata(sp, st))
    mesh_triangles, mesh_regions = [], []
    probes = {}
    status = case / 'STATUS'
    report = {'schemaVersion': 1, 'case': str(case), 'surface': str(input_path),
              'surfaceSha256': sha256(input_path), 'meshDictSha256': sha256(settings_path),
              'meshRunStatus': status.read_text().strip() if status.exists() else None,
              'boundaryInputSha256': {name: sha256(case / 'constant/polyMesh' / name)
                                      for name in ('points', 'faces', 'boundary')},
              'coordinateUnits': 'input coordinates', 'absoluteThreshold': absolute, 'numericFloor': floor,
              'boundaryComponents': boundary_components(st, offsets, labels, mesh_patches),
              'patchMapping': targets, 'missingMeshPatches': missing, 'unmappedMeshPatches': unmatched,
              'emptyMeshPatches': sorted(name for name, _, count in mesh_patches if count == 0),
              'patches': {}, 'layers': existing_layers(case, mesh_patches, (mp, offsets, labels))}
    patch_lookup = {name: (start, count) for name, start, count in mesh_patches if count}
    for name in sorted(set(targets.values()) | set(patch_lookup)):
        ids = np.flatnonzero(mapped == name)
        source = Triangles(sp, st[ids], ids) if len(ids) else None
        if source:
            add_block(source_blocks, name, source.poly)
        row = {'referenceRegions': sorted(n for n, target in targets.items() if target == name),
               'referenceTriangles': len(ids), 'referenceArea': float(source.area.sum()) if source else 0.}
        mesh = None
        if name in patch_lookup:
            start, count = patch_lookup[name]
            mt, ids, h, dropped = triangulate_patch(mp, offsets, labels, start, count)
            row.update(meshFaces=count, meshTriangles=len(mt), nonTriangulatedOrDegenerateFaces=dropped)
            if len(mt):
                mesh = Triangles(mp, mt, ids, h)
                if probe_worst:
                    probes[name] = mesh.locator
                mesh_triangles.append(mt)
                mesh_regions.append(np.full(len(mt), name, dtype=f'U{len(name)}'))
                row['meshArea'] = float(mesh.area.sum())
                add_block(mesh_blocks, name, mesh.poly)
        if source and mesh and row['referenceArea'] > 0 and row['meshArea'] > 0:
            row['areaErrorPct'] = 100 * (row['meshArea'] / row['referenceArea'] - 1)
            row.update(measure_patch(mesh, source, all_source, mapped, name, floor, absolute, components_limit))
        if source:
            crease = sharp_reference_report(source, mesh, sp, source_creases, name)
            if crease is not None:
                row['referenceSharpEdgesToMeshPatch'] = crease
        report['patches'][name] = row
    if probe_worst:
        probe_worst_samples(report['patches'], probes, floor)
        probes.clear()
    mt = np.concatenate(mesh_triangles) if mesh_triangles else np.empty((0, 3), np.int64)
    mr = np.concatenate(mesh_regions) if mesh_regions else np.empty(0, str)
    report['junctions'] = interface_reports(sp, st, mapped, mp, mt, mr, mesh_edges, source_edges)

    out.mkdir(parents=True, exist_ok=True)
    if export:
        scene = vtk.vtkMultiBlockDataSet()
        for name, block in (('Mesh boundary', mesh_blocks), ('Input surface', source_blocks),
                            ('Mesh patch rims', mesh_edges), ('Input patch rims', source_edges),
                            ('Sharp edges on input patches', source_creases)):
            if block.GetNumberOfBlocks():
                add_block(scene, name, block)
        write_surfaces(scene, out / 'boundary.vtm')
        report['visualizationEncoding'] = 'vtk-xml-inline-binary'
    pending = out / 'report.json.tmp'
    pending.write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
    pending.replace(out / 'report.json')
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', type=Path, help='case directory with system/meshDict and constant/polyMesh')
    parser.add_argument('--out', type=Path, required=True, help='output directory outside the case')
    parser.add_argument('--surface', type=Path, help='reference file override, relative to case or absolute')
    parser.add_argument('--map', action='append', default=[], metavar='REFERENCE=MESH',
                        help='explicit mapping override, repeat for merged or renamed patches')
    parser.add_argument('--absolute', type=float, default=.0005,
                        help='absolute error threshold in input coordinate units (default: 0.0005)')
    parser.add_argument('--components', type=int, default=5, help='number of largest components detailed per threshold')
    parser.add_argument('--require-component-count', action='store_true',
                        help='fail if the whole written boundary and input have different component counts')
    parser.add_argument('--probe-worst', action='store_true',
                        help='find the closest mesh patch at the worst input sample of each named region')
    parser.add_argument('--json-only', action='store_true', help='skip writing ParaView data')
    args = parser.parse_args()
    case, out = args.case.resolve(), args.out.resolve()
    if out == case or case in out.parents:
        parser.error('--out must be outside the case')
    overrides = dict(item.split('=', 1) for item in args.map if '=' in item)
    if len(overrides) != len(args.map) or any(not source or not target for source, target in overrides.items()):
        parser.error('--map expects one REFERENCE=MESH override per reference region')
    if not np.isfinite(args.absolute) or args.absolute <= 0 or args.components < 0:
        parser.error('--absolute must be finite and positive, and --components nonnegative')
    try:
        result = audit(case, out, surface=args.surface, overrides=overrides, absolute=args.absolute,
                       components_limit=args.components, export=not args.json_only, probe_worst=args.probe_worst)
    except (KeyError, OSError, RuntimeError, ValueError, re.error) as exc:
        parser.exit(1, f'{exc}\n')
    topology = result['boundaryComponents']
    if topology['difference']:
        print(f"Boundary component counts differ: input {topology['reference']['count']}, "
              f"mesh {topology['mesh']['count']}. Inspect detached or missing surfaces.")
    measured = sum('meshToReference' in row for row in result['patches'].values())
    print(f'{case.name}: compared {measured}/{len(result["patches"])} named patches, wrote {out / "report.json"}')
    if args.require_component_count and topology['difference']:
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
