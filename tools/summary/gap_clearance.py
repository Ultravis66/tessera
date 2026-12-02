#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Measure a gap between named surfaces along the same physical lines before and after meshing.

One line per input triangle on the first patch connects its centroid to the
nearest point on the opposing input patch. Find each meshed wall along that
line, in either direction from its reference point, within --reach times the
reference width. Missing hits remain in the area accounting. Distances use the
length units of the input surface. With --cells the same segments are traced
through internal faces and verified against owner/neighbour connectivity.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import vtk
from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray

from surface_fidelity import read_boundary, read_faces_flat, read_list

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS / 'mesher_mcp'))
sys.path.insert(0, str(TOOLS / 'schema'))
from geometry import read_any
from foamdict import load


def locator(points, offsets, labels, face_ids=None):
    used, local = np.unique(labels, return_inverse=True)
    vtk_points = vtk.vtkPoints()
    vtk_points.SetData(numpy_to_vtk(np.ascontiguousarray(points[used]), deep=True))
    cells = vtk.vtkCellArray()
    cells.SetData(numpy_to_vtkIdTypeArray(offsets.astype(np.int64), deep=True),
                  numpy_to_vtkIdTypeArray(local.astype(np.int64), deep=True))
    surface = vtk.vtkPolyData()
    surface.SetPoints(vtk_points)
    surface.SetPolys(cells)
    if face_ids is not None:
        originals = numpy_to_vtkIdTypeArray(np.ascontiguousarray(face_ids, dtype=np.int64), deep=True)
        originals.SetName("OriginalFace")
        surface.GetCellData().AddArray(originals)
    triangulate = vtk.vtkTriangleFilter()
    triangulate.SetInputData(surface)
    triangulate.Update()
    search = vtk.vtkStaticCellLocator()
    search.SetDataSet(triangulate.GetOutput())
    search.BuildLocator()
    return search


def wall_position(search, reference, direction, reach, tolerance):
    """Signed displacement of the closest crossing to the reference on this line."""
    distances = []
    cell = vtk.vtkGenericCell()
    for sign in (1, -1):
        fraction = vtk.reference(0.)
        hit = [0.] * 3
        if search.IntersectWithLine(reference, reference + sign * reach * direction,
                                    tolerance, fraction, hit, [0.] * 3,
                                    vtk.reference(0), vtk.reference(0), cell):
            distances.append(sign * reach * float(fraction))
    return min(distances, key=abs) if distances else None


def weighted_quantiles(values, area):
    order = np.argsort(values)
    cumulative = np.cumsum(area[order])
    qs = (0., .01, .05, .5, .95, .99, 1.)
    positions = np.searchsorted(cumulative, np.array(qs) * cumulative[-1])
    return {f'p{round(q*100)}': float(values[order[index]]) for q, index in zip(qs, positions)}


def measure(case, source_patch, opposing_patch, reach=4., mesh_source=None, mesh_opposing=None, cells=False,
            min_width_ratio=0., reference=None):
    case = Path(case)
    if reach <= 0 or not np.isfinite(reach):
        raise ValueError('Search reach must be positive and finite')
    mapped_names = (mesh_source or source_patch, mesh_opposing or opposing_patch)
    if source_patch == opposing_patch or mapped_names[0] == mapped_names[1]:
        raise ValueError('Select two distinct patches on each surface')
    if reference is None:
        settings = load(case / 'system/meshDict')
        names, vertices, triangles = read_any(case / settings['surfaceFile'])
        triangles = np.asarray(triangles, dtype=np.int64)
        faces, regions = triangles[:, :3], triangles[:, 3]
    else:
        names, vertices, faces, regions = reference
    vertices = np.asarray(vertices, dtype=float)
    source, opposing = [faces[regions == names.index(name)] for name in (source_patch, opposing_patch)]
    if not len(source) or not len(opposing):
        raise ValueError('Both input patches must have triangles')
    exact = locator(vertices, np.arange(len(opposing)+1)*3, opposing.ravel())
    poly_mesh = case / 'constant/polyMesh'
    offsets, labels = read_faces_flat(poly_mesh / 'faces')
    mesh_points = read_list(poly_mesh / 'points', 'points')
    patches = {name: (start, count) for name, start, count in read_boundary(poly_mesh / 'boundary')}
    searches = []
    for name in mapped_names:
        start, count = patches[name]
        if not count:
            raise ValueError(f'Mesh patch {name} is empty')
        bounds = offsets[start:start+count+1]
        searches.append(locator(mesh_points, bounds-bounds[0], labels[bounds[0]:bounds[-1]]))
    xyz = vertices[source]
    areas = np.linalg.norm(np.cross(xyz[:, 1] - xyz[:, 0], xyz[:, 2] - xyz[:, 0]), axis=1)/2
    widths, ratios, weights = [], [], []
    starts, ends, open_areas = [], [], []
    missing = dict(source=0., opposing=0., both=0., coincidentInput=0.)
    worst = None
    for point, area in zip(xyz.mean(axis=1), areas):
        if area <= 0:
            continue
        other = [0.] * 3
        dist2 = vtk.reference(0.)
        exact.FindClosestPoint(point, other, vtk.reference(0), vtk.reference(0), dist2)
        width = np.sqrt(float(dist2))
        if width <= np.finfo(float).eps * max(np.finfo(float).tiny, np.linalg.norm(point)):
            missing['coincidentInput'] += area
            continue
        direction = (other-point)/width
        tol = 1e-8 * width
        a = wall_position(searches[0], point, direction, reach * width, tol)
        b = wall_position(searches[1], np.asarray(other), direction, reach * width, tol)
        if a is None or b is None:
            key = 'both' if a is None and b is None else ('source' if a is None else 'opposing')
            missing[key] += area
            continue
        actual = width+b-a
        ratio = actual/width
        if cells and actual > 0 and ratio >= min_width_ratio:
            starts.append(point + a*direction)
            ends.append(np.asarray(other) + b*direction)
            open_areas.append(area)
        widths.append(width)
        ratios.append(ratio)
        weights.append(area)
        if worst is None or ratio < worst['ratio']:
            worst = dict(sourcePoint=point.tolist(), opposingPoint=other, referenceWidth=width,
                         meshedWidth=actual, ratio=float(ratio))
    total = areas.sum()
    if total <= 0:
        raise ValueError('Source patch has zero area')
    weights, ratios = np.asarray(weights), np.asarray(ratios)
    result = dict(source=source_patch, opposing=opposing_patch, meshPatches=list(mapped_names),
                  reachInGapWidths=reach,
                  inputTriangles=len(source), matchedTriangles=len(weights),
                  matchedAreaPct=100*weights.sum()/total,
                  missingAreaPct={k:100*v/total for k,v in missing.items()}, worst=worst)
    if len(weights):
        result.update(referenceWidthOnMatchedLines=weighted_quantiles(np.asarray(widths), weights),
                      meshedToReferenceWidth=weighted_quantiles(ratios, weights),
                      invertedOrClosedAreaPct=100*weights[ratios<=0].sum()/total,
                      belowHalfWidthAreaPct=100*weights[ratios<.5].sum()/total,
                      aboveDoubleWidthAreaPct=100*weights[ratios>2].sum()/total)
    if cells and open_areas:
        from gap_cell_walk import measure_cells
        ranges = [range(start, start+count) for start, count in (patches[name] for name in mapped_names)]
        result["fluidCells"] = measure_cells(poly_mesh, mesh_points, offsets, labels, starts, ends,
                                             open_areas, ranges, total, locator)
    return result


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('case', type=Path)
    ap.add_argument('source_patch')
    ap.add_argument('opposing_patch')
    ap.add_argument('--reach', type=float, default=4.)
    ap.add_argument('--mesh-source', help='Name on the written mesh when the source patch was renamed')
    ap.add_argument('--mesh-opposing', help='Name on the written mesh when the opposing patch was renamed')
    ap.add_argument('--cells', action='store_true', help='Count connected volume cells on open, matched segments')
    args = ap.parse_args()
    if args.reach <= 0:
        ap.error('--reach must be positive')
    print(json.dumps(measure(args.case, args.source_patch, args.opposing_patch, args.reach, args.mesh_source,
                             args.mesh_opposing, args.cells), indent=2))
