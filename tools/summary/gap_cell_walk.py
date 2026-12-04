# SPDX-License-Identifier: GPL-3.0-or-later
"""Trace straight physical gap segments through the written owner/neighbour topology."""
from collections import Counter

import numpy as np
import vtk
from scipy.spatial import cKDTree

from layer_report import read_labels


def local_faces(points, offsets, labels, starts, ends, pad):
    """Select every polygon that can touch one of the segments.

    A polygon lies inside the sphere around the centre of its bounding box, a segment inside
    the sphere around its midpoint, so a polygon is kept when the two spheres meet. The box
    around the whole bundle is not enough of a filter: for a curved gap, such as a blade tip
    under a casing, it holds most of the mesh.
    """
    starts, ends = np.asarray(starts, dtype=float), np.asarray(ends, dtype=float)
    middles = (starts + ends)/2
    reach = np.linalg.norm(ends - starts, axis=1).max()*(.5 + 1e-5) + np.linalg.norm(pad)
    low = np.minimum(starts, ends).min(axis=0) - pad
    high = np.maximum(starts, ends).max(axis=0) + pad
    tree = cKDTree(middles)
    chunks = []
    for start in range(0, len(offsets)-1, 100000):
        stop = min(start+100000, len(offsets)-1)
        bounds = offsets[start:stop+1]
        xyz = points[labels[bounds[0]:bounds[-1]]]
        local = bounds[:-1] - bounds[0]
        top = np.maximum.reduceat(xyz, local, axis=0)
        bottom = np.minimum.reduceat(xyz, local, axis=0)
        near = np.flatnonzero(np.all((top >= low) & (bottom <= high), axis=1))
        if not len(near):
            continue
        radius = np.linalg.norm(top[near] - bottom[near], axis=1)/2
        distance, _ = tree.query((top[near] + bottom[near])/2)
        chunks.append(start + near[distance <= radius + reach])
    return np.concatenate(chunks) if chunks else np.zeros(0, dtype=np.int64)


def trace(search, start, end, owners, neighbours, first_patch, last_patch):
    """Return the count only for an ordered, connected path between the two named faces."""
    delta = end-start
    length = np.linalg.norm(delta)
    if length == 0:
        return 'closed'
    # Extend both endpoints so the wall intersections survive VTK roundoff.
    lo = start - delta*1e-6
    hi = end + delta*1e-6
    tol = max(length*1e-9, 32*np.finfo(float).eps*np.max(np.abs([lo,hi])))
    poly = search.GetDataSet()
    face_ids = poly.GetCellData().GetArray('OriginalFace')
    triangles = vtk.vtkIdList()
    search.FindCellsAlongLine(lo, hi, tol, triangles)
    hits = {}
    for i in range(triangles.GetNumberOfIds()):
        triangle = triangles.GetId(i)
        fraction = vtk.reference(0.)
        if poly.GetCell(triangle).IntersectWithLine(lo, hi, tol, fraction,
                [0.]*3, [0.]*3, vtk.reference(0)):
            face = int(face_ids.GetValue(triangle))
            t = float(fraction)
            if face in hits and abs(hits[face]-t)*length > tol:
                return 'foldedFace'
            hits[face] = t
    ordered = sorted(hits, key=hits.get)
    if len(ordered) < 2 or ordered[0] not in first_patch or ordered[-1] not in last_patch:
        return 'wallEndpointMismatch'
    if any((hits[b]-hits[a])*length <= tol for a,b in zip(ordered,ordered[1:])):
        return 'edgeOrVertexIntersection'
    cell = owners[ordered[0]]
    count = 1
    for face in ordered[1:-1]:
        if face >= len(neighbours):
            return 'interveningBoundary'
        owner, neighbour = owners[face], neighbours[face]
        if owner == cell:
            cell = neighbour
        elif neighbour == cell:
            cell = owner
        else:
            return 'disconnectedCrossings'
        count += 1
    return int(count) if cell == owners[ordered[-1]] else 'disconnectedCrossings'


def measure_cells(poly_mesh, points, offsets, labels, starts, ends, areas, patch_ranges,
                  total_area, make_locator):
    owners = read_labels(poly_mesh/'owner')
    neighbours = read_labels(poly_mesh/'neighbour')
    if len(neighbours) and neighbours[-1] < 0:
        neighbours = neighbours[:np.flatnonzero(neighbours < 0)[0]]
    pad = np.max(np.abs(np.asarray(ends)-starts),axis=0)*2e-6 + np.finfo(float).eps
    faces = local_faces(points, offsets, labels, starts, ends, pad)
    sizes = offsets[faces+1]-offsets[faces]
    bounds = np.r_[0, np.cumsum(sizes)]
    # Pack the selected polygons without retaining the full volume as a VTK dataset.
    indices = np.repeat(offsets[faces]-bounds[:-1], sizes) + np.arange(bounds[-1])
    search = make_locator(points, bounds, labels[indices], faces)
    histogram = Counter()
    errors = Counter()
    successes = 0
    suspect = []
    for start, end, area in zip(starts, ends, areas):
        result = trace(search, start, end, owners, neighbours, *patch_ranges)
        if isinstance(result,int):
            histogram[result] += area
            successes += 1
        else:
            errors[result] += area
            suspect.append(dict(reason=result, start=start.tolist(), end=end.tolist(),
                                sourceAreaPct=100*area/total_area))
    return dict(connectedLines=successes, attemptedLines=len(areas),
                connectedAreaPct=100*sum(histogram.values())/total_area,
                cellsAcrossByAreaPct={n:100*a/total_area for n,a in sorted(histogram.items())},
                indeterminateAreaPct={key:100*a/total_area for key,a in errors.items()},
                largestIndeterminateLines=sorted(suspect,key=lambda row: -row['sourceAreaPct'])[:10])
