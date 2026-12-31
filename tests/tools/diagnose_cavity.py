#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Screen failed faces for repairs that could keep their polygons fixed.

Run with Python, NumPy and SciPy on a serial case after meshFaceTets.
Print one CSV record per failed face. This read-only diagnostic relaxes the
problem by allowing independent cell centres, ignoring quality magnitudes
and testing common bases only on the failed face under consideration.
A successful trial gives no guarantee about a realizable mesh or CFD.
"""

import argparse
import csv
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tools/summary'))
from layer_report import polygon_geometry, read_faces_flat, read_labels, read_list  # noqa: E402

FIELDS = ('face', 'patch', 'vertices', 'centre', 'base', 'fixed_panels', 'wall_alone')


def clearance(planes):
    """Maximize minimum signed distance in units of local cell radius.

    Each row holds a unit normal, a 1 for a triangle or 0 for a wall
    spacing constraint, and the available distance. Bound the objective
    above one radius so a single flat wall cannot make it unbounded.
    """
    a, b = planes[:, :4], planes[:, 4]
    result = linprog([0, 0, 0, -1], a, b, bounds=[(None, None)] * 3 + [(None, 1)],
                     method='highs', options={'primal_feasibility_tolerance': 1e-9,
                                              'dual_feasibility_tolerance': 1e-9})
    if not result.success:
        return 'uncertain'
    if result.x[3] > 1e-7 and np.max(a @ result.x - b) < 1e-8:
        return 'clearance'
    # A nonnegative combination with cancelling normals bounds the
    # attainable margin above by the same combination of the offsets.
    dual = -result.ineqlin.marginals
    if (dual.min() >= -1e-9 and dual @ b < -1e-7
            and np.max(abs(dual @ a - [0, 0, 0, 1])) < 1e-8):
        return 'incompatible'
    return 'uncertain'


def planes(triangles, offsets, centre, scale):
    lengths = np.linalg.norm(triangles, axis=1)
    if np.any(lengths <= 1e-13 * scale**2):
        return None
    normal = triangles / lengths[:, None]
    height = (normal * (offsets - centre)).sum(axis=1) / scale
    return np.column_stack((normal, np.ones(len(normal)), height))


def classify_bases(vertices, sides):
    """Both cells need the same vertex as the base of the triangulation."""
    if any(panel is None for _, _, _, panel in sides):
        return 'uncertain'
    unknown = False
    for start in range(len(vertices)):
        v = np.roll(vertices, -start, axis=0)
        tri = np.cross(v[1:-1] - v[0], v[2:] - v[0])
        decisions = []
        for sign, centre, scale, panel in sides:
            base = planes(sign * tri, v[0], centre, scale)
            decision = 'uncertain' if base is None else clearance(np.vstack((panel, base)))
            decisions.append(decision)
            if decision == 'incompatible':
                break
        if 'incompatible' not in decisions:
            if 'uncertain' not in decisions:
                return 'clearance'
            unknown = True
    return 'uncertain' if unknown else 'incompatible'


def constraints(index, sign, wall, area, fc, fan, offset):
    """Construct the fan tests and the same wall distance band as a refill."""
    p, n = fc[index], area[index] * sign[:, None]
    avg = p.mean(axis=0)
    height = ((p - avg) * n).sum(axis=1)
    if not height.sum() > 0:
        raise ValueError('A cell has nonpositive volume')
    centre = .75 * (height @ p) / height.sum() + .25 * avg
    scale = np.linalg.norm(p - centre, axis=1).max()
    blocks = {}
    for i, sg, boundary, normal in zip(index, sign, wall, n):
        block = planes(sg * fan[offset[i]:offset[i + 1]], fc[i], centre, scale)
        if boundary and block is not None:
            # Wall constraints bound normal displacement in both directions.
            if np.linalg.norm(normal) <= 1e-13 * scale**2:
                block = None
            else:
                unit = normal / np.linalg.norm(normal)
                limit = .2 * (unit @ (fc[i] - centre)) / scale
                band = (np.r_[unit, 0, limit], np.r_[-unit, 0, limit])
                block = np.vstack((block, *band)) if limit > 0 else None
        blocks[i] = block
    full = None if any(x is None for x in blocks.values()) else np.vstack(list(blocks.values()))
    return centre, scale, full, blocks


def diagnose(case):
    case = Path(case)
    with (case / 'faceTetFailures.csv').open() as stream:
        rows = {int(row['face']): row for row in csv.DictReader(stream)}
    if not rows:
        return
    mesh = case / 'constant/polyMesh'
    owner, neighbour = (read_labels(mesh / key) for key in ('owner', 'neighbour'))
    # Native writers may include a -1 neighbour for every boundary face.
    boundary = np.count_nonzero(neighbour >= 0)
    if np.any(neighbour[boundary:] != -1):
        raise ValueError('Invalid internal face range')
    neighbour = neighbour[:boundary]
    adjacent = {}
    for face, row in rows.items():
        other = int(neighbour[face]) if face < boundary else -1
        if ((int(row['owner']), int(row['neighbour'])) != (owner[face], other)
                or (row['patch'] == 'internal') != (other >= 0)):
            raise ValueError('Failure list and cell labels disagree on face %d' % face)
        adjacent[owner[face]] = []
        if other >= 0:
            adjacent[other] = []

    # Use the existing readers for all ASCII and binary variants. Compute
    # geometry only for the cells touching a failed face.
    touched = np.zeros(1 + max(owner.max(), neighbour.max(initial=-1)), dtype=bool)
    touched[list(adjacent)] = True
    use = touched[owner]
    use[:boundary] |= touched[neighbour]
    faces = np.flatnonzero(use)
    points = read_list(mesh / 'points', 'points')
    off, labels = read_faces_flat(mesh / 'faces')
    rings = [labels[off[f]:off[f + 1]] for f in faces]
    offset = np.r_[0, np.cumsum(list(map(len, rings)))]
    ids = np.concatenate(rings)
    vertices = {f: points[ring] for f, ring in zip(faces, rings) if f in rows}
    del off, labels, rings
    fc, area = polygon_geometry(points, offset, ids, 0, len(faces), area_centres=True)
    for i, f in enumerate(faces):
        if f in rows:
            centre = np.array([float(rows[f][axis]) for axis in 'xyz'])
            if np.linalg.norm(area[i]) > 1e-25 and np.linalg.norm(centre - fc[i]) > 1e-9:
                raise ValueError('Failure list and mesh disagree on face %d' % f)
            fc[i] = centre
        if owner[f] in adjacent:
            adjacent[owner[f]].append((i, 1))
        if f < boundary and neighbour[f] in adjacent:
            adjacent[neighbour[f]].append((i, -1))
    pos = points[ids]
    nxt = np.arange(1, len(ids) + 1)
    nxt[offset[1:] - 1] = offset[:-1]
    mid = np.repeat(fc, np.diff(offset), axis=0)
    fan = np.cross(pos - mid, pos[nxt] - mid)
    sides = {f: [] for f in rows}
    walls = {}
    for cell in adjacent.values():
        index, sign = np.array(cell).T
        centre, scale, full, blocks = constraints(index, sign, faces[index] >= boundary, area, fc, fan, offset)
        for i, sg in cell:
            f = faces[i]
            if f in rows:
                sides[f].append((sg, centre, scale, full))
                if f >= boundary:
                    walls[f] = [(sg, centre, scale, blocks[i])]
    for f, row in rows.items():
        fixed = classify_bases(vertices[f], sides[f])
        wall = ''
        if f in walls:
            wall = fixed if fixed == 'clearance' else classify_bases(vertices[f], walls[f])
        yield dict(face=f, patch=row['patch'], vertices=len(vertices[f]), centre=row['centreFailure'],
                   base=row['baseFailure'], fixed_panels=fixed, wall_alone=wall)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', type=Path)
    args = parser.parse_args()
    writer = csv.DictWriter(sys.stdout, fieldnames=FIELDS, lineterminator='\n')
    writer.writeheader()
    writer.writerows(diagnose(args.case))
