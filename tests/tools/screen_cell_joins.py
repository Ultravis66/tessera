#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Screen two-cell joins on a written serial mesh after meshFaceTets.

Each trial removes all interfaces between one pair of cells. It leaves the
wall fixed and recomputes the polyhedral centre. All trials are independent.
The test uses signed volumes only, ignoring small positive quality margins.
It skips named subsets and mesh-wide topology checks. Survivors still require
the full repair and native written-mesh validation.
"""

import argparse
import csv
from pathlib import Path
import sys

import numpy as np

from trace_wall_offsets import Cells


FIELDS = ('a', 'b', 'removed_failures', 'faces', 'wall', 'spacing', 'fan', 'base',
          'new_bad', 'bad', 'angle', 'weight', 'skew', 'shell')


def centre(mesh, faces):
    fc = np.array([mesh.geometry[f][0] for f, _, _, _ in faces])
    areas = np.array([sign*mesh.geometry[f][1] for f, _, sign, _ in faces])
    ref = fc.mean(axis=0)
    h = np.einsum('ij,ij->i', fc-ref, areas)
    if not h.sum() > 0:
        raise ValueError('A shell has nonpositive volume')
    return ref + .75*(h @ (fc-ref))/h.sum(), h.sum()/3


def signs(points, origin, centres, orientation):
    """Check the face-centre fan and every common vertex base on both sides."""
    vectors = points-origin
    normal = np.cross(vectors, np.roll(vectors, -1, axis=0))
    fan = np.all((normal @ (origin-centres).T)*orientation > 0)
    for j in range(len(points)):
        v = np.roll(points, -j, axis=0)-points[j]
        normal = np.cross(v[1:-1], v[2:])
        if np.all((normal @ (points[j]-centres).T)*orientation > 0):
            return fan, True
    return fan, False


def closed(rings):
    """Check that each vertex link is a single cycle on a sphere."""
    links = {}
    sides = 0
    for ring in rings:
        sides += len(ring)
        if len(ring) < 3 or len(set(ring)) != len(ring):
            return False
        for i, vertex in enumerate(ring):
            edges = links.setdefault(vertex, {})
            if ring[i-1] in edges:
                return False
            edges[ring[i-1]] = ring[(i+1) % len(ring)]
    if len(rings) < 4 or 2*(len(links)+len(rings)-2) != sides:
        return False
    for edges in links.values():
        start = next(iter(edges))
        v = start
        for j in range(len(edges)):
            if v not in edges or (j and v == start):
                return False
            v = edges[v]
        if v != start:
            return False
    return True


def skew(x, adjacent, normal, origin, points):
    """Use the mesher's projected skew vector and local face width."""
    offset = origin-x
    gap = normal @ offset
    delta = normal*gap if adjacent is None else adjacent-x
    if normal @ delta <= 0:
        return np.inf
    error = offset-delta*(gap/(normal @ delta))
    magnitude = np.linalg.norm(error)
    if not magnitude:
        return 0.
    width = (.4 if adjacent is None else .2)*np.linalg.norm(delta)
    return magnitude/max(width, np.max(np.abs((points-origin) @ (error/magnitude))))


def measure(mesh, cells, failed, cc):
    outer = [(f, d, sign, c) for c in cells for f, d, sign in mesh.shell[c] if d not in cells]
    proposed, vol = centre(mesh, outer)
    original = sum(mesh.volumes[c] for c in cells)
    if not abs(vol-original) <= 1e-6*original:
        raise ValueError('Join does not conserve volume')
    count = dict.fromkeys(FIELDS[4:], 0)
    for f, d, sign, c in outer:
        origin, vec, points = mesh.geometry[f]
        normal = sign*vec/np.linalg.norm(vec)
        old_gap = normal @ (origin-cc[c])
        gap = normal @ (origin-proposed)
        if d < 0:
            count['wall'] += 1
            count['spacing'] += int(not .8*old_gap <= gap <= 1.2*old_gap)
            centres = np.array([proposed])
        else:
            centres = np.array([proposed, cc[d]])

            def cosine(x):
                delta = cc[d]-x
                return normal @ delta/np.linalg.norm(delta)

            bound = min(cosine(cc[c]), np.cos(np.deg2rad(70)))
            count['angle'] += int(cosine(proposed)+1e-10 < bound)
            adjacent = abs(normal @ (cc[d]-origin))

            def weight(x):
                return min(abs(x), adjacent)/(abs(x)+adjacent+1e-300)

            count['weight'] += int(weight(gap)+1e-12 < min(weight(old_gap), .05))
        other = cc[d] if d >= 0 else None
        old = skew(cc[c], other, normal, origin, points)
        new = skew(proposed, other, normal, origin, points)
        count['skew'] += int(new > max(3.5, old)+1e-9)
        orientation = sign*np.array([1, -1][:len(centres)])
        fan, base = signs(points, origin, centres, orientation)
        count['fan'] += int(not fan)
        count['base'] += int(not base)
        count['bad'] += int(not (fan and base))
        count['new_bad'] += int(not (fan and base) and f not in failed)
    return count


def screen(case):
    with (case/'faceTetFailures.csv').open() as stream:
        failed = {int(r['face']): r for r in csv.DictReader(stream)}
    pairs = {}
    for i, r in failed.items():
        if r['patch'] == 'internal':
            k = tuple(sorted([int(r['owner']), int(r['neighbour'])]))
            pairs.setdefault(k, []).append(i)
    if not pairs:
        return
    mesh = Cells(case)
    touched = {c for group in pairs for c in group}
    mesh.collect(touched)
    neighbours = {d for c in touched for _, d, _ in mesh.shell[c] if d >= 0}
    mesh.collect(neighbours)
    cc = {c: centre(mesh, [(f, d, s, c) for f, d, s in mesh.shell[c]])[0]
          for c in touched | neighbours}
    for pair, faces in pairs.items():
        for f in faces:
            saved = np.array([float(failed[f][k]) for k in 'xyz'])
            if (sorted((mesh.owner[f], mesh.neighbour[f])) != list(pair)
                    or np.linalg.norm(saved-mesh.geometry[f][0]) > 1e-9):
                raise ValueError('Failure list and written mesh disagree at face %d' % f)
        result = measure(mesh, pair, failed, cc)
        rings = [mesh.labels[mesh.offsets[f]:mesh.offsets[f+1]][::sign]
                 for c in pair for f, d, sign in mesh.shell[c] if d not in pair]
        result['shell'] = int(not closed(rings))
        yield dict(a=pair[0], b=pair[1], removed_failures=len(faces),
                   faces=' '.join(map(str, faces)), **result)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', type=Path)
    args = parser.parse_args()
    writer = csv.DictWriter(sys.stdout, fieldnames=FIELDS, lineterminator='\n')
    writer.writeheader()
    writer.writerows(screen(args.case))
