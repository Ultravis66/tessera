#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Generate a diagnostic STL for a *copy* of blade_on_hub_seam.

The default splits the two cap triangles at the existing side vertices.
--stitch-hub also moves the four corners of the hub opening to the
corresponding blade-foot corners and subdivides the two long rim edges.
--orient-outward additionally corrects the winding of the stitched shell.
This is a controlled comparison on this particular input only.
"""
import argparse
from collections import defaultdict
from pathlib import Path
import sys

import numpy as np


def read(source):
    result = defaultdict(list)
    for line in source.read_text().splitlines():
        words = line.split()
        if words and words[0] == 'solid':
            patch, points = words[1], []
        if words and words[0] == 'vertex':
            points.append(tuple(map(float, words[1:])))
            if len(points) == 3:
                result[patch].append(tuple(points))
                points = []
    return result


def boundaries(surfaces):
    edges = defaultdict(list)
    for name, tris in surfaces.items():
        for v in tris:
            for a, b in zip(v, v[1:] + v[:1]):
                edges[tuple(sorted((a, b)))].append(name)
    assert all(len(tags) in (1, 2) for tags in edges.values())
    return [(edge, tags[0]) for edge, tags in edges.items() if len(tags) == 1]


def divide(triangle, corners):
    # Keep winding. On each of the two selected triangles exactly one
    # long edge is shared with five collinear side edges.
    for i in range(3):
        a, b, c = triangle[i:] + triangle[:i]
        if a not in corners or b not in corners:
            continue
        edge = np.subtract(b, a)
        if abs(np.linalg.norm(edge) - 0.040) > 1e-8:
            continue
        order = []
        for p in corners:
            t = np.subtract(p, a) @ edge / (edge @ edge)
            if -1e-9 <= t <= 1+1e-9 and np.linalg.norm(p - (a + t*edge)) < 1e-9:
                order.append((t, p))
        row = [p for t, p in sorted(order)]
        assert len(row) == 6 and row[0] == a and row[-1] == b
        return [(u, v, c) for u, v in zip(row, row[1:])]
    return [triangle]


def generate(source, stitch):
    parts = read(source)
    initial = boundaries(parts)
    assert len(initial) == 28
    blade = {p for edge, patch in initial if patch == 'blade' for p in edge}
    top = {p for p in blade if p[2] == 0.025}
    bottom = {p for p in blade if p[2] == 0.0}
    assert len(top) == len(bottom) == 12
    parts['blade'] = [g for tri in parts['blade'] for g in divide(tri, top)]
    assert len(boundaries(parts)) == 16
    if stitch:
        rim = {p for edge, patch in initial if patch == 'hub' for p in edge}
        match = {p: min(bottom, key=lambda q: np.linalg.norm(np.subtract(q, p))) for p in rim}
        assert len(rim) == len(set(match.values())) == 4
        for p, q in match.items():
            assert 28e-6 < np.linalg.norm(np.subtract(q, p)) < 29e-6
        hub = [tuple(match.get(v, v) for v in tri) for tri in parts['hub']]
        parts['hub'] = [g for tri in hub for g in divide(tri, bottom)]
        assert not boundaries(parts)
    return parts


def orient(parts):
    # The fluid is inside the box and outside the blade. In this
    # fixture, the blade, bottom wall, inlet and +y side are reversed.
    result = defaultdict(list)
    edges = defaultdict(list)
    volume = 0
    for name, triangles in parts.items():
        for a, b, c in triangles:
            if name in ('blade', 'hub', 'inlet') or (name == 'sides' and a[1] > 0.059):
                b, c = c, b
            tri = (a, b, c)
            result[name].append(tri)
            volume += np.dot(a, np.cross(b, c))/6
            for u, v in zip(tri, tri[1:] + tri[:1]):
                edges[tuple(sorted((u, v)))].append(u < v)
    assert all(sorted(turns) == [False, True] for turns in edges.values())
    assert abs(volume - (0.1*0.06*0.05 - 0.04*0.004*0.025)) < 1e-12
    return result


def write(parts, stream):
    for name, triangles in parts.items():
        print('solid', name, file=stream)
        for tri in triangles:
            print(' facet normal 0 0 0\n  outer loop', file=stream)
            for p in tri:
                print('   vertex', *p, file=stream)
            print('  endloop\n endfacet', file=stream)
        print('endsolid', name, file=stream)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--stitch-hub', action='store_true')
    ap.add_argument('--orient-outward', action='store_true',
                    help='also stitch the hub and orient every triangle out of the fluid')
    args = ap.parse_args()
    src = Path(__file__).resolve().parents[1]/'regression/cases/blade_on_hub_seam/constant/geom.stl'
    parts = generate(src, args.stitch_hub or args.orient_outward)
    write(orient(parts) if args.orient_outward else parts, sys.stdout)
