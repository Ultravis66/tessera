#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Writes constant/geom.fms of this case: the inside of a cylinder along x (radius 0.35, length 0.5, 128
segments) with three patches: the curved wall, and the two flat ends as patches of their own. The points of
each rim are NOT exactly in their end's plane: they are up to 1e-6 off it (as the points of a surface from a
CAD export are), by a fixed pattern. The centres of the end discs are in the planes."""
import math
from pathlib import Path

N, R, X = 128, 0.35, 0.25
pts, tris, edges = [], [], []
for i in range(N):
    a = 2 * math.pi * i / N
    for s in (-1, 1):
        pts.append((s * X + 1e-6 * math.sin(7.0 * i + (1.3 if s > 0 else 0.0)), R * math.sin(a), R * math.cos(a)))
lo, hi = len(pts), len(pts) + 1
pts += [(-X, 0.0, 0.0), (X, 0.0, 0.0)]
for i in range(N):
    j = (i + 1) % N
    a0, b0, a1, b1 = 2 * i, 2 * i + 1, 2 * j, 2 * j + 1
    tris += [((a0, a1, b1), 0), ((a0, b1, b0), 0), ((lo, a1, a0), 1), ((hi, b0, b1), 2)]
    edges += [(a0, a1), (b0, b1)]
out = ['3\n(\n\nwall\nwall\n\nendA\npatch\n\nendB\npatch\n)\n\n', '%d\n(\n' % len(pts)]
out += ['(%.12g %.12g %.12g)\n' % p for p in pts]
out += [')\n\n\n%d\n(\n' % len(tris)]
out += ['((%d %d %d) %d)\n' % (t + (r,)) for t, r in tris]
out += [')\n\n\n%d\n(\n' % len(edges)]
out += ['(%d %d)\n' % e for e in edges]
out += [')\n\n0()\n0()\n0()\n']
(Path(__file__).resolve().parent / 'constant' / 'geom.fms').write_text(''.join(out))
