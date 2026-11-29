#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""A NACA four-digit section extruded along z as a clean closed solid (for booleans in the pre-processor):
patches upper, lower and tip (the two end caps). The caps use the outline's points only, so every edge is
shared by exactly two triangles.

    tools/validation/wing_solid.py out.stl [--z0 -0.6] [--z1 0.6] [--thickness 0.12] [--chord 1] [--n 160] [--dz 0.02]
"""
import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'preprocess'))
import geom  # noqa: E402
from surface import Model  # noqa: E402


def wing(z0, z1, thickness=0.12, chord=1.0, n=160, dz=0.02):
    pts, le = geom.naca4(thickness, n, chord, 0.0, False)
    pts = np.asarray(pts, float)
    m = len(pts)
    area = 0.5 * np.sum(pts[:, 0] * np.roll(pts[:, 1], -1) - np.roll(pts[:, 0], -1) * pts[:, 1])
    ccw = area > 0
    k = max(1, int(round((z1 - z0) / dz)))
    zs = np.linspace(z0, z1, k + 1)
    P = np.vstack([np.column_stack([pts, np.full(m, z)]) for z in zs])
    T = []
    for j in range(k):
        for i in range(m):
            a, b = j * m + i, j * m + (i + 1) % m
            c, d = a + m, b + m
            r = 0 if i < le else 1
            # outward normals for a counter-clockwise outline
            T += [(a, b, d, r), (a, d, c, r)] if ccw else [(a, d, b, r), (a, c, d, r)]
    order = list(range(m)) if ccw else list(range(m))[::-1]
    cap = geom._ear_clip([tuple(p) for p in pts], order)
    for a, b, c in cap:
        T.append((a, c, b, 2))                                   # z0 cap looks down
        T.append((k * m + a, k * m + b, k * m + c, 2))           # z1 cap looks up
    T = np.asarray(T, np.int64)
    return Model(P, T[:, :3], T[:, 3], [{'name': 'upper', 'type': 'wall'}, {'name': 'lower', 'type': 'wall'},
                                        {'name': 'tip', 'type': 'wall'}])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('out')
    ap.add_argument('--z0', type=float, default=-0.6); ap.add_argument('--z1', type=float, default=0.6)
    ap.add_argument('--thickness', type=float, default=0.12); ap.add_argument('--chord', type=float, default=1.0)
    ap.add_argument('--n', type=int, default=160); ap.add_argument('--dz', type=float, default=0.02)
    a = ap.parse_args()
    m = wing(a.z0, a.z1, a.thickness, a.chord, a.n, a.dz)
    m.write(a.out)
    c = m.checks()
    print('%s: %d triangles, checks %s' % (a.out, len(m.T), c))
    if c['openEdges'] or c['nonManifoldEdges']:
        sys.exit('not a clean closed surface')


if __name__ == '__main__':
    main()
