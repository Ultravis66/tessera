#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""A picture of a mesh cut by a plane: every face's line in the plane, wall faces in red, the surface in blue.

    tools/summary/mesh_slice.py <case> <out.png> --origin x y z --normal x y z --u x y z --box umin umax vmin vmax [--prefix rotor]

u: the horizontal direction in the picture (in the plane); v = normal x u."""
import argparse
import re
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'preprocess'))
from layer_report import Mesh  # noqa: E402
import surface as G  # noqa: E402


def cut_polys(P, polys, o, n, u, v, box):
    """Segments where polygons (lists of point ids) cross the plane, as (u, v) pairs."""
    d = (P - o) @ n
    U, W = (P - o) @ u, (P - o) @ v
    segs = []
    for ids in polys:
        dd = d[ids]
        if dd.min() > 0 or dd.max() < 0:
            continue
        pts = []
        k = len(ids)
        for i in range(k):
            a, b = ids[i], ids[(i + 1) % k]
            da, db = d[a], d[b]
            if (da > 0) != (db > 0):
                t = da / (da - db)
                pts.append((U[a] + t * (U[b] - U[a]), W[a] + t * (W[b] - W[a])))
        if len(pts) >= 2:
            p0, p1 = pts[0], pts[1]
            if max(p0[0], p1[0]) < box[0] or min(p0[0], p1[0]) > box[1] or max(p0[1], p1[1]) < box[2] or min(p0[1], p1[1]) > box[3]:
                continue
            segs.append((p0, p1))
    return segs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('case'); ap.add_argument('out')
    ap.add_argument('--origin', nargs=3, type=float, required=True)
    ap.add_argument('--normal', nargs=3, type=float, required=True)
    ap.add_argument('--u', nargs=3, type=float, required=True)
    ap.add_argument('--box', nargs=4, type=float, required=True)
    ap.add_argument('--prefix', default='rotor')
    ap.add_argument('--title', default='')
    a = ap.parse_args()
    o = np.array(a.origin); n = np.array(a.normal); n /= np.linalg.norm(n)
    u = np.array(a.u); u -= (u @ n) * n; u /= np.linalg.norm(u); v = np.cross(n, u)
    case = Path(a.case)
    m = Mesh(str(case))
    # only faces near the box: by face centre
    fc = m.fCentre - o
    fu, fv, fd = fc @ u, fc @ v, fc @ n
    size = max(a.box[1] - a.box[0], a.box[3] - a.box[2])
    near = (np.abs(fd) < 0.5 * size) & (fu > a.box[0] - 0.3 * size) & (fu < a.box[1] + 0.3 * size) & (fv > a.box[2] - 0.3 * size) & (fv < a.box[3] + 0.3 * size)
    wall = np.zeros(m.nFaces, bool)
    for q in m.patches:
        if q['name'].startswith(a.prefix):
            wall[q['start']:q['start'] + q['n']] = True
    idx = np.where(near)[0]
    inner = cut_polys(m.P, [m.face_points(f) for f in idx if not wall[f]], o, n, u, v, a.box)
    walls = cut_polys(m.P, [m.face_points(f) for f in idx if wall[f]], o, n, u, v, a.box)
    md = (case / 'system' / 'meshDict').read_text()
    sf = re.search(r'surfaceFile\s+"?([^";\s]+)', md).group(1)
    g = G.Model.load(case / sf)
    names = [p['name'] for p in g.patches]
    keep = np.array([names[i].startswith(a.prefix) for i in g.R])
    surf = cut_polys(np.asarray(g.P, float), [t for t in np.asarray(g.T)[keep]], o, n, u, v, a.box)
    fig, ax = plt.subplots(figsize=(11, 11 * (a.box[3] - a.box[2]) / (a.box[1] - a.box[0])))
    ax.add_collection(LineCollection(inner, colors='0.35', linewidths=0.5))
    ax.add_collection(LineCollection(surf, colors='tab:blue', linewidths=3.0, alpha=0.45))
    ax.add_collection(LineCollection(walls, colors='red', linewidths=1.4))
    ax.set_xlim(a.box[0], a.box[1]); ax.set_ylim(a.box[2], a.box[3]); ax.set_aspect('equal')
    ax.set_title(a.title or '%s: grey cell faces, red the mesh wall, blue the surface' % case.name, fontsize=10)
    fig.tight_layout(); fig.savefig(a.out, dpi=110)
    print('wrote', a.out, len(inner), 'inner', len(walls), 'wall', len(surf), 'surface segments')


if __name__ == '__main__':
    main()
