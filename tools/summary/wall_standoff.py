#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""How far the wall of a mesh stands off the surface it was meshed from.

    tools/summary/wall_standoff.py <case> <patch prefix> [--vtk out.vtk] [--tol metres]

For every boundary face of the patches whose name starts with the prefix: the distance of its centre and of its
points from the geometry's surface (constant/geometry.fms or the meshDict's surfaceFile), and the angle between the
face's normal and the surface's at the nearest point. Reports the faces that stand off by more than tol, grouped
into connected spots, with the area of each and where it is."""
import argparse
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'preprocess'))
from layer_report import Mesh  # noqa: E402
import surface as G  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('case')
    ap.add_argument('prefix')
    ap.add_argument('--tol', type=float, default=0.0)
    ap.add_argument('--vtk')
    ap.add_argument('--spots', type=int, default=12)
    a = ap.parse_args()
    case = Path(a.case)
    md = (case / 'system' / 'meshDict').read_text()
    sf = re.search(r'surfaceFile\s+"?([^";\s]+)', md).group(1)
    model = G.Model.load(case / sf)
    V, T = np.asarray(model.P, float), np.asarray(model.T, int)
    names = [p['name'] if isinstance(p, dict) else p[0] for p in model.patches]
    pid = np.asarray(model.R, int)
    keep = np.array([names[i].startswith(a.prefix) for i in pid])
    import vtk
    from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray
    pts = vtk.vtkPoints(); pts.SetData(numpy_to_vtk(V, deep=True))
    Tk = T[keep]
    cells = vtk.vtkCellArray()
    conn = np.column_stack([np.full(len(Tk), 3), Tk]).astype(np.int64).ravel()
    cells.SetCells(len(Tk), numpy_to_vtkIdTypeArray(conn, deep=True))
    pd = vtk.vtkPolyData(); pd.SetPoints(pts); pd.SetPolys(cells)
    loc = vtk.vtkStaticCellLocator(); loc.SetDataSet(pd); loc.BuildLocator()
    tn = np.cross(V[Tk[:, 1]] - V[Tk[:, 0]], V[Tk[:, 2]] - V[Tk[:, 0]])
    tn /= np.maximum(np.linalg.norm(tn, axis=1), 1e-300)[:, None]

    def nearest(X):
        d = np.empty(len(X)); tri = np.empty(len(X), int); cp = [0.0, 0.0, 0.0]
        cid = vtk.reference(0); sid = vtk.reference(0); d2 = vtk.reference(0.0)
        for i, x in enumerate(X):
            loc.FindClosestPoint(x, cp, cid, sid, d2)
            d[i] = np.sqrt(d2.get()); tri[i] = cid.get()
        return d, tri

    m = Mesh(str(case))
    faces = np.concatenate([np.arange(q['start'], q['start'] + q['n']) for q in m.patches if q['name'].startswith(a.prefix)])
    area = np.linalg.norm(m.fArea[faces], axis=1)
    fn = m.fArea[faces] / np.maximum(area, 1e-300)[:, None]
    dc, tri = nearest(m.fCentre[faces])
    upts = np.unique(np.concatenate([m.face_points(f) for f in faces]))
    dp, _ = nearest(m.P[upts])
    dmap = dict(zip(upts.tolist(), dp.tolist()))
    dmax = np.array([max(dmap[int(v)] for v in m.face_points(f)) for f in faces])
    # the wall's normal points out of the fluid, the surface's out of the body: opposite or equal depending on the file; use the angle either way
    cosang = np.abs((fn * tn[tri]).sum(1))
    ang = np.degrees(np.arccos(np.clip(cosang, -1, 1)))
    stack = float(re.search(r'total thickness ([\d.eE+-]+)', (case / 'log.cartesianMesh').read_text(errors='replace')).group(1)) if 'total thickness' in (case / 'log.cartesianMesh').read_text(errors='replace') else 0
    tol = a.tol or 0.25 * stack
    print('%d wall faces, area %.5g; layer stack %.4g m; tolerance %.4g m' % (len(faces), area.sum(), stack, tol))
    for name, d in (('face centre', dc), ('farthest point of the face', dmax)):
        print('  %-28s off the surface: median %.2e, 99 %% %.2e, max %.2e m; over tol: %d faces, %.3f %% of the area' % (
            name, np.median(d), np.percentile(d, 99), d.max(), int((d > tol).sum()), 100 * area[d > tol].sum() / area.sum()))
    print('  faces tilted over 45 degrees against the surface: %d, %.3f %% of the area; over 70: %d' % (int((ang > 45).sum()), 100 * area[ang > 45].sum() / area.sum(), int((ang > 70).sum())))
    lump = dmax > tol                                   # a point of the wall is off the surface
    chamfer = (~lump) & (dc > tol) & (ang > 25)         # its points are on the surface, the face cuts across (a concave corner)
    sag = (~lump) & (dc > tol) & (ang <= 25)            # a large face on a curved wall
    print('  KINDS  lumps (a wall point off the surface): %d faces, area %.3e | chamfers (across a concave corner): %d faces, area %.3e | large faces on a curved wall: %d faces, area %.3e'
          % (int(lump.sum()), area[lump].sum(), int(chamfer.sum()), area[chamfer].sum(), int(sag.sum()), area[sag].sum()))
    bad = lump | chamfer
    # connected spots of bad faces (sharing a point)
    idx = np.where(bad)[0]
    parent = {int(i): int(i) for i in idx}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    byp = {}
    for i in idx:
        for v in m.face_points(faces[i]):
            byp.setdefault(int(v), []).append(int(i))
    for lst in byp.values():
        for j in lst[1:]:
            ra, rb = find(lst[0]), find(j)
            if ra != rb:
                parent[ra] = rb
    spots = {}
    for i in idx:
        spots.setdefault(find(int(i)), []).append(int(i))
    order = sorted(spots.values(), key=lambda s: -area[s].sum())
    print('  %d spots where the wall stands off by more than tol; the largest:' % len(order))
    for s in order[:a.spots]:
        c = (m.fCentre[faces[s]] * area[s][:, None]).sum(0) / area[s].sum()
        print('    %3d faces, area %.2e, off by up to %.2e m (%.2f of the stack), tilt up to %.0f deg, at (%.4f %.4f %.4f), radius %.3f' % (
            len(s), area[s].sum(), dc[s].max(), dc[s].max() / max(stack, 1e-30), ang[s].max(), c[0], c[1], c[2], np.hypot(c[1], c[2])))
    sizes = np.array([len(s) for s in order]) if order else np.zeros(0)
    if len(sizes):
        print('  spot sizes: 1 face %d, 2-5 faces %d, 6-20 faces %d, more %d' % (int((sizes == 1).sum()), int(((sizes > 1) & (sizes <= 5)).sum()), int(((sizes > 5) & (sizes <= 20)).sum()), int((sizes > 20).sum())))
    if a.vtk:
        with open(a.vtk, 'w') as f:
            ids = [m.face_points(fc) for fc in faces]
            used = np.unique(np.concatenate(ids)); new = {int(v): k for k, v in enumerate(used)}
            f.write('# vtk DataFile Version 3.0\nwall deviation\nASCII\nDATASET POLYDATA\nPOINTS %d double\n' % len(used))
            np.savetxt(f, m.P[used], fmt='%.9g')
            f.write('POLYGONS %d %d\n' % (len(ids), sum(len(x) + 1 for x in ids)))
            for x in ids:
                f.write('%d %s\n' % (len(x), ' '.join(str(new[int(v)]) for v in x)))
            f.write('CELL_DATA %d\nSCALARS offSurface double 1\nLOOKUP_TABLE default\n' % len(ids))
            np.savetxt(f, dc, fmt='%.6g')
            f.write('SCALARS tilt double 1\nLOOKUP_TABLE default\n')
            np.savetxt(f, ang, fmt='%.4g')
    np.savez(str(case / 'walldev.npz'), faces=faces, dc=dc, dmax=dmax, ang=ang, area=area, centre=m.fCentre[faces])


if __name__ == '__main__':
    main()
