#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Add a tip clearance (gap) between the blades and the shroud of a periodic
turbomachinery passage given as an ASCII STL with one solid per patch.

Passage layout this tool handles: rotation about a coordinate axis through
the origin; shroud (and hub) are surfaces of revolution; the two periodic
patches are flat planes theta = const (meridional planes) one pitch apart;
blade surfaces may cross the periodic planes (staggered blades).

What it does:
  1. cuts the blade patches at r = r_shroud(z) - gap (radially);
  2. closes every cut with a tip cap (new patch, default 'blade_tip');
  3. rebuilds the two periodic planes: same outer boundary (hub, inlet, outlet
     and shroud points), with the blade sections now ending at the cut, so the
     planes also cover the gap above the blade sections;
  4. rebuilds the shroud as one surface of revolution over the passage.
Hub, inlet and outlet are kept triangle for triangle. Every junction the tool
creates shares its points exactly; open seams of the input elsewhere stay.

    tip_gap.py in.stl out.stl --gap 0.000356 \\
        --blades blade_1,blade_2,blade_3,blade_4 --shroud shroud \\
        --periodic periodic_1,periodic_2 --hub hub --inlet inlet --outlet outlet
"""
import argparse
import re
import sys
from collections import defaultdict

import numpy as np

AXES = {'x': (1, 2, 0), 'y': (2, 0, 1), 'z': (0, 1, 2)}
TH_TOL = 5e-6      # angular tolerance (rad) for 'on a periodic plane' (STL float precision)


# ---------------------------------------------------------------- STL I/O ----

def read_stl(path):
    txt = open(path).read()
    solids = []
    for name, body in re.findall(r'solid\s+(\S+)(.*?)endsolid', txt, re.S):
        v = np.array(re.findall(r'vertex\s+(\S+)\s+(\S+)\s+(\S+)', body), float).reshape(-1, 3, 3)
        solids.append((name, v))
    if not solids:
        sys.exit('no ASCII STL solids in %s' % path)
    return solids


def write_stl(path, solids):
    with open(path, 'w') as f:
        for name, tris in solids:
            f.write('solid %s\n' % name)
            for t in tris:
                n = np.cross(t[1] - t[0], t[2] - t[0])
                n = n / (np.linalg.norm(n) or 1)
                f.write('  facet normal %.9g %.9g %.9g\n    outer loop\n' % tuple(n))
                for p in t:
                    f.write('      vertex %.12g %.12g %.12g\n' % tuple(p))
                f.write('    endloop\n  endfacet\n')
            f.write('endsolid %s\n' % name)


class Indexed:
    """All solids on one shared point list (points merged within tol)."""

    def __init__(self, solids, tol):
        self.names = [n for n, _ in solids]
        allp = np.vstack([v.reshape(-1, 3) for _, v in solids])
        key = np.round(allp / tol).astype(np.int64)
        _, first, inv = np.unique(key, axis=0, return_index=True, return_inverse=True)
        self.points = allp[first]
        tris, patch, k = [], [], 0
        for i, (_, v) in enumerate(solids):
            tris.append(inv[k:k + 3 * len(v)].reshape(-1, 3))
            k += 3 * len(v)
            patch.append(np.full(len(v), i))
        self.tris = np.vstack(tris)
        self.patch = np.concatenate(patch)


def edge_use(tris):
    use = defaultdict(int)
    for t in tris:
        for a, b in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
            use[(min(a, b), max(a, b))] += 1
    return use


# ----------------------------------------------------------- geometry ----

def cylindrical(p, axis):
    i, j, k = AXES[axis]
    return np.hypot(p[:, i], p[:, j]), np.arctan2(p[:, j], p[:, i]), p[:, k]


def from_cylindrical(r, th, z, axis):
    i, j, k = AXES[axis]
    p = np.zeros((len(r), 3))
    p[:, i], p[:, j], p[:, k] = r * np.cos(th), r * np.sin(th), z
    return p


def profile(points, axis):
    """r(z) of a surface of revolution from its points."""
    r, _, z = cylindrical(points, axis)
    zu, inv = np.unique(np.round(z, 9), return_inverse=True)
    ru = np.bincount(inv, r) / np.bincount(inv)
    return (lambda zz: np.interp(zz, zu, ru)), float(abs(r - ru[inv]).max())


def signed_area(uv):
    x, y = uv[:, 0], uv[:, 1]
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(np.roll(x, -1), y))


def triangulate(uv, loops, interior=None):
    """Constrained Delaunay triangulation (VTK) of the region bounded by the
    point loops (lists of indices into uv; the first is the outer boundary,
    the others holes), plus optional interior points. Returns triangles as
    index triples into the combined point list [uv; interior]."""
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy
    allp = uv if interior is None or not len(interior) else np.vstack([uv, interior])
    pts = vtk.vtkPoints()
    for u, v in allp:
        pts.InsertNextPoint(u, v, 0.0)
    polys = vtk.vtkCellArray()
    for i, loop in enumerate(loops):
        loop = list(loop)
        a = signed_area(uv[loop])
        if (i == 0) != (a > 0):          # outer counter-clockwise, holes clockwise
            loop = loop[::-1]
        polys.InsertNextCell(len(loop))
        for p in loop:
            polys.InsertCellPoint(p)
    inp = vtk.vtkPolyData()
    inp.SetPoints(pts)
    src = vtk.vtkPolyData()
    src.SetPoints(pts)
    src.SetPolys(polys)
    d = vtk.vtkDelaunay2D()
    d.SetInputData(inp)
    d.SetSourceData(src)
    d.SetTolerance(1e-12)
    d.Update()
    out = d.GetOutput()
    if out.GetNumberOfCells() == 0:
        raise RuntimeError('triangulation failed')
    tris = vtk_to_numpy(out.GetPolys().GetData()).reshape(-1, 4)[:, 1:]
    # every boundary edge must be in the result
    have = set()
    for t in tris:
        for a, b in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
            have.add((min(a, b), max(a, b)))
    missing = [(a, b) for loop in loops for a, b in zip(loop, list(loop[1:]) + [loop[0]])
               if (min(a, b), max(a, b)) not in have]
    if missing:
        raise RuntimeError('triangulation lost %d boundary edges' % len(missing))
    return tris


def chain_segments(segs):
    """Join segments (pairs of point ids) into polylines; returns lists."""
    nbr = defaultdict(list)
    for a, b in segs:
        nbr[a].append(b)
        nbr[b].append(a)
    chains, used = [], set()
    starts = [p for p in nbr if len(nbr[p]) == 1] + list(nbr)
    for s in starts:
        if s in used:
            continue
        chain, prev, cur = [s], None, s
        used.add(s)
        while True:
            nxt = [p for p in nbr[cur] if p != prev and (p not in used or (p == s and len(chain) > 2))]
            if not nxt:
                break
            prev, cur = cur, nxt[0]
            if cur == s:
                chain.append(s)
                break
            used.add(cur)
            chain.append(cur)
        chains.append(chain)
    return chains


def clearance(P, tris, ids):
    """distance from points P[ids] to the nearest of the triangles"""
    import vtk
    pts = vtk.vtkPoints()
    for q in P:
        pts.InsertNextPoint(*q)
    cells = vtk.vtkCellArray()
    for tr in tris:
        cells.InsertNextCell(3)
        for i in tr:
            cells.InsertCellPoint(int(i))
    pd = vtk.vtkPolyData()
    pd.SetPoints(pts)
    pd.SetPolys(cells)
    loc = vtk.vtkCellLocator()
    loc.SetDataSet(pd)
    loc.BuildLocator()
    cp, cid, sid, d2 = [0.0, 0.0, 0.0], vtk.reference(0), vtk.reference(0), vtk.reference(0.0)
    out = []
    for i in ids:
        loc.FindClosestPoint(P[i].tolist(), cp, cid, sid, d2)
        out.append(float(d2) ** 0.5)
    return np.array(out)


# ---------------------------------------------------------------- main ----

def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('input')
    ap.add_argument('output')
    ap.add_argument('--gap', type=float, required=True, help='tip clearance (surface units)')
    ap.add_argument('--gap-measure', default='normal', choices=('normal', 'radial'),
                    help='normal: clearance measured normal to the shroud (default); radial: along r')
    ap.add_argument('--blades', required=True)
    ap.add_argument('--shroud', default='shroud')
    ap.add_argument('--hub', default='hub')
    ap.add_argument('--inlet', default='inlet')
    ap.add_argument('--outlet', default='outlet')
    ap.add_argument('--periodic', default='periodic_1,periodic_2')
    ap.add_argument('--axis', default='z', choices=sorted(AXES))
    ap.add_argument('--tip-name', default='blade_tip')
    ap.add_argument('--spacing', type=float, default=0.0,
                    help='point spacing of the rebuilt shroud (default: from the input)')
    ap.add_argument('--tol', type=float, default=1e-9)
    a = ap.parse_args()

    solids = read_stl(a.input)
    names = [n for n, _ in solids]
    blades = [b.strip() for b in a.blades.split(',') if b.strip()]
    periodic = [p.strip() for p in a.periodic.split(',')]
    for n in blades + periodic + [a.shroud, a.hub, a.inlet, a.outlet]:
        if n not in names:
            sys.exit('patch %s not in the surface (patches: %s)' % (n, ', '.join(names)))
    m = Indexed(solids, a.tol)
    pid = {n: i for i, n in enumerate(names)}
    P = m.points
    r, th, z = cylindrical(P, a.axis)
    ptsof = lambda n: np.unique(m.tris[m.patch == pid[n]])
    rs, sp = profile(P[ptsof(a.shroud)], a.axis)
    rh, _ = profile(P[ptsof(a.hub)], a.axis)
    planes = {}
    for n in periodic:
        t = th[ptsof(n)]
        if t.max() - t.min() > 2 * TH_TOL:
            sys.exit('periodic patch %s is not a plane theta = const' % n)
        planes[n] = float(t.mean())
    zin = float(z[ptsof(a.inlet)].mean())
    zout = float(z[ptsof(a.outlet)].mean())
    print('shroud of revolution within %.1e; periodic planes at %s deg; inlet z %.4g, outlet z %.4g'
          % (sp, ', '.join('%.4f' % np.degrees(v) for v in planes.values()), zin, zout))
    on_plane = lambda ids, tp: ids[abs(th[ids] - tp) < TH_TOL]

    # ---- 1. cut the blades ----
    def rgap(zz):
        """radial offset that gives the requested clearance at axial position zz"""
        if a.gap_measure == 'radial':
            return a.gap + 0 * zz
        h = 2e-3 * (zin - zout)
        slope = (rs(zz + h) - rs(zz - h)) / (2 * h)
        return a.gap * np.sqrt(1 + slope ** 2)
    f = r - (rs(z) - rgap(z))
    blade_ids = {pid[b] for b in blades}
    new_pts, cut_of = [], {}

    def cut(i, j):
        key = (min(i, j), max(i, j))
        if key not in cut_of:
            t = f[i] / (f[i] - f[j])
            p = P[i] + t * (P[j] - P[i])
            rr, tt, zz = cylindrical(p[None], a.axis)
            for tp in planes.values():          # stay exactly on a plane
                if abs(th[i] - tp) < TH_TOL and abs(th[j] - tp) < TH_TOL:
                    tt = np.array([tp])
            cut_of[key] = len(P) + len(new_pts)
            new_pts.append(from_cylindrical(rs(zz) - rgap(zz), tt, zz, a.axis)[0])
        return cut_of[key]

    T, PT, cut_segs = [], [], []
    for t, p in zip(m.tris, m.patch):
        if p not in blade_ids:
            T.append(list(t)); PT.append(p)
            continue
        below = f[t] < 0
        nb = int(below.sum())
        if nb == 3:
            T.append(list(t)); PT.append(p)
        elif nb in (1, 2):
            odd = int(np.where(below != (nb == 2))[0][0])
            v0, v1, v2 = t[odd], t[(odd + 1) % 3], t[(odd + 2) % 3]
            c1, c2 = cut(v0, v1), cut(v0, v2)
            cut_segs.append((c1, c2))
            if nb == 1:
                T.append([v0, c1, c2]); PT.append(p)
            else:
                T.append([c1, v1, v2]); PT.append(p)
                T.append([c1, v2, c2]); PT.append(p)
    P = np.vstack([P, np.array(new_pts)])
    T, PT = np.array(T), np.array(PT)
    r, th, z = cylindrical(P, a.axis)
    ncut = len(new_pts)
    print('blades cut: %d points on the cut' % ncut)

    extra = []                                   # further new points
    def add_point(p):
        extra.append(p)
        return len(P) + len(extra) - 1

    # ---- 2. curves on the planes along the cut (r = rs - gap) ----
    plane_cut_curve = {}                         # (plane, a, b) -> point ids a..b
    blade_tris = T[np.isin(PT, list(blade_ids))]
    sections = {}
    for n, tp in planes.items():
        # blade edges lying in the plane, used by one blade triangle
        use = edge_use(blade_tris)
        segs = [e for e, k in use.items() if k == 1 and abs(th[e[0]] - tp) < TH_TOL and abs(th[e[1]] - tp) < TH_TOL]
        chains = chain_segments(segs)
        # each section: chains whose ends on the cut are paired across the gap
        ends = [c for c in chains]
        cutends = sorted({p for c in chains for p in (c[0], c[-1]) if p >= len(P) - ncut}, key=lambda p: z[p])
        if len(cutends) % 2:
            sys.exit('plane %s: odd number of blade section ends on the cut' % n)
        pairs = [(cutends[i], cutends[i + 1]) for i in range(0, len(cutends), 2)]
        for ia, ib in pairs:
            za, zb = z[ia], z[ib]
            k = max(1, int(abs(zb - za) / 2e-4))
            ids = [ia]
            for s in np.linspace(0, 1, k + 1)[1:-1]:
                zz = za + s * (zb - za)
                ids.append(add_point(from_cylindrical(np.array([rs(zz) - rgap(zz)]), np.array([tp]),
                                                      np.array([zz]), a.axis)[0]))
            ids.append(ib)
            plane_cut_curve[(n, ia, ib)] = ids
        sections[n] = (chains, pairs)
        print('plane %s: %d blade section chains, %d cut pairs' % (n, len(chains), len(pairs)))
    P = np.vstack([P, np.array(extra)]) if extra else P
    extra = []
    r, th, z = cylindrical(P, a.axis)

    # ---- 3. tip caps: cycles of cut segments + plane cut curves ----
    segs = list(cut_segs)
    for ids in plane_cut_curve.values():
        segs += list(zip(ids[:-1], ids[1:]))
    caps = []
    R1 = float(rs(z[len(m.points):len(m.points) + ncut]).mean())
    for loop in chain_segments(segs):
        if len(loop) < 4 or loop[0] != loop[-1]:
            sys.exit('a tip cut does not close (chain of %d points)' % len(loop))
        loop = loop[:-1]
        uv = np.c_[th[loop] * R1, z[loop]]
        tri = triangulate(uv, [list(range(len(loop)))])
        caps += [[loop[i] for i in t] for t in tri]
    print('tip caps: %d triangles' % len(caps))

    # ---- 4. shroud: one surface of revolution, structured interior ----
    h = a.spacing or 1.5e-3
    tlo, thi = min(planes.values()), max(planes.values())
    zst = np.linspace(zout, zin, max(2, int((zin - zout) / h) + 1))
    inlet_top = [i for i in ptsof(a.inlet) if abs(r[i] - rs(z[i])) < TH_TOL]
    outlet_top = [i for i in ptsof(a.outlet) if abs(r[i] - rs(z[i])) < TH_TOL]
    corner = {}
    for tp in (tlo, thi):
        for zz, top in ((zin, inlet_top), (zout, outlet_top)):
            c = [i for i in top if abs(th[i] - tp) < TH_TOL]
            if not c:
                sys.exit('no %s corner on the plane at %.4f' % ('inlet' if zz == zin else 'outlet', tp))
            corner[(tp, zz)] = c[0]
    side = {}                                     # plane theta -> shroud line point ids (z ascending)
    for tp in (tlo, thi):
        ids = [corner[(tp, zout)]]
        for zz in zst[1:-1]:
            ids.append(add_point(from_cylindrical(np.array([rs(zz)]), np.array([tp]), np.array([zz]), a.axis)[0]))
        ids.append(corner[(tp, zin)])
        side[tp] = ids
    P = np.vstack([P, np.array(extra)])
    extra = []
    r, th, z = cylindrical(P, a.axis)
    R0 = float(rs(zst).mean())
    top_in = sorted(inlet_top, key=lambda i: th[i])
    top_out = sorted(outlet_top, key=lambda i: th[i])
    loop = side[tlo] + top_in[1:-1] + side[thi][::-1] + top_out[::-1][1:-1]   # around the rectangle
    nt = max(2, int((thi - tlo) * R0 / h))
    grid = [(tt * R0, zz) for zz in zst[1:-1] for tt in np.linspace(tlo, thi, nt + 1)[1:-1]]
    uv = np.c_[th[loop] * R0, z[loop]]
    tri = triangulate(uv, [list(range(len(loop)))], np.array(grid))
    gp = np.array(grid)
    gid = [add_point(from_cylindrical(np.array([rs(zz)]), np.array([tt / R0]), np.array([zz]), a.axis)[0])
           for tt, zz in gp]
    P = np.vstack([P, np.array(extra)])
    extra = []
    allids = loop + gid
    shroud_tris = [[allids[i] for i in t] for t in tri]
    print('shroud rebuilt: %d triangles' % len(shroud_tris))
    r, th, z = cylindrical(P, a.axis)

    # ---- 5. periodic planes: outer boundary minus trimmed blade sections ----
    plane_tris = {}
    for n, tp in planes.items():
        hub_line = sorted(on_plane(ptsof(a.hub), tp), key=lambda i: z[i])
        in_line = sorted(on_plane(ptsof(a.inlet), tp), key=lambda i: r[i])
        out_line = sorted(on_plane(ptsof(a.outlet), tp), key=lambda i: r[i])
        chains, pairs = sections[n]
        # section loops: chain + cut curve (+ hub segment for sections on the hub)
        holes, notches = [], []
        cut_curves = {(ia, ib): plane_cut_curve[(n, ia, ib)] for ia, ib in pairs}
        endpoint_chain = {}
        for c in chains:
            endpoint_chain[c[0]] = c
            endpoint_chain[c[-1]] = c
        for (ia, ib), curve in cut_curves.items():
            ca = endpoint_chain[ia]
            ca = ca if ca[-1] == ia else ca[::-1]           # ... -> ia
            cb = endpoint_chain[ib]
            cb = cb if cb[0] == ib else cb[::-1]            # ib -> ...
            on_hub = lambda i: abs(r[i] - rh(z[i])) < 1e-5
            if ca[0] == cb[-1] or ca is cb:                 # closed section (no hub contact)
                holes.append(ca[:-1] + curve + cb[1:-1])
            elif not on_hub(ca[0]) and not on_hub(cb[-1]):  # closed, but its two sides meet
                holes.append(ca + curve[1:-1] + cb)         # across a seam of the input
            else:                                           # from the hub up to the cut and back
                notches.append(ca + curve[1:-1] + cb)
        # outer loop in (z, r): hub (z up) -> inlet (r up) -> shroud (z down) -> outlet (r down)
        hubz = [z[i] for i in hub_line]
        outer = []
        hub_pts = list(hub_line)
        for nt_ in notches:
            z0, z1 = sorted((z[nt_[0]], z[nt_[-1]]))
            keep_before = [i for i in hub_pts if z[i] < z0 - 1e-9]
            keep_after = [i for i in hub_pts if z[i] > z1 + 1e-9]
            seg = nt_ if z[nt_[0]] <= z[nt_[-1]] else nt_[::-1]
            hub_pts = keep_before + seg + keep_after
        outer = hub_pts[:-1] + in_line[:-1] + side[tp][::-1][:-1] + out_line[::-1][:-1]
        # make sure the shared corners coincide (hub/inlet/outlet/shroud ends)
        uvP = lambda ids: np.c_[z[ids], r[ids]]
        loops = [outer] + holes
        uniq = list(dict.fromkeys(i for lp in loops for i in lp))
        loc = {g: k for k, g in enumerate(uniq)}
        uv = uvP(uniq)
        tri = triangulate(uv, [[loc[i] for i in lp] for lp in loops])
        plane_tris[n] = [[uniq[i] for i in t] for t in tri]
        print('plane %s rebuilt: %d triangles (%d hole(s), %d notch(es) from the hub)'
              % (n, len(tri), len(holes), len(notches)))

    # ---- 6. assemble, orient, check ----
    out_tris, out_patch = [], []
    for t, p in zip(T, PT):
        if names[p] in (a.shroud,) or names[p] in periodic:
            continue
        out_tris.append(list(t)); out_patch.append(p)
    tip = len(names)
    names2 = names + [a.tip_name]
    r, th, z = cylindrical(P, a.axis)

    def oriented(tris, want):
        """flip triangles whose normal does not point along want(centre)."""
        res = []
        for t in tris:
            q = P[t]
            nrm = np.cross(q[1] - q[0], q[2] - q[0])
            if np.dot(nrm, want(q.mean(0))) < 0:
                t = [t[0], t[2], t[1]]
            res.append(t)
        return res
    i_, j_, _ = AXES[a.axis]
    def radial(c):
        v = np.zeros(3); v[i_], v[j_] = c[i_], c[j_]; return v
    def tangential(c):
        v = np.zeros(3); v[i_], v[j_] = -c[j_], c[i_]; return v
    for t in oriented(shroud_tris, radial):
        out_tris.append(t); out_patch.append(pid[a.shroud])
    for t in oriented(caps, lambda c: -radial(c)):
        out_tris.append(t); out_patch.append(tip)
    for n, tp in planes.items():
        sgn = 1 if tp == thi else -1
        for t in oriented(plane_tris[n], lambda c, s=sgn: s * tangential(c)):
            out_tris.append(t); out_patch.append(pid[n])
    out_tris, out_patch = np.array(out_tris), np.array(out_patch)

    use = edge_use(out_tris)
    open_edges = sum(1 for k in use.values() if k == 1)
    over = sum(1 for k in use.values() if k > 2)
    orig_open = sum(1 for k in edge_use(m.tris).values() if k == 1)
    cutr = r[len(m.points):len(m.points) + ncut]
    cutz = z[len(m.points):len(m.points) + ncut]
    print('open edges: %d (input had %d, all its seams are kept); edges used >2 times: %d'
          % (open_edges, orig_open, over))
    print('radial gap at the cut: %.6g .. %.6g' % ((rs(cutz) - cutr).min(), (rs(cutz) - cutr).max()))
    d = clearance(P, out_tris[out_patch == pid[a.shroud]], np.unique(out_tris[out_patch == tip]))
    print('clearance (tip point to nearest shroud facet): min %.6g  max %.6g  (requested %g, %s)'
          % (d.min(), d.max(), a.gap, a.gap_measure))
    out = [(n, P[out_tris[out_patch == i]]) for i, n in enumerate(names2) if (out_patch == i).any()]
    write_stl(a.output, out)
    print('wrote %s: %s' % (a.output, ', '.join('%s %d' % (n, len(t)) for n, t in out)))
    sys.exit(0 if over == 0 and open_edges <= orig_open else 1)


if __name__ == '__main__':
    main()
