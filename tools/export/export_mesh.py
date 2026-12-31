#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Export the mesh of a case for other solvers.

    tools/export/export_mesh.py <case> <format> [--out DIR] [--json]
    tools/export/export_mesh.py --list

Formats
    fluent    ANSYS Fluent mesh (.msh). Polyhedral cells are kept. STAR-CCM+ reads this file too.
    star      Siemens pro-STAR v4 cell/vertex/boundary files, read by STAR-CCM+ (File > Import > Volume mesh).
              Polyhedral cells are kept; lengths stay in metres.
    su2       SU2 native mesh (.su2). SU2 knows only tetrahedra, pyramids, prisms and hexahedra, so every
              other cell is divided into pyramids and tetrahedra (see the notes above su2_export()).
    vtk       VTK unstructured grid (ParaView, VisIt, and many in-house tools).
    ensight   EnSight Gold case (EnSight, ParaView, Tecplot).

The files go to <case>/export/<format>/ unless --out is given. The OpenFOAM converters are run in a
scratch copy of the mesh, so the case itself is not touched.
"""
import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'summary'))

# (both formats hold 32-bit numbers)
SHORT = 'Coordinates have seven digits in this format: far from the origin, points of a very thin layer can end up in one place.'

FORMATS = {
    'fluent': dict(label='ANSYS Fluent (.msh)', reads='Fluent, STAR-CCM+, CFX (via Fluent import)',
                   note='Polyhedral cells are kept as they are.'),
    'star': dict(label='STAR-CCM+ / pro-STAR (.cel .vrt .bnd)', reads='STAR-CCM+, pro-STAR',
                 note='Polyhedral cells are kept as they are. In STAR-CCM+: File > Import > Volume mesh, choose the .cel file.'),
    'su2': dict(label='SU2 (.su2)', reads='SU2',
                note='SU2 has no polyhedral cells: cells that are not a tetrahedron, pyramid, prism or hexahedron '
                     'are divided into pyramids and tetrahedra, so the cell count rises.'),
    'vtk': dict(label='VTK unstructured grid', reads='ParaView, VisIt, PyVista, in-house tools', note='Polyhedral cells are kept as they are. ' + SHORT),
    'ensight': dict(label='EnSight Gold', reads='EnSight, ParaView, Tecplot', note='Polyhedral cells are kept as they are. ' + SHORT),
}


class ExportError(Exception):
    pass


def bashrc(case):
    """The OpenFOAM the case's mesher build was made with, else 13."""
    for b in (HERE.parents[1] / 'build' / 'openfoam_bashrc',):
        if b.exists():
            return b.read_text().strip()
    return '/opt/openfoam13/etc/bashrc'


def has_mesh(case):
    return (Path(case) / 'constant' / 'polyMesh' / 'faces').exists() or (Path(case) / 'constant' / 'polyMesh' / 'faces.gz').exists()


def scratch_case(case):
    """A throw-away case holding only the mesh, for the OpenFOAM converters."""
    # named after the case: some converters name their files after the directory
    tmp = Path(tempfile.mkdtemp(prefix='meshexport-')) / Path(case).resolve().name
    tmp.mkdir()
    (tmp / 'constant').mkdir()
    (tmp / 'system').mkdir()
    shutil.copytree(Path(case) / 'constant' / 'polyMesh', tmp / 'constant' / 'polyMesh', ignore=shutil.ignore_patterns('sets'))
    (tmp / 'system' / 'controlDict').write_text(
        'FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }\n'
        'application foamRun; startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;\n'
        'writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 10; timeFormat general; timePrecision 6;\n')
    (tmp / 'system' / 'fvSchemes').write_text(
        'FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }\n'
        'ddtSchemes { default steadyState; } gradSchemes { default Gauss linear; } divSchemes { default none; }\n'
        'laplacianSchemes { default Gauss linear corrected; } interpolationSchemes { default linear; } snGradSchemes { default corrected; }\n')
    (tmp / 'system' / 'fvSolution').write_text('FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }\n')
    return tmp


def run_foam(case, tmp, command, log):
    r = subprocess.run(['bash', '-c', 'source %s >/dev/null 2>&1; %s' % (bashrc(case), command)], cwd=str(tmp),
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    Path(log).write_text(r.stdout)
    if r.returncode != 0:
        raise ExportError('%s failed; see %s\n%s' % (command.split()[0], log, r.stdout[-600:]))
    return r.stdout


def export_openfoam(case, fmt, out):
    tmp = scratch_case(case)
    try:
        name = Path(case).resolve().name
        if fmt == 'fluent':
            run_foam(case, tmp, 'foamMeshToFluent', out / 'log.export')
            made = list((tmp / 'fluentInterface').glob('*.msh'))
            if not made:
                raise ExportError('foamMeshToFluent wrote no .msh file')
            shutil.move(str(made[0]), str(out / (name + '.msh')))
        elif fmt == 'star':
            # (the converter's default turns metres into millimetres; the mesh stays in metres)
            run_foam(case, tmp, 'foamToStarMesh -scale 1', out / 'log.export')
            made = [f for f in tmp.glob('meshExport.*') if f.is_file()]
            if not made:
                raise ExportError('foamToStarMesh wrote no files')
            for f in made:
                shutil.move(str(f), str(out / f.name.replace('meshExport', name)))
        elif fmt == 'vtk':
            run_foam(case, tmp, 'foamToVTK -constant', out / 'log.export')
            src = tmp / 'VTK'
            if not src.is_dir():
                raise ExportError('foamToVTK wrote nothing')
            for f in src.iterdir():
                dst = out / f.name
                if dst.exists():
                    shutil.rmtree(dst) if dst.is_dir() else dst.unlink()
                shutil.move(str(f), str(dst))
        elif fmt == 'ensight':
            run_foam(case, tmp, 'foamToEnsight -constant', out / 'log.export')
            src = tmp / 'EnSight'
            if not src.is_dir():
                raise ExportError('foamToEnsight wrote nothing')
            for f in src.iterdir():
                shutil.move(str(f), str(out / f.name))
    finally:
        shutil.rmtree(tmp.parent, ignore_errors=True)
    return {}


# ------------------------------------------------------------------------- SU2 --
# How a cell SU2 does not know is divided (su2_export):
#  - its faces become triangles and quadrilaterals: a triangle or quadrilateral face stays as it is; a face
#    of more corners is fanned from a point inside it (its centre, or when the centre does not see every
#    edge from the right side, a point that does), or cut into triangles between its own corners. The
#    division is made once per face, so both cells of a face (and its boundary marker) use the same one;
#  - the cell is filled from one point that sees every one of those triangles and quadrilaterals from
#    the inside: a tetrahedron on each triangle, a pyramid on each quadrilateral. The point is the
#    centroid when that will do, else the point deepest inside all the face planes (a small linear
#    programme). SU2 splits a pyramid along one diagonal of its base; a warped quadrilateral is seen
#    right along one diagonal and wrong along the other, so each pyramid's base is started at the corner
#    that gives SU2 the diagonal the point sees right (the face itself stays the same quadrilateral);
#  - a cell no single point sees (not star-shaped) is cut in two sets of faces; each ring of edges between
#    them is closed by a fan of triangles from a new point (a wall inside the cell), and the two sides
#    are filled from a point each, or cut again;
#  - a tangled cell (two of its own faces cross each other, which the mesh check does not see) cannot be
#    divided into elements of positive volume at all; it is divided together with the cells beside the
#    faces that cross, as one region (the region's volume is kept; the faces round it are divided as
#    before, so the cells round it do not change);
#  - a hexahedron, prism, pyramid or tetrahedron is written as it is, unless SU2 would see it with zero
#    or negative volume (warped too far); then it is divided like the others.
# Elements of positive volume whose faces pair up exactly (each inside face twice, the other way round,
# the cell's faces once) fill the cell without overlap, so the result is a valid division whatever parts
# were chosen; tests/export/check_su2.py checks both on the written file.

# the tetrahedra SU2 splits each element into (VTK node order), positive for a correctly ordered element
_SU2_TETS = {10: [(0, 1, 2, 3)], 14: [(0, 1, 2, 4), (0, 2, 3, 4)], 13: [(0, 2, 1, 3), (1, 2, 4, 3), (2, 5, 4, 3)],
             12: [(0, 1, 3, 4), (1, 2, 3, 6), (1, 3, 4, 6), (3, 4, 6, 7), (1, 4, 5, 6)]}


def _plane_basis(N):
    a = np.array([1.0, 0.0, 0.0]) if abs(N[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    u = np.cross(N, a); u /= np.linalg.norm(u)
    return u, np.cross(N, u)


def _deepest_point(n, a, cap):
    """The point x that maximises t = min_i n_i.(x - a_i) (n_i unit vectors), t at most cap: (t, x).
    A small linear programme; without scipy, a subgradient walk that gets close to it."""
    d = n.shape[1]
    try:
        from scipy.optimize import linprog
    except ImportError:
        linprog = None
    if linprog is not None:
        r = linprog(np.r_[np.zeros(d), -1.0], A_ub=np.column_stack([-n, np.ones(len(n))]), b_ub=-(n * a).sum(1),
                    bounds=[(None, None)] * d + [(None, cap)], method='highs')
        if r.status == 0:
            x = r.x[:d]
            return float(((x - a) * n).sum(1).min()), x
    x = a.mean(0); best = (-np.inf, x)
    step = cap
    for it in range(2000):
        dist = ((x - a) * n).sum(1)
        k = int(np.argmin(dist))
        if dist[k] > best[0]:
            best = (float(dist[k]), x.copy())
        x = x + step / np.sqrt(it + 1.0) * n[k]
    return best


def _ear_clip(q):
    """Triangles (index triples) of a simple polygon q (n x 2, counter-clockwise), fattest ear first; None
    if it is not simple."""
    idx = list(range(len(q)))
    out = []

    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
    while len(idx) > 3:
        best = None
        n = len(idx)
        for k in range(n):
            i0, i1, i2 = idx[k - 1], idx[k], idx[(k + 1) % n]
            ar = cross(q[i0], q[i1], q[i2])
            if ar <= 0:
                continue
            if any(cross(q[i0], q[i1], q[j]) >= 0 and cross(q[i1], q[i2], q[j]) >= 0 and cross(q[i2], q[i0], q[j]) >= 0
                   for j in idx if j not in (i0, i1, i2)):
                continue
            e = max(np.dot(q[i1] - q[i0], q[i1] - q[i0]), np.dot(q[i2] - q[i1], q[i2] - q[i1]), np.dot(q[i0] - q[i2], q[i0] - q[i2]))
            if best is None or ar / e > best[0]:
                best = (ar / e, k)
        if best is None:
            return None
        k = best[1]
        out.append((idx[k - 1], idx[k], idx[(k + 1) % n]))
        idx.pop(k)
    out.append(tuple(idx))
    return out


def _polygon_division(p, fc, A):
    """How to divide a face of more than four corners (p in its stored order, centre fc, area vector A):
    ('point', X): a fan of triangles from X; ('tris', [(i, j, k), ...]): triangles between its corners."""
    N = A / np.linalg.norm(A)
    s = np.sqrt(np.linalg.norm(A))
    if (np.cross(p - fc, np.roll(p, -1, 0) - fc) @ N).min() > 1e-6 * s * s:
        return 'point', fc
    # the centre is outside the face's kernel (a concave face): the point of the kernel, in the face's
    # plane, nearest to the centre that keeps half the largest distance from the edges
    u, w = _plane_basis(N)
    q = np.column_stack([(p - fc) @ u, (p - fc) @ w])
    e = np.roll(q, -1, 0) - q
    nrm = np.column_stack([-e[:, 1], e[:, 0]]) / np.maximum(np.linalg.norm(e, axis=1), 1e-300)[:, None]
    t, x = _deepest_point(nrm, q, s)
    if t > 1e-4 * s:
        d0 = ((x - q) * nrm).sum(1); d1 = -(q * nrm).sum(1)
        dec = d1 < d0
        sm = float(np.clip(((d0[dec] - 0.5 * t) / (d0[dec] - d1[dec])).min(), 0, 1)) if dec.any() else 1.0
        x = x * (1 - sm)
        X = fc + x[0] * u + x[1] * w
        if (np.cross(p - X, np.roll(p, -1, 0) - X) @ N).min() > 1e-6 * s * s:
            return 'point', X
    tr = _ear_clip(q)
    return ('tris', tr) if tr is not None else ('point', fc)


def _loop_planes(loops, X, both=False):
    """Inward planes of a closed surface given as outward corner loops (3 or 4 corners; X maps ids to
    coordinates): (unit normals, points on them, loop of each plane, size). A quadrilateral is the base of a
    pyramid, which SU2 splits along its corners 1-3 (b-d of the loop a, b, c, d); both: the other diagonal too."""
    tri = []; owner = []
    for i, l in enumerate(loops):
        if len(l) == 3:
            tri.append(l); owner.append(i)
        else:
            a, b, c, d = l
            tri += [(a, b, d), (b, c, d)]; owner += [i, i]
            if both:
                tri += [(a, b, c), (a, c, d)]; owner += [i, i]
    T = X(np.asarray(tri, np.int64))
    n = -np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
    ln = np.linalg.norm(n, axis=1)
    keep = ln > 0
    return n[keep] / ln[keep][:, None], T[keep, 0], np.asarray(owner)[keep], float(np.sqrt(ln.max())) if len(ln) else 1.0


def _turn_quads(loops, X, x):
    """The loops with each quadrilateral started at the corner that puts SU2's diagonal where x sees the
    quadrilateral's two triangles better (a warped quadrilateral looks different along its two diagonals)."""
    qi = [i for i, l in enumerate(loops) if len(l) == 4]
    if not qi:
        return loops
    Q = X(np.asarray([loops[i] for i in qi], np.int64))
    a, b, c, d = Q[:, 0], Q[:, 1], Q[:, 2], Q[:, 3]

    def seen(p, q, r):                               # distance of x inside the plane of outward triangle p, q, r
        nn = np.cross(r - p, q - p)
        return ((x - p) * nn).sum(1) / np.maximum(np.linalg.norm(nn, axis=1), 1e-300)
    turn = np.minimum(seen(a, b, c), seen(a, c, d)) > np.minimum(seen(a, b, d), seen(b, c, d))
    out = list(loops)
    for i, t in zip(qi, turn):
        if t:
            out[i] = loops[i][1:] + loops[i][:1]
    return out


def _star_point(loops, X, mode, guess=None):
    """A point that sees every loop from inside with some margin: (point or None, loops). mode 'both': each
    quadrilateral seen right along both its diagonals; 'free': along the one each is turned to."""
    if mode == 'both':
        refs = [None]
    else:
        n, a, own, size = _loop_planes(loops, X, True)
        refs = [guess if guess is not None else _deepest_point(n, a, size)[1], None, None]
    L = loops
    for k in range(len(refs)):
        if mode != 'both':
            L = _turn_quads(L, X, refs[k])
        n, a, own, size = _loop_planes(L, X, mode == 'both')
        if guess is not None and ((guess - a) * n).sum(1).min() > 1e-4 * size:
            return guess, L
        t, x = _deepest_point(n, a, size)
        if t > 1e-6 * size:
            if guess is not None:
                # nearer the guess (the centroid: better shaped elements), keeping half the margin
                d0 = ((x - a) * n).sum(1); d1 = ((guess - a) * n).sum(1)
                dec = d1 < d0
                sm = float(np.clip(((d0[dec] - 0.5 * t) / (d0[dec] - d1[dec])).min(), 0, 1)) if dec.any() else 1.0
                x = x + sm * (guess - x)
            return x, L
        if k + 1 < len(refs):
            refs[k + 1] = x
    return None, L


def _crossing_faces(options, X, eps=1e-9):
    """options[i]: the ways face i of a closed surface may be divided, each a list of triangles (point ids).
    Returns a pair of faces (i, j) that cross each other whichever of their ways is taken, or None."""
    tri, fo = [], []
    for i, opts in enumerate(options):
        for o, ts in enumerate(opts):
            for t in ts:
                tri.append(t); fo.append((i, o))
    T = np.asarray(tri, np.int64); fo = np.asarray(fo)
    nT = len(T)
    E = np.concatenate([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]])            # edge k of triangle k % nT
    et = np.tile(np.arange(nT), 3)
    A, B, C = X(T[:, 0]), X(T[:, 1]), X(T[:, 2])
    n = np.cross(B - A, C - A)                                                  # (nT, 3)
    p, q = X(E[:, 0]), X(E[:, 1])                                               # (nE, 3)
    dp = np.einsum('ek,tk->et', p, n) - (A * n).sum(1)[None, :]
    dq = np.einsum('ek,tk->et', q, n) - (A * n).sum(1)[None, :]
    nn = (n * n).sum(1)
    s = np.sqrt(nn)[None, :] * np.linalg.norm(q - p, axis=1)[:, None]
    cand = (dp * dq < 0) & (np.abs(dp - dq) > eps * s)
    t = np.where(cand, dp / np.where(cand, dp - dq, 1), 0)
    cand &= (t > eps) & (t < 1 - eps)
    hit = np.zeros_like(cand)
    ei, ti = np.nonzero(cand)
    if len(ei):
        x = p[ei] + t[ei, ti][:, None] * (q[ei] - p[ei])
        a, b, c, nv = A[ti], B[ti], C[ti], n[ti]
        w = np.minimum(np.minimum((np.cross(b - a, x - a) * nv).sum(1), (np.cross(c - b, x - b) * nv).sum(1)), (np.cross(a - c, x - c) * nv).sum(1))
        ok = w > eps * nn[ti]
        # an edge touching a corner of the triangle does not count
        shared = (E[ei][:, :, None] == T[ti][:, None, :]).any((1, 2))
        ok &= ~shared
        hit[ei[ok], ti[ok]] = True
    # triangle against triangle, then face option against face option
    tt = np.zeros((nT, nT), bool)
    e2, t2 = np.nonzero(hit)
    tt[et[e2], t2] = True
    tt |= tt.T
    nF = len(options)
    nO = max(len(o) for o in options)
    key = fo[:, 0] * nO + fo[:, 1]
    M = np.zeros((nF * nO, nF * nO), bool)
    a_, b_ = np.nonzero(tt)
    M[key[a_], key[b_]] = True
    M = M.reshape(nF, nO, nF, nO)
    nopt = np.array([len(o) for o in options])
    for i in range(nF):
        for j in range(i + 1, nF):
            if M[i, :nopt[i], j, :nopt[j]].all():
                return i, j
    return None


def _star_parts(loops, X, mode, newpt, depth=3, budget=None):
    """Divide a closed surface (outward loops) into parts each filled from one point: [(loops, point id)],
    or None. newpt(coordinates) -> id of a new point (points of failed tries are left unused).

    The surface is cut in two sets of loops S1, S2 along the edges between them. Each ring of those
    edges is closed by a fan of triangles from a new point at the ring's middle (a wall inside the
    cell); S1 with the walls and S2 with the walls turned round are filled from a point each, or divided
    again the same way."""
    budget = budget if budget is not None else [200]       # point searches allowed for this cell
    x, L = _star_point(loops, X, mode)
    budget[0] -= 1
    if x is not None:
        return [(L, newpt(x))]
    if depth == 0 or budget[0] <= 0:
        return None
    n, a, own, size = _loop_planes(loops, X, mode == 'both')
    t0, x0 = _deepest_point(n, a, size)
    dist = np.full(len(loops), np.inf)
    np.minimum.at(dist, own, ((x0 - a) * n).sum(1))
    edge = {}
    for i, l in enumerate(loops):
        for k in range(len(l)):
            edge[(l[k], l[(k + 1) % len(l)])] = i
    nb = [[edge.get((l[(k + 1) % len(l)], l[k]), -1) for k in range(len(l))] for l in loops]
    if any(j < 0 for r in nb for j in r):
        return None                                        # not a closed surface
    # ways to cut: the loops not seen from the deepest point (and rings round them); planes across the cell
    tries = []
    unseen = dist <= 1e-3 * size
    for grow in range(3):
        tries.append(unseen.copy())
        unseen = unseen | np.array([any(unseen[j] for j in nb[i]) for i in range(len(loops))])
    cen = np.array([X(np.asarray(l, np.int64)).mean(0) for l in loops])
    dirs = list(np.linalg.svd(cen - cen.mean(0), full_matrices=False)[2])
    dirs += [n[own == i].mean(0) for i in np.flatnonzero(dist <= 1e-3 * size)][:4]
    for d in dirs:
        h = cen @ d
        for cut in [x0 @ d] + list(np.quantile(h, [0.5, 0.3, 0.7])):
            tries.append(h > cut)
    # each way: both parts at once if it can; then the ways with one part done, the other divided again
    done = set()
    cands = []
    for un in tries:
        key = un.tobytes()
        if un.all() or not un.any() or key in done:
            continue
        done.add(key)
        S1 = [loops[i] for i in np.flatnonzero(~un)]
        S2 = [loops[i] for i in np.flatnonzero(un)]
        nxt = {}
        for i in np.flatnonzero(~un):
            l = loops[i]
            for k in range(len(l)):
                if un[nb[i][k]]:
                    nxt.setdefault(l[k], []).append(l[(k + 1) % len(l)])
        wall1, wall2 = [], []                              # the rings, each closed by a fan from its middle
        while nxt:
            u = next(iter(nxt)); ring = []
            while u in nxt:
                v = nxt[u].pop()
                if not nxt[u]:
                    del nxt[u]
                ring.append((u, v)); u = v
            mid = newpt(X(np.asarray([e[0] for e in ring], np.int64)).mean(0), temporary=True)
            wall1 += [(v, u, mid) for u, v in ring]
            wall2 += [(u, v, mid) for u, v in ring]
        got = []
        for part in (S1 + wall1, S2 + wall2):
            if budget[0] <= 0:
                return None
            x, L = _star_point(part, X, mode)
            budget[0] -= 1
            got.append((part, None if x is None else [(L, newpt(x))]))
        if got[0][1] is not None and got[1][1] is not None:
            return got[0][1] + got[1][1]
        cands.append(got)
    cands.sort(key=lambda g: (g[0][1] is None) + (g[1][1] is None))
    for got in cands:
        out = []
        for part, ok in got:
            sub = ok if ok is not None else _star_parts(part, X, mode, newpt, depth - 1, budget)
            if sub is None:
                break
            out += sub
        else:
            return out
        if budget[0] <= 0:
            return None
    return None


def su2_export(case, out, element_cells=False):
    """Write <out>/<case>.su2. Returns counts. Cells SU2 does not know are divided into pyramids and
    tetrahedra (see the notes above)."""
    from layer_report import Mesh
    m = Mesh(case)
    if any(p['type'] == 'empty' and p['n'] for p in m.patches):
        raise ExportError('this is a 2D mesh (empty patches); the SU2 export handles 3D meshes only')
    P = m.P
    nP0 = len(P)
    fOff, fIdx, own, nei, nInt = m.fOff, m.fIdx, m.own, m.nei, m.nInt
    nF, nC = m.nFaces, m.nCells
    fSize = np.diff(fOff)

    # the centre each split cell is divided around: the volume centroid, as checkMesh's pyramid test uses
    # (every face then sees it from the right side on a mesh that passes checkMesh)
    est = m.cCentre
    V3 = np.zeros(nC); C3 = np.zeros((nC, 3))
    v = np.einsum('ij,ij->i', m.fArea, m.fCentre - est[own])
    np.add.at(V3, own, v); np.add.at(C3, own, v[:, None] * (0.75 * m.fCentre + 0.25 * est[own]))
    v = -np.einsum('ij,ij->i', m.fArea[:nInt], m.fCentre[:nInt] - est[nei])
    np.add.at(V3, nei, v); np.add.at(C3, nei, v[:, None] * (0.75 * m.fCentre[:nInt] + 0.25 * est[nei]))
    centroid = np.where(np.abs(V3)[:, None] > 0, C3 / np.where(V3 == 0, 1, V3)[:, None], est)

    # faces of each cell (CSR), with the side
    cells_f = np.concatenate([own, nei])
    faces_f = np.concatenate([np.arange(nF), np.arange(nInt)])
    side = np.concatenate([np.ones(nF, bool), np.zeros(nInt, bool)])
    order = np.argsort(cells_f, kind='stable')
    cells_f, faces_f, side = cells_f[order], faces_f[order], side[order]
    cOff = np.concatenate([[0], np.cumsum(np.bincount(cells_f, minlength=nC))])

    # candidates by face counts
    ntri = np.bincount(cells_f, weights=(fSize[faces_f] == 3), minlength=nC).astype(int)
    nquad = np.bincount(cells_f, weights=(fSize[faces_f] == 4), minlength=nC).astype(int)
    nfc = np.diff(cOff)
    kind = np.zeros(nC, np.int8)                     # 0 split, 1 tet, 2 pyramid, 3 prism, 4 hex
    kind[(nfc == 4) & (ntri == 4)] = 1
    kind[(nfc == 5) & (ntri == 4) & (nquad == 1)] = 2
    kind[(nfc == 5) & (ntri == 2) & (nquad == 3)] = 3
    kind[(nfc == 6) & (nquad == 6)] = 4

    newP = []                                        # added points: cell points, face points
    faceDiv = {}                                     # face of more than four corners -> its triangles, in its own order
    elems = {10: [], 14: [], 13: [], 12: []}         # VTK types: tet, pyramid, wedge, hex
    elemCell = {10: [], 14: [], 13: [], 12: []}      # the cell each element comes from
    divided = []                                     # cells SU2 does not know
    nParts = [0, 0]                                  # cells divided in parts, parts
    nNotStar = [0]

    def face_pts(f, outward):
        v = fIdx[fOff[f]:fOff[f + 1]]
        return v if outward else v[::-1]

    def face_division(f):
        tris = faceDiv.get(f)
        if tris is None:
            v = fIdx[fOff[f]:fOff[f + 1]]
            how, x = _polygon_division(P[v], m.fCentre[f], m.fArea[f])
            if how == 'point':
                i = nP0 + len(newP); newP.append(x)
                tris = [(v[k], v[(k + 1) % len(v)], i) for k in range(len(v))]
            else:
                tris = [(v[a], v[b], v[c]) for a, b, c in x]
            faceDiv[f] = tris = [tuple(int(i) for i in t) for t in tris]
        return tris

    def X(ids, loc):
        """Coordinates of points: the mesh's, added ones, and (ids -1, -2, ...) those of loc."""
        out = np.empty(ids.shape + (3,))
        m0 = (ids >= 0) & (ids < nP0)
        out[m0] = P[ids[m0]]
        m1 = ids >= nP0
        if m1.any():
            out[m1] = [newP[i - nP0] for i in ids[m1]]
        m2 = ids < 0
        if m2.any():
            out[m2] = [loc[-i - 1] for i in ids[m2]]
        return out

    def closes(parts, loops):
        """The elements of the parts pair up their inside faces and leave exactly the cell's faces."""
        def key(t):
            k = t.index(min(t)); return t[k:] + t[:k]
        cnt = {}

        def add(t, s):
            k = key(tuple(int(x) for x in t)); cnt[k] = cnt.get(k, 0) + s
        for ls, p in parts:
            for l in ls:
                add(l, 1)
                for k in range(len(l)):
                    add((l[(k + 1) % len(l)], l[k], p), 1)
        for l in loops:
            add(l, -1)
        left = {k: n for k, n in cnt.items() if n}
        for k in list(left):                         # a face and its reverse cancel
            r = key(k[::-1])
            if r != k and r in left:
                s = min(left[k], left[r]); left[k] -= s; left[r] -= s
        return not any(left.values())

    def surface(cells):
        """The faces round a set of cells: [(outward loops of three or four corners, the ways the face may be
        divided)]; faces between two of the cells are left out."""
        cs = set(cells)
        out = []
        for c in cells:
            for k in range(cOff[c], cOff[c + 1]):
                f = faces_f[k]
                if f < nInt and own[f] in cs and nei[f] in cs:
                    continue
                if f in faceDiv or fSize[f] > 4:
                    ls = [t if side[k] else t[::-1] for t in face_division(f)]
                    out.append((ls, [ls]))
                else:
                    l = tuple(int(x) for x in face_pts(f, side[k]))
                    if len(l) == 3:
                        out.append(([l], [[l]]))
                    else:
                        a, b, c_, d = l
                        out.append(([l], [[(a, b, c_), (a, c_, d)], [(b, c_, d), (b, d, a)]]))
        return out, [f for c in cells for f in faces_f[cOff[c]:cOff[c + 1]] if not (f < nInt and own[f] in cs and nei[f] in cs)]

    def solve(cells, search=True, budget=200):
        """Divide a cell (or a set of cells together): (parts [(loops, point id)], points of the parts, loops,
        faces that cross each other); parts None when no division was found. search: also in parts."""
        faces, fids = surface(cells)
        loops = [l for ls, _ in faces for l in ls]
        loc = []
        Xc = lambda ids: X(ids, loc)                 # noqa: E731

        def newpt(x, temporary=False):
            loc.append(np.asarray(x, float)); return -len(loc)
        w = np.abs(m.cVol[cells])
        g = (centroid[cells] * w[:, None]).sum(0) / w.sum() if w.sum() > 0 else centroid[cells].mean(0)
        # the centroid, quadrilaterals seen right along both diagonals or along the one each is turned to
        n, a, _, size = _loop_planes(loops, Xc, True)
        if ((g - a) * n).sum(1).min() > 1e-4 * size:
            return [(loops, newpt(g))], loc, loops, None
        L = _turn_quads(loops, Xc, g)
        n, a, _, size = _loop_planes(L, Xc, False)
        if ((g - a) * n).sum(1).min() > 1e-4 * size:
            return [(L, newpt(g))], loc, loops, None
        for mode in ('both', 'free'):                # the point deepest inside
            x, L = _star_point(loops, Xc, mode, g)
            if x is not None:
                return [(L, newpt(x))], loc, loops, None
        # faces that cross each other however they are split: no division into elements of positive volume
        # exists (the cell is tangled); do not search
        cr = _crossing_faces([o for _, o in faces], Xc)
        if cr is not None or not search:
            return None, loc, loops, (fids[cr[0]], fids[cr[1]]) if cr is not None else None
        for mode in ('both', 'free'):                # in parts
            del loc[:]
            parts = _star_parts(loops, Xc, mode, newpt, budget=[budget])
            if parts is not None and closes(parts, loops):
                return parts, loc, loops, None
        return None, loc, loops, None

    def emit(c, parts, loc):
        ids = {}
        for i in sorted({p for _, p in parts} | {x for ls, _ in parts for l in ls for x in l if x < 0}, reverse=True):
            ids[i] = nP0 + len(newP); newP.append(loc[-i - 1])
        for ls, p in parts:
            cc = ids[p]
            for l in ls:
                l = tuple(ids.get(x, x) for x in l)
                # seen from outside the cell the loop runs l0, l1, ...; turned round, its normal points at the point
                if len(l) == 3:
                    elems[10].append((l[2], l[1], l[0], cc)); elemCell[10].append(c)
                else:
                    elems[14].append((l[3], l[2], l[1], l[0], cc)); elemCell[14].append(c)

    # Hexahedra, nearly all cells of a snapped mesh, all at once: the same rule as in the loop below (the
    # first face is the bottom; each of its corners has one neighbour off the bottom, the corner above it).
    # A cell that does not pass here is left to the loop.
    done = np.zeros(nC, bool)
    hexRows = []
    allHexes = np.flatnonzero(kind == 4)
    for start in range(0, len(allHexes), 100000):                                    # in pieces: 40 candidates per cell
        hexes = allHexes[start:start + 100000]
        rows = cOff[hexes][:, None] + np.arange(6)
        quads = fIdx[fOff[faces_f[rows]][:, :, None] + np.arange(4)]                 # (cells, 6 faces, 4 corners)
        L = np.where(side[rows][:, :, None], quads, quads[:, :, ::-1])               # as seen from outside the cell
        srt = np.sort(L.reshape(len(hexes), 24), axis=1)
        ok = (np.diff(srt, axis=1) != 0).sum(1) + 1 == 8                             # eight different corners
        bot = L[:, 0, :]
        rest, before, after = L[:, 1:, :], np.roll(L[:, 1:, :], 1, axis=2), np.roll(L[:, 1:, :], -1, axis=2)
        up = np.zeros((len(hexes), 4), np.int64)
        for j in range(4):
            at = rest == bot[:, j][:, None, None]
            cand = np.concatenate([np.where(at, before, -1).reshape(len(hexes), 20), np.where(at, after, -1).reshape(len(hexes), 20)], axis=1)
            cand[(cand[:, :, None] == bot[:, None, :]).any(2)] = -1                   # neighbours on the bottom do not count
            hi = cand.max(1)
            lo = np.where(cand < 0, np.iinfo(np.int64).max, cand).min(1)
            ok &= (hi >= 0) & (lo == hi)                                              # exactly one corner above
            up[:, j] = hi
        ok &= (np.diff(np.sort(up, axis=1), axis=1) != 0).all(1)                      # four different ones
        done[hexes[ok]] = True
        hexRows.append(np.c_[bot[ok][:, ::-1], up[ok][:, ::-1]])                      # bottom face turned towards the top
        elemCell[12].append(hexes[ok])
    if hexRows:
        elems[12] = [tuple(r) for r in np.vstack(hexRows).tolist()]
        elemCell[12] = np.concatenate(elemCell[12]).tolist()

    for c in np.flatnonzero(~done):
        kd = kind[c]
        if kd == 0:
            divided.append(c)
            continue
        fs = [(faces_f[k], side[k]) for k in range(cOff[c], cOff[c + 1])]
        loops = [face_pts(f, s) for f, s in fs]
        pts = set(int(x) for l in loops for x in l)
        want = {1: 4, 2: 5, 3: 6, 4: 8}[kd]
        if len(pts) != want:
            kind[c] = 0; divided.append(c)
            continue
        if kd == 1:
            b = loops[0]; top = (pts - set(int(x) for x in b)).pop()
            elems[10].append((b[2], b[1], b[0], top)); elemCell[10].append(c)
        elif kd == 2:
            b = [l for l in loops if len(l) == 4][0]; top = (pts - set(int(x) for x in b)).pop()
            elems[14].append((b[3], b[2], b[1], b[0], top)); elemCell[14].append(c)
        else:
            b = [l for l in loops if len(l) == (3 if kd == 3 else 4)][0]
            bset = set(int(x) for x in b)
            nb = {}
            for l in loops:
                n = len(l)
                for i in range(n):
                    u, w = int(l[i]), int(l[(i + 1) % n])
                    nb.setdefault(u, set()).add(w); nb.setdefault(w, set()).add(u)
            up = []
            for v in b:
                cand = nb[int(v)] - bset
                if len(cand) != 1:
                    up = None; break
                up.append(cand.pop())
            if up is None or len(set(up)) != len(b):
                kind[c] = 0; divided.append(c)
                continue
            if kd == 4:
                # bottom face with its normal pointing at the top face
                elems[12].append((b[3], b[2], b[1], b[0], up[3], up[2], up[1], up[0])); elemCell[12].append(c)
            else:
                # VTK wedge: the first triangle's normal points away from the second
                elems[13].append((b[0], b[1], b[2], up[0], up[1], up[2])); elemCell[13].append(c)

    # A hexahedron, prism, pyramid or tetrahedron SU2 would see with zero or negative volume (a cell warped
    # so far that the tetrahedra SU2 splits it into do not add up positive) is divided like the other cells.
    for vt in (12, 13, 14, 10):
        if not elems[vt]:
            continue
        e = np.asarray(elems[vt], np.int64)
        vol = np.zeros(len(e))
        for i0, i1, i2, i3 in _SU2_TETS[vt]:
            A = P[e[:, i0]]
            vol += np.einsum('ij,ij->i', np.cross(P[e[:, i1]] - A, P[e[:, i2]] - A), P[e[:, i3]] - A)
        bad = vol <= 0
        if bad.any():
            cells = np.asarray(elemCell[vt], np.int64)
            divided += cells[bad].tolist()
            kind[cells[bad]] = 0
            elems[vt] = [t for t, b in zip(elems[vt], bad) if not b]
            elemCell[vt] = cells[~bad].tolist()
    nSplit = len(divided)
    isDiv = np.zeros(nC, bool); isDiv[divided] = True
    t0 = time.time()
    result = {c: solve([c]) for c in divided}
    t1 = time.time()
    # A cell no division was found for is divided together with divided cells beside it: beside one of
    # the faces that cross when it is tangled (two of its faces cross each other: the mesher left it folded
    # over itself, though the mesh check passes; no division of the cell alone exists), else beside any of
    # its faces. The elements fill the set of cells, whose volume is kept; the faces round the set are
    # divided as before, so the cells round it do not change.
    together = {}                                    # first cell of a set -> the set

    def beside(U, fs):
        """The cells beside faces fs of the set U: divided cells first, then by the number of faces they
        share with U."""
        cnt = {}
        for f in fs:
            if f < nInt:
                for d in (int(own[f]), int(nei[f])):
                    if d not in U:
                        cnt[d] = cnt.get(d, 0) + 1
        return sorted(cnt, key=lambda d: (not isDiv[d], -cnt[d], d))
    headOf = {}
    for c in divided:
        if result[c][0] is not None or c in headOf:
            continue
        U = [c]; r = result[c]; heads = set()
        while r[0] is None and len(U) < 12:
            if r[3] is not None:                     # beside both faces that cross
                cand = beside(U, r[3])
                cand = [d for d in cand if isDiv[d]][:2] or cand[:1]
            else:
                cand = beside(U, [f for d in U for f in faces_f[cOff[d]:cOff[d + 1]]])[:1]
            if not cand:
                break
            for d in cand:                           # a cell of a set already made brings its whole set
                if d in headOf:
                    h = headOf[d]
                    if h not in heads:
                        heads.add(h); U += [e for e in together[h] if e not in U]
                elif d not in U:
                    U.append(d)
            r = solve(U, budget=40)
        if r[0] is not None:
            for h in heads:
                del together[h]
            result[c] = r; together[c] = U
            for d in U:
                headOf[d] = c
    inSet = {d for h, U in together.items() for d in U if d != h}
    absorbed = {d for U in together.values() for d in U if not isDiv[d]}   # hexahedra etc. taken into a set
    t2 = time.time()
    if absorbed:
        for vt in elems:
            keep = [i for i, d in enumerate(elemCell[vt]) if d not in absorbed]
            if len(keep) < len(elems[vt]):
                elems[vt] = [elems[vt][i] for i in keep]; elemCell[vt] = [elemCell[vt][i] for i in keep]
    nTangled = [0, 0]
    for c in divided:
        if c in inSet:
            continue
        parts, loc, loops, cr = result[c]
        if parts is None:                            # the elements may be inverted
            nNotStar[0] += 1; nTangled[1] += cr is not None
            del loc[:]
            loc.append(centroid[c]); parts = [(loops, -1)]
        elif len(parts) > 1:
            nParts[0] += 1; nParts[1] += len(parts)
        if c in together:
            nTangled[0] += len(together[c])
        emit(c, parts, loc)

    allP = np.vstack([P, np.array(newP)]) if newP else P
    name = Path(case).resolve().name
    target = out / (name + '.su2')
    nElem = sum(len(v) for v in elems.values())
    with open(target, 'w') as f:
        f.write('%% SU2 mesh written by cfMesh v2 (tools/export/export_mesh.py) from %s\n' % name)
        f.write('NDIME= 3\nNELEM= %d\n' % nElem)
        for vt in (12, 13, 14, 10):
            if elems[vt]:
                a = np.asarray(elems[vt], np.int64)
                np.savetxt(f, np.column_stack([np.full(len(a), vt, np.int64), a]), fmt='%d')
        f.write('NPOIN= %d\n' % len(allP))
        np.savetxt(f, allP, fmt='%.15g')
        patches = [p for p in m.patches if p['n'] > 0]
        f.write('NMARK= %d\n' % len(patches))
        nB = 0
        for p in patches:
            rows = []
            for fi in range(p['start'], p['start'] + p['n']):
                v = fIdx[fOff[fi]:fOff[fi + 1]]
                if fi in faceDiv:
                    rows += ['5 %d %d %d' % t for t in faceDiv[fi]]
                elif len(v) == 3:
                    rows.append('5 %d %d %d' % tuple(v))
                elif len(v) == 4:
                    rows.append('9 %d %d %d %d' % tuple(v))
                else:                        # cannot happen: its cell was divided
                    raise ExportError('boundary face %d has %d points but its cell was not divided' % (fi, len(v)))
            f.write('MARKER_TAG= %s\nMARKER_ELEMS= %d\n' % (p['name'], len(rows)))
            f.write('\n'.join(rows) + '\n')
            nB += len(rows)
    res = dict(file=str(target), cells=int(nC), cellsSplit=int(nSplit), cellsInParts=int(nParts[0]), parts=int(nParts[1]),
               cellsDividedTogether=int(nTangled[0]), cellsTangledLeft=int(nTangled[1]),
               elements=int(nElem), points=int(len(allP)), pointsAdded=int(len(newP)), cellsNotStarShaped=int(nNotStar[0]),
               hexahedra=len(elems[12]), prisms=len(elems[13]), pyramids=len(elems[14]),
               tetrahedra=len(elems[10]), boundaryElements=int(nB), markers=[p['name'] for p in patches])
    if element_cells:                                # for tests: the cell of each element, in the file's order
        res['sets'] = [[int(d) for d in U] for U in together.values()]
        res['secondsCells'] = round(t1 - t0, 1); res['secondsSets'] = round(t2 - t1, 1)
        res['cellsNotStarShapedIds'] = [int(c) for c in divided if c not in inSet and result[c][0] is None]
        res['elementCells'] = np.concatenate([np.asarray(elemCell[vt], np.int64) for vt in (12, 13, 14, 10)])
    return res


def export(case, fmt, out=None):
    case = Path(case).resolve()
    if fmt not in FORMATS:
        raise ExportError('unknown format %s; choose one of %s' % (fmt, ', '.join(FORMATS)))
    if not has_mesh(case):
        raise ExportError('no mesh in %s (constant/polyMesh); run the mesher first' % case)
    out = Path(out).resolve() if out else case / 'export' / fmt
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    info = su2_export(case, out) if fmt == 'su2' else export_openfoam(case, fmt, out)
    files = sorted(str(p.relative_to(out)) for p in out.rglob('*') if p.is_file() and p.name != 'log.export')
    size = sum((out / f).stat().st_size for f in files)
    res = dict(format=fmt, label=FORMATS[fmt]['label'], directory=str(out), files=files[:40], nFiles=len(files),
               megabytes=round(size / 1e6, 2), seconds=round(time.time() - t0, 1), note=FORMATS[fmt]['note'])
    res.update(info)
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('case', nargs='?')
    ap.add_argument('format', nargs='?')
    ap.add_argument('--out')
    ap.add_argument('--json', action='store_true')
    ap.add_argument('--list', action='store_true')
    a = ap.parse_args()
    if a.list or not a.case or not a.format:
        for k, v in FORMATS.items():
            print('%-8s %s\n         read by: %s\n         %s' % (k, v['label'], v['reads'], v['note']))
        return 0
    try:
        r = export(a.case, a.format, a.out)
    except ExportError as e:
        print(json.dumps({'error': str(e)}) if a.json else 'error: %s' % e)
        return 1
    if a.json:
        print(json.dumps(r))
    else:
        print('%s: %d file(s), %.2f MB, in %s (%.1f s)' % (r['label'], r['nFiles'], r['megabytes'], r['directory'], r['seconds']))
        if a.format == 'su2':
            print('  %d cells -> %d elements (%d hexahedra, %d prisms, %d pyramids, %d tetrahedra); %d cells split, %d points added'
                  % (r['cells'], r['elements'], r['hexahedra'], r['prisms'], r['pyramids'], r['tetrahedra'], r['cellsSplit'], r['pointsAdded']))
            if r['cellsInParts'] or r['cellsDividedTogether']:
                print('  %d cells not star-shaped divided in %d parts; %d tangled cells and cells beside them divided together'
                      % (r['cellsInParts'], r['parts'], r['cellsDividedTogether']))
            if r['cellsNotStarShaped']:
                print('  WARNING: no division into elements of positive volume found for %d cells (%d of them tangled: two of the'
                      ' cell\'s own faces cross each other); some of their elements are inverted in SU2' % (r['cellsNotStarShaped'], r['cellsTangledLeft']))
        print('  ' + r['note'])
    return 0


if __name__ == '__main__':
    sys.exit(main())
