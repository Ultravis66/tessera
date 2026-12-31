#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Pre-processor geometry engine: a triangulated surface with named patches and
the operations that prepare it for meshing.

    Model.load(path)                       .stl (solids = patches), .fms, .obj, .vtk
    model.apply(op, **args) -> str         one operation, returns a one-line description
    model.state()                          patches, bounding box, checks
    model.write(path)                      .fms (patches with types) or .stl

Operations (apply): scale, translate, rotate, mirror, rename_patch, set_type,
merge_patches, delete_patch, split_by_angle, assign_region, flip_patch, add_box,
add_sphere, add_cylinder, weld, fill_holes, cut_plane, chamfer, blend, remove_and_heal, close_gap,
fill_corner, add_outline (a slab from an outline: see outline.py), split_by_plane.

Features edit tessellated geometry. NumPy and SciPy handle topology and coordinates.
VTK triangulates caps and performs surface booleans.

Command line (checks only):  surface.py <file>
"""
import json
import math
import re
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'mesher_mcp'))
from geometry import read_any  # noqa: E402

PATCH_TYPES = ('wall', 'patch', 'symmetryPlane', 'symmetry', 'cyclic', 'wedge', 'empty')


class OpError(Exception):
    pass


def guess_type(name):
    n = name.lower()
    if re.search(r'inlet|outlet|farfield|far_field|freestream|atmosphere|opening|open', n):
        return 'patch'
    if 'symm' in n:
        return 'symmetryPlane'
    if 'period' in n or 'cyclic' in n:
        return 'patch'
    return 'wall'


def _fms_types(path):
    """The patch types an .fms file carries (name, type pairs)."""
    text = Path(path).read_text(errors='replace')
    m = re.search(r'(\d+)\s*\(([^()]*)\)', text)
    words = m.group(2).split() if m else []
    return dict(zip(words[0::2], words[1::2]))


def _vtk_triangles(V, T):
    import vtk
    from vtk.util import numpy_support as ns
    pd, pts, ca = vtk.vtkPolyData(), vtk.vtkPoints(), vtk.vtkCellArray()
    pts.SetData(ns.numpy_to_vtk(np.ascontiguousarray(V, float), deep=True))
    pd.SetPoints(pts)
    ca.SetCells(len(T), ns.numpy_to_vtkIdTypeArray(np.hstack([np.full((len(T), 1), 3, np.int64), np.asarray(T, np.int64)]).ravel(), deep=True))
    pd.SetPolys(ca)
    return pd


def _turned(k):
    """The k-th of a row of rotations that have nothing to do with the axes."""
    q = np.random.default_rng(k).normal(size=4)
    w, x, y, z = q / np.linalg.norm(q)
    return np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
                     [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
                     [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)]])


def _boolean_raw(pds, code):
    """VTK's loop boolean of two closed triangle surfaces: points, triangles, and whether the result is closed."""
    import vtk
    from vtk.util import numpy_support as ns
    f = vtk.vtkLoopBooleanPolyDataFilter()
    f.SetInputData(0, pds[0])
    f.SetInputData(1, pds[1])
    f.SetOperation(code)
    f.Update()
    tri = vtk.vtkTriangleFilter()
    tri.SetInputConnection(f.GetOutputPort())
    clean = vtk.vtkCleanPolyData()
    clean.SetInputConnection(tri.GetOutputPort())
    clean.Update()
    o = clean.GetOutput()
    if not o.GetNumberOfPolys():
        return np.zeros((0, 3)), np.zeros((0, 3), np.int64), False
    V = ns.vtk_to_numpy(o.GetPoints().GetData()).astype(float)
    T = ns.vtk_to_numpy(o.GetPolys().GetData()).reshape(-1, 4)[:, 1:].astype(np.int64)
    q = V[T]
    T = T[np.linalg.norm(np.cross(q[:, 1] - q[:, 0], q[:, 2] - q[:, 0]), axis=1) > 0]
    e = np.sort(np.vstack([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]]), axis=1)
    _, cnt = np.unique(e, axis=0, return_counts=True)
    return V, T, bool((cnt == 2).all())


def _boolean_child(src, out):
    """The child process of Model.op_boolean: the operations named in `src` on its two bodies, into `out`."""
    import vtk
    vtk.vtkObject.GlobalWarningDisplayOff()
    with np.load(src) as z:
        pds = [_vtk_triangles(z['V0'], z['T0']), _vtk_triangles(z['V1'], z['T1'])]
        codes = [int(c) for c in z['codes']]
    res = {}
    for k, code in enumerate(codes):
        V, T, closed = _boolean_raw(pds, code)
        res['V%d' % k], res['T%d' % k], res['closed%d' % k] = V, T, np.array(closed)
    np.savez(out, **res)


CAD_TYPES = ('.step', '.stp', '.iges', '.igs', '.brep')

class Model:
    def __init__(self, P, T, R, patches, source=''):
        self.P = np.asarray(P, float).reshape(-1, 3)
        self.T = np.asarray(T, np.int64).reshape(-1, 3)
        self.R = np.asarray(R, np.int64).reshape(-1)
        self.patches = [dict(p) for p in patches]      # {'name', 'type'}
        self.source = source

    # ------------------------------------------------------------- input ----
    @classmethod
    def load(cls, path, per_circle=48, max_size=0.05):
        """A surface file, or a CAD file (STEP, IGES, BREP: every CAD face a patch; per_circle and
        max_size set how fine its triangles are, see cad.read)."""
        path = Path(path)
        notes = []
        if path.suffix.lower() in CAD_TYPES:
            import cad
            done = {}
            try:
                names, V, T = cad.read(path, per_circle, max_size, report=done)
            except cad.CadUnavailable as e:
                raise OpError(str(e))
            except ValueError as e:
                raise OpError(str(e))
            if done.get('bodies'):
                notes.append('%d bodies: %s. Where two of them touch, the shared face is a patch of its own (A_to_B)' % (len(done['bodies']), ', '.join(done['bodies'])))
            if done.get('overlap'):
                notes.append('bodies that overlap (the shared space was given to the first): ' + ', '.join('%s and %s' % q for q in done['overlap']))
            if done.get('touching', 0) > cad.JOIN[0] * 1.01 * float(np.ptp(V, axis=0).max()):
                notes.append('edges of bodies less than %.2g apart were taken as one: they leave faces too narrow for a mesh' % done['touching'])
            if done.get('before'):
                notes.append('%d folded triangle edges taken out (the surface moved by %.2g at most)'
                             % (done['before'] - done['after'], done['largest_change']))
            if done.get('names'):
                notes.append('faces narrower than the tolerance, now part of a sharp edge: ' + ', '.join(done['names']))
        else:
            names, V, T = read_any(path)
        T = np.asarray(T, np.int64).reshape(-1, 4)
        types = _fms_types(path) if path.suffix.lower() == '.fms' else {}
        if not names:
            names = ['surface']
        patches = [{'name': n, 'type': types.get(n) if types.get(n) in PATCH_TYPES else guess_type(n)}
                   for n in names]
        m = cls(V, T[:, :3], T[:, 3], patches, str(path))
        m._drop_unused_points()
        if path.suffix.lower() in CAD_TYPES:
            m._drop_empty_patches()               # a face narrower than the tolerance may have no triangle left
        m.notes = notes
        return m

    def copy(self):
        return Model(self.P.copy(), self.T.copy(), self.R.copy(), self.patches, self.source)

    # ----------------------------------------------------------- helpers ----
    def _patch(self, name):
        for i, p in enumerate(self.patches):
            if p['name'] == name:
                return i
        raise OpError('no patch named %s' % name)

    def _new_patch(self, name, ptype=None):
        name = re.sub(r'[^A-Za-z0-9_.-]', '_', str(name).strip())
        if not name:
            raise OpError('give the patch a name (letters, digits, _ - .)')
        for i, p in enumerate(self.patches):
            if p['name'] == name:
                return i
        self.patches.append({'name': name, 'type': ptype or guess_type(name)})
        return len(self.patches) - 1

    def _drop_unused_points(self):
        used = np.zeros(len(self.P), bool)
        used[self.T.ravel()] = True
        if used.all():
            return
        new = np.cumsum(used) - 1
        self.P = self.P[used]
        self.T = new[self.T]

    def _drop_empty_patches(self):
        keep = [i for i in range(len(self.patches)) if (self.R == i).any()]
        if len(keep) == len(self.patches):
            return
        new = -np.ones(len(self.patches), np.int64)
        new[keep] = np.arange(len(keep))
        self.R = new[self.R]
        self.patches = [self.patches[i] for i in keep]

    def normals(self):
        a, b, c = self.P[self.T[:, 0]], self.P[self.T[:, 1]], self.P[self.T[:, 2]]
        return np.cross(b - a, c - a)        # twice the area vector

    def _edges(self):
        """Sorted edge per triangle side, and for every side the index of its edge."""
        e = np.sort(np.stack([self.T[:, [0, 1]], self.T[:, [1, 2]], self.T[:, [2, 0]]], 1).reshape(-1, 2), 1)
        key = e[:, 0] * (len(self.P) + 1) + e[:, 1]
        uniq, inv, count = np.unique(key, return_inverse=True, return_counts=True)
        return e, inv, count

    def _regions(self, angle, within=None):
        """Label of every triangle: connected through edges shared by exactly two
        triangles of the same patch that meet at less than angle degrees."""
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import connected_components
        m = len(self.T)
        e, inv, count = self._edges()
        tri = np.repeat(np.arange(m), 3)
        order = np.argsort(inv, kind='stable')
        inv_s, tri_s = inv[order], tri[order]
        two = count[inv_s] == 2
        first = np.r_[True, inv_s[1:] != inv_s[:-1]]
        a = tri_s[two & first]
        b = tri_s[two & ~first]
        n = self.normals()
        ln = np.linalg.norm(n, axis=1) + 1e-300
        cosang = np.einsum('ij,ij->i', n[a], n[b]) / (ln[a] * ln[b])
        ok = (self.R[a] == self.R[b]) & (cosang >= math.cos(math.radians(angle)))
        if within is not None:
            ok &= within[a] & within[b]
        g = coo_matrix((np.ones(ok.sum()), (a[ok], b[ok])), shape=(m, m))
        return connected_components(g, directed=False)[1]

    # ------------------------------------------------------------- state ----
    def checks(self):
        """Open and non-manifold edges, triangles without area or twice over, and triangles folded back onto
        their neighbour (the surface doubles back on itself: folds.py; a sharp edge is not counted)."""
        import folds
        e, inv, count = self._edges()
        area2 = np.linalg.norm(self.normals(), axis=1)
        srt = np.sort(self.T, 1)
        dup = len(srt) - len(np.unique(srt, axis=0))
        return {'openEdges': int((count == 1).sum()), 'nonManifoldEdges': int((count > 2).sum()),
                'degenerateTriangles': int((area2 <= 1e-30).sum()), 'duplicateTriangles': int(dup),
                'foldedTriangles': folds.count(self.P, self.T)}

    def state(self):
        area = 0.5 * np.linalg.norm(self.normals(), axis=1)
        lo, hi = (self.P.min(0), self.P.max(0)) if len(self.P) else (np.zeros(3), np.zeros(3))
        return {
            'source': self.source, 'points': int(len(self.P)), 'triangles': int(len(self.T)),
            'bounds': [lo.tolist(), hi.tolist()], 'diagonal': float(np.linalg.norm(hi - lo)),
            'patches': [{'name': p['name'], 'type': p['type'], 'triangles': int((self.R == i).sum()),
                         'area': float(area[self.R == i].sum())} for i, p in enumerate(self.patches)],
            'checks': self.checks(), 'types': list(PATCH_TYPES),
        }

    # -------------------------------------------------------- operations ----
    def apply(self, op, **a):
        fn = getattr(self, 'op_' + op, None)
        if fn is None:
            raise OpError('unknown operation %s' % op)
        try:
            return fn(**a)
        except (TypeError, ValueError, KeyError) as e:
            raise OpError('%s: %s' % (op, e))

    def op_chamfer(self, patches, size, name='chamfer'):
        from solid_features import edge_feature
        return edge_feature(self, patches, name, size)

    def op_blend(self, patches, size, name='blend', segments=8):
        if segments is None:
            raise OpError('use 2 to 32 segments across the blend')
        from solid_features import edge_feature
        return edge_feature(self, patches, name, size, segments)

    def op_close_gap(self, patches, gap=None, name=None):
        from close_gap import close_gap
        return close_gap(self, patches, gap, name)

    def op_fill_corner(self, patches, radius, angle=80.0, name=None):
        from fill_corner import fill_corner
        return fill_corner(self, patches, radius, angle, name)

    def op_remove_and_heal(self, patches, name=None):
        from solid_features import remove_and_heal
        return remove_and_heal(self, patches, name)

    # transforms
    def op_scale(self, factor):
        f = np.asarray(factor, float) * np.ones(3)
        if (f == 0).any():
            raise OpError('scale factor must not be zero')
        self.P *= f
        if np.prod(f) < 0:
            self.T = self.T[:, [0, 2, 1]]
        return 'scale by %s' % ('%g' % f[0] if np.allclose(f, f[0]) else '(%g %g %g)' % tuple(f))

    def op_translate(self, vector):
        v = np.asarray(vector, float).reshape(3)
        self.P += v
        return 'move by (%g %g %g)' % tuple(v)

    def op_rotate(self, axis, angle, origin=(0, 0, 0)):
        ax = {'x': (1, 0, 0), 'y': (0, 1, 0), 'z': (0, 0, 1)}.get(axis, axis) if isinstance(axis, str) else axis
        k = np.asarray(ax, float)
        k /= np.linalg.norm(k)
        o = np.asarray(origin if origin is not None else (0, 0, 0), float).reshape(3)
        t = math.radians(float(angle))
        v = self.P - o
        self.P = o + v * math.cos(t) + np.cross(k, v) * math.sin(t) + np.outer(v @ k, k) * (1 - math.cos(t))
        return 'rotate %g deg about %s%s' % (float(angle), axis if isinstance(axis, str) else tuple(ax),
                                             ' through (%g %g %g)' % tuple(o) if o.any() else '')

    def op_mirror(self, axis, position=0.0, keep=False):
        i = 'xyz'.index(axis)
        Q = self.P.copy()
        Q[:, i] = 2 * float(position) - Q[:, i]
        if keep:
            # a cap lying in the mirror plane (a symmetry patch) would become a wall inside
            tol = 1e-9 * (float(np.linalg.norm(self.P.max(0) - self.P.min(0))) or 1.0)
            inplane = (np.abs(self.P[self.T][:, :, i] - float(position)) <= tol).all(1)
            self.T, self.R = self.T[~inplane], self.R[~inplane]
            n = len(self.P)
            self.P = np.vstack([self.P, Q])
            self.T = np.vstack([self.T, self.T[:, [0, 2, 1]] + n])
            self.R = np.r_[self.R, self.R]
            self.op_weld()
        else:
            self.P = Q
            self.T = self.T[:, [0, 2, 1]]
        return 'mirror in %s = %g%s' % (axis, float(position), ', original kept' if keep else '')

    # patches
    def op_rename_patch(self, patch, name):
        i = self._patch(patch)
        name = re.sub(r'[^A-Za-z0-9_.-]', '_', str(name).strip())
        if not name:
            raise OpError('give the patch a name (letters, digits, _ - .)')
        if any(p['name'] == name for j, p in enumerate(self.patches) if j != i):
            raise OpError('a patch named %s exists already (merge them instead)' % name)
        self.patches[i]['name'] = name
        return 'rename %s to %s' % (patch, name)

    def op_set_type(self, patch, type):
        if type not in PATCH_TYPES:
            raise OpError('type must be one of %s' % ', '.join(PATCH_TYPES))
        self.patches[self._patch(patch)]['type'] = type
        return '%s is now type %s' % (patch, type)

    def op_merge_patches(self, patches, name):
        ids = [self._patch(p) for p in patches]
        if len(ids) < 2:
            raise OpError('choose two or more patches to merge')
        self.R[np.isin(self.R, ids[1:])] = ids[0]
        self.patches[ids[0]]['name'] = '__merge__'
        self._drop_empty_patches()
        i = self._patch('__merge__')
        name = re.sub(r'[^A-Za-z0-9_.-]', '_', str(name).strip()) or patches[0]
        if any(p['name'] == name for j, p in enumerate(self.patches) if j != i):
            raise OpError('a patch named %s exists already' % name)
        self.patches[i]['name'] = name
        return 'merge %s into %s' % (', '.join(patches), name)

    def op_delete_patch(self, patch):
        i = self._patch(patch)
        keep = self.R != i
        if not keep.any():
            raise OpError('that would delete the whole surface')
        self.T, self.R = self.T[keep], self.R[keep]
        self._drop_empty_patches()
        self._drop_unused_points()
        return 'delete patch %s' % patch

    def op_split_by_angle(self, patch, angle=30.0, min_triangles=1):
        """Each smooth piece of the patch (bounded by edges sharper than angle) becomes a patch."""
        i = self._patch(patch)
        sel = self.R == i
        lab = self._regions(float(angle), within=sel)
        labs, counts = np.unique(lab[sel], return_counts=True)
        big = [l for l, c in sorted(zip(labs, counts), key=lambda x: -x[1]) if c >= int(min_triangles)]
        if len(big) < 2:
            return 'split %s at %g deg: one piece, nothing to split' % (patch, float(angle))
        base, ptype = self.patches[i]['name'], self.patches[i]['type']
        for k, l in enumerate(big[1:], 1):
            j = self._new_patch('%s_%d' % (base, k), ptype)
            self.R[sel & (lab == l)] = j
        return 'split %s at %g deg into %d patches' % (patch, float(angle), len(big))

    def op_assign_region(self, patch, triangle, name, angle=30.0, type=None):
        """The smooth region around one triangle of a patch (index within the patch) moves to patch 'name'."""
        i = self._patch(patch)
        ids = np.flatnonzero(self.R == i)
        if not 0 <= int(triangle) < len(ids):
            raise OpError('no such triangle on %s' % patch)
        seed = ids[int(triangle)]
        lab = self._regions(float(angle), within=self.R == i)
        sel = lab == lab[seed]
        j = self._new_patch(name, type)
        self.R[sel] = j
        self._drop_empty_patches()
        return 'assign %d triangles of %s to %s' % (int(sel.sum()), patch, name)

    def op_split_in_region(self, patch, p0, p1, radius, inner_radius=0.0, name=None, type=None):
        """The triangles of a patch whose centres lie inside a cylinder (axis p0 to p1, radius), or inside the
        ring between inner_radius and radius, move to patch 'name'. For a refinement that is wanted on part of a
        surface only (the tips of the blades: export that patch alone as a refinement surface, or give it its
        own cell size). The split follows the triangles: its edge is as ragged as they are."""
        i = self._patch(patch)
        a, b = np.asarray(p0, float).reshape(3), np.asarray(p1, float).reshape(3)
        ro, ri = float(radius), float(inner_radius or 0.0)
        L = float(np.linalg.norm(b - a))
        if not L > 0:
            raise OpError('the two axis points are the same point')
        if not ro > ri >= 0:
            raise OpError('the outer radius must be larger than the inner one (and that 0 or more)')
        d = (b - a) / L
        c = self.P[self.T].mean(1) - a
        t = c @ d
        r = np.linalg.norm(c - np.outer(t, d), axis=1)
        sel = (self.R == i) & (t >= 0) & (t <= L) & (r >= ri) & (r <= ro)
        n = int(sel.sum())
        if n == 0:
            raise OpError('no triangle of %s has its centre inside that region' % patch)
        if n == int((self.R == i).sum()):
            raise OpError('every triangle of %s lies inside that region: nothing to split' % patch)
        j = self._new_patch(name or '%s_region' % self.patches[i]['name'], type or self.patches[i]['type'])
        if j == i:
            raise OpError('give the new part a name other than %s' % patch)
        self.R[sel] = j
        return 'split %d triangles of %s inside the %s into %s' % (n, patch, 'ring' if ri > 0 else 'cylinder', self.patches[j]['name'])

    def _thin(self, rows, t):
        """Which of the given triangles lie where the surface faces itself across less than t (a thin part, a narrow
        gap). Measured at points every t/3 over the triangles, against the points of all triangles turned the other way."""
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import connected_components
        from scipy.spatial import cKDTree
        s = t / 3.0
        A, B, C = (self.P[self.T[:, k]] for k in range(3))
        N = np.cross(B - A, C - A)
        size = np.linalg.norm(N, axis=1)
        N = N / np.maximum(size, 1e-300)[:, None]
        # rows of points along the longest side, so that a long thin triangle takes few
        L = np.stack([np.linalg.norm(B - A, axis=1), np.linalg.norm(C - B, axis=1), np.linalg.norm(A - C, axis=1)], 1)
        k = L.argmax(1)
        V = np.stack([A, B, C], 1)
        at = np.arange(len(k))
        p, q, o = V[at, k], V[at, (k + 1) % 3], V[at, (k + 2) % 3]
        lo, hi = self.P[self.T[rows]].reshape(-1, 3).min(0) - t, self.P[self.T[rows]].reshape(-1, 3).max(0) + t
        near = np.all((V.max(1) >= lo) & (V.min(1) <= hi), 1) & (size > 0)
        along = np.maximum(1, np.ceil(L[at, k] / s)).astype(np.int64)
        across = np.maximum(1, np.ceil(size / np.maximum(L[at, k], 1e-300) / s)).astype(np.int64)
        near &= along * across < 4000000        # (a side of a domain against a part of a millimetre)
        X, W = [], []
        for n in np.unique(across[near]):
            g = np.flatnonzero(near & (across == n))
            m = along[g]
            w = np.repeat(g, m)
            u = (np.arange(len(w)) - np.repeat(np.cumsum(m) - m, m) + 0.5) / np.repeat(m, m)
            for v in (np.arange(n) + 0.5) / n:
                base = p[w] + (q[w] - p[w]) * u[:, None]
                x = base + (o[w] - base) * v
                inside = np.all((x >= lo) & (x <= hi), 1)
                X.append(x[inside])
                W.append(w[inside])
            if sum(map(len, X)) > 40000000:
                raise OpError('that thickness is too small for a surface of this size')
        X, W = np.vstack(X), np.concatenate(W)
        # one point per small box and direction: many thin triangles side by side count once
        key = np.column_stack([np.floor((X - lo) / (0.5 * s)).astype(np.int64), np.rint(2 * N[W]).astype(np.int64)])
        _, first = np.unique(key, axis=0, return_index=True)
        X1, N1 = X[first], N[W[first]]
        mine = np.flatnonzero(np.isin(W, rows))
        hit = np.zeros(len(X), bool)
        # for every direction a tree of only the points that face the other way: the same side never fills the list
        facing = np.rint(N[W[mine]]).astype(np.int64)
        for f in np.unique(facing, axis=0):
            src = mine[(facing == f).all(1)]
            other = np.flatnonzero(N1 @ f < 0)
            if not len(other):
                continue
            tree = cKDTree(X1[other])
            for start in range(0, len(src), 200000):
                part = src[start:start + 200000]
                _, i = tree.query(X[part], k=min(24, len(other)), distance_upper_bound=t, workers=-1)
                i = i.reshape(len(part), -1)
                ok = i < len(other)
                i = other[np.where(ok, i, 0)]
                to = X1[i] - X[part][:, None, :]
                n = N[W[part]][:, None, :]
                ok &= (n * N1[i]).sum(2) < -0.5
                ok &= np.abs((n * to).sum(2)) >= 0.7 * np.linalg.norm(to, axis=2)
                hit[part] = ok.any(1)
        total = np.bincount(W, minlength=len(self.T))
        thin = np.bincount(W, weights=hit, minlength=len(self.T)) >= 0.5 * np.maximum(total, 1)
        thin &= np.isin(at, rows)
        # the rounded edge between the two sides faces nothing: a strip that lies wholly within t of the thin part
        if thin.any():
            rest = rows[~thin[rows]]
            if len(rest):
                pt = self.T[rest].ravel()
                tri = np.repeat(np.arange(len(rest)), 3)
                g = coo_matrix((np.ones(len(pt)), (tri, pt)), (len(rest), len(self.P))).tocsr()
                _, piece = connected_components(g @ g.T, directed=False)
                far = np.zeros(piece.max() + 1, bool)
                held = np.isin(W, np.flatnonzero(thin))
                around = cKDTree(X[held])
                d, _ = around.query(self.P[self.T[rest]].mean(1), k=1, distance_upper_bound=t)
                far[piece[~np.isfinite(d)]] = True
                thin[rest[~far[piece]]] = True
        return thin

    def op_split_thin(self, patch, thickness, name=None, type=None):
        """The triangles of a patch (or of several) where the part is thinner than 'thickness', or faces another
        wall across less than that, move to patch 'name': the front and rear edges of a blade or wing, to give them
        smaller cells than the rest. The split follows the triangles: its edge is as ragged as they are."""
        names = [patch] if isinstance(patch, str) else list(patch)
        ids = [self._patch(p) for p in names]
        t = float(thickness)
        if not t > 0:
            raise OpError('the thickness must be more than 0')
        rows = np.flatnonzero(np.isin(self.R, ids))
        sel = self._thin(rows, t)
        n = int(sel.sum())
        what = ', '.join(names)
        if n == 0:
            raise OpError('no part of %s is thinner than %g' % (what, t))
        if n == len(rows):
            raise OpError('all of %s is thinner than %g: nothing to split' % (what, t))
        j = self._new_patch(name or '%s_thin' % names[0], type or self.patches[ids[0]]['type'])
        if j in ids:
            raise OpError('give the new part a name of its own')
        self.R[sel] = j
        v = self.P[self.T]
        a = 0.5 * np.linalg.norm(np.cross(v[:, 1] - v[:, 0], v[:, 2] - v[:, 0]), axis=1)
        return 'split the part of %s thinner than %g into %s: %d triangles, %.1f %% of its area' % (
            what, t, self.patches[j]['name'], n, 100 * a[sel].sum() / a[rows].sum())

    def op_flip_patch(self, patch):
        sel = self.R == self._patch(patch)
        self.T[sel] = self.T[sel][:, [0, 2, 1]]
        return 'flip the normals of %s' % patch

    # bodies
    def _selection(self, patches, what='the body'):
        names = [patches] if isinstance(patches, str) else list(patches or [])
        if not names:
            raise OpError('tick the patches of %s' % what)
        return np.isin(self.R, [self._patch(n) for n in names]), names

    def _unique_name(self, base):
        used = {q['name'] for q in self.patches}
        name, k = base, 2
        while name in used:
            name = '%s_%d' % (base, k)
            k += 1
        return name

    def op_split_bodies(self, patches):
        """Each separate piece of the given patches (pieces that share no point) becomes a patch of
        its own: the largest keeps the name, the others are called name_2, name_3, ..."""
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import connected_components
        _, names = self._selection(patches, 'what to split')
        made = []
        for name in names:
            i = self._patch(name)
            tris = np.flatnonzero(self.R == i)
            T = self.T[tris]
            n = len(self.P)
            g = coo_matrix((np.ones(2 * len(T), np.int8), (np.r_[T[:, 0], T[:, 1]], np.r_[T[:, 1], T[:, 2]])), shape=(n, n))
            _, lab = connected_components(g, directed=False)
            lab = lab[T[:, 0]]
            ids, counts = np.unique(lab, return_counts=True)
            if len(ids) == 1:
                continue
            if len(ids) > 500:
                raise OpError('%s falls into %d pieces: its points are probably not merged; use Weld points first' % (name, len(ids)))
            for k, piece in enumerate(ids[np.argsort(-counts, kind='stable')][1:]):
                new = self._unique_name('%s_%d' % (name, k + 2))
                self.patches.append({'name': new, 'type': self.patches[i]['type']})
                self.R[tris[lab == piece]] = len(self.patches) - 1
            made.append('%s into %d' % (name, len(ids)))
        if not made:
            raise OpError('%s: one piece already' % ', '.join(names))
        return 'split into bodies: ' + ', '.join(made)

    def op_pattern(self, patches, count, vector=None, axis=None, angle=None, origin=(0, 0, 0), separate=False):
        """Copies of the given patches: count is the number of instances with the original. Either
        along a line (each copy `vector` further) or round an axis (x, y, z or a direction) through
        origin, each copy `angle` degrees further (default: evenly round the full circle).
        separate: the copies get patches of their own (name_2, name_3, ...); otherwise they join
        the patch they were copied from."""
        count = int(count)
        if not 2 <= count <= 1000:
            raise OpError('the number of instances must be from 2 to 1000')
        sel, names = self._selection(patches, 'what to copy')
        T, R = self.T[sel], self.R[sel]
        used, inv = np.unique(T, return_inverse=True)
        V, T0 = self.P[used], inv.reshape(-1, 3)
        if vector is not None:
            v = np.asarray(vector, float).reshape(3)
            if not np.any(v):
                raise OpError('give the step from one copy to the next (dx dy dz)')
            what = 'along (%g %g %g)' % tuple(v)
        else:
            if axis is None:
                raise OpError('give either a step vector or an axis')
            ax = {'x': (1, 0, 0), 'y': (0, 1, 0), 'z': (0, 0, 1)}.get(axis, axis) if isinstance(axis, str) else axis
            k = np.asarray(ax, float).reshape(3)
            k /= np.linalg.norm(k)
            step = math.radians(float(angle)) if angle else 2 * math.pi / count
            o = np.asarray(origin, float).reshape(3)
            what = 'round %s, %g deg apart' % (axis if isinstance(axis, str) else tuple(ax), math.degrees(step))
        for i in range(1, count):
            if vector is not None:
                Q = V + i * v
            else:
                t, w = i * step, V - o
                Q = o + w * math.cos(t) + np.cross(k, w) * math.sin(t) + np.outer(w @ k, k) * (1 - math.cos(t))
            ids = np.arange(len(self.patches))
            if separate:
                for r in np.unique(R):
                    new = self._unique_name('%s_%d' % (self.patches[r]['name'], i + 1))
                    self.patches.append({'name': new, 'type': self.patches[r]['type']})
                    ids[r] = len(self.patches) - 1
            n = len(self.P)
            self.P = np.vstack([self.P, Q])
            self.T = np.vstack([self.T, T0 + n])
            self.R = np.r_[self.R, ids[R]]
        return 'pattern of %s: %d instances %s' % (', '.join(names), count, what)

    def _closed_part(self, sel, names):
        """Points and triangles of a selection that must be a closed body; triangles turned outward."""
        T = self.T[sel]
        used, inv = np.unique(T, return_inverse=True)
        V, T = self.P[used], inv.reshape(-1, 3)
        # points at the same place are one point (a body read from several files or patches)
        diag = float(np.linalg.norm(V.max(0) - V.min(0))) or 1.0
        _, first, same = np.unique(np.round(V / (1e-9 * diag)).astype(np.int64), axis=0, return_index=True, return_inverse=True)
        V, T = V[first], same.reshape(-1)[T]
        e = np.sort(np.vstack([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]]), axis=1)
        _, cnt = np.unique(e, axis=0, return_counts=True)
        if (cnt != 2).any():
            raise OpError('%s is not a closed body (%d edges are open or shared by more than two triangles): tick all its '
                          'patches, and weld or fill holes first' % (', '.join(names), int((cnt != 2).sum())))
        a = V[T]
        if np.einsum('ij,ij->i', a[:, 0], np.cross(a[:, 1], a[:, 2])).sum() < 0:
            T = T[:, [0, 2, 1]]
        return V, T, self.R[sel]

    def _patches_of_nearest(self, centres, parts):
        """For each point (the centre of a new triangle) the patch of the nearest triangle of the
        two bodies. Nearly all new triangles are old ones the cut did not touch: their centre is
        the centre of that old triangle, and these are matched for all points at once. The pieces
        made by the cut (a band along the cut line) are looked up one by one, exactly."""
        n = len(centres)
        every = np.arange(n)
        try:
            from scipy.spatial import cKDTree
        except ImportError:
            return self._patches_of_nearest_one_by_one(every, centres, parts, np.zeros(n, np.int64))
        # "the same point": the result's points come back in single precision
        same = 2e-6 * max(float(np.abs(V).max()) for V, _, _ in parts if len(V))
        R = np.zeros(n, np.int64)
        best = np.full(n, np.inf)
        for V, T, patch in parts:
            d, near = cKDTree(V[T].mean(1)).query(centres, k=1, distance_upper_bound=same)
            hit = np.isfinite(d) & (d < best)                    # the first body keeps a tie
            R[hit] = np.asarray(patch, np.int64)[near[hit]]
            best[hit] = d[hit]
        cut = np.flatnonzero(~np.isfinite(best))
        if len(cut):
            R = self._patches_of_nearest_one_by_one(cut, centres, parts, R)
        return R

    @staticmethod
    def _patches_of_nearest_one_by_one(which, centres, parts, R):
        import vtk
        locs = []
        for V, T, _ in parts:
            pd = _vtk_triangles(V, T)
            loc = vtk.vtkStaticCellLocator()
            loc.SetDataSet(pd)
            loc.BuildLocator()
            locs.append(loc)
        cp, cid, sid, d2 = [0.0, 0.0, 0.0], vtk.reference(0), vtk.reference(0), vtk.reference(0.0)
        R = np.array(R, np.int64)
        for i in which:
            best = None
            for k, loc in enumerate(locs):
                loc.FindClosestPoint(centres[i], cp, cid, sid, d2)
                if best is None or d2.get() < best[0]:
                    best = (d2.get(), int(parts[k][2][cid.get()]))
            R[i] = best[1]
        return R

    @staticmethod
    def _fill_segments(P, segs, normal=None, oriented=False):
        """Triangles (indices into P) filling the flat region bounded by closed loops of segments; loops
        inside a loop are holes. Double precision. normal: the region's plane; the points are put exactly
        into it for the triangulation (points 1e-16 off it made a hole come out filled)."""
        import vtk
        ids = sorted({int(v) for sg in segs for v in sg})
        local = {v: i for i, v in enumerate(ids)}
        Q = np.asarray(P, float)[ids]
        if normal is not None:
            nn = np.asarray(normal, float) / np.linalg.norm(normal)
            h = Q @ nn
            Q = Q - np.outer(h - h[0], nn)
        # about the origin and of size one: the triangulation has tolerances that are plain numbers
        Q = Q - 0.5 * (Q.max(0) + Q.min(0))
        Q = Q / (float(np.abs(Q).max()) or 1.0)
        pts = vtk.vtkPoints()
        pts.SetDataTypeToDouble()
        for q in Q:
            pts.InsertNextPoint(*q)
        lines = vtk.vtkCellArray()
        for a, b in segs:
            lines.InsertNextCell(2)
            lines.InsertCellPoint(local[int(a)])
            lines.InsertCellPoint(local[int(b)])
        pd = vtk.vtkPolyData()
        pd.SetPoints(pts)
        pd.SetLines(lines)
        if oriented:
            polys = vtk.vtkCellArray()
            if not vtk.vtkContourTriangulator.TriangulateContours(pd, 0, len(segs), polys, nn):
                raise OpError('the oriented repair rim could not be triangulated')
            out = vtk.vtkPolyData()
            out.SetPoints(pts)
            out.SetPolys(polys)
        else:
            tri = vtk.vtkContourTriangulator()
            tri.SetInputData(pd)
            tri.Update()
            out = tri.GetOutput()
        new = []
        for i in range(out.GetNumberOfCells()):
            c = out.GetCell(i)
            if c.GetNumberOfPoints() == 3:
                new.append([ids[c.GetPointId(k)] for k in range(3)])
        return np.array(new, np.int64).reshape(-1, 3)

    @staticmethod
    def _uncancelled(T, npts):
        """The sides (from, to) that no other triangle runs through the other way: none in a closed surface."""
        a, b = np.concatenate([T[:, 0], T[:, 1], T[:, 2]]), np.concatenate([T[:, 1], T[:, 2], T[:, 0]])
        key, sign = np.minimum(a, b) * np.int64(npts) + np.maximum(a, b), np.where(a < b, 1, -1)
        key, at = np.unique(key, return_inverse=True)
        net = np.bincount(at, weights=sign, minlength=len(key)).astype(int)
        lo, hi = key // npts, key % npts
        return [(int(p), int(q)) if n > 0 else (int(q), int(p)) for p, q, n in zip(lo[net != 0], hi[net != 0], net[net != 0]) for _ in range(abs(n))]

    def _face_anew(self, V, T, point, normal, corner, size):
        """The surface with one of its flat faces taken out and filled again from the rim that all the other triangles
        leave open; the face: what lies in the plane and hangs together with `corner`, if only by a point. None where
        that rim is no set of closed loops, or its filling does not cover it exactly."""
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import connected_components
        on = np.abs((V - point) @ normal) < 1e-6 * size
        own = on[T].all(1)
        rim = [(b, a) for a, b in self._uncancelled(T[~own], len(V)) if on[a] and on[b]]
        links = np.vstack([T[own][:, :2], T[own][:, 1:], np.array(rim, np.int64).reshape(-1, 2)])
        group = connected_components(coo_matrix((np.ones(len(links)), (links[:, 0], links[:, 1])), shape=(len(V), len(V))), directed=False)[1]
        own &= group[T[:, 0]] == group[corner]
        rim = [q for q in rim if group[q[0]] == group[corner]]
        rest = T[~own]
        if len(set(rim)) != len(rim):
            return None
        if not rim:
            return rest
        a, b = np.array(rim).T
        if (np.bincount(a, minlength=len(V)) != np.bincount(b, minlength=len(V))).any():
            return None
        area = float(np.cross(V[a] - point, V[b] - point).sum(0) @ normal)               # (twice the area, of either sign)
        if abs(area) < 1e-12 * size ** 2:
            return None
        normal = normal * np.sign(area)
        new = self._fill_segments(V, rim, normal)
        if not len(new):
            return None
        up = np.cross(V[new[:, 1]] - V[new[:, 0]], V[new[:, 2]] - V[new[:, 0]]) @ normal
        new[up < 0] = new[up < 0][:, ::-1]
        if abs(np.abs(up).sum() - abs(area)) > 1e-6 * abs(area) or not np.abs(up).min() > 0 or set(self._uncancelled(new, len(V))) != set(rim):
            return None
        return np.vstack([rest, new])

    @staticmethod
    def _winding(V, T, Q):
        """How often a closed surface goes round each of the points Q: 0 outside, 1 or -1 inside."""
        w = np.zeros(len(Q))
        for t in np.array_split(T, len(T) // 500 + 1):
            a, b, c = (V[t[:, k]][None] - Q[:, None] for k in range(3))
            la, lb, lc = (np.linalg.norm(x, axis=2) for x in (a, b, c))
            dot = lambda p, q: np.einsum('ijk,ijk->ij', p, q)
            w += np.arctan2(dot(a, np.cross(b, c)), la * lb * lc + dot(a, b) * lc + dot(b, c) * la + dot(c, a) * lb).sum(1)
        return np.round(w / (2 * np.pi)).astype(int)

    def _right_side_everywhere(self, V, T, parts, code):
        """Whether a result of the operation holds the points it should: some hundred at random in the box round both
        bodies and in the box they share. (Closed and of a volume that adds up is not enough: with faces in the same
        plane a piece can be on the wrong side in the result and in the one it is checked with.)"""
        rng = np.random.default_rng(1)
        lo, hi = (np.array([getattr(p[0], f)(0) for p in parts]) for f in ('min', 'max'))
        n = int(np.clip(1e7 / (len(T) + len(parts[0][1]) + len(parts[1][1])), 40, 500))
        Q = np.vstack([rng.uniform(lo.min(0), hi.max(0), (n, 3)), rng.uniform(lo.max(0), np.maximum(hi.min(0), lo.max(0)), (n, 3))])
        a, b = (self._winding(p[0], p[1], Q) != 0 for p in parts[:2])
        w = self._winding(V, T, Q)
        return bool((np.abs(w) <= 1).all() and ((w != 0) == (a | b if code == 0 else a & b if code == 1 else a & ~b)).all())

    @staticmethod
    def _planes(parts):
        """Of every triangle of the two bodies: a point, the unit normal, and the box round it."""
        flat = [(p[t[:, 0]], np.cross(p[t[:, 1]] - p[t[:, 0]], p[t[:, 2]] - p[t[:, 0]]), p[t].min(1), p[t].max(1)) for p, t, *_ in parts]
        at, normal, lo, hi = (np.vstack([q[k] for q in flat]) for k in range(4))
        length = np.linalg.norm(normal, axis=1)
        k = length > 0
        return at[k], normal[k] / length[k][:, None], lo[k], hi[k]

    def _into_the_planes(self, V, new, parts):
        """The points `new` of a result, off by the library's single precision, moved into the planes of the triangles
        they lie on: a flat face stays flat to the last digit."""
        at, normal, lo, hi = self._planes(parts)
        V, size = V.copy(), float(np.ptp(V, axis=0).max())
        tol, new = 1e-6 * size, np.flatnonzero(new)
        if len(new) * len(at) > 3e8:                            # (a minute's work: left as they are)
            return V
        for i in new:
            k = np.flatnonzero((V[i] > lo - tol).all(1) & (V[i] < hi + tol).all(1))
            off = np.einsum('ij,ij->i', V[i] - at[k], normal[k])
            k, off = k[np.abs(off) < tol], off[np.abs(off) < tol]
            if len(k):
                move = -np.linalg.lstsq(normal[k], off, rcond=1e-3)[0]
                if np.linalg.norm(move) < tol:
                    V[i] += move
        return V

    def _mend_flat_faces(self, V, T, parts):
        """What the library makes of two bodies, closed and unfolded. In a flat face that the other body cuts into it may
        leave out a piece, put in a piece of the other side, or lay triangles on top of each other, some of them upside
        down (closed then, of the right volume, but folded). Such a face is filled anew from its rim; what is folded
        beyond that goes to the repair of folds.py. The caller checks that the result is closed and its volume."""
        import folds
        size, end = float(np.ptp(V, axis=0).max()), time.monotonic() + 20     # (a large body with many knife edges: not for ever)
        at, normal, lo, hi = self._planes(parts)
        bad, tried, tol = self._uncancelled(T, len(V)), set(), 1e-6 * size
        while bad and time.monotonic() < end:
            todo = [q for q in bad if q not in tried]
            if not todo:
                break
            a, b = todo[0]
            tried.add((a, b))
            near = np.flatnonzero((np.abs(np.einsum('ij,ij->i', V[a] - at, normal)) < tol) & (np.abs(np.einsum('ij,ij->i', V[b] - at, normal)) < tol)
                                  & (np.minimum(V[a], V[b]) > lo - tol).all(1) & (np.maximum(V[a], V[b]) < hi + tol).all(1))
            for k in near:                                      # the flat faces of the two bodies this side lies in
                new = self._face_anew(V, T, at[k], normal[k], a, size)
                left = bad if new is None else self._uncancelled(new, len(V))
                if len(left) < len(bad):
                    T, bad, tried = new, left, set()
                    break
        done = set()
        while not bad and time.monotonic() < end:
            todo = [i for i in np.unique(np.concatenate(folds.find(V, T))) if tuple(T[i]) not in done]
            if not todo:
                break
            n = np.cross(V[T[:, 1]] - V[T[:, 0]], V[T[:, 2]] - V[T[:, 0]])
            area = np.linalg.norm(n, axis=1)
            seed = max(todo, key=lambda i: area[i])
            done.add(tuple(T[seed]))
            if area[seed] > 0:
                new = self._face_anew(V, T, V[T[seed, 0]], n[seed] / area[seed], T[seed, 0], size)
                if new is not None and not self._uncancelled(new, len(V)) and folds.count(V, new) < folds.count(V, T):
                    T = new
        if not bad and folds.count(V, T):
            W, X, _ = folds.repair(V, np.hstack([T, np.zeros((len(T), 1), np.int64)]), 1e-6 * size)
            if folds.count(W, X[:, :3]) < folds.count(V, T):
                V, T = W, X[:, :3]
        sides = np.sort(np.vstack([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]]), axis=1)
        return V, T, not bad and bool((np.unique(sides, axis=0, return_counts=True)[1] == 2).all())

    def _subtract_through_flat_faces(self, partA, partB):
        """b subtracted from a where b passes through flat faces of a only (a wing or a strut through the
        end faces of a domain, a pin through a block): b is cut at the planes of those faces, and each
        face is filled again round b's section. Exact: no triangle is cut except at those planes.
        Returns points, triangles and their patches, or None where this does not apply (b crosses a
        face of a that is not flat, or stays clear of it)."""
        VA, TA, RA = partA
        VB, TB, RB = partB
        size = float(np.linalg.norm(np.maximum(VA.max(0), VB.max(0)) - np.minimum(VA.min(0), VB.min(0)))) or 1.0
        tol = 1e-9 * size
        q = VA[TA]
        nA = np.cross(q[:, 1] - q[:, 0], q[:, 2] - q[:, 0])
        area2 = np.linalg.norm(nA, axis=1)
        ok = area2 > 0
        nA[ok] /= area2[ok][:, None]
        dA = np.einsum('ij,ij->i', nA, q[:, 0])
        key = np.column_stack([np.round(nA / 1e-6), np.round(dA / (1e-7 * size))]).astype(np.int64)
        _, group = np.unique(key, axis=0, return_inverse=True)
        group = group.reshape(-1)
        # b as a surface of its own, a patch per patch of b
        gids = sorted(set(int(r) for r in RB))
        b = Model(VB, TB, np.searchsorted(gids, RB), [{'name': 'b%d' % i, 'type': 'wall'} for i in range(len(gids))])
        P = [VA]                      # points of the result: a's, then what the faces need of b's
        nP = len(VA)
        dropA = np.zeros(len(TA), bool)
        newT, newR = [], []
        done = 0
        for g in np.unique(group[ok]):
            tris = np.flatnonzero((group == g) & ok)
            n, d = nA[tris[0]], float(dA[tris].mean())
            sb = b.P @ n - d
            if not (sb.max() > tol and sb.min() < -tol):
                continue
            trial = b.copy()
            trial.op_cut_plane(normal=-n, origin=n * d, keep='+', cap=True, name='__cap', type='wall')
            names = [x['name'] for x in trial.patches]
            if '__cap' not in names:
                continue
            capsel = trial.R == names.index('__cap')
            cap = trial.T[capsel]
            if not len(cap):
                continue
            # b's section must lie within this face: every cap triangle's centre in a triangle of the face
            u = np.cross(n, (1.0, 0, 0) if abs(n[0]) < 0.9 else (0, 1.0, 0))
            u /= np.linalg.norm(u)
            w = np.cross(n, u)
            c2 = np.column_stack([trial.P[cap].mean(1) @ u, trial.P[cap].mean(1) @ w])
            f2 = np.stack([VA[TA[tris]] @ u, VA[TA[tris]] @ w], axis=2)          # triangles x 3 x 2
            a0, a1, a2 = f2[:, 0], f2[:, 1], f2[:, 2]
            den = (a1[:, 0] - a0[:, 0]) * (a2[:, 1] - a0[:, 1]) - (a1[:, 1] - a0[:, 1]) * (a2[:, 0] - a0[:, 0])

            def in_face(pts2):
                res = np.zeros(len(pts2), bool)
                for k in range(0, len(pts2), 2000):
                    c = pts2[k:k + 2000, None, :]
                    l1 = ((c[..., 0] - a0[:, 0]) * (a2[:, 1] - a0[:, 1]) - (c[..., 1] - a0[:, 1]) * (a2[:, 0] - a0[:, 0])) / den
                    l2 = ((a1[:, 0] - a0[:, 0]) * (c[..., 1] - a0[:, 1]) - (a1[:, 1] - a0[:, 1]) * (c[..., 0] - a0[:, 0])) / den
                    res[k:k + 2000] = ((l1 >= -1e-9) & (l2 >= -1e-9) & (l1 + l2 <= 1 + 1e-9)).any(1)
                return res
            inside = in_face(c2)
            if not inside.any():
                continue                      # the face's plane meets b, the face does not
            if not inside.all():
                return None                   # b passes over the rim of the face
            if len(np.unique(RA[tris])) != 1:
                return None
            # the face again: its outline and b's section as a hole
            def rim(T):
                e = np.vstack([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]])
                es, inv, cnt = np.unique(np.sort(e, axis=1), axis=0, return_inverse=True, return_counts=True)
                return e[cnt[inv.reshape(-1)] == 1]
            capRim = rim(cap)
            used, inv = np.unique(capRim, return_inverse=True)
            P.append(trial.P[used])
            inner = [tuple(x) for x in (inv.reshape(-1, 2) + nP)]
            nP += len(used)
            # The triangulation's tolerances go with the size of what it is given: a section a thousandth
            # of its face lost its thin parts. So the face is filled in rings: square frames round the
            # section, each 30 times the one before, as long as they lie within the face.
            sec = trial.P[used]
            s2 = np.column_stack([sec @ u, sec @ w])
            mid, half = 0.5 * (s2.max(0) + s2.min(0)), 0.5 * float((s2.max(0) - s2.min(0)).max())
            faceSize = float(np.linalg.norm(f2.reshape(-1, 2).max(0) - f2.reshape(-1, 2).min(0)))
            h0 = float(n @ sec[0])
            pieces = []
            half *= 3
            while half * 30 < faceSize:
                sq = mid + half * np.array([[-1, -1], [1, -1], [1, 1], [-1, 1]], float)
                if not in_face(sq).all():
                    break
                P.append(np.outer(sq[:, 0], u) + np.outer(sq[:, 1], w) + h0 * n)
                frame = [(nP + k, nP + (k + 1) % 4) for k in range(4)]
                nP += 4
                pieces.append(inner + frame)
                inner = frame
                half *= 30
            pieces.append([tuple(x) for x in rim(TA[tris])] + inner)
            allP = np.vstack(P)
            fill = [self._fill_segments(allP, sg, n) for sg in pieces]
            if not all(len(x) for x in fill):
                return None
            fill = np.vstack(fill)
            qf = allP[fill]
            nf = np.cross(qf[:, 1] - qf[:, 0], qf[:, 2] - qf[:, 0])
            fill[(nf @ n) < 0] = fill[(nf @ n) < 0][:, [0, 2, 1]]
            capArea = 0.5 * np.linalg.norm(np.cross(trial.P[cap[:, 1]] - trial.P[cap[:, 0]], trial.P[cap[:, 2]] - trial.P[cap[:, 0]]), axis=1).sum()
            faceArea = 0.5 * area2[tris].sum()
            if abs(0.5 * np.linalg.norm(nf, axis=1).sum() - (faceArea - capArea)) > 1e-6 * faceArea:
                return None
            dropA[tris] = True
            newT.append(fill)
            newR.append(np.full(len(fill), RA[tris[0]]))
            # b goes on without the cap
            trial.T, trial.R = trial.T[~capsel], trial.R[~capsel]
            trial._drop_empty_patches()
            trial._drop_unused_points()
            b = trial
            done += 1
        if not done or not len(b.T):
            return None
        # what is left of b must lie inside a (it may not leave through another face)
        import vtk
        from vtk.util.numpy_support import numpy_to_vtk
        pa = vtk.vtkPolyData()
        pts = vtk.vtkPoints()
        pts.SetData(numpy_to_vtk(np.ascontiguousarray(VA), deep=True))
        pa.SetPoints(pts)
        ca = vtk.vtkCellArray()
        for t in TA:
            ca.InsertNextCell(3)
            for v in t:
                ca.InsertCellPoint(int(v))
        pa.SetPolys(ca)
        probe = b.P[b.T].mean(1)[:: max(1, len(b.T) // 400)]
        pq = vtk.vtkPolyData()
        pp = vtk.vtkPoints()
        pp.SetData(numpy_to_vtk(np.ascontiguousarray(probe), deep=True))
        pq.SetPoints(pp)
        enc = vtk.vtkSelectEnclosedPoints()
        enc.SetInputData(pq)
        enc.SetSurfaceData(pa)
        enc.SetTolerance(1e-9)
        enc.Update()
        if not all(enc.IsInside(i) for i in range(len(probe))):
            return None
        # the result: a with its faces renewed, and b turned round (it bounds the hole now)
        bR = np.asarray(gids, np.int64)[[int(x['name'][1:]) for x in b.patches]][b.R]
        V = np.vstack(P + [b.P])
        T = np.vstack([TA[~dropA]] + newT + [b.T[:, [0, 2, 1]] + nP])
        R = np.r_[RA[~dropA], np.concatenate(newR), bR]
        # the same point twice (b's section, in the face and in b) is one point: the very same numbers, so no
        # tolerance, which in a domain of kilometres would join the two sides of a sharp trailing edge. Then
        # every edge must have two triangles
        _, first, same = np.unique(V + 0.0, axis=0, return_index=True, return_inverse=True)
        V, T = V[first], same.reshape(-1)[T]
        e = np.sort(np.vstack([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]]), axis=1)
        _, cnt = np.unique(e, axis=0, return_counts=True)
        if (cnt != 2).any():
            return None
        return V, T, R

    def op_boolean(self, operation, a, b, name=None):
        """Unite two closed bodies, subtract b from a, or keep what they share. a and b: the patches
        of each body. The result's triangles keep the patch they came from (or all go to `name`).
        The result is checked (closed, and its volume against the volumes of the parts); a result
        that fails is refused and the geometry stays as it was."""
        ops = {'union': 0, 'unite': 0, 'intersection': 1, 'intersect': 1, 'difference': 2, 'subtract': 2}
        if operation not in ops:
            raise OpError('operation: union, difference or intersection')
        selA, namesA = self._selection(a, 'the first body')
        selB, namesB = self._selection(b, 'the second body')
        if (selA & selB).any():
            raise OpError('the two bodies must be different patches')
        try:
            import vtk  # noqa: F401
        except ImportError:
            raise OpError('unite / subtract / intersect need the VTK Python module')
        parts = [self._closed_part(selA, namesA), self._closed_part(selB, namesB)]
        # Worked on about the middle of the two bodies: the geometry library keeps the result's points
        # in single precision, which far from the origin is too coarse (two unit spheres 500 away came
        # back as "do not cut each other").
        shift = 0.5 * (np.minimum(parts[0][0].min(0), parts[1][0].min(0)) + np.maximum(parts[0][0].max(0), parts[1][0].max(0)))
        parts = [(V - shift, T, patch) for V, T, patch in parts]

        def volume(V, T):
            q = V[T]
            return float(np.einsum('ij,ij->i', q[:, 0], np.cross(q[:, 1], q[:, 2])).sum() / 6)

        vols = [volume(V, T) for V, T, _ in parts]
        code = ops[operation]
        label = {0: 'unite', 1: 'intersect', 2: 'subtract'}[code]
        # b through flat faces of a (a wing through the end faces of its domain): done exactly, at those
        # planes only; VTK's filter fails on such pairs when b is fine and a is large
        if code == 2:
            flat = self._subtract_through_flat_faces(parts[0], parts[1])
            if flat is not None:
                V, T, R = flat
                vol = abs(volume(V, T))
                if not (0 < vol < vols[0]):
                    flat = None
            if flat is not None:
                if name:
                    R = np.full(len(T), self._new_patch(name, 'wall'), np.int64)
                keep = ~(selA | selB)
                self.T, self.R = self.T[keep], self.R[keep]
                m = len(self.P)
                self.P = np.vstack([self.P, V + shift])
                self.T = np.vstack([self.T, T + m])
                self.R = np.r_[self.R, R]
                self._drop_empty_patches()
                self._drop_unused_points()
                return 'subtract %s minus %s: %d triangles, volume %g (cut at the flat faces it passes through)' % (
                    ' + '.join(namesA), ' + '.join(namesB), len(T), vol)
        # The operation and its check (union + intersection = a + b, difference = a - intersection)
        # run in a process of their own: VTK's filter breaks off (a crash, not an error) on some
        # inputs, a coarse box cut by a fine sphere for one, and that must not take the caller along.
        import subprocess
        import tempfile

        def attempt(scale, turn):
            with tempfile.TemporaryDirectory(prefix='boolean_') as tmp:
                src, out = str(Path(tmp) / 'in.npz'), str(Path(tmp) / 'out.npz')
                np.savez(src, V0=parts[0][0] @ turn.T * scale, T0=parts[0][1], V1=parts[1][0] @ turn.T * scale, T1=parts[1][1],
                         codes=np.array([code, 0 if code == 1 else 1]))
                r = subprocess.run([sys.executable, str(Path(__file__).resolve()), '--boolean', src, out], capture_output=True)
                if r.returncode != 0 or not Path(out).exists():
                    raise OpError('%s: no result: the operation broke off inside the geometry library. The usual cause: faces of the '
                                  'two bodies in the same plane, or edges and points of one lying exactly on the other. Move one '
                                  'body by about a thousandth of its size so that it cuts clearly through the other; nothing was '
                                  'changed' % label)
                with np.load(out) as z:
                    V, T, closed = z['V0'] @ turn / scale, z['T0'], bool(z['closed0'])
                    if (scale != 1.0 or turn[0, 0] != 1.0) and len(V):
                        # (the library works in single precision: corners that are still those of the two bodies go back exactly)
                        from scipy.spatial import cKDTree
                        own = np.vstack([parts[0][0], parts[1][0]])
                        far, i = cKDTree(own).query(V)
                        corner = (far < 1e-3 * small) & (far < 1e-6 * np.abs(own).max())
                        V = self._into_the_planes(np.where(corner[:, None], own[i], V), ~corner, parts)
                    Vc, Tc, closed_c = z['V1'] @ turn / scale, z['T1'], bool(z['closed1'])
            if len(T):
                V, T, closed = self._mend_flat_faces(V, T, parts)
            if len(Tc) and not closed_c:
                Vc, Tc, closed_c = self._mend_flat_faces(Vc, Tc, parts)
            if not len(T) or not len(Tc):
                raise OpError('%s: the two bodies do not cut each other (they are apart, or one lies wholly inside the other); '
                              'nothing was changed' % label)
            vol, vol_c = abs(volume(V, T)), abs(volume(Vc, Tc))
            expected = {0: vols[0] + vols[1] - vol_c, 1: vols[0] + vols[1] - vol_c, 2: vols[0] - vol_c}[code]
            shared = vol if code == 1 else vol_c                   # (what both have fits into the smaller one)
            if (not closed or not closed_c or abs(vol - expected) > 1e-5 * (vols[0] + vols[1]) or not 0 < shared <= min(vols) * (1 + 1e-5)
                    or not self._right_side_everywhere(V, T, parts, code)):
                raise OpError('%s: no clean result (the surface came out %s, volume %g where the parts give %g). The usual cause: '
                              'faces of the two bodies in the same plane, or edges and points of one lying exactly on the '
                              'other. Move one body by about a thousandth of its size so that it cuts clearly through the '
                              'other; nothing was changed'
                              % (label, 'closed' if closed else 'open', vol, expected))
            return V, T, vol

        # The library's tolerances are plain lengths (about 1e-6): a nose of 0.75 mm cutting a box "did not cut" it.
        # What fails as it is, is tried again with the smaller body of size one, and then with both bodies turned
        # together (the shape stays, the result is turned back): edges and points of one that lie exactly on the
        # other, as round numbers bring them about, are apart by the last digits then.
        small = min(float(np.ptp(q[0], axis=0).max()) for q in parts)
        scales = [1.0] + ([1.0 / small] if small > 0 and not 0.5 < small < 2 else [])
        first = None
        for scale, turn in [(q, np.eye(3)) for q in scales] + [(scales[-1], _turned(k)) for k in range(1, 7)]:
            try:
                V, T, vol = attempt(scale, turn)
                break
            except OpError as e:
                first = first or e
                if 'do not cut' in str(e) and scale == scales[-1]:
                    raise first
        else:
            raise first
        # the patch of every new triangle: that of the nearest triangle of a or b
        if name:
            R = np.full(len(T), self._new_patch(name, 'wall'), np.int64)
        else:
            R = self._patches_of_nearest(V[T].mean(1), parts)
        keep = ~(selA | selB)
        n = int(keep.sum())
        self.T, self.R = self.T[keep], self.R[keep]
        m = len(self.P)
        self.P = np.vstack([self.P, V + shift])
        self.T = np.vstack([self.T, T + m])
        self.R = np.r_[self.R, R]
        self._drop_empty_patches()
        self._drop_unused_points()
        return '%s %s %s %s: %d triangles, volume %g' % (label, ' + '.join(namesA), {0: 'with', 1: 'with', 2: 'minus'}[code],
                                                        ' + '.join(namesB), len(T), vol)

    # enclosures
    def _add(self, V, T, names, ptype=None):
        n = len(self.P)
        V, T = np.asarray(V, float), np.asarray(T, np.int64)
        # an enclosure is a flow boundary unless told otherwise
        ids = np.array([self._new_patch(nm, ptype or 'patch') for nm in names], np.int64)
        self.P = np.vstack([self.P, V])
        self.T = np.vstack([self.T, T[:, :3] + n])
        self.R = np.r_[self.R, ids[T[:, 3]]]

    def op_add_file(self, path, prefix=None, type=None, per_circle=48, max_size=0.05):
        """The surface of another file, added to this one: its patches keep their names (with
        prefix_ in front if given; a name already in use gets _2, _3, ...) and their types
        (or all get `type`). Nothing is trimmed: parts that overlap are meshed as their union.
        A CAD file is triangulated first (per_circle, max_size: see cad.read)."""
        other = Model.load(path, per_circle, max_size)
        if not len(other.T):
            raise OpError('%s holds no triangles' % Path(path).name)
        used = {q['name'] for q in self.patches}
        ids, added = [], []
        for q in other.patches:
            name = ('%s_%s' % (prefix, q['name'])) if prefix else q['name']
            base, k = name, 2
            while name in used:
                name = '%s_%d' % (base, k)
                k += 1
            used.add(name)
            added.append(name)
            ids.append(self._new_patch(name, type or q['type']))
        n = len(self.P)
        self.P = np.vstack([self.P, other.P])
        self.T = np.vstack([self.T, other.T + n])
        self.R = np.r_[self.R, np.asarray(ids, np.int64)[other.R]]
        return 'add %s: %d triangles as %s' % (Path(path).name, len(other.T), ', '.join(added))

    def op_add_box(self, min, max, name='farfield', faces=None, type=None):
        """A box; faces: optional names for (xMin, xMax, yMin, yMax, zMin, zMax), else one patch.
        Faces given the same name are one patch (inlet outlet sides sides sides sides)."""
        lo, hi = np.asarray(min, float), np.asarray(max, float)
        if (hi <= lo).any():
            raise OpError('box max must be greater than min in every direction')
        V = np.array([[x, y, z] for z in (lo[2], hi[2]) for y in (lo[1], hi[1]) for x in (lo[0], hi[0])])
        quads = [(0, 4, 6, 2), (1, 3, 7, 5), (0, 1, 5, 4), (2, 6, 7, 3), (0, 2, 3, 1), (4, 5, 7, 6)]
        names = list(faces) if faces else [name]
        if faces and len(names) != 6:
            raise OpError('give six face names: xMin xMax yMin yMax zMin zMax (the same name twice or more: one patch)')
        T = []
        for k, (a, b, c, d) in enumerate(quads):
            r = k if faces else 0
            T += [(a, b, c, r), (a, c, d, r)]
        self._add(V, T, names, type)        # a name given again maps to the same patch (_new_patch)
        return 'add box (%g %g %g) to (%g %g %g) as %s' % (*lo, *hi, ', '.join(dict.fromkeys(names)))

    def op_add_sphere(self, centre, radius, name='farfield', segments=48, type=None):
        c, r, n = np.asarray(centre, float), float(radius), int(max(8, int(segments)))
        if r <= 0:
            raise OpError('radius must be positive')
        m = n // 2
        V = [c + (0, 0, r)]
        for i in range(1, m):
            t = math.pi * i / m
            for j in range(n):
                p = 2 * math.pi * j / n
                V.append(c + r * np.array([math.sin(t) * math.cos(p), math.sin(t) * math.sin(p), math.cos(t)]))
        V.append(c - (0, 0, r))
        T, last = [], len(V) - 1
        ring = lambda i, j: 1 + (i - 1) * n + j % n
        for j in range(n):
            T.append((0, ring(1, j), ring(1, j + 1), 0))
            T.append((last, ring(m - 1, j + 1), ring(m - 1, j), 0))
            for i in range(1, m - 1):
                T += [(ring(i, j), ring(i + 1, j), ring(i + 1, j + 1), 0), (ring(i, j), ring(i + 1, j + 1), ring(i, j + 1), 0)]
        self._add(V, T, [name], type)
        return 'add sphere radius %g at (%g %g %g) as %s' % (r, *c, name)

    @staticmethod
    def naca4_outline(code='0012', chord=1.0, points=160, blunt=False):
        """Outline of a NACA four-digit section (leading edge at 0 0, chord along +x): counter-clockwise from
        the trailing edge over the upper side to the nose and back along the lower side. -> (xy, index of the
        nose point, closed by a base: bool). code: four digits (2412: camber 2 %, at 40 %, 12 % thick). Points
        are spaced by the cosine rule (close at the nose and the trailing edge). blunt: the standard definition
        (last coefficient -0.1015, a trailing edge 0.25 % of the chord thick for 12 %, closed by a flat base);
        else the sharp variant used for computations (-0.1036)."""
        code = str(code).strip()
        if not re.fullmatch(r'\d{4}', code):
            raise OpError('a NACA four-digit section is given by four digits, 0012 or 2412')
        m, p, t = int(code[0]) / 100.0, int(code[1]) / 10.0, int(code[2:]) / 100.0
        if t <= 0:
            raise OpError('the thickness (the last two digits) must be more than 0')
        if m > 0 and not 0 < p < 1:
            raise OpError('a cambered section needs the place of its highest camber (the second digit) between 1 and 9')
        n = int(points)
        if n < 20:
            raise OpError('give at least 20 points per side')
        beta = np.linspace(0, np.pi, n + 1)
        x = 0.5 * (1 + np.cos(beta))                      # 1 -> 0
        a4 = -0.1015 if blunt else -0.1036
        yt = 5 * t * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x ** 2 + 0.2843 * x ** 3 + a4 * x ** 4)
        yc, dy = np.zeros_like(x), np.zeros_like(x)
        if m > 0:
            f = x < p
            yc[f] = m / p ** 2 * (2 * p * x[f] - x[f] ** 2)
            dy[f] = 2 * m / p ** 2 * (p - x[f])
            yc[~f] = m / (1 - p) ** 2 * (1 - 2 * p + 2 * p * x[~f] - x[~f] ** 2)
            dy[~f] = 2 * m / (1 - p) ** 2 * (p - x[~f])
        th = np.arctan(dy)
        up = np.stack([x - yt * np.sin(th), yc + yt * np.cos(th)], 1)
        lo = np.stack([x + yt * np.sin(th), yc - yt * np.cos(th)], 1)
        if blunt:
            pts = np.vstack([up, lo[::-1][1:]])           # back to the trailing edge's lower corner: the base closes it
        else:
            pts = np.vstack([up, lo[::-1][1:-1]])         # the sharp trailing edge is the first point
        return pts * float(chord), n, bool(blunt)

    def op_add_airfoil(self, code='0012', chord=1.0, z0=-0.6, z1=0.6, alpha=0.0, pivot=0.25, origin=(0, 0, 0),
                       points=160, blunt=False, spanwise=0, names=('upper', 'lower', 'base', 'tip'), type='wall'):
        """A wing of a NACA four-digit section, straight along z from z0 to z1, closed by flat end caps: a solid
        for the pre-processor (a section between two side planes: make it longer than the domain and let the
        enclosure cut it off). The leading edge is at origin (x y; z is z0..z1), the chord along +x; alpha turns
        it nose up (towards +y) about the point `pivot` of the chord (0.25: the quarter chord). Patches: the
        upper side, the lower side, the flat base of a blunt trailing edge and the two end caps (names in that
        order). spanwise: the number of strips along the span (0: from the chord)."""
        z0, z1, c = float(z0), float(z1), float(chord)
        if c <= 0 or z1 <= z0:
            raise OpError('the chord must be positive and the span end z1 above its start z0')
        names = list(names) if names else ['upper', 'lower', 'base', 'tip']
        if len(names) != 4 or len(set(names)) != 4:
            raise OpError('give four different names: upper side, lower side, base of the trailing edge, end caps')
        xy, nose, base = self.naca4_outline(code, c, points, blunt)
        a = math.radians(-float(alpha))
        q = xy - [float(pivot) * c, 0.0]
        xy = np.stack([q[:, 0] * math.cos(a) - q[:, 1] * math.sin(a), q[:, 0] * math.sin(a) + q[:, 1] * math.cos(a)], 1) \
            + [float(pivot) * c, 0.0] + np.asarray(origin, float)[:2]
        m = len(xy)
        k = int(spanwise) if int(spanwise or 0) > 0 else max(1, int(math.ceil((z1 - z0) / (0.0213 * c))))
        zs = np.linspace(z0, z1, k + 1)
        P = np.vstack([np.column_stack([xy, np.full(m, z)]) for z in zs])
        T = []
        for j in range(k):
            for i in range(m):
                a0, b0 = j * m + i, j * m + (i + 1) % m
                r = 0 if i < nose else (2 if base and i == m - 1 else 1)
                T += [(a0, b0, b0 + m, r), (a0, b0 + m, a0 + m, r)]      # outward for a counter-clockwise outline
        segs = [(i, (i + 1) % m) for i in range(m)]
        cap = self._fill_segments(np.column_stack([xy, np.zeros(m)]), segs, normal=(0, 0, 1))
        e = xy[cap[:, 1]] - xy[cap[:, 0]], xy[cap[:, 2]] - xy[cap[:, 0]]
        up = (e[0][:, 0] * e[1][:, 1] - e[0][:, 1] * e[1][:, 0]) > 0
        cap[up] = cap[up][:, [0, 2, 1]]                                   # every cap triangle facing -z
        for tri in cap:
            T.append((tri[0], tri[1], tri[2], 3))                         # the z0 cap looks down
            T.append((k * m + tri[0], k * m + tri[2], k * m + tri[1], 3))  # the z1 cap looks up
        used = [0, 1, 3] + ([2] if base else [])
        T = np.asarray(T, np.int64)
        remap = np.full(4, -1)
        remap[used] = np.arange(len(used))
        T[:, 3] = remap[T[:, 3]]
        n0 = len(self.P)
        ids = np.array([self._new_patch(names[i], type or 'wall') for i in used], np.int64)
        self.P = np.vstack([self.P, P])
        self.T = np.vstack([self.T, T[:, :3] + n0])
        self.R = np.r_[self.R, ids[T[:, 3]]]
        return 'add NACA %s wing, chord %g, z %g to %g, %g deg about %g of the chord, %s trailing edge, as %s' % (
            str(code).strip(), c, z0, z1, float(alpha), float(pivot), 'blunt' if base else 'sharp',
            ', '.join(names[i] for i in used))

    def op_add_outline(self, rows=None, shape=None, values=None, thickness=None, plane='xy', place=0.0, segments=None, types=None, fresh=False):
        """A slab from an outline (outline.py): rows of lines, arcs, curves and circles with their patch names, or a
        ready-made shape with its values. The flat sides are the patches back and front. fresh: in place of what is there."""
        import outline
        try:
            if not rows:
                rows, own = outline.shape(shape, values)
                thickness = thickness or own
            V, T, names, kinds, made = outline.slab(rows, self._fill_segments, thickness, plane, place or 0.0, segments or outline.SEGMENTS)
        except outline.OutlineError as e:
            raise OpError(str(e))
        if fresh:
            self.P, self.T, self.R, self.patches = np.zeros((0, 3)), np.zeros((0, 3), np.int64), np.zeros(0, np.int64), []
        n = len(self.P)
        used = {q['name'] for q in self.patches}
        ids = []
        for nm, kind in zip(names, kinds):
            new, k = nm, 2
            while new in used:                              # a name in use keeps its patch: this one gets a number
                new = '%s_%d' % (nm, k)
                k += 1
            ids.append(self._new_patch(new, (types or {}).get(nm, kind)))
        self.P = np.vstack([self.P, V])
        self.T = np.vstack([self.T, T[:, :3] + n])
        self.R = np.r_[self.R, np.asarray(ids, np.int64)[T[:, 3]]]
        return 'add a slab from an outline, %.4g m thick, area %.6g m2%s, as %s' % (
            made['thickness'], made['area'], ', %d hole%s' % (made['holes'], 's' if made['holes'] > 1 else '') if made['holes'] else '', ', '.join(names))

    def op_split_by_plane(self, patches, origin, normal, name=None, type=None):
        """Cuts patches along the line where a plane meets them; the part on the side the normal points to becomes the
        patch `name`. The triangles are cut exactly at the line, those of the neighbours too where they share an edge."""
        sel, names = self._selection(patches, 'the split')
        n, o = np.asarray(normal, float).reshape(3), np.asarray(origin, float).reshape(3)
        if not np.linalg.norm(n) > 0:
            raise OpError('give the direction the plane faces')
        n = n / np.linalg.norm(n)
        d = (self.P - o) @ n
        eps = 1e-9 * (float(np.linalg.norm(self.P.max(0) - self.P.min(0))) or 1.0)
        d[np.abs(d) <= eps] = 0.0
        P, new = [p for p in self.P], {}
        for t in self.T[sel]:
            for a, b in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
                k = (int(min(a, b)), int(max(a, b)))
                if d[a] * d[b] < 0 and k not in new:
                    new[k] = len(P)
                    P.append(self.P[k[0]] + d[k[0]] / (d[k[0]] - d[k[1]]) * (self.P[k[1]] - self.P[k[0]]))
        side = np.where(sel, d[self.T].sum(1) > 0, False)
        T, R, S = [], [], []
        for t, r, s, up in zip(self.T, self.R, sel, side):
            t = [int(v) for v in t]
            m = [new.get((min(t[i], t[(i + 1) % 3]), max(t[i], t[(i + 1) % 3]))) for i in range(3)] if new else [None] * 3
            c = [i for i in range(3) if m[i] is not None]
            if not c:
                T.append(t), R.append(r), S.append(up)
                continue
            if len(c) == 1:
                i = c[0]
                a, b, q = t[i], t[(i + 1) % 3], t[(i + 2) % 3]
                parts = [(a, m[i], q), (m[i], b, q)]
            elif len(c) == 2:
                i = next(k for k in range(3) if m[k] is not None and m[(k + 2) % 3] is not None)      # the corner between the two cut edges
                a, b, q = t[i], t[(i + 1) % 3], t[(i + 2) % 3]
                p1, p2 = m[i], m[(i + 2) % 3]
                parts = [(a, p1, p2), (p1, b, q), (p1, q, p2)]
            else:
                parts = [(t[0], m[0], m[2]), (m[0], t[1], m[1]), (m[2], m[1], t[2]), (m[0], m[1], m[2])]
            for q in parts:
                T.append(q), R.append(r)
                S.append(bool(s) and sum(d[v] if v < len(d) else 0.0 for v in q) > 0)
        S = np.asarray(S, bool)
        if not S.any() or not (np.asarray(sel).any() and (~S & np.isin(np.asarray(R), np.unique(self.R[sel]))).any()):
            raise OpError('the plane does not cut %s: nothing was changed' % ', '.join(names))
        self.P, self.T, self.R = np.asarray(P, float), np.asarray(T, np.int64), np.asarray(R, np.int64)
        old = self.patches[int(self.R[np.flatnonzero(S)[0]])]
        j = self._new_patch(name or self._unique_name(old['name'] + '_part'), type or old['type'])
        if j in np.unique(self.R[S]):
            raise OpError('give the new part another name than the patch it is cut from')
        self.R[S] = j
        self._drop_empty_patches()
        return 'split %s along a plane: %d triangles are now %s' % (', '.join(names), int(S.sum()), name or old['name'] + '_part')

    def op_add_cylinder(self, p0, p1, radius, name='farfield', ends=None, segments=64, type=None):
        """A closed cylinder from p0 to p1; ends: optional names for the two end caps."""
        a, b, r, n = np.asarray(p0, float), np.asarray(p1, float), float(radius), int(max(8, int(segments)))
        ax = b - a
        L = np.linalg.norm(ax)
        if L <= 0 or r <= 0:
            raise OpError('the cylinder needs two different end points and a positive radius')
        ax /= L
        u = np.cross(ax, (1, 0, 0) if abs(ax[0]) < 0.9 else (0, 1, 0))
        u /= np.linalg.norm(u)
        w = np.cross(ax, u)
        V = [a, b]
        for j in range(n):
            p = 2 * math.pi * j / n
            d = r * (math.cos(p) * u + math.sin(p) * w)
            V += [a + d, b + d]
        names = [name] + (list(ends) if ends else [])
        if ends and len(ends) != 2:
            raise OpError('give two end names')
        e0, e1 = (1, 2) if ends else (0, 0)
        T = []
        for j in range(n):
            a0, b0, a1, b1 = 2 + 2 * j, 3 + 2 * j, 2 + 2 * ((j + 1) % n), 3 + 2 * ((j + 1) % n)
            T += [(a0, a1, b1, 0), (a0, b1, b0, 0), (0, a1, a0, e0), (1, b0, b1, e1)]
        self._add(V, T, names, type)
        return 'add cylinder radius %g, length %g as %s' % (r, L, ', '.join(names))

    # repair
    def op_weld(self, tolerance=None):
        """Merge points closer than tolerance (default 1e-7 of the diagonal); drop collapsed and repeated triangles."""
        diag = float(np.linalg.norm(self.P.max(0) - self.P.min(0))) or 1.0
        tol = float(tolerance) if tolerance else 1e-7 * diag
        key = np.round(self.P / tol).astype(np.int64)
        _, first, inv = np.unique(key, axis=0, return_index=True, return_inverse=True)
        n0, m0 = len(self.P), len(self.T)
        self.P = self.P[first]
        self.T = inv.reshape(-1)[self.T]
        ok = (self.T[:, 0] != self.T[:, 1]) & (self.T[:, 1] != self.T[:, 2]) & (self.T[:, 0] != self.T[:, 2])
        self.T, self.R = self.T[ok], self.R[ok]
        _, keep = np.unique(np.sort(self.T, 1), axis=0, return_index=True)
        keep.sort()
        self.T, self.R = self.T[keep], self.R[keep]
        self._drop_empty_patches()
        self._drop_unused_points()
        return 'weld at %g: %d points merged, %d triangles removed' % (tol, n0 - len(self.P), m0 - len(self.T))

    def _boundary_loops(self):
        e, inv, count = self._edges()
        side = np.flatnonzero(count[inv] == 1)
        nxt = {}
        for s in side:
            t, k = divmod(int(s), 3)
            a, b = int(self.T[t, k]), int(self.T[t, (k + 1) % 3])
            nxt.setdefault(a, []).append((b, t))
        loops, used = [], set()
        for start in list(nxt):
            if start in used or len(nxt[start]) != 1:
                continue
            loop, tris, cur = [start], [], start
            while True:
                used.add(cur)
                if cur not in nxt or len(nxt[cur]) != 1:
                    loop = None
                    break
                b, t = nxt[cur][0]
                tris.append(t)
                if b == start:
                    break
                if b in used:
                    loop = None
                    break
                loop.append(b)
                cur = b
            if loop and len(loop) >= 3:
                loops.append((loop, tris))
        return loops

    def op_fill_holes(self, max_size=None, name=None):
        """Close holes (loops of open edges) no wider than max_size (default 5% of the diagonal)."""
        diag = float(np.linalg.norm(self.P.max(0) - self.P.min(0))) or 1.0
        lim = float(max_size) if max_size else 0.05 * diag
        filled = skipped = 0
        for loop, tris in self._boundary_loops():
            pts = self.P[loop]
            if np.linalg.norm(pts.max(0) - pts.min(0)) > lim:
                skipped += 1
                continue
            c = len(self.P)
            self.P = np.vstack([self.P, pts.mean(0)])
            # the hole's edges run with the neighbouring triangles: the fill runs against them
            new = np.array([(loop[(i + 1) % len(loop)], loop[i], c) for i in range(len(loop))], np.int64)
            r = self._new_patch(name) if name else int(np.bincount(self.R[tris]).argmax())
            self.T = np.vstack([self.T, new])
            self.R = np.r_[self.R, np.full(len(new), r)]
            filled += 1
        return 'fill holes up to %g wide: %d filled, %d larger ones left' % (lim, filled, skipped)

    # plane cut
    def op_cut_plane(self, axis='x', position=0.0, keep='+', cap=True, name='symmetry', type='symmetryPlane',
                     origin=None, normal=None):
        """Keep the part on one side of a plane; close the cut with a cap patch."""
        if normal is None:
            n = np.zeros(3)
            n['xyz'.index(axis)] = 1.0
            o = n * float(position)
        else:
            n, o = np.asarray(normal, float), np.asarray(origin if origin is not None else (0, 0, 0), float)
            n /= np.linalg.norm(n)
        if keep in ('-', 'below', 'negative'):
            n = -n
        d = (self.P - o) @ n
        eps = 1e-9 * (float(np.linalg.norm(self.P.max(0) - self.P.min(0))) or 1.0)
        side = np.where(d > eps, 1, np.where(d < -eps, -1, 0))
        if not (side < 0).any():
            return 'cut: nothing lies on the removed side'
        if not (side > 0).any():
            raise OpError('the cut would remove the whole surface')
        P = [p for p in self.P]
        cutpt = {}

        def cross(a, b):
            k = (a, b) if a < b else (b, a)
            if k not in cutpt:
                t = d[a] / (d[a] - d[b])
                cutpt[k] = len(P)
                P.append(self.P[a] + t * (self.P[b] - self.P[a]))
            return cutpt[k]
        T, R, segs = [], [], []
        for t, r in zip(self.T, self.R):
            s = side[t]
            if (s >= 0).all():
                T.append(t)
                R.append(r)
                on = [int(v) for v, sv in zip(t, s) if sv == 0]
                if len(on) == 2 and (s > 0).any():
                    segs.append(on)
                continue
            if (s <= 0).all():
                continue
            poly, ends = [], []
            for i in range(3):
                a, b = int(t[i]), int(t[(i + 1) % 3])
                if side[a] >= 0:
                    poly.append(a)
                    if side[a] == 0:
                        ends.append(a)
                if side[a] * side[b] < 0:
                    c = cross(a, b)
                    poly.append(c)
                    ends.append(c)
            for i in range(1, len(poly) - 1):
                T.append((poly[0], poly[i], poly[i + 1]))
                R.append(r)
            if len(ends) == 2:
                segs.append(ends)
        self.P, self.T, self.R = np.array(P), np.array(T, np.int64), np.array(R, np.int64)
        ncap = 0
        if cap and segs:
            import vtk
            ids = sorted({v for s in segs for v in s})
            local = {v: i for i, v in enumerate(ids)}
            pts = vtk.vtkPoints()
            pts.SetDataTypeToDouble()        # single precision loses thin parts (a sharp trailing edge in a far field)
            for v in ids:
                pts.InsertNextPoint(*self.P[v])
            lines = vtk.vtkCellArray()
            for a, b in segs:
                lines.InsertNextCell(2)
                lines.InsertCellPoint(local[a])
                lines.InsertCellPoint(local[b])
            pd = vtk.vtkPolyData()
            pd.SetPoints(pts)
            pd.SetLines(lines)
            tri = vtk.vtkContourTriangulator()
            tri.SetInputData(pd)
            tri.Update()
            out = tri.GetOutput()
            new = []
            for i in range(out.GetNumberOfCells()):
                c = out.GetCell(i)
                if c.GetNumberOfPoints() == 3:
                    new.append([ids[c.GetPointId(k)] for k in range(3)])
            if new:
                new = np.array(new, np.int64)
                # the cap faces away from the kept part
                nn = np.cross(self.P[new[:, 1]] - self.P[new[:, 0]], self.P[new[:, 2]] - self.P[new[:, 0]])
                flip = (nn @ n) > 0
                new[flip] = new[flip][:, [0, 2, 1]]
                r = self._new_patch(name, type)
                self.T = np.vstack([self.T, new])
                self.R = np.r_[self.R, np.full(len(new), r)]
                ncap = len(new)
        self._drop_empty_patches()
        self._drop_unused_points()
        return 'cut at plane, kept the %s side%s' % (keep, ', cap %s (%d triangles)' % (name, ncap) if ncap else
                                                    (', no cap could be made' if cap else ''))

    # ------------------------------------------------------------ output ----
    def feature_edges(self, angle):
        """Edges sharper than angle or between two patches, as point pairs."""
        e, inv, count = self._edges()
        m = len(self.T)
        tri = np.repeat(np.arange(m), 3)
        order = np.argsort(inv, kind='stable')
        inv_s, tri_s, e_s = inv[order], tri[order], e[order]
        two = count[inv_s] == 2
        first = np.r_[True, inv_s[1:] != inv_s[:-1]]
        a, b, ed = tri_s[two & first], tri_s[two & ~first], e_s[two & first]
        n = self.normals()
        ln = np.linalg.norm(n, axis=1) + 1e-300
        cosang = np.einsum('ij,ij->i', n[a], n[b]) / (ln[a] * ln[b])
        sharp = (cosang < math.cos(math.radians(angle))) | (self.R[a] != self.R[b])
        return ed[sharp]

    def write(self, path, feature_angle=None):
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        if path.suffix.lower() == '.stl':
            with open(path, 'w') as f:
                nrm = self.normals()
                nrm /= (np.linalg.norm(nrm, axis=1)[:, None] + 1e-300)
                for i, p in enumerate(self.patches):
                    f.write('solid %s\n' % p['name'])
                    for t in np.flatnonzero(self.R == i):
                        f.write(' facet normal %.9g %.9g %.9g\n  outer loop\n' % tuple(nrm[t]))
                        for v in self.T[t]:
                            f.write('   vertex %.12g %.12g %.12g\n' % tuple(self.P[v]))
                        f.write('  endloop\n endfacet\n')
                    f.write('endsolid %s\n' % p['name'])
            return str(path)
        if path.suffix.lower() != '.fms':
            raise OpError('write .fms or .stl')
        edges = self.feature_edges(float(feature_angle)) if feature_angle else np.zeros((0, 2), np.int64)
        with open(path, 'w') as f:
            f.write('%d\n(\n' % len(self.patches))
            for p in self.patches:
                f.write('\n%s\n%s\n' % (p['name'], p['type']))
            f.write(')\n\n\n%d\n(\n' % len(self.P))
            np.savetxt(f, self.P, fmt='(%.12g %.12g %.12g)')
            f.write(')\n\n\n%d\n(\n' % len(self.T))
            np.savetxt(f, np.c_[self.T, self.R], fmt='((%d %d %d) %d)')
            f.write(')\n\n\n%d\n(\n' % len(edges))
            if len(edges):
                np.savetxt(f, edges, fmt='(%d %d)')
            f.write(')\n\n0()\n0()\n0()\n')
        return str(path)


if __name__ == '__main__':
    if len(sys.argv) == 4 and sys.argv[1] == '--boolean':
        _boolean_child(sys.argv[2], sys.argv[3])
    else:
        print(json.dumps(Model.load(sys.argv[1]).state(), indent=1))
