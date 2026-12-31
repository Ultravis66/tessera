#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Folded triangles in a triangulated surface: find them, and take them out of a closed surface.

A fold is an edge whose two triangles turn back on each other by more than FOLD_ANGLE degrees where the
surface doubles back on itself and goes on: one of the two triangles turns that far at another of its sides
too (it lies upside down), or right beside the edge, along it, the surface turns again, the same way so that
both turns together exceed CURL degrees, or back the other way by more than BACK degrees. A genuinely sharp edge
turns as far, but once: the trailing edge of a blade, the rim of a thin plate, for a body or for a hole in a
domain alike. It is not a fold. Nothing here needs to know which side of the surface is inside.

    find(P, T)            -> t1, t2: the two triangles of every folded edge
    count(P, T)           -> the number of triangles on a folded edge
    repair(P, T, tol)     -> P, T, report      (T: m x 4, three points and the patch)

repair() takes the folds out one by one: it swaps the diagonal of two triangles, collapses a side into a point,
moves a point along the surface or fills the piece round the fold anew from its rim, until none is left or no
move helps. A move is taken only if the surface stays closed and manifold, no new fold and no triangle without
area comes of it, and the surface moves by no more than LIMIT * tol, against its state before the move and
against the surface as it came (a point on the line between two patches moves along that line, or no farther
than that either, and a new triangle lies within twice that of its own patch as it came: the patches keep
their places). A patch narrower than that (a rounded edge a few thousandths of a millimetre across) may lose
triangles or vanish; the report names it.
"""
import math

import numpy as np

FOLD_ANGLE = 150.0
CURL = 300.0                  # two turns the same way side by side, together more than this: the surface curls over
BACK = 90.0                   # a turn back beside a sharp one by more than this: the surface zigzags
LIMIT = 2.0                   # how far a move may change the surface, in triangulation tolerances
NEEDLE = 1e-7                 # lower than this share of its coordinates: the height of a needle is rounding
_COS = math.cos(math.radians(FOLD_ANGLE))
_ALONG = 0.7                  # side by side: directions within 45 degrees
_FLAT = 1e-8                  # a triangle lower than this share of its longest side has no area


def _normals(P, T):
    a = P[T[:, 0]]
    return np.cross(P[T[:, 1]] - a, P[T[:, 2]] - a)


def _pairs(T, npts):
    """Edges used by exactly two triangles: the triangles (t1, t2) and points (k x 2) of each; and every edge
    with the number of triangles on it."""
    m = len(T)
    e = np.sort(np.concatenate([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]]), 1)
    key = e[:, 0]*np.int64(npts) + e[:, 1]
    o = np.argsort(key, kind='stable')
    _, start, cnt = np.unique(key[o], return_index=True, return_counts=True)
    two = start[cnt == 2]
    tri = np.tile(np.arange(m), 3)[o]
    return tri[two], tri[two + 1], e[o][two], (e[o][start], cnt)


def _third(T, rows, ab):
    x = T[rows]
    return np.where((x != ab[:, :1]) & (x != ab[:, 1:]), x, -1).max(1)


def _dot(p, q):
    return p[0]*q[0] + p[1]*q[1] + p[2]*q[2]


def _sub(p, q):
    return (p[0] - q[0], p[1] - q[1], p[2] - q[2])


def _unit(p, q, w):
    e, f = _sub(q, p), _sub(w, p)
    n = (e[1]*f[2] - e[2]*f[1], e[2]*f[0] - e[0]*f[2], e[0]*f[1] - e[1]*f[0])
    ln = math.sqrt(_dot(n, n))
    return (n[0]/ln, n[1]/ln, n[2]/ln) if ln > 0 else (0.0, 0.0, 0.0)


def _again(turn, sense, D, near):
    """Whether the surface turns again beside a sharp edge (turn in degrees, sense +-1, unit direction D):
    near lists the edges over 90 degrees at its four points as (turn, sense, unit direction, point, other
    end, the sharp edge's other end where the point is one of its ends else None)."""
    for t2, s2, D2, pv, px, pw in near:
        if abs(_dot(D, D2)) <= _ALONG:
            continue
        if pw is not None and _dot(_sub(px, pv), _sub(pw, pv)) <= 0:
            continue                             # it goes on along the same line: the same crease
        if (s2 == sense and turn + t2 > CURL) or (s2 == -sense and t2 > BACK):
            return True
    return False


def _one_way_round(T, npts):
    """T with the triangles of each connected piece wound the same way round. Many STL files mix the two, and
    two neighbours wound differently have opposite normals on a flat surface: no fold. (Not changed where every
    side shared by two triangles is already walked once each way.)"""
    e = np.concatenate([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]])
    key = np.minimum(e[:, 0], e[:, 1])*np.int64(npts) + np.maximum(e[:, 0], e[:, 1])
    o = np.argsort(key, kind='stable')
    _, start, cnt = np.unique(key[o], return_index=True, return_counts=True)
    two = start[cnt == 2]
    tri = np.tile(np.arange(len(T)), 3)[o]
    up = (e[:, 0] < e[:, 1])[o]
    r1, r2, differ = tri[two], tri[two + 1], up[two] == up[two + 1]
    if not differ.any():
        return T
    near = [[] for _ in range(len(T))]
    for a, b, d in zip(r1.tolist(), r2.tolist(), differ.tolist()):
        near[a].append((b, d))
        near[b].append((a, d))
    turned = [None]*len(T)
    for s in range(len(T)):
        if turned[s] is not None:
            continue
        turned[s] = False
        stack = [s]
        while stack:
            a = stack.pop()
            for b, d in near[a]:
                if turned[b] is None:
                    turned[b] = turned[a] != d
                    stack.append(b)
    turned = np.array(turned, bool)
    T = T.copy()
    T[turned] = T[turned][:, [0, 2, 1]]
    return T


def find(P, T):
    """The two triangles of every folded edge (arrays t1, t2)."""
    P = np.asarray(P, float)
    T = _one_way_round(np.asarray(T, np.int64)[:, :3], len(P))
    none = np.zeros(0, np.int64), np.zeros(0, np.int64)
    if not len(T):
        return none
    n = _normals(P, T)
    u = n/np.maximum(np.linalg.norm(n, axis=1), 1e-300)[:, None]
    t1, t2, ab, _ = _pairs(T, len(P))
    cosv = np.einsum('ij,ij->i', u[t1], u[t2])
    sharp = np.flatnonzero(cosv < _COS)
    if not len(sharp):
        return none
    turn = np.degrees(np.arccos(np.clip(cosv, -1, 1)))
    c, d = _third(T, t1, ab), _third(T, t2, ab)
    a = P[ab[:, 0]]
    sense = np.where(np.einsum('ij,ij->i', P[d] - a, u[t1]) + np.einsum('ij,ij->i', P[c] - a, u[t2]) < 0, -1, 1)
    D = P[ab[:, 1]] - a
    D /= np.maximum(np.linalg.norm(D, axis=1), 1e-300)[:, None]
    turns = np.bincount(np.concatenate([t1[sharp], t2[sharp]]), minlength=len(T))
    fold = (turns[t1[sharp]] > 1) | (turns[t2[sharp]] > 1)
    big = np.flatnonzero(cosv < 0)               # the edges over 90 degrees, by point
    at = np.concatenate([ab[big, 0], ab[big, 1]])
    which = np.concatenate([big, big])
    o = np.argsort(at, kind='stable')
    at, which = at[o], which[o]
    for k, i in enumerate(sharp):
        if fold[k]:
            continue
        ends = (int(ab[i, 0]), int(ab[i, 1]))
        near = []
        for v in (ends[0], ends[1], int(c[i]), int(d[i])):
            lo, hi = np.searchsorted(at, [v, v + 1])
            for j in which[lo:hi]:
                if j == i:
                    continue
                x = ab[j, 1] if ab[j, 0] == v else ab[j, 0]
                w = None if v not in ends else P[ends[1] if v == ends[0] else ends[0]]
                near.append((turn[j], sense[j], D[j], P[v], P[x], w))
        fold[k] = _again(turn[i], sense[i], D[i], near)
    return t1[sharp[fold]], t2[sharp[fold]]


def count(P, T):
    """The number of triangles on a folded edge. Needles lower than NEEDLE times their own coordinates do not
    count: which way such a one faces is rounding."""
    t1, t2 = find(P, T)
    if not len(t1):
        return 0
    P = np.asarray(P, float)
    T = np.asarray(T, np.int64)[:, :3]
    rows = np.unique(np.concatenate([t1, t2]))
    X = P[T[rows]]
    longest = np.sqrt(((X - np.roll(X, 1, axis=1))**2).sum(2).max(1))
    height = np.zeros(len(T))                    # less the part of it that is rounding
    height[rows] = np.linalg.norm(_normals(P, T[rows]), axis=1)/np.maximum(longest, 1e-300) - NEEDLE*np.abs(X).max((1, 2))
    keep = np.minimum(height[t1], height[t2]) > 0
    return int(len(np.unique(np.concatenate([t1[keep], t2[keep]]))))


def distance(Q, A, B, C):
    """Distance from every point of Q (k x 3) to the nearest of the triangles (A, B, C) (m x 3 each)."""
    Q = np.asarray(Q, float)[:, None, :]
    out = np.full((Q.shape[0], len(A)), np.inf)
    for a, b in ((A, B), (B, C), (C, A)):
        d = b - a
        L = (d*d).sum(-1)
        t = np.clip(((Q - a)*d).sum(-1)/np.where(L > 0, L, 1), 0, 1)
        out = np.minimum(out, np.linalg.norm(Q - a - t[..., None]*d, axis=-1))
    n = np.cross(B - A, C - A)
    nn = (n*n).sum(-1)
    ok = nn > 0
    inside = ok & ((np.cross(B - A, Q - A)*n).sum(-1) >= 0) & ((np.cross(C - B, Q - B)*n).sum(-1) >= 0) \
        & ((np.cross(A - C, Q - C)*n).sum(-1) >= 0)
    h = np.abs(((Q - A)*n).sum(-1))/np.sqrt(np.where(ok, nn, 1))
    return np.where(inside, np.minimum(out, h), out).min(1)


def samples(X, k=6):
    """Points spread over each triangle of X (m x 3 x 3): the corners, along the sides and inside."""
    w = np.array([(i, j, k - i - j) for i in range(k + 1) for j in range(k + 1 - i)], float)/k
    return np.einsum('sk,mkd->msd', w, X).reshape(-1, 3)


def gap(X, Y, k=6):
    """How far the triangles X lie from the triangles Y, or Y from X (both m x 3 x 3), whichever is more."""
    if not len(X) or not len(Y):
        return 0.0 if len(X) == len(Y) else math.inf
    d = 0.0
    for U, V in ((X, Y), (Y, X)):
        q = samples(U, k)
        for s in range(0, len(q), 2048):
            d = max(d, float(distance(q[s:s + 2048], V[:, 0], V[:, 1], V[:, 2]).max()))
    return d


class _Surface:
    """The surface under repair. Rows of T change in place; a removed row is marked dead. A state is the
    surface with some rows replaced: {row: three points, or None for a removed row} and {point: new place}."""

    def __init__(self, P, T):
        self.P, self.T = P, T
        self.at = P.tolist()                     # points and triangles as plain lists: quicker one by one
        self.rows = [tuple(t) for t in T[:, :3].tolist()]
        self.alive = np.ones(len(T), bool)
        flat = T[:, :3].ravel()
        self.order = np.argsort(flat, kind='stable')
        self.start = np.searchsorted(flat[self.order], np.arange(len(P) + 1))
        self.stars = {}
        self.base, self.base_at = {}, {}         # sides of the surface as it stands, by side and by point

    def forget(self, verts):
        """The sides at the points verts have changed."""
        for v in verts:
            for key in self.base_at.pop(v, ()):
                self.base.pop(key, None)

    def star(self, v):
        s = self.stars.get(v)
        if s is None:
            rows = (int(x)//3 for x in self.order[self.start[v]:self.start[v + 1]])
            s = self.stars[v] = {r for r in rows if self.alive[r]}
        return s

    def tri(self, r, over=None):
        if over and r in over:
            return over[r]
        return self.rows[r]

    def star_in(self, v, over):
        if not over:
            return self.star(v)
        s = {r for r in self.star(v) if r not in over}
        s.update(r for r, t in over.items() if t is not None and v in t)
        return s

    def _side(self, key, over, X):
        a, b = key
        rows = self.star_in(a, over) & self.star_in(b, over)
        if len(rows) != 2:
            return None
        r, o = rows
        tr, to = self.tri(r, over), self.tri(o, over)
        c = [v for v in tr if v != a and v != b][0]
        d = [v for v in to if v != a and v != b][0]
        ur, uo = _unit(X(tr[0]), X(tr[1]), X(tr[2])), _unit(X(to[0]), X(to[1]), X(to[2]))
        turn = math.degrees(math.acos(max(-1.0, min(1.0, _dot(ur, uo)))))
        pa = X(a)
        sense = -1 if _dot(_sub(X(d), pa), ur) + _dot(_sub(X(c), pa), uo) < 0 else 1
        D = _sub(X(b), pa)
        ln = math.sqrt(_dot(D, D)) or 1e-300
        return turn, sense, (D[0]/ln, D[1]/ln, D[2]/ln), (r, o), (c, d)

    def folds_near(self, verts, over, pos):
        """The folded edges among the sides of the triangles at the points verts, in the given state: the same
        rule as find()."""
        at = self.at
        X = (lambda v: pos[v] if v in pos else at[v]) if pos else at.__getitem__
        cache_edge, cache_turns = {}, {}
        touched = set()                          # points whose sides differ from the surface as it stands
        for v in pos or ():                      # a point moved: every side of a triangle on it
            for r in self.star(v):
                touched.update(self.rows[r])
        for r, t in (over or {}).items():
            touched.update(self.rows[r])
            touched.update(t or ())

        def edge(a, b):
            """(turn, sense, direction, triangles, third points) of the side a-b, None unless on two triangles."""
            key = (a, b) if a < b else (b, a)
            if key not in cache_edge:
                if key[0] in touched or key[1] in touched:
                    cache_edge[key] = self._side(key, over, X)
                else:
                    if key not in self.base:
                        self.base[key] = self._side(key, None, at.__getitem__)
                        self.base_at.setdefault(key[0], set()).add(key)
                        self.base_at.setdefault(key[1], set()).add(key)
                    cache_edge[key] = self.base[key]
            return cache_edge[key]

        def turns(r):
            if r not in cache_turns:
                t = self.tri(r, over)
                k = 0
                for a, b in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
                    e = edge(a, b)
                    k += e is not None and e[0] > FOLD_ANGLE
                cache_turns[r] = k
            return cache_turns[r]

        def folded(a, b):
            e = edge(a, b)
            if e is None or not e[0] > FOLD_ANGLE:
                return False
            turn, sense, D, (r, o), (c, d) = e
            if turns(r) > 1 or turns(o) > 1:
                return True
            near, seen = [], set()
            for v in (a, b, c, d):
                for q in self.star_in(v, over):
                    for x in self.tri(q, over):
                        if x == v or (v, x) in seen or {v, x} == {a, b}:
                            continue
                        seen.add((v, x))
                        f = edge(v, x)
                        if f is None or not f[0] > 90:
                            continue
                        w = None if v not in (a, b) else X(b if v == a else a)
                        near.append((f[0], f[1], f[2], X(v), X(x), w))
            return _again(turn, sense, D, near)
        rows = set()
        for v in verts:
            rows |= self.star_in(v, over)
        out, done = set(), set()
        for r in rows:
            t = self.tri(r, over)
            for a, b in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
                key = (a, b) if a < b else (b, a)
                if key not in done:
                    done.add(key)
                    if folded(*key):
                        out.add(key)
        return out


def repair(P, T, tol, limit=None, rounds=20):
    """Take the folds out of a closed surface. P: points, T: triangles (three points, patch), tol: the
    triangulation tolerance. Returns P, T and a report: folds before and after, the moves made, the largest
    change of the surface one move made, and the patches that lost every triangle. Points no triangle uses any
    more stay in P."""
    P = np.array(P, float)
    T = np.array(T, np.int64)
    limit = LIMIT*tol if limit is None else float(limit)
    report = {'before': 0, 'after': 0, 'swaps': 0, 'collapses': 0, 'moved': 0, 'refills': 0, 'short': 0,
              'largest_change': 0.0, 'vanished': [], 'limit': limit}
    f1, _ = find(P, T)
    report['before'] = report['after'] = len(f1)
    if not len(f1):
        return P, T, report
    patches = set(int(r) for r in T[:, 3])
    _, _, _, (edges, cnt) = _pairs(T[:, :3], len(P))
    fixed = np.zeros(len(P), bool)              # points on an open or non-manifold edge are left alone
    fixed[edges[cnt != 2].ravel()] = True
    S = _Surface(P, T)
    P0 = P.copy()                               # the surface as it came, to hold every change against
    flat0 = T[:, :3].ravel().copy()
    order0 = np.argsort(flat0, kind='stable')
    start0 = np.searchsorted(flat0[order0], np.arange(len(P) + 1))
    T0 = T[:, :3].copy()
    R0 = T[:, 3].copy()

    def original(verts, patch=None):
        """The triangles of the surface as it came that had a corner at one of the points verts (of one patch)."""
        rows = np.unique(np.concatenate([order0[start0[v]:start0[v + 1]] for v in verts])//3)
        if patch is not None:
            rows = rows[R0[rows] == patch]
        return P0[T0[rows]]

    def patch_lines(v):
        """The far points of the sides at v that lie between two patches."""
        far = set()
        for r in S.star(v):
            t = S.tri(r)
            for a, b in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
                if v in (a, b):
                    o = (S.star(a) & S.star(b)) - {r}
                    if len(o) == 1 and T[o.pop(), 3] != T[r, 3]:
                        far.add(b if a == v else a)
        return far

    def evaluate(move, strict=True):
        """(folds taken out, change of the surface), or None where the move is not allowed."""
        changes, pos, verts, rename, relabel = move
        X = (lambda v: pos[v] if v in pos else P[v])
        Y = (lambda v: pos[v] if v in pos else S.at[v])
        new = [t for t in changes.values() if t is not None]
        for t in new:
            if len(set(t)) < 3:
                return None
            a, b, c = Y(t[0]), Y(t[1]), Y(t[2])
            e, f = _sub(b, a), _sub(c, a)
            g = _sub(c, b)
            n = (e[1]*f[2] - e[2]*f[1], e[2]*f[0] - e[0]*f[2], e[0]*f[1] - e[1]*f[0])
            if not math.sqrt(_dot(n, n)) > 2*_FLAT*max(_dot(e, e), _dot(f, f), _dot(g, g)):
                return None
        before = S.folds_near(verts, None, None)
        after = S.folds_near(verts, changes, pos)
        if rename:
            r = lambda v: rename.get(v, v)      # noqa: E731
            before = {(min(r(a), r(b)), max(r(a), r(b))) for a, b in before if r(a) != r(b)}
        if not (after < before if strict else after <= before):
            return None
        old = np.array([[P[v] for v in S.tri(r)] for r in changes])
        nw = np.array([[X(v) for v in t] for t in new]) if new else np.zeros((0, 3, 3))
        g = gap(old, nw, 4)
        if g > limit:
            return None
        if len(nw):                              # and no farther than the limit from the surface as it came
            q = samples(nw, 4)
            ref = original(verts)
            for s in range(0, len(q), 2048):
                g = max(g, float(distance(q[s:s + 2048], ref[:, 0], ref[:, 1], ref[:, 2]).max()))
            if g > limit:
                return None
            # and each near its own patch as it came: a line between patches may shift by a sliver or two
            # (twice the limit), but a patch does not wander along a chain of moves
            label = np.array([relabel.get(r, T[r, 3]) for r, t in changes.items() if t is not None])
            for p in set(label.tolist()):
                ref = original(verts, p)
                if not len(ref):
                    return None
                qp = samples(nw[label == p], 4)
                if float(distance(qp, ref[:, 0], ref[:, 1], ref[:, 2]).max()) > 2*limit:
                    return None
        return len(before) - len(after), g

    def apply(move):
        changes, pos, _, _, patch = move
        verts = set()
        for r, t in changes.items():
            verts.update(S.tri(r))
            if t is not None:
                verts.update(t)
        for v in verts:
            S.star(v)
        S.forget(verts | {x for v in pos for r in S.star(v) for x in S.tri(r)})
        touched.update(verts)
        for r, t in changes.items():
            for v in S.tri(r):
                S.stars[v].discard(r)
            if t is None:
                S.alive[r] = False
            else:
                T[r, :3] = t
                S.rows[r] = tuple(t)
                for v in t:
                    S.stars[v].add(r)
        for r, p in patch.items():
            T[r, 3] = p
        for v, x in pos.items():
            P[v] = x
            S.at[v] = list(x)

    def oriented(r, a, b):
        t = S.tri(r)
        for k in range(3):
            if t[k] == a and t[(k + 1) % 3] == b:
                return t[k], t[(k + 1) % 3], t[(k + 2) % 3]
        return None

    def off_line(c, a, b):
        d = P[b] - P[a]
        s = float(np.clip((P[c] - P[a]) @ d/max(float(d @ d), 1e-300), 0, 1))
        return float(np.linalg.norm(P[c] - P[a] - s*d))

    def swap(a, b):
        rows = S.star(a) & S.star(b)
        if len(rows) != 2:
            return None
        r1, r2 = sorted(rows)
        o1 = oriented(r1, a, b) or oriented(r1, b, a)
        o2 = oriented(r2, o1[1], o1[0])
        if o2 is None:
            return None
        a, b, c = o1
        d = o2[2]
        if c == d or (S.star(c) & S.star(d)):
            return None
        patch = {}
        if T[r1, 3] != T[r2, 3]:
            # across two patches only to take out a sliver: the one whose far point lies within the limit of
            # the side; both new triangles take the other's patch
            if off_line(c, a, b) <= limit:
                patch = {r1: T[r2, 3]}
            elif off_line(d, a, b) <= limit:
                patch = {r2: T[r1, 3]}
            else:
                return None
        return {r1: (a, d, c), r2: (d, b, c)}, {}, {a, b, c, d}, None, patch

    def collapse(x, y, mid):
        """x goes into y; y moves to the middle if mid."""
        if fixed[x] or fixed[y]:
            return None
        both = S.star(x) & S.star(y)
        if len(both) != 2:
            return None
        third = set()
        for r in both:
            third.update(v for v in S.tri(r) if v != x and v != y)
        nx = {v for r in S.star(x) for v in S.tri(r)} - {x}
        ny = {v for r in S.star(y) for v in S.tri(r)} - {y}
        if (nx & ny) != third or len(third) != 2:
            return None
        to = (P[x] + P[y])/2 if mid else P[y]
        lx = patch_lines(x)
        if lx and not (len(lx) == 2 and y in lx) and np.linalg.norm(P[x] - to) > limit:
            return None
        if mid and patch_lines(y) and np.linalg.norm(P[y] - to) > limit:
            return None
        changes = {r: None if r in both else tuple(y if v == x else v for v in S.tri(r)) for r in S.star(x)}
        pos = {}
        if mid:
            pos[y] = to
            for r in S.star(y):
                changes.setdefault(r, S.tri(r))
        return changes, pos, nx | ny | {x, y}, {x: y}, {}

    def relocate(v):
        """v moved, along the surface round it, into the region where every triangle at v turns the way most of
        their area does (a triangle laid over upside down by a point on the wrong side of a long thin one)."""
        if fixed[v]:
            return None
        rows = list(S.star(v))
        link = []
        nsum = np.zeros(3)
        for r in rows:
            t = S.tri(r)
            k = t.index(v)
            link.append((t[(k + 1) % 3], t[(k + 2) % 3]))
            nsum += np.cross(P[t[1]] - P[t[0]], P[t[2]] - P[t[0]])
        ln = np.linalg.norm(nsum)
        if not ln > 0:
            return None
        z = nsum/ln
        x = np.cross(z, [1.0, 0, 0] if abs(z[0]) < 0.9 else [0, 1.0, 0])
        x /= np.linalg.norm(x)
        y = np.cross(z, x)
        flat = lambda p: np.array([(P[p] - P[v]) @ x, (P[p] - P[v]) @ y])      # noqa: E731
        reach = max(np.linalg.norm(flat(p)) for pq in link for p in pq)
        poly = [np.array(c)*2*reach for c in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
        inside = True
        for p, q in link:                        # keep the side of p -> q where (point, p, q) turns with z
            a, b = flat(p), flat(q)
            d = b - a
            L = np.linalg.norm(d)
            if not L > 0:
                return None
            side = lambda c: (d[0]*(c[1] - a[1]) - d[1]*(c[0] - a[0]))/L - 1e-3*L      # noqa: E731
            inside = inside and side(np.zeros(2)) >= 0
            out = []
            for i in range(len(poly)):
                c, e = poly[i], poly[(i + 1) % len(poly)]
                sc, se = side(c), side(e)
                if sc >= 0:
                    out.append(c)
                if (sc >= 0) != (se >= 0):
                    out.append(c + (e - c)*(sc/(sc - se)))
            poly = out
            if len(poly) < 3:
                return None
        if inside:
            return None
        poly = np.array(poly)
        middle = poly.mean(0)
        if np.linalg.norm(middle) < 1e-12*reach:
            return None
        # the nearest point of the region, a quarter of the way on to its middle
        best = None
        for i in range(len(poly)):
            c, e = poly[i], poly[(i + 1) % len(poly)]
            d = e - c
            s = float(np.clip(-c @ d/max(float(d @ d), 1e-300), 0, 1))
            q = c + s*d
            if best is None or np.linalg.norm(q) < np.linalg.norm(best):
                best = q
        to2 = best + 0.25*(middle - best)
        to = P[v] + to2[0]*x + to2[1]*y
        if patch_lines(v) and np.linalg.norm(to - P[v]) > limit:
            return None
        return {r: S.tri(r) for r in rows}, {v: to}, {v} | {p for pq in link for p in pq}, None, {}

    def refill(seed, rings):
        """The triangles round the fold (the points of seed and rings of neighbours) made anew: a piece of
        surface like a disk, seen along its mean normal, filled from its rim without its inner points."""
        rows = set()
        for r in seed:
            for v in S.tri(r):
                rows |= S.star(v)
        for _ in range(rings - 1):
            rows = set().union(*(S.star(v) for r in rows for v in S.tri(r)))
        # one patch is made anew: the seed's larger; triangles of another go with it only if thinner than the
        # limit (a sliver), else they stay and bound the piece
        def size(r):
            t = S.tri(r)
            nr = float(np.linalg.norm(np.cross(P[t[1]] - P[t[0]], P[t[2]] - P[t[0]])))
            longest = max(np.linalg.norm(P[t[1]] - P[t[0]]), np.linalg.norm(P[t[2]] - P[t[1]]),
                          np.linalg.norm(P[t[0]] - P[t[2]]))
            return nr, nr/max(longest, 1e-300)
        main = int(T[max(seed, key=lambda r: size(r)[0]), 3])
        rows = sorted(r for r in rows if T[r, 3] == main or size(r)[1] <= limit)
        if len(rows) > 200 or not set(seed) <= set(rows):
            return None
        directed = {}
        for r in rows:
            t = S.tri(r)
            for k in range(3):
                directed[(t[k], t[(k + 1) % 3])] = r
        rim = {a: b for (a, b) in directed if (b, a) not in directed}
        if not rim or len(rim) != len({b for b in rim.values()}):
            return None
        loop = [next(iter(rim))]
        while len(loop) <= len(rim):
            nxt = rim.get(loop[-1])
            if nxt is None or nxt == loop[0]:
                break
            loop.append(nxt)
        if len(loop) != len(rim):
            return None
        verts = {v for r in rows for v in S.tri(r)}
        # a piece like a disk: no open or non-manifold edge in it, and one rim (points - sides + triangles = 1)
        sides = {(min(a, b), max(a, b)) for a, b in directed}
        if any(fixed[v] for v in verts) or len(verts) - len(sides) + len(rows) != 1:
            return None
        nsum = sum(np.cross(P[S.tri(r)[1]] - P[S.tri(r)[0]], P[S.tri(r)[2]] - P[S.tri(r)[0]]) for r in rows)
        ln = np.linalg.norm(nsum)
        if not ln > 0:
            return None
        z = nsum/ln
        x = np.cross(z, [1.0, 0, 0] if abs(z[0]) < 0.9 else [0, 1.0, 0])
        x /= np.linalg.norm(x)
        y = np.cross(z, x)
        q = np.array([[P[v] @ x, P[v] @ y] for v in loop])
        q -= q.mean(0)
        n = len(loop)
        if n < 3 or (q[:, 0]*np.roll(q[:, 1], -1) - np.roll(q[:, 0], -1)*q[:, 1]).sum() <= 0:
            return None
        cr = lambda o, a, b: (a[0] - o[0])*(b[1] - o[1]) - (a[1] - o[1])*(b[0] - o[0])     # noqa: E731
        for i in range(n):                       # the rim must not cross itself
            a, b = q[i], q[(i + 1) % n]
            for j in range(i + 2, n):
                if (j + 1) % n == i:
                    continue
                c, d = q[j], q[(j + 1) % n]
                if cr(a, b, c)*cr(a, b, d) < 0 and cr(c, d, a)*cr(c, d, b) < 0:
                    return None
        idx = list(range(n))
        new = []
        while len(idx) > 3:
            best = None
            for k in range(len(idx)):
                i0, i1, i2 = idx[k - 1], idx[k], idx[(k + 1) % len(idx)]
                a, b, c = q[i0], q[i1], q[i2]
                if cr(a, b, c) <= 0:
                    continue
                if any(cr(a, b, q[j]) >= 0 and cr(b, c, q[j]) >= 0 and cr(c, a, q[j]) >= 0
                       for j in idx if j not in (i0, i1, i2)):
                    continue
                longest = max(np.linalg.norm(b - a), np.linalg.norm(c - b), np.linalg.norm(a - c))
                quality = cr(a, b, c)/longest**2
                if best is None or quality > best[0]:
                    best = (quality, k)
            if best is None:
                return None
            k = best[1]
            new.append((loop[idx[k - 1]], loop[idx[k]], loop[idx[(k + 1) % len(idx)]]))
            del idx[k]
        new.append(tuple(loop[i] for i in idx))
        for u, w in {(min(t[k], t[(k + 1) % 3]), max(t[k], t[(k + 1) % 3])) for t in new for k in range(3)}:
            if (u, w) not in directed and (w, u) not in directed and (S.star(u) & S.star(w)) - set(rows):
                return None
        changes = {r: (new[k] if k < len(new) else None) for k, r in enumerate(rows)}
        patch = {r: main for r in rows if T[r, 3] != main}
        return changes, {}, verts, None, patch

    def moves(r1, r2, a, b):
        out = [swap(a, b)]
        sides = set()
        for r in (r1, r2):
            t = S.tri(r)
            for u, v in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
                sides.add((min(u, v), max(u, v)))
        for u, v in sides - {(a, b)}:
            out.append(swap(u, v))
        for v in set(S.tri(r1)) | set(S.tri(r2)):
            out.append(relocate(v))
            for r in S.star(v):                  # short sides at the fold's points
                for w in S.tri(r):
                    if w != v and (min(v, w), max(v, w)) not in sides and np.linalg.norm(P[v] - P[w]) <= limit:
                        sides.add((min(v, w), max(v, w)))
        for u, v in sorted(sides, key=lambda e: np.linalg.norm(P[e[0]] - P[e[1]])):
            out += [collapse(u, v, False), collapse(v, u, False), collapse(u, v, True)]
        return [m for m in out if m is not None]

    def tidy(r1, r2):
        """Sides shorter than tol round the fold collapsed, where that makes no fold: points a few
        thousandths of a millimetre apart, a rounded edge narrower than the tolerance."""
        k = 0
        for _ in range(50):
            if not (S.alive[r1] and S.alive[r2]):
                break
            near = set()
            for r in (r1, r2):
                for v in S.tri(r):
                    near |= S.star(v)
            short = set()
            for r in near:
                t = S.tri(r)
                for u, v in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
                    if np.linalg.norm(P[u] - P[v]) <= tol:
                        short.add((min(u, v), max(u, v)))
            best = None
            for u, v in sorted(short, key=lambda e: np.linalg.norm(P[e[0]] - P[e[1]])):
                for m in (collapse(u, v, False), collapse(v, u, False), collapse(u, v, True)):
                    e = evaluate(m, False) if m is not None else None
                    if e is not None and (best is None or e[1] < best[0][1]):
                        best = (e, m)
                if best is not None:
                    break
            if best is None:
                break
            report['largest_change'] = max(report['largest_change'], best[0][1])
            apply(best[1])
            k += 1
        report['short'] += k
        return k

    touched = set()                              # points of the moves made: where folds may be left or made
    pending = sorted({(min(int(x), int(y)), max(int(x), int(y)))
                      for t1, t2 in [find(P, T)] for r1, r2 in zip(t1, t2)
                      for x, y in [sorted(set(S.tri(int(r1))) & set(S.tri(int(r2))))]})
    for _ in range(rounds):
        done, failed = False, set()
        for a, b in pending:
            rows = S.star(a) & S.star(b)
            if len(rows) != 2 or (a, b) not in S.folds_near((a,), None, None):
                continue
            r1, r2 = sorted(rows)
            best = None
            for m in moves(r1, r2, a, b):
                e = evaluate(m)
                if e is not None and (best is None or (e[0], -e[1]) > (best[0][0], -best[0][1])):
                    best = (e, m, 'swaps' if m[3] is None and not m[1] else 'collapses' if m[3] else 'moved')
            if best is None and tidy(r1, r2):
                done = True
                continue
            for rings in (1, 2):
                if best is None:
                    m = refill((r1, r2), rings)
                    e = evaluate(m) if m is not None else None
                    if e is not None:
                        best = (e, m, 'refills')
            if best is None:
                failed.add((a, b))                   # tried again once the surface round it has changed
                continue
            (_, g), m, kind = best
            report[kind] += 1
            report['largest_change'] = max(report['largest_change'], g)
            apply(m)
            done = True
        if not done:
            break
        pending = sorted(S.folds_near({v for v in touched if S.star(v)} | {v for e in failed for v in e if S.star(v)},
                                      None, None))
        touched = set()
    T = T[S.alive]
    report['after'] = len(find(P, T)[0])
    report['vanished'] = sorted(patches - set(int(r) for r in T[:, 3]))
    return P, T, report
