# SPDX-License-Identifier: GPL-3.0-or-later
"""Fill the narrow corner between two walls: the pre-processor's "Fill corner".

Where a wall leans over another one (the front of a blade over its hub), the flow runs out into a wedge too thin
for cells and layers. A ball of the radius asked for is rolled along the corner, touching both walls: what it
cannot reach becomes solid, and the new surface is the one the ball leaves behind, a hollow rounding that runs
out into both walls without an edge. Curved and coarsely triangulated walls are fine.

Only the stretches where the two walls stand closer than `angle` degrees to each other are filled. Past their ends
the radius goes down to nothing over three radii, so the filling fades out.

How:
1. rho(x) is the radius of the largest ball that touches the surface at x and fits before it meets another part of
   the ticked faces. The points where rho is the radius asked for, on both walls, give the path of the ball's centre
   and the angle between the walls along it.
2. The stretches narrower than `angle` are kept, and the path is made smooth. The filling's surface is the row of
   arcs the ball leaves, one across the path at every place.
3. Triangles near the filling are halved until they are small against the radius, and cut along the border, where the
   arcs run into the walls. Outside the border every new triangle is a piece of an old one (tidying the border moves
   a wall by 0.4 % of the radius at most).
4. The faces inside the border are laid on the arcs: each point gets a place along the path and one across it from
   the border round it, so that nothing folds; then the triangles are evened out.
The faces stay joined all the time, so a closed surface stays closed. It is refused, with nothing changed, where
another face stands in the way, the ball does not fit, or the result is not closed or folds over.
"""
from itertools import chain

import numpy as np
from scipy.sparse import coo_matrix, csr_matrix, diags
from scipy.sparse.csgraph import breadth_first_order, connected_components, minimum_spanning_tree
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree

import folds
from surface import Model, OpError
from solid_features import topology, unique_region, patch_name

TURN = np.radians(30.0)          # walls that turn by less than this towards each other are one smooth wall
CUTS = 4                         # edges per radius in and round the filling
SNAP = 0.06                      # a cut this near the end of an edge goes through the end
SKEW = 0.004                     # tidying the border may move a wall by this much of the radius


class _Tree(cKDTree):
    """cKDTree that looks up many points on all cores."""

    def query(self, x, k=1):
        return super().query(x, k=k, workers=-1 if len(x) > 5000 else 1)


def _unit(v):
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    return v / np.where(n > 0, n, 1)


def _normals(P, T):
    q = P[T]
    N = np.cross(q[:, 1] - q[:, 0], q[:, 2] - q[:, 0])
    return _unit(N), 0.5 * np.linalg.norm(N, axis=1)


def _corner_normals(P, T, n, area):
    """A normal for each corner of each triangle: the mean over the triangles round the point that lie within TURN
    of this one, so that a curved wall is smooth and an edge stays an edge."""
    k = len(T)
    q = P[T]
    a = np.stack([np.arccos(np.clip((_unit(q[:, (i+1) % 3] - q[:, i]) * _unit(q[:, (i+2) % 3] - q[:, i])).sum(1), -1, 1))
                  for i in range(3)], 1)
    a[area <= 0] = 0
    v = T.ravel()
    M = csr_matrix((np.ones(3*k), (np.repeat(np.arange(k), 3), v)), shape=(k, int(T.max()) + 1))
    rows = M.tocsc()
    order, ptr = rows.indices, rows.indptr                               # triangles round each point
    cnt = (ptr[1:] - ptr[:-1])[v]
    at = np.repeat(np.arange(3*k), cnt)
    start = np.repeat(ptr[v], cnt)
    inner = np.arange(len(at)) - np.repeat(np.cumsum(cnt) - cnt, cnt)
    other = order[start + inner]
    wt = np.zeros(len(at))
    hit = T[other] == v[at][:, None]
    wt = (a[other] * hit).sum(1)
    wt *= (n[at // 3] * n[other]).sum(1) > np.cos(TURN)
    out = np.stack([np.bincount(at, wt * n[other][:, c], 3*k) for c in range(3)], 1)
    out[np.linalg.norm(out, axis=1) == 0] = 0
    out = _unit(out).reshape(k, 3, 3)
    flat = np.linalg.norm(out, axis=2) == 0
    out[flat] = np.repeat(n[:, None, :], 3, 1)[flat]
    return out


def _edges(T):
    """Undirected edges of the triangles: (low, high) pairs, and for each triangle side its edge."""
    e = np.sort(T[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1)
    top = int(T.max()) + 1
    u, inv = np.unique(e[:, 0].astype(np.int64) * top + e[:, 1], return_inverse=True)
    return np.stack([u // top, u % top], 1), inv.reshape(-1, 3)


class _Mesh:
    """The triangles in and round the corner, refined and cut there. Triangles stay pieces of what they were."""

    def __init__(self, P, T, R, CN, ticked):
        self.P, self.T, self.R, self.CN, self.ticked = P, T, R, CN, ticked
        self.clear = np.zeros(len(T), bool)                              # no ball stops here: asked once

    def point_normals(self):
        return _unit(np.stack([np.bincount(self.T.ravel(), self.CN.reshape(-1, 3)[:, c], len(self.P))
                               for c in range(3)], 1))

    def split(self, cut, X, E, side):
        """Put the points X on the edges marked in `cut` (E, side: from _edges) and split every triangle there."""
        new = np.full(len(E), -1)
        new[cut] = len(self.P) + np.arange(int(cut.sum()))
        self.P = np.vstack([self.P, X])
        m = new[side]                                                   # the new point on each side, or -1
        code = (m >= 0) @ np.array([1, 2, 4])
        T, R, CN, tk = [self.T[code == 0]], [self.R[code == 0]], [self.CN[code == 0]], [self.ticked[code == 0]]
        t, c = self.T, self.CN
        # the normal at a new point, by where it lies on the side
        mid = np.zeros_like(c)
        for s in range(3):
            i, j = s, (s+1) % 3
            a, b = self.P[t[:, i]], self.P[t[:, j]]
            x = self.P[np.where(m[:, s] >= 0, m[:, s], t[:, i])]
            L = np.linalg.norm(b - a, axis=1)
            f = np.clip(np.linalg.norm(x - a, axis=1) / np.where(L > 0, L, 1), 0, 1)[:, None]
            mid[:, s] = _unit((1-f) * c[:, i] + f * c[:, j])

        def put(which, corners):
            ids = np.stack([t[which, k] if k < 3 else m[which, k-3] for k in corners], 1)
            nn = np.stack([c[which, k] if k < 3 else mid[which, k-3] for k in corners], 1)
            T.append(ids), CN.append(nn), R.append(self.R[which]), tk.append(self.ticked[which])

        for s in range(3):                                              # one side split
            w = np.flatnonzero(code == 1 << s)
            i, j, k = s, (s+1) % 3, (s+2) % 3
            put(w, (i, 3+s, k)), put(w, (3+s, j, k))
        for s in range(3):                                              # all but side s split
            w = np.flatnonzero(code == 7 - (1 << s))
            i, j, k = s, (s+1) % 3, (s+2) % 3                           # side s runs i-j; j-k and k-i are split
            put(w, (3+j, k, 3+k))
            d1 = np.linalg.norm(self.P[t[w, i]] - self.P[m[w, j]], axis=1)
            d2 = np.linalg.norm(self.P[t[w, j]] - self.P[m[w, k]], axis=1)
            put(w[d1 <= d2], (i, j, 3+j)), put(w[d1 <= d2], (i, 3+j, 3+k))
            put(w[d1 > d2], (i, j, 3+k)), put(w[d1 > d2], (j, 3+j, 3+k))
        w = np.flatnonzero(code == 7)
        put(w, (0, 3, 5)), put(w, (3, 1, 4)), put(w, (5, 4, 2)), put(w, (3, 4, 5))
        self.T, self.R, self.CN, self.ticked = np.vstack(T), np.concatenate(R), np.vstack(CN), np.concatenate(tk)
        whole = self.clear[code == 0]
        self.clear = np.r_[whole, np.zeros(len(self.T) - len(whole), bool)]
        return new


def _part(P, T, R, n, area, sel, points, reach):
    """The ticked triangles within `reach` of the points, those beside them, and which triangles these are."""
    q = P[T]
    size = np.linalg.norm(q - np.roll(q, -1, axis=1), axis=2).max(1)
    lo, hi = points.min(0) - reach, points.max(0) + reach
    box = np.flatnonzero(sel & (q.max(1) >= lo).all(1) & (q.min(1) <= hi).all(1))
    zone = np.zeros(len(T), bool)
    zone[box] = _Tree(points).query(q[box].mean(1))[0] - size[box] < reach
    touch = np.zeros(len(P), bool)
    touch[T[zone]] = True
    part = np.flatnonzero(touch[T].any(1))
    # (normals from all the triangles round each point, not only those in this part)
    ring = np.zeros(len(P), bool)
    ring[T[part]] = True
    more = np.flatnonzero(ring[T].any(1))
    where = np.full(len(T), -1)
    where[more] = np.arange(len(more))
    CN = _corner_normals(P, T[more], n[more], area[more])[where[part]]
    return _Mesh(P.copy(), T[part].copy(), R[part].copy(), CN, zone[part].copy()), part


def _along(M, E, side, x):
    """For the edges marked in x: the normals at both ends on the ticked face the edge belongs to."""
    t, s = np.nonzero(x[side] & M.ticked[:, None])
    face, corner = np.zeros(len(E), int), np.zeros(len(E), int)
    face[side[t, s]], corner[side[t, s]] = t, s
    face, corner = face[x], corner[x]
    first = M.T[face, corner] == E[x, 0]
    a, b = M.CN[face, corner], M.CN[face, (corner + 1) % 3]
    return np.where(first[:, None], a, b), np.where(first[:, None], b, a)


class _Walls:
    """The ticked faces as they were, for finding the largest ball at a point."""

    def __init__(self, P, F, n, seeds, reach, size):
        """Only the parts within `reach` of the seeds, in pieces of `size` at most."""
        near = _Tree(seeds)
        q, own = P[F], np.arange(len(F))
        pieces, parent = [], []
        while len(q):
            L = np.linalg.norm(q - np.roll(q, -1, axis=1), axis=2).max(1)
            d = near.query(q.mean(1))[0]
            use = d - L < reach
            q, own, L = q[use], own[use], L[use]
            small = L <= size
            pieces.append(q[small]), parent.append(own[small])
            q, own = q[~small], own[~small]
            # halve the longest side
            k = np.linalg.norm(q - np.roll(q, -1, axis=1), axis=2).argmax(1)[:, None] + np.arange(3)
            q = np.take_along_axis(q, (k % 3)[..., None], 1)
            m = (q[:, 0] + q[:, 1]) / 2
            q = np.concatenate([np.stack([q[:, 0], m, q[:, 2]], 1), np.stack([m, q[:, 1], q[:, 2]], 1)])
            own = np.tile(own, 2)
        q, own = np.concatenate(pieces), np.concatenate(parent)
        self.size = float(np.linalg.norm(q - q.mean(1)[:, None], axis=2).max()) if len(q) else 0
        self.tree, self.parent = _Tree(q.mean(1)), own
        self.A, self.B, self.C, self.n = P[F[:, 0]], P[F[:, 1]], P[F[:, 2]], n
        # points along the edges that stick out, for a ball that rests on an edge or a point
        G = F[np.unique(own)]
        e, turn, hollow, _ = _seeds(P, G, n[np.unique(own)])
        E, side = _edges(G)
        free = E[np.bincount(side.ravel(), minlength=len(E)) == 1]       # (and the ends of the ticked faces)
        e = np.vstack([e[~hollow & (turn > 1e-3)], free])
        L = np.linalg.norm(P[e[:, 0]] - P[e[:, 1]], axis=1)
        k = np.clip(np.ceil(L / (size / 5)), 1, 4000).astype(int)
        at = np.repeat(np.arange(len(e)), k + 1)
        g = (np.arange(len(at)) - np.repeat(np.cumsum(k + 1) - (k + 1), k + 1)) / k[at]
        Y = P[e[at, 0]] + g[:, None] * (P[e[at, 1]] - P[e[at, 0]])
        self.Y = Y[near.query(Y)[0] < reach] if len(Y) else np.full((1, 3), 1e300)
        if not len(self.Y):
            self.Y = np.full((1, 3), 1e300)
        self.ytree = _Tree(self.Y)

    @staticmethod
    def _pairs(tree, c, r):
        lists = tree.query_ball_point(c, r, workers=-1)
        cnt = np.fromiter((len(x) for x in lists), int, len(lists))
        at = np.repeat(np.arange(len(lists)), cnt)
        return at, np.fromiter(chain.from_iterable(lists), int, int(cnt.sum()))

    def ball(self, X, N, big, chunk=4000):
        """The largest ball at each point (at most `big`), the angle its two contacts turn by, and the other contact."""
        rho, turn, rest = np.full(len(X), big), np.zeros(len(X)), np.full((len(X), 3), np.nan)
        for s in range(0, len(X), chunk):
            x, n = X[s:s+chunk], N[s:s+chunk]
            c = x + big * n
            best, where = np.full(len(x), big), np.zeros((len(x), 3))
            for kind in (0, 1):
                if kind == 0:                                            # it rests on the inside of a face
                    at, k = self._pairs(self.tree, c, big + self.size)
                    k = self.parent[k]
                    key = np.unique(at.astype(np.int64) * len(self.A) + k)
                    at, k = key // len(self.A), key % len(self.A)
                    nk = self.n[k]
                    h = ((x[at] - self.A[k]) * nk).sum(1)
                    den = 1 - (n[at] * nk).sum(1)
                    ok = (h >= 0) & (den > 1e-6)
                    at, k, nk = at[ok], k[ok], nk[ok]
                    r = h[ok] / den[ok]
                    y = x[at] + r[:, None] * (n[at] - nk)
                    a, b, d = self.A[k], self.B[k], self.C[k]
                    inside, gap = np.ones(len(k), bool), 2e-3 * big      # (no slit between two faces)
                    for p, q in ((a, b), (b, d), (d, a)):
                        inside &= (np.cross(q - p, y - p) * nk).sum(1) >= -gap * np.linalg.norm(q - p, axis=1)
                    at, r, y = at[inside], r[inside], y[inside]
                else:
                    at, k = self._pairs(self.ytree, c, big)
                    y = self.Y[k]
                    up = ((y - x[at]) * n[at]).sum(1)
                    d2 = ((y - x[at])**2).sum(1)
                    ok = up > 0
                    at, y, r = at[ok], y[ok], d2[ok] / (2 * up[ok])
                d = np.linalg.norm(y - x[at], axis=1)
                ok = (d > 2 * r * np.sin(TURN / 2)) & (d > 1e-5 * big)
                at, y, r = at[ok], y[ok], r[ok]
                o = np.lexsort((r, at))
                at, y, r = at[o], y[o], r[o]
                first = np.r_[True, at[1:] != at[:-1]] if len(at) else np.zeros(0, bool)
                at, y, r = at[first], y[first], r[first]
                m = r < best[at]
                best[at[m]], where[at[m]] = r[m], y[m]
            rho[s:s+chunk] = best
            hit = best < big
            rest[s:s+chunk][hit] = where[hit]
            d = np.linalg.norm(where - x, axis=1)
            turn[s:s+chunk][hit] = 2 * np.arcsin(np.clip(d[hit] / (2 * np.maximum(best[hit], 1e-300)), 0, 1))
        return rho, turn, rest


def _fit(s, V, at, width, L):
    """The values V known at the lengths s, smoothed, at the lengths `at`: straight-line fits to those near each.
    L: the round length of a path that closes. Where nothing is near: between the nearest known ones."""
    if L:
        k = np.arange(-1, 2) * L
        s, V = (s % L + k[:, None]).ravel(), np.vstack([V]*3)
    o = np.argsort(s)
    s, V = s[o], V[o]
    out, known = np.zeros((len(at), V.shape[1])), np.zeros(len(at), bool)
    lo, hi = np.searchsorted(s, at - 2*width), np.searchsorted(s, at + 2*width)
    for m in np.flatnonzero(hi > lo):
        e, v = s[lo[m]:hi[m]] - at[m], V[lo[m]:hi[m]]
        w = np.exp(-2 * (e / width)**2) + 1e-9
        w /= w.sum()
        me, mv = w @ e, w @ v
        var = w @ (e - me)**2
        out[m] = mv - me * ((w * (e - me)) @ v) / var if var > 1e-2 * width**2 else mv
        known[m] = True
    if not known.all():
        for c in range(V.shape[1]):
            out[~known, c] = np.interp(at[~known], at[known], out[known, c], period=L or None)
    return out


class _Path:
    """The path of the ball's centre along the corner, from the places where the ball touches a wall. Both walls give
    a row of centres C; each is moved onto the line fitted to those round it, which takes out the unevenness of the
    triangles, and they are put in order. For each piece of the path: evenly spaced lengths `at`, the points there, how
    far the walls are open there, and its round length if it closes."""

    def __init__(self, C, opening, width):
        self.width = width
        n = len(C)
        near = _Tree(C)
        i, j = near.query_pairs(3 * width, output_type='ndarray').T
        at, k = np.r_[i, j, np.arange(n)], np.r_[j, i, np.arange(n)]
        c = C.copy()
        for _ in range(3):
            w = np.exp(-((c[at] - C[k])**2).sum(1) / (2 * width**2)) + 1e-300
            total = np.bincount(at, w, n)
            mean = lambda v: np.bincount(at, w * v, n) / total
            mu = np.stack([mean(C[k, i]) for i in range(3)], 1)
            d = C[k] - mu[at]
            cov = np.stack([mean(d[:, i] * d[:, j]) for i in range(3) for j in range(3)], 1).reshape(-1, 3, 3)
            t = np.linalg.eigh(cov)[1][:, :, 2]
            c = mu + ((C - mu) * t).sum(1)[:, None] * t
        # in order: from each centre to the next one along a tree of short steps
        i, j = _Tree(c).query_pairs(2 * width, output_type='ndarray').T
        d = np.linalg.norm(c[i] - c[j], axis=1) / width
        G = coo_matrix((d + 1.01 - np.abs((t[i] * t[j]).sum(1)), (i, j)), shape=(n, n)).tocsr()
        pieces, piece = connected_components(G, directed=False)
        tree = minimum_spanning_tree(G)
        s, step = np.zeros(n), 0.25 * width
        self.at, self.round, P, Q, self.open = [], [], [], [], []
        for p in range(pieces):
            ids = np.flatnonzero(piece == p)
            order, before = breadth_first_order(tree, ids[0], directed=False)
            for q in order[1:]:
                b = before[q]
                if t[q] @ t[b] < 0:
                    t[q] *= -1
                s[q] = s[b] + (c[q] - c[b]) @ (t[q] + t[b]) / 2
            m = piece[i] == p
            jump = np.abs(s[j[m]] - s[i[m]] - ((c[j[m]] - c[i[m]]) * t[i[m]]).sum(1))
            far = jump > 6 * width
            L = float(np.median(jump[far])) if far.any() else 0.0
            at = np.arange(max(int(L / step), 8)) * L / max(int(L / step), 8) if L else \
                np.arange(s[ids].min(), s[ids].max() + step, step)
            V = _fit(s[ids], np.column_stack([c[ids], opening[ids]]), at, width, L)
            off = np.linalg.norm(np.stack([np.interp(s[ids] % L if L else s[ids], at, V[:, m], period=L or None)
                                           for m in range(3)], 1) - c[ids], axis=1)
            if len(ids) > 20 and np.mean(off > width) > 0.05:
                raise OpError('the corner splits up into branches; nothing was changed. Tick two walls at a time')
            self.at.append(at), self.round.append(L), P.append(V[:, :3]), self.open.append(V[:, 3])
        self.C = np.vstack(P)
        self.piece = np.repeat(np.arange(pieces), [len(x) for x in P])
        self.s = np.concatenate(self.at)
        self.t = np.zeros_like(self.C)
        for p, x in enumerate(P):
            m = self.piece == p
            d = np.roll(x, -1, 0) - np.roll(x, 1, 0) if self.round[p] else np.gradient(x, axis=0) if len(x) > 1 \
                else t[np.flatnonzero(piece == p)][:1]
            self.t[m] = _unit(d)
        self.tree = _Tree(self.C)
        self.trees = [(np.flatnonzero(self.piece == p), _Tree(P[p])) for p in range(pieces)]

    def along(self, X, p):
        """The length along piece p of the path beside each point."""
        ids, tree = self.trees[p]
        n = min(8, len(ids))
        i = ids[tree.query(X, k=n)[1].reshape(len(X), n)]
        a = ((X[:, None] - self.C[i]) * self.t[i]).sum(2)
        limit = 0.5 * self.width
        w = 1 / ((a / limit)**2 + 0.05)**2
        s = self.s[i] + np.clip(a, -limit, limit)
        L = self.round[p]
        if L:
            s = s[:, :1] + (s - s[:, :1] + L/2) % L - L/2                # (next to the first, not a round further)
        return (w * s).sum(1) / w.sum(1)

    def value(self, s, p, v):
        """What is known as v at the lengths `at` of piece p, at the lengths s."""
        L = self.round[p] or None
        if v.ndim == 1:
            return np.interp(s, self.at[p], v, period=L)
        return np.stack([np.interp(s, self.at[p], v[:, m], period=L) for m in range(v.shape[1])], 1)


class _Rounding:
    """The filling's surface: in each slice across the path an arc that touches both walls. From the places X where a
    ball of the radius wanted there (`radius`, for each piece of the path) touches one wall, its centres C, and
    where it rests on the other, Y."""

    def __init__(self, path, radius, r0, X, C, Y, own):
        self.path, self.least = path, 0.05 * r0
        self.part, centres = [], []
        for p, r in enumerate(radius):
            k, inside = own == p, r > self.least
            if k.sum() < 6 or not inside.any():
                self.part.append(None)
                continue
            s, at, L = path.along(X[k], p), path.at[p], path.round[p]
            t = _unit(path.value(s, p, path.t[path.piece == p]))
            flat = lambda v: v - (v * t).sum(1)[:, None] * t
            c = C[k] - ((C[k] - path.value(s, p, path.C[path.piece == p])) * t).sum(1)[:, None] * t
            a, b = _unit(flat(X[k] - C[k])), _unit(flat(Y[k] - C[k]))
            V = _fit(s, np.column_stack([c, _unit(a + b), np.arccos(np.clip((a * b).sum(1), -1, 1)) / 2]),
                     at, path.width, L)
            # how far along the path to the end of the filling: below zero in it
            span = lambda x: np.abs((at[:, None] - at[x] + (L or 0)/2) % L - L/2 if L else at[:, None] - at[x]).min(1) \
                if x.any() else np.full(len(at), np.inf)
            end = np.where(inside, -span(~inside), span(inside))
            self.part.append(np.column_stack([V, np.maximum(r, 1e-3 * r0), np.maximum(end, -1e3 * r0)]))
            centres.append(np.column_stack([V[:, :3], r])[inside])
        if not centres:
            raise OpError('the narrow part of the corner is too short for this radius; nothing was changed')
        self.C, self.r = np.vstack(centres)[:, :3], np.vstack(centres)[:, 3]
        self.tree = _Tree(self.C)

    def frame(self, s, p):
        """At the lengths s of piece p: the arc's centre, its middle direction (into the corner), the one across, its
        radius and half its angle, how far to the end of the filling, and the direction of the path."""
        v = self.path.value(s, p, self.part[p])
        t = _unit(self.path.value(s, p, self.path.t[self.path.piece == p]))
        u = _unit(v[:, 3:6] - (v[:, 3:6] * t).sum(1)[:, None] * t)
        return v[:, :3], u, np.cross(t, u), v[:, 7], v[:, 6], v[:, 8], t

    def beyond(self, X, N):
        """How far each point lies outside the filling, along the arc or the path (negative inside), the radius there,
        whether the wall looks at the ball, and the length along the path."""
        own = self.path.piece[self.path.tree.query(X)[1]]
        f, r, up, s = np.full(len(X), np.inf), np.zeros(len(X)), np.zeros(len(X), bool), np.zeros(len(X))
        for p in np.unique(own):
            if self.part[p] is None:
                continue
            k = own == p
            s[k] = self.path.along(X[k], p)
            c, u, w, r[k], half, end, _ = self.frame(s[k], p)
            d = X[k] - c
            f[k] = np.maximum(r[k] * (np.abs(np.arctan2((d * w).sum(1), (d * u).sum(1))) - half), end)
            up[k] = (d * N[k]).sum(1) < 0
        return f, r, up, s

    def surface(self, X, p):
        """The points of the arcs beside X, and the normals of the surface there."""
        c, u, w, r, half, _, t = self.frame(self.path.along(X, p), p)
        d = X - c
        a = (d * t).sum(1)[:, None] * t
        d = _unit(d - a)
        return c + a + r[:, None] * d, -d


def _seeds(P, F, n):
    """Points on the edges where the surface is hollow, how sharply, and the edges whose two faces turn towards each
    other by more than TURN."""
    E, side = _edges(F)
    order = np.argsort(side.ravel(), kind='stable')
    cnt = np.bincount(side.ravel(), minlength=len(E))
    two = cnt == 2
    first = np.cumsum(cnt) - cnt
    a, b = order[first[two]] // 3, order[first[two] + 1] // 3
    e = E[two]
    mid = P[F[b]].mean(1) - P[e[:, 0]]
    turn = np.arccos(np.clip((n[a] * n[b]).sum(1), -1, 1))
    hollow = (mid * n[a]).sum(1) > 0
    L = np.linalg.norm(P[e[:, 0]] - P[e[:, 1]], axis=1)
    A = 0.5 * np.linalg.norm(np.cross(P[F[:, 1]] - P[F[:, 0]], P[F[:, 2]] - P[F[:, 0]]), axis=1)
    wide = (A[a] + A[b]) / np.where(L > 0, L, 1)                         # mean height of the two faces
    return e, turn, hollow, wide


def _narrow_seeds(P, F, n, seeds, r0, angle):
    """Only the seeds near places where the walls may stand closer than the angle, by a look at a few points: the
    rest of a long corner need not be searched. All of them, if there is no such place."""
    walls = _Walls(P, F, n, seeds, 6 * r0, r0)
    X, N = walls.tree.data, n[walls.parent]
    d = _Tree(seeds).query(X)[0]
    k = np.flatnonzero((d > 0.4 * r0) & (d < 3 * r0))
    k = k[np.unique(np.floor(X[k] / (0.4 * r0)).astype(np.int64), axis=0, return_index=True)[1]]
    rho, turn, _ = walls.ball(X[k], N[k], 1.25 * r0)
    k = k[(rho < 1.25 * r0) & (180 - np.degrees(turn) < angle + 10)]
    if not len(k):
        return seeds
    way = max(3.0, 1.5 / np.sin(np.radians(angle) / 2)) + 3
    return seeds[_Tree(X[k]).query(seeds)[0] < way * r0]


def _rough(P, T, R, n, area, sel, F, seeds, sharp, reach, r0, h):
    """The radius of the largest ball at the points of the ticked faces round the corner, with triangles fine enough
    to show where it gets as large as r0."""
    big = 1.25 * r0
    near_seed = _Tree(seeds)
    creased = np.unique(sharp)
    walls = _Walls(P, T[F], n[F], seeds, reach + 3 * r0, r0)
    M, _ = _part(P, T, R, n, area, sel, seeds, reach)
    rho = np.full(len(P), np.nan)
    crease = np.zeros(len(P), bool)
    crease[creased] = True
    sharp = {(int(a), int(b)) for a, b in np.sort(sharp, 1)}

    # the radius of the largest ball, on triangles fine enough to show where it reaches r0
    for turn_ in range(81):
        v = np.unique(M.T[M.ticked])
        v = v[np.isnan(rho[v])]
        if len(v):
            rho[v] = walls.ball(M.P[v], M.point_normals()[v], big)[0]
        rho[crease] = 0.0
        E, side = _edges(M.T)
        L = np.linalg.norm(M.P[E[:, 0]] - M.P[E[:, 1]], axis=1)
        t = np.flatnonzero(M.ticked)
        Lt = L[side[t]].max(1)
        k = (Lt > 1.5 * h) & ~M.clear[t]
        t, Lt = t[k], Lt[k]
        if not len(t) or turn_ == 80:
            break
        # split only where the border of the filling can run: by the ball at the corners and in the middle
        low = np.nan_to_num(rho[M.T[t]], nan=big).min(1)
        ask = low >= big * 0.999
        if ask.any():
            mid = M.P[M.T[t[ask]]].mean(1)
            close = near_seed.query(mid)[0] - Lt[ask] < reach
            r = np.full(len(mid), big)
            wide_ = close & (Lt[ask] > 2 * r0)                           # (may hold a part between middle and corners)
            r[wide_] = 0
            close &= ~wide_
            r[close] = walls.ball(mid[close], _unit(M.CN[t[ask]].sum(1))[close], big)[0]
            low[ask] = r
        M.clear[t[low >= 1.2 * r0]] = True
        t = t[low < 1.2 * r0]
        if not len(t):
            break
        cut = np.zeros(len(E), bool)
        cut[side[t, L[side[t]].argmax(1)]] = True                        # (the longest side only)
        both = crease[E[:, 0]] & crease[E[:, 1]]
        new = M.split(cut, M.P[E[cut]].mean(1), E, side)
        crease, rho = np.r_[crease, np.zeros(int(cut.sum()), bool)], np.r_[rho, np.full(int(cut.sum()), np.nan)]
        for k in np.flatnonzero(cut & both):                             # a point put on a hollow edge is on that edge
            a, b = int(E[k, 0]), int(E[k, 1])
            if (a, b) in sharp:
                x = int(new[k])
                crease[x] = True
                sharp.update(((a, x), (b, x)))
    rho = np.where(np.isnan(rho), big, rho)
    return walls, M, rho


def fill_corner(model, patches, radius, angle=80.0, name=None):
    """See the top of this file. patches: the walls on both sides (one corner or many); radius: of the ball, in model
    units; angle: only where the walls stand closer than this (degrees); name: the patch of the new faces (None: each
    side keeps the patch of its wall). Returns the line for the history."""
    try:
        return _fill(model, patches, radius, angle, name)
    except OpError as e:
        if any(w in str(e) for w in ('branches', 'folds over', 'too short')):
            sel, _ = model._selection(patches, 'the walls')
            n = folds.count(model.P, model.T[sel])
            if n:
                raise OpError('%s. The ticked faces have %d folded triangles of their own, which may be the cause' % (e, n))
        raise


def _fill(model, patches, radius, angle, name):
    """Fill the narrow corner between the ticked walls with the rounding a ball of `radius` leaves."""
    r0 = float(radius)
    if not (np.isfinite(r0) and r0 > 0):
        raise OpError('give the radius of the rounding, larger than zero')
    angle = 80.0 if angle is None else float(angle)
    if not 10 <= angle <= 150:
        raise OpError('give an angle between the walls from 10 to 150 degrees')
    topology(model)
    for patch in patches or []:
        unique_region(model, patch)
    sel, names = model._selection(patches, 'the walls of the corner')
    P, T, R = model.P, model.T, model.R
    n, area = _normals(P, T)
    F = np.flatnonzero(sel & (area > 0))
    e, turn, hollow, wide = _seeds(P, T[F], n[F])
    h = r0 / CUTS
    s = hollow & ((turn > TURN) | (turn > np.radians(2)) & (wide < r0 * turn))
    none = OpError('there is no hollow corner between the ticked faces that a ball of this radius does not fit into. '
                   'Tick the walls on both sides of the corner. (If the flow is inside this surface, flip its '
                   'patches first: the faces have to look at the flow)')
    if not s.any():
        raise none
    seeds = []
    for a, b in P[e[s]]:
        k = int(min(max(np.ceil(np.linalg.norm(b - a) / h), 1), 20000))
        seeds.append(a + np.arange(k + 1)[:, None] / k * (b - a))
    seeds = np.vstack(seeds)
    big = 1.25 * r0
    near_seed = _Tree(seeds)
    seeds = _narrow_seeds(P, T[F], n[F], seeds, r0, angle)
    for reach in (6.5 * r0, 14 * r0, 30 * r0, 60 * r0):                           # (the narrower, the further out the ball rests)
        walls, M, rho = _rough(P, T, R, n, area, sel, F, seeds, e[hollow & (turn > TURN)], reach, r0, h)
        v = np.flatnonzero(rho < r0)
        if not len(v) or np.mean(near_seed.query(M.P[v])[0] > 0.85 * reach) < 0.02:
            break
    else:
        raise OpError('the walls run too close to each other for a ball of this radius: it would rest more than %.3g '
                      'away from where they meet. Take a smaller radius' % (0.85 * reach))
    vn = M.point_normals()

    # where a ball of the full radius touches both walls, and how far the walls are open there
    E, side = _edges(M.T)
    used = np.zeros(len(E), bool)
    used[side[M.ticked]] = True

    def touching(r):
        """The places on the edges where the largest ball has the radius r: the edges, the points, the ball's centres
        and radii there, where it rests on the other wall, and how far the two contacts turn."""
        f = np.where(r > 0, rho - r, big)
        x = used & (f[E[:, 0]] * f[E[:, 1]] < 0)
        a, b = E[x, 0], E[x, 1]
        # (r is known only where the full ball does not fit: beyond, the value at the near end)
        r1, r2 = np.where(r[a] == 0, r[b], r[a]), np.where(r[b] == 0, r[a], r[b])
        n0, n1 = _along(M, E, side, x)
        f0, f1 = rho[a] - r1, rho[b] - r2
        lo, hi, g = np.zeros(len(f0)), np.ones(len(f0)), np.full(len(f0), 0.5)
        X, Y, C, rg, turn_ = np.zeros((len(a), 3)), np.zeros((len(a), 3)), np.zeros((len(a), 3)), r1.copy(), r1.copy()
        todo = np.arange(len(a))
        for step in range(8):                                            # (rho is not quite straight along an edge)
            d = f0 - f1
            g[todo] = (lo + (hi - lo) * np.where(d != 0, f0 / np.where(d != 0, d, 1), 0.5))[todo]
            G = g[todo][:, None]
            N = _unit((1-G) * n0[todo] + G * n1[todo])
            X[todo], rg[todo] = (1-G) * M.P[a[todo]] + G * M.P[b[todo]], ((1-g) * r1 + g * r2)[todo]
            rho_, turn_[todo], Y[todo] = walls.ball(X[todo], N, big)
            C[todo] = X[todo] + rg[todo][:, None] * N
            e = np.zeros(len(a))
            e[todo] = rho_ - rg[todo]
            left = np.zeros(len(a), bool)
            left[todo] = e[todo] * f0[todo] > 0
            right = np.zeros(len(a), bool)
            right[todo] = ~left[todo]
            # (the end that stays counts half the next time, so that both ends move)
            lo, f0, f1 = np.where(left, g, lo), np.where(left, e, f0), np.where(left, f1 / 2, f1)
            hi, f1, f0 = np.where(right, g, hi), np.where(right, e, f1), np.where(right, f0 / 2, f0)
            off = np.abs(e[todo])
            jumps = off > (0.15 * r0 if step in (3, 4, 5, 6) else 0.02 * r0 if step == 7 else np.inf)
            Y[todo[jumps]] = np.nan                                      # (its radius jumps here: no contact)
            todo = todo[(off > 0.002 * r0) & ~jumps]
            if not len(todo):
                break
        return x, X, C, rg, Y, turn_

    def rows(x, C):
        """The rows the places on the edges form: neighbours share a triangle. The row of each, and its length."""
        node = np.full(len(E), -1)
        node[x] = np.arange(len(C))
        k = node[side[M.ticked]]
        pair = np.sort(k, 1)[(k >= 0).sum(1) == 2][:, 1:]
        n, own = connected_components(coo_matrix((np.ones(len(pair)), (pair[:, 0], pair[:, 1])), shape=(len(C),)*2),
                                      directed=False)
        lo, hi = np.full((n, 3), np.inf), np.full((n, 3), -np.inf)
        np.minimum.at(lo, own, C), np.maximum.at(hi, own, C)
        return own, np.linalg.norm(hi - lo, axis=1)

    x, X, C, rg, Y, turned = touching(np.where(rho < r0, r0, 0))
    if not len(X):
        raise none
    # rows long and deep enough to be more than the unevenness of the triangles
    own, long = rows(x, C)
    v = np.unique(M.T[M.ticked])
    v = v[rho[v] < r0]
    d, i = _Tree(C).query(M.P[v])
    deep = np.zeros(len(long))
    np.maximum.at(deep, own[i], d - r0)
    ok = ~np.isnan(Y[:, 0]) & (deep[own] > 0.1 * r0) & (long[own] > 0.5 * r0)
    if not ok.any():
        raise none
    opening = 180 - np.degrees(turned)
    narrow = ok & (opening < angle)
    if not narrow.any():
        raise OpError('the walls are nowhere closer than %.0f degrees to each other: the narrowest place found is '
                      '%.0f degrees. Raise the angle, or take a larger radius' % (angle, opening[ok].min()))
    ok &= _Tree(C[narrow]).query(C)[0] < 8 * r0
    if ok.sum() > 6000:                                                  # (plenty)
        ok[np.flatnonzero(ok)[np.arange(int(ok.sum())) % int(np.ceil(ok.sum() / 6000)) > 0]] = False
    path = _Path(C[ok], opening[ok], 0.35 * r0)

    # the filling fades out before it reaches a face that is not ticked: the points on their edges that a ball of r0
    # does not reach
    ET, st = _edges(T)
    face, other = np.full(len(ET), -1), np.zeros(len(ET), bool)
    face[st[F].ravel()] = np.repeat(F, 3)
    other[st[~sel]] = True
    k = np.flatnonzero((face >= 0) & other)
    a, b = P[ET[k, 0]], P[ET[k, 1]]
    lo, hi = C[ok].min(0) - 5 * r0, C[ok].max(0) + 5 * r0
    m = (np.minimum(a, b) <= hi).all(1) & (np.maximum(a, b) >= lo).all(1)
    fence = None
    if m.any():
        a, b, k = a[m], b[m], k[m]
        m = np.clip(np.ceil(np.linalg.norm(b - a, axis=1) / h), 1, 2000).astype(int)
        q = np.repeat(np.arange(len(a)), m + 1)
        g = (np.arange(len(q)) - np.repeat(np.cumsum(m + 1) - (m + 1), m + 1)) / m[q]
        x = a[q] + g[:, None] * (b - a)[q]
        close = path.tree.query(x)[0] < reach
        x, q = x[close], q[close]
        x = x[walls.ball(x, n[face[k[q]]], big)[0] < 1.05 * r0]
        fence = _Tree(x) if len(x) else None

    # the radius along the path: r0 where the walls are narrow, going down to nothing past the ends (over a longer
    # way where they are very narrow: there the filling is deep)
    radius, places = [], 0
    for at, V, open_, L in zip(path.at, [path.C[ids] for ids, _ in path.trees], path.open, path.round):
        tight = open_ < angle
        step = at[1] - at[0] if len(at) > 1 else 0
        turns = np.r_[0, np.flatnonzero(np.diff(tight.astype(int))) + 1, len(at)]
        for a, b in zip(turns[:-1], turns[1:]):
            if tight[a] and (b - a) * step < 0.5 * r0 and not (L and (a == 0 or b == len(at))):
                tight[a:b] = False
        places += int(tight.any())
        way = np.maximum(3.0, 1.5 / np.sin(np.radians(np.clip(open_, 5, 180)) / 2)) * r0
        s_ = at[tight] if not L else np.r_[at[tight] - L, at[tight], at[tight] + L]
        u = np.clip(1 - np.abs(at[:, None] - s_).min(1) / way, 0, 1) if len(s_) else np.zeros(len(at))
        u = u * u * (3 - 2*u)
        if fence is not None:
            q = np.clip((fence.query(V)[0] - r0) / way, 0, 1)
            u = u * q * q * (3 - 2*q)
        radius.append(r0 * u)
    if not places:
        raise OpError('the walls are closer than %.0f degrees in single points only; raise the angle' % angle)
    if max(x.max() for x in radius) < 0.5 * r0:
        raise OpError('the narrow part of the corner is too short for this radius; nothing was changed')

    # where a ball of that radius rests on the walls
    r = np.zeros(len(M.P))
    v = v[path.tree.query(M.P[v])[0] < reach]
    own = path.piece[path.tree.query(M.P[v])[1]]
    for p in np.unique(own):
        k = own == p
        r[v[k]] = path.value(path.along(M.P[v[k]], p), p, radius[p])
    x, X, C, rg, Y, _ = touching(r)
    if not len(X):
        raise OpError('the narrow part of the corner is too short for this radius; nothing was changed')
    own, long = rows(x, C)
    ok = ~np.isnan(Y[:, 0]) & (rg > 0.05 * r0) & (long[own] > 0.5 * r0)
    path = _Rounding(path, radius, r0, X[ok], C[ok], Y[ok], path.piece[path.tree.query(X[ok])[1]])

    _nothing_between(model, sel, path, r0)

    # now on the surface as it was: fine triangles where the filling goes, and its border cut into them
    M, part = _part(P, T, R, n, area, sel, path.C, reach)

    def outside():
        """How far each point lies outside the filling, the radius there, the points that look away from the ball
        (the far side of a thin wall), and the length along the path."""
        v = np.unique(M.T[M.ticked])
        v = v[path.tree.query(M.P[v])[0] < reach]
        f, r, away, s = np.full(len(M.P), big), np.zeros(len(M.P)), np.zeros(len(M.P), bool), np.zeros(len(M.P))
        f[v], r[v], up, s[v] = path.beyond(M.P[v], M.point_normals()[v])
        away[v] = ~up
        return f, r, away, s

    for _ in range(60):
        f, r, away, s = outside()
        E, side = _edges(M.T)
        L = np.linalg.norm(M.P[E[:, 0]] - M.P[E[:, 1]], axis=1)
        # (what is deep in the corner ends up close together on the rounding: its length there counts)
        k = (f[E] < 0.5 * h).all(1)
        L[k] = np.minimum(L[k], np.hypot(f[E[k, 0]] - f[E[k, 1]], s[E[k, 0]] - s[E[k, 1]]))
        t = np.flatnonzero(M.ticked)
        Lt = L[side[t]].max(1)
        t, Lt = t[Lt > h], Lt[Lt > h]
        mid = M.P[M.T[t]].mean(1)
        close = path.tree.query(mid)[0] < reach + Lt
        t, Lt, mid = t[close], Lt[close], mid[close]
        if not len(t):
            break
        fm, _, up, _ = path.beyond(mid, _unit(M.CN[t].sum(1)))
        fm[~up] = big
        t = t[np.minimum(fm, np.where(away, big, f)[M.T[t]].min(1)) < 0.7 * Lt]
        if not len(t):
            break
        cut = np.zeros(len(E), bool)
        cut[side[t, L[side[t]].argmax(1)]] = True                        # (the longest side only)
        M.split(cut, M.P[E[cut]].mean(1), E, side)
    else:
        f, r, away, s = outside()
        E, side = _edges(M.T)
    # (something else may stand in the way. Points on an edge have no one normal: they go with the points round them)
    vn = M.point_normals()
    edge = np.zeros(len(M.P), bool)
    edge[M.T[(M.CN * vn[M.T]).sum(2) < np.cos(TURN / 2)]] = True
    size = np.bincount(M.T.ravel(), np.repeat(_normals(M.P, M.T)[1] * M.ticked, 3), len(M.P))

    def patches_of(x):
        two = E[x[E].all(1)]
        return connected_components(coo_matrix((np.ones(len(two)), (two[:, 0], two[:, 1])), shape=(len(M.P),)*2),
                                    directed=False)[1]

    # single points may be wrong where the triangles are uneven: what most of a connected part says holds for all of it
    lab = patches_of(f < 0)
    v = np.flatnonzero((f < 0) & ~edge)
    v = v[np.argsort(lab[v], kind='stable')]
    count = np.bincount(lab[v], minlength=lab.max() + 1)
    nth = np.arange(len(v)) - np.repeat((np.cumsum(count) - count)[count > 0], count[count > 0])
    v = v[nth % np.maximum(count[lab[v]] // 500, 1) == 0]                # (some hundred points of each will do)
    known = np.zeros(len(M.P))
    known[v] = size[v]
    v = v[~away[v]]
    away[v[walls.ball(M.P[v], vn[v], big)[0] > 1.2 * r[v] + 0.02 * r0]] = True
    f[(np.bincount(lab, known * away) > 0.5 * np.bincount(lab, known))[lab] & (f < 0)] = 0.05 * r0
    lab = patches_of(f >= 0)                                             # and a speck inside the filling is part of it
    f[(np.bincount(lab, size) < r0**2)[lab] & (f >= 0) & (r > 0)] = -0.05 * r0
    used = np.zeros(len(E), bool)
    used[side[M.ticked]] = True
    for _ in range(3):
        a, b = f[E[used, 0]], f[E[used, 1]]
        x = a * b < 0
        g = a[x] / (a[x] - b[x])
        ends = np.r_[E[used][x][g < SNAP, 0], E[used][x][g > 1 - SNAP, 1]]
        if not len(ends):
            break
        f[ends] = 0
    x = used & (f[E[:, 0]] * f[E[:, 1]] < 0)
    g = f[E[x, 0]] / (f[E[x, 0]] - f[E[x, 1]])
    M.split(x, (1 - g[:, None]) * M.P[E[x, 0]] + g[:, None] * M.P[E[x, 1]], E, side)
    f, r = np.r_[f, np.zeros(int(x.sum()))], np.r_[r, np.zeros(int(x.sum()))]
    _tidy_border(M, f, 0.4 * h, SKEW * r0)
    ft = f[M.T]
    inside = M.ticked & (ft <= 0).all(1) & (ft < 0).any(1)

    # each connected piece of it is one filling
    E, side = _edges(M.T)
    order = np.argsort(side[inside].ravel(), kind='stable')
    lab, own = side[inside].ravel()[order], np.repeat(np.arange(int(inside.sum())), 3)[order]
    same = np.flatnonzero(lab[1:] == lab[:-1])
    count, comp = connected_components(coo_matrix((np.ones(len(same)), (own[same], own[same + 1])),
                                                  shape=(int(inside.sum()),)*2), directed=False)
    rows = np.flatnonzero(inside)
    X, keep = [M.P], np.ones(len(M.T), bool)
    newT, newR, done, top, deep = [], [], 0, len(M.P), 0.0
    for c in range(count):
        t = rows[comp == c]
        ids = np.unique(M.T[t])
        rim = ids[f[ids] == 0]
        if r[ids].max() < 0.3 * r0 or np.linalg.norm(np.ptp(M.P[ids], axis=0)) < r0:
            continue
        x, K = _onto(M, t, ids, rim, path, r0)
        back = np.array([ids[i] if f[ids[i]] == 0 else -1 for i in range(len(ids))])
        free = np.flatnonzero(back < 0)
        back[free] = top + np.arange(len(free))
        X.append(x[free])
        top += len(free)
        newT.append(back[K])
        # each new triangle belongs to the wall its place came from
        newR.append(M.R[t][_Tree(M.P[M.T[t]].mean(1)).query(x[K].mean(1))[1]])
        deep = max(deep, float(_Tree(x).query(M.P[ids])[0].max()))
        keep[t] = False
        done += 1
    if not done:
        raise OpError('the narrow part of the corner is too short for this radius; nothing was changed')
    X = np.vstack(X)
    kept = int(keep.sum())
    M.T, M.R = np.vstack([M.T[keep]] + newT), np.r_[M.R[keep], np.concatenate(newR)]
    fills = np.arange(len(M.T)) >= kept

    work = Model(X, np.vstack([np.delete(T, part, 0), M.T]), np.r_[np.delete(R, part), M.R], model.patches)
    if name:
        new = unique_region(work, name) if any(p['name'] == name for p in work.patches) \
            else work._new_patch(patch_name(name), 'wall')
        work.R[len(T) - len(part):][fills] = new
    before = _volume(P, T)
    work._drop_unused_points()
    work._drop_empty_patches()
    ch = work.checks()
    if ch['openEdges'] or ch['nonManifoldEdges'] or ch['degenerateTriangles'] or ch['duplicateTriangles']:
        raise OpError('the filling would not leave a closed surface (%d open edges, %d edges with more than two faces, '
                      '%d faces without area); nothing was changed'
                      % (ch['openEdges'], ch['nonManifoldEdges'], ch['degenerateTriangles'] + ch['duplicateTriangles']))
    topology(work)
    after = _volume(work.P, work.T)
    model.P, model.T, model.R, model.patches = work.P, work.T, work.R, work.patches
    return 'fill corner between %s: %d place%s, radius %.4g, up to %.4g deep, volume %+.6g' % (
        ', '.join(names), done, '' if done == 1 else 's', r0, deep, after - before)


def _nothing_between(model, sel, path, r0):
    """Refuse if the ball runs through a face that is not ticked."""
    P, T = model.P, model.T
    lo, hi = path.C.min(0) - r0, path.C.max(0) + r0
    q = P[T]
    k = np.flatnonzero(~sel & (q.max(1) >= lo).all(1) & (q.min(1) <= hi).all(1))
    q = q[k]
    while len(q):
        c = q.mean(1)
        size = np.linalg.norm(q - c[:, None], axis=2).max(1)
        d, i = path.tree.query(c)
        hit = d < 0.9 * path.r[i]
        if hit.any():
            raise OpError('"%s" stands in the corner, where the filling would go; nothing was changed. Tick it too, or '
                          'take a smaller radius' % model.patches[int(model.R[k[np.flatnonzero(hit)[0]]])]['name'])
        more = (d - size < 0.9 * path.r[i]) & (size > 0.1 * r0)
        q, k = q[more], np.tile(k[more], 4)
        a, b, c = (q[:, 0] + q[:, 1])/2, (q[:, 1] + q[:, 2])/2, (q[:, 2] + q[:, 0])/2
        q = np.concatenate([np.stack(x, 1) for x in ((q[:, 0], a, c), (a, q[:, 1], b), (c, b, q[:, 2]), (a, b, c))])


def _volume(P, T):
    o = P.mean(0)
    a, b, c = P[T[:, 0]] - o, P[T[:, 1]] - o, P[T[:, 2]] - o
    return float((a * np.cross(b, c)).sum() / 6.0)


def _tidy_border(M, f, short, tol):
    """Merge border points (f = 0) that stand closer than `short`, where that moves no wall by more than `tol`."""
    rim = f == 0
    t = np.flatnonzero(rim[M.T].any(1))
    tri = {int(i): tuple(int(v) for v in M.T[i]) for i in t}
    R, CN = M.R, M.CN
    round_ = {}
    for i, c in tri.items():
        for v in c:
            round_.setdefault(v, set()).add(i)
    n = dict(zip(t.tolist(), _normals(M.P, M.T[t])[0]))
    E = np.unique(np.sort(M.T[t][:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1), axis=0)
    E = E[rim[E].all(1)]
    L = np.linalg.norm(M.P[E[:, 0]] - M.P[E[:, 1]], axis=1)
    gone = set()
    for k in np.argsort(L):
        if L[k] >= short:
            break
        for a, b in ((int(E[k, 0]), int(E[k, 1])), (int(E[k, 1]), int(E[k, 0]))):    # a goes, b stays
            if a not in round_ or b not in round_:
                break
            both = round_[a] & round_[b]
            beside = [{w for i in round_[v] for w in tri[i]} for v in (a, b)]
            if len(both) != 2 or len(beside[0] & beside[1]) != 4 or len({int(R[i]) for i in round_[a]}) > 1:
                continue
            # (the triangle on each side of the edge has to keep its side of the border)
            step = M.P[b] - M.P[a]
            new = [(i, tuple(b if v == a else v for v in tri[i])) for i in round_[a] - both]
            if any(abs(step @ n[i]) > tol for i in round_[a]):
                continue
            q = M.P[np.array([c for _, c in new])]
            m, area = _normals(q.reshape(-1, 3), np.arange(3 * len(q)).reshape(-1, 3))
            size = np.linalg.norm(q - np.roll(q, -1, axis=1), axis=2).max(1)
            if ((m * np.array([n[i] for i, _ in new])).sum(1) < 0.9).any() or (area < 0.01 * size**2).any():
                continue
            for i in both:
                for v in tri[i]:
                    round_[v].discard(i)
                gone.add(i)
                del tri[i]
            for (i, c), m_ in zip(new, m):
                tri[i], n[i] = c, m_
                round_[b].add(i)
                M.T[i] = c
            del round_[a]
            break
    keep = np.ones(len(M.T), bool)
    keep[list(gone)] = False
    M.T, M.R, M.CN, M.ticked = M.T[keep], M.R[keep], M.CN[keep], M.ticked[keep]


def _onto(M, t, ids, rim, path, r0):
    """One filling (triangles t, their points ids, those on its border rim) laid on the surface the ball leaves:
    its points and its triangles. The border stays; the points inside are thinned out and spread evenly."""
    lut = np.full(len(M.P), -1)
    lut[ids] = np.arange(len(ids))
    K, k = lut[M.T[t]], len(ids)
    x = M.P[ids].copy()
    on = np.zeros(k, bool)
    on[lut[rim]] = True
    # every point gets a place along the path and one across it (-1 on one wall, 1 on the other). They are known on
    # the border; inside, each point takes the mean of the points round it, which can neither jump nor fold
    count = np.bincount(path.path.piece[path.path.tree.query(x[on])[1]], minlength=len(path.part))
    piece = int(np.argmax(count))
    if count[piece] < 0.98 * count.sum():
        raise OpError('the corner splits up into branches; nothing was changed. Tick two walls at a time')
    a, b = np.r_[K[:, 0], K[:, 1], K[:, 2]], np.r_[K[:, 1], K[:, 2], K[:, 0]]
    A = coo_matrix((np.ones(2*len(a)), (np.r_[a, b], np.r_[b, a])), shape=(k, k)).tocsr()
    A.data[:] = 1
    Lap = (diags(np.asarray(A.sum(1)).ravel()) - A).tocsc()
    i, o = np.flatnonzero(~on), np.flatnonzero(on)
    inner = splu(Lap[i][:, i].tocsc())
    spread = lambda v: inner.solve(-(Lap[i][:, o] @ v))

    def place(s, across):
        c, u, w, r, half, _, _ = path.frame(s, piece)
        q = (across * half)[:, None]
        return c + r[:, None] * (np.cos(q) * u + np.sin(q) * w)

    s = path.path.along(x[on], piece)
    c, u, w, r, half, _, _ = path.frame(s, piece)
    d = x[on] - c
    across = np.arctan2((d * w).sum(1), (d * u).sum(1)) / half
    off = np.zeros((k, 3))
    off[on] = x[on] - place(s, across)
    L = path.path.round[piece]
    if L:
        turn = spread(np.stack([np.cos(2*np.pi*s/L), np.sin(2*np.pi*s/L)], 1))
        si = np.arctan2(turn[:, 1], turn[:, 0]) * L / (2*np.pi)
    else:
        si = spread(s)
    off[i] = spread(off[on])
    x[i] = place(si, spread(across)) + off[i]
    for _ in range(5):
        N = path.surface(x, piece)[1]
        K = _improve(x, K, on, N, r0 / CUTS)
        free = np.zeros(k, bool)
        free[K] = True
        free &= ~on
        up, area = _facing(x, K, N)
        for _ in range(8):
            # to the middle of the triangles round it, by their size: close border points do not pull
            w = np.maximum(area, 1e-12 * r0**2)
            c = x[K].mean(1)
            total = np.maximum(np.bincount(K.ravel(), np.repeat(w, 3), k), 1e-300)
            z = np.stack([np.bincount(K.ravel(), np.repeat(w * c[:, m], 3), k) for m in range(3)], 1) / total[:, None]
            o = np.stack([np.bincount(K.ravel(), np.repeat(w * off[K][:, :, m].mean(1), 3), k)
                          for m in range(3)], 1) / total[:, None]
            y, go = x.copy(), free.copy()
            y[go] = path.surface(0.3 * x[go] + 0.7 * z[go] - o[go], piece)[0] + o[go]
            for _ in range(4):                                           # no triangle may turn away by the move
                new, area = _facing(y, K, N)
                bad = (new < 0.5) & (new < up)
                stay = np.zeros(k, bool)
                stay[K[bad]] = True
                stay &= go
                if not stay.any():
                    break
                y[stay], go[stay] = x[stay], False
            off[go] = o[go]
            x = y
            up, area = _facing(x, K, N)
    N = path.surface(x, piece)[1]
    K = _improve(x, K, on, N, r0 / CUTS)
    up, area = _facing(x, K, N)
    bad = (up < 0) & (area > 1e-5 * r0**2)
    if bad.any():
        raise OpError('the filling folds over in %d places, the first near (%.6g %.6g %.6g); nothing was changed. Try '
                      'a smaller radius' % ((int(bad.sum()),) + tuple(x[K[bad][0]].mean(0))))
    return x, K


def _facing(x, K, N):
    """How well each triangle looks the way it should (the cosine), and its area."""
    n, area = _normals(x, K)
    return (n * _unit(N[K].sum(1))).sum(1), area


def _improve(x, K, on, N, h):
    """Merge short edges into one of their ends and turn edges that make thin triangles or triangles that do not
    look along N, the normals at the points. Points marked `on` stay."""
    tri = {i: tuple(int(v) for v in t) for i, t in enumerate(K)}
    round_ = {}
    for i, t in tri.items():
        for v in t:
            round_.setdefault(v, set()).add(i)
    pts, look = [tuple(p) for p in x.tolist()], [tuple(p) for p in N.tolist()]

    def d2(a, b):
        return (a[0]-b[0])**2 + (a[1]-b[1])**2 + (a[2]-b[2])**2

    def shape(i, j, k):
        """1 for an equal-sided triangle, 0 for one without area, below 0 if it looks the wrong way; and the cosine
        of its angle to N."""
        a, b, c, p, q, r = pts[i], pts[j], pts[k], look[i], look[j], look[k]
        ux, uy, uz = b[0]-a[0], b[1]-a[1], b[2]-a[2]
        vx, vy, vz = c[0]-a[0], c[1]-a[1], c[2]-a[2]
        nx, ny, nz = uy*vz - uz*vy, uz*vx - ux*vz, ux*vy - uy*vx
        mx, my, mz = p[0]+q[0]+r[0], p[1]+q[1]+r[1], p[2]+q[2]+r[2]
        size = (nx*nx + ny*ny + nz*nz)**0.5
        up = (nx*mx + ny*my + nz*mz) / (size * (mx*mx + my*my + mz*mz)**0.5 + 1e-300)
        return 3.4641 * size / (d2(a, b) + d2(b, c) + d2(c, a) + 1e-300) * min(1.0, 2*up), up

    def beside(v):
        return {w for i in round_[v] for w in tri[i]} - {v}

    # short edges, shortest first
    E = {(min(a, b), max(a, b)) for t in tri.values() for a, b in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0]))}
    todo = sorted((d2(pts[a], pts[b]), a, b) for a, b in E if d2(pts[a], pts[b]) < (0.7*h)**2)
    for _, a, b in todo:
        if a not in round_ or b not in round_ or (on[a] and on[b]):
            continue
        if on[a]:
            a, b = b, a                                                  # a goes, b stays
        both = round_[a] & round_[b]
        if len(both) != 2 or len(beside(a) & beside(b)) != 2:
            continue
        was = min(shape(*tri[i])[0] for i in round_[a])
        new = []
        for i in round_[a] - both:
            t = tuple(b if v == a else v for v in tri[i])
            q, up = shape(*t)
            if (up < 0.5 or q < 0.1) and q <= was or max(d2(pts[t[0]], pts[t[1]]), d2(pts[t[1]], pts[t[2]]),
                                                         d2(pts[t[2]], pts[t[0]])) > (1.5*h)**2:
                break
            new.append((i, t))
        else:
            for i in both:
                for v in tri[i]:
                    round_[v].discard(i)
                del tri[i]
            for i, t in new:
                tri[i] = t
                round_[b].add(i)
            del round_[a]

    # turn an edge if the worse of its two triangles gets better
    for _ in range(4):
        turned = 0
        E = {}
        for i, t in tri.items():
            for a, b in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
                E.setdefault((min(a, b), max(a, b)), []).append(i)
        for (a, b), two in E.items():
            if len(two) != 2:
                continue
            i, j = two
            t, u = tri[i], tri[j]
            if a not in t or b not in t or a not in u or b not in u:
                continue
            c = next(v for v in t if v != a and v != b)
            d = next(v for v in u if v != a and v != b)
            if c == d or round_[c] & round_[d]:
                continue
            if t[(t.index(a) + 1) % 3] != b:
                a, b = b, a                                              # t runs a, b, c and u runs b, a, d
            if min(shape(a, d, c)[0], shape(d, b, c)[0]) <= min(shape(*t)[0], shape(*u)[0]) + 1e-3:
                continue
            tri[i], tri[j] = (a, d, c), (d, b, c)
            round_[b].discard(i), round_[a].discard(j), round_[d].add(i), round_[c].add(j)
            turned += 1
        if not turned:
            break
    return np.array(list(tri.values()), np.int64)
