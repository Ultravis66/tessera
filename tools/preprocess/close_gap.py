# SPDX-License-Identifier: GPL-3.0-or-later
"""Close a thin gap between two parts of one solid: the pre-processor's "Close gap".

A blade that overhangs its foot leaves a slit a fraction of a millimetre high between its underside and the hub.
The slit needs cells far smaller than anything round it and changes nothing in the flow. The ticked faces are
those of the slit that belong to the overhanging part: its underside (which looks at the hub across the gap) and
the wall at the back of the slit. They are removed, the walls that ended at them are carried on to the surface
below by the shortest way, that surface is cut along the line where they arrive, and the piece of it that is now
inside the solid is taken out. The surface below keeps its shape exactly: every new triangle on it is a piece of
one of its old triangles.

The surface below is told by its patch: it is the part, looking up at the overhang, of the patches the ticked
faces look at across the gap. It has to be a patch of its own, apart from the walls that are carried on.

Several gaps can be ticked at once; each connected group of ticked faces is one gap.
"""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from surface import Model, OpError
from solid_features import topology, unique_region, patch_name, rim_loops


NO_CUT = ('the line where a wall arrives could not be cut into the surface below. The surface under the gap has to '
          'be a patch of its own, apart from the walls that end at the ticked faces')


def _unit(v):
    n = np.linalg.norm(v)
    if not n > 0:
        raise OpError('the ticked faces have no direction to close the gap along')
    return v / n


def _first_hits(O, D, A, B, C, budget=4000000):
    """For every ray (origin O[i], unit direction D[i]) the distance to the first of the triangles it passes
    through and that triangle's row; inf and -1 where there is none."""
    k = len(O)
    t_out, i_out = np.full(k, np.inf), np.full(k, -1)
    if not len(A) or not k:
        return t_out, i_out
    e1, e2 = B - A, C - A
    step = max(1, budget // len(A))
    for s in range(0, k, step):
        o, d = O[s:s+step, None, :], D[s:s+step, None, :]
        h = np.cross(d, e2)
        det = (e1 * h).sum(-1)
        ok = np.abs(det) > 1e-300
        f = 1.0 / np.where(ok, det, 1.0)
        w = o - A
        u = f * (w * h).sum(-1)
        q = np.cross(w, e1)
        v = f * (q * d).sum(-1)
        t = f * (e2 * q).sum(-1)
        t = np.where(ok & (u >= 0) & (v >= 0) & (u + v <= 1) & (t > 0), t, np.inf)
        j = t.argmin(1)
        tt = t[np.arange(len(j)), j]
        t_out[s:s+step] = tt
        i_out[s:s+step] = np.where(np.isfinite(tt), j, -1)
    return t_out, i_out


def _closest(Q, A, B, C):
    """Closest point of every triangle to every point: distances (k x m) and the points (k x m x 3)."""
    Q = Q[:, None, :]
    best = np.full((Q.shape[0], len(A)), np.inf)
    where = np.zeros((Q.shape[0], len(A), 3))
    for a, b in ((A, B), (B, C), (C, A)):
        d = b - a
        L = (d * d).sum(-1)
        t = np.clip(((Q - a) * d).sum(-1) / np.where(L > 0, L, 1), 0, 1)
        p = a + t[..., None] * d
        dist = np.linalg.norm(Q - p, axis=-1)
        m = dist < best
        best = np.where(m, dist, best)
        where = np.where(m[..., None], p, where)
    n = np.cross(B - A, C - A)
    nn = (n * n).sum(-1)
    ok = nn > 0
    h = ((Q - A) * n).sum(-1) / np.where(ok, nn, 1)
    inside = ok & ((np.cross(B - A, Q - A) * n).sum(-1) >= 0) & ((np.cross(C - B, Q - B) * n).sum(-1) >= 0) \
        & ((np.cross(A - C, Q - C) * n).sum(-1) >= 0)
    p = Q - h[..., None] * n
    dist = np.abs(h) * np.sqrt(np.where(ok, nn, 1))
    m = inside & (dist < best)
    return np.where(m, dist, best), np.where(m[..., None], p, where)


def _inside(poly, pts):
    """Even-odd test of points (k x 2) against closed polygons (a list of n x 2 arrays)."""
    x, y = pts[:, 0][:, None], pts[:, 1][:, None]
    odd = np.zeros(len(pts), bool)
    for loop in poly:
        a, b = loop, np.roll(loop, -1, axis=0)
        ya, yb = a[:, 1][None, :], b[:, 1][None, :]
        cross = (ya > y) != (yb > y)
        with np.errstate(divide='ignore', invalid='ignore'):
            xi = a[:, 0][None, :] + (y - ya) * (b[:, 0] - a[:, 0])[None, :] / (yb - ya)
        odd ^= (np.count_nonzero(cross & (x < xi), axis=1) % 2).astype(bool)
    return odd


class _Floor:
    """The triangles of the surface below one gap, in the plane across the direction the gap is closed along
    (u, v; w is the depth along that direction). Points and edges are put in by splitting triangles, so every
    triangle stays a piece of the triangle it came from."""

    def __init__(self, P, tris, src, frame, origin, tolL, tolD):
        self.P = [p for p in P]                    # all points of the model; new ones are appended
        self.n0 = len(self.P)
        self.frame, self.origin = frame, origin
        self.tris = [tuple(int(x) for x in t) for t in tris]
        self.src = list(src)
        self.splits = {}                           # edge (low, high) -> the point put on it
        self.tolL, self.tolD = tolL, tolD
        self._uvw = {}

    def uvw(self, i):
        c = self._uvw.get(i)
        if c is None:
            c = self._uvw[i] = (self.P[i] - self.origin) @ self.frame.T
        return c

    def coords(self, ids):
        return np.array([self.uvw(int(i)) for i in ids]).reshape(-1, 3)

    def add_point(self, X):
        self.P.append(np.asarray(X, float))
        return len(self.P) - 1

    def split_edge(self, i, j, p):
        self.splits[min(i, j), max(i, j)] = p
        out, src = [], []
        for t, s in zip(self.tris, self.src):
            for k in range(3):
                a, b, c = t[k], t[(k+1) % 3], t[(k+2) % 3]
                if (a == i and b == j) or (a == j and b == i):
                    out += [(a, p, c), (p, b, c)]
                    src += [s, s]
                    break
            else:
                out.append(t)
                src.append(s)
        self.tris, self.src = out, src

    def insert(self, p):
        """Make point p (already in P, lying on the floor) a corner of the triangles; the corner it falls on if
        there is one already."""
        x = self.uvw(p)
        T = np.array(self.tris)
        c = self.coords(np.unique(T))
        ids = np.unique(T)
        near = ids[np.linalg.norm(c - x, axis=1) <= self.tolL]
        if len(near):
            return int(near[0])
        # the triangle the point lies on, found in space (a needle of a triangle has no area to be found by
        # in the plane across the gap)
        X = self.P[p]
        Pn = np.array([self.P[int(i)] for i in ids])
        lut = np.full(int(ids.max()) + 1, -1)
        lut[ids] = np.arange(len(ids))
        A, B, C = Pn[lut[T[:, 0]]], Pn[lut[T[:, 1]]], Pn[lut[T[:, 2]]]
        dist, _ = _closest(X[None, :], A, B, C)
        k = int(dist[0].argmin())
        if dist[0, k] > max(self.tolL, 1e-9 * self.tolD) * 1e3:
            raise OpError('a wall of the gap arrives outside the surface below it; the gap is not closed')
        t = self.tris[k]
        tri = np.array([A[k], B[k], C[k]])
        side = []
        for e in range(3):
            a, b = tri[e], tri[(e+1) % 3]
            dd = b - a
            LL = dd @ dd
            f = np.clip(((X - a) @ dd) / LL, 0, 1) if LL > 0 else 0.0
            side.append(np.linalg.norm(X - a - f * dd))
        e = int(np.argmin(side))
        if side[e] <= self.tolL:
            self.split_edge(t[e], t[(e+1) % 3], p)
        else:
            s = self.src[k]
            self.tris[k:k+1] = [(t[0], t[1], p), (t[1], t[2], p), (t[2], t[0], p)]
            self.src[k:k+1] = [s, s, s]
        return p

    def cut(self, p, q):
        """Put the straight line from corner p to corner q into the triangles as edges. Returns the corners
        along it, from p to q."""
        xp, xq = self.uvw(p), self.uvw(q)
        d = xq[:2] - xp[:2]
        L = np.linalg.norm(d)
        if L <= self.tolL:
            return [p, q]
        d = d / L
        for _ in range(100000):
            T = np.array(self.tris)
            ids = np.unique(T)
            c = self.coords(ids)
            r = c[:, :2] - xp[:2]
            o = r[:, 0]*d[1] - r[:, 1]*d[0]                            # distance from the line
            o[np.abs(o) <= self.tolL] = 0.0
            t = (r @ d) / L                                            # along the line, 0 at p and 1 at q
            lut = np.full(int(ids.max()) + 1, -1)
            lut[ids] = np.arange(len(ids))
            K = lut[T]
            found = None
            for e in range(3):
                i, j = K[:, e], K[:, (e+1) % 3]
                cross = o[i] * o[j] < 0
                if not cross.any():
                    continue
                with np.errstate(divide='ignore', invalid='ignore'):
                    f = o[i] / (o[i] - o[j])
                tx = t[i] + f * (t[j] - t[i])
                wx = c[i, 2] + f * (c[j, 2] - c[i, 2])
                ok = cross & (tx > self.tolL / L) & (tx < 1 - self.tolL / L) \
                    & (np.abs(wx - (xp[2] + tx * (xq[2] - xp[2]))) <= self.tolD)
                if ok.any():
                    k = int(np.flatnonzero(ok)[0])
                    found = (int(T[k, e]), int(T[k, (e+1) % 3]))
                    break
            if found is None:
                break
            i, j = min(found), max(found)
            ci, cj = self.uvw(i), self.uvw(j)
            oi = (ci[0]-xp[0])*d[1] - (ci[1]-xp[1])*d[0]
            oj = (cj[0]-xp[0])*d[1] - (cj[1]-xp[1])*d[0]
            f = oi / (oi - oj)
            self.split_edge(i, j, self.add_point(self.P[i] + f * (self.P[j] - self.P[i])))
        else:
            raise OpError(NO_CUT)
        on = (o == 0) & (t > -self.tolL / L) & (t < 1 + self.tolL / L) \
            & (np.abs(c[:, 2] - (xp[2] + t * (xq[2] - xp[2]))) <= self.tolD)
        chain = [int(i) for i in ids[on][np.argsort(t[on])]]
        if not chain or chain[0] != p:
            chain = [p] + [i for i in chain if i != p]
        if chain[-1] != q:
            chain = [i for i in chain if i != q] + [q]
        edges = {(min(a, b), max(a, b)) for tr in self.tris for a, b in ((tr[0], tr[1]), (tr[1], tr[2]), (tr[2], tr[0]))}
        if all((min(a, b), max(a, b)) in edges for a, b in zip(chain[:-1], chain[1:])):
            return chain
        # The straight line leaves the surface: both ends are on its border, which bends between them (the foot
        # of a ticked face that is not quite straight). Follow the border's edges instead.
        import heapq
        band = max(L, self.tolD / 3)                # (a border with a notch a sliver of a ticked face lay in)
        near = {int(i) for i, k in zip(ids, np.hypot(o, np.clip(np.abs(t - 0.5) - 0.5, 0, None) * L) <= band) if k}
        link = {}
        for a, b in edges:
            if a in near and b in near:
                w = float(np.linalg.norm(self.P[a] - self.P[b]))
                link.setdefault(a, []).append((b, w))
                link.setdefault(b, []).append((a, w))
        best, prev, heap = {p: 0.0}, {}, [(0.0, p)]
        while heap:
            w, a = heapq.heappop(heap)
            if a == q:
                break
            if w > best.get(a, np.inf):
                continue
            for b, x in link.get(a, []):
                if w + x < best.get(b, np.inf):
                    best[b], prev[b] = w + x, a
                    heapq.heappush(heap, (w + x, b))
        if q not in prev or best[q] > 3 * band:
            raise OpError(NO_CUT)
        chain = [q]
        while chain[-1] != p:
            chain.append(prev[chain[-1]])
        return chain[::-1]


def _resolve(tris, src, splits):
    """Split the triangles that still have an edge a point was put on."""
    out, osrc = [], []
    work = [(tuple(int(x) for x in t), s) for t, s in zip(tris, src)]
    while work:
        t, s = work.pop()
        for k in range(3):
            a, b, c = t[k], t[(k+1) % 3], t[(k+2) % 3]
            p = splits.get((min(a, b), max(a, b)))
            if p is not None:
                work += [((a, p, c), s), ((p, b, c), s)]
                break
        else:
            out.append(t)
            osrc.append(s)
    return out, osrc


def _close_one(P, T, R, label, which, gap, new_patch):
    """Close the gap whose ticked triangles carry `which` in label. Returns P, T, R, label and the gap height."""
    sel = label == which
    pts = P[np.unique(T[sel])]
    lo, hi = pts.min(0), pts.max(0)
    size = float(np.linalg.norm(hi - lo))
    pad = 0.25 * size + (gap or 0)
    tp = P[T]
    L = np.flatnonzero(((tp.max(1) >= lo - pad) & (tp.min(1) <= hi + pad)).all(1))
    t, s = T[L], sel[L]
    q = P[t]
    N = np.cross(q[:, 1]-q[:, 0], q[:, 2]-q[:, 0])
    area2 = np.linalg.norm(N, axis=1)
    n = N / np.where(area2 > 0, area2, 1)[:, None]
    cen = q.mean(1)
    S, K = np.flatnonzero(s), np.flatnonzero(~s)

    # the gap: what the ticked faces look at, and how far away it is
    pick = S[np.argsort(-area2[S])[:800]]
    tt, hit = _first_hits(cen[pick], n[pick], q[K, 0], q[K, 1], q[K, 2])
    opposite = (hit >= 0) & ((n[pick] * n[K[np.clip(hit, 0, None)]]).sum(1) < -0.5) & (tt <= (gap or size))
    if not opposite.any():
        raise OpError('none of the ticked faces looks at another face across a gap: tick the faces of the gap '
                      'that belong to the overhanging part (its underside, and the wall at the back of the gap)')
    order = np.argsort(tt[opposite])
    wsum = np.cumsum(area2[pick][opposite][order])
    height = float(tt[opposite][order][np.searchsorted(wsum, 0.5 * wsum[-1])])
    reach = float(gap) if gap else 3.0 * height
    lids = pick[opposite & (tt <= reach)]
    under = np.unique(R[L[K[hit[opposite & (tt <= reach)]]]])            # the patches of the surface below
    d = _unit(N[lids].sum(0))                                          # from the overhang down onto the surface

    # rim of the ticked faces, in the direction the new faces run along it
    owner = {}
    for k, tri in enumerate(t):
        for e in range(3):
            owner[int(tri[e]), int(tri[(e+1) % 3])] = k
    rim = []                                                           # (from, to, kept triangle)
    for k in S:
        tri = t[k]
        for e in range(3):
            a, b = int(tri[e]), int(tri[(e+1) % 3])
            m = owner.get((b, a))
            if m is None:
                raise OpError('the ticked faces are not part of a closed surface; check Repair')
            if not s[m]:
                rim.append((a, b, m))
    if not rim:
        raise OpError('the ticked faces have no boundary with the faces being kept')
    loops = rim_loops(np.array([(a, b) for a, b, _ in rim]))
    kept = {(a, b): m for a, b, m in rim}
    # The surface below is told by its patch: the kept triangles, looking up at the overhang, of the patches
    # the ticked faces look at across the gap. (By shape alone it cannot be told from a rounding that runs out
    # flat into it beside the gap.) A rim edge with such a triangle on its kept side is on the surface below;
    # any other is the end of a wall, which is carried on.
    e1 = _unit(np.cross(d, [1.0, 0, 0]) if abs(d[0]) < 0.9 else np.cross(d, [0, 1.0, 0]))
    frame = np.array([e1, np.cross(d, e1), d])
    rimv = sorted({v for a, b, _ in rim for v in (a, b)})
    origin = P[rimv].mean(0)
    rimuv = (P[rimv] - origin) @ frame.T
    tuv = (q - origin) @ frame.T
    isF = np.zeros(len(t), bool)
    isF[K] = np.isin(R[L[K]], under) & (n[K] @ d < -0.3)         & (tuv[K][:, :, :2].max(1) >= rimuv[:, :2].min(0) - reach).all(1)         & (tuv[K][:, :, :2].min(1) <= rimuv[:, :2].max(0) + reach).all(1)
    # (a sliver has no direction of its own to go by: it belongs if two of its neighbours do)
    longest = np.maximum.reduce([np.linalg.norm(q[:, i] - q[:, (i+1) % 3], axis=1) for i in range(3)])
    for k in K[np.isin(R[L[K]], under) & ~isF[K] & (area2[K] < 0.1 * longest[K]**2)]:
        tri = t[k]
        if sum(bool(isF[owner.get((int(tri[(e+1) % 3]), int(tri[e])), k)]) for e in range(3)) >= 2:
            isF[k] = True
    F = np.flatnonzero(isF)
    if not len(F):
        raise OpError('there is no surface under the ticked faces to carry their walls on to')
    below = {(a, b) for a, b, m in rim if isF[m]}
    on_floor = set(int(v) for v in np.unique(t[F])) & set(rimv)
    floating = sorted({v for a, b, _ in rim for v in (a, b)} - on_floor)
    if not floating:
        raise OpError('the ticked faces have no wall to carry on to the surface below')

    # every point of the rim that is not on the surface below arrives at the nearest point of it
    dist, where = _closest(P[floating], q[F, 0], q[F, 1], q[F, 2])
    j = dist.argmin(1)
    far = dist[np.arange(len(j)), j]
    land = where[np.arange(len(j)), j]
    if not np.all(far <= reach):
        raise OpError('part of the rim of the ticked faces is %.4g from the surface below; the gap found is %.4g '
                      'high. Give a larger gap, or tick only the faces of the gap' % (far.max(), height))

    floor = _Floor(P, t[F], F, frame, origin, tolL=1e-7 * size, tolD=0.3 * height)
    target = {v: v for v in on_floor}
    fv = np.array(sorted(on_floor), int)
    for v, x in zip(floating, land):
        if len(fv):
            dv = np.linalg.norm(P[fv] - x, axis=1)
            if dv.min() <= 0.02 * height:
                target[v] = int(fv[dv.argmin()])
                continue
        target[v] = floor.insert(floor.add_point(x))
    chains = {}
    for a, b, m in rim:
        if (a, b) in below:
            continue
        chains[a, b] = [target[a]] if target[a] == target[b] else floor.cut(target[a], target[b])

    # the piece of the surface below that is now inside the solid
    poly, barrier = [], set()
    for loop in loops:
        ring = []
        for a, b in zip(loop, np.roll(loop, -1)):
            a, b = int(a), int(b)
            # (an edge on the surface below may have had points put on it since)
            c = floor.cut(a, b) if (a, b) in below else chains[a, b]
            ring += c[:-1]
            barrier.update((min(x, y), max(x, y)) for x, y in zip(c[:-1], c[1:]))
        if len(ring) >= 3:
            poly.append(floor.coords(ring)[:, :2])
    ft = np.array(floor.tris)
    cuv = np.array([floor.coords(tr)[:, :2].mean(0) for tr in ft])
    inside = _inside(poly, cuv)
    sides = {}
    for k, tr in enumerate(ft):
        for e in range(3):
            sides.setdefault((min(int(tr[e]), int(tr[(e+1) % 3])), max(int(tr[e]), int(tr[(e+1) % 3]))), []).append(k)
    gone = np.zeros(len(ft), bool)
    stack = [k for e in barrier for k in sides.get(e, []) if inside[k]]
    if not stack:
        raise OpError('the walls of the gap arrive on the surface below without enclosing any of it')
    while stack:
        k = stack.pop()
        if gone[k]:
            continue
        if not inside[k]:
            raise OpError('the ticked faces do not close the gap off: the surface below runs on outside them')
        gone[k] = True
        tr = ft[k]
        for e in range(3):
            key = (min(int(tr[e]), int(tr[(e+1) % 3])), max(int(tr[e]), int(tr[(e+1) % 3])))
            if key in barrier:
                continue
            others = [m for m in sides[key] if m != k]
            if not others:
                raise OpError('the ticked faces do not close the gap off: the surface below runs on outside them')
            stack += others
    src = np.array(floor.src)

    # the walls, carried on from every rim edge that is not on the surface below
    walls, wallR = [], []
    for (a, b), c in chains.items():
        new = []
        if c[-1] != b and c[-1] != a:
            new.append((a, b, c[-1]))
        for x, y in zip(c[:-1], c[1:]):
            if x != a and y != a:
                new.append((a, y, x))
        walls += new
        wallR += [R[L[kept[a, b]]]] * len(new)
    if not walls:
        raise OpError('the ticked faces have no wall to carry on to the surface below')

    # put the model together again
    inF = np.zeros(len(t), bool)
    inF[F] = True
    rest = np.flatnonzero(~s & ~inF)
    rt, rs = _resolve(t[rest], rest, floor.splits) if floor.splits else ([tuple(x) for x in t[rest]], list(rest))
    pieces = [tuple(x) for x in ft[~gone]] + rt
    psrc = np.r_[src[~gone], np.array(rs, int)].astype(int)
    outside = np.ones(len(T), bool)
    outside[L] = False
    P2 = np.array(floor.P)
    T2 = np.vstack([T[outside], np.array(pieces, np.int64).reshape(-1, 3), np.array(walls, np.int64).reshape(-1, 3)])
    R2 = np.r_[R[outside], R[L[psrc]], np.array(wallR, np.int64) if new_patch is None else np.full(len(walls), new_patch)]
    label2 = np.r_[label[outside], label[L[psrc]], np.full(len(walls), -1)]
    return P2, T2, R2, label2, height


def _volume(P, T):
    a, b, c = P[T[:, 0]], P[T[:, 1]], P[T[:, 2]]
    return float((a * np.cross(b, c)).sum() / 6.0)


def close_gap(model, patches, gap=None, name=None):
    """Remove the ticked faces of thin gaps and carry the walls that ended at them on to the surface below."""
    edges, faces = topology(model)
    for patch in patches or []:
        unique_region(model, patch)
    sel, names = model._selection(patches, 'the gap')
    if gap is not None and not float(gap) > 0:
        gap = None
    inside = sel[faces].all(axis=1)
    graph = coo_matrix((np.ones(inside.sum()), faces[inside].T), shape=(len(sel), len(sel))).tocsr()
    count, comp = connected_components(graph[sel][:, sel], directed=False)
    label = -np.ones(len(model.T), np.int64)
    label[sel] = comp
    work = Model(model.P, model.T, model.R, model.patches)
    new_patch = None
    if name:
        new_patch = unique_region(work, name) if any(p['name'] == name for p in work.patches) \
            else work._new_patch(patch_name(name), 'wall')
    P, T, R = work.P, work.T, work.R
    before = _volume(P, T)
    heights = []
    for which in range(count):
        P, T, R, label, h = _close_one(P, T, R, label, which, gap, new_patch)
        heights.append(h)
    candidate = Model(P, T, R, work.patches)
    candidate._drop_unused_points()
    candidate._drop_empty_patches()
    ch = candidate.checks()
    if ch['openEdges'] or ch['nonManifoldEdges'] or ch['degenerateTriangles'] or ch['duplicateTriangles']:
        raise OpError('closing the gap would not leave a closed surface (%d open edges, %d edges with more than '
                      'two faces, %d faces without area); nothing was changed. The surface under the gap has to '
                      'be a patch of its own, apart from the walls that end at the ticked faces'
                      % (ch['openEdges'], ch['nonManifoldEdges'], ch['degenerateTriangles'] + ch['duplicateTriangles']))
    topology(candidate)
    after = _volume(candidate.P, candidate.T)
    model.P, model.T, model.R, model.patches = candidate.P, candidate.T, candidate.R, candidate.patches
    return 'close gap at %s: %d gap%s %s high filled, volume %+.6g' % (
        ', '.join(names), count, '' if count == 1 else 's',
        '%.4g' % heights[0] if max(heights) - min(heights) <= 1e-3 * max(heights) else '%.4g to %.4g' % (min(heights), max(heights)),
        after - before)
