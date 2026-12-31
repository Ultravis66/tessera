#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""A mesh one cell thick, flat or round, from a finished slab mesh.

    tools/solver/flatten.py <case> <out case> --plane <patch> [--kind flat|round] [--thickness m]
                            [--axis-point x y z] [--axis x y z] [--angle degrees]

The mesher makes 3D meshes; its 2D mesher only snaps. This takes the faces of one flat side plane
of a 3D mesh, cut cells or snapped, layers and all, and makes one cell of each:
  flat    the plane pushed straight along its normal; front and back are of type empty
  round   the plane turned about an axis that lies in it by half the angle to each side; front and
          back are of type wedge. An edge on the axis gives no face, so the patch there vanishes.
A wall face of the slab whose side is two edges (the corner of a cut in between) would give two wall
faces, one often tiny, in one cell: such a point is taken out where that hardly moves the wall (SHIFT and
SHORT_SHIFT below), a cell with a face skewed above the limit or crossed at a steep angle joins its
neighbour, and the slices of a cell the mesher had cut like a cake become the cell again. OpenFOAM's extrudeMesh does the same job without that.

The other patches keep their names and types; the opposite side plane and patches without faces are left
out. Nothing in the first case is changed. main() prints what it made; flatten() returns it."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

TOOLS = Path(__file__).resolve().parents[1]
for _d in (TOOLS / 'summary', TOOLS / 'solver'):
    if str(_d) not in sys.path:
        sys.path.insert(0, str(_d))
import surface_fidelity as SF  # noqa: E402

SHIFT = 0.01          # a point may leave a wall if that moves the wall by less than this share of the cell,
SHORT_SHIFT = 0.1     # or this share, where the wall turns there by less than TURN and one of its two edges is
TURN = 30.0           # under half as long as the other: a corner of the cut, not of the shape. Left in, its tiny
#                       wall face stands far to the side of its cell (skewness 4 to 5.6 on a sphere, limit 3.8)

SKEW = 3.5            # a cell whose face is more skewed than this (the limit is 3.8) joins a neighbour,
STEEP = 70.0          # and one whose face is crossed at more than this angle to its normal


class FlattenError(Exception):
    pass


def _patches(mesh):
    """[(name, type, first face, number of faces)] of constant/polyMesh/boundary"""
    import re
    text = (mesh / 'boundary').read_bytes().decode('latin-1')
    out = []
    for m in re.finditer(r'([^\s{}();]+)\s*\{([^}]*)\}', text[text.index('('):]):
        q = dict(re.findall(r'(\w+)\s+([^;]+);', m.group(2)))
        if 'nFaces' in q:
            out.append((m.group(1).strip('"'), q['type'].strip(), int(q['startFace']), int(q['nFaces'])))
    return out


def _polygon(p):
    """area and centre of a polygon in the plane, points in order"""
    q = np.roll(p, -1, 0)
    c = p[:, 0] * q[:, 1] - q[:, 0] * p[:, 1]
    a = c.sum() / 2
    if abs(a) < 1e-300:
        return 0.0, p.mean(0)
    return a, ((p + q) * c[:, None]).sum(0) / (6 * a)


def cross_section(case, plane):
    """The cells of the side plane as polygons: (points in the plane [n, 2], cells [lists of points, each
    anticlockwise], patch of each border edge {(a, b): name}, frame (origin, e1, e2, normal), {patch: type},
    distance to the farthest point of the mesh along the normal)"""
    mesh = Path(case) / 'constant' / 'polyMesh'
    if not (mesh / 'faces').exists() and not (mesh / 'faces.gz').exists():
        raise FlattenError('this case has no mesh yet')
    P = SF.read_list(mesh / 'points', 'points')
    off, lab = SF.read_faces_flat(mesh / 'faces')
    patches = _patches(mesh)
    here = [q for q in patches if q[0] == plane]
    if not here:
        raise FlattenError('the mesh has no patch "%s"; it has: %s' % (plane, ', '.join(q[0] for q in patches)))
    first, n = here[0][2:]
    if not n:
        raise FlattenError('patch "%s" has no faces' % plane)
    faces = [lab[off[i]:off[i + 1]] for i in range(first, first + n)]
    # the plane: the normal of its faces, all of them in it?
    normal = np.zeros(3)
    for f in faces:
        q = P[f] - P[f[0]]
        normal += np.cross(q[1:-1], q[2:]).sum(0)
    if np.linalg.norm(normal) < 1e-300:
        raise FlattenError('patch "%s" is not planar: its face normals point in all directions' % plane)
    normal /= np.linalg.norm(normal)
    used = np.unique(np.concatenate(faces))
    origin = P[used].mean(0)
    size = np.ptp(P[used], axis=0).max()
    out = np.abs((P[used] - origin) @ normal).max()
    if out > 1e-4 * size:
        raise FlattenError('patch "%s" is not planar: a point lies %.3g m off its plane. A patch containing a '
                           'single side plane is needed (front and back as two patches)' % (plane, out))
    e1 = np.eye(3)[np.argmin(np.abs(normal))]
    e1 = np.cross(normal, e1)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(normal, e1)                       # e1 x e2 = normal: outward, so the faces are anticlockwise
    new = np.full(len(P), -1, np.int64)
    new[used] = np.arange(len(used))
    X = np.stack([(P[used] - origin) @ e1, (P[used] - origin) @ e2], 1)
    cells = [new[f].tolist() for f in faces]
    border = {}
    for c in cells:
        for a, b in zip(c, c[1:] + c[:1]):
            if (b, a) in border:
                del border[(b, a)]
            else:
                border[(a, b)] = None
    # the patch of a border edge: that of the face on the other side of the edge
    for name, _, s, k in patches:
        if name == plane:
            continue
        lo, hi = int(off[s]), int(off[s + k])
        on = new[lab[lo:hi]] >= 0
        # (only faces with two points or more on the plane)
        count = np.add.reduceat(on, off[s:s + k] - lo) if k else np.zeros(0, int)
        for i in np.flatnonzero(count >= 2):
            f = new[lab[off[s + i]:off[s + i + 1]]].tolist()
            for a, b in zip(f, f[1:] + f[:1]):
                if a >= 0 and b >= 0:
                    for e in ((a, b), (b, a)):
                        if e in border:
                            border[e] = name
    lost = [e for e, p in border.items() if p is None]
    if lost:
        raise FlattenError('%d edges at the perimeter of patch "%s" belong to no other patch' % (len(lost), plane))
    depth = np.abs((P - origin) @ normal).max()
    return X, cells, border, (origin, e1, e2, normal), {q[0]: q[1] for q in patches}, depth


def _tidy(X, cells, border):
    """Points between two edges of one cell and one patch are taken out, where that hardly moves the wall."""
    use = np.zeros(len(X), int)
    for c in cells:
        for a in c:
            use[a] += 1
    gone = 0
    for i, c in enumerate(cells):
        again = True
        while again and len(c) > 3:
            again = False
            area, _ = _polygon(X[c])
            size = np.sqrt(abs(area))
            for j, b in enumerate(c):
                a, d = c[j - 1], c[(j + 1) % len(c)]
                if use[b] != 1 or border.get((a, b)) is None or border.get((a, b)) != border.get((b, d)):
                    continue
                t, u, v = X[d] - X[a], X[b] - X[a], X[d] - X[b]
                l, lu, lv = np.hypot(*t), np.hypot(*u), np.hypot(*v)
                if l < 1e-300:
                    continue
                move = abs(t[0] * u[1] - t[1] * u[0]) / l
                corner = 2 * min(lu, lv) < max(lu, lv) and u @ v > np.cos(np.radians(TURN)) * lu * lv
                if move > (SHORT_SHIFT if corner else SHIFT) * size:
                    continue
                border[(a, d)] = border.pop((a, b))
                border.pop((b, d))
                c.pop(j)
                gone += 1
                again = True
                break
    return gone


def _bends(X, cells, border):
    """Points between two edges that both lie between the same two cells are taken out, where that hardly moves the line.
    In the slab such a pair of edges is the rim of one face; here each edge becomes a face, and a short one (0.2 mm of 1 mm in
    a layer 0.16 mm high) stands far to the side of both cells: skewness 4 to 4.6, and joining cells for it made steep faces."""
    rim, at, gone = {a for e in border for a in e}, {}, 0
    for i, c in enumerate(cells):
        for k, b in enumerate(c):
            at.setdefault(b, []).append((i, c[k - 1], c[(k + 1) % len(c)]))
    for b, q in at.items():
        if len(q) != 2 or b in rim or q[0][1:] != q[1][:0:-1]:
            continue
        i, j = q[0][0], q[1][0]
        if min(len(cells[i]), len(cells[j])) < 4:
            continue
        k = cells[i].index(b)
        a, d = cells[i][k - 1], cells[i][(k + 1) % len(cells[i])]     # (a neighbouring point may be gone by now)
        t, u = X[d] - X[a], X[b] - X[a]
        size = np.sqrt(min(abs(_polygon(X[cells[m]])[0]) for m in (i, j)))
        if abs(t[0] * u[1] - t[1] * u[0]) <= SHIFT * size * np.hypot(*t):
            cells[i].remove(b)
            cells[j].remove(b)
            gone += 1
    return gone


def _centre(p, w):
    """the centre of a cell of the wedge: the polygon weighted with the distance w of its points from the axis"""
    q, k = np.roll(p, -1, 0), np.roll(w, -1)
    c = p[0]
    a = (p[:, 0] - c[0]) * (q[:, 1] - c[1]) - (q[:, 0] - c[0]) * (p[:, 1] - c[1])
    s = w[0] + w + k
    v = (a * s).sum() / 3
    if abs(v) < 1e-300:
        return p.mean(0)
    return (a[:, None] * (s[:, None] * (c + p + q) + w[0] * c + w[:, None] * p + k[:, None] * q)).sum(0) / 12 / v


def _sees_all(q, w=None):
    """Does the centre of the cell see every side from inside? (checkMesh: face pyramids)"""
    t, m = np.roll(q, -1, 0) - q, q - (_polygon(q)[1] if w is None else _centre(q, w))
    return bool((m[:, 0] * t[:, 1] - m[:, 1] * t[:, 0] > 0).all())


def _split(X, cells, w=None):
    """A cell with a corner that points inwards past its centre (two cells the mesher joined into an L; the
    centre of a wedge cell lies farther from the axis than that of the slab's) is cut in two at that corner."""
    cut = 0
    for i in range(len(cells)):
        c = cells[i]
        if len(c) < 5 or _sees_all(X[c], None if w is None else w[c]):
            continue
        q = X[c]
        turn = np.cross(q - np.roll(q, 1, 0), np.roll(q, -1, 0) - q)
        best = None
        for j in np.flatnonzero(turn < 0):
            for k in range(len(c)):
                if min((k - j) % len(c), (j - k) % len(c)) < 2:
                    continue
                a, b = sorted((int(j), k))
                one, two = c[a:b + 1], c[b:] + c[:a + 1]
                if not all(_polygon(X[z])[0] > 0 and _sees_all(X[z], None if w is None else w[z]) for z in (one, two)):
                    continue
                # (the more square the two parts, the better)
                good = min(_polygon(X[z])[0] / max(np.ptp(X[z], axis=0)) ** 2 for z in (one, two))
                if best is None or good > best[0]:
                    best = (good, one, two)
        if best:
            cells[i] = best[1]
            cells.append(best[2])
            cut += 1
    return cut


def _shorten(X, ring, w=None):
    """A long thin cell divided across at its own corners: the mesher had joined several cells along a flat wall
    before it cut them into slices. -> the parts"""
    def long(c):
        a = _polygon(X[c])[0]
        return np.ptp(X[c], axis=0).max() ** 2 / a if a > 0 else np.inf

    n = len(ring)
    if n < 6 or long(ring) <= 4:
        return [ring]
    best = None
    for j in range(n):
        for k in range(j + 3, min(n, j + n - 2)):
            if np.hypot(*(X[ring[j]] - X[ring[k]])) > 0.5 * np.ptp(X[ring], axis=0).max():
                continue
            parts = ring[j:k + 1], ring[k:] + ring[:j + 1]
            worst = max(long(q) for q in parts)
            if (best is None or worst < best[0]) and all(_sees_all(X[q], None if w is None else w[q]) for q in parts):
                best = (worst, parts)
    if best is None or best[0] >= long(ring):
        return [ring]
    return [q for part in best[1] for q in _shorten(X, part, w)]


def _unfan(X, cells, border, w=None):
    """Slices of one cell that meet in a point like those of a cake become the cell again. (The mesher cuts a cell it
    cannot keep whole into pyramids; in the plane they are thin triangles, crossed at up to 78 degrees, and a run
    in time blew up on them.)"""
    at = {}
    for i, c in enumerate(cells):
        for a in c:
            at.setdefault(a, []).append(i)
    rim = {a for e in border for a in e}
    whole = 0
    for a, around in at.items():
        if a in rim or len(around) < 5 or any(len(cells[i]) != 3 for i in around):
            continue
        follow = {}
        for i in around:
            c = cells[i]
            k = c.index(a)
            follow[c[(k + 1) % 3]] = c[(k + 2) % 3]
        start = next(iter(follow))
        ring = [start]
        while follow.get(ring[-1], start) != start and len(ring) <= len(follow):
            ring.append(follow[ring[-1]])
        if len(ring) != len(around) or not _sees_all(X[ring], None if w is None else w[ring]):
            continue
        parts = _shorten(X, ring, w)
        for k, i in enumerate(around):
            cells[i] = parts[k] if k < len(parts) else []
        whole += 1
    return whole


def _measure(X, centre, e, w=None):
    """How bad each edge e[k] = (a, b, cell, neighbour or -1) is as a face: its skewness as checkMesh measures it; one
    crossed at more than STEEP degrees counts at least SKEW, and more the steeper. centre: of every cell."""
    e = np.asarray(e)
    A, B, c = X[e[:, 0]], X[e[:, 1]], centre[e[:, 2]]
    m, t = (A + B) / 2, B - A
    if w is not None:
        # (a side face of the wedge is higher where it is farther from the axis)
        wa, wb = w[e[:, 0]], w[e[:, 1]]
        m = m + t * ((wb - wa) / np.maximum(6 * (wa + wb), 1e-300))[:, None]
    nn = np.stack([t[:, 1], -t[:, 0]], 1) / np.maximum(np.hypot(*t.T), 1e-300)[:, None]
    wall = e[:, 3] < 0
    d = np.where(wall[:, None], nn * ((m - c) * nn).sum(1)[:, None], centre[e[:, 3]] - c)
    share = ((m - c) * nn).sum(1) / np.where(np.abs((d * nn).sum(1)) > 1e-300, (d * nn).sum(1), 1e-300)
    sv = (m - c) - share[:, None] * d
    ls = np.hypot(*sv.T)
    reach = np.maximum(np.abs((sv * (A - m)).sum(1)), np.abs((sv * (B - m)).sum(1))) / np.maximum(ls, 1e-300)
    skew = ls / np.maximum(np.maximum(0.2 * np.hypot(*d.T), reach), 1e-300)
    cross = (d * nn).sum(1) / np.maximum(np.hypot(*d.T), 1e-300)
    limit = np.cos(np.radians(STEEP))
    skew = np.where(wall | (cross >= limit), skew, np.maximum(skew, SKEW * (1 + limit - cross)))
    return skew if w is None else np.where(wa + wb > 0, skew, 0)       # (an edge on the axis is no face)


def _centre_of(X, c, w=None):
    return _polygon(X[c])[1] if w is None else _centre(X[c], w[c])


def _owners(cells):
    return {(a, b): i for i, c in enumerate(cells) for a, b in zip(c, c[1:] + c[:1])}


def _skewness(X, cells, border, w=None):
    """[(how bad, cell, neighbour or None)] of the edges above SKEW, worst first. w: the distances of the points
    from the axis, for a wedge"""
    own = _owners(cells)
    centre = np.array([_centre_of(X, c, w) if c else (0.0, 0.0) for c in cells])
    e = np.array([(a, b, i, own.get((b, a), -1)) for (a, b), i in own.items() if own.get((b, a), i + 1) > i or (b, a) not in own])
    skew = _measure(X, centre, e, w)
    bad = np.flatnonzero(skew > SKEW)
    return [(float(skew[i]), int(e[i, 2]), None if e[i, 3] < 0 else int(e[i, 3])) for i in bad[np.argsort(-skew[bad])]]


def _union(X, one, two, w=None):
    """Two cells as one, or None where that is no cell with a centre that sees every side"""
    gone = {(b, a) for a, b in zip(two, two[1:] + two[:1])}
    shared = {q for q in zip(one, one[1:] + one[:1]) if q in gone}
    back = {(b, a) for a, b in shared}
    follow = {}
    for q, out in ((one, shared), (two, back)):
        for a, b in zip(q, q[1:] + q[:1]):
            if (a, b) not in out:
                follow.setdefault(a, []).append(b)
    if not shared or any(len(v) != 1 for v in follow.values()):
        return None
    start = next(iter(follow))
    ring = [start]
    while follow[ring[-1]][0] != start:
        ring.append(follow[ring[-1]][0])
    if len(ring) != len(follow):                 # (two rings: the cells touch along more than one line)
        return None
    return ring if _sees_all(X[ring], None if w is None else w[ring]) else None


def _mend(X, cells, border, w=None):
    """A cell with a face above SKEW joins the neighbour with which the worst face round the two gets best, and only
    where it gets better: joined by its size alone, the cells along a flat wall grew into one long cell with
    worse faces than before."""
    own = _owners(cells)
    centre = np.array([_centre_of(X, c, w) for c in cells])

    def worst(q, change=None):
        """the worst face of the cells q; change: (ring, cells it takes the place of)"""
        e, mid = [], centre
        if change:
            ring, old = change
            mid = np.vstack([centre, _centre_of(X, ring, w)])
            new = len(cells)
            e = [(a, b, new, -1 if own.get((b, a)) is None else own[(b, a)]) for a, b in zip(ring, ring[1:] + ring[:1])]
        else:
            for i in q:
                c = cells[i]
                e += [(a, b, i, own.get((b, a), -1)) for a, b in zip(c, c[1:] + c[:1])]
        return float(_measure(X, mid, e, w).max())

    joined = 0
    for _ in range(10):
        before = joined
        touched = set()
        for _, i, j in _skewness(X, cells, border, w):
            if {i, j} & touched:
                continue
            best = None
            for k in (i, j):
                if k is None:
                    continue
                c = cells[k]
                for q in {own[(b, a)] for a, b in zip(c, c[1:] + c[:1]) if (b, a) in own}:
                    ring = _union(X, c, cells[q], w)
                    if ring is None:
                        continue
                    now = worst(None, (ring, (k, q)))
                    if now < worst((k, q)) - 1e-6 and (best is None or now < best[0]):
                        best = (now, k, q, ring)
            if best:
                _, k, q, ring = best
                for c in (cells[k], cells[q]):
                    for a, b in zip(c, c[1:] + c[:1]):
                        own.pop((a, b), None)
                cells[q], cells[k] = ring, []
                for a, b in zip(ring, ring[1:] + ring[:1]):
                    own[(a, b)] = q
                centre[q] = _centre_of(X, ring, w)
                joined += 1
                touched |= {i, j, k, q}
        if joined == before:
            break
    return joined


def _write(path, cls, name, lines, count, note=''):
    head = ('FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n%s    location    "constant/polyMesh";\n'
            '    object      %s;\n}\n\n%d\n(\n' % (cls, '    note        "%s";\n' % note if note else '', name, count))
    path.write_text(head + '\n'.join(lines) + '\n)\n')


def flatten(case, out, plane, kind='flat', thickness=None, axis_point=(0, 0, 0), axis=(1, 0, 0), angle=2.0):
    """Writes out/constant/polyMesh. -> what was made: {'cells', 'faces', 'points', 'kind', 'thickness' or
    'angle', 'patches': {name: faces}, 'removedPoints', 'joinedCells',
    'splitCells', 'wholeCells', 'droppedPatches'}"""
    if kind not in ('flat', 'round'):
        raise FlattenError('kind: flat or round')
    X, cells, border, (o, e1, e2, n), types, depth = cross_section(case, plane)
    keep = np.unique(np.concatenate([np.array(c) for c in cells]))
    onaxis, w = np.zeros(len(X), bool), None
    Y = o + X[:, :1] * e1 + X[:, 1:] * e2
    size = np.ptp(X, axis=0).max()
    if kind == 'round':
        if not 0 < angle <= 10:
            raise FlattenError('the angle of the wedge must be above 0 and at most 10 degrees (OpenFOAM assumes a '
                               'thin wedge); typical: 2 to 5')
        d = np.asarray(axis, float)
        if np.linalg.norm(d) < 1e-300:
            raise FlattenError('the axis has zero length')
        d /= np.linalg.norm(d)
        p0 = np.asarray(axis_point, float)
        if abs(d @ n) > 1e-6 or abs((p0 - o) @ n) > 1e-6 * size:
            raise FlattenError('the axis does not lie in the plane of patch "%s" (its plane: %.6g %.6g %.6g . x = %.6g)'
                               % (plane, *n, o @ n))
        side = np.cross(n, d)
        r = (Y - p0) @ side
        if r[keep].min() < -1e-6 * size and r[keep].max() > 1e-6 * size:
            raise FlattenError('the mesh lies on both sides of the axis; an axisymmetric case needs only one '
                               'half of the section, up to the axis')
        # on the axis: closer than a thousandth of the shortest edge there would be a sliver
        onaxis = np.abs(r) <= 1e-6 * size
        h = np.radians(angle) / 2
        foot = p0 + ((Y - p0) @ d)[:, None] * d
        rad = r[:, None] * side
        w = np.where(onaxis, 0, np.abs(r))
        lift = np.abs(r)[:, None] * n
        # (every point turned about the axis: it keeps its distance from it, as with OpenFOAM's own extrudeMesh)
        up, down = foot + rad * np.cos(h) + lift * np.sin(h), foot + rad * np.cos(h) - lift * np.sin(h)
        up[onaxis] = down[onaxis] = foot[onaxis]
    else:
        thickness = float(thickness) if thickness else float(depth)
        if thickness <= 0:
            raise FlattenError('the thickness must be above 0')
        up, down = Y, Y - thickness * n
    removed = _tidy(X, cells, border) + _bends(X, cells, border)
    whole = _unfan(X, cells, border, w)
    cells = [c for c in cells if c]
    cut = _split(X, cells, w)
    joined = _mend(X, cells, border, w)
    if whole or joined:
        cells = [c for c in cells if c]
        removed += _tidy(X, cells, border)
    keep = np.unique(np.concatenate([np.array(c) for c in cells]))
    # points: every one on the plane "up", then the others of "down"
    iu = np.full(len(X), -1, np.int64)
    iu[keep] = np.arange(len(keep))
    other = keep[~onaxis[keep]]
    dn = iu.copy()
    dn[other] = len(keep) + np.arange(len(other))
    pts = np.vstack([up[keep], down[other]])

    def quad(a, b):
        """the face of edge a -> b of an anticlockwise cell, normal out of the cell"""
        f = [iu[b], iu[a], dn[a], dn[b]]
        g = [v for i, v in enumerate(f) if v != f[i - 1]]
        return g if len(g) > 2 else None

    owner_of = {}
    for i, c in enumerate(cells):
        for a, b in zip(c, c[1:] + c[:1]):
            owner_of[(a, b)] = i
    inner = []
    for (a, b), i in owner_of.items():
        j = owner_of.get((b, a))
        if j is not None and i < j:
            f = quad(a, b)
            if f:
                inner.append((i, j, f))
    inner.sort(key=lambda q: (q[0], q[1]))
    sides = {}
    for (a, b), name in border.items():
        f = quad(a, b)
        if f:
            sides.setdefault(name, []).append((owner_of[(a, b)], f))
    faces, owner, neigh, bnd = [q[2] for q in inner], [q[0] for q in inner], [q[1] for q in inner], []
    for name, t in types.items():
        if name in sides:
            q = sorted(sides[name], key=lambda s: s[0])
            bnd.append((name, t, len(faces), len(q)))
            faces += [f for _, f in q]
            owner += [i for i, _ in q]
    taken = {q[0] for q in bnd}

    def free(name):
        k = name
        while k in taken:
            k += '_plane'
        taken.add(k)
        return k

    t = 'wedge' if kind == 'round' else 'empty'
    for name, idx, turn in ((free('front'), iu, False), (free('back'), dn, True)):
        bnd.append((name, t, len(faces), len(cells)))
        for i, c in enumerate(cells):
            f = [int(idx[a]) for a in c]
            faces.append(f[::-1] if turn else f)
            owner.append(i)
    out = Path(out)
    mesh = out / 'constant' / 'polyMesh'
    mesh.mkdir(parents=True, exist_ok=True)
    for f in mesh.iterdir():
        if f.is_file():
            f.unlink()
    note = 'nPoints:%d  nCells:%d  nFaces:%d  nInternalFaces:%d' % (len(pts), len(cells), len(faces), len(inner))
    _write(mesh / 'points', 'vectorField', 'points', ['(%.12g %.12g %.12g)' % tuple(p) for p in pts], len(pts))
    _write(mesh / 'faces', 'faceList', 'faces', ['%d(%s)' % (len(f), ' '.join(map(str, f))) for f in faces], len(faces))
    _write(mesh / 'owner', 'labelList', 'owner', list(map(str, owner)), len(owner), note)
    _write(mesh / 'neighbour', 'labelList', 'neighbour', list(map(str, neigh)), len(neigh), note)
    _write(mesh / 'boundary', 'polyBoundaryMesh', 'boundary',
           ['    %s\n    {\n        type            %s;\n        nFaces          %d;\n        startFace       %d;\n    }' % (q[0], q[1], q[3], q[2])
            for q in bnd], len(bnd))
    made = {'kind': kind, 'cells': len(cells), 'faces': len(faces), 'points': len(pts), 'removedPoints': removed, 'joinedCells': joined, 'splitCells': cut, 'wholeCells': whole,
            'patches': {q[0]: q[3] for q in bnd}, 'droppedPatches': [q for q in types if q not in {b[0] for b in bnd}]}
    made.update({'angle': angle} if kind == 'round' else {'thickness': thickness})
    return made


def main():
    ap = argparse.ArgumentParser(description='A mesh one cell thick, flat or round, from one side plane of a slab mesh')
    ap.add_argument('case')
    ap.add_argument('out')
    ap.add_argument('--plane', required=True)
    ap.add_argument('--kind', choices=('flat', 'round'), default='flat')
    ap.add_argument('--thickness', type=float)
    ap.add_argument('--axis-point', type=float, nargs=3, default=(0, 0, 0))
    ap.add_argument('--axis', type=float, nargs=3, default=(1, 0, 0))
    ap.add_argument('--angle', type=float, default=2.0)
    a = ap.parse_args()
    try:
        made = flatten(a.case, a.out, a.plane, a.kind, a.thickness, a.axis_point, a.axis, a.angle)
    except (FlattenError, OSError, ValueError) as e:
        sys.exit('flatten: %s' % e)
    print(json.dumps(made))


if __name__ == '__main__':
    main()
