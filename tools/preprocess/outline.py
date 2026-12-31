#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""A slab from an outline drawn as a table of lines, arcs, curves and circles, with a patch name per part: the shape
for a 2D mesh ("Extract 2D mesh") or for a thin model. Also ready-made outlines with their dimensions as inputs.

An outline is a list of rows, each a dict:
    kind   'start'   a new loop begins at x y (the first loop is the outside; a loop inside another one is a hole)
           'line'    straight on to x y
           'arc'     on to x y by the circle through the point u v
           'curve'   on to x y by a smooth curve (a cubic spline) through the points
           'points'  on to x y by straight pieces through the points
           'circle'  a whole circle about x y with radius r, a loop of its own
    patch  the name of this part of the wall of the slab
A loop that does not end at its start is closed by a straight line of its last patch.

    loops(rows, segments)      the loops as points, with the patch of every piece
    problems(rows, segments)   what stands in the way of a slab, in plain words
    slab(rows, ...)            points, triangles (with patch number), names and types
    read_table(text)           rows from a file of x y columns
    SHAPES, shape(id, values)  the ready-made outlines
"""
import math
import re

import numpy as np

SEGMENTS = 128                 # straight pieces of a full circle


class OutlineError(Exception):
    pass


def number(v, what):
    try:
        x = float(str(v).strip().replace(',', '.'))
    except ValueError:
        x = float('nan')
    if not math.isfinite(x):
        raise OutlineError('%s: give a number%s' % (what, '' if v in (None, '') else ', not "%s"' % v))
    return x


def point_list(v, what):
    """Points from a list of pairs or from text: x y per line (or separated by ;)."""
    if isinstance(v, str):
        v = [re.split(r'[\s,]+', q.strip()) for q in re.split(r'[;\n]', v) if q.strip()]
    out = []
    for q in v or []:
        if len(q) < 2:
            raise OutlineError('%s: every point needs x and y' % what)
        out.append((number(q[0], what), number(q[1], what)))
    return out


def arc(a, via, b, segments):
    """Points after a, up to and with b, on the circle through a, via and b."""
    (ax, ay), (mx, my), (bx, by) = a, via, b
    d = 2 * (ax * (my - by) + mx * (by - ay) + bx * (ay - my))
    size = max(math.dist(a, b), math.dist(a, via))
    if abs(d) < 1e-9 * size * size:
        return [tuple(b)]                                              # the three on one line: straight
    a2, m2, b2 = ax * ax + ay * ay, mx * mx + my * my, bx * bx + by * by
    cx = (a2 * (my - by) + m2 * (by - ay) + b2 * (ay - my)) / d
    cy = (a2 * (bx - mx) + m2 * (ax - bx) + b2 * (mx - ax)) / d
    r = math.hypot(ax - cx, ay - cy)
    t0, tm, t1 = (math.atan2(q[1] - cy, q[0] - cx) for q in (a, via, b))
    sweep, half = (t1 - t0) % (2 * math.pi), (tm - t0) % (2 * math.pi)
    if half > sweep:
        sweep -= 2 * math.pi                                           # the other way round
    n = max(2, int(math.ceil(abs(sweep) / (2 * math.pi) * segments - 1e-9)))
    return [(cx + r * math.cos(t0 + sweep * i / n), cy + r * math.sin(t0 + sweep * i / n)) for i in range(1, n)] + [tuple(b)]


def curve(points, segments):
    """Points after the first one on a smooth curve through all points; close together where it bends."""
    from scipy.interpolate import CubicSpline
    P = np.asarray(points, float)
    if len(P) < 3:
        return [tuple(q) for q in P[1:]]
    s = np.r_[0, np.cumsum(np.sqrt(np.linalg.norm(np.diff(P, axis=0), axis=1)))]      # (centripetal: no loops between uneven points)
    f = CubicSpline(s, P)
    out = []
    for i in range(len(P) - 1):
        t = np.linspace(s[i], s[i + 1], 65)
        d = f(t, 1)
        turn = np.abs(np.diff(np.unwrap(np.arctan2(d[:, 1], d[:, 0])))).sum()
        n = max(1, int(math.ceil(turn / (2 * math.pi) * segments)))
        out += [tuple(q) for q in f(np.linspace(s[i], s[i + 1], n + 1))[1:-1]] + [tuple(P[i + 1])]
    return out


def loops(rows, segments=SEGMENTS):
    """-> [{'xy': n x 2, 'patch': [name of the piece from point i to i + 1]}], each loop closed and without double points."""
    segments = int(min(max(8, number(segments, 'Pieces per circle')), 2000))
    out, cur, names = [], None, None
    last = 'walls'

    def finish():
        nonlocal cur, names
        if cur is None:
            return
        size = float(np.ptp(np.asarray(cur), axis=0).max()) if len(cur) > 1 else 0.0
        if math.dist(cur[0], cur[-1]) <= 1e-9 * size:
            cur = cur[:-1]
        else:
            names.append(names[-1] if names else last)
        xy, nm = [cur[0]], []
        for i in range(len(names)):                                    # double points out
            q = cur[(i + 1) % len(cur)]
            if math.dist(q, xy[-1]) > 1e-9 * size:
                xy.append(q)
                nm.append(names[i])
        if len(xy) > 1 and math.dist(xy[0], xy[-1]) <= 1e-9 * size:
            xy.pop()
        if len(xy) < 3:
            raise OutlineError('a loop needs at least three points')
        out.append({'xy': np.asarray(xy, float), 'patch': nm[:len(xy)]})
        cur = names = None

    for k, r in enumerate(rows or []):
        what = 'Row %d' % (k + 1)
        kind = str(r.get('kind') or '').strip()
        name = re.sub(r'[^A-Za-z0-9_.-]', '_', str(r.get('patch') or '').strip()) or last
        p = (number(r.get('x'), what + ', x'), number(r.get('y'), what + ', y'))
        if kind == 'circle':
            finish()
            R = number(r.get('r'), what + ', radius')
            if R <= 0:
                raise OutlineError('%s: the radius must be more than 0' % what)
            t = 2 * np.pi * np.arange(segments) / segments
            out.append({'xy': np.column_stack([p[0] + R * np.cos(t), p[1] + R * np.sin(t)]), 'patch': [name] * segments})
            last = name
            continue
        if kind == 'start':
            finish()
            cur, names = [p], []
            continue
        if cur is None:
            raise OutlineError('%s: a loop begins with a row "start"' % what)
        if kind == 'line':
            new = [p]
        elif kind == 'arc':
            new = arc(cur[-1], (number(r.get('u'), what + ', through x'), number(r.get('v'), what + ', through y')), p, segments)
        elif kind in ('curve', 'points'):
            via = [cur[-1]] + point_list(r.get('points'), what + ', points') + [p]
            via = [q for i, q in enumerate(via) if i == 0 or math.dist(q, via[i - 1]) > 0]
            new = curve(via, segments) if kind == 'curve' else via[1:]
        else:
            raise OutlineError('%s: "%s" is not a kind of row (start, line, arc, curve, points, circle)' % (what, kind))
        cur += [tuple(float(c) for c in q) for q in new]
        names += [name] * len(new)
        last = name
    finish()
    if not out:
        raise OutlineError('the outline is empty')
    return out


def area(xy):
    x, y = xy[:, 0], xy[:, 1]
    return 0.5 * float(np.sum(x * np.roll(y, -1) - y * np.roll(x, -1)))


def _inside(p, xy):
    a, b = xy, np.roll(xy, -1, axis=0)
    up = (a[:, 1] > p[1]) != (b[:, 1] > p[1])
    with np.errstate(divide='ignore', invalid='ignore'):
        x = a[:, 0] + (p[1] - a[:, 1]) * (b[:, 0] - a[:, 0]) / (b[:, 1] - a[:, 1])
    return bool(np.count_nonzero(up & (p[0] < x)) % 2)


def _crossing(L):
    """A point where the outline crosses or touches itself, or None."""
    A = np.vstack([q['xy'] for q in L])
    B = np.vstack([np.roll(q['xy'], -1, axis=0) for q in L])
    n = len(A)
    d = B - A
    tol = 1e-9
    k = np.arange(n)
    for i in range(n - 1):
        j = k[i + 1:]
        # pieces that share an end point are neighbours
        near = (A[j] == B[i]).all(1) | (B[j] == A[i]).all(1)
        r = A[j] - A[i]
        den = d[i, 0] * d[j, 1] - d[i, 1] * d[j, 0]
        with np.errstate(divide='ignore', invalid='ignore'):
            t = (r[:, 0] * d[j, 1] - r[:, 1] * d[j, 0]) / den
            u = (r[:, 0] * d[i, 1] - r[:, 1] * d[i, 0]) / den
        size = np.linalg.norm(d[i]) * np.linalg.norm(d[j], axis=1)
        hit = ~near & (np.abs(den) > 1e-12 * size) & (t > -tol) & (t < 1 + tol) & (u > -tol) & (u < 1 + tol)
        if hit.any():
            return A[i] + t[hit][0] * d[i]
    return None


def oriented(rows, segments=SEGMENTS):
    """The loops with the solid on their left: an outside counter-clockwise, a hole clockwise."""
    L = loops(rows, segments)
    c = _crossing(L)
    if c is not None:
        raise OutlineError('the outline crosses or touches itself at %.6g %.6g' % tuple(c))
    for i, q in enumerate(L):
        depth = sum(_inside(q['xy'][0], o['xy']) for j, o in enumerate(L) if j != i)
        q['hole'] = depth % 2 == 1
        if (area(q['xy']) > 0) == q['hole']:
            q['xy'] = q['xy'][::-1].copy()                             # piece i then runs from the old i + 1 to i
            q['patch'] = (q['patch'][::-1][1:] + q['patch'][::-1][:1])
    return L


def fill_loops(L):
    """Triangles of the inside of the oriented loops, by cutting off ears: exact in double precision whatever the sizes
    (a wing section with a sharp edge in a far field a hundred times as large). Numbers count through the loops."""
    P = np.vstack([q['xy'] for q in L])
    start = np.cumsum([0] + [len(q['xy']) for q in L])
    ring = [list(range(start[i], start[i + 1])) for i in range(len(L))]
    outside = [i for i, q in enumerate(L) if not q['hole']]

    def turn(a, b, c):
        return (P[b, 0] - P[a, 0]) * (P[c, 1] - P[a, 1]) - (P[b, 1] - P[a, 1]) * (P[c, 0] - P[a, 0])
    tris = []
    for o in outside:
        r = ring[o]
        # the holes of this body: inside it and in no smaller body that lies in it
        mine = [i for i, q in enumerate(L) if q['hole'] and _inside(q['xy'][0], L[o]['xy'])
                and not any(k != o and area(L[k]['xy']) < area(L[o]['xy']) and _inside(q['xy'][0], L[k]['xy']) for k in outside)]
        # each hole is joined to the outside by a cut, the one that reaches furthest to the right first
        for h in sorted(mine, key=lambda i: -L[i]['xy'][:, 0].max()):
            hr = ring[h]
            k = max(range(len(hr)), key=lambda i: P[hr[i], 0])
            m = P[hr[k]]
            A, B = P[r], P[r[1:] + r[:1]]
            with np.errstate(divide='ignore', invalid='ignore'):
                x = A[:, 0] + (m[1] - A[:, 1]) * (B[:, 0] - A[:, 0]) / (B[:, 1] - A[:, 1])
            ok = (A[:, 1] <= m[1]) & (B[:, 1] >= m[1]) & (A[:, 1] != B[:, 1]) & (x >= m[0])
            i = int(np.flatnonzero(ok)[np.argmin(x[ok])])
            hit = np.array([x[i], m[1]])
            j = i if A[i, 0] > B[i, 0] else (i + 1) % len(r)
            if hit[1] == A[i, 1]:
                j = i
            elif hit[1] == B[i, 1]:
                j = (i + 1) % len(r)
            q = P[r[j]]
            # corners of the outside within the triangle m, hit, q: the one nearest in angle is seen from m
            tri = [m, hit, q] if (hit[0] - m[0]) * (q[1] - m[1]) - (hit[1] - m[1]) * (q[0] - m[0]) > 0 else [m, q, hit]
            c = P[r]
            s = [(tri[(e + 1) % 3][0] - tri[e][0]) * (c[:, 1] - tri[e][1]) - (tri[(e + 1) % 3][1] - tri[e][1]) * (c[:, 0] - tri[e][0]) for e in range(3)]
            within = (s[0] >= 0) & (s[1] >= 0) & (s[2] >= 0) & (c[:, 0] > m[0])
            best = None
            for e in np.flatnonzero(within):
                a, b, d = r[e - 1], r[e], r[(e + 1) % len(r)]
                reflex = turn(a, b, d) <= 0
                if e != j and not reflex:
                    continue
                key = (abs(P[b, 1] - m[1]) / max(P[b, 0] - m[0], 1e-300), P[b, 0] - m[0])
                if best is None or key < best[0]:
                    best = (key, int(e))
            j = best[1] if best else j
            r = r[:j + 1] + hr[k:] + hr[:k + 1] + r[j:]
        # ears
        guard = 0
        i = 0
        while len(r) > 3:
            n = len(r)
            a, b, c = r[(i - 1) % n], r[i % n], r[(i + 1) % n]
            t = turn(a, b, c)
            ear = t > 0
            if ear:
                Q = P[r]
                s1 = (P[b, 0] - P[a, 0]) * (Q[:, 1] - P[a, 1]) - (P[b, 1] - P[a, 1]) * (Q[:, 0] - P[a, 0])
                s2 = (P[c, 0] - P[b, 0]) * (Q[:, 1] - P[b, 1]) - (P[c, 1] - P[b, 1]) * (Q[:, 0] - P[b, 0])
                s3 = (P[a, 0] - P[c, 0]) * (Q[:, 1] - P[c, 1]) - (P[a, 1] - P[c, 1]) * (Q[:, 0] - P[c, 0])
                corner = (Q == P[a]).all(1) | (Q == P[b]).all(1) | (Q == P[c]).all(1)
                ear = not ((s1 >= 0) & (s2 >= 0) & (s3 >= 0) & ~corner).any()
            if ear:
                tris.append((a, b, c))
                r.pop(i % n)
                guard = 0
                i += 1                                                # not the next corner: a fan of slivers from one point
            else:
                guard += 1
                i += 1
                if guard > n:
                    # only corners on straight lines are left: such a one goes without a triangle being lost
                    raise OutlineError('the inside of the outline could not be filled: look for parts that touch or lie on each other')
            i %= len(r)
        tris.append(tuple(r))
    return np.asarray(tris, np.int64)


def _whole(cap, nxt):
    """Is every edge of these triangles shared by two, but for those of the outline, each used once?"""
    e = np.sort(np.vstack([cap[:, [0, 1]], cap[:, [1, 2]], cap[:, [2, 0]]]), axis=1)
    u, n = np.unique(e, axis=0, return_counts=True)
    rim = np.unique(np.sort(np.column_stack([np.arange(len(nxt)), nxt]), axis=1), axis=0)
    return bool((n <= 2).all()) and np.array_equal(u[n == 1], rim)


def on_axis(L, name='axis', tol=1e-9):
    """The straight edges of the patch 'axis': (point, direction), or None."""
    for q in L:
        i = [k for k, n in enumerate(q['patch']) if n == name]
        if i:
            a, b = q['xy'][i[0]], q['xy'][(i[0] + 1) % len(q['xy'])]
            d = (b - a) / np.linalg.norm(b - a)
            return a, d * (1 if d[np.argmax(np.abs(d))] > 0 else -1)
    return None


def patch_type(name):
    n = name.lower()
    if n == 'axis' or 'symm' in n or n in ('back', 'front'):
        return 'symmetryPlane'
    return 'patch' if re.search(r'inlet|outlet|farfield|far_field|freestream|atmosphere|open|period|cyclic|^side', n) else 'wall'


PLANES = {'xy': ((1, 0, 0), (0, 1, 0), (0, 0, 1)), 'xz': ((1, 0, 0), (0, 0, 1), (0, 1, 0)), 'yz': ((0, 1, 0), (0, 0, 1), (1, 0, 0))}


def suggested_thickness(L):
    lo, hi = np.min([q['xy'].min(0) for q in L], axis=0), np.max([q['xy'].max(0) for q in L], axis=0)
    return float('%.1g' % (float((hi - lo).min()) / 5.0))


def slab(rows, fill, thickness=None, plane='xy', place=0.0, segments=SEGMENTS, back='back', front='front'):
    """The closed surface of the slab: points, triangles with their patch number, names, types, and what was made.
    fill: Model._fill_segments (triangles of a flat region with holes)."""
    L = oriented(rows, segments)
    t = number(thickness, 'Thickness') if thickness not in (None, '', 0) else suggested_thickness(L)
    if t <= 0:
        raise OutlineError('the thickness must be more than 0')
    if plane not in PLANES:
        raise OutlineError('the outline lies in the plane xy, xz or yz')
    xy = np.vstack([q['xy'] for q in L])
    nxt, names, piece = [], [], []
    for q in L:
        n0, n = len(nxt), len(q['xy'])
        nxt += [n0 + (i + 1) % n for i in range(n)]
        for nm in q['patch']:
            if nm in (back, front):
                raise OutlineError('the names %s and %s are for the two flat sides of the slab' % (back, front))
            if nm not in names:
                names.append(nm)
            piece.append(names.index(nm))
    n = len(xy)
    # the strips along the edge are divided in depth so that their triangles do not get thinner than 1 : 20
    short = float(np.median(np.linalg.norm(xy[nxt] - xy, axis=1)))
    nz = int(min(max(1, math.ceil(t / (20 * short))), 16))
    flat = np.column_stack([xy, np.zeros(n)])
    cap = np.asarray(fill(flat, [(i, nxt[i]) for i in range(n)], normal=(0, 0, 1)), np.int64)
    if not _whole(cap, nxt):
        cap = fill_loops(L)                                            # (its tolerance is a share of the size: it left out points at a sharp edge)
    e1, e2 = xy[cap[:, 1]] - xy[cap[:, 0]], xy[cap[:, 2]] - xy[cap[:, 0]]
    a2 = e1[:, 0] * e2[:, 1] - e1[:, 1] * e2[:, 0]
    want = sum(area(q['xy']) for q in L)
    if abs(0.5 * np.abs(a2).sum() - want) > 1e-6 * want:
        raise OutlineError('the inside of the outline could not be filled (area %.6g instead of %.6g): look for parts that touch' % (0.5 * np.abs(a2).sum(), want))
    cap[a2 < 0] = cap[a2 < 0][:, [0, 2, 1]]                            # all facing +normal
    U, W, N = (np.asarray(q, float) for q in PLANES[plane])
    P = np.vstack([xy @ np.stack([U, W]) + N * (number(place, 'Place') + t * j / nz) for j in range(nz + 1)])
    T = []
    for j in range(nz):
        for i in range(n):
            a, b = j * n + i, j * n + nxt[i]
            T += [(a, b, b + n, piece[i]), (a, b + n, a + n, piece[i])]
    ib, jf = len(names), len(names) + 1
    names = names + [back, front]
    T += [(q[0], q[2], q[1], ib) for q in cap] + [(nz * n + q[0], nz * n + q[1], nz * n + q[2], jf) for q in cap]
    T = np.asarray(T, np.int64)
    if np.dot(np.cross(U, W), N) < 0:
        T[:, [1, 2]] = T[:, [2, 1]]
    ax = on_axis(L)
    if not _whole(cap, nxt):
        raise OutlineError('the inside of the outline could not be filled without gaps')
    out = {'thickness': t, 'area': want, 'loops': len(L), 'holes': sum(q['hole'] for q in L), 'shortest': float(np.linalg.norm(xy[nxt] - xy, axis=1).min())}
    if ax is not None:
        out['axis'] = {'point': [float(v) for v in ax[0] @ np.stack([U, W]) + N * float(place)], 'direction': [float(v) for v in ax[1] @ np.stack([U, W])]}
    return P, T, names, [patch_type(q) for q in names], out


def read_table(text, patch='walls'):
    """Rows from a file of x y columns (airfoil files, tables): a line without numbers or an empty line starts a new
    loop; a third column that is a word is the patch name of the piece that ends there."""
    blocks, cur = [], []
    for line in text.replace('\t', ' ').splitlines():
        line = re.split(r'[#!%]|//', line)[0].strip()
        q = [w for w in re.split(r'[\s,;]+', line) if w]
        try:
            p = (float(q[0]), float(q[1]), q[2] if len(q) > 2 and re.match(r'[A-Za-z_]', q[2]) else None)
        except (IndexError, ValueError):
            if cur:
                blocks.append(cur)
            cur = []
            continue
        cur.append(p)
    if cur:
        blocks.append(cur)
    blocks = [b for b in blocks if len(b) > 2]
    if not blocks:
        raise OutlineError('no table of x y columns was found in the file')
    # an airfoil in two halves, each from the nose to the trailing edge (the Lednicer form): one loop
    if len(blocks) == 2 and math.dist(blocks[0][0][:2], blocks[1][0][:2]) < 1e-6 and abs(blocks[0][-1][0] - blocks[1][-1][0]) < 1e-3:
        blocks = [blocks[0][::-1] + blocks[1][1:]]
    rows = []
    for b in blocks:
        rows.append({'kind': 'start', 'x': b[0][0], 'y': b[0][1]})
        if any(q[2] for q in b):
            rows += [{'kind': 'line', 'x': q[0], 'y': q[1], 'patch': q[2] or patch} for q in b[1:]]
        else:
            rows.append({'kind': 'points', 'x': b[-1][0], 'y': b[-1][1], 'points': [list(q[:2]) for q in b[1:-1]], 'patch': patch})
    return rows


# ---- ready-made outlines ---------------------------------------------------------------------------------------------
def F(path, label, value, help='', unit='m', kind='number', **more):
    return dict(path=path, label=label, value=value, help=help, unit=unit, type=kind, **more)


def _row(kind, x, y, patch='', **more):
    return dict(kind=kind, x=float(x), y=float(y), patch=patch, **more)


def _poly(points):
    """Rows of a loop of straight lines from ((x, y), patch of the piece that ends there)."""
    (x0, y0), _ = points[-1]
    return [_row('start', x0, y0)] + [_row('line', q[0], q[1], nm) for q, nm in points]


def _need(ok, text):
    if not ok:
        raise OutlineError(text)


def ball(v):
    R, up, down, H = v['radius'], v['upstream'], v['downstream'], v['tube']
    _need(0 < R < H, 'the tube must be wider than the ball')
    _need(up > R and down > R, 'the distances to the inlet and the outlet are from the middle of the ball: more than its radius')
    return [_row('start', -up, 0), _row('line', -R, 0, 'axis'), _row('arc', R, 0, 'ball', u=0.0, v=R), _row('line', down, 0, 'axis'),
            _row('line', down, H, 'outlet'), _row('line', -up, H, 'farfield'), _row('line', -up, 0, 'inlet')]


def pipe(v):
    L, R = v['length'], v['radius']
    _need(L > 0 and R > 0, 'the length and the radius must be more than 0')
    return _poly([((L, 0), 'axis'), ((L, R), 'outlet'), ((0, R), 'wall'), ((0, 0), 'inlet')])


def channel(v):
    L, H, x, y, D = v['length'], v['height'], v['x'], v['y'], v['diameter']
    _need(D > 0 and D / 2 < y < H - D / 2 and D / 2 < x < L - D / 2, 'the cylinder must lie inside the channel')
    return _poly([((L, 0), 'walls'), ((L, H), 'outlet'), ((0, H), 'walls'), ((0, 0), 'inlet')]) + [_row('circle', x, y, 'cylinder', r=D / 2)]


def annulus(v):
    r1, r2, a0, sweep = v['inner'], v['outer'], math.radians(v['from']), math.radians(v['sweep'])
    _need(0 < r1 < r2, 'the outer radius must be larger than the inner one')
    if v['sweep'] >= 360:
        return [_row('circle', 0, 0, 'outer', r=r2), _row('circle', 0, 0, 'inner', r=r1)]
    _need(sweep > 0, 'the angle must be more than 0')
    p = lambda r, t: (r * math.cos(t), r * math.sin(t))
    a, m, b = a0, a0 + sweep / 2, a0 + sweep
    return [_row('start', *p(r1, a)), _row('line', *p(r2, a), 'side1'), _row('arc', *p(r2, b), 'outer', u=p(r2, m)[0], v=p(r2, m)[1]),
            _row('line', *p(r1, b), 'side2'), _row('arc', *p(r1, a), 'inner', u=p(r1, m)[0], v=p(r1, m)[1])]


def naca(v):
    from surface import Model, OpError
    try:
        xy, _, base = Model.naca4_outline(v['code'], v['chord'], int(v['points']), v['edge'] == 'blunt')
    except OpError as e:
        raise OutlineError(str(e))
    c, t = v['chord'], math.radians(-v['alpha'])
    q = xy - [0.25 * c, 0]
    xy = np.stack([q[:, 0] * math.cos(t) - q[:, 1] * math.sin(t) + 0.25 * c, q[:, 0] * math.sin(t) + q[:, 1] * math.cos(t)], 1)
    wing = [_row('start', *xy[0]), dict(_row('points', *xy[-1], 'airfoil'), points=[[float(a) for a in p] for p in xy[1:-1]])]
    wing.append(_row('line', *xy[0], 'base' if base else 'airfoil'))
    if v['domain'] == 'circle':
        _need(v['far'] > c, 'the far field must be larger than the chord')
        return [_row('circle', 0.5 * c, 0, 'farfield', r=v['far'])] + wing
    up, down, H = v['upstream'], v['downstream'], v['height']
    _need(up > 0 and down > c and H > c * math.sin(abs(t)), 'the tunnel must be larger than the section')
    return _poly([((down, -H / 2), 'walls'), ((down, H / 2), 'outlet'), ((-up, H / 2), 'walls'), ((-up, -H / 2), 'inlet')]) + wing


def ramp(v):
    a, L, up, down, H = math.radians(v['angle']), v['length'], v['upstream'], v['downstream'], v['height']
    _need(0 < v['angle'] < 80 and L > 0 and up > 0 and down >= 0, 'give an angle between 0 and 80 degrees and lengths of more than 0')
    h = L * math.tan(a)
    _need(H > h, 'the top must be higher than the end of the ramp (%.4g m)' % h)
    first = {'wall': 'wall', 'symmetry': 'symmetry', 'axis': 'axis'}[v['before']]
    pts = [((0, 0), first), ((L, h), 'ramp')] + ([((L + down, h), 'ramp')] if down else [])
    return _poly(pts + [((L + down, H), 'outlet'), ((-up, H), 'top'), ((-up, 0), 'inlet')])


def nozzle(v):
    p = point_list(v['table'], 'Table')
    _need(len(p) > 1 and all(b[0] > a[0] for a, b in zip(p, p[1:])), 'the table needs at least two rows, with x rising')
    _need(min(q[1] for q in p) > 0, 'the radius must be more than 0 everywhere')
    (x0, r0), (x1, r1) = p[0], p[-1]
    return [_row('start', x0, 0), _row('line', x1, 0, 'axis'), _row('line', x1, r1, 'outlet'),
            dict(_row('curve' if v['smooth'] else 'points', x0, r0, 'wall'), points=[list(q) for q in p[1:-1]][::-1]), _row('line', x0, 0, 'inlet')]


def orifice(v):
    R, r, t, up, down = v['pipe'], v['hole'], v['plate'], v['upstream'], v['downstream']
    _need(0 < r < R and t > 0 and up > 0 and down > t, 'the hole must be smaller than the pipe, and all lengths more than 0')
    return _poly([((down, 0), 'axis'), ((down, R), 'outlet'), ((t, R), 'wall'), ((t, r), 'plate'), ((0, r), 'plate'), ((0, R), 'plate'), ((-up, R), 'wall'), ((-up, 0), 'inlet')])


def plate(v):
    r, L, up, down, H = v['nose'], v['length'], v['upstream'], v['downstream'], v['height']
    _need(0 < r < H and L > r and up > 0 and down >= 0, 'the plate must be longer than its nose radius and thinner than the domain')
    s = math.sqrt(0.5)
    rows = [_row('start', -up, 0), _row('line', 0, 0, 'symmetry'), _row('arc', r, r, 'plate', u=r - r * s, v=r * s), _row('line', L, r, 'plate')]
    if down:
        rows += [_row('line', L, 0, 'plate'), _row('line', L + down, 0, 'symmetry')]
    return rows + [_row('line', L + down, H, 'outlet'), _row('line', -up, H, 'farfield'), _row('line', -up, 0, 'inlet')]


def step(v):
    h, H, up, down = v['step'], v['inlet'], v['upstream'], v['downstream']
    _need(min(h, H, up, down) > 0, 'all lengths must be more than 0')
    return _poly([((0, h), 'wall'), ((0, 0), 'wall'), ((down, 0), 'wall'), ((down, h + H), 'outlet'), ((-up, h + H), 'top'), ((-up, h), 'inlet')])


SHAPES = {
    'ball': dict(title='Ball in a round tube (half section)', make=ball, kind='round', fields=[
        F('radius', 'Radius of the ball', 0.5), F('upstream', 'Inlet before the middle', 10.0, 'Usual: 10 diameters or more; at low Reynolds numbers 20 and more.'),
        F('downstream', 'Outlet behind the middle', 20.0), F('tube', 'Radius of the tube', 10.0, 'The outer edge (patch farfield). 10 diameters: the edge makes the drag about 1 % larger at a Reynolds number of 100.')]),
    'pipe': dict(title='Pipe (half section)', make=pipe, kind='round', fields=[F('length', 'Length', 1.0), F('radius', 'Radius', 0.05)]),
    'channel': dict(title='Cylinder in a channel', make=channel, kind='flat', fields=[
        F('length', 'Length of the channel', 2.2), F('height', 'Height of the channel', 0.41), F('diameter', 'Diameter of the cylinder', 0.1),
        F('x', 'Its middle from the inlet', 0.2), F('y', 'Its middle above the floor', 0.2, 'The values given are those of the benchmark of Schäfer and Turek.')]),
    'annulus': dict(title='Annulus or a sector of it', make=annulus, kind='flat', fields=[
        F('inner', 'Inner radius', 0.5), F('outer', 'Outer radius', 1.0), F('from', 'Begins at', 0.0, unit='degrees'), F('sweep', 'Angle', 90.0, '360: the whole ring.', unit='degrees')]),
    'naca': dict(title='NACA section', make=naca, kind='flat', thickness=lambda v: v['chord'] / 2, fields=[
        F('code', 'Section', '0012', 'Four digits: 0012 is symmetric and 12 % thick; 2412 has 2 % camber at 40 % of the chord.', unit='', kind='text'), F('chord', 'Chord', 1.0),
        F('alpha', 'Angle of attack', 0.0, 'Nose up. Leave 0 to turn the stream instead (one mesh for all angles).', unit='degrees'),
        F('points', 'Points per side', 160, unit='', kind='int'), F('edge', 'Trailing edge', 'sharp', unit='', kind='choice', options=[['sharp', 'Sharp'], ['blunt', 'Blunt']]),
        F('domain', 'Domain', 'circle', 'A circle for a wing in the open, a tunnel for one between walls.', unit='', kind='choice', options=[['circle', 'Circle about the wing'], ['tunnel', 'Tunnel']]),
        F('far', 'Radius of the far field', 50.0, 'Usual: 50 to 500 chords; at small angles the lift needs the distance.', when={'domain': 'circle'}),
        F('upstream', 'Tunnel before the nose', 5.0, when={'domain': 'tunnel'}), F('downstream', 'Tunnel behind the nose', 12.0, when={'domain': 'tunnel'}),
        F('height', 'Height of the tunnel', 6.0, when={'domain': 'tunnel'})]),
    'ramp': dict(title='Ramp, wedge or cone', make=ramp, kind='flat', fields=[
        F('angle', 'Angle', 15.0, unit='degrees'), F('length', 'Length of the ramp, along x', 1.0), F('upstream', 'Before the ramp', 0.5), F('downstream', 'Behind the ramp', 0.5, '0: the outlet stands at the end of the ramp.'),
        F('height', 'Height of the domain', 1.0),
        F('before', 'The floor before it', 'wall', 'Wall: a ramp in a channel. Symmetry: half of a wedge in the open. Axis: a cone, for a round mesh.', unit='', kind='choice',
          options=[['wall', 'Wall (a ramp)'], ['symmetry', 'Symmetry (half a wedge)'], ['axis', 'Axis (a cone)']])]),
    'nozzle': dict(title='Nozzle or diffuser from a table', make=nozzle, kind='round', fields=[
        F('table', 'x and radius, one pair per line', '0 0.05\n0.03 0.045\n0.06 0.03\n0.1 0.025\n0.15 0.03\n0.2 0.04', unit='', kind='code', rows=6),
        F('smooth', 'Smooth curve through the points', True, unit='', kind='bool')]),
    'orifice': dict(title='Orifice in a pipe (half section)', make=orifice, kind='round', fields=[
        F('pipe', 'Radius of the pipe', 0.05), F('hole', 'Radius of the hole', 0.025), F('plate', 'Thickness of the plate', 0.005), F('upstream', 'Before the plate', 0.25), F('downstream', 'Behind the front of the plate', 0.75)]),
    'plate': dict(title='Flat plate with a round nose (half section)', make=plate, kind='flat', fields=[
        F('nose', 'Radius of the nose', 0.01, 'Half the thickness of the plate.'), F('length', 'Length of the plate', 1.5), F('upstream', 'Inlet before the nose', 0.5), F('downstream', 'Behind the plate', 0.0, '0: the outlet stands at the end of the plate.'),
        F('height', 'Height of the domain', 0.5)]),
    'step': dict(title='Backward-facing step', make=step, kind='flat', fields=[
        F('step', 'Height of the step', 0.5), F('inlet', 'Height of the inlet channel', 0.5), F('upstream', 'Before the step', 2.0), F('downstream', 'Behind the step', 15.0)]),
}


def catalogue():
    return [dict(id=k, title=s['title'], kind=s['kind'], fields=s['fields']) for k, s in SHAPES.items()]


def shape(sid, values=None):
    """Rows of a ready-made outline, and its usual thickness where that is not a share of its size (or None)."""
    if sid not in SHAPES:
        raise OutlineError('there is no ready-made outline "%s"' % sid)
    v = {}
    for f in SHAPES[sid]['fields']:
        x = (values or {}).get(f['path'], f['value'])
        if f['type'] == 'number':
            x = number(x, f['label'])
        elif f['type'] == 'int':
            x = int(round(number(x, f['label'])))
        elif f['type'] == 'bool':
            x = x in (True, 'true', '1', 1)
        elif f['type'] == 'choice' and x not in [o[0] for o in f['options']]:
            raise OutlineError('%s: choose one of %s' % (f['label'], ', '.join(o[1] for o in f['options'])))
        v[f['path']] = x
    return SHAPES[sid]['make'](v), SHAPES[sid].get('thickness', lambda v: None)(v)


def preview(rows, segments=SEGMENTS):
    """For the page: the loops to draw, and what is wrong, as far as it can be drawn."""
    try:
        L = loops(rows, segments)
    except OutlineError as e:
        # what can be drawn up to the row that is not right yet
        for n in range(len(rows or []) - 1, 1, -1):
            try:
                return dict(problem=str(e), loops=[dict(xy=q['xy'].tolist(), patch=q['patch'], hole=False) for q in loops(rows[:n], segments)])
            except OutlineError:
                continue
        return dict(problem=str(e), loops=[])
    out = dict(problem='', thickness=suggested_thickness(L))
    try:
        L = oriented(rows, segments)
        out['area'] = sum(area(q['xy']) for q in L)
    except OutlineError as e:
        out['problem'] = str(e)
    out['loops'] = [dict(xy=q['xy'].tolist(), patch=q['patch'], hole=bool(q.get('hole'))) for q in L]
    out['types'] = {n: patch_type(n) for q in L for n in q['patch']}
    return out
