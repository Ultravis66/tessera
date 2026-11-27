# SPDX-License-Identifier: GPL-3.0-or-later
"""Closed, patch-named surfaces for the validation cases, written as .fms (patch types included).

    revolve(x, r, n)            a body of revolution about the x axis: wall, inlet (x min), outlet (x max)
    box_with_body(lo, hi, body) a box domain (six named faces) around a closed body (its own patch)
    sphere(centre, radius)      a closed sphere, as a body
    slab_with_cylinder(...)     a thin box with a cylinder through it (2D flows on a 3D mesher)
    ribbon(lines, thickness)    2D outlines extruded along z without end faces: for the 2D mesher

All builders return (points, triangles, region per triangle, patches [{name, type}]).
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'preprocess'))
from surface import Model  # noqa: E402


def _fan(centre_idx, ring, flip=False):
    n = len(ring)
    t = np.stack([np.full(n, centre_idx), ring, np.roll(ring, -1)], axis=1)
    return t[:, [0, 2, 1]] if flip else t


def revolve(x, r, n=64, names=('wall', 'inlet', 'outlet')):
    """Profile r(x) revolved about the x axis; outward normals."""
    x, r = np.asarray(x, float), np.asarray(r, float)
    th = np.linspace(0, 2 * np.pi, n, endpoint=False)
    P = np.array([[xi, ri * np.cos(t), ri * np.sin(t)] for xi, ri in zip(x, r) for t in th])
    m = len(x)
    T, R = [], []
    for i in range(m - 1):
        a = np.arange(n) + i * n
        b = a + n
        a1, b1 = np.roll(a, -1), np.roll(b, -1)
        T += list(np.stack([a, b, b1], 1)) + list(np.stack([a, b1, a1], 1))
        R += [0] * (2 * n)
    c0, c1 = len(P), len(P) + 1
    P = np.vstack([P, [x[0], 0, 0], [x[-1], 0, 0]])
    T += list(_fan(c0, np.arange(n), flip=False))
    R += [1] * n
    T += list(_fan(c1, np.arange(n) + (m - 1) * n, flip=True))
    R += [2] * n
    pts, tris = P, np.array(T)
    # outward: the wall triangles must point away from the axis
    tc = pts[tris[R.index(0)]].mean(0)
    nrm = np.cross(pts[tris[0][1]] - pts[tris[0][0]], pts[tris[0][2]] - pts[tris[0][0]])
    if np.dot(nrm, [0, tc[1], tc[2]]) < 0:
        tris = tris[:, [0, 2, 1]]
    patches = [{'name': names[0], 'type': 'wall'}, {'name': names[1], 'type': 'patch'}, {'name': names[2], 'type': 'patch'}]
    return pts, tris, np.array(R), patches


def sphere(centre, radius, n=48, name='sphere'):
    m = Model(np.zeros((0, 3)), np.zeros((0, 3), np.int64), np.zeros(0, np.int64), [])
    m.apply('add_sphere', centre=list(centre), radius=radius, name=name, segments=n, type='wall')
    return m.P, m.T, m.R, m.patches


def box_with_body(lo, hi, body, faces=('inlet', 'outlet', 'side', 'side', 'side', 'side'), types=None):
    """Box from lo to hi with faces named (xMin, xMax, yMin, yMax, zMin, zMax), around a body."""
    m = Model(np.zeros((0, 3)), np.zeros((0, 3), np.int64), np.zeros(0, np.int64), [])
    m.apply('add_box', min=list(lo), max=list(hi), faces=list(faces), name='box')
    P, T, R, patches = body
    off = len(m.P)
    base = len(m.patches)
    m.P = np.vstack([m.P, P])
    m.T = np.vstack([m.T, np.asarray(T) + off])
    m.R = np.concatenate([m.R, np.asarray(R) + base])
    m.patches = m.patches + [dict(p) for p in patches]
    if types:
        for p in m.patches:
            if p['name'] in types:
                p['type'] = types[p['name']]
    return m.P, m.T, m.R, m.patches


def slab_with_cylinder(lo, hi, centre, radius, n=96, faces=('inlet', 'outlet', 'bottom', 'top'), body='cylinder',
                       side='front'):
    """A box thin in z with a circular hole along z: front/back faces are squares minus a circle.
    xMin, xMax, yMin, yMax faces get names from faces; both z faces are 'side' (symmetry)."""
    from scipy.spatial import Delaunay
    lo, hi, c = np.asarray(lo, float), np.asarray(hi, float), np.asarray(centre, float)
    th = np.linspace(0, 2 * np.pi, n, endpoint=False)
    circ = np.stack([c[0] + radius * np.cos(th), c[1] + radius * np.sin(th)], 1)
    # boundary points of the rectangle, spacing like the circle's, growing away from it
    h0 = 2 * np.pi * radius / n

    def edge(a, b):
        L = np.linalg.norm(b - a)
        k = max(2, int(np.ceil(L / (6 * h0))))
        return [a + (b - a) * s for s in np.linspace(0, 1, k, endpoint=False)]
    corners = [np.array([lo[0], lo[1]]), np.array([hi[0], lo[1]]), np.array([hi[0], hi[1]]), np.array([lo[0], hi[1]])]
    rect = np.array(sum([edge(corners[i], corners[(i + 1) % 4]) for i in range(4)], []))
    # interior points: rings around the cylinder, then a coarse grid
    inner = []
    rr, h = radius, h0
    while rr < 0.45 * min(hi[0] - lo[0], hi[1] - lo[1]):
        h *= 1.25
        rr += h
        k = max(8, int(2 * np.pi * rr / h))
        tt = np.linspace(0, 2 * np.pi, k, endpoint=False) + 0.5 * (len(inner) % 2) * 2 * np.pi / k
        ring = np.stack([c[0] + rr * np.cos(tt), c[1] + rr * np.sin(tt)], 1)
        inside = (ring[:, 0] > lo[0] + 0.5 * h) & (ring[:, 0] < hi[0] - 0.5 * h) & (ring[:, 1] > lo[1] + 0.5 * h) & (ring[:, 1] < hi[1] - 0.5 * h)
        inner.append(ring[inside])
    g = 6 * h0 * 1.5
    gx, gy = np.meshgrid(np.arange(lo[0] + g, hi[0] - g / 2, g), np.arange(lo[1] + g, hi[1] - g / 2, g))
    grid = np.stack([gx.ravel(), gy.ravel()], 1)
    grid = grid[np.linalg.norm(grid - c[:2], axis=1) > rr + g]
    pts2 = np.vstack([circ, rect] + inner + [grid])
    tri = Delaunay(pts2).simplices
    cen = pts2[tri].mean(1)
    tri = tri[np.linalg.norm(cen - c[:2], axis=1) > radius * 1.0001]
    # counter-clockwise in xy
    a, b, cc = pts2[tri[:, 0]], pts2[tri[:, 1]], pts2[tri[:, 2]]
    cw = ((b[:, 0] - a[:, 0]) * (cc[:, 1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (cc[:, 0] - a[:, 0])) < 0
    tri[cw] = tri[cw][:, [0, 2, 1]]
    N = len(pts2)
    P = np.vstack([np.c_[pts2, np.full(N, lo[2])], np.c_[pts2, np.full(N, hi[2])]])
    T = [tri[:, [0, 2, 1]], tri + N]          # back (z min) faces -z, front faces +z
    R = [np.full(len(tri), 4), np.full(len(tri), 4)]
    # side walls: rectangle edges and circle, as quads split in two
    def strip(idx, region, outward_ccw):
        i0 = np.asarray(idx)
        i1 = np.roll(i0, -1)
        q = np.stack([i0, i1, i1 + N], 1), np.stack([i0, i1 + N, i0 + N], 1)
        t = np.vstack(q)
        return (t if outward_ccw else t[:, [0, 2, 1]]), np.full(len(t), region)
    nc, nr = len(circ), len(rect)
    rect_idx = np.arange(nc, nc + nr)
    # which rectangle side each rect edge lies on
    side_of = []
    for i in range(nr):
        p0, p1 = pts2[rect_idx[i]], pts2[rect_idx[(i + 1) % nr]]
        mid = (p0 + p1) / 2
        d = [abs(mid[0] - lo[0]), abs(mid[0] - hi[0]), abs(mid[1] - lo[1]), abs(mid[1] - hi[1])]
        side_of.append(int(np.argmin(d)))
    for i in range(nr):
        i0, i1 = rect_idx[i], rect_idx[(i + 1) % nr]
        q = np.array([[i0, i1, i1 + N], [i0, i1 + N, i0 + N]])
        T.append(q)
        R.append(np.full(2, side_of[i]))
    tc, rc = strip(np.arange(nc), 5, outward_ccw=False)
    T.append(tc)
    R.append(rc)
    T, R = np.vstack(T), np.concatenate(R)
    patches = [{'name': faces[0], 'type': 'patch'}, {'name': faces[1], 'type': 'patch'}, {'name': faces[2], 'type': 'patch'},
               {'name': faces[3], 'type': 'patch'}, {'name': side, 'type': 'patch'}, {'name': body, 'type': 'wall'}]
    m = Model(P, T, R, patches)
    m._drop_empty_patches() if hasattr(m, '_drop_empty_patches') else None
    return m.P, m.T, m.R, m.patches


def _ear_clip(pts, idx):
    """Triangles of a simple polygon given as indices into pts (counter-clockwise)."""
    def area2(a, b, c):
        return (pts[b][0] - pts[a][0]) * (pts[c][1] - pts[a][1]) - (pts[b][1] - pts[a][1]) * (pts[c][0] - pts[a][0])

    def inside(a, b, c, q):
        return area2(a, b, q) > 1e-14 and area2(b, c, q) > 1e-14 and area2(c, a, q) > 1e-14
    v = list(idx)
    out = []
    guard = 0
    while len(v) > 3 and guard < 200000:
        guard += 1
        n = len(v)
        best = None
        for i in range(n):
            a, b, c = v[i - 1], v[i], v[(i + 1) % n]
            if area2(a, b, c) <= 1e-14:
                continue
            if any(inside(a, b, c, q) for q in v if q not in (a, b, c) and tuple(pts[q]) not in (tuple(pts[a]), tuple(pts[b]), tuple(pts[c]))):
                continue
            best = i
            break
        if best is None:                       # numerically flat remainder: drop a vertex
            best = min(range(n), key=lambda i: abs(area2(v[i - 1], v[i], v[(i + 1) % n])))
        else:
            out.append((v[best - 1], v[best], v[(best + 1) % n]))
        v.pop(best)
    if len(v) == 3 and abs(area2(*v)) > 1e-14:
        out.append(tuple(v))
    return out


def slab_with_body(lo, hi, outline, body_names, faces=('inlet', 'outlet', 'bottom', 'top'), side='front'):
    """A box thin in z with a body through it: the front and back faces are the rectangle minus
    the outline. outline: counter-clockwise (x, y) points of the body; body_names: one patch name
    per outline segment (segment i joins point i and i + 1), so a sharp edge can sit between
    two patches. xMin, xMax, yMin, yMax get names from faces; both z faces are `side`."""
    lo, hi = np.asarray(lo, float), np.asarray(hi, float)
    hole = [tuple(map(float, q)) for q in outline]
    nh = len(hole)
    k = max(range(nh), key=lambda i: hole[i][0])                 # rightmost point of the body
    yb = hole[k][1]
    rect = [(lo[0], lo[1]), (hi[0], lo[1]), (hi[0], yb), (hi[0], hi[1]), (lo[0], hi[1])]   # ccw, with the bridge point
    pts = rect + hole
    # one simple polygon: the rectangle up to the bridge point, round the hole clockwise, back
    loop = [0, 1, 2] + [5 + (k - j) % nh for j in range(nh)] + [5 + k, 2, 3, 4]
    tri = np.array(_ear_clip(pts, loop), np.int64)
    pts2 = np.array(pts)
    N = len(pts2)
    P = np.vstack([np.c_[pts2, np.full(N, lo[2])], np.c_[pts2, np.full(N, hi[2])]])
    names = list(faces) + [side]
    for n in body_names:
        if n not in names:
            names.append(n)
    T = [tri[:, [0, 2, 1]], tri + N]
    R = [np.full(len(tri), 4), np.full(len(tri), 4)]

    def quad(i0, i1, region):
        T.append(np.array([[i0, i1, i1 + N], [i0, i1 + N, i0 + N]]))
        R.append(np.full(2, region))
    quad(0, 1, 2)            # y min
    quad(1, 2, 1)            # x max, lower part
    quad(2, 3, 1)            # x max, upper part
    quad(3, 4, 3)            # y max
    quad(4, 0, 0)            # x min
    for i in range(nh):      # the body: normals out of the fluid (into the body)
        quad(5 + (i + 1) % nh, 5 + i, names.index(body_names[i]))
    patches = [{'name': n, 'type': 'wall' if n in body_names else 'patch'} for n in names]
    return P, np.vstack(T), np.concatenate(R), patches


def naca4(thickness=0.12, n=80, chord=1.0, alpha_deg=0.0, blunt=False):
    """Outline of a symmetric NACA 4-digit section with a sharp trailing edge, counter-clockwise
    from the trailing edge over the upper side; rotated nose-up by alpha about the quarter chord.
    blunt: the standard NACA definition instead (last coefficient -0.1015): a trailing edge
    0.25 % of the chord thick, closed by a flat base (the last edge, lower to upper).
    Returns (points, index of the leading-edge point)."""
    beta = np.linspace(0, np.pi, n + 1)
    x = 0.5 * (1 + np.cos(beta))                      # 1 -> 0
    a4 = -0.1015 if blunt else -0.1036
    yt = 5 * thickness * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x ** 2 + 0.2843 * x ** 3 + a4 * x ** 4)
    up = np.stack([x, yt], 1)
    if blunt:
        low = np.stack([x[::-1][1:], -yt[::-1][1:]], 1)          # to the trailing edge's lower corner
    else:
        low = np.stack([x[::-1][1:-1], -yt[::-1][1:-1]], 1)
    pts = np.vstack([up, low]) * chord
    a = np.radians(-alpha_deg)
    c, s_ = np.cos(a), np.sin(a)
    q = pts - [0.25 * chord, 0]
    pts = np.stack([q[:, 0] * c - q[:, 1] * s_, q[:, 0] * s_ + q[:, 1] * c], 1) + [0.25 * chord, 0]
    return pts, n


def ribbon(lines, thickness=1.0, walls=()):
    """The surface the 2D mesher (cartesian2DMesh) takes: outlines in the x-y plane, extruded
    from z = 0 to thickness, no end faces. lines: [(patch name, [(x, y), ...]), ...]; consecutive
    points of a line are joined; several lines may share a name. walls: names of type wall."""
    P, T, R, names = [], [], [], []
    for name, pts in lines:
        if name not in names:
            names.append(name)
        r = names.index(name)
        base = len(P)
        for x, y in pts:
            P.append((x, y, 0.0))
            P.append((x, y, thickness))
        for i in range(len(pts) - 1):
            a, b, c, d = base + 2 * i, base + 2 * i + 2, base + 2 * i + 3, base + 2 * i + 1
            T += [(a, b, c), (a, c, d)]
            R += [r, r]
    patches = [{'name': n, 'type': 'wall' if n in walls else 'patch'} for n in names]
    return np.array(P, float), np.array(T, np.int64), np.array(R, np.int64), patches


def line(p, q, n=8):
    """n + 1 points from p to q (several triangles along a long straight edge)."""
    return [(p[0] + (q[0] - p[0]) * i / n, p[1] + (q[1] - p[1]) * i / n) for i in range(n + 1)]


def write(surface, path, feature_angle=30):
    P, T, R, patches = surface
    m = Model(P, T, R, [dict(p) for p in patches])
    try:
        m.apply('weld', tolerance=1e-9)
    except Exception:
        pass
    m.write(path, feature_angle=feature_angle)
    return m.checks()


def extrude(poly, names, thickness, h=None, side='front', wall_names=()):
    """A 2D polygon (counter-clockwise, in xy) extruded along z from 0 to thickness.
    names[i] is the patch of the edge from poly[i] to poly[i+1]; both z faces are 'side'.
    Patches named in wall_names are walls; the others are 'patch'."""
    from scipy.spatial import Delaunay
    from matplotlib.path import Path as MPath
    poly = np.asarray(poly, float)
    n = len(poly)
    L = sum(np.linalg.norm(poly[(i + 1) % n] - poly[i]) for i in range(n))
    h = h or L / 400
    ring, ring_edge = [], []
    for i in range(n):
        a, b = poly[i], poly[(i + 1) % n]
        k = max(1, int(np.ceil(np.linalg.norm(b - a) / h)))
        for s in np.arange(k) / k:
            ring.append(a + (b - a) * s)
            ring_edge.append(i)
    ring = np.array(ring)
    lo, hi = poly.min(0), poly.max(0)
    g = 3 * h
    gx, gy = np.meshgrid(np.arange(lo[0], hi[0], g) + g / 2, np.arange(lo[1], hi[1], g) + g / 2)
    grid = np.stack([gx.ravel(), gy.ravel()], 1)
    path = MPath(poly)
    grid = grid[path.contains_points(grid, radius=-1.5 * g)]
    pts2 = np.vstack([ring, grid])
    tri = Delaunay(pts2).simplices
    tri = tri[path.contains_points(pts2[tri].mean(1))]
    a, b, c = pts2[tri[:, 0]], pts2[tri[:, 1]], pts2[tri[:, 2]]
    cw = ((b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0])) < 0
    tri[cw] = tri[cw][:, [0, 2, 1]]
    N = len(pts2)
    P = np.vstack([np.c_[pts2, np.zeros(N)], np.c_[pts2, np.full(N, thickness)]])
    uniq = []
    for nm in names:
        if nm not in uniq:
            uniq.append(nm)
    uniq.append(side)
    T, R = [tri[:, [0, 2, 1]], tri + N], [np.full(len(tri), uniq.index(side))] * 2
    m = len(ring)
    for i in range(m):
        i0, i1 = i, (i + 1) % m
        T.append(np.array([[i0, i1, i1 + N], [i0, i1 + N, i0 + N]]))
        R.append(np.full(2, uniq.index(names[ring_edge[i]])))
    T, R = np.vstack(T), np.concatenate(R)
    patches = [{'name': nm, 'type': 'wall' if nm in wall_names else 'patch'} for nm in uniq]
    return P, T, R, patches
