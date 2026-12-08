# SPDX-License-Identifier: GPL-3.0-or-later
"""Edge-case geometries for the mesher: small generated cases, each built round one thing that
is known to break Cartesian / cut-cell meshers (tangent bodies, gaps and plates thinner than a
cell, faces that coincide with grid planes, acute corners, features far smaller than a cell,
closed cavities, bad surface input, extreme sizes and offsets, long domains).

Every case is a flow domain (a box, patches xmin/xmax/ymin/ymax/zmin/zmax) with one or more
bodies in it (patch 'body', a wall), written as a multi-solid STL. `volume` is the exact
volume of the fluid where it is known (None where the input is deliberately defective or the
answer is a matter of choice); `expect` says what a good result looks like.

    CASES: {name: function() -> dict(solids=[(name, triangles)], bounds=(lo, hi), volume=..., expect=..., scale=...)}

Triangles are (a, b, c) triples of numpy points; orientation does not matter to the mesher.
"""
import numpy as np


# ---------------------------------------------------------------- primitives --
def box_tris(lo, hi):
    x0, y0, z0 = lo
    x1, y1, z1 = hi
    V = np.array([[x0, y0, z0], [x1, y0, z0], [x1, y1, z0], [x0, y1, z0],
                  [x0, y0, z1], [x1, y0, z1], [x1, y1, z1], [x0, y1, z1]], float)
    F = {'zmin': [0, 3, 2, 1], 'zmax': [4, 5, 6, 7], 'ymin': [0, 1, 5, 4], 'ymax': [3, 7, 6, 2],
         'xmin': [0, 4, 7, 3], 'xmax': [1, 2, 6, 5]}
    return {k: [(V[f[0]], V[f[i]], V[f[i + 1]]) for i in (1, 2)] for k, f in F.items()}


def domain(lo=(-1, -1, -1), hi=(1, 1, 1)):
    return [(k, t) for k, t in box_tris(lo, hi).items()]


def closed_box(lo, hi):
    return [t for ts in box_tris(lo, hi).values() for t in ts]


def sphere(centre, r, n=24):
    c = np.asarray(centre, float)
    tris = []
    th = np.linspace(0, np.pi, n // 2 + 1)
    ph = np.linspace(0, 2 * np.pi, n + 1)

    def p(i, j):
        return c + r * np.array([np.sin(th[i]) * np.cos(ph[j]), np.sin(th[i]) * np.sin(ph[j]), np.cos(th[i])])
    for i in range(n // 2):
        for j in range(n):
            a, b, d, e = p(i, j), p(i + 1, j), p(i + 1, j + 1), p(i, j + 1)
            if i > 0:
                tris.append((a, b, e))
            if i < n // 2 - 1:
                tris.append((b, d, e))
    return tris


def ellipsoid(centre, radii, n=32):
    c = np.asarray(centre, float)
    return [tuple(c + (q - c) * np.asarray(radii, float) for q in t) for t in sphere(centre, 1.0, n)]


def cylinder(p0, p1, r, n=32, caps=True):
    p0, p1 = np.asarray(p0, float), np.asarray(p1, float)
    ax = (p1 - p0) / np.linalg.norm(p1 - p0)
    u = np.cross(ax, [1, 0, 0] if abs(ax[0]) < 0.9 else [0, 1, 0])
    u /= np.linalg.norm(u)
    v = np.cross(ax, u)
    ring = [r * (np.cos(a) * u + np.sin(a) * v) for a in np.linspace(0, 2 * np.pi, n + 1)]
    tris = []
    for i in range(n):
        a, b = p0 + ring[i], p0 + ring[i + 1]
        c, d = p1 + ring[i], p1 + ring[i + 1]
        tris += [(a, b, d), (a, d, c)]
        if caps:
            tris += [(p0, b, a), (p1, c, d)]
    return tris


def cone(base, apex, r, n=32):
    base, apex = np.asarray(base, float), np.asarray(apex, float)
    ax = (apex - base) / np.linalg.norm(apex - base)
    u = np.cross(ax, [1, 0, 0] if abs(ax[0]) < 0.9 else [0, 1, 0])
    u /= np.linalg.norm(u)
    v = np.cross(ax, u)
    ring = [base + r * (np.cos(a) * u + np.sin(a) * v) for a in np.linspace(0, 2 * np.pi, n + 1)]
    tris = []
    for i in range(n):
        tris += [(ring[i], ring[i + 1], apex), (base, ring[i + 1], ring[i])]
    return tris


def torus(centre, R, r, n=40, m=16):
    c = np.asarray(centre, float)

    def p(i, j):
        a, b = 2 * np.pi * i / n, 2 * np.pi * j / m
        return c + np.array([(R + r * np.cos(b)) * np.cos(a), (R + r * np.cos(b)) * np.sin(a), r * np.sin(b)])
    tris = []
    for i in range(n):
        for j in range(m):
            a, b, d, e = p(i, j), p(i + 1, j), p(i + 1, j + 1), p(i, j + 1)
            tris += [(a, b, d), (a, d, e)]
    return tris


def extrude(outline, z0, z1, centre=None):
    """A closed polygon (list of (x, y), counter-clockwise) between z0 and z1. Its two ends are fans of triangles from
    `centre`, which has to see every corner of the outline from inside it (default: the mean of the corners, which
    does for a convex outline and for a star about its middle). From a point outside the outline the fan folds back
    over itself: triangles lying on one another and facing opposite ways, which is not the surface meant."""
    P = [np.array([x, y, 0.0]) for x, y in outline]
    c = sum(P) / len(P) if centre is None else np.array([centre[0], centre[1], 0.0])
    lo, hi = np.array([0, 0, z0]), np.array([0, 0, z1])
    tris = []
    for i in range(len(P)):
        a, b = P[i], P[(i + 1) % len(P)]
        tris += [(a + lo, b + lo, b + hi), (a + lo, b + hi, a + hi), (c + lo, b + lo, a + lo), (c + hi, a + hi, b + hi)]
    return tris


def rotate(tris, ay=0.0, az=0.0, ax=0.0, about=(0, 0, 0)):
    cy, sy, cz, sz, cx, sx = np.cos(ay), np.sin(ay), np.cos(az), np.sin(az), np.cos(ax), np.sin(ax)
    R = (np.array([[cz, -sz, 0], [sz, cz, 0], [0, 0, 1]]) @ np.array([[cy, 0, sy], [0, 1, 0], [-sy, 0, cy]])
         @ np.array([[1, 0, 0], [0, cx, -sx], [0, sx, cx]]))
    o = np.asarray(about, float)
    return [tuple(o + R @ (q - o) for q in t) for t in tris]


def transform(solids, scale=1.0, shift=(0, 0, 0)):
    s = np.asarray(shift, float)
    return [(n, [tuple(scale * q + s for q in t) for t in ts]) for n, ts in solids]


V_BOX = 8.0
SPH = lambda r: 4.0 / 3.0 * np.pi * r ** 3      # noqa: E731


def case(solids, volume, expect, lo=(-1, -1, -1), hi=(1, 1, 1), **more):
    """more: area = the wetted area of the body, where it is not simply the area of its triangles."""
    return dict(solids=solids, bounds=(np.array(lo, float), np.array(hi, float)), volume=volume, expect=expect, **more)


# --------------------------------------------------------------------- cases --
def sphere_plain():
    return case(domain() + [('body', sphere((0, 0, 0), 0.4))], V_BOX - SPH(0.4),
                'the reference: a sphere in a box')


def sphere_tangent_wall():
    return case(domain() + [('body', sphere((0, 0, -0.6), 0.4))], V_BOX - SPH(0.4),
                'a sphere that touches the floor in one point: no cells in the pinch, no hole in the floor')


def spheres_touching():
    return case(domain() + [('body', sphere((-0.3, 0, 0), 0.3) + sphere((0.3, 0, 0), 0.3))], V_BOX - 2 * SPH(0.3),
                'two spheres that touch in one point')


def spheres_thin_gap():
    return case(domain() + [('body', sphere((-0.305, 0, 0), 0.3) + sphere((0.305, 0, 0), 0.3))], V_BOX - 2 * SPH(0.3),
                'two spheres 0.01 apart (an eighth of a boundary cell): the gap closes or is meshed, but nothing is lost elsewhere')


def spheres_overlapping():
    d, r = 0.4, 0.3
    lens = np.pi * (2 * r - d) ** 2 * (d * d + 4 * d * r) / (12 * d)
    return case(domain() + [('body', sphere((-0.2, 0, 0), r) + sphere((0.2, 0, 0), r))], V_BOX - 2 * SPH(r) + lens,
                'two spheres that overlap (surfaces intersect, not trimmed): the union is the body',
                area=2 * (4 * np.pi * r * r - 2 * np.pi * r * (r - d / 2)))


def thin_plate():
    return case(domain() + [('body', closed_box((-0.5, -0.5, -0.004), (0.5, 0.5, 0.004)))], V_BOX - 0.008,
                'a plate a tenth of a boundary cell thick: it must not vanish or leak')


def thin_plate_tilted():
    return case(domain() + [('body', rotate(closed_box((-0.5, -0.5, -0.004), (0.5, 0.5, 0.004)), ay=0.3, az=0.2))], V_BOX - 0.008,
                'the same plate tilted against the grid')


def cube_on_grid():
    # the default cell size is diagonal/40 = 0.0866; these faces are chosen to lie on grid planes of
    # a grid of 0.1 and are aligned with the axes either way
    return case(domain() + [('body', closed_box((-0.4, -0.4, -0.4), (0.4, 0.4, 0.4)))], V_BOX - 0.512,
                'a cube with faces along the grid: cuts exactly in cell faces and edges')


def cube_rotated():
    return case(domain() + [('body', rotate(closed_box((-0.3, -0.3, -0.3), (0.3, 0.3, 0.3)), ay=np.pi / 4, az=np.pi / 5))],
                V_BOX - 0.216, 'a cube with every face and edge oblique to the grid')


def acute_notch():
    # a block with a V-notch of 10 degrees cut into it: a concave corner where two walls meet at 10 degrees on the flow side
    a = np.tan(np.radians(5.0)) * 0.6
    outline = [(-0.5, -0.4), (0.5, -0.4), (0.5, -a), (-0.1, 0.0), (0.5, a), (0.5, 0.4), (-0.5, 0.4)]
    area = 0.8 - 0.6 * a
    # (the ends are fanned from a point behind the tip: the mean of the corners lies in the notch itself)
    return case(domain() + [('body', extrude(outline, -0.4, 0.4, centre=(-0.3, 0.0)))], V_BOX - area * 0.8,
                'a notch whose walls meet at 10 degrees: the cells in the tip are slivers or missing, the rest is right')


def small_hole_in_plate():
    # a wall across the domain with a round hole half a default cell wide
    r = 0.022
    wall = closed_box((-0.05, -1, -1), (0.05, 1, 1))
    return case(domain() + [('body', wall + cylinder((-0.05, 0, 0), (0.05, 0, 0), r, 16, caps=False))], None,
                'a wall with a hole far smaller than the cells (and the hole given as a separate tube): defective input, must not crash')


def hollow_sphere():
    return case(domain() + [('body', sphere((0, 0, 0), 0.5) + sphere((0, 0, 0), 0.3))], V_BOX - SPH(0.5),
                'a shell with a closed cavity inside: only the outer flow region is meshed', area=4 * np.pi * 0.25)


def far_from_origin():
    return case(transform(domain() + [('body', sphere((0, 0, 0), 0.4))], shift=(1e5, -2e5, 3e5)), V_BOX - SPH(0.4),
                'the reference case 1e5 away from the origin: tolerances must be relative',
                lo=(1e5 - 1, -2e5 - 1, 3e5 - 1), hi=(1e5 + 1, -2e5 + 1, 3e5 + 1))


def tiny_scale():
    s = 1e-4
    return case(transform(domain() + [('body', sphere((0, 0, 0), 0.4))], scale=s), (V_BOX - SPH(0.4)) * s ** 3,
                'the reference case 0.2 mm across: no absolute tolerances', lo=(-s, -s, -s), hi=(s, s, s))


def huge_scale():
    s = 1e4
    return case(transform(domain() + [('body', sphere((0, 0, 0), 0.4))], scale=s), (V_BOX - SPH(0.4)) * s ** 3,
                'the reference case 20 km across', lo=(-s, -s, -s), hi=(s, s, s))


def long_pipe():
    # a square duct 100 x 1 x 1 with a cylinder across it; diagonal / 40 is 2.5 times the duct's width
    return case(domain((-50, -0.5, -0.5), (50, 0.5, 0.5)) + [('body', cylinder((0, 0, -0.5), (0, 0, 0.5), 0.15, 32, caps=False))],
                100.0 - np.pi * 0.15 ** 2, 'a domain 100 times longer than wide: the suggested cell size must fit the width',
                lo=(-50, -0.5, -0.5), hi=(50, 0.5, 0.5))


def body_through_boundary():
    # the sphere's cap past the outlet plane, 0.2 high, is outside the domain: the fluid loses the rest of the sphere, and
    # the body's wetted area is the sphere without that cap. (The case had no numbers once, and a mesh with cells inside
    # the sphere and past the outlet, 1.1 % too much volume and 3.6 times the wetted area, was judged good.)
    r, h = 0.3, 0.2
    cap = np.pi * h * h * (3 * r - h) / 3
    return case(domain() + [('body', sphere((0.9, 0, 0), r))], V_BOX - SPH(r) + cap,
                'a sphere that sticks out through the outlet (surfaces intersect, untrimmed): the part inside is cut away',
                area=4 * np.pi * r * r - 2 * np.pi * r * h)


def sphere_within_planes(r, a, k):
    """(volume, surface area) of the part of a sphere of radius r that lies within k planes at right angles (1, 2 or 3), each
    at the distance a < r from the centre: the part with x <= a, and y <= a, and z <= a. By slices at right angles to x: a
    slice is a disc of radius R = sqrt(r^2 - x^2) with the strips y > a and z > a cut off, and the sphere's area between
    two slices is r dx times the angle of the slice's rim that is left (Archimedes)."""
    n = 400000
    x = -r + (r + a) * (np.arange(n) + 0.5) / n
    R = np.sqrt(r * r - x * x)
    al = np.arccos(np.minimum(1.0, a / R))                  # half the angle of the rim past one line (0 where R <= a)
    s = np.sqrt(np.maximum(R * R - a * a, 0.0))
    seg = R * R * al - a * s                                # the disc past one line
    area, rim = np.pi * R * R, np.full(n, 2 * np.pi)
    if k >= 2:
        area, rim = area - seg, rim - 2 * al
    if k == 3:
        # past both lines: only where the corner (a, a) lies in the disc
        both = np.where(R > a * np.sqrt(2.0), 0.5 * R * R * (np.arcsin(np.minimum(1.0, s / R)) - np.arcsin(np.minimum(1.0, a / R))) - a * (s - a), 0.0)
        area, rim = area - seg + both, rim - 2 * al + np.maximum(0.0, 2 * al - np.pi / 2)
    dx = (r + a) / n
    return float(area.sum() * dx), float(r * rim.sum() * dx)


def body_through_edge():
    r = 0.3
    v, a = sphere_within_planes(r, 0.1, 2)
    return case(domain() + [('body', sphere((0.9, 0.9, 0), r))], V_BOX - v,
                'a sphere that sticks out through two boundaries and the edge between them (untrimmed)', area=a)


def body_through_corner():
    r = 0.3
    v, a = sphere_within_planes(r, 0.1, 3)
    return case(domain() + [('body', sphere((0.9, 0.9, 0.9), r))], V_BOX - v,
                'a sphere over a corner of the domain, the corner inside it (untrimmed)', area=a)


def bodies_through_boundaries():
    # two spheres through the outlet (caps 0.2 high) and one through the floor (cap 0.1 high)
    cap = lambda r, h: np.pi * h * h * (3 * r - h) / 3      # noqa: E731
    b = sphere((0.9, -0.45, 0), 0.3) + sphere((0.9, 0.45, 0), 0.3) + sphere((0, 0, -0.85), 0.25)
    return case(domain() + [('body', b)], V_BOX - 2 * (SPH(0.3) - cap(0.3, 0.2)) - (SPH(0.25) - cap(0.25, 0.1)),
                'three spheres that stick out, two through one boundary and one through another (untrimmed)',
                area=2 * (4 * np.pi * 0.09 - 2 * np.pi * 0.3 * 0.2) + 4 * np.pi * 0.0625 - 2 * np.pi * 0.25 * 0.1)


def poly_volume(tris):
    """The volume a closed set of triangles encloses."""
    return abs(sum(float(np.dot(a, np.cross(b, c))) for a, b, c in tris)) / 6.0


def body_through_curved_boundary():
    # a spherical domain of radius 1 (patch 'far') and a sphere of radius 0.3 with its centre 0.9 from the domain's: the
    # two cross in a circle, in the plane at x from the domain's centre. The fluid is the domain's sphere (as triangulated)
    # less the part of the body inside it: the lens of the two spheres, made of a cap of each.
    R, r, d = 1.0, 0.3, 0.9
    x = (d * d + R * R - r * r) / (2 * d)
    hR, hr = R - x, r - (d - x)                            # the caps' heights: the domain's inside the body, the body's inside the domain
    cap = lambda q, h: np.pi * h * h * (3 * q - h) / 3      # noqa: E731
    far = sphere((0, 0, 0), R, 48)
    return case([('far', far), ('body', sphere((d, 0, 0), r))], poly_volume(far) - cap(R, hR) - cap(r, hr),
                'a sphere that sticks out through a curved boundary (untrimmed): the part inside is cut away, nothing past the boundary',
                area=2 * np.pi * r * hr)


def bodies_chain_through_boundary():
    # sphere A sticks out through the outlet (its cap 0.2 high is outside), sphere B overlaps A and lies inside the domain:
    # the body is the union of the two, less A's cap past the outlet
    ra, rb, d = 0.3, 0.25, 0.35
    cap = lambda q, h: np.pi * h * h * (3 * q - h) / 3      # noqa: E731
    x = (d * d + ra * ra - rb * rb) / (2 * d)               # the plane where A and B cross, from A's centre
    ha, hb = ra - x, rb - (d - x)                           # the caps: A's inside B, B's inside A
    union = SPH(ra) + SPH(rb) - cap(ra, ha) - cap(rb, hb)
    b = sphere((0.9, 0, 0), ra) + sphere((0.9 - d, 0, 0), rb)
    return case(domain() + [('body', b)], V_BOX - union + cap(ra, 0.2),
                'a sphere through the outlet with a second sphere overlapping it inside the domain (untrimmed): the union, cut off at the outlet',
                area=4 * np.pi * ra * ra - 2 * np.pi * ra * 0.2 - 2 * np.pi * ra * ha + 4 * np.pi * rb * rb - 2 * np.pi * rb * hb)


def bodies_chain_through_curved_boundary():
    # the two spheres of bodies_chain_through_boundary in the spherical domain of body_through_curved_boundary: A crosses
    # the domain's sphere, B overlaps A and lies inside the domain
    R, ra, rb, d, dab = 1.0, 0.3, 0.25, 0.9, 0.35
    cap = lambda q, h: np.pi * h * h * (3 * q - h) / 3      # noqa: E731
    x = (d * d + R * R - ra * ra) / (2 * d)
    hR, hr = R - x, ra - (d - x)                            # the domain's cap inside A, A's cap inside the domain
    xa = (dab * dab + ra * ra - rb * rb) / (2 * dab)
    ha, hb = ra - xa, rb - (dab - xa)                       # A's cap inside B, B's cap inside A
    far = sphere((0, 0, 0), R, 48)
    b = sphere((d, 0, 0), ra) + sphere((d - dab, 0, 0), rb)
    return case([('far', far), ('body', b)], poly_volume(far) - cap(R, hR) - cap(ra, hr) - SPH(rb) + cap(ra, ha) + cap(rb, hb),
                'a sphere through a curved boundary with a second sphere overlapping it inside the domain (untrimmed)',
                area=2 * np.pi * ra * hr - 2 * np.pi * ra * ha + 4 * np.pi * rb * rb - 2 * np.pi * rb * hb)


def bar_through_boundary():
    # a round bar along x, radius 0.2, from x = 0.5 to 1.3: its last 0.3 and its flat end are past the outlet
    rc = 0.2
    return case(domain() + [('body', cylinder((0.5, 0, 0), (1.3, 0, 0), rc))], V_BOX - np.pi * rc * rc * 0.5,
                'a bar with flat ends that sticks out through the outlet (untrimmed): cut off at the outlet, its far end takes no part',
                area=2 * np.pi * rc * 0.5 + np.pi * rc * rc)


def bar_through_curved_boundary():
    # the same bar in a spherical domain of radius 1: inside the domain it reaches from x = 0.5 to the sphere
    rc = 0.2
    far = sphere((0, 0, 0), 1.0, 48)
    inside = 2 * np.pi * ((1 - (1 - rc * rc) ** 1.5) / 3 - 0.25 * rc * rc)
    return case([('far', far), ('body', cylinder((0.5, 0, 0), (1.3, 0, 0), rc))], poly_volume(far) - inside,
                'a bar with flat ends that sticks out through a curved boundary (untrimmed): its far end takes no part',
                area=2 * np.pi * rc * (np.sqrt(1 - rc * rc) - 0.5) + np.pi * rc * rc)


def flipped_normals():
    b = sphere((0, 0, 0), 0.4)
    b = [(t[0], t[2], t[1]) if i % 3 == 0 else t for i, t in enumerate(b)]
    return case(domain() + [('body', b)], V_BOX - SPH(0.4), 'a sphere with every third triangle turned inside out')


def duplicate_triangles():
    b = sphere((0, 0, 0), 0.4)
    area = float(sum(0.5 * np.linalg.norm(np.cross(q[1] - q[0], q[2] - q[0])) for q in b))
    return case(domain() + [('body', b + b[::7])], V_BOX - SPH(0.4), 'a sphere with some triangles given twice', area=area)


def hole_in_surface():
    b = sphere((0, 0, 0), 0.4)
    return case(domain() + [('body', b[:100] + b[103:])], None,
                'a sphere with three triangles missing (a leak far smaller than a cell): should mesh the outside, or say why not')


def torus_thin():
    return case(domain() + [('body', torus((0, 0, 0), 0.5, 0.04, 64, 12))], V_BOX - 2 * np.pi ** 2 * 0.5 * 0.04 ** 2,
                'a ring thinner than a default cell with a hole through it')


def many_spheres():
    b = []
    for i in range(4):
        for j in range(4):
            for k in range(4):
                b += sphere((-0.6 + 0.4 * i, -0.6 + 0.4 * j, -0.6 + 0.4 * k), 0.12, 12)
    return case(domain() + [('body', b)], V_BOX - 64 * SPH(0.12), '64 small spheres (a packed bed): many separate bodies near the cell size')


def cone_sharp_tip():
    return case(domain() + [('body', cone((0, 0, -0.5), (0, 0, 0.6), 0.25, 32))], V_BOX - np.pi * 0.25 ** 2 * 1.1 / 3,
                'a cone with a needle tip (a sharp point, not an edge) and a sharp base rim')


def star_extrusion():
    n = 8
    out = []
    for i in range(2 * n):
        r = 0.5 if i % 2 == 0 else 0.2
        a = np.pi * i / n
        out.append((r * np.cos(a), r * np.sin(a)))
    area = 0.5 * abs(sum(out[i][0] * out[(i + 1) % len(out)][1] - out[(i + 1) % len(out)][0] * out[i][1] for i in range(len(out))))
    return case(domain() + [('body', rotate(extrude(out, -0.3, 0.3), ay=0.2))], V_BOX - area * 0.6,
                'a star-shaped bar: sharp convex and concave edges in turn, all oblique')


def tiny_step():
    # the floor has a step a twentieth of a boundary cell high
    lo, hi = (-1, -1, -1), (1, 1, 1)
    step = closed_box((-1.0, -1.0, -1.0), (0.0, 1.0, -0.999))
    return case(domain(lo, hi) + [('body', step)], None,
                'a step on the floor 0.001 high (a twentieth of a boundary cell), lying in the floor: coincident surfaces')


def flat_disc():
    return case(domain() + [('body', ellipsoid((0, 0, 0), (0.6, 0.6, 0.012), 48))], V_BOX - 4.0 / 3.0 * np.pi * 0.6 * 0.6 * 0.012,
                'a lens 50 times wider than thick, with a knife-like rim')


def needle_triangles():
    # a long thin cylinder given with 3 segments along and 6 round: triangles 100 times longer than wide
    return case(domain() + [('body', rotate(cylinder((-0.9, 0, 0), (0.9, 0, 0), 0.03, 6), az=0.15, ay=0.1))], V_BOX - np.pi * 0.03 ** 2 * 1.8,
                'a rod thinner than a cell, described by needle-shaped triangles')


def coincident_with_boundary():
    return case(domain() + [('body', closed_box((-0.3, -0.3, -1.0), (0.3, 0.3, -0.4)))], V_BOX - 0.216,
                'a block standing on the floor: its bottom face lies in the floor (coincident surfaces)', area=5 * 0.36)


CASES = {f.__name__: f for f in (
    sphere_plain, sphere_tangent_wall, spheres_touching, spheres_thin_gap, spheres_overlapping, thin_plate,
    thin_plate_tilted, cube_on_grid, cube_rotated, acute_notch, small_hole_in_plate, hollow_sphere,
    far_from_origin, tiny_scale, huge_scale, long_pipe, body_through_boundary, body_through_edge,
    body_through_corner, bodies_through_boundaries, body_through_curved_boundary, bodies_chain_through_boundary,
    bodies_chain_through_curved_boundary, bar_through_boundary, bar_through_curved_boundary, flipped_normals,
    duplicate_triangles, hole_in_surface, torus_thin, many_spheres, cone_sharp_tip, star_extrusion,
    tiny_step, flat_disc, needle_triangles, coincident_with_boundary)}
