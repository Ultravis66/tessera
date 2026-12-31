#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""A mesh one cell thick stands for more than itself: a flat one (patches of type empty) for any depth, a round one
(patches of type wedge) for the whole circle. info() measures which one a mesh is, and what its share of the whole is,
from the mesh itself, so that a mesh made elsewhere is known as well."""
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
for _d in (HERE.parent / 'summary', HERE):
    if str(_d) not in sys.path:
        sys.path.insert(0, str(_d))

_SEEN = {}


def info(case):
    """None for a 3D mesh, else {'kind': 'flat', 'thickness', 'normal', 'along', 'across'} or
    {'kind': 'round', 'angle' (degrees), 'circle' (360/angle), 'point', 'axis', 'normal', 'along', 'across'}."""
    pm = Path(case) / 'constant' / 'polyMesh'
    b = pm / 'boundary'
    if not b.exists():
        return None
    head = b.read_bytes()
    if b'empty' not in head and b'wedge' not in head:
        return None
    key = (str(pm.resolve()), b.stat().st_mtime_ns, (pm / 'points').stat().st_mtime_ns if (pm / 'points').exists() else 0)
    if key not in _SEEN:
        while len(_SEEN) > 16:
            _SEEN.pop(next(iter(_SEEN)))
        _SEEN[key] = _measure(case, pm)
    return _SEEN[key]


def _measure(case, pm):
    import numpy as np
    from flatten import _patches
    from surface_fidelity import read_faces_flat, read_list
    sides = [q for q in _patches(pm) if q[1] in ('empty', 'wedge') and q[3]]
    if not sides:
        return None
    P = np.asarray(read_list(pm / 'points', 'points'), float)
    off, lab = read_faces_flat(pm / 'faces')

    def areas(first, n):
        """area vectors of faces"""
        out = np.zeros((n, 3))
        for i in range(n):
            p = P[lab[off[first + i]:off[first + i + 1]]]
            q = p - p[0]
            out[i] = 0.5 * np.cross(q[1:-1], q[2:]).sum(0)
        return out

    def unit(v):
        return v / max(np.linalg.norm(v), 1e-300)

    def frame(n):
        # the axis directions that lie in the plane, where there are two
        e = np.eye(3)[np.argsort(np.abs(n), kind='stable')[:2]]
        a = unit(e[0] - (e[0] @ n) * n)
        return a, np.cross(n, a)
    kinds = {q[1] for q in sides}
    if kinds == {'wedge'} and len(sides) == 2:
        A = [areas(q[2], q[3]).sum(0) for q in sides]
        n1, n2 = unit(A[0]), unit(A[1])
        angle = math.degrees(math.acos(max(-1.0, min(1.0, float(-n1 @ n2)))))
        axis = np.cross(n1, n2)
        if not angle > 1e-4 or not np.linalg.norm(axis) > 0:
            return None
        axis = unit(axis)
        # the axis: where the two planes meet
        p1 = P[lab[off[sides[0][2]]]]
        p2 = P[lab[off[sides[1][2]]]]
        point = np.linalg.solve(np.stack([n1, n2, axis]), np.array([n1 @ p1, n2 @ p2, 0.0]))
        normal = unit(n1 - n2)
        big = int(np.argmax(np.abs(axis)))
        if axis[big] < 0:
            axis = -axis
        size = float(np.abs(P).max())
        if ((P - point) @ np.cross(normal, axis)).sum() < 0:         # 'across' points from the axis into the mesh
            normal = -normal

        def clean(v, s=1.0):
            return [0.0 if abs(x) < 1e-7 * s else float(round(x, 12)) for x in v]
        angle = round(angle, 6)
        return {'kind': 'round', 'angle': angle, 'circle': 360.0 / angle, 'axis': clean(axis), 'point': clean(point, size), 'normal': clean(normal),
                'along': clean(axis), 'across': clean(np.cross(normal, axis))}
    if kinds == {'empty'}:
        A = np.concatenate([areas(q[2], q[3]) for q in sides])
        n = unit(A[0])
        same = A @ n
        if np.abs(np.linalg.norm(A, axis=1) - np.abs(same)).max() > 1e-3 * np.abs(same).max():
            return None                                  # not two parallel planes
        k = int(np.argmax(np.abs(n)))
        if n[k] < 0:
            n = -n
        n[np.abs(n) < 1e-9] = 0.0
        used = np.unique(np.concatenate([lab[off[q[2]]:off[q[2] + q[3]]] for q in sides]))
        d = P[used] @ n
        a, b = frame(n)
        return {'kind': 'flat', 'thickness': float('%.9g' % (d.max() - d.min())), 'normal': [float(x) for x in n], 'along': [float(x) for x in a], 'across': [float(x) for x in b]}
    return None


def whole_area(s, area):
    """The wall area of the whole body for the area a slice has: all round for a wedge, one metre deep for a flat one."""
    if not s:
        return area
    return area * s['circle'] if s['kind'] == 'round' else area / max(s['thickness'], 1e-300)


def frontal_area(case, names, direction):
    """The area of these patches as seen along a direction, of this slice (half the sum of |n . d| over closed bodies)."""
    import numpy as np
    from flatten import _patches
    from surface_fidelity import read_faces_flat, read_list
    pm = Path(case) / 'constant' / 'polyMesh'
    d = np.asarray(direction, float)
    d = d / max(np.linalg.norm(d), 1e-300)
    P = np.asarray(read_list(pm / 'points', 'points'), float)
    off, lab = read_faces_flat(pm / 'faces')
    total = 0.0
    for name, _, first, n in _patches(pm):
        if name in names:
            for i in range(first, first + n):
                q = P[lab[off[i]:off[i + 1]]]
                q = q - q[0]
                total += abs(float(0.5 * np.cross(q[1:-1], q[2:]).sum(0) @ d))
    return total / 2


_AREAS = {}


def wall_sizes(case, names, direction):
    """(area seen along a direction, length along it) of these patches in this slice; measured once per mesh."""
    import numpy as np
    from flatten import _patches
    from surface_fidelity import read_faces_flat, read_list
    pm = Path(case) / 'constant' / 'polyMesh'
    key = (str(pm.resolve()), (pm / 'boundary').stat().st_mtime_ns, tuple(sorted(names)), tuple(float(x) for x in direction))
    if key not in _AREAS:
        d = np.asarray(direction, float)
        d = d / max(np.linalg.norm(d), 1e-300)
        P = np.asarray(read_list(pm / 'points', 'points'), float)
        off, lab = read_faces_flat(pm / 'faces')
        used = [lab[off[q[2]]:off[q[2] + q[3]]] for q in _patches(pm) if q[0] in names and q[3]]
        s = P[np.concatenate(used)] @ d if used else np.zeros(1)
        if len(_AREAS) > 200:
            _AREAS.clear()
        _AREAS[key] = frontal_area(case, names, direction), float(s.max() - s.min())
    return _AREAS[key]


def in_words(s):
    """What the numbers of a run on this mesh are for."""
    if not s:
        return ''
    if s['kind'] == 'flat':
        return 'planar 2D mesh, one cell thick: forces, mass flow and heat flow rates are for a depth of %.4g m' % s['thickness']
    return 'axisymmetric wedge of %.4g degrees: forces, mass flow and heat flow rates are for this wedge; the full 360 degrees are %.4g times as much' % (s['angle'], s['circle'])


def reference_fields(ctx, field):
    """For the Simulation page, under the reference area: what the area of this slice is, with buttons that take it over.
    field: the page's own maker of a field (setup._field)."""
    s = info(ctx.case)
    mon = ctx.m['monitors']
    names = list(mon['forcePatches'])
    if not s or not names:
        return []
    try:
        seen, length = wall_sizes(ctx.case, names, mon['dragDirection'])
    except (OSError, ValueError, KeyError, IndexError):
        return []
    use = 'set:monitors.referenceArea=%.10g'
    if s['kind'] == 'round':
        return [field(None, 'Reference area of this wedge', 'info', '%.5g m2: frontal area of the selected walls in the drag direction for a wedge of %.4g degrees (full body: %.5g m2)' % (seen, s['angle'], seen * s['circle']), action=use % seen, actionLabel='Use this value')]
    wing = length * s['thickness']
    return [field(None, 'Bluff body', 'info', '%.5g m2: frontal height times the depth of the mesh (%.4g m)' % (seen, s['thickness']),
                  action=use % seen, actionLabel='Use this value'),
            field(None, 'Wing section', 'info', '%.5g m2: length in the flow direction (%.5g m) times the depth of the mesh' % (wing, length),
                  action=use % wing, actionLabel='Use this value')]


def gravity_warning(ctx):
    """(field, words): gravity that a mesh one cell thick cannot follow. None if there is nothing to say."""
    flow = ctx.m['physics'].get('flow')
    own = flow in ('buoyant', 'euler', 'driftflux')                     # (these flows have a gravity of their own)
    if not own and not ctx.vof:
        return None
    where = 'px.%s.gravity' % flow if own else 'physics.gravity'
    g = [float(x) for x in ((ctx.m.get('px') or {}).get(flow) or {}).get('gravity') or ctx.ph.get('gravity') or (0, 0, -9.81)]
    size, s = sum(x * x for x in g) ** 0.5, info(ctx.case)
    if not s or not size:
        return None
    along = lambda d: abs(sum(a * b for a, b in zip(g, d))) / size      # noqa: E731
    if s['kind'] == 'flat' and along(s['normal']) > 0.99:
        up = max((s['along'], s['across']), key=lambda d: abs(d[1]))    # (y is up on most drawings)
        i = max(range(3), key=lambda k: abs(up[k]))
        return where, 'gravity is normal to the plane of this 2D mesh, so buoyancy has no effect. If %s is the vertical here, set %s' % (
            'xyz'[i], ' '.join('-9.81' if k == i else '0' for k in range(3)))
    if s['kind'] == 'round' and along(s['axis']) < 0.99:
        return where, 'gravity is not aligned with the axis of this axisymmetric wedge: the flow is then not axisymmetric and cannot be represented by a wedge'
    return None


def reference_warning(ctx):
    """A reference area that is that of the whole body, where the mesh is a slice of it: the coefficients would be far too small."""
    s = info(ctx.case)
    mon = ctx.m['monitors']
    if not s or s['kind'] != 'round' or not mon.get('coefficients') or not mon['forcePatches']:
        return None
    try:
        seen, _ = wall_sizes(ctx.case, mon['forcePatches'], mon['dragDirection'])
        area = float(mon['referenceArea'])
    except (OSError, ValueError, KeyError, IndexError):
        return None
    if seen > 0 and area > 0.2 * seen * s['circle']:
        return ('the mesh is a wedge of %.4g degrees, and the reference area (%.4g m2) appears to be that of the full body: the wedge has %.4g '
                'm2. With the full area the coefficients are about %.3g times too small' % (s['angle'], area, seen, s['circle']))
    return None
