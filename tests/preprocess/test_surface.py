#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Checks of the pre-processor's geometry operations (tools/preprocess/surface.py).

    tests/preprocess/test_surface.py

Bodies are built with the pre-processor's own shapes; results are judged by what can be
computed exactly: closed surface, volume, area, number of pieces and patches."""
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tools' / 'preprocess'))
import surface as S  # noqa: E402

FAILED = []


def check(ok, what):
    print(('  ok    ' if ok else '  FAIL  ') + what)
    if not ok:
        FAILED.append(what)
    return ok


def empty():
    return S.Model(np.zeros((0, 3)), np.zeros((0, 3), int), np.zeros(0, int), [])


def volume(m, patches=None):
    T = m.T if patches is None else m.T[np.isin(m.R, [m._patch(p) for p in patches])]
    a = m.P[T]
    return float(np.einsum('ij,ij->i', a[:, 0], np.cross(a[:, 1], a[:, 2])).sum() / 6)


def clean(m):
    c = m.checks()
    return c['openEdges'] + c['nonManifoldEdges'] + c['degenerateTriangles'] + c['duplicateTriangles'] == 0


def near(a, b, rel):
    return abs(a - b) <= rel * abs(b)


def refused(m, op, **a):
    before = (m.P.copy(), m.T.copy(), m.R.copy(), [dict(p) for p in m.patches])
    try:
        m.apply(op, **a)
    except S.OpError as e:
        same = (np.array_equal(before[0], m.P) and np.array_equal(before[1], m.T) and np.array_equal(before[2], m.R)
                and before[3] == m.patches)
        return str(e) if same else None
    return None


def names(m):
    return [p['name'] for p in m.patches]


print('pattern')
m = empty()
m.op_add_box((0, 0, 0), (1, 1, 1), name='fin', type='wall')
n0 = len(m.T)
m.apply('pattern', patches=['fin'], count=4, vector=[2, 0, 0])
check(len(m.T) == 4 * n0 and names(m) == ['fin'], 'four instances along a line, in the same patch')
check(near(volume(m), 4.0, 1e-12) and clean(m), 'volume four times one box, surface clean')
check(np.allclose(m.P.max(0), (7, 1, 1)) and np.allclose(m.P.min(0), 0), 'the last copy is three steps further')

m = empty()
m.op_add_box((1, -0.1, 0), (2, 0.1, 0.5), name='blade', type='wall')
m.apply('pattern', patches=['blade'], count=3, axis='z', separate=True)
check(names(m) == ['blade', 'blade_2', 'blade_3'], 'three blades round z, each its own patch')
c = np.array([m.P[np.unique(m.T[m.R == i])].mean(0) for i in range(3)])
ang = np.degrees(np.arctan2(c[:, 1], c[:, 0])) % 360
check(np.allclose(sorted(ang), [0, 120, 240], atol=1e-6) and np.allclose(np.hypot(c[:, 0], c[:, 1]), 1.5), 'evenly round the circle, same radius')
check(near(volume(m), 3 * 0.1, 1e-12), 'volume three times one blade')
m.apply('pattern', patches=['blade'], count=2, axis=[0, 0, 1], angle=30, origin=[0, 0, 0])
check(len(names(m)) == 3 and int((m.R == 0).sum()) == 2 * n0, 'a given angle, the copy joins the patch it came from')
check(refused(m, 'pattern', patches=['blade'], count=1, vector=[1, 0, 0]) is not None, 'one instance is refused')
check(refused(m, 'pattern', patches=['nothing'], count=2, vector=[1, 0, 0]) is not None, 'an unknown patch is refused')

print('split into bodies')
m = empty()
m.op_add_sphere((0, 0, 0), 0.5, name='parts', type='wall')
m.op_add_sphere((3, 0, 0), 0.25, name='parts', type='wall', segments=24)
m.op_add_box((5, 0, 0), (6, 1, 1), name='parts', type='wall')
m.op_add_box((-9, -9, -9), (9, 9, 9), name='farfield')
m.apply('split_bodies', patches=['parts'])
check(names(m) == ['parts', 'farfield', 'parts_2', 'parts_3'], 'three pieces: the largest keeps the name')
tri = [int((m.R == m._patch(p)).sum()) for p in ('parts', 'parts_2', 'parts_3')]
check(tri[0] > tri[1] > tri[2], 'named in order of size (%s triangles)' % tri)
check(all(p['type'] == 'wall' for p in m.patches if p['name'].startswith('parts')), 'the pieces keep the type')
check(near(volume(m, ['parts_3']), 1.0, 1e-12), 'the box is one piece')
check(refused(m, 'split_bodies', patches=['farfield']) is not None, 'a patch in one piece is refused')

print('unite, subtract, intersect')
SPH = lambda r: 4 / 3 * math.pi * r ** 3   # noqa: E731


def pair():
    m = empty()
    m.op_add_box((-0.5, -0.5, -0.5), (0.5, 0.5, 0.5), name='block', type='wall')
    m.op_add_cylinder((0.03, 0.02, -1), (0.03, 0.02, 1), 0.2, name='pin', type='wall')
    m.op_add_box((-5, -5, -5), (5, 5, 5), name='farfield')
    return m


m = pair()
vb, vp = volume(m, ['block']), volume(m, ['pin'])
inside = vp / 2                                     # half the pin's length lies in the block
far = int((m.R == m._patch('farfield')).sum())
m.apply('boolean', operation='difference', a=['block'], b=['pin'])
check(clean(m), 'subtract: surface closed and clean')
check(near(volume(m, ['block', 'pin']), vb - inside, 1e-7), 'subtract: volume is the block less the pin inside it')
check(set(names(m)) == {'block', 'pin', 'farfield'}, 'subtract: the hole wall keeps the pin\'s patch')
a = m.P[m.T[m.R == m._patch('pin')]]
area = 0.5 * np.linalg.norm(np.cross(a[:, 1] - a[:, 0], a[:, 2] - a[:, 0]), axis=1).sum()
check(near(area, 2 * math.pi * 0.2 * 1.0, 0.01), 'subtract: the pin patch is the wall of the hole (area %.4f)' % area)
check(int((m.R == m._patch('farfield')).sum()) == far, 'subtract: the other patches are untouched')

m = pair()
m.apply('boolean', operation='union', a=['block'], b=['pin'], name='body')
check(clean(m) and set(names(m)) == {'body', 'farfield'}, 'unite into one named patch: closed and clean')
check(near(volume(m, ['body']), vb + vp - inside, 1e-7), 'unite: volume of both less the shared part')

m = pair()
m.apply('boolean', operation='intersection', a=['block'], b=['pin'])
check(clean(m) and near(volume(m, ['block', 'pin']), inside, 1e-7), 'intersect: the pin inside the block')

m = empty()
m.op_add_sphere((0, 0, 0), 0.5, name='a', type='wall')
m.op_add_sphere((0.4, 0.1, 0.05), 0.5, name='b', type='wall')
va = volume(m, ['a'])
m.apply('boolean', operation='union', a=['a'], b=['b'])
d = math.sqrt(0.16 + 0.01 + 0.0025)
lens = math.pi * (4 * 0.5 + d) * (2 * 0.5 - d) ** 2 / 12
check(clean(m) and near(volume(m), 2 * SPH(0.5) - lens, 0.01), 'two spheres united: closed, volume within 1 % of the exact value')

m = empty()
m.op_add_box((-0.5, -0.5, -0.5), (0.5, 0.5, 0.5), name='a', type='wall')
m.op_add_box((0, -0.5, -0.5), (1, 0.5, 0.5), name='b', type='wall')
msg = refused(m, 'boolean', operation='union', a=['a'], b=['b'])
check(msg is not None, 'faces in the same plane: refused, geometry unchanged (%s)' % (msg or '')[:60])
m = empty()
m.op_add_box((0, 0, 0), (1, 1, 1), name='a', type='wall')
m.op_add_box((3, 0, 0), (4, 1, 1), name='b', type='wall')
check(refused(m, 'boolean', operation='union', a=['a'], b=['b']) is not None, 'bodies apart: refused, geometry unchanged')
m = pair()
m.T, m.R = m.T[1:], m.R[1:]                         # the block loses a triangle
msg = refused(m, 'boolean', operation='difference', a=['block'], b=['pin'])
check(msg is not None and 'not a closed body' in msg, 'an open body: refused with the reason')
m = pair()
sel = m.R == m._patch('pin')
m.T[sel] = m.T[sel][:, [0, 2, 1]]                   # the pin inside out
m.apply('boolean', operation='difference', a=['block'], b=['pin'])
check(clean(m) and near(volume(m, ['block', 'pin']), vb - inside, 1e-7), 'a body with its normals inward gives the same result')

# far from the origin (the geometry library keeps single precision: the work is done about the bodies' middle)
m = empty()
m.op_add_sphere((1e5, 0, 0), 0.5, name='a', type='wall')
m.op_add_sphere((1e5 + 0.4, 0.1, 0.05), 0.5, name='b', type='wall')
m.apply('boolean', operation='union', a=['a'], b=['b'])
check(clean(m) and near(volume(m), 2 * SPH(0.5) - lens, 0.01) and abs(m.P[:, 0].min() - (1e5 - 0.5)) < 1e-6,
      'two spheres united 100 000 away from the origin: the same result, in place')

# the patches survive: every triangle of the result keeps the patch of the body it came from
m = empty()
m.op_add_sphere((0, 0, 0), 0.5, name='a', type='wall', segments=96)
m.op_add_cylinder((-1, 0.05, 0.02), (1, 0.05, 0.02), 0.2, name='rod', segments=64)
m.apply('boolean', operation='union', a=['a'], b=['rod'])
tri = m.P[m.T]
mid = tri.mean(1)
on_ball = np.abs(np.linalg.norm(mid, axis=1) - 0.5) < 2e-3            # centres on the sphere (chords: 0.14 mm inside)
is_a = m.R == m._patch('a')
check(clean(m) and bool((is_a == on_ball).all()) and 0 < int(is_a.sum()) < len(is_a),
      'ball united with a rod: the triangles on the sphere are the ball\'s patch, the others the rod\'s (%d and %d)'
      % (int(is_a.sum()), int((~is_a).sum())))

# a break-off inside the geometry library is a refusal, not the end of the caller
import subprocess as _sp
_run = _sp.run
_sp.run = lambda *a, **k: _sp.CompletedProcess(a, -11, b'', b'')          # as if the child had crashed
m = pair()
before = (m.P.copy(), m.T.copy())
msg = refused(m, 'boolean', operation='difference', a=['block'], b=['pin'])
_sp.run = _run
check(msg is not None and 'broke off' in msg and np.array_equal(before[0], m.P) and np.array_equal(before[1], m.T),
      'the geometry library breaking off: refused with the reason, geometry unchanged')

print('%d checks failed' % len(FAILED) if FAILED else 'all checks passed')
sys.exit(1 if FAILED else 0)
