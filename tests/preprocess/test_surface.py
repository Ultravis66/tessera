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
msg = refused(m, 'boolean', operation='union', a=['block'], b=['pin'])
_sp.run = _run
check(msg is not None and 'broke off' in msg and np.array_equal(before[0], m.P) and np.array_equal(before[1], m.T),
      'the geometry library breaking off: refused with the reason, geometry unchanged')

# a wing through a disk-shaped domain: a far-field cylinder 100 chords across, cut at two planes. The caps are
# the disks less the section (a sharp trailing edge 1e-5 thick in a 100 m cap: lost in single precision)
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tools' / 'validation'))
import wing_solid
m = wing_solid.wing(-0.6, 0.6, dz=0.0213)
check(sum(m.checks().values()) == 0, 'the wing solid is closed and clean')
m.apply('add_cylinder', p0=[0.5, 0, -0.6], p1=[0.5, 0, 0.6], radius=50, name='freestream', type='patch', segments=180)
m.apply('cut_plane', axis='z', position=0.5, keep='-', cap=True, name='sym1', type='symmetryPlane')
m.apply('cut_plane', axis='z', position=-0.5, keep='+', cap=True, name='sym2', type='symmetryPlane')
st = m.state()
areas = {q['name']: q['area'] for q in st['patches']}
disk = 0.5 * 180 * 2500 * np.sin(2 * np.pi / 180) - 0.0817
check(sum(st['checks'].values()) == 0 and sorted(areas) == ['freestream', 'lower', 'sym1', 'sym2', 'upper']
      and abs(areas['sym1'] - disk) < 1e-3 and abs(areas['sym2'] - disk) < 1e-3,
      'a wing in a disk domain by two plane cuts: closed, the disks less the section (%.4f, %.4f; %.4f)'
      % (areas.get('sym1', 0), areas.get('sym2', 0), disk))

# the same by subtracting the wing from the cylinder: done exactly at the flat faces the wing passes through
# (VTK's filter gives "do not cut each other" for this pair); with the ends as patches, as one patch, and with
# a ring of the wing's points lying in the end planes
for what, ends, dz in (('ends as patches', ['s1', 's2'], 0.0213), ('one patch', None, 0.0213), ('points in the planes', ['s1', 's2'], 0.02)):
    m = wing_solid.wing(-0.6, 0.6, dz=dz)
    m.apply('add_cylinder', p0=[0.5, 0, -0.5], p1=[0.5, 0, 0.5], radius=50, name='freestream', ends=ends, type='patch', segments=180)
    msg = refused(m, 'boolean', operation='difference', a=['freestream'] + (ends or []), b=['upper', 'lower', 'tip'])
    st = m.state()
    areas = {q['name']: q['area'] for q in st['patches']}
    good = msg is None and sum(st['checks'].values()) == 0 and 'tip' not in areas and abs(m.P[:, 2]).max() < 0.5 + 1e-9
    if ends:
        good = good and abs(areas['s1'] - disk) < 1e-3 and abs(areas['s2'] - disk) < 1e-3
    check(good, 'the wing subtracted from the disk domain (%s): closed, the tips gone, the disks less the section' % what)
# whatever the size: domains of 2 m to 10 km, a 1 mm wing in a 1 m domain, a box, far from the origin, turned
def through(label, m, a, b):
    msg = refused(m, 'boolean', operation='difference', a=a, b=b)
    check(msg is None and sum(m.checks().values()) == 0, 'subtract, %s: closed and clean' % label)
for R in (2, 10, 1000, 10000):
    m = wing_solid.wing(-0.6, 0.6)
    m.apply('add_cylinder', p0=[0.5, 0, -0.5], p1=[0.5, 0, 0.5], radius=R, name='ff', ends=['s1', 's2'], type='patch', segments=180)
    through('a wing in a disk domain of radius %g' % R, m, ['ff', 's1', 's2'], ['upper', 'lower', 'tip'])
m = wing_solid.wing(-0.6, 0.6)
m.apply('scale', factor=0.001)
m.apply('add_cylinder', p0=[0.0005, 0, -0.0005], p1=[0.0005, 0, 0.0005], radius=1, name='ff', ends=['s1', 's2'], type='patch', segments=180)
through('a wing of 1 mm chord in a disk of radius 1', m, ['ff', 's1', 's2'], ['upper', 'lower', 'tip'])
m = wing_solid.wing(-0.6, 0.6)
m.apply('add_box', min=[-1000, -1000, -0.5], max=[2000, 1000, 0.5], name='box', type='patch')
through('a wing in a box of 3000 x 2000', m, ['box'], ['upper', 'lower', 'tip'])
m = wing_solid.wing(-0.6, 0.6)
m.apply('add_cylinder', p0=[0.5, 0, -0.5], p1=[0.5, 0, 0.5], radius=50, name='ff', ends=['s1', 's2'], type='patch', segments=180)
m.apply('rotate', axis='x', angle=20)
m.apply('rotate', axis='y', angle=33)
m.apply('translate', vector=[5000, -3000, 800])
through('the wing and its disk turned and 6 km from the origin', m, ['ff', 's1', 's2'], ['upper', 'lower', 'tip'])
m = empty()
m.op_add_box((-5, -5, 0), (5, 5, 5), name='room')
m.op_add_sphere((0.1, 0.2, 0.05), 1, name='bump', type='wall')
through('a sphere half through the floor of a box', m, ['room'], ['bump'])
m = empty()
m.op_add_box((-5, -5, -5), (5, 5, 5), name='room')
m.op_add_sphere((5, 5, 0.1), 1, name='ball', type='wall')
through('a sphere over an edge of a box (by the geometry library)', m, ['room'], ['ball'])
# a pin through a block the same way, against the volume
m = pair()
msg = refused(m, 'boolean', operation='difference', a=['block'], b=['pin'])
check(msg is None and sum(m.checks().values()) == 0, 'the pin through the block still subtracts to a closed body')

# a CAD file (needs the optional Gmsh package; without it the refusal names the command)
import cad
step = Path(__file__).resolve().parent / 'data' / 'cylinder.step'
if cad.available():
    m = S.Model.load(step, per_circle=24)
    e = {}
    for t in m.T:
        for u, v in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
            e[(min(u, v), max(u, v))] = e.get((min(u, v), max(u, v)), 0) + 1
    check(len(m.patches) == 3 and all(n == 2 for n in e.values()),
          'a STEP cylinder: three faces as three patches, closed (%d triangles)' % len(m.T))
    fine = S.Model.load(step, per_circle=96)
    check(len(fine.T) > 2 * len(m.T), 'more per circle gives more triangles (%d against %d)' % (len(fine.T), len(m.T)))
    lo, hi = m.P.min(0), m.P.max(0)
    check(np.allclose(hi - lo, [1, 1, 2], atol=0.02), 'its size is that of the cylinder (%s)' % np.round(hi - lo, 3))
    # a bracket (block, through hole, boss, sphere cut) in the three CAD formats: closed in each. IGES holds
    # its faces unjoined and is sewn on reading.
    for ext in ('step', 'iges', 'brep'):
        b = S.Model.load(step.parent / ('bracket.' + ext), per_circle=24)
        c = b.checks()
        check(len(b.patches) == 10 and c['openEdges'] == 0 and c['nonManifoldEdges'] == 0,
              'bracket.%s: ten faces as patches, closed (%d triangles, %d open edges)' % (ext, len(b.T), c['openEdges']))
else:
    try:
        S.Model.load(step)
        check(False, 'without the CAD import a STEP file is refused')
    except S.OpError as ex:
        check('pip install gmsh' in str(ex), 'without the CAD import a STEP file is refused with the command to install it')

print('watertight feature edits')
def feature_box():
    box = empty()
    box.op_add_box([0, 0, 0], [1, 1, 1], faces=['inlet', 'outlet', 'floor', 'roof', 'front', 'back'], type='wall')
    box.op_set_type('inlet', 'patch')
    return box


def feature_area(m, name):
    return 0.5 * np.linalg.norm(m.normals()[m.R == m._patch(name)], axis=1).sum()


for mode, segments in [('chamfer', 0), ('blend', 2), ('blend', 8), ('blend', 32)]:
    for reversed_winding in (False, True):
        m = feature_box()
        if reversed_winding:
            m.T = m.T[:, ::-1]
        m.op_add_box([-4]*3, [4]*3, name='outer', type='patch')
        outer = m.P[m.T[m.R == m._patch('outer')]].copy()
        m.apply(mode, patches=['inlet', 'floor'], name='edge', size=0.2, **({'segments': segments} if segments else {}))
        expected_area = 2*segments*0.2*math.sin(math.pi/(4*segments)) if segments else 0.2*math.sqrt(2)
        lost_volume = 0.2**2 * (1 - segments*math.sin(math.pi/(2*segments))/2) if segments else 0.2**2 / 2
        feature_volume = volume(m, [p for p in names(m) if p != 'outer'])
        check(near(feature_area(m, 'edge'), expected_area, 1e-10) and
              near(feature_volume, (1 - lost_volume)*(-1 if reversed_winding else 1), 1e-10),
              '%s (%d segments): requested dimensions and signed volume' % (mode, segments))
        check(clean(m) and m.patches[m._patch('inlet')]['type'] == 'patch' and
              m.patches[m._patch('edge')]['type'] == 'wall' and
              np.array_equal(outer, m.P[m.T[m.R == m._patch('outer')]]), 'closed edit preserves inlet and enclosing shell')
        check(len(m.T) <= 36 + 5*segments, 'blend triangle count scales with arc resolution')

m = feature_box()
for op, args in [
    ('blend', dict(patches=['inlet','outlet'], size=0.2)),
    ('chamfer', dict(patches=['floor','front'], size=1.1)),
    ('chamfer', dict(patches=['floor','front'], size=0)),
    ('chamfer', dict(patches=['floor','front'], size=0.2, name='inlet')),
    ('blend', dict(patches=['floor','front'], size=0.2, segments=33)),
    ('remove_and_heal', dict(patches=['inlet','outlet'])),
    ('remove_and_heal', dict(patches=['inlet','floor'])),
    ('remove_and_heal', dict(patches=names(m)[:-1], name='duplicate')),
]:
    check(refused(m, op, **args) is not None, 'invalid %s leaves all original patches and triangles intact' % op)
m.apply('remove_and_heal', patches=['roof'], name='inlet')
check(clean(m) and 'roof' not in names(m) and m.patches[m._patch('inlet')]['type'] == 'patch'
      and near(feature_area(m, 'inlet'), 2., 1e-12), 'healing into an existing patch preserves its type')
m = feature_box()
m.T[0] = m.T[0, ::-1]
check(refused(m, 'chamfer', patches=['inlet', 'floor'], size=0.1) is not None, 'inconsistent winding refused without edits')

if cad.available():
    bracket = S.Model.load(step.parent / 'bracket.step', per_circle=24)
    before = volume(bracket)
    body = bracket.copy()
    body.apply('remove_and_heal', patches=['face_0009', 'face_0010'])
    check(clean(body) and len(body.patches) == 8 and 0 < volume(body) < before and
          feature_area(body, 'face_0003') > feature_area(bracket, 'face_0003'),
          'STEP bracket boss removed and its footprint returned to the adjacent top face')
    check(refused(bracket, 'remove_and_heal', patches=['face_0003'], name='bad') is not None,
          'a replacement cap intersecting the retained bracket is refused')
    for op in ('chamfer', 'blend'):
        body = bracket.copy()
        body.apply(op, patches=['face_0001', 'face_0002'], size=0.005)
        check(clean(body) and volume(body) < before and feature_area(body, op) > 0,
              'imported STEP bracket accepts a dimensional ' + op)


# Imported STL labels can contain punctuation, even when new names are restricted.
m = feature_box()
m.patches[0]['name'] = 'inlet:1'
m.patches[1]['name'] = 'inlet_1'
m.apply('chamfer', patches=['inlet:1', 'floor'], size=0.2)
check(near(feature_area(m, 'inlet:1'), .8, 1e-12) and near(feature_area(m, 'inlet_1'), 1., 1e-12),
      'two imported names that normalise alike remain different patches')
m.apply('remove_and_heal', patches=['chamfer'], name='inlet:1')
check(clean(m) and m.patches[m._patch('inlet:1')]['type'] == 'patch', 'healing can extend a punctuated patch name')

m = feature_box()
m.P[:, 2] *= 100
m.op_rotate(axis='x', angle=37)
m.apply('blend', patches=['inlet','floor'], size=.001, segments=32)
check(near(feature_area(m, 'blend'), 100*64*.001*math.sin(math.pi/128), 1e-8), 'small round on a long, rotated edge retains its radius')
check(refused(feature_box(), 'blend', patches=['inlet','floor'], size=.1, segments=None) is not None,
      'a null arc resolution cannot select a different operation')

# Removing an annular boss must preserve the original deck inside the hole.
square = np.array([[-1,-1], [1,-1], [1,1], [-1,1]])
rings = [(3,-1), (3,0), (2,0), (2,1), (1,1), (1,0)]
points = np.vstack([np.column_stack((square * r, np.full(4,z))) for r,z in rings])
tri, regions = [[0,2,1],[0,3,2]], [0,0]
for j, region in enumerate([0,1,2,2,2]):
    for i in range(4):
        a, b = 4*j+i, 4*j+(i+1)%4
        tri.extend(((a,b,b+4),(a,b+4,a+4)))
        regions.extend((region,region))
tri.extend(((20,21,22),(20,22,23)))
regions.extend((1,1))
m = S.Model(points,tri,regions,[{'name': n, 'type': 'wall'} for n in ('body','deck','boss')])
m.op_rotate(axis='x', angle=37)
m.op_rotate(axis='y', angle=23)
m.apply('remove_and_heal', patches=['boss'])
check(clean(m) and names(m) == ['body','deck'] and near(feature_area(m,'deck'),36,1e-12)
      and near(volume(m),36,1e-12), 'healing a rotated ring preserves the deck inside the hole and its volume')
if cad.available():
    m = S.Model.load(step.parent / 'bracket.step')
    m.apply('blend', patches=['face_0001','face_0002'], size=.005, segments=2)
    check(clean(m) and feature_area(m, 'blend') > 0, 'coarse blend on a densely triangulated STEP bracket preserves the end seams')

for lo, hi in [(.05,.15), (.03,.06)]:
    m = feature_box()
    m.op_add_box([lo,lo,.3], [hi,hi,.7], name='cavity')
    m.T[m.R == m._patch('cavity')] = m.T[m.R == m._patch('cavity'), ::-1]
    for op in ('chamfer','blend'):
        # The smaller pocket is wholly in the removed bevel. A round removes
        # less material; its arc crosses the larger pocket near x=y=.059.
        if op == 'chamfer' or lo == .05:
            check(refused(m, op, patches=['inlet','floor'], size=.2) is not None,
                  op + ' refuses an intersected or detached inner shell')
m = feature_box()
m.patches[1]['name'] = 'inlet'
check(refused(m, 'chamfer', patches=['inlet','floor'], size=.2) is not None,
      'two imported regions with the selected name require disambiguation')
m.apply('chamfer', patches=['front','floor'], size=.2)
duplicate_areas = [0.5*np.linalg.norm(m.normals()[m.R == i], axis=1).sum() for i in (0,1)]
check(np.allclose(duplicate_areas, [.98,.98]), 'unselected same-name regions keep distinct face assignments')

print('%d checks failed' % len(FAILED) if FAILED else 'all checks passed')
sys.exit(1 if FAILED else 0)
