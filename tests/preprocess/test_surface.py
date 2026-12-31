#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Checks of the pre-processor's geometry operations (tools/preprocess/surface.py).

    tests/preprocess/test_surface.py

Bodies are built with the pre-processor's own shapes; results are judged by what can be
computed exactly: closed surface, volume, area, number of pieces and patches."""
import math
import copy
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
check(msg is not None or clean(m) and near(volume(m), 1.5, 1e-9), 'four pairs of faces in the same plane: the right body or a refusal (%s)' % ('refused' if msg else 'joined'))
# A pair whose first result was closed and of a volume that added up, and had a piece on the wrong side: found by points now.
m = empty()
m.op_add_box((-0.25, 0, -0.25), (0, 0.75, 0.25), name='a', type='wall')
m.op_add_box((-0.25, 0.25, 0), (0.5, 0.75, 1), name='b', type='wall')
msg = refused(m, 'boolean', operation='intersection', a=['a'], b=['b'])
check(msg is not None or near(volume(m), 0.25 * 0.5 * 0.25, 1e-9), 'three pairs of faces in the same plane: the right body or a refusal, never a wrong body (%s)' % ('refused' if msg else 'joined'))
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
def through(label, m, a, b, folded=0):
    msg = refused(m, 'boolean', operation='difference', a=a, b=b)
    c = m.checks()
    check(msg is None and clean(m) and c['foldedTriangles'] <= folded,
          'subtract, %s: closed and clean (%d folded triangles)' % (label, c['foldedTriangles']))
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
# the box face round the hole is fanned from one corner over a rim that is not convex: 4 of its triangles lie
# over others (the boolean's own triangulation; the check finds them, nothing repairs them yet)
through('a sphere over an edge of a box (by the geometry library)', m, ['room'], ['ball'], folded=4)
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
    # a thin blade whose rounded edge has a radius of a 250,000th of its chord, as on a propeller: even-sided
    # triangles that small would never finish
    gm = cad._module()
    import tempfile, time
    with tempfile.TemporaryDirectory() as tmp:
        thin = Path(tmp) / 'blade.step'
        gm.initialize(interruptible=False)
        gm.option.setNumber('General.Terminal', 0)
        gm.model.add('blade')
        ring = gm.model.occ.addCurveLoop([gm.model.occ.addEllipse(0, 0, 0, 1, 0.002)])
        gm.model.occ.extrude([(2, gm.model.occ.addPlaneSurface([ring]))], 0.1, 0, 1)
        gm.model.occ.synchronize()
        gm.write(str(thin))
        gm.finalize()
        began = time.time()
        b = S.Model.load(thin)
        c = b.checks()
        check(len(b.patches) == 3 and sum(c.values()) == 0 and time.time() - began < 60
              and near(abs(volume(b)), np.pi * 0.002, 0.01),
              'a blade with a very thin rounded edge: closed, no folds, true volume (%d triangles, %.1f s)' % (len(b.T), time.time() - began))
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

print('remove and heal: a band between two rims')
import solid_features as SF  # noqa: E402


def spool(n1=24, n2=24, r2=1.0, phase=0.0, gap=0.2):
    """Two drums on one axis (x 0..1, radius 1, and x 1+gap..2+gap, radius r2) joined by a thin shaft of
    radius 0.3: front, wallA, shaft, wallB, rear. n1 and n2 points round the two drums."""
    P, T, R = [], [], []

    def ring(x, r, n, ph=0.0):
        k = len(P)
        for i in range(n):
            a = 2*math.pi*i/n + ph
            P.append((x, r*math.cos(a), r*math.sin(a)))
        return np.arange(k, k + n)

    def band(a, b, region):                    # faces look away from the axis where x grows from a to b
        for t in SF.band_between(np.array(P), a, b):
            T.append(t); R.append(region)

    def cap(loop, x, region, forward):
        c = len(P); P.append((x, 0, 0))
        for i in range(len(loop)):
            u, v = loop[i], loop[(i+1) % len(loop)]
            T.append((c, u, v) if forward else (c, v, u)); R.append(region)

    a0, a1 = ring(0, 1, n1), ring(1, 1, n1)
    s0, s1 = ring(1, .3, 12), ring(1 + gap, .3, 12)
    b0, b1 = ring(1 + gap, r2, n2, phase), ring(2 + gap, r2, n2, phase)
    cap(a0, 0, 0, False); band(a0, a1, 0)
    band(a1, s0, 1); band(s0, s1, 2); band(s1, b0, 3)
    band(b0, b1, 4); cap(b1, 2 + gap, 4, True)
    m = S.Model(np.array(P, float), np.array(T), np.array(R),
                [{'name': q, 'type': 'wall'} for q in ('front', 'wallA', 'shaft', 'wallB', 'rear')])
    if volume(m) < 0:
        m.T = m.T[:, ::-1]
    return m


def ngon(n, r=1.0):
    return 0.5*n*math.sin(2*math.pi/n)*r*r


m = spool()
check(clean(m) and near(volume(m), 2*ngon(24) + .2*ngon(12, .3), 1e-12), 'the test body is closed: two drums and a shaft')
m.apply('remove_and_heal', patches=['wallA', 'shaft', 'wallB'], name='band')
check(clean(m) and names(m) == ['front', 'rear', 'band'] and near(volume(m), 2.2*ngon(24), 1e-12)
      and near(feature_area(m, 'band'), .2*2*24*math.sin(math.pi/24), 1e-12),
      'the gap between two drums is filled: one solid shaft, the band as wide as the gap')
m = spool()
m.op_rotate(axis='z', angle=31)
m.op_rotate(axis='y', angle=17)
m.apply('remove_and_heal', patches=['wallA', 'shaft', 'wallB'])
check(clean(m) and names(m) == ['front', 'rear'] and near(volume(m), 2.2*ngon(24), 1e-12),
      'the same turned in space, the band going to a neighbouring patch')
m = spool(n1=24, n2=36, r2=.8, phase=.05)
before = volume(m)
m.apply('remove_and_heal', patches=['wallA', 'shaft', 'wallB'], name='band')
filled = volume(m) - before
check(clean(m) and .2*math.pi*.64*.97 - .2*ngon(12, .3) < filled < .2*math.pi - .2*ngon(12, .3)
      and len(m.T[m.R == m._patch('band')]) == 60,
      'drums of different radius and point count: a tapered band of 24 + 36 faces')
m = spool()
m.op_add_box([1.05, .5, -.05], [1.15, .7, .05], name='loose', type='wall')
check('enclose' in (refused(m, 'remove_and_heal', patches=['wallA', 'shaft', 'wallB']) or ''),
      'a band that would shut another body in is refused')
m = spool()
m.op_add_box([1.05, .9, -.05], [1.15, 1.3, .05], name='loose', type='wall')
check('intersect' in (refused(m, 'remove_and_heal', patches=['wallA', 'shaft', 'wallB']) or ''),
      'a band through another body is refused')
m = spool()
check(refused(m, 'remove_and_heal', patches=['wallA', 'wallB']) is not None, 'two features at once are still refused')
m = spool()
m.apply('remove_and_heal', patches=['shaft', 'wallB'])
check(clean(m) and 2*ngon(24) < volume(m) < 2.2*ngon(24), 'a rim in each of two planes of different size: a cone between them')

print('rotate about a point')
m = empty()
m.op_add_box((1, 1, 0), (3, 2, 1), name='block', type='wall')
c0 = (m.P.min(0) + m.P.max(0)) / 2
text = m.apply('rotate', axis='z', angle=90, origin=c0.tolist())
check(np.allclose((m.P.min(0) + m.P.max(0)) / 2, c0) and np.allclose(m.P.max(0) - m.P.min(0), (1, 2, 1)),
      'about its centre: the box turns in place (%s)' % text)
m.apply('rotate', axis='z', angle=-90)
check(np.allclose((m.P.min(0) + m.P.max(0)) / 2, (1.5, -2, 0.5)) and np.allclose(m.P.max(0) - m.P.min(0), (2, 1, 1)),
      'with no origin: about (0 0 0), as before')
check(refused(m, 'rotate', axis='z', angle=10, origin=[1, 2]) is not None, 'an origin of two numbers is refused')

print('the thin part of a wing')
m = empty()
m.apply('add_airfoil', code='0012', chord=1.0, z0=0.0, z1=0.5)
body = ['upper', 'lower']
text = m.apply('split_thin', patch=body, thickness=0.04, name='edges')
x = m.P[m.T[m.R == m._patch('edges')]].mean(1)[:, 0]
rest = m.P[m.T[np.isin(m.R, [m._patch(b) for b in body if b in names(m)])]].mean(1)[:, 0]
# a NACA 0012 is 0.04 thick at 85 % of its chord; its blunt nose is not a thin part
check(0.84 < x.min() < 0.86 and x.max() > 0.99 and rest.max() < 0.86, 'the tail split off where it is thinner than 0.04 (%s)' % text)
check(refused(m, 'split_thin', patch=body[0], thickness=0.001) is not None, 'a thickness met nowhere is refused')

print('box faces sharing a name')
m = empty()
text = m.apply('add_box', min=(0, 0, 0), max=(2, 1, 1), faces=['inlet', 'outlet', 'sides', 'sides', 'sides', 'sides'])
check(names(m) == ['inlet', 'outlet', 'sides'] and int((m.R == m._patch('sides')).sum()) == 8,
      'inlet, outlet and one patch "sides" of four faces (%s)' % text)
check(clean(m) and near(volume(m), 2.0, 1e-12), 'still one closed box')
m = empty()
m.apply('add_box', min=(0, 0, 0), max=(1, 1, 1), faces=['xMin', 'xMax', 'yMin', 'yMax', 'zMin', 'zMax'])
check(names(m) == ['xMin', 'xMax', 'yMin', 'yMax', 'zMin', 'zMax'], 'six different names: six patches')
check(refused(m, 'add_box', min=(0, 0, 0), max=(1, 1, 1), faces=['a', 'b']) is not None, 'two names for six faces is refused')

print('folded triangles')
import folds
# a point of a sphere pushed along the surface past its neighbour: the triangles between lie over upside down
m = empty()
m.op_add_sphere((0, 0, 0), 1, name='ball', type='wall', segments=48)
v0 = volume(m)
v = int(np.argmin(np.abs(m.P - (1, 0, 0)).sum(1)))
w = int([x for t in m.T if v in t for x in t if x != v][0])
side = float(np.linalg.norm(m.P[w] - m.P[v]))
m.P[v] = m.P[w] + 0.5 * (m.P[w] - m.P[v])
c = m.checks()
check(c['foldedTriangles'] > 0 and c['openEdges'] + c['nonManifoldEdges'] == 0,
      'a point pushed past its neighbour: still closed, %d folded triangles found' % c['foldedTriangles'])
P, T, rep = folds.repair(m.P, np.c_[m.T, m.R], side)
fixed = S.Model(P, T[:, :3], T[:, 3], m.patches)
c = fixed.checks()
check(rep['before'] > 0 and rep['after'] == 0 and sum(c.values()) == 0 and rep['largest_change'] <= 2 * side
      and near(volume(fixed), v0, 1e-3),
      'repaired: no fold left, closed, the volume kept (%.6f against %.6f; moved %.3g of %.3g)'
      % (volume(fixed), v0, rep['largest_change'], 2 * side))
# a genuinely sharp edge is no fold: the trailing edge of a NACA 0012 (turning about 163 degrees), a knife-edge
# prism turning 179.9 degrees, a plate a thousandth thick; and a wing as a hole in a domain (above: the
# subtracted wings check clean, folded triangles included)
m = empty()
m.apply('add_airfoil', code='0012', chord=1.0, z0=0.0, z1=0.5)
check(m.checks()['foldedTriangles'] == 0, 'the sharp trailing edge of a wing is not a fold')
k = np.array([[0, 0, 0], [1, 0.0005, 0], [1, -0.0005, 0], [0, 0, 1], [1, 0.0005, 1], [1, -0.0005, 1]], float)
knife = S.Model(k, np.array([[0, 1, 2], [3, 5, 4], [0, 4, 1], [0, 3, 4], [1, 5, 2], [1, 4, 5], [2, 3, 0], [2, 5, 3]]),
                np.zeros(8, int), [{'name': 'knife', 'type': 'wall'}])
check(clean(knife) and volume(knife) > 0 and knife.checks()['foldedTriangles'] == 0,
      'a knife edge turning 179.9 degrees is not a fold')
m = empty()
m.op_add_box((0, 0, 0), (1, 1, 0.001), name='plate', type='wall')
check(m.checks()['foldedTriangles'] == 0, 'a plate a thousandth thick: its rims are not folds')
# an STL whose triangles are wound at random is not folded; a fold in it is still found
m = empty()
m.op_add_sphere((0, 0, 0), 1, name='ball', type='wall')
turned = np.arange(len(m.T)) % 3 == 0
mixed = m.T.copy()
mixed[turned] = mixed[turned][:, [0, 2, 1]]
check(folds.count(m.P, mixed) == 0, 'a sphere with a third of its triangles wound the other way: no fold')
push = m.P.copy()
v = int(m.T[len(m.T)//2, 0])
ring = np.unique(m.T[(m.T == v).any(1)])
ring = ring[ring != v]
far = ring[np.argmax(np.linalg.norm(m.P[ring] - m.P[v], axis=1))]
push[v] += 1.5*(m.P[far] - m.P[v])
check(folds.count(push, mixed) == folds.count(push, m.T) > 0, 'a fold in it is found all the same')
# a needle whose height is rounding of its coordinates does not count
flat = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0.5, 1e-9, 0], [0.2, -1, 0]], float)
fan = np.array([[0, 1, 2], [1, 0, 3], [3, 0, 4], [1, 3, 4]])
check(len(folds.find(flat, fan)[0]) > 0 and folds.count(flat, fan) == 0, 'a needle a billionth high does not count')
if cad.available():
    # a blade section (NACA 0030 to 99.95 % of its chord) lofted with a twist of 0.3 rad over 0.3 chords, its
    # trailing edge rounded by a radius of 8e-6 chords, under half the import tolerance (2e-5): the
    # triangulation folds there (about 150 folded edges) and the import takes the folds out
    def half(x):
        return 0.3 * (0.2969 * np.sqrt(x) - 0.126 * x - 0.3516 * x ** 2 + 0.2843 * x ** 3 - 0.1036 * x ** 4)
    with tempfile.TemporaryDirectory() as tmp:
        f = Path(tmp) / 'twisted.step'
        gm.initialize(interruptible=False)
        gm.option.setNumber('General.Terminal', 0)
        gm.model.add('twisted')
        o = gm.model.occ
        loops = []
        for z in (0, 0.15, 0.3):
            turn = z
            at = lambda x, y: (x * math.cos(turn) - y * math.sin(turn), x * math.sin(turn) + y * math.cos(turn), z)
            x = 0.5 - 0.5 * np.cos(np.linspace(0, math.pi, 30))
            x = np.r_[x[x < 0.9985], 0.9995]
            y = half(x)
            y[-1] = 8e-6
            up = [o.addPoint(*at(a, b)) for a, b in zip(x[::-1], y[::-1])]
            lo = [up[-1]] + [o.addPoint(*at(a, -b)) for a, b in zip(x[1:], y[1:])]
            arc = o.addCircleArc(lo[-1], o.addPoint(*at(0.9995, 0)), up[0])
            loops.append(o.addCurveLoop([o.addSpline(up), o.addSpline(lo), arc]))
        o.addThruSections(loops, makeSolid=True, makeRuled=False)
        o.synchronize()
        gm.write(str(f))
        gm.finalize()
        began = time.time()
        b = S.Model.load(f)
        c = b.checks()
        said = [n for n in getattr(b, 'notes', []) if 'folded' in n]
        x = np.linspace(0, 0.9995, 200001)
        exact = 0.3 * 2 * float(np.sum((half(x[1:]) + half(x[:-1])) / 2 * np.diff(x)))   # turning keeps the area
        check(sum(c.values()) == 0 and said and near(abs(volume(b)), exact, 0.01) and time.time() - began < 120,
              'a twisted blade with a rounding under the tolerance: imported closed without folds (%s; volume %.6f'
              ' against %.6f; %.1f s)' % (said[0] if said else 'no fold reported', abs(volume(b)), exact, time.time() - began))

if cad.available():
    # two blocks side by side on a plate; the edge between them is an arc for one and a spline through points of
    # that arc, or up to 1.3e-4 of the model off it, for the other. Joined as they are, they leave crescents along the
    # edge: on such a file (a water block of five bodies) the triangulation never ended
    def crescent(f, off, R=10.0, a=0.9):
        gm.initialize(interruptible=False)
        gm.option.setNumber('General.Terminal', 0)
        gm.model.add('crescent')
        o = gm.model.occ
        o.addBox(-15, -15, -3, 30, 30, 3)
        for x, spline in ((-8, False), (13, True)):
            ends = [o.addPoint(R * math.cos(t), R * math.sin(t), 0) for t in (-a, a)]
            if spline:
                r = lambda k, t: R + off * math.cos(math.pi * t / (2 * a)) ** 2 * (1.0 if k % 2 else 0.4)
                mid = [o.addPoint(r(k, t) * math.cos(t), r(k, t) * math.sin(t), 0) for k, t in enumerate(np.linspace(-a, a, 9)[1:-1])]
                edge = o.addSpline([ends[0]] + mid + [ends[1]])
            else:
                edge = o.addCircleArc(ends[0], o.addPoint(0, 0, 0), ends[1])
            p, q = o.addPoint(x, R * math.sin(a), 0), o.addPoint(x, -R * math.sin(a), 0)
            o.extrude([(2, o.addPlaneSurface([o.addCurveLoop([edge, o.addLine(ends[1], p), o.addLine(p, q), o.addLine(q, ends[0])])]))], 0, 0, 4)
        o.synchronize()
        want = sorted(o.getMass(3, v) for _, v in gm.model.getEntities(3))
        gm.write(str(f))
        gm.finalize()
        return want
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tools' / 'parts'))
    import volumes
    with tempfile.TemporaryDirectory() as tmp:
        for off in (0.0, 1e-3, -1e-3, 4e-3):
            want = crescent(Path(tmp) / 'crescent.step', off)
            b = S.Model.load(Path(tmp) / 'crescent.step')
            got = sorted(x['volume'] for x in volumes.find(b.P, b.T))
            said = [n for n in b.notes if 'taken as one' in n]
            check(len(b.patches) == 6 and b.checks()['openEdges'] == 0 and len(got) == 3 and all(near(g, w, 0.01) for g, w in zip(got, want)) and said,
                  'bodies whose common edge is an arc in one and a spline up to %g off it in the other: three closed bodies (%s)' % (abs(off), said[0] if said else 'nothing said'))

print('close gap: the walls of an overhang carried on to the surface below')


def blocks(cells, xs, ys, zs, patch):
    """A solid of grid cells (i, j, k) between the grid lines xs, ys, zs; patch(normal axis, sign, face centre)
    names every face."""
    cells = set(cells)
    lines = (xs, ys, zs)
    P, T, R, ids, patches = [], [], [], {}, []

    def point(i, j, k):
        if (i, j, k) not in ids:
            ids[i, j, k] = len(P)
            P.append((xs[i], ys[j], zs[k]))
        return ids[i, j, k]

    for c in sorted(cells):
        for ax in range(3):
            for sign in (-1, 1):
                nb = list(c)
                nb[ax] += sign
                if tuple(nb) in cells:
                    continue
                u, v = (ax + 1) % 3, (ax + 2) % 3
                corners = []
                for du, dv in ((0, 0), (1, 0), (1, 1), (0, 1)):
                    g = list(c)
                    g[ax] += 1 if sign > 0 else 0
                    g[u] += du
                    g[v] += dv
                    corners.append(point(*g))
                if sign < 0:
                    corners.reverse()
                centre = np.mean([P[i] for i in corners], axis=0)
                name = patch(ax, sign, centre)
                if name not in patches:
                    patches.append(name)
                T += [(corners[0], corners[1], corners[2]), (corners[0], corners[2], corners[3])]
                R += [patches.index(name)] * 2
    return S.Model(np.array(P, float), np.array(T), np.array(R), [{'name': n, 'type': 'wall'} for n in patches])


def mushroom(open_ends=False, one_patch=False):
    """A slab 10 x 10 x 2 with a cap 6 wide and 1.7 high held 0.3 above it by a stem 4 wide: all round (the gap is
    a ring), or with stem and cap running the whole length (two slots open at their ends)."""
    xs, zs = [0, 2, 3, 7, 8, 10], [0, 2, 2.3, 4]
    ys = [0, 10] if open_ends else xs
    ny = len(ys) - 1
    cells = [(i, j, 0) for i in range(5) for j in range(ny)]
    cells += [(2, j, 1) for j in (range(ny) if open_ends else [2])]
    cells += [(i, j, 2) for i in (1, 2, 3) for j in (range(ny) if open_ends else (1, 2, 3))]

    def patch(ax, sign, c):
        if ax == 2 and sign < 0 and abs(c[2] - 2.3) < 1e-9:
            return 'lid'
        if ax != 2 and 2 < c[2] < 2.3 and not (open_ends and ax == 1):
            return 'back'
        if ax == 2 and sign > 0 and abs(c[2] - 2) < 1e-9 and not one_patch:
            return 'floor'
        return 'body'
    return blocks(cells, xs, ys, zs, patch)


def area(m, name):
    return float(np.linalg.norm(m.normals()[m.R == m._patch(name)], axis=1).sum() / 2)


m = mushroom()
check(clean(m) and near(volume(m), 200 + 16*0.3 + 36*1.7, 1e-12), 'mushroom: closed, volume as built')
m.apply('close_gap', patches=['lid', 'back'])
check(clean(m) and near(volume(m), 200 + 36*2.0, 1e-12), 'gap all round closed: closed surface, volume of slab and a full block')
check('lid' not in names(m) and 'back' not in names(m) and near(area(m, 'floor'), 100 - 36, 1e-12),
      'the gap faces are gone and the floor ends at the new walls')
m = mushroom()
m.apply('rotate', axis=[1, 2, 3], angle=37.0, origin=[1, 0, 2])
m.apply('scale', factor=0.004)
m.apply('close_gap', patches=['lid', 'back'])
check(clean(m) and near(volume(m), 272 * 0.004**3, 1e-9), 'the same turned in space and at millimetre size')
m = mushroom(open_ends=True)
check(clean(m) and near(volume(m), 200 + 40*0.3 + 60*1.7, 1e-12), 'slots open at their ends: closed, volume as built')
m.apply('close_gap', patches=['lid', 'back'])
check(clean(m) and near(volume(m), 200 + 60*2.0, 1e-12), 'two slots closed in one go, their open ends closed by the walls carried on')
m = mushroom()
m.apply('close_gap', patches=['lid', 'back'], gap=0.5, name='skirt')
check(clean(m) and near(volume(m), 272, 1e-12) and near(area(m, 'skirt'), 24*0.3, 1e-12),
      'with the gap given and a name: the new walls are their own patch, 24 long and 0.3 high')
m = mushroom()
msg = refused(m, 'close_gap', patches=['lid', 'back'], gap=0.1)
check(msg is not None, 'a gap given smaller than the real one: refused, geometry unchanged')
m = empty()
m.op_add_box([0, 0, 0], [1, 1, 1], faces=['inlet', 'outlet', 'floor', 'roof', 'front', 'back'], type='wall')
msg = refused(m, 'close_gap', patches=['roof'])
check(msg is not None and 'across a gap' in msg, 'a face that looks at nothing across a gap: refused, geometry unchanged')
m = mushroom(one_patch=True)
m.apply('close_gap', patches=['lid', 'back'])
check(clean(m) and near(volume(m), 272, 1e-12), 'the floor in one patch with flat walls round it: still closed right')


# ---- Fill corner -------------------------------------------------------------------------------------------------
def groove(theta, length, depth=3.0, half=8.0):
    """A block, top at z = 0, with a V groove along y whose walls ('left', 'right') stand theta degrees apart."""
    x = depth * np.tan(np.radians(theta / 2))
    line = np.array([[-half, -6], [half, -6], [half, 0], [x, 0], [0, -depth], [-x, 0], [-half, 0]], float)
    n = len(line)
    m = empty()
    m.P = np.vstack([np.c_[line[:, 0], np.full(n, y), line[:, 1]] for y in (-length/2, length/2)])
    T, reg = [], []
    for i in range(n):
        j = (i + 1) % n
        T += [[i, j, j + n], [i, j + n, i + n]]
        reg += [{3: 2, 4: 1}.get(i, 0)] * 2
    for a, b, c in ([0, 4, 6], [4, 5, 6], [0, 1, 4], [1, 2, 4], [2, 3, 4]):
        T += [[c, b, a], [a + n, b + n, c + n]]
        reg += [3, 3]
    m.T, m.R = np.array(T), np.array(reg)
    m.patches = [{'name': k, 'type': 'wall'} for k in ('block', 'left', 'right', 'ends')]
    if volume(m) < 0:
        m.T = m.T[:, ::-1]
    return m


def of(m, name):
    """The points of a patch."""
    return m.P[np.unique(m.T[m.R == m._patch(name)])]


def fill_free(m, p, r):
    """No other part of the surface within 0.9 r of the ball's centre over the points p in the middle of the filling."""
    n = m.normals()
    n = n / np.linalg.norm(n, axis=1)[:, None]
    f = np.flatnonzero(m.R == m._patch('fill'))
    c = m.P[m.T[f]].mean(1)
    k = c[:, 0] > 1.5
    centre = c[k] + r * n[f][k]
    from scipy.spatial import cKDTree
    return k.sum() > 50 and cKDTree(m.P[m.T].mean(1)).query(centre)[0].min() > 0.9 * r


m = groove(60, 24)
v = volume(m)
check(clean(m) and near(v, 24 * (16*6 - 3*3*np.tan(np.radians(30))), 1e-12), 'groove of 60 degrees: closed, volume as built')
m.apply('fill_corner', patches=['left', 'right'], radius=0.8, name='fill')
check(clean(m) and m.checks()['foldedTriangles'] == 0 and names(m) == ['block', 'left', 'right', 'ends', 'fill'],
      'its corner filled: closed, no folds, the rounding is its own patch')
p = of(m, 'fill')
middle = p[np.abs(p[:, 1]) < 6]                                  # (the filling fades out towards the ends of the groove)
d = np.hypot(middle[:, 0], middle[:, 2] + 3 - 0.8 / np.sin(np.radians(30)))
check(len(middle) > 100 and np.abs(d - 0.8).max() < 0.8 * 0.005, 'the rounding is the arc a ball of that radius leaves')
a = 0.8**2 * (1 / np.tan(np.radians(30)) - np.radians(60))       # of the filling's section
check(0.0 < volume(m) - v < 24 * a and np.abs(p[:, 1]).max() < 12, 'it adds solid, and stays clear of the faces not ticked')
walls = np.vstack([of(m, 'left'), of(m, 'right')])
off = np.abs(np.abs(walls[:, 0]) * np.cos(np.radians(30)) - (walls[:, 2] + 3) * np.sin(np.radians(30)))
check(off.max() < 0.8 * 0.005, 'the rest of both walls stays where it was')
long = groove(60, 30)
v2 = volume(long)
long.apply('fill_corner', patches=['left', 'right'], radius=0.8)
check(clean(long) and names(long) == ['block', 'left', 'right', 'ends'], 'no name given: each side keeps the patch of its wall')
check(near((volume(long) - v2 - (volume(m) - v)) / 6, a, 0.03), 'six units more of groove take six units more of filling')

t = groove(60, 24)
t.apply('rotate', axis=[1, 2, 3], angle=37.0, origin=[1, 0, 2])
t.apply('scale', factor=0.004)
t.apply('fill_corner', patches=['left', 'right'], radius=0.0032, name='left')
check(clean(t) and near((volume(t) / 0.004**3 - v) / (volume(m) - v), 1, 5e-3) and names(t) == ['block', 'left', 'right', 'ends'],
      'the same turned in space and at millimetre size, given to one of the walls')
t = groove(30, 24)
v3 = volume(t)
t.apply('fill_corner', patches=['left', 'right'], radius=0.4, name='fill')
p = of(t, 'fill')
p = p[np.abs(p[:, 1]) < 4]
d = np.hypot(p[:, 0], p[:, 2] + 3 - 0.4 / np.sin(np.radians(15)))
check(clean(t) and np.abs(d - 0.4).max() < 0.4 * 0.005, 'a groove of 30 degrees, four radii deep where the ball stops')

# a post that leans over a plate by 45 degrees: from 45 degrees on one side to 135 on the other
m = empty()
m.op_add_box([-5, -5, -2], [5, 5, 0], 'plate', type='wall')
m.op_add_cylinder([-0.85, 0, -0.85], [2.8, 0, 2.8], 1.0, 'post', type='wall', segments=48)
m.apply('boolean', operation='unite', a=['plate'], b=['post'])
k = copy.deepcopy(m)
v = volume(m)
m.apply('fill_corner', patches=['plate', 'post'], radius=0.4, name='fill')
p = of(m, 'fill')
check(clean(m) and volume(m) > v and p[:, 0].max() > 1.6 and p[:, 0].min() > -0.9,
      'a leaning post: filled where it leans over the plate, and not behind it')
check(fill_free(m, p, 0.4), 'a ball of 0.9 of the radius fits everywhere on the rounding, away from its ends')
k.apply('fill_corner', patches=['plate', 'post'], radius=0.4, angle=150, name='fill')
check(clean(k) and of(k, 'fill')[:, 0].min() < -1.4 and volume(k) > volume(m), 'with a limit of 150 degrees: all the way round')

# A flat face that the other body cuts into: the library filled it with triangles on top of each other (closed, of the
# right volume, 143 mm2 of them upside down), and cut cells at the middle of the disc came out turned round.
def joined(*steps):
    q = S.Model(np.zeros((0, 3)), np.zeros((0, 3)), [], [])
    for op, kw in steps:
        q.apply(op, **kw)
    return q


m = joined(('add_box', dict(min=[0.024, -0.001, 0.0864], max=[0.048, 0.001, 0.1056], name='blades')), ('pattern', dict(patches=['blades'], count=6, axis='z')),
           ('add_cylinder', dict(p0=[0, 0, 0.095], p1=[0, 0, 0.097], radius=0.036, name='disc', segments=96)), ('boolean', dict(operation='union', a=['blades'], b=['disc'])))
want = 48 * math.sin(2 * math.pi / 96) * 0.036 ** 2 * 0.002 + 6 * 0.002 * (0.024 * 0.0192 - 0.012 * 0.002)
check(clean(m) and m.checks()['foldedTriangles'] == 0 and abs(volume(m) - want) < 1e-4 * want, 'six blades joined with a disc: no triangle of its flat sides upside down')
m = joined(('add_box', dict(min=[-1, -1, -0.1], max=[1, 1, 0.1], name='plate')), ('add_cylinder', dict(p0=[0.1, 0.2, -0.5], p1=[0.2, 0.1, 0.6], radius=0.3, name='rod', segments=60)),
           ('boolean', dict(operation='difference', a=['plate'], b=['rod'])))
check(clean(m) and m.checks()['foldedTriangles'] == 0 and 0.68 < volume(m) < 0.8, 'a leaning hole through a plate: no fold')

for what, words, kw in (
        ('an angle narrower than the corner', 'narrowest place found is 60', dict(patches=['left', 'right'], radius=0.5, angle=40)),
        ('one wall only', 'no hollow corner', dict(patches=['left'], radius=0.5)),
        ('no radius', 'larger than zero', dict(patches=['left', 'right'], radius=0)),
        ('a ball larger than the groove', 'no hollow corner', dict(patches=['left', 'right'], radius=6)),
        ('an unknown patch', 'no patch named', dict(patches=['left', 'other'], radius=0.5))):
    msg = refused(groove(60, 12), 'fill_corner', **kw)
    check(msg is not None and words in msg, what + ': refused, geometry unchanged')
m = groove(60, 12)
m.apply('flip_patch', patch='left')
m.apply('flip_patch', patch='right')
m.apply('flip_patch', patch='block')
m.apply('flip_patch', patch='ends')
check('look at the flow' in (refused(m, 'fill_corner', patches=['left', 'right'], radius=0.5) or ''),
      'faces that look into the solid: refused, and the message says to flip them')
m = groove(60, 20)
m.op_add_box([-0.3, -2, -2.6], [0.3, 2, 2], 'bar', type='wall')
check('"bar" stands in the corner' in (refused(m, 'fill_corner', patches=['left', 'right'], radius=0.8) or ''),
      'another body where the filling would go: refused, and named')

print('%d checks failed' % len(FAILED) if FAILED else 'all checks passed')
sys.exit(1 if FAILED else 0)
