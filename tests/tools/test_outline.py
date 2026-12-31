#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Slabs from outlines (tools/preprocess/outline.py), a patch cut along a line, small bodies subtracted: seconds."""
import math
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(REPO / 'tools' / 'preprocess'), str(REPO / 'tools' / 'mesher_mcp')]
import numpy as np  # noqa: E402
import outline  # noqa: E402
from surface import Model, OpError  # noqa: E402

bad = 0


def check(name, ok, detail=''):
    global bad
    bad += not ok
    print('  %s %s%s' % ('ok  ' if ok else 'FAIL', name, '' if ok else '  ' + str(detail)))


def new():
    return Model(np.zeros((0, 3)), np.zeros((0, 3), np.int64), np.zeros(0, np.int64), [], 'new')


def volume(m):
    q = m.P[m.T]
    return float(np.einsum('ij,ij->i', q[:, 0], np.cross(q[:, 1], q[:, 2])).sum() / 6)


def closed(m):
    return not any(m.checks().values())


def names(m):
    return [p['name'] for p in m.patches]


for sid in outline.SHAPES:
    for plane in ('xy', 'xz', 'yz'):
        m = new()
        m.apply('add_outline', shape=sid, plane=plane)
        rows, own = outline.shape(sid)
        L = outline.oriented(rows)
        t = own or outline.suggested_thickness(L)
        want = t * sum(outline.area(q['xy']) for q in L)
        check('%s in the plane %s: closed, facing out, the right volume' % (sid, plane), closed(m) and abs(volume(m) / want - 1) < 1e-9, (m.checks(), volume(m), want))
    tri = outline.fill_loops(L)
    check('%s filled by cutting ears' % sid, len(tri) == sum(len(q['xy']) for q in L) + 2 * sum(q['hole'] for q in L) - 2, len(tri))

m = new()
m.apply('add_outline', shape='pipe', values={'length': 2, 'radius': '0,5'}, thickness=0.25)
check('dimensions and thickness as given', abs(volume(m) - 0.25) < 1e-12 and names(m)[-2:] == ['back', 'front'], volume(m))
check('the axis is a symmetry plane, the outlet a patch, the wall a wall', {p['name']: p['type'] for p in m.patches}
      == {'axis': 'symmetryPlane', 'outlet': 'patch', 'wall': 'wall', 'inlet': 'patch', 'back': 'symmetryPlane', 'front': 'symmetryPlane'}, m.patches)

# an arc, a smooth curve, a hole and a body in the hole
rows = [dict(kind='start', x=0, y=0), dict(kind='line', x=2, y=0, patch='floor'), dict(kind='arc', x=2, y=2, u=3, v=1, patch='bend'), dict(kind='line', x=0, y=2, patch='roof'),
        dict(kind='curve', x=0, y=0, points='-0.2 1.5; -0.2 0.5', patch='bow'), dict(kind='circle', x=1, y=1, r=0.5, patch='hole'), dict(kind='circle', x=1, y=1, r=0.2, patch='core')]
L = outline.oriented(rows, 360)
A = sum(outline.area(q['xy']) for q in L)
bow = -sum(0.5 * (a[0] + b[0]) * (b[1] - a[1]) for a, b in [(p, q) for p, q in zip(outline.curve([(0, 2), (-0.2, 1.5), (-0.2, 0.5), (0, 0)], 360)[:-1], outline.curve([(0, 2), (-0.2, 1.5), (-0.2, 0.5), (0, 0)], 360)[1:])])
check('the area with an arc and circles', abs(A - (4 + math.pi / 2 - math.pi * 0.25 + math.pi * 0.04) - 0.3) < 0.1, A)
check('a loop in a loop is a hole, one in the hole a body', [q['hole'] for q in L] == [False, True, False])
m = new()
m.apply('add_outline', rows=rows, thickness=1)
check('and the slab of it is closed', closed(m) and set(names(m)) == {'floor', 'bend', 'roof', 'bow', 'hole', 'core', 'back', 'front'}, names(m))

for what, r, word in (('a crossing outline', [dict(kind='start', x=0, y=0), dict(kind='line', x=1, y=1), dict(kind='line', x=1, y=0), dict(kind='line', x=0, y=1)], 'crosses'),
                      ('a row before the start', [dict(kind='line', x=0, y=1)], 'start'), ('a missing number', [dict(kind='start', x=0, y='')], 'number')):
    check('%s is refused in plain words' % what, word in outline.preview(r)['problem'], outline.preview(r))
    try:
        new().apply('add_outline', rows=r)
        check('... by the operation too', False)
    except OpError:
        pass

r = outline.read_table('NACA 0012\n1.0 0.0\n0.5 0.05\n0.0 0.0\n0.5 -0.05\n1.0 0.0\n')
check('a table of x y columns', len(r) == 2 and len(r[1]['points']) == 3, r)
r = outline.read_table('x,y\n0,0,a\n1,0,floor\n1,1,out\n0,1,roof\n')
check('a table with patch names', [q.get('patch') for q in r[1:]] == ['floor', 'out', 'roof'], r)

m = new()
m.apply('add_box', min=[0, 0, 0], max=[1, 1, 1], faces=['a', 'b', 'c', 'c', 'd', 'd'])
m.apply('split_by_plane', patches=['a'], origin=[0, 0.3, 0], normal=[0, 1, 0], name='a2')
q = m.P[m.T[m.R == names(m).index('a2')]]
area = 0.5 * np.linalg.norm(np.cross(q[:, 1] - q[:, 0], q[:, 2] - q[:, 0]), axis=1).sum()
check('a flat face cut along a line: exactly there, and still closed', abs(area - 0.7) < 1e-12 and closed(m) and abs(volume(m) - 1) < 1e-12, (area, m.checks()))
try:
    m.apply('split_by_plane', patches=['b'], origin=[0, 3, 0], normal=[0, 1, 0])
    check('a plane beside the patch is refused', False)
except OpError:
    check('a plane beside the patch is refused', True)

try:
    import vtk  # noqa: F401
    m = new()
    m.apply('add_box', min=[0, 0, 0], max=[0.1, 0.1, 0.1], name='box')
    m.apply('add_sphere', centre=[0, 0.05, 0.05], radius=0.00075, name='nose')
    m.apply('boolean', operation='difference', a=['box'], b=['nose'])
    gone = 1e-3 - volume(m)
    check('a round nose of 0.75 mm taken out of a box', closed(m) and abs(gone / (2 / 3 * math.pi * 0.00075 ** 3) - 1) < 0.02, gone)
except ImportError:
    print('  skipped: subtracting needs the VTK module')

print('outline: %s' % ('all checks passed' if not bad else '%d FAILED' % bad))
sys.exit(1 if bad else 0)
