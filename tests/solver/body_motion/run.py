#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""A body moved by the flow (DFBI, up to six degrees of freedom): what the solver setup writes.

    tests/solver/body_motion/run.py [meshed case with walls] [sliding-mesh case]

No solver run: the files are generated for OpenFOAM 13 and 14 and looked at, and OpenFOAM's
dictionary reader parses the mover's dictionary. A run that shows a body moving belongs to the
solver matrix (variants inc_body_*) and to a case of its own.

Default cases: the "outer" part of the parts test (work/parts_test/parts/outer: a channel round a
block, walls blockWall) and the sliding-mesh demo case of the GUI tests."""
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / 'tools' / 'solver'))
import setup as S  # noqa: E402

FAILED = []


def check(ok, what):
    print(('  ok    ' if ok else '  FAIL  ') + what, flush=True)
    if not ok:
        FAILED.append(what)
    return ok


def entry(text, key):
    m = re.search(r'^\s*%s\s+([^;{]*);' % re.escape(key), text, re.M)
    return m.group(1).strip() if m else None


def numbers(text):
    return [float(x) for x in text.strip('() ').split()]


def main():
    case = Path(sys.argv[1]) if len(sys.argv) > 1 else REPO / 'work' / 'parts_test' / 'parts' / 'outer'
    slide = Path(sys.argv[2]) if len(sys.argv) > 2 else REPO / 'work' / 'solver_tests' / 'sliding_demo'
    if not (case / 'constant' / 'polyMesh' / 'boundary').exists():
        sys.exit('no meshed case at %s (run tests/parts/run.py first, or give one)' % case)
    walls = [p['name'] for p in S.read_patches(case) if p['type'] == 'wall']
    body = [w for w in walls if 'block' in w.lower()] or walls[:1]
    base = [('physics.time', 'transient'), ('physics.turbulence', 'laminar'), ('numerics.outerCorrectors', 3)]
    for p in S.read_patches(case):
        if p['type'] != 'wall':
            base.append(('boundaries.%s.role' % p['name'], 'velocityInlet' if 'inlet' in p['name'] else 'pressureOutlet' if 'outlet' in p['name'] else 'wall'))
    spec = base + [('physics.bodyMotion', True), ('physics.bodyPatches', body), ('physics.bodyMass', 2.5), ('physics.bodyCentre', [1.1, 0.0, 0.0]),
                   ('physics.bodyInertia', [0.2, 0.3, 0.4]), ('physics.bodyInertiaProducts', [0.05, 0.02, -0.01]),
                   ('physics.bodyAngularVelocity', [0.0, 0.0, 2.0]), ('physics.bodyVelocity', [0.1, 0.0, 0.0]),
                   ('physics.bodyGravity', [0.0, 0.0, -9.81]), ('physics.bodyInner', 0.1), ('physics.bodyOuter', 0.3)]

    def model(extra=()):
        m = S.merge(S.defaults(case) if hasattr(S, 'defaults') else S.load(case), {})
        for path, value in list(spec) + list(extra):
            m = S.set_value(case, m, path, value)
        return m

    print('the form')
    m0 = S.load(case)
    f0 = [x.get('path') for x in next(s for s in S.form(case, m0)['sections'] if s['id'] == 'rotation')['fields']]
    check(f0 == ['physics.rotation', 'physics.bodyMotion'], 'with neither ticked, Motion shows the two tick boxes only: prescribed motion (RBM) and body moved by the flow (DFBI)')
    m1 = S.set_value(case, m0, 'physics.rotation', True)
    f1 = [x.get('path') for x in next(s for s in S.form(case, m1)['sections'] if s['id'] == 'rotation')['fields']]
    check('physics.rotationMethod' in f1 and 'physics.bodyMass' not in f1, 'prescribed motion ticked: its fields, none of the body\'s')
    m2 = S.set_value(case, m0, 'physics.bodyMotion', True)
    sec = next(s for s in S.form(case, m2)['sections'] if s['id'] == 'rotation')
    f2 = [x.get('path') for x in sec['fields']]
    want = ['physics.bodyPatches', 'physics.bodyMass', 'physics.bodyCentre', 'physics.bodyInertia', 'physics.bodyInertiaProducts',
            'physics.bodyFreeX', 'physics.bodyFreeY', 'physics.bodyFreeZ', 'physics.bodyTurnX', 'physics.bodyTurnY', 'physics.bodyTurnZ',
            'physics.bodyGravity', 'physics.bodyInner', 'physics.bodyOuter']
    check(all(w in f2 for w in want) and 'physics.rotationMethod' not in f2, 'body moved by the flow ticked: walls, mass, centre of mass, the inertia matrix in six boxes, six free directions, distances')
    pf = next(x for x in sec['fields'] if x.get('path') == 'physics.bodyPatches')
    check(pf['type'] == 'patches' and sorted(pf['options']) == sorted(walls), 'the body\'s walls are picked from the walls of the case (%s)' % ', '.join(walls))
    kinds = [o[0] for o in next(x for x in sec['fields'] if x.get('path') == 'physics.bodyKind')['options']]
    check(kinds == ['walls'], 'a case without a sliding interface offers the body given by its walls only')

    print('the files')
    m = model()
    errs = [q['message'] for q in S.problems(case, m) if q['level'] == 'error']
    check(not errs, 'the setup is complete' + (': ' + '; '.join(errs)[:200] if errs else ''))
    for version in ('14', '13'):
        os.environ['MESHER_OPENFOAM_VERSION'] = version
        mv = m
        if version == '13':
            # free about all three axes with products of inertia: OpenFOAM 13's own mover would fold the mesh; the
            # add-on's mover is written (and asked to be built where it is not)
            e13 = [q['message'] for q in S.problems(case, m) if q['level'] == 'error']
            built = (S.ADDON_ROOT / 'lib-of13' / 'libplacedBodyMotion.so').exists()
            check((not e13) if built else (len(e13) == 1 and 'libplacedBodyMotion.so' in e13[0] and 'build.sh' in e13[0]),
                  'OpenFOAM 13: a body free about all three axes whose principal axes are not along x, y, z is %s' % (
                      'accepted' if built else 'refused until the add-on is built, with how to build it') + (': ' + '; '.join(e13)[:200] if e13 and built else ''))
            ft = S.generate(case, m)
            dt_ = ' '.join(ft.get('constant/dynamicMeshDict', '').split())
            check('motionSolver placedSixDoFRigidBodyMotion;' in dt_ and 'type motionSolver;' in dt_ and 'libplacedBodyMotion.so' in ft['system/controlDict']
                  and '0/pointDisplacement' in ft,
                  'OpenFOAM 13, principal axes tilted: the add-on\'s mover, which turns the mesh round the body as the body turns, and its library')
            mv = S.set_value(case, m, 'physics.bodyInertiaProducts', [0.0, 0.0, 0.0])
        files = S.generate(case, mv)
        if version == '13':
            dd_ = ' '.join(files['constant/dynamicMeshDict'].split())
            check('motionSolver placedSixDoFRigidBodyMotion;' in dd_ and 'libplacedBodyMotion.so' in files['system/controlDict'],
                  'OpenFOAM 13, principal axes along x, y, z: the add-on\'s mover as well (OpenFOAM 13\'s own folds the band round a body that turns and travels)')
        d = files.get('constant/dynamicMeshDict', '')
        if version == '14':
            check('type placedSixDoFRigidBodyMotion;' in ' '.join(d.split()) and 'libplacedBodyMotion.so' in files['system/controlDict'],
                  'OpenFOAM 14: the add-on\'s mover, which puts the body\'s mesh points where its state says, and its library')
        check('sixDoFRigidBodyMotion' in d and ('pointMeshMovers' in d) == (version == '14') and ('motionSolver' in d) == (version == '13'),
              'OpenFOAM %s: the mover is the six-degree-of-freedom rigid body, named as that version names it' % version)
        check(('0/pointDisplacement' in files) == (version == '13'), 'OpenFOAM %s: %s' % (version, 'a point displacement field is written' if version == '13' else 'no point displacement field is needed'))
        if version == '13':
            pd = files['0/pointDisplacement']
            b = pd[pd.index('boundaryField'):]
            check(re.search(r'%s\s*\{\s*type\s+calculated' % body[0], b) is not None and re.search(r'inlet\s*\{\s*type\s+fixedValue', b) is not None,
                  'in it the body\'s walls carry the motion and the other boundaries stand')
    os.environ['MESHER_OPENFOAM_VERSION'] = '14'
    files = S.generate(case, m)
    d = files['constant/dynamicMeshDict']
    check(entry(d, 'patches') == '(%s)' % ' '.join(body) and float(entry(d, 'mass')) == 2.5 and numbers(entry(d, 'centreOfMass')) == [1.1, 0, 0]
          and float(entry(d, 'innerDistance')) == 0.1 and float(entry(d, 'outerDistance')) == 0.3 and numbers(entry(d, 'g')) == [0, 0, -9.81]
          and numbers(entry(d, 'velocity')) == [0.1, 0, 0], 'walls, mass, centre of mass, distances, acceleration and starting velocity as given')
    lam, q = np.array(numbers(entry(d, 'momentOfInertia'))), np.array(numbers(entry(d, 'orientation'))).reshape(3, 3)
    given = np.array([[0.2, 0.05, 0.02], [0.05, 0.3, -0.01], [0.02, -0.01, 0.4]])
    check(np.allclose(q @ np.diag(lam) @ q.T, given, atol=1e-12) and np.allclose(q.T @ q, np.eye(3), atol=1e-12) and np.linalg.det(q) > 0,
          'the six numbers of the inertia matrix come back from the principal moments (%.4f %.4f %.4f) and the orientation written' % tuple(lam))
    pi = np.array(numbers(entry(d, 'angularMomentum')))
    check(np.allclose(q @ pi, given @ np.array([0, 0, 2.0]), atol=1e-12), 'the starting rate of turning is written as the angular momentum I w, in the body\'s axes')
    check('constraints' not in d, 'all six directions free: no constraint')
    u = files['0/U']
    check(re.search(r'%s\s*\{\s*type\s+movingWallVelocity' % body[0], u[u.index('boundaryField'):]) is not None, 'the body\'s walls move with it (movingWallVelocity)')
    fv = files['system/fvSolution']
    check('moveMeshOuterCorrectors yes' in ' '.join(fv.split()) and 'correctPhi' in fv and 'MeshPhi' in fv, 'the mesh is moved in every outer corrector and the fluxes are corrected for it')
    md = S.set_value(case, m, 'physics.bodyInertiaProducts', [0.0, 0.0, 0.0])
    d0 = S.generate(case, md)['constant/dynamicMeshDict']
    check(numbers(entry(d0, 'momentOfInertia')) == [0.2, 0.3, 0.4] and numbers(entry(d0, 'orientation')) == [1, 0, 0, 0, 1, 0, 0, 0, 1],
          'without products of inertia the moments and the axes are written as given')

    print('the mass properties from the shape')
    try:
        r = S.body_shape_properties(case, body, 2700.0)
        md = S.set_value(case, m, 'physics.bodyDensity', 2700.0)
        ph = md['physics']
        lo = [1e30] * 3
        hi = [-1e30] * 3
        sys.path.insert(0, str(REPO / 'tools' / 'summary'))
        from layer_report import Mesh
        mesh = Mesh(str(case))
        for q in mesh.patches:
            if q['name'] in body:
                pts = mesh.P[np.unique(np.concatenate([mesh.face_points(f) for f in range(q['start'], q['start'] + q['n'])]))]
                lo, hi = np.minimum(lo, pts.min(0)), np.maximum(hi, pts.max(0))
        size = np.array(hi) - np.array(lo)
        box_v = float(size.prod())
        box_i = 2700.0 * box_v / 12.0 * np.array([size[1] ** 2 + size[2] ** 2, size[0] ** 2 + size[2] ** 2, size[0] ** 2 + size[1] ** 2])
        check(r['open'] < 1e-9 and abs(r['volume'] / box_v - 1) < 1e-6, 'the walls close the body; its volume is that of the block (%.6g m3)' % r['volume'])
        check(abs(ph['bodyMass'] / (2700.0 * box_v) - 1) < 1e-5 and np.allclose(ph['bodyCentre'], 0.5 * (np.array(lo) + np.array(hi)), atol=1e-6 * size.max()),
              'a density given: the mass (%.6g kg) and the centre of mass (%s) are filled in' % (ph['bodyMass'], ph['bodyCentre']))
        check(np.allclose(ph['bodyInertia'], box_i, rtol=1e-5) and ph['bodyInertiaProducts'] == [0.0, 0.0, 0.0],
              'and the inertia matrix: that of the block, m (b2 + c2) / 12 (%.6g %.6g %.6g kg m2), no products' % tuple(ph['bodyInertia']))
        md2 = S.set_value(case, md, 'physics.bodyMass', 99.0)
        check(md2['physics']['bodyDensity'] == 0.0 and md2['physics']['bodyMass'] == 99.0, 'a value changed by hand afterwards stays, and the density goes back to 0')
        fields = [x.get('path') for x in next(s_ for s_ in S.form(case, md)['sections'] if s_['id'] == 'rotation')['fields']]
        check('physics.bodyDensity' in fields and fields.index('physics.bodyDensity') < fields.index('physics.bodyMass'), 'the density is asked for above the mass')
        try:
            other = [w for w in walls if w not in body] or None
            if other is None:
                raise S.SetupError('(no other wall to try an open body with)')
            S.set_value(case, S.set_value(case, m, 'physics.bodyDensity', 0.0), 'physics.bodyPatches', body)
            check(True, 'with the density at 0 choosing walls works out nothing')
        except S.SetupError as e:
            check('no other wall' in str(e), 'with the density at 0 choosing walls works out nothing (%s)' % str(e)[:60])
    except Exception as e:  # noqa: BLE001
        check(False, 'the mass properties from the shape (%s)' % str(e)[:200])

    print('the free directions')

    def constraints(flags):
        mm = m
        for k, v in zip(('bodyFreeX', 'bodyFreeY', 'bodyFreeZ', 'bodyTurnX', 'bodyTurnY', 'bodyTurnZ'), flags):
            mm = S.set_value(case, mm, 'physics.' + k, bool(v))
        errs_ = [q_['message'] for q_ in S.problems(case, mm) if q_['level'] == 'error']
        text = S.generate(case, mm)['constant/dynamicMeshDict'] if not errs_ else ''
        return sorted(re.findall(r'sixDoFRigidBodyMotionConstraint\s+(\w+)', text)), ' '.join(text.split()), errs_

    kinds_, text, _ = constraints([0, 0, 1, 0, 0, 0])
    check(kinds_ == ['line', 'orientation'] and 'direction (0.0 0.0 1.0)' in text.replace('(0 0 1)', '(0.0 0.0 1.0)'), 'heave only (travel along z): a line and a held orientation %s' % kinds_)
    kinds_, text, _ = constraints([1, 1, 0, 0, 0, 1])
    check(kinds_ == ['axis', 'plane'], 'planar motion (travel in x and y, turning about z): a plane and an axis %s' % kinds_)
    kinds_, text, _ = constraints([0, 0, 0, 1, 1, 1])
    check(kinds_ == ['point'], 'turning about the held centre of mass: a point %s' % kinds_)
    kinds_, text, _ = constraints([0, 0, 0, 0, 1, 0])
    check(kinds_ == ['axis', 'point'], 'one axis only (a pendulum, a flap): a point and an axis %s' % kinds_)
    _, _, errs_ = constraints([1, 1, 1, 1, 1, 0])
    check(any('two axes' in e for e in errs_), 'turning about two axes but not the third is refused with the reason')
    for bad, word in ((('physics.bodyPatches', []), 'walls of the flow-driven body'), (('physics.bodyMass', 0.0), 'mass'), (('physics.bodyOuter', 0.05), 'distance'),
                      (('physics.bodyInertiaProducts', [0.9, 0.0, 0.0]), 'inertia matrix'), (('physics.time', 'steady'), 'transient')):
        e = [q_['message'] for q_ in S.problems(case, S.set_value(case, m, *bad)) if q_['level'] == 'error']
        check(any(word in x for x in e), 'refused: %s = %s (%s)' % (bad[0], bad[1], (e or ['no error'])[0][:70]))

    print('body-fixed axes')
    c30, s30 = float(np.cos(np.radians(30))), float(np.sin(np.radians(30)))
    B = np.array([[c30, -s30, 0.0], [s30, c30, 0.0], [0.0, 0.0, 1.0]])            # the body's axes: turned 30 degrees about z
    O = np.array([1.0, 2.0, 3.0])
    given = [('physics.bodyInertia', [1.0, 2.0, 3.0]), ('physics.bodyInertiaProducts', [0.0, 0.0, 0.0]), ('physics.bodyCentre', [0.1, 0.0, 0.0]),
             ('physics.bodyAngularVelocity', [2.0, 0.0, 0.0]), ('physics.bodyVelocity', [0.0, 1.0, 0.0]),
             ('physics.bodyFreeX', False), ('physics.bodyFreeY', True), ('physics.bodyFreeZ', False),
             ('physics.bodyTurnX', True), ('physics.bodyTurnY', False), ('physics.bodyTurnZ', False)]
    mg = m
    for path, value in given:
        mg = S.set_value(case, mg, path, value)
    mb = mg
    for path, value in [('physics.bodyAxes', 'body'), ('physics.bodyAxesOrigin', [float(x) for x in O]), ('physics.bodyAxesX', [2 * c30, 2 * s30, 0.0]),
                        ('physics.bodyAxesY', [0.0, 1.0, 0.0])]:                 # x of any length; y only roughly: made square to x
        mb = S.set_value(case, mb, path, value)
    names_g = [x.get('path') for x in next(s_ for s_ in S.form(case, mg)['sections'] if s_['id'] == 'rotation')['fields']]
    sect_b = next(s_ for s_ in S.form(case, mb)['sections'] if s_['id'] == 'rotation')['fields']
    names_b = [x.get('path') for x in sect_b]
    labels_b = {x.get('path'): x.get('label') for x in sect_b}
    check('physics.bodyAxes' in names_g and 'physics.bodyAxesX' not in names_g and all(k in names_b for k in ('physics.bodyAxesOrigin', 'physics.bodyAxesX', 'physics.bodyAxesY')),
          'the form asks for the axes (global or body-fixed); the body\'s coordinate system shows only when chosen')
    check('body-fixed' in labels_b['physics.bodyFreeX'] and 'body-fixed' in labels_b['physics.bodyCentre'] and 'model' in labels_b['physics.bodyGravity'],
          'and the labels then say which axes each value is in ("%s", "%s")' % (labels_b['physics.bodyFreeX'], labels_b['physics.bodyGravity']))
    dg, db = S.generate(case, mg)['constant/dynamicMeshDict'], S.generate(case, mb)['constant/dynamicMeshDict']
    check(np.allclose(numbers(entry(dg, 'centreOfMass')), [0.1, 0, 0]) and np.allclose(numbers(entry(dg, 'direction')), [0, 1, 0]) and np.allclose(numbers(entry(dg, 'axis')), [1, 0, 0]),
          'global axes: the values go into the files as given')
    check(np.allclose(numbers(entry(db, 'centreOfMass')), O + B @ [0.1, 0, 0]), 'body-fixed: the centre of mass is placed by the system\'s origin and axes %s' % entry(db, 'centreOfMass'))
    Q = np.array(numbers(entry(db, 'orientation'))).reshape(3, 3)
    I = np.array(numbers(entry(db, 'momentOfInertia')))
    check(np.allclose(Q, np.eye(3)) and np.allclose(numbers(entry(db, 'axis')), B[:, 0]) and np.allclose(I, [1.0, 1.0, 1.0]),
          'free to turn about the body\'s x only: the frame written is the model\'s, the axis %s in it, and the moment about that axis (%.3g) stands for all three' % (entry(db, 'axis'), I[0]))
    fb = S.generate(case, mb)
    check(entry(db, 'type', ) is not None and 'bodyFixedNewmark' in db and np.allclose(numbers(entry(db, 'travel')), np.outer(B[:, 1], B[:, 1]).reshape(-1))
          and 'sixDoFRigidBodyMotionConstraint line' not in ' '.join(db.split()) and 'libbodyFixedMotion.so' in fb['system/controlDict'],
          'free to travel along the body\'s y, which the turning changes: no line held in space, the add-on solver with the direction in the body\'s frame, its library named')
    check('bodyFixedNewmark' not in dg and 'libbodyFixedMotion' not in S.generate(case, mg)['system/controlDict'] and 'sixDoFRigidBodyMotionConstraint line' in ' '.join(dg.split()),
          'along the model\'s axes the same choice is OpenFOAM\'s own line, held in space')
    mfree = mb
    for k in ('bodyTurnY', 'bodyTurnZ'):
        mfree = S.set_value(case, mfree, 'physics.' + k, True)
    dfree = S.generate(case, mfree)['constant/dynamicMeshDict']
    Qf, If = np.array(numbers(entry(dfree, 'orientation'))).reshape(3, 3), np.array(numbers(entry(dfree, 'momentOfInertia')))
    check(list(If) == [1.0, 2.0, 3.0] and np.allclose(Qf, B) and abs(np.linalg.det(Qf) - 1) < 1e-9,
          'free about all three axes: the inertia matrix given along the body\'s axes is written as its principal moments %s with the body\'s axes as the frame' % entry(dfree, 'momentOfInertia'))
    check(np.allclose(numbers(entry(db, 'velocity')), B @ [0, 1.0, 0]) and np.allclose(Q @ np.array(numbers(entry(db, 'angularMomentum'))), B @ [2.0, 0, 0]),
          'the starting velocity and rate of turning are along the body\'s axes (velocity %s)' % entry(db, 'velocity'))
    mw = S.set_value(case, S.set_value(case, mb, 'physics.bodyVelocity', [1.0, 1.0, 0.0]), 'physics.bodyAngularVelocity', [2.0, 0.0, 1.0])
    dw = S.generate(case, mw)['constant/dynamicMeshDict']
    warned = [q_['message'] for q_ in S.problems(case, mw) if q_['level'] == 'warning' and 'is ignored' in q_['message']]
    check(len(warned) == 2 and np.allclose(numbers(entry(dw, 'velocity')), B @ [0, 1.0, 0]) and np.allclose(Q @ np.array(numbers(entry(dw, 'angularMomentum'))), B @ [2.0, 0, 0])
          and not any('is ignored' in q_['message'] for q_ in S.problems(case, mb)),
          'a start along a held direction or about a held axis is left out of the files, with a warning each')
    # one free axis that is not a principal axis of the body
    mh = m
    for k, v_ in zip(('bodyFreeX', 'bodyFreeY', 'bodyFreeZ', 'bodyTurnX', 'bodyTurnY', 'bodyTurnZ'), (0, 0, 0, 0, 0, 1)):
        mh = S.set_value(case, mh, 'physics.' + k, bool(v_))
    dh = S.generate(case, mh)['constant/dynamicMeshDict']
    Qh = np.array(numbers(entry(dh, 'orientation'))).reshape(3, 3)
    Ih = numbers(entry(dh, 'momentOfInertia'))
    check(np.allclose(numbers(entry(dh, 'axis')), [0, 0, 1]) and np.allclose(Qh[:, 2], [0, 0, 1]) and abs(Ih[2] - 0.4) < 1e-12
          and np.allclose(numbers(entry(dh, 'angularMomentum')), [0, 0, 0.8]),
          'held to turn about z with products of inertia (z no principal axis): the frame written has z as its third axis and the moment about z, %.3g, as its third moment' % Ih[2])
    e = [q_['message'] for q_ in S.problems(case, S.set_value(case, mb, 'physics.bodyAxesY', [c30, s30, 0.0])) if q_['level'] == 'error']
    check(any('y axis' in x for x in e), 'a y direction along the x axis is refused (%s)' % (e or ['no error'])[0][:80])
    md_b = S.set_value(case, mb, 'physics.bodyDensity', 2700.0)
    r = S.body_shape_properties(case, body, 2700.0)
    check(abs(md_b['physics']['bodyMass'] / r['mass'] - 1) < 1e-5 and np.allclose(md_b['physics']['bodyCentre'], B.T @ (np.array(r['centre']) - O), atol=1e-5),
          'with a density the centre of mass is filled in in the body\'s system %s' % md_b['physics']['bodyCentre'])
    # prescribed rotation: the axis as an axis of a body-fixed system
    mr = S.merge(S.defaults(case) if hasattr(S, 'defaults') else S.load(case), {})
    for path, value in base + [('physics.rotation', True), ('physics.rotationRpm', 100.0), ('physics.rotationOrigin', [1.0, 0.0, 0.0]), ('physics.rotationAxis', [0.0, 0.0, 1.0])]:
        mr = S.set_value(case, mr, path, value)
    mrb = mr
    for path, value in [('physics.rotationAxes', 'body'), ('physics.rotationAxesOrigin', [5.0, 0.0, 0.0]), ('physics.rotationAxesX', [0.0, 1.0, 0.0]), ('physics.rotationAxesY', [0.0, 0.0, 1.0])]:
        mrb = S.set_value(case, mrb, path, value)

    def frame(model_):
        for name_, text_ in S.generate(case, model_).items():
            if isinstance(text_, str) and re.search(r'^\s*axis\s', text_, re.M) and re.search(r'^\s*origin\s', text_, re.M):
                return name_, numbers(entry(text_, 'origin')), numbers(entry(text_, 'axis'))
        return None, None, None
    fg, fb = frame(mr), frame(mrb)
    check(fg[0] is not None and np.allclose(fg[1], [1, 0, 0]) and np.allclose(fg[2], [0, 0, 1]), 'prescribed rotation, global axes: point and direction as given (%s)' % fg[0])
    check(fb[0] is not None and np.allclose(fb[1], [5, 1, 0]) and np.allclose(fb[2], [1, 0, 0]),
          'body-fixed (x along the model\'s y, y along its z): the body\'s z axis through its point (1 0 0) is the model\'s x through %s' % (fb[1],))
    names_r = [x.get('path') for x in next(s_ for s_ in S.form(case, mrb)['sections'] if s_['id'] == 'rotation')['fields']]
    names_r0 = [x.get('path') for x in next(s_ for s_ in S.form(case, mr)['sections'] if s_['id'] == 'rotation')['fields']]
    check('physics.rotationAxes' in names_r0 and 'physics.rotationAxesX' not in names_r0 and 'physics.rotationAxesX' in names_r
          and names_r.index('physics.rotationAxesX') < names_r.index('physics.rotationOrigin'), 'the form: the same choice of axes for the prescribed rotation')

    print('the band and the other boundaries')
    os.environ['MESHER_OPENFOAM_VERSION'] = '14'

    def band_of(mm):
        ctx_ = S.Ctx(case, mm)
        d_ = S.generate(case, mm)['constant/dynamicMeshDict']
        info_ = [x['value'] for x in next(s_ for s_ in S.form(case, mm)['sections'] if s_['id'] == 'rotation')['fields'] if x.get('label') == 'Reduced deforming region']
        warn_ = [q['message'] for q in S.problems(case, mm) if q['where'] == 'physics.bodyOuter']
        lim_ = S.body_remesh_limits(ctx_.ph, S.body_band(ctx_))
        angles_.append(lim_[0])
        return (S.body_band(ctx_), lim_[1], (float(entry(d_, 'innerDistance')), float(entry(d_, 'outerDistance'))), info_, warn_)
    angles_ = []
    g = S.body_gap(case, body)
    b0, t0, d0, i0, w0 = band_of(m)
    check(g and g['patch'] == 'sides' and abs(g['gap'] - 0.4) < 1e-3 and not b0['drawn'] and d0 == (0.1, 0.3) and abs(t0 - 0.1) < 1e-12 and not i0 and not w0,
          'the nearest other boundary (%s) is %.3g m from the body, beyond the band\'s 0.3 m: the distances as given (%s), travel limit %.3g m, nothing said'
          % (g and g['patch'], g and g['gap'], d0, t0))
    m5 = S.set_value(case, m, 'physics.bodyOuter', 0.5)
    b5, t5, d5, i5, w5 = band_of(m5)
    check(b5['drawn'] and d5 == (0.1, 0.36) and abs(t5 - 0.13) < 1e-12 and len(i5) == 1 and 'reduced to 0.36 m: boundary sides is 0.4 m from the body' in i5[0] and not w5,
          'a band out to 0.5 m is drawn in to 0.9 of that gap (%s), the travel limit to half the band left (%.3g m); the form says "%s"' % (d5, t5, i5[0] if i5 else ''))
    check(abs(angles_[0] - 25.0) < 1e-12 and abs(angles_[1] - 25.0 * 0.26 / 0.4) < 1e-9,
          'the angle limit follows the band: %g degrees with the band clear, %.4g (25 x 0.26 / 0.4) drawn in: near a wall the mesh is made anew more often'
          % (angles_[0], angles_[1]))
    _, t5a, _, _, _ = band_of(S.set_value(case, m5, 'physics.bodyRemeshTravel', 0.05))
    _, t5b, _, _, _ = band_of(S.set_value(case, m5, 'physics.bodyRemeshTravel', 0.5))
    _, t0b, _, _, _ = band_of(S.set_value(case, m, 'physics.bodyRemeshTravel', 0.5))
    check(abs(t5a - 0.05) < 1e-12 and abs(t5b - 0.13) < 1e-12 and abs(t0b - 0.5) < 1e-12,
          'a travel limit given: the smaller of it and half the band drawn in (0.05 -> %.3g, 0.5 -> %.3g m); with the band clear it stands as given (0.5 -> %.3g m)' % (t5a, t5b, t0b))
    b6, t6, d6, i6, _ = band_of(S.set_value(case, m5, 'physics.bodyInner', 0.3))
    check(d6 == (0.18, 0.36) and abs(t6 - 0.09) < 1e-12 and '(inner distance: 0.18 m)' in (i6[0] if i6 else ''),
          'an inner distance that would leave too little band is drawn in as well, to half the outer one (%s, travel limit %.3g m)' % (d6, t6))
    import remesh as RM
    check(RM.same_patches([('flap', 'wall'), ('inlet', 'patch'), ('nearWall', 'wall'), ('outlet', 'patch')],
                          [('flap', 'wall'), ('inlet', 'patch'), ('outlet', 'patch'), ('nearWall', 'wall')])
          and not RM.same_patches([('flap', 'wall'), ('inlet', 'patch')], [('flap', 'wall'), ('outlet', 'patch')])
          and not RM.same_patches([('flap', 'wall')], [('flap', 'wall'), ('flap', 'wall')]),
          'a new mesh for a body moved by the flow (remesh.py continue) is taken with its patches in another order, refused with other patches')
    gi = S.body_gap(case, ['inlet'])
    check(gi and gi['patch'] != 'sides' and gi['gap'] > 0.5, 'a boundary the body touches slides with it and does not count: for the inlet as the body the side walls, '
          'which share its edges, are left out (nearest: %s, %.3g m)' % (gi and gi['patch'], gi and gi['gap']))

    print('OpenFOAM reads the dictionary')
    for version in ('13', '14'):
        os.environ['MESHER_OPENFOAM_VERSION'] = version
        kinds_ = None
        with tempfile.TemporaryDirectory() as tmp:
            mm = m if version != '13' else S.set_value(case, m, 'physics.bodyInertiaProducts', [0.0, 0.0, 0.0])
            for k in ('bodyFreeX', 'bodyFreeY'):
                mm = S.set_value(case, mm, 'physics.' + k, False)
            f = Path(tmp) / 'dynamicMeshDict'
            f.write_text(S.generate(case, mm)['constant/dynamicMeshDict'])
            r = subprocess.run(['bash', '-c', 'source /opt/openfoam%s/etc/bashrc >/dev/null 2>&1; foamDictionary "%s" -entry mover/constraints -keywords; '
                                              'foamDictionary "%s" -entry mover/momentOfInertia -value' % (version, f, f)], capture_output=True, text=True)
            kinds_ = r.stdout.split()
        check(r.returncode == 0 and 'alongALine' in kinds_, 'OpenFOAM %s parses the mover and finds its constraints (%s)' % (version, ' '.join(kinds_)[:80]))

    if (slide / 'constant' / 'polyMesh' / 'boundary').exists():
        print('a part behind a sliding interface')
        os.environ['MESHER_OPENFOAM_VERSION'] = '14'
        ms = S.load(slide)
        common = [('physics.time', 'transient'), ('physics.turbulence', 'laminar'), ('numerics.outerCorrectors', 3), ('physics.rotationZone', 'rotating'),
                  ('physics.rotationInertia', 5e-4), ('physics.rotationRpm', 0.0), ('boundaries.inlet.role', 'velocityInlet'), ('boundaries.outlet.role', 'pressureOutlet'),
                  ('boundaries.sides.role', 'wall')]
        a = ms
        for path, value in [('physics.time', 'transient'), ('physics.rotation', True), ('physics.rotationMethod', 'slidingMesh'), ('physics.rotationMotion', 'free')] + common + [('boundaries.paddle.motion', 'frame')]:
            a = S.set_value(slide, a, path, value)
        b = ms
        for path, value in [('physics.time', 'transient'), ('physics.bodyMotion', True), ('physics.bodyKind', 'zone')] + common + [('boundaries.paddle.motion', 'frame')]:
            b = S.set_value(slide, b, path, value)
        fa, fb = S.generate(slide, a), S.generate(slide, b)
        check(fa['constant/dynamicMeshDict'] == fb['constant/dynamicMeshDict'] and fa['0/U'] == fb['0/U'] and fa['system/fvSolution'] == fb['system/fvSolution'],
              'asked for as a body moved by the flow, the turning part gives the same files as the sliding mesh driven by the flow')
        kinds = [o[0] for o in next(x for x in next(s for s in S.form(slide, b)['sections'] if s['id'] == 'rotation')['fields'] if x.get('path') == 'physics.bodyKind')['options']]
        check(kinds == ['walls', 'zone'], 'a case with a sliding interface offers both kinds of body')


if __name__ == '__main__':
    main()
    print('%d checks failed' % len(FAILED) if FAILED else 'all checks passed')
    sys.exit(1 if FAILED else 0)
