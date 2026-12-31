#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Springs and dampers on a body moved by the flow: what the solver setup writes, run by OpenFOAM's own rigid body.

    tests/solver/body_motion/restraints.py [meshed case with walls]      # OpenFOAM 13 and 14, whichever are built

The setup writes the mover (constant/dynamicMeshDict) for a meshed case; its dictionary is given as it stands to
the program bodyFixedMotionTest (tools/solver/openfoam), which drives OpenFOAM's sixDoFRigidBodyMotion by
itself: no mesh and no flow, only the springs and dampers (and the constraints) act. The motion is compared with
the exact one:

  spring         free along x only, a spring of stiffness k on the centre of mass, started at speed v0:
                 x = v0/w sin(w t), w = sqrt(k/m)
  damped spring  the same with damping c along the spring: the amplitude falls as exp(-c t / 2m)
  damper         a damper alone on the travel: v = v0 exp(-c t / m)
  turning spring free to turn about z only, a turning spring kt: angle = w0/W sin(W t), W = sqrt(kt / Izz)
  turning damper the rate of turning falls as exp(-ct t / Izz)
  all three      free about all three axes, a turning spring: about each axis the same period
  a new mesh     the springs carry on across tools/solver/remesh.py continue: the motion of a run that stops
                 half way and goes on from the state the mover saved is that of the run that does not stop
                 (a spring pulling at a point off the centre, the body turning about z and travelling in x-y)

The default case is the "outer" part of the parts test (work/parts_test/parts/outer)."""
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / 'tools' / 'solver'))
import setup as S  # noqa: E402

PREFIX = Path(os.environ.get('MESHER_OF_MODELS', str(REPO / 'work' / 'of_models')))
FAILED = []


def check(ok, what):
    print(('  ok    ' if ok else '  FAIL  ') + what, flush=True)
    if not ok:
        FAILED.append(what)
    return ok


def mover_text(d):
    """The body of the mover dictionary in a dynamicMeshDict."""
    i = d.index('mover')
    j = d.index('{', i)
    depth, k = 0, j
    while True:
        if d[k] == '{':
            depth += 1
        elif d[k] == '}':
            depth -= 1
            if depth == 0:
                return d[j + 1:k]
        k += 1


def drive(version, work, name, dyn, dt, steps, iterations=3):
    """Run OpenFOAM's rigid body from the mover the setup wrote. -> rows t, x(3), v(3), w(3), Q(9)
    iterations: calls per time step, as the flow solver calls the mover once per outer corrector (the setup writes 3
    and moves the mesh in each). The springs act on the state of the call before: with one call per step the swing
    is off by 2 %, with three by 0.02 %."""
    body = mover_text(dyn)
    # (the mover's own type and libraries are read and ignored by the rigid body)
    text = body + '\ntestDeltaT %.15g;\ntestSteps %d;\ntestIterations %d;\nreport off;\n' % (dt, steps, iterations)
    f = work / (name + '.dict')
    f.write_text(text)
    exe = PREFIX / ('bin-of%s' % version) / 'bodyFixedMotionTest'
    r = subprocess.run(['bash', '-c', 'source /opt/openfoam%s/etc/bashrc >/dev/null 2>&1; "%s" "%s"' % (version, exe, f)],
                       capture_output=True, text=True)
    rows = [[float(x) for x in line.split()[1:]] for line in r.stdout.splitlines() if line.startswith('STATE')]
    if len(rows) != steps:
        said = ' | '.join(x.strip() for x in (r.stdout + r.stderr).splitlines() if x.strip() and not x.startswith('STATE'))
        raise RuntimeError('%s: %d of %d steps; %s' % (name, len(rows), steps, said[-1500:]))
    return np.array(rows)


def angle_z(rows):
    """The angle turned about z, from the orientation (columns: body axes in the model)."""
    return np.unwrap(np.arctan2(rows[:, 13], rows[:, 10]))


def one_version(version, case, base):
    exe = PREFIX / ('bin-of%s' % version) / 'bodyFixedMotionTest'
    if not exe.exists():
        print('OpenFOAM %s: not built (tools/solver/openfoam/build.sh%s)' % (version, '' if version == '13' else ', with OPENFOAM_VERSION=%s' % version))
        return False
    print('OpenFOAM %s' % version)
    os.environ['MESHER_OPENFOAM_VERSION'] = version
    work = REPO / 'work' / 'body_restraints' / ('of' + version)
    work.mkdir(parents=True, exist_ok=True)

    def model(extra):
        m = S.load(case)
        for path, value in list(base) + list(extra):
            m = S.set_value(case, m, path, value)
        return m

    def dyn(m):
        errs = [q['message'] for q in S.problems(case, m) if q['level'] == 'error']
        if errs:
            raise RuntimeError('setup refused: ' + '; '.join(errs))
        return S.generate(case, m)['constant/dynamicMeshDict']

    mass, c0 = 2.0, np.array([1.1, 0.0, 0.0])
    only_x = [('physics.bodyFreeY', False), ('physics.bodyFreeZ', False), ('physics.bodyTurnX', False), ('physics.bodyTurnY', False),
              ('physics.bodyTurnZ', False)]
    only_turn_z = [('physics.bodyFreeX', False), ('physics.bodyFreeY', False), ('physics.bodyFreeZ', False), ('physics.bodyTurnX', False),
                   ('physics.bodyTurnY', False)]

    # spring
    k, v0 = 50.0, 0.3
    w = np.sqrt(k / mass)
    m = model(only_x + [('physics.bodyVelocity', [v0, 0, 0]), ('physics.bodyRestraints', True), ('physics.bodySpringStiffness', k)])
    d = dyn(m)
    flat = ' '.join(d.split())
    pts = {key: [float(x) for x in re.search(r'%s \(([^)]*)\)' % key, flat).group(1).split()] for key in ('anchor', 'refAttachmentPt')}
    check('sixDoFRigidBodyMotionRestraint linearSpring;' in flat and pts['anchor'] == [1.1, 0, 0] and pts['refAttachmentPt'] == [1.1, 0, 0],
          'a spring is written as OpenFOAM\'s linearSpring, from the centre of mass to the fixed point where it starts (left as they are)')
    r = drive(version, work, 'spring', d, 1e-3, 2000)
    t = r[:, 0]
    exact = c0[0] + v0 / w * np.sin(w * t)
    err = np.abs(r[:, 1] - exact).max()
    check(err < 1e-3 * v0 / w, 'spring: the body swings as x = v0/w sin(w t), w = sqrt(k/m) = %.3f rad/s (largest error %.2g m of an amplitude %.3f m)' % (w, err, v0 / w))

    # damped spring
    c = 1.2
    m = model(only_x + [('physics.bodyVelocity', [v0, 0, 0]), ('physics.bodyRestraints', True), ('physics.bodySpringStiffness', k),
                        ('physics.bodySpringDamping', c)])
    r = drive(version, work, 'spring_damped', dyn(m), 1e-3, 4000)
    t = r[:, 0]
    zeta = c / (2 * mass)
    wd = np.sqrt(w * w - zeta * zeta)
    exact = c0[0] + v0 / wd * np.exp(-zeta * t) * np.sin(wd * t)
    err = np.abs(r[:, 1] - exact).max()
    check(err < 1e-3 * v0 / w, 'damped spring: the swing dies away as exp(-c t / 2m) (largest error %.2g m; amplitude after 4 s %.3f of the start)' % (err, np.exp(-zeta * 4)))

    # damper alone
    cd = 0.8
    m = model(only_x + [('physics.bodyVelocity', [v0, 0, 0]), ('physics.bodyRestraints', True), ('physics.bodyDamper', cd)])
    d = dyn(m)
    check('linearDamper' in d and 'linearSpring' not in d, 'a damper alone is written as linearDamper, and no spring with it')
    r = drive(version, work, 'damper', d, 1e-3, 2000)
    t = r[:, 0]
    err = np.abs(r[:, 4] - v0 * np.exp(-cd * t / mass)).max()
    check(err < 1e-3 * v0, 'damper: the speed falls as v0 exp(-c t / m) (largest error %.2g m/s)' % err)

    # turning spring about z
    izz, kt, w0 = 0.4, 3.0, 1.5
    W = np.sqrt(kt / izz)
    m = model(only_turn_z + [('physics.bodyInertia', [0.2, 0.3, izz]), ('physics.bodyInertiaProducts', [0.0, 0.0, 0.0]),
                             ('physics.bodyAngularVelocity', [0, 0, w0]), ('physics.bodyRestraints', True), ('physics.bodyTurnSpringStiffness', kt)])
    d = dyn(m)
    ro = re.search(r'referenceOrientation \(([^)]*)\)', ' '.join(d.split()))
    check('linearAxialAngularSpring' in d and ro is not None and np.allclose([float(x) for x in ro.group(1).split()], np.eye(3).reshape(-1)),
          'a turning spring with one free axis is written as linearAxialAngularSpring about that axis, relaxed at the starting attitude')
    r = drive(version, work, 'turn_spring', d, 1e-3, 3000)
    t = r[:, 0]
    a = angle_z(r)
    err = np.abs(a - w0 / W * np.sin(W * t)).max()
    check(err < 1e-3 * w0 / W, 'turning spring: the body swings about z as w0/W sin(W t), W = sqrt(kt/Izz) = %.3f rad/s (largest error %.2g rad of %.3f)' % (W, err, w0 / W))

    # turning damper
    ct = 0.25
    m = model(only_turn_z + [('physics.bodyInertia', [0.2, 0.3, izz]), ('physics.bodyInertiaProducts', [0.0, 0.0, 0.0]),
                             ('physics.bodyAngularVelocity', [0, 0, w0]), ('physics.bodyRestraints', True), ('physics.bodyTurnDamper', ct)])
    d = dyn(m)
    r = drive(version, work, 'turn_damper', d, 1e-3, 3000)
    t = r[:, 0]
    err = np.abs(r[:, 9] - w0 * np.exp(-ct * t / izz)).max()
    check('sphericalAngularDamper' in d and err < 1e-3 * w0, 'turning damper (sphericalAngularDamper): the rate of turning falls as exp(-ct t / Izz) (largest error %.2g rad/s)' % err)

    # all three axes free, turning spring
    m = model([('physics.bodyFreeX', False), ('physics.bodyFreeY', False), ('physics.bodyFreeZ', False),
               ('physics.bodyInertia', [izz, izz, izz]), ('physics.bodyInertiaProducts', [0.0, 0.0, 0.0]),
               ('physics.bodyAngularVelocity', [0, 0, w0]), ('physics.bodyRestraints', True), ('physics.bodyTurnSpringStiffness', kt)])
    d = dyn(m)
    r = drive(version, work, 'turn_spring_3', d, 1e-3, 3000)
    t = r[:, 0]
    # OpenFOAM's spherical spring pulls with stiffness x sin(angle) (a pendulum), its axial one with stiffness x angle
    th, om, h, pend = 0.0, w0, 1e-5, []
    f = lambda a: -kt / izz * np.sin(a)                                # noqa: E731
    for i in range(int(round(t[-1] / h)) + 1):
        pend.append(th)
        k1t, k1o = om, f(th)
        k2t, k2o = om + 0.5 * h * k1o, f(th + 0.5 * h * k1t)
        k3t, k3o = om + 0.5 * h * k2o, f(th + 0.5 * h * k2t)
        k4t, k4o = om + h * k3o, f(th + h * k3t)
        th, om = th + h / 6 * (k1t + 2 * k2t + 2 * k3t + k4t), om + h / 6 * (k1o + 2 * k2o + 2 * k3o + k4o)
    exact = np.interp(t, np.arange(len(pend)) * h, pend)
    err = np.abs(angle_z(r) - exact).max()
    lin = np.abs(angle_z(r) - w0 / W * np.sin(W * t)).max()
    check('sphericalAngularSpring' in d and err < 1e-3 * w0 / W,
          'free about all three axes: sphericalAngularSpring, about z a pendulum, moment kt sin(angle) (largest error %.2g rad; %.2g from a linear spring)' % (err, lin))

    # across a new mesh: a run that stops half way and goes on from the saved state equals the one that does not
    spec = [('physics.bodyFreeZ', False), ('physics.bodyTurnX', False), ('physics.bodyTurnY', False),
            ('physics.bodyInertia', [0.2, 0.3, izz]), ('physics.bodyInertiaProducts', [0.0, 0.0, 0.0]),
            ('physics.bodyVelocity', [0.2, 0.1, 0]), ('physics.bodyAngularVelocity', [0, 0, w0]), ('physics.bodyRestraints', True),
            ('physics.bodySpringStiffness', k), ('physics.bodySpringAttach', [1.3, 0.05, 0.0]), ('physics.bodySpringAnchor', [1.2, -0.1, 0.0]),
            ('physics.bodySpringRestLength', 0.1), ('physics.bodySpringDamping', 0.3), ('physics.bodyTurnSpringStiffness', kt),
            ('physics.bodyTurnSpringDamping', 0.05)]
    m = model(spec)
    whole = drive(version, work, 'whole', dyn(m), 1e-3, 1600)
    first = drive(version, work, 'first', dyn(m), 1e-3, 800)
    s = first[-1]
    qs = s[10:19].reshape(3, 3)
    # what tools/solver/remesh.py continue keeps (one free axis of turning: the frame starts again from the model's axes)
    import remesh as RM  # noqa: F401  (the same rule, written out here: see continue_body)
    turned = qs                                                        # turned since the very start (the start frame is the model's axes)
    moments = np.array([0.2, 0.3, izz])
    pi_model = np.diag(moments) @ (qs.T @ s[7:10])                     # angular momentum in the body's frame, as OpenFOAM keeps it
    state = {'time': float(s[0]), 'centre': [float(x) for x in s[1:4]], 'orientation': [1, 0, 0, 0, 1, 0, 0, 0, 1],
             'velocity': [float(x) for x in s[4:7]], 'angularMomentum': [float(x) for x in qs @ pi_model],
             'turned': [float(x) for x in turned.reshape(-1)]}
    m2 = dict(m, physics=dict(m['physics'], bodyState=state))
    d2 = dyn(m2)
    second = drive(version, work, 'second', d2, 1e-3, 800)
    # the second run starts in the model's axes: its orientation times what was turned before is the whole run's
    q_whole = whole[800:, 10:19].reshape(-1, 3, 3)
    q_second = np.einsum('nij,jk->nik', second[:, 10:19].reshape(-1, 3, 3), turned)
    dx = np.abs(second[:, 1:4] - whole[800:, 1:4]).max()
    dq = np.abs(q_second - q_whole).max()
    dw = np.abs(second[:, 7:10] - whole[800:, 7:10]).max()
    swing = np.abs(whole[:, 1:4] - c0).max()
    check(dx < 1e-3 * swing and dq < 1e-3 and dw < 1e-3 * w0,
          'across a new mesh half way: place, attitude and rate of turning go on as in the run that does not stop (differences %.1g m, %.1g, %.1g rad/s; the body moves %.3f m)'
          % (dx, dq, dw, swing))
    check(np.abs(whole[:, 3]).max() < 1e-12, 'held to the x-y plane, it stays there')
    return True


def main():
    case = Path(sys.argv[1]) if len(sys.argv) > 1 else REPO / 'work' / 'parts_test' / 'parts' / 'outer'
    if not (case / 'constant' / 'polyMesh' / 'boundary').exists():
        sys.exit('no meshed case at %s (run tests/parts/run.py first, or give one)' % case)
    walls = [p['name'] for p in S.read_patches(case) if p['type'] == 'wall']
    body = [w for w in walls if 'block' in w.lower()] or walls[:1]
    base = [('physics.time', 'transient'), ('physics.turbulence', 'laminar'), ('numerics.outerCorrectors', 3)]
    for p in S.read_patches(case):
        if p['type'] != 'wall':
            base.append(('boundaries.%s.role' % p['name'], 'velocityInlet' if 'inlet' in p['name'] else 'pressureOutlet' if 'outlet' in p['name'] else 'wall'))
    base += [('physics.bodyMotion', True), ('physics.bodyPatches', body), ('physics.bodyMass', 2.0), ('physics.bodyCentre', [1.1, 0.0, 0.0]),
             ('physics.bodyInertia', [0.2, 0.3, 0.4]), ('physics.bodyInertiaProducts', [0.0, 0.0, 0.0]), ('physics.bodyInner', 0.1),
             ('physics.bodyOuter', 0.3), ('physics.bodyRemesh', False)]

    print('the form and the checks')
    os.environ['MESHER_OPENFOAM_VERSION'] = '14'
    m = S.load(case)
    for path, value in base:
        m = S.set_value(case, m, path, value)
    paths = [x.get('path') for x in next(s for s in S.form(case, m)['sections'] if s['id'] == 'rotation')['fields']]
    check('physics.bodyRestraints' in paths and 'physics.bodySpringStiffness' not in paths, 'springs and dampers: a tick box, its fields hidden until it is ticked')
    m1 = S.set_value(case, m, 'physics.bodyRestraints', True)
    sec = next(s for s in S.form(case, m1)['sections'] if s['id'] == 'rotation')
    paths = [x.get('path') for x in sec['fields']]
    want = ['physics.bodySpringStiffness', 'physics.bodySpringAnchor', 'physics.bodySpringAttach', 'physics.bodySpringRestLength', 'physics.bodySpringDamping',
            'physics.bodyDamper', 'physics.bodyTurnSpringStiffness', 'physics.bodyTurnSpringDamping', 'physics.bodyTurnDamper']
    check(all(w in paths for w in want), 'ticked: spring (stiffness, fixed point, point on the body, rest length, damping), damper, turning spring, turning damper')
    att = next(x for x in sec['fields'] if x.get('path') == 'physics.bodySpringAttach')
    check([float(x) for x in att['value']] == [1.1, 0.0, 0.0], 'the point on the body starts at the centre of mass')
    warns = [q['message'] for q in S.problems(case, m1) if q['level'] == 'warning']
    check(any('all of them are 0' in w for w in warns), 'ticked with everything at 0: a warning that nothing is written')
    m2 = S.set_value(case, m1, 'physics.bodySpringStiffness', 10.0)
    for k_ in ('bodyFreeX', 'bodyFreeY', 'bodyFreeZ'):
        m2 = S.set_value(case, m2, 'physics.' + k_, False)
    warns = [q['message'] for q in S.problems(case, m2) if q['level'] == 'warning']
    check(any('no free translation' in w for w in warns), 'a spring on a body that is not free to travel: a warning')
    d0 = S.generate(case, S.set_value(case, m, 'physics.bodyMass', 2.0))['constant/dynamicMeshDict']
    check('restraints' not in d0, 'not ticked: no restraints are written (the files are as before)')
    # in the body's own system: the points turn into the model's axes
    c30, s30 = np.cos(np.radians(30)), np.sin(np.radians(30))
    mb = S.set_value(case, m1, 'physics.bodyAxes', 'body')
    for path, value in (('physics.bodyAxesOrigin', [1.0, 0.0, 0.0]), ('physics.bodyAxesX', [c30, s30, 0.0]), ('physics.bodyAxesY', [-s30, c30, 0.0]),
                        ('physics.bodyCentre', [0.1, 0.0, 0.0]), ('physics.bodySpringStiffness', 10.0), ('physics.bodySpringAttach', [0.2, 0.0, 0.0])):
        mb = S.set_value(case, mb, path, value)
    db = ' '.join(S.generate(case, mb)['constant/dynamicMeshDict'].split())
    want_pt = np.array([1.0, 0, 0]) + 0.2 * np.array([c30, s30, 0])
    got = re.search(r'refAttachmentPt \(([^)]*)\)', db)
    check(got is not None and np.allclose([float(x) for x in got.group(1).split()], want_pt, atol=1e-12),
          'given in the body\'s own system, the point on the body is written in the model\'s axes (%s)' % (got.group(1) if got else '?'))

    done = [one_version(v, case, base) for v in ('13', '14')]
    if not any(done):
        check(False, 'bodyFixedMotionTest is built for at least one version')


if __name__ == '__main__':
    main()
    print('%d checks failed' % len(FAILED) if FAILED else 'all checks passed')
    sys.exit(1 if FAILED else 0)
