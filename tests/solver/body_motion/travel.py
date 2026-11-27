#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Free directions of travel that turn with the body: the rigid-body solver bodyFixedNewmark
(tools/solver/openfoam/bodyFixedMotion), tested on the rigid body by itself with the program
bodyFixedMotionTest. No mesh and no flow: forces are given, the motion is compared with the
exact one.

    tests/solver/body_motion/travel.py            # OpenFOAM 13 and 14, whichever are built
    tests/solver/body_motion/travel.py 14

The libraries are built by tools/solver/openfoam/build.sh (and OPENFOAM_VERSION=14 ...).

Cases (a body of 2 kg, turning at 2 rad/s about one axis unless said otherwise):
  skate          free along its own x only, started at 1 m/s along it, no force: it must go
                 round a circle of radius speed / rate of turning at constant speed. OpenFOAM's
                 own line constraint goes straight on instead.
  skate, force   the same with a constant force across the start direction: the speed along the
                 heading follows the force's component along it, (F/m) (1 - cos wt) / w
  plane, about   free in the plane of its own x and y, turning about that plane's normal: a
  its normal     free body there moves in a straight line, and so it must here
  plane, tilting free in its own x-y plane, turning about its own x: what moves across the axis
                 goes round a circle at constant speed, what moves along the axis keeps on
  not turning    the body does not turn: the same numbers as OpenFOAM's Newmark solver with its
                 line constraint
  turned start   the body's frame starts turned by 30 degrees: the free direction is the body's
  several calls  as skate, with the solver called three times a step (outer iterations)"""
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
PREFIX = Path(os.environ.get('MESHER_OF_MODELS', str(REPO / 'work' / 'of_models')))
FAILED = []


def check(ok, what):
    print(('  ok    ' if ok else '  FAIL  ') + what, flush=True)
    if not ok:
        FAILED.append(what)
    return ok


def vec(v):
    return '(' + ' '.join('%.15g' % float(x) for x in v) + ')'


def run(version, work, name, mass=2.0, inertia=(1.0, 1.0, 1.0), orientation=np.eye(3), velocity=(0, 0, 0), omega=(0, 0, 0),
        solver='bodyFixedNewmark', travel=None, constraints='', force=(0, 0, 0), dt=1e-3, steps=1000, iterations=1):
    """-> array of rows: t, x(3), v(3), w(3), Q(9)"""
    q = np.array(orientation, float)
    pi = np.array(inertia) * (q.T @ np.array(omega, float))             # angular momentum in the body's frame
    lib = PREFIX / ('lib-of%s' % version) / 'libbodyFixedMotion.so'
    text = ['libs ("%s");' % lib, 'mass %.15g;' % mass, 'centreOfMass (0 0 0);', 'momentOfInertia %s;' % vec(inertia),
            'orientation %s;' % vec(q.reshape(-1)), 'velocity %s;' % vec(velocity), 'angularMomentum %s;' % vec(pi),
            'report off;', 'accelerationRelaxation 1;',
            'solver { type %s;%s }' % (solver, ' travel %s;' % vec(np.array(travel, float).reshape(-1)) if travel is not None else ''),
            'constraints { %s }' % constraints,
            'testDeltaT %.15g;' % dt, 'testSteps %d;' % steps, 'testIterations %d;' % iterations, 'testForce %s;' % vec(force)]
    f = work / (name + '.dict')
    f.write_text('\n'.join(text) + '\n')
    exe = PREFIX / ('bin-of%s' % version) / 'bodyFixedMotionTest'
    r = subprocess.run(['bash', '-c', 'source /opt/openfoam%s/etc/bashrc >/dev/null 2>&1; "%s" "%s"' % (version, exe, f)],
                       capture_output=True, text=True)
    rows = [[float(x) for x in line.split()[1:]] for line in r.stdout.splitlines() if line.startswith('STATE')]
    if len(rows) != steps:
        said = ' | '.join(x.strip() for x in (r.stdout + r.stderr).splitlines() if x.strip() and not x.startswith('STATE'))
        raise RuntimeError('%s: %d of %d steps; %s' % (name, len(rows), steps, said[-1500:]))
    return np.array(rows)


AXIS_Z = 'z { sixDoFRigidBodyMotionConstraint axis; axis (0 0 1); }'
AXIS_X = 'x { sixDoFRigidBodyMotionConstraint axis; axis (1 0 0); }'
NO_TURN = 'still { sixDoFRigidBodyMotionConstraint orientation; }'
ALONG_X = np.diag([1.0, 0.0, 0.0])
IN_XY = np.diag([1.0, 1.0, 0.0])


def one_version(version):
    lib = PREFIX / ('lib-of%s' % version) / 'libbodyFixedMotion.so'
    exe = PREFIX / ('bin-of%s' % version) / 'bodyFixedMotionTest'
    if not lib.exists() or not exe.exists():
        print('OpenFOAM %s: not built (tools/solver/openfoam/build.sh%s)' % (version, '' if version == '13' else ', with OPENFOAM_VERSION=%s' % version))
        return False
    print('OpenFOAM %s' % version)
    work = REPO / 'work' / 'body_travel' / ('of' + version)
    work.mkdir(parents=True, exist_ok=True)
    w, s, m = 2.0, 1.0, 2.0

    # skate
    a = run(version, work, 'skate', velocity=(s, 0, 0), omega=(0, 0, w), travel=ALONG_X, constraints=AXIS_Z)
    t = a[:, 0]
    exact = np.column_stack([s / w * np.sin(w * t), s / w * (1 - np.cos(w * t)), 0 * t])
    err = np.abs(a[:, 1:4] - exact).max()
    speed = np.linalg.norm(a[:, 4:7], axis=1)
    heading = a[:, [10, 13, 16]]                                        # the body's x axis in the model: first column of Q
    check(err < 2e-6 * s / w * 1000 * 1e-3 + 2e-6, 'skate: round a circle of radius %.2f m (largest distance from the exact path %.2g m over %.0f turns of the angle)' % (s / w, err, w * t[-1]))
    check(np.abs(speed - s).max() < 1e-10, 'at constant speed (it changes by %.1g m/s at most)' % np.abs(speed - s).max())
    check(np.abs(np.einsum('ij,ij->i', a[:, 4:7], heading) - speed).max() < 1e-10, 'the velocity stays along the body\'s own x axis')
    b = run(version, work, 'skate_openfoam', velocity=(s, 0, 0), omega=(0, 0, w), solver='Newmark',
            constraints=AXIS_Z + ' along { sixDoFRigidBodyMotionConstraint line; direction (1 0 0); }')
    check(np.abs(b[:, 2]).max() < 1e-12 and abs(b[-1, 1] - s * t[-1]) < 1e-9, 'OpenFOAM\'s own line constraint goes straight on (y stays 0, x = %.3f m): the difference this solver is for' % b[-1, 1])

    # skate with a force
    F = 3.0
    a = run(version, work, 'skate_force', velocity=(s, 0, 0), omega=(0, 0, w), travel=ALONG_X, constraints=AXIS_Z, force=(0, F, 0))
    along = np.einsum('ij,ij->i', a[:, 4:7], a[:, [10, 13, 16]])
    exact = s + F / m * (1 - np.cos(w * t)) / w
    check(np.abs(along - exact).max() < 2e-6, 'skate with a force: the speed along the heading follows the force\'s component along it (largest error %.2g m/s of up to %.2f)' % (np.abs(along - exact).max(), exact.max()))
    across = np.linalg.norm(a[:, 4:7] - along[:, None] * a[:, [10, 13, 16]], axis=1)
    check(across.max() < 1e-10, 'and there is no velocity across it (%.1g m/s)' % across.max())

    # plane, turning about its normal: a straight line
    a = run(version, work, 'plane_normal', velocity=(s, 0.5, 0), omega=(0, 0, w), travel=IN_XY, constraints=AXIS_Z, force=(0, 0, 5.0))
    exact = np.column_stack([s * t, 0.5 * t, 0 * t])
    check(np.abs(a[:, 1:4] - exact).max() < 1e-10, 'plane turning about its normal: a straight line, the force along the normal moves nothing (error %.1g m)' % np.abs(a[:, 1:4] - exact).max())

    # plane tilting about the body's x
    a = run(version, work, 'plane_tilt', velocity=(0.3, s, 0), omega=(w, 0, 0), travel=IN_XY, constraints=AXIS_X)
    exact = np.column_stack([0.3 * t, s / w * np.sin(w * t), s / w * (1 - np.cos(w * t))])
    err = np.abs(a[:, 1:4] - exact).max()
    normal = a[:, [12, 15, 18]]                                         # the body's z axis: third column of Q
    check(err < 5e-6, 'plane tilting about an axis in it: along the axis at 0.3 m/s, across it round a circle (error %.2g m)' % err)
    check(np.abs(np.einsum('ij,ij->i', a[:, 4:7], normal)).max() < 1e-10 and np.abs(np.linalg.norm(a[:, 4:7], axis=1) - np.hypot(0.3, s)).max() < 1e-9,
          'the velocity stays in the plane, at constant speed')

    # not turning: OpenFOAM's Newmark with a line
    a = run(version, work, 'still', velocity=(0.2, 0, 0), travel=ALONG_X, constraints=NO_TURN, force=(1.5, 4.0, -2.0), steps=300)
    b = run(version, work, 'still_openfoam', velocity=(0.2, 0, 0), solver='Newmark',
            constraints=NO_TURN + ' along { sixDoFRigidBodyMotionConstraint line; direction (1 0 0); }', force=(1.5, 4.0, -2.0), steps=300)
    check(np.abs(a - b).max() < 5e-12, 'a body that does not turn: the same numbers as OpenFOAM\'s Newmark solver with its line constraint (difference %.1g)' % np.abs(a - b).max())

    # the body's frame turned at the start
    c30, s30 = np.cos(np.radians(30)), np.sin(np.radians(30))
    q0 = np.array([[c30, -s30, 0], [s30, c30, 0], [0, 0, 1]])
    a = run(version, work, 'turned', orientation=q0, velocity=(0, 0, 0), travel=ALONG_X, constraints=NO_TURN, force=(2.0, 0, 0), steps=200)
    b = run(version, work, 'turned_openfoam', orientation=q0, velocity=(0, 0, 0), solver='Newmark',
            constraints=NO_TURN + ' along { sixDoFRigidBodyMotionConstraint line; direction %s; }' % vec(q0[:, 0]), force=(2.0, 0, 0), steps=200)
    d = a[-1, 1:4] / np.linalg.norm(a[-1, 1:4])
    check(np.allclose(d, q0[:, 0], atol=1e-10) and np.abs(a - b).max() < 5e-12,
          'frame turned 30 degrees at the start: it travels along the body\'s x, %s in the model, as OpenFOAM\'s line along that direction does' % np.round(d, 4))

    # several calls of the solver per step
    a = run(version, work, 'skate3', velocity=(s, 0, 0), omega=(0, 0, w), travel=ALONG_X, constraints=AXIS_Z, iterations=3)
    b = run(version, work, 'skate1', velocity=(s, 0, 0), omega=(0, 0, w), travel=ALONG_X, constraints=AXIS_Z)
    check(np.abs(a - b).max() < 1e-12, 'called three times a step (outer iterations of the flow solver): the same motion')

    # a tensor that is not one of free directions is refused
    try:
        run(version, work, 'bad', travel=np.array([[1.0, 0.5, 0], [0.5, 0, 0], [0, 0, 0]]), constraints=NO_TURN, steps=2)
        check(False, 'a tensor that is not one of free directions is refused')
    except RuntimeError as e:
        check('not the tensor of free directions' in str(e), 'a tensor that is not one of free directions is refused with the reason')
    from_setup(version, work)
    return True


def from_setup(version, work):
    """What the flow setup writes for a body with body-fixed axes, given to OpenFOAM's rigid body as it stands
    (the mover of constant/dynamicMeshDict): the conventions of the frame, the axis and the free directions."""
    case = REPO / 'work' / 'parts_test' / 'parts' / 'outer'
    if not (case / 'constant' / 'polyMesh' / 'boundary').exists():
        print('        (the files of the flow setup are not tested here: no meshed case at %s; tests/parts/run.py makes it)' % case)
        return
    sys.path.insert(0, str(REPO / 'tools' / 'solver'))
    os.environ['MESHER_OPENFOAM_VERSION'] = version
    import setup as S
    walls = [q['name'] for q in S.read_patches(case) if q['type'] == 'wall']
    body = [x for x in walls if 'block' in x.lower()] or walls[:1]
    c30, s30 = float(np.cos(np.radians(30))), float(np.sin(np.radians(30)))
    B = np.array([[c30, -s30, 0.0], [s30, c30, 0.0], [0.0, 0.0, 1.0]])
    spec = [('physics.time', 'transient'), ('physics.turbulence', 'laminar'), ('physics.bodyMotion', True), ('physics.bodyPatches', body),
            ('physics.bodyAxes', 'body'), ('physics.bodyAxesOrigin', [1.0, 2.0, 3.0]), ('physics.bodyAxesX', [c30, s30, 0.0]), ('physics.bodyAxesY', [-s30, c30, 0.0]),
            ('physics.bodyMass', 2.0), ('physics.bodyCentre', [0.0, 0.0, 0.0]), ('physics.bodyInner', 0.1), ('physics.bodyOuter', 0.3)]
    for q in S.read_patches(case):
        if q['type'] != 'wall':
            spec.append(('boundaries.%s.role' % q['name'], 'velocityInlet' if 'inlet' in q['name'] else 'pressureOutlet' if 'outlet' in q['name'] else 'wall'))
    spec.append(('numerics.outerCorrectors', 3))

    def mover(extra, steps=1000, torque=(0, 0, 0)):
        m = S.merge(S.defaults(case) if hasattr(S, 'defaults') else S.load(case), {})
        for path, value in spec + extra:
            m = S.set_value(case, m, path, value)
        text = S.generate(case, m)['constant/dynamicMeshDict']
        i = text.index('{', text.index('mover')) + 1
        depth, j = 1, i
        while depth:
            depth += {'{': 1, '}': -1}.get(text[j], 0)
            j += 1
        inner = text[i:j - 1]
        inner = re.sub(r'^\s*libs\s[^;]*;', '', inner, flags=re.M)             # the mover's own library: not needed for the body alone
        inner = re.sub(r'^\s*type\s+(placedSixDoFRigidBodyMotion|sixDoFRigidBodyMotion|motionSolver);', '', inner, count=1, flags=re.M)
        lib = PREFIX / ('lib-of%s' % version) / 'libbodyFixedMotion.so'
        f = work / 'from_setup.dict'
        f.write_text('libs ("%s");\n%s\ntestDeltaT 0.001; testSteps %d; testTorque %s;\n' % (lib, inner, steps, vec(torque)))
        exe = PREFIX / ('bin-of%s' % version) / 'bodyFixedMotionTest'
        r = subprocess.run(['bash', '-c', 'source /opt/openfoam%s/etc/bashrc >/dev/null 2>&1; "%s" "%s"' % (version, exe, f)], capture_output=True, text=True)
        rows = [[float(x) for x in line.split()[1:]] for line in r.stdout.splitlines() if line.startswith('STATE')]
        if len(rows) != steps:
            raise RuntimeError('the setup\'s mover: %d of %d steps; %s' % (len(rows), steps, ' | '.join((r.stdout + r.stderr).strip().splitlines()[-12:])[-1200:]))
        return np.array(rows), r.stdout

    # free along the body's x, turning about its z, started along its x at 1 m/s and 2 rad/s: a circle, started along the body's x
    a, out = mover([('physics.bodyInertia', [1.0, 2.0, 3.0]), ('physics.bodyFreeX', True), ('physics.bodyFreeY', False), ('physics.bodyFreeZ', False),
                    ('physics.bodyTurnX', False), ('physics.bodyTurnY', False), ('physics.bodyTurnZ', True),
                    ('physics.bodyVelocity', [1.0, 0.0, 0.0]), ('physics.bodyAngularVelocity', [0.0, 0.0, 2.0])])
    t = a[:, 0]
    o = np.array([1.0, 2.0, 3.0])
    exact = o + (0.5 * np.sin(2 * t))[:, None] * B[:, 0] + (0.5 * (1 - np.cos(2 * t)))[:, None] * B[:, 1]
    err = np.abs(a[:, 1:4] - exact).max()
    check('bodyFixedNewmark' in out and err < 2e-6 and np.abs(a[:, 9] - 2.0).max() < 1e-9,
          'the flow setup\'s files for a body free along its own x and turning about its own z, run as written: round the circle in the body\'s start plane (%.2g m off), turning at 2 rad/s about z' % err)
    # held to turn about z only, with products of inertia: the rate follows torque / Izz
    a, out = mover([('physics.bodyInertia', [1.0, 2.0, 3.0]), ('physics.bodyInertiaProducts', [0.4, 0.3, -0.5]),
                    ('physics.bodyFreeX', False), ('physics.bodyFreeY', False), ('physics.bodyFreeZ', False),
                    ('physics.bodyTurnX', False), ('physics.bodyTurnY', False), ('physics.bodyTurnZ', True)], steps=400, torque=(0.3, -0.2, 1.5))
    t = a[:, 0]
    rate = 1.5 / 3.0 * (t - 0.0005)                                        # the first step takes half the torque (the solver starts from none)
    check(np.abs(a[:, 9] - rate).max() < 1e-9 and np.abs(a[:, 7:9]).max() < 1e-12 and np.abs(a[:, 1:4] - o).max() < 1e-12,
          'held to turn about its z, which is no principal axis: it turns about z only and at torque / Izz (%.4f rad/s after %.1f s), the other torques are taken up' % (a[-1, 9], t[-1]))


if __name__ == '__main__':
    versions = sys.argv[1:] or ['13', '14']
    ran = [v for v in versions if one_version(v)]
    if not ran:
        print('nothing was built to test')
        sys.exit(1)
    print('%d checks failed' % len(FAILED) if FAILED else 'all checks passed (OpenFOAM %s)' % ' and '.join(ran))
    sys.exit(1 if FAILED else 0)
