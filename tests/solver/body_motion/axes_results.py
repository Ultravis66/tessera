#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Results along a moving body's own axes: the force on its walls along the axes that turn with it, the moment
about its centre (tools/solver/run.py body_axes, shown in the GUI's run monitor).

    tests/solver/body_motion/axes_results.py

No solver run. A copy of a meshed case gets a solver log and a force file written here, for a body whose motion
is known; the monitor's numbers are compared with the exact ones:

  turning about z  a body moved by the flow, free to turn about z only, turning at a steady rate and travelling,
                   with a mesh made anew half way (the mover's frame starts again from the model's axes there):
                   a force fixed in space turns backwards in the body's axes; the moment about the centre of mass
                   is the moment of the file less the force's moment about that centre
  three axes       free about all three axes with tilted principal axes: the mover reports the principal frame;
                   the results are along the model's axes as they stood at the start, turned with the body
  body's system    the same with the body given in its own system: the results are along that system's axes
  prescribed       a body given by its walls, its motion prescribed (turning and travelling): the moment is about
                   the moving axis point
  no moving body   a case without one shows no such results

If the flow-moved flap of tests/solver/remesh/body_flow.py has been run, its monitor is looked at too: the force
keeps its size in the body's axes, and the results run on smoothly across the new meshes."""
import json
import math
import shutil
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / 'tools' / 'solver'))
import run as R  # noqa: E402
import setup as S  # noqa: E402

FAILED = []


def check(ok, what):
    print(('  ok    ' if ok else '  FAIL  ') + what, flush=True)
    if not ok:
        FAILED.append(what)
    return ok


def rot(axis, a):
    n = np.array(axis, float) / np.linalg.norm(axis)
    k = np.array([[0, -n[2], n[1]], [n[2], 0, -n[0]], [-n[1], n[0], 0]])
    return np.eye(3) + math.sin(a) * k + (1 - math.cos(a)) * (k @ k)


def fake_run(case, times, centre, written, force, moment_o):
    """A solver log with the mover's reports and a force file (time, total force, total moment about forceOrigin)."""
    with open(case / R.LOG, 'w') as f:
        for i, t in enumerate(times):
            c, w = centre(t), written(t)
            f.write('Time = %.12g\n\n' % t)
            f.write('6-DoF rigid body motion\n    Centre of rotation: (%s)\n    Centre of mass: (%s)\n    Orientation: (%s)\n'
                    % (' '.join('%.15g' % x for x in c), ' '.join('%.15g' % x for x in c), ' '.join('%.15g' % x for x in w.reshape(-1))))
            f.write('    Linear velocity: (0 0 0)\n    Angular velocity: (0 0 0)\n\nExecutionTime = %g s\n\n' % (0.01 * i))
    d = case / 'postProcessing' / 'forces' / '0'
    d.mkdir(parents=True, exist_ok=True)
    with open(d / 'forces.dat', 'w') as f:
        f.write('# Time  total_x total_y total_z  moment_x moment_y moment_z\n')
        for t in times:
            F, M = force(t), moment_o(t)
            f.write('%.12g\t(%s)\t(%s)\n' % (t, ' '.join('%.15g' % x for x in F), ' '.join('%.15g' % x for x in M)))


def main():
    src = REPO / 'work' / 'parts_test' / 'parts' / 'outer'
    if not (src / 'constant' / 'polyMesh' / 'boundary').exists():
        sys.exit('no meshed case at %s (run tests/parts/run.py first)' % src)
    case = REPO / 'work' / 'body_axes_results' / 'case'
    shutil.rmtree(case.parent, ignore_errors=True)
    case.mkdir(parents=True)
    shutil.copytree(src / 'constant', case / 'constant')
    shutil.copytree(src / 'system', case / 'system')
    walls = [p['name'] for p in S.read_patches(case) if p['type'] == 'wall']
    body = [w for w in walls if 'block' in w.lower()] or walls[:1]
    base = [('physics.time', 'transient'), ('physics.turbulence', 'laminar'), ('numerics.outerCorrectors', 3)]
    for p in S.read_patches(case):
        if p['type'] != 'wall':
            base.append(('boundaries.%s.role' % p['name'], 'velocityInlet' if 'inlet' in p['name'] else 'pressureOutlet' if 'outlet' in p['name'] else 'wall'))
    base += [('monitors.forcePatches', body), ('monitors.forceOrigin', [0.2, -0.1, 0.05])]
    dfbi = base + [('physics.bodyMotion', True), ('physics.bodyPatches', body), ('physics.bodyMass', 2.0), ('physics.bodyCentre', [1.1, 0.0, 0.0]),
                   ('physics.bodyInner', 0.1), ('physics.bodyOuter', 0.3)]

    def model(spec):
        m = S.load(case)
        for path, value in spec:
            m = S.set_value(case, m, path, value)
        return m

    o = np.array([0.2, -0.1, 0.05])
    F = np.array([3.0, -1.0, 0.5])
    Mc = np.array([0.1, -0.2, 0.7])                                   # the moment about the centre of mass
    times = np.round(np.arange(1, 201) * 0.005, 9)

    # ---- turning about z, a new mesh half way
    w, v = 2.0, np.array([0.3, 0.1, 0.0])
    c0 = np.array([1.1, 0.0, 0.0])
    centre = lambda t: c0 + v * t                                   # noqa: E731
    T = float(times[99])
    written = lambda t: rot([0, 0, 1], w * t) if t <= T + 1e-12 else rot([0, 0, 1], w * (t - T))   # noqa: E731
    fake_run(case, times, centre, written, lambda t: F, lambda t: Mc + np.cross(centre(t) - o, F))
    m = model(dfbi + [('physics.bodyTurnX', False), ('physics.bodyTurnY', False), ('physics.bodyInertiaProducts', [0.0, 0.0, 0.0])])
    m['physics']['bodyStateHistory'] = [{'time': T, 'turned': rot([0, 0, 1], w * T).reshape(-1).tolist(), 'reset': True}]
    ba = R.monitors(case, m)['bodyAxes']
    exact_f = np.array([rot([0, 0, 1], w * t).T @ F for t in times])
    exact_m = np.array([rot([0, 0, 1], w * t).T @ Mc for t in times])
    got_f = np.column_stack([ba['Fx'], ba['Fy'], ba['Fz']])
    got_m = np.column_stack([ba['Mx'], ba['My'], ba['Mz']])
    check(len(ba['time']) == len(times) and np.abs(got_f - exact_f).max() < 1e-9,
          'turning about z: a force fixed in space turns backwards in the body\'s axes, also after the new mesh half way (error %.1g N)' % np.abs(got_f - exact_f).max())
    check(np.abs(got_m - exact_m).max() < 1e-9 and ba['about'] == 'centre of mass',
          'the moment is taken about the moving centre of mass (error %.1g N m)' % np.abs(got_m - exact_m).max())
    check(abs(ba['angle'][-1] - math.degrees(w * times[-1])) < 1e-6 and ba['axes'].startswith('the model'),
          'the angle turned runs on across the new mesh (%.2f degrees at the end, %.2f exact)' % (ba['angle'][-1], math.degrees(w * times[-1])))
    m_nohist = dict(m, physics=dict(m['physics'], bodyStateHistory=[]))
    bad = np.column_stack([R.monitors(case, m_nohist)['bodyAxes'][k] for k in ('Fx', 'Fy', 'Fz')])
    check(np.abs(bad - exact_f).max() < 1e-9, 'without the record of the new mesh (a run continued before it was kept) the new mesh is found as the jump of the '
          'reported orientation back to the model\'s axes: the same numbers (error %.1g N)' % np.abs(bad - exact_f).max())

    # ---- three axes, tilted principal axes
    spec3 = dfbi + [('physics.bodyInertia', [0.2, 0.3, 0.4]), ('physics.bodyInertiaProducts', [0.05, 0.02, -0.01])]
    m3 = model(spec3)
    q0 = S.body_frame(S.motion_in_global(m3['physics']))[1]
    axis = np.array([1.0, 2.0, 2.5])
    rr = lambda t: rot(axis, 1.5 * t)                                # noqa: E731
    fake_run(case, times, centre, lambda t: rr(t) @ q0, lambda t: F, lambda t: Mc + np.cross(centre(t) - o, F))
    ba = R.monitors(case, m3)['bodyAxes']
    exact_f = np.array([rr(t).T @ F for t in times])
    got_f = np.column_stack([ba['Fx'], ba['Fy'], ba['Fz']])
    check(abs(np.linalg.det(q0) - 1) < 1e-9 and np.abs(q0 - np.eye(3)).max() > 0.01 and np.abs(got_f - exact_f).max() < 1e-9,
          'free about three axes, principal axes tilted: along the model\'s axes as they stood at the start, turned with the body (error %.1g N)' % np.abs(got_f - exact_f).max())

    # ---- the body's own system
    c30, s30 = math.cos(math.radians(30)), math.sin(math.radians(30))
    mb = model(spec3 + [('physics.bodyAxes', 'body'), ('physics.bodyAxesOrigin', [1.0, 0.0, 0.0]), ('physics.bodyAxesX', [c30, s30, 0.0]),
                        ('physics.bodyAxesY', [-s30, c30, 0.0]), ('physics.bodyCentre', [0.1, 0.0, 0.0]),
                        ('physics.bodyInertiaProducts', [0.0, 0.0, 0.0])])
    gb = S.motion_in_global(mb['physics'])
    qb = S.body_frame(gb)[1]
    B = np.array(gb['bodyAxesMatrix'])
    fake_run(case, times, centre, lambda t: rr(t) @ qb, lambda t: F, lambda t: Mc + np.cross(centre(t) - o, F))
    ba = R.monitors(case, mb)['bodyAxes']
    exact_f = np.array([(rr(t) @ B).T @ F for t in times])
    got_f = np.column_stack([ba['Fx'], ba['Fy'], ba['Fz']])
    check(np.abs(got_f - exact_f).max() < 1e-9 and ba['axes'].startswith('the body'),
          'given in the body\'s own system: along that system\'s axes, turned with the body (error %.1g N)' % np.abs(got_f - exact_f).max())

    # ---- prescribed motion of a body given by its walls
    mp = model(base + [('physics.rotation', True), ('physics.rotationMethod', 'walls'), ('physics.rotationPatches', body),
                       ('physics.rotationOrigin', [1.1, 0.0, 0.0]), ('physics.rotationAxis', [0.0, 0.0, 1.0]), ('physics.rotationRpm', 20.0),
                       ('physics.rotationTravel', [0.5, 0.0, 0.0])])
    om = 20 * math.pi / 30
    pt = lambda t: np.array([1.1 + 0.5 * t, 0.0, 0.0])               # noqa: E731
    fake_run(case, times, pt, lambda t: np.eye(3), lambda t: F, lambda t: Mc + np.cross(pt(t) - o, F))
    ba = R.monitors(case, mp)['bodyAxes']
    exact_f = np.array([rot([0, 0, 1], om * t).T @ F for t in times])
    exact_m = np.array([rot([0, 0, 1], om * t).T @ Mc for t in times])
    got_f = np.column_stack([ba['Fx'], ba['Fy'], ba['Fz']])
    got_m = np.column_stack([ba['Mx'], ba['My'], ba['Mz']])
    check(np.abs(got_f - exact_f).max() < 1e-9 and np.abs(got_m - exact_m).max() < 1e-9 and ba['about'] == 'axis point',
          'prescribed motion: force along the turning axes, moment about the moving axis point (errors %.1g N, %.1g N m)'
          % (np.abs(got_f - exact_f).max(), np.abs(got_m - exact_m).max()))

    # ---- no moving body
    check('bodyAxes' not in R.monitors(case, model(base)), 'a case without a moving body shows no results along its axes')

    # ---- the flow-moved flap, if it has been run
    flap = REPO / 'work' / 'solver_tests' / 'body_flap_remesh_of14'
    if (flap / R.LOG).exists() and (flap / 'postProcessing' / 'forces').exists():
        mf = S.load(flap)
        mon = R.monitors(flap, mf)
        ba = mon.get('bodyAxes')
        hist = mf['physics'].get('bodyStateHistory')
        if not ba:
            check(False, 'the flow-moved flap shows results along its axes')
        else:
            f = mon['forces']
            ft = np.array(f['time'])
            n_f = np.linalg.norm(np.column_stack([f['Fx'], f['Fy'], f['Fz']]), axis=1)
            n_body = np.linalg.norm(np.column_stack([ba['Fx'], ba['Fy'], ba['Fz']]), axis=1)
            # (a time saved at a new mesh appears twice in the force file, once on each mesh)
            diff = max(min(abs(nb - x) for x in n_f[np.abs(ft - tb) < 1e-12]) for tb, nb in zip(ba['time'], n_body))
            check(diff < 1e-6 * max(n_f.max(), 1), 'the flow-moved flap (tests/solver/remesh/body_flow.py): the force keeps its size in the body\'s axes (to %.1g N)' % diff)
            a = np.array(ba['angle'])
            jump = np.abs(np.diff(a)).max()
            check(jump < 5 * np.median(np.abs(np.diff(a))) + 0.5, 'the angle turned runs on across its new meshes (%s; largest step %.2f degrees, %.1f at the end)'
                  % ('recorded' if hist else 'its run predates the record: the new meshes are found as jumps of the reported orientation', jump, a[-1]))
    print('the numbers are written by the run monitor of the GUI (solver.js: charts "Force along the body\'s own axes" and "Moment about the ...")')


if __name__ == '__main__':
    main()
    print('%d checks failed' % len(FAILED) if FAILED else 'all checks passed')
    sys.exit(1 if FAILED else 0)
