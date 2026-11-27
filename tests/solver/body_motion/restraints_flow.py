#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Springs and dampers on a body moved by the flow, WITH a flow: the flap of tests/solver/remesh/body.py in a
steady stream, held by springs, run until it is at rest; then the springs must carry the flow's force.

    tests/solver/body_motion/restraints_flow.py [--build DIR] [--cores N] [--time T] [--src DIR] [--work DIR]
                                                [--only travel|turn] [--setup-only]

First runs 2026-11-26 (OpenFOAM 13 and 14 side by side, 4 cores per case, 336 s): all checks pass. Both
versions: the stream's force 0.5253 N, the flap 13.13 mm downstream, k x within 0.00 %; the moment 0.02905 N m,
the flap turned 5.55 degrees, k angle within 0.01 %; inertia plus damping at the end 0.003 % and 0.007 %.
The impulsive start gives a first force of 10.5 N; the damper takes it.

Needs the meshed flap case of tests/solver/remesh/body.py (work/solver_tests/remesh_body_of<version>, or --src);
copies are run (in --work). The flap (0.3 m chord, 0.04 m thick, 0.6 m span, at 30 degrees to the stream) stands in
a channel with a stream of 2 m/s. The fluid is made viscous (1 kg/m3, 0.02 m2/s: a Reynolds number of 30 on the
chord), so the flow round the flap settles to a steady one instead of shedding vortices; then the body comes to
rest and the balance of forces on it is exact. Two cases, each run from the same start:

  travel  free to travel along the stream (x) only, held by a spring (k = 40 N/m on its centre of mass, relaxed at
          the start) and a damper on its velocity (5 N s/m, about the critical damping 2 sqrt(k m) = 4.8 N s/m):
          at rest, k times the spring's stretch = the stream's force on the flap along x.
  turn    free to turn about the span (z) only, held by a turning spring (0.3 N m/rad, relaxed at the start) and a
          damper on its rate of turning (0.05 N m s/rad, about critical with the fluid's added inertia):
          at rest, k times the angle turned = the stream's moment on the flap about z (OpenFOAM's
          linearAxialAngularSpring pulls back with stiffness x angle, not with the sine of it).
The flow's force is the one the forces function object of the run reports (Monitors), the stretch and the angle are
the mover's own report of the body's place.

Tolerances, set from the physics, not from a result: at rest the spring and the flow carry the same discrete force
(both are OpenFOAM's force integral over the flap's walls, with the same density), so what is left is the part of the
force still changing as the wake settles. That is bounded by asking the body to be at rest: inertia plus damping,
m a + c v, below 1 % of the force at the end. The function object takes the force at the end of a time step, the
mover at its last outer corrector: a part of one step's change, far below that. The balance is asked within 2 %:
the 1 % the body may still be moving plus as much again for the force changing over the damper's lag c/k."""
import argparse
import math
import os
import re
import shutil
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / 'tools' / 'solver'))
FAILED = []

SPEED, RHO, NU = 2.0, 1.0, 0.02
K, C = 40.0, 5.0                         # spring N/m, damper N s/m on the travel
KT, CT = 0.3, 0.05                       # turning spring N m/rad, damper N m s/rad
DT = 0.0025
REST, BALANCE = 0.01, 0.02               # see the head of the file


def check(ok, what):
    print(('  ok    ' if ok else '  FAIL  ') + what, flush=True)
    if not ok:
        FAILED.append(what)
    return ok


def vecs(pattern, text):
    return np.array([[float(x) for x in g] for g in re.findall(pattern, text)])


NUM = r'([-\d.eE+]+)'
VEC = r'\(' + NUM + ' ' + NUM + ' ' + NUM + r'\)'


def mover_states(log):
    """The mover's last report in each time step: times, centre of mass, velocity, angular velocity, orientation
    (by rows), the travel spring's force and the turning spring's angle (None where it does not report)."""
    out = {k: [] for k in ('t', 'cm', 'v', 'w', 'q', 'spring', 'angle')}
    for b in re.split(r'\n(?=Time = [\d.eE+-]+s?\n)', log):
        mt = re.match(r'Time = ([\d.eE+-]+)', b)
        cm = vecs(r'Centre of mass: ' + VEC, b)
        if not mt or not len(cm):
            continue
        v = vecs(r'Linear velocity: ' + VEC, b)
        w = vecs(r'Angular velocity: ' + VEC, b)
        q = re.findall(r'Orientation: \(([^)]*)\)', b)
        sp = vecs(r'spring length ' + NUM + ' force ' + VEC, b)
        an = re.findall(r' angle ' + NUM + ' moment', b)
        out['t'].append(float(mt.group(1)))
        out['cm'].append(cm[-1])
        out['v'].append(v[-1] if len(v) else np.zeros(3))
        out['w'].append(w[-1] if len(w) else np.zeros(3))
        out['q'].append(np.array([float(x) for x in q[-1].split()]) if q else np.eye(3).reshape(-1))
        out['spring'].append(sp[-1][1:] if len(sp) else np.full(3, np.nan))
        out['angle'].append(float(an[-1]) if an else np.nan)
    return {k: np.array(v) for k, v in out.items()}


def rate(t, y, span):
    """The slope of y over the last `span` seconds (a straight line fitted: the step-to-step noise left out)."""
    sel = t >= t[-1] - span - 1e-12
    return float(np.polyfit(t[sel], y[sel], 1)[0]) if sel.sum() > 2 else 0.0


def set_up(S, src, case, kind, a):
    shutil.rmtree(case, ignore_errors=True)
    case.mkdir(parents=True)
    for name in ('constant', 'system'):
        shutil.copytree(src / name, case / name)
    shutil.rmtree(case / 'constant' / 'meshes', ignore_errors=True)
    mdl = S.load(case)
    mdl['physics']['bodyState'] = None
    mdl['physics']['bodyStateHistory'] = []
    S.save(case, mdl)
    mdl = S.load(case)
    travel = kind == 'travel'
    for path, value in [('physics.time', 'transient'), ('physics.turbulence', 'laminar'), ('physics.rho', RHO), ('physics.mu', RHO * NU),
                        ('boundaries.inlet.role', 'velocityInlet'), ('boundaries.inlet.speed', SPEED), ('boundaries.outlet.role', 'pressureOutlet'),
                        ('initial.U', [SPEED, 0.0, 0.0]),
                        ('physics.bodyFreeX', travel), ('physics.bodyFreeY', False), ('physics.bodyFreeZ', False),
                        ('physics.bodyTurnX', False), ('physics.bodyTurnY', False), ('physics.bodyTurnZ', not travel),
                        ('physics.bodyAngularVelocity', [0.0, 0.0, 0.0]), ('physics.bodyVelocity', [0.0, 0.0, 0.0]),
                        ('physics.bodyGravity', [0.0, 0.0, 0.0]), ('physics.bodyTest', False), ('physics.bodyRemesh', False),
                        ('physics.bodyRestraints', True),
                        ('physics.bodySpringStiffness', K if travel else 0.0), ('physics.bodyDamper', C if travel else 0.0),
                        ('physics.bodyTurnSpringStiffness', 0.0 if travel else KT), ('physics.bodyTurnDamper', 0.0 if travel else CT),
                        ('monitors.forcePatches', ['flap']), ('monitors.forceOrigin', [0.0, 0.0, 0.0]),
                        ('numerics.outerCorrectors', 3), ('run.endTime', a.time), ('run.deltaT', DT), ('run.adjustTimeStep', False),
                        ('run.writeInterval', a.time), ('run.cores', a.cores)]:
        mdl = S.set_value(case, mdl, path, value)
    S.save(case, mdl)
    errs = [q['message'] for q in S.problems(case, mdl) if q['level'] == 'error']
    if not check(not errs, '%s: the setup is complete' % kind + (': ' + '; '.join(errs)[:300] if errs else '')):
        return None
    S.write(case, mdl)
    dyn = ' '.join((case / 'constant' / 'dynamicMeshDict').read_text().split())
    want = ('linearSpring', 'linearDamper') if travel else ('linearAxialAngularSpring', 'sphericalAngularDamper')
    check(all(w in dyn for w in want) and re.search(r'\btest\s', dyn) is None and re.search(r'\bg\s', dyn) is None,
          '%s: the mover holds the %s and the %s, takes the fluid\'s force (no dry run) and no other acceleration' % ((kind,) + want))
    return mdl


def judge(S, R, case, mdl, kind, wall):
    st = R.status(case)
    log = (case / R.LOG).read_text(errors='replace')
    times = [float(x) for x in re.findall(r'^Time = ([\d.eE+-]+)', log, re.M)]
    end = float(mdl['run']['endTime'])
    if not check(st['state'] == 'FINISHED' and times and abs(times[-1] - end) < 1e-9,
                 '%s: the run finishes at %g s (%s, %.0f s of wall time)' % (kind, end, st['text'][:80], wall)):
        mm = re.search(r'FOAM FATAL[^\n]*\n(.*?)\n\s*\n', log, re.S)
        print('        ' + (mm.group(1).replace('\n', ' | ')[:600] if mm else log[-600:].replace('\n', ' | ')))
        return
    s = mover_states(log)
    mon = R.monitors(case, mdl)['forces']
    if not check(len(s['t']) > 100 and mon is not None and len(mon['time']) > 100, '%s: the mover reports the body each step and the forces are recorded' % kind):
        return
    ft = np.array(mon['time'])
    mass = float(mdl['physics']['bodyMass'])
    izz = float(np.array(mdl['physics']['bodyInertia'], float)[2])   # (about z: the start frame is the model's axes)
    c0 = np.array(mdl['physics']['bodyCentre'], float)
    t = s['t']
    span = 0.1                                                     # the last 0.1 s (40 steps)
    if kind == 'travel':
        F = np.array(mon['Fx'])
        x = s['cm'][:, 0] - c0[0]
        v = s['v'][:, 0]
        acc = rate(t, v, span)
        f_end, x_end, v_end = float(F[-1]), float(x[-1]), float(v[-1])
        rest = (abs(mass * acc) + abs(C * v_end)) / abs(f_end)
        drift = abs(rate(ft, F, span)) * (C / K) / abs(f_end)      # the force's change over the damper's lag
        check(np.abs(s['cm'][:, 1:] - c0[1:]).max() < 1e-9 and np.abs(s['w']).max() < 1e-9,
              'travel: it travels along x only (across %.1g m, turning %.1g rad/s at most)' % (np.abs(s['cm'][:, 1:] - c0[1:]).max(), np.abs(s['w']).max()))
        print('        the stream\'s force along x %.4f N at the end (largest on the way %.4f N); the flap %.2f mm downstream; '
              'the mover\'s spring force %.4f N' % (f_end, F.max(), 1e3 * x_end, -s['spring'][-1][0]))
        check(rest < REST, 'travel: the flap is at rest at the end: velocity %.2g m/s, acceleration %.2g m/s2; inertia plus damping %.2g %% of the force '
              '(below %g %%; the force changes by %.2g %% over the damper\'s lag)' % (v_end, acc, 100 * rest, 100 * REST, 100 * drift))
        err = (K * x_end - f_end) / f_end
        check(f_end > 0 and abs(err) < BALANCE, 'travel: the spring carries the stream\'s force: k x = %.1f N/m x %.3f mm = %.4f N against %.4f N from the forces '
              'function object (%+.2f %%, within %g %%)' % (K, 1e3 * x_end, K * x_end, f_end, 100 * err, 100 * BALANCE))
        # the spring as the mover reports it: the same number from the other side (its force is -k x; it reports the
        # place it starts the outer corrector from, so the body's last move within the step is not in it: at rest, nothing)
        sp = -s['spring'][-1][0]
        check(np.isfinite(sp) and abs(sp - K * x_end) < 1e-6 + 1e-3 * abs(K * x_end), 'travel: the mover\'s own report of the spring\'s force agrees (%.5f N)' % sp)
    else:
        M = np.array(mon['Mz'])
        q = s['q']
        ang = np.arctan2(q[:, 3], q[:, 0])                         # the turning about z since the start (frame: identity at the start)
        w = s['w'][:, 2]
        alpha = rate(t, w, span)
        m_end, a_end, w_end = float(M[-1]), float(ang[-1]), float(w[-1])
        rest = (abs(izz * alpha) + abs(CT * w_end)) / abs(m_end)
        drift = abs(rate(ft, M, span)) * (CT / KT) / abs(m_end)
        check(np.abs(s['cm'] - c0).max() < 1e-9 and np.abs(s['w'][:, :2]).max() < 1e-9,
              'turn: it turns about z only and stays in place (moved %.1g m, turning about x or y %.1g rad/s at most)' % (np.abs(s['cm'] - c0).max(), np.abs(s['w'][:, :2]).max()))
        print('        the stream\'s moment about z %.5f N m at the end (largest on the way %.5f N m); the flap turned %.3f degrees; '
              'the mover\'s turning spring says %.3f degrees' % (m_end, M.max(), math.degrees(a_end), math.degrees(s['angle'][-1])))
        check(rest < REST, 'turn: the flap is at rest at the end: rate of turning %.2g rad/s, angular acceleration %.2g rad/s2; inertia plus damping %.2g %% of '
              'the moment (below %g %%; the moment changes by %.2g %% over the damper\'s lag)' % (w_end, alpha, 100 * rest, 100 * REST, 100 * drift))
        err = (KT * a_end - m_end) / m_end
        check(m_end > 0 and abs(err) < BALANCE, 'turn: the turning spring carries the stream\'s moment: k angle = %.2f N m/rad x %.4f rad = %.5f N m against %.5f N m '
              'from the forces function object (%+.2f %%, within %g %%)' % (KT, a_end, KT * a_end, m_end, 100 * err, 100 * BALANCE))
        check(np.isfinite(s['angle'][-1]) and abs(s['angle'][-1] - a_end) < 1e-6 + 1e-3 * abs(a_end),
              'turn: the turning spring\'s own report of the angle agrees (%.6f rad)' % s['angle'][-1])


def main():
    ap = argparse.ArgumentParser()
    default = REPO / 'build-of14' if (REPO / 'build-of14' / 'bin' / 'cartesianMesh').exists() else REPO / 'build'
    ap.add_argument('--build', type=Path, default=default)
    ap.add_argument('--cores', type=int, default=4, help='cores for each of the two runs (they run side by side)')
    ap.add_argument('--time', type=float, default=2.0)
    ap.add_argument('--src', type=Path, default=None)
    ap.add_argument('--work', type=Path, default=REPO / 'work' / 'solver_tests')
    ap.add_argument('--only', choices=('travel', 'turn'), default=None)
    ap.add_argument('--setup-only', action='store_true', help='write the cases, do not run the solver')
    a = ap.parse_args()
    f = a.build / 'openfoam_bashrc'
    bashrc = f.read_text().strip() if f.exists() else '/opt/openfoam13/etc/bashrc'
    v = re.search(r'openfoam[-_]?(\d+)', bashrc, re.I)
    version = v.group(1) if v else '13'
    os.environ['MESHER_OPENFOAM_VERSION'] = version
    import setup as S
    import run as R
    src = a.src or REPO / 'work' / 'solver_tests' / ('remesh_body_of' + version)
    if not (src / 'constant' / 'polyMesh' / 'owner').exists():
        sys.exit('no flap case at %s: run tests/solver/remesh/body.py first' % src)
    print('OpenFOAM %s; stream %g m/s, Reynolds number %.0f on the chord' % (version, SPEED, SPEED * 0.3 / NU))
    kinds = [a.only] if a.only else ['travel', 'turn']
    cases = {k: a.work.resolve() / ('restraints_flow_%s_of%s' % (k, version)) for k in kinds}
    models = {}
    for k in kinds:
        m = set_up(S, src, cases[k], k, a)
        if m is not None:
            models[k] = m
    if a.setup_only or len(models) < len(kinds):
        if a.setup_only:
            print('        solver files only, as asked: the solver was not started')
        return
    t0 = time.time()
    for k in kinds:
        R.start(cases[k], models[k], bashrc, fresh=True)
    while any(R.running(cases[k]) for k in kinds) and time.time() - t0 < 3600:
        time.sleep(3)
    for k in kinds:
        judge(S, R, cases[k], S.load(cases[k]), k, time.time() - t0)


if __name__ == '__main__':
    main()
    print('%d checks failed' % len(FAILED) if FAILED else 'all checks passed')
    sys.exit(1 if FAILED else 0)
