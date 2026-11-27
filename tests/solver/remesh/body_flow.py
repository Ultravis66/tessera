#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""A body moved by the flow that turns further than one stretched mesh can take, WITH a flow: the
flap of tests/solver/body_motion/solve.py, free to turn about its span in a stream of 2 m/s.
On one mesh that run fails after about 55 degrees of turning (the mesh between the body and
the rest gives out). Here the run stops by itself every 25 degrees, a mesh is made for the
flap's new place, the flow is mapped onto it, and the run goes on.

    tests/solver/remesh/body_flow.py [--build DIR] [--cores N] [--time T]

Checked: the run finishes; the mesh was made anew at least twice; the flap turned through more
than 55 degrees in all; its rate of turning goes on smoothly across each new mesh; the flow
survives each (continuity error, Courant number); the mesh at the end passes its check."""
import argparse
import os
import re
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / 'tools' / 'solver'))

FAILED = []


def check(ok, what):
    print(('  ok    ' if ok else '  FAIL  ') + what, flush=True)
    if not ok:
        FAILED.append(what)
    return ok


def main():
    ap = argparse.ArgumentParser()
    default = REPO / 'build-of14' if (REPO / 'build-of14' / 'bin' / 'cartesianMesh').exists() else REPO / 'build'
    ap.add_argument('--build', type=Path, default=default)
    ap.add_argument('--cores', type=int, default=8)
    ap.add_argument('--time', type=float, default=0.5)
    ap.add_argument('--travel', action='store_true', help='the flap is free to travel along the stream as well')
    ap.add_argument('--free', action='store_true', help='the flap is free in all six directions (OpenFOAM 14: its principal axes are not the model\'s)')
    a = ap.parse_args()
    f = a.build / 'openfoam_bashrc'
    bashrc = f.read_text().strip() if f.exists() else '/opt/openfoam13/etc/bashrc'
    v = re.search(r'openfoam[-_]?(\d+)', bashrc, re.I)
    version = v.group(1) if v else '13'
    os.environ['MESHER_OPENFOAM_VERSION'] = version
    os.environ['MESHER_BUILD'] = str(a.build.resolve())       # the build the run's own re-meshing uses (tools/solver/run.py mesher_build)
    print('OpenFOAM %s' % version)
    import setup as S
    import run as R

    a.travel = a.travel or a.free
    case = REPO / 'work' / 'solver_tests' / ('body_flap_remesh%s_of%s' % ('_free' if a.free else '_travel' if a.travel else '', version))
    r = subprocess.run([sys.executable, str(REPO / 'tests' / 'solver' / 'body_motion' / 'solve.py'), '--mesh-only', '--build', str(a.build), '--work', str(case)],
                       capture_output=True, text=True)
    if not check('all checks passed' in r.stdout, 'the flap case is meshed and set up (tests/solver/body_motion/solve.py --mesh-only)'):
        print('        ' + r.stdout[-300:].replace('\n', ' | '))
        return
    mdl = S.load(case)
    dt = float(mdl['run']['deltaT'])
    for path, value in [('run.endTime', a.time), ('run.writeInterval', a.time), ('run.cores', a.cores)] + ([('physics.bodyFreeX', True)] if a.travel else []) \
            + ([('physics.' + k, True) for k in ('bodyFreeY', 'bodyFreeZ', 'bodyTurnX', 'bodyTurnY')] if a.free else []):
        mdl = S.set_value(case, mdl, path, value)
    S.save(case, mdl)
    angle, travel = S.body_remesh_limits(S.Ctx(case, mdl).ph)
    errs = [q['message'] for q in S.problems(case, mdl) if q['level'] == 'error']
    if not check(not errs and mdl['physics'].get('bodyRemesh', True) and angle == 25.0, 'the mesh is to be made anew after %g degrees of turning or %.3g m of travel' % (angle, travel)):
        return
    S.write(case, mdl)
    R.start(case, mdl, bashrc, fresh=True)
    t0 = time.time()
    while R.running(case) and time.time() - t0 < 3000:
        time.sleep(3)
    st = R.status(case)
    log = (case / R.LOG).read_text(errors='replace')
    steps = int(round(a.time / dt))
    times = [float(x) for x in re.findall(r'^Time = ([\d.eE+-]+)', log, re.M)]
    if not check(st['state'] == 'FINISHED' and times and abs(times[-1] - a.time) < 1e-9, 'the run finishes at %g s (%s, %.0f s of wall time)' % (a.time, st['text'][:90], time.time() - t0)):
        mm = re.search(r'FOAM FATAL[^\n]*\n(.*?)\n\s*\n', log, re.S)
        print('        ' + (mm.group(1).replace('\n', ' | ')[:600] if mm else log[-500:].replace('\n', ' | ')))
        rl = case / 'log.remesh'
        if rl.exists():
            print('        log.remesh: ' + rl.read_text(errors='replace')[-400:].replace('\n', ' | '))
        return
    marks = (case / '.solver' / 'remeshes').read_text().strip().splitlines() if (case / '.solver' / 'remeshes').exists() else []
    check(len(marks) >= (1 if a.travel else 2), 'the mesh was made anew %d time%s on the way' % (len(marks), '' if len(marks) == 1 else 's'))
    for line in marks[:6]:
        print('        ' + line[:160])
    # the turning in all: what was kept at the last new mesh, and what the mover reports since
    import remesh as RM
    final = S.load(case)
    kept = np.array((final['physics'].get('bodyState') or {}).get('turned', [1, 0, 0, 0, 1, 0, 0, 0, 1]), float).reshape(3, 3)
    last = RM.read_body_state(case)
    c0, q0 = RM.mover_start(case)
    total = (np.array(last['orientation']).reshape(3, 3) @ q0.T) @ kept
    # the angle itself passes through more than 180 degrees of range: add up the mover's rate
    blocks = re.split(r'\n(?=Time = [\d.eE+-]+s?\n)', log)
    tt, ww, cont, co = [], [], [], []
    for b in blocks:
        m = re.match(r'Time = ([\d.eE+-]+)', b)
        w = re.findall(r'Angular velocity: \(([-\d.eE+]+) ([-\d.eE+]+) ([-\d.eE+]+)\)', b)
        if not m or not w:
            continue
        c_ = re.findall(r'sum local = ([\d.eE+-]+)', b)
        k_ = re.search(r'Courant Number mean: [\d.eE+-]+ max: ([\d.eE+-]+)', b)
        tt.append(float(m.group(1))); ww.append(float(w[-1][2])); cont.append(float(c_[-1]) if c_ else np.nan); co.append(float(k_.group(1)) if k_ else np.nan)
    tt, ww, cont, co = np.array(tt), np.array(ww), np.array(cont), np.array(co)
    swept = float(np.degrees(np.abs(ww).sum() * dt))
    net = float(np.degrees(ww.sum() * dt))
    check(swept > (25.0 if a.travel else 55.0), 'the flap turned through %.0f degrees in all (net %.0f; one mesh gave out at about 55)' % (swept, net))
    check(abs(np.degrees(np.arctan2(total[1, 0], total[0, 0])) - ((net + 180) % 360 - 180)) < 3.0,
          'the turning kept across the new meshes agrees with the mover\'s rate added up (%.1f and %.1f degrees)' % (np.degrees(np.arctan2(total[1, 0], total[0, 0])), (net + 180) % 360 - 180))
    # the rate of turning across each new mesh
    stops = [float(x) for x in re.findall(r'^at ([\d.eE+-]+) s', '\n'.join(marks), re.M)]
    usual = np.abs(np.diff(ww)).mean()
    worst = 0.0
    for ts in stops:
        k = int(np.argmin(np.abs(tt - ts)))
        worst = max(worst, np.abs(np.diff(ww[max(k - 1, 0):k + 6])).max())
    check(worst < 10 * usual + 0.05 * np.abs(ww).max(), 'the rate of turning goes on smoothly across each new mesh: largest change from step to step there %.3g rad/s (usual %.3g, the rate up to %.3g)' % (worst, usual, np.abs(ww).max()))
    after = [np.nanmax(cont[int(np.argmin(np.abs(tt - ts))):int(np.argmin(np.abs(tt - ts))) + 5]) for ts in stops] or [0.0]
    check(max(after) < 1e-6 and np.nanmax(co[5:]) < 5, 'the flow survives each: continuity error in the steps after a new mesh up to %.2g (usual %.2g), largest Courant number %.2f'
          % (max(after), np.nanmedian(cont), np.nanmax(co[5:])))
    if a.travel:
        cen = np.array([[float(x) for x in g] for g in re.findall(r'Centre of rotation: \(([-\d.eE+]+) ([-\d.eE+]+) ([-\d.eE+]+)\)', log)])
        check(len(cen) > 50 and cen[-1, 0] > 0.01 and (a.free or np.abs(cen[:, 1:]).max() < 1e-9),
              'the stream carries the flap along: %.3f m downstream at the end, %s' % (cen[-1, 0], ('and %.3f m across (free there)' % np.abs(cen[:, 1:]).max()) if a.free
                                                                                     else 'and not at all across (held there; %.1g m)' % np.abs(cen[:, 1:]).max()))
        per_step = np.array([[float(x) for x in g[-1]] for g in (re.findall(r'Centre of rotation: \(([-\d.eE+]+) ([-\d.eE+]+) ([-\d.eE+]+)\)', b_) for b_ in blocks) if g])
        step = np.linalg.norm(np.diff(per_step, axis=0), axis=1)          # (one place per time step: the mover reports in every outer iteration)
        check(np.abs(np.diff(step)).max() < 0.2 * step.max() + 1e-7, 'its place goes on without a jump across the new meshes (its step grows to %.2g m; largest change of the step %.2g m)'
              % (step.max(), np.abs(np.diff(step)).max()))
        # the mesh against the state: the flap's wall points in the last mesh, carried back by the saved motion, lie on the flap as it started
        sys.path.insert(0, str(REPO / 'tools' / 'summary'))
        from layer_report import Mesh
        mesh = Mesh(str(case))
        qf = next(x for x in mesh.patches if x['name'] == 'flap')
        ids = np.unique(np.concatenate([mesh.face_points(f_) for f_ in range(qf['start'], qf['start'] + qf['n'])]))
        start_c = np.array((final['physics'].get('bodyState') or {}).get('centre', [0, 0, 0]), float)   # where the last mesh was made
        back = (mesh.P[ids] - start_c) @ kept                     # undo the travel and the turning up to that mesh
        half = np.array([0.15, 0.02, 0.3])
        rz = np.array([[np.cos(np.radians(30)), -np.sin(np.radians(30)), 0], [np.sin(np.radians(30)), np.cos(np.radians(30)), 0], [0, 0, 1]])
        b = back @ rz
        outside = np.linalg.norm(np.maximum(np.abs(b) - half, 0), axis=1)
        off = np.where(outside > 0, outside, np.abs(np.min(half - np.abs(b), axis=1)))
        check(np.median(off) < 1e-4 and off.max() < (0.011 if a.free else 0.006), 'the last mesh holds the flap where its state says: carried back by the travel and turning kept, its wall points lie on the flap as it started (half within %.1g m, all within %.2g m)' % (np.median(off), off.max()))
    subprocess.run(['bash', '-c', 'source "%s" >/dev/null 2>&1; cd "%s" && checkMesh -latestTime > log.checkMesh.end 2>&1' % (bashrc, case)])
    cm = (case / 'log.checkMesh.end').read_text(errors='replace')
    no = re.search(r'non-orthogonality Max: ([\d.]+)', cm)
    check('Mesh OK' in cm, 'the mesh at the end passes its check (max non-orthogonality %s degrees)' % (no.group(1)[:5] if no else '?'))


if __name__ == '__main__':
    main()
    print('%d checks failed' % len(FAILED) if FAILED else 'all checks passed')
    sys.exit(1 if FAILED else 0)
