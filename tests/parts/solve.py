#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""A solver run on a case joined from parts (tools/parts/parts.py): the first run of the heat couple
between separately meshed parts. First run 2026-11-25, OpenFOAM 14 and 13, one core, 36 s: passes.

    tests/parts/solve.py [joined case] [--cores N] [--steps N]

Default case: work/parts_test/assembled (made by tests/parts/run.py): a channel, a cylindrical
fluid part round a paddle (left standing here), and a solid block in the stream. Hot air (350 K)
flows past the block, which starts at 300 K.

Checked: the solver starts and finishes its steps; both couples stay covered (the log's coverage
lines); the block's mean temperature rises; the heat through the block's wall goes into the solid
(negative into the fluid) and is of the order h A dT for a plausible h (1 to 200 W/m2K).

Then 20 steps each with k-omega SST and k-epsilon: the walls get the condition of the add-on libjointWalls, which holds
where the couples give a cell more wall than it has, and omega (epsilon) at the walls does not grow from step to step."""
import argparse
import os
import re
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / 'tools' / 'solver'))
import setup as S  # noqa: E402
import run as R  # noqa: E402

FAILED = []


def check(ok, what):
    print(('  ok    ' if ok else '  FAIL  ') + what, flush=True)
    if not ok:
        FAILED.append(what)
    return ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('case', nargs='?', type=Path, default=REPO / 'work' / 'parts_test' / 'assembled')
    ap.add_argument('--cores', type=int, default=1, help='processes (tests/parts/parallel.py compares a parallel run with a serial one)')
    ap.add_argument('--steps', type=int, default=200)
    ap.add_argument('--bashrc', default='/opt/openfoam14/etc/bashrc')
    a = ap.parse_args()
    v = re.search(r'openfoam[-_]?(\d+)', a.bashrc, re.I)
    os.environ['MESHER_OPENFOAM_VERSION'] = v.group(1) if v else '14'
    case = a.case.resolve()
    if not (case / 'constant' / 'polyMesh' / 'boundary').exists():
        sys.exit('no joined case at %s: run tests/parts/run.py first' % case)
    dt = 2e-3
    m = S.load(case)
    for path, value in [('physics.flow', 'compressible'), ('physics.time', 'transient'), ('physics.turbulence', 'laminar'),
                        ('boundaries.inlet.role', 'velocityInlet'), ('boundaries.inlet.speed', 1.0), ('boundaries.inlet.T', 350.0),
                        ('boundaries.outlet.role', 'pressureOutlet'), ('boundaries.sides.role', 'wall'),
                        ('initial.U', [1.0, 0.0, 0.0]), ('initial.T', 350.0), ('solids.block.T', 300.0),
                        ('run.endTime', a.steps * dt), ('run.deltaT', dt), ('run.adjustTimeStep', False), ('run.writeInterval', a.steps * dt),
                        ('run.cores', a.cores)]:
        try:
            m = S.set_value(case, m, path, value)
        except S.SetupError as e:
            print('        (not set: %s: %s)' % (path, str(e)[:80]))
    S.save(case, m)
    errs = [q['message'] for q in S.problems(case, m) if q['level'] == 'error']
    if not check(not errs, 'the setup is complete' + (': ' + '; '.join(errs)[:300] if errs else '')):
        return
    S.write(case, m)
    R.start(case, m, a.bashrc, fresh=True)
    t0 = time.time()
    while R.running(case) and time.time() - t0 < 3600:
        time.sleep(3)
    st, pr = R.status(case), R.progress(case)
    if not check(st['state'] == 'FINISHED' and pr['steps'] >= a.steps, 'the solver finishes its %d steps (%s, %d steps, %.0f s)' % (a.steps, st['text'][:80], pr['steps'], time.time() - t0)):
        log = (case / R.LOG).read_text(errors='replace')
        mm = re.search(r'FOAM FATAL[^\n]*\n(.*?)\n\s*\n', log, re.S)
        print('        ' + (mm.group(1).replace('\n', ' | ')[:400] if mm else log[-400:]))
        return
    log = (case / R.LOG).read_text(errors='replace')
    cov = [float(x) for x in re.findall(r'(?:Source|Target) min/average/max coverage = [\d.eE+-]+/([\d.eE+-]+)/', log)]
    check(bool(cov) and min(cov) > 0.99, 'the couples stay covered (lowest average coverage %.6f over %d reports)' % (min(cov) if cov else 0, len(cov)))
    mon = R.monitors(case, m)
    T = mon['temperatures'].get('solid block')
    if check(bool(T) and len(T['T']) > 2, 'the monitor records the block\'s mean temperature'):
        check(T['T'][-1] > T['T'][0] + 1e-4 and T['T'][-1] < 350.0, 'the block warms in the hot stream: %.4f K -> %.4f K' % (T['T'][0], T['T'][-1]))
    heat = list(mon['heat'].values())
    if check(bool(heat) and len(heat[0]['Q']) > 2, 'the monitor records the heat through the shared wall'):
        q = heat[0]['Q'][-1]
        area = 2 * (0.4 * 0.4) + 4 * (0.4 * 0.4)                      # the block of the test: 0.4 m cube
        h = abs(q) / (area * 50.0)
        check(q < 0 and 1.0 < h < 200.0, 'heat goes from the fluid into the block: %.3g W (as a heat transfer coefficient %.3g W/m2K over 50 K)' % (q, h))
    for model, field in (('kOmegaSST', 'omega'), ('kEpsilon', 'epsilon')):
        turbulent(case, m, model, field, a.bashrc, dt)


def turbulent(case, m, model, field, bashrc, dt, steps=20):
    for path, value in [('physics.turbulence', model), ('run.endTime', steps * dt), ('run.writeInterval', steps * dt)]:
        m = S.set_value(case, m, path, value)
    S.save(case, m)
    S.write(case, m)
    wall = 'joint%sWallFunction' % field.capitalize()
    text = (case / '0' / S.FLUID_REGION / field).read_text()
    check(wall in text and field + 'WallFunction' not in text and 'libjointWalls.so' in (case / 'system' / 'controlDict').read_text(),
          '%s: every wall has %s, and its library is named' % (model, wall))
    R.start(case, m, bashrc, fresh=True)
    t0 = time.time()
    while R.running(case) and time.time() - t0 < 600:
        time.sleep(1)
    log = (case / R.LOG).read_text(errors='replace')
    # (what is left of the residual shrinks by the same factor in every step when one cell runs away: its size is in the scale)
    left = [float(x) for x in re.findall(r'Solving for %s, .*?Final residual = ([\d.eE+-]+)' % field, log)]
    check(R.status(case)['state'] == 'FINISHED' and len(left) >= steps and min(left[steps // 2:]) > 1e-3 * min(left[:steps // 2]),
          '%s: %d steps, no cell in which %s runs away (%s)' % (model, len(left), field, R.status(case)['text'][:60]))


if __name__ == '__main__':
    main()
    print('%d checks failed' % len(FAILED) if FAILED else 'all checks passed')
    sys.exit(1 if FAILED else 0)
