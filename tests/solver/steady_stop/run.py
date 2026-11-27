#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""A steady run ends when the monitored values have stopped changing.

    tests/solver/steady_stop/run.py

1. The rule itself (tools/solver/run.py, steady_state) on made-up histories: a settled force is
   steady, a drifting one is not, a force component near zero beside a large one does not block,
   a run shorter than twice the window is never steady, the flow through the open boundaries
   alone is not enough, a run that continues an earlier one is judged on its own iterations.
2. Real runs, started the way the Solver tab starts them: laminar flow of water through an
   orifice (the singleOrifice regression mesh) with the force on the orifice monitored.
   Creeping (0.2 mm/s), 2000 iterations allowed: it must end early with its results saved and
   the reason in its status; with the option off the same case must run on (it is stopped by
   hand after a while) and give the same force. At 1 cm/s the jet behind the orifice wanders
   and the force never settles: that run must not be stopped.
3. Pseudo-time marching (air through the same orifice, compressible): with "Courant number after
   the start" set, the run's watcher writes the larger number into fvSolution once the start is
   over, and the solver goes on with it; without it nothing is touched.

Needs the singleOrifice regression run (work/regression/runs/singleOrifice, or SOLVER_TEST_MESH).
OpenFOAM: $OPENFOAM_BASHRC or /opt/openfoam14/etc/bashrc."""
import math
import os
import shutil
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / 'tools' / 'solver'))
import setup as S  # noqa: E402
import run as R  # noqa: E402

BASHRC = os.environ.get('OPENFOAM_BASHRC', '/opt/openfoam14/etc/bashrc')
SRC = Path(os.environ.get('SOLVER_TEST_MESH', str(REPO / 'work' / ('regression-of14' if '14' in BASHRC else 'regression') / 'runs' / 'singleOrifice')))
OUT = REPO / 'work' / 'solver_tests' / 'steady_stop'
FAILED = []


def check(ok, what):
    print(('  ok    ' if ok else '  FAIL  ') + what, flush=True)
    if not ok:
        FAILED.append(what)
    return ok


def history(n, fx, fy=lambda i: 0.0):
    t = list(range(1, n + 1))
    return {'time': t, 'Fx': [fx(i) for i in t], 'Fy': [fy(i) for i in t], 'Fz': [0.0] * n,
            'Mx': [0.0] * n, 'My': [0.0] * n, 'Mz': [0.3 * fx(i) for i in t]}


print('the rule')
settle = lambda i: 10.0 + 5.0 * math.exp(-i / 40.0)                       # noqa: E731
st = R.steady_state({'forces': history(700, settle), 'flows': {}}, 300, 0.05)
check(st['steady'] and st['physical'], 'a force that has settled is steady (largest change %.2g %%)' % st['worst'][1])
st = R.steady_state({'forces': history(700, lambda i: 10.0 + 0.001 * i), 'flows': {}}, 300, 0.05)
check(not st['steady'] and st['worst'][1] > 1.0, 'a force that drifts by 3 %% over the window is not (%s: %.2g %%)' % st['worst'])
noisy = lambda i: 1e-3 * math.sin(i)                                      # noqa: E731
st = R.steady_state({'forces': history(700, settle, noisy), 'flows': {}}, 300, 0.05)
check(st['steady'], 'a component near zero beside a large one does not block: its change is measured against the whole force (%.2g %%)' % st['worst'][1])
sym = history(700, settle)
sym['Mz'] = [1e-6 * math.sin(0.7 * i) for i in sym['time']]                # a moment about a point of symmetry: noise
st = R.steady_state({'forces': sym, 'flows': {}}, 300, 0.05)
check(st['steady'], 'a moment that is only noise does not block either: it is measured against force times reference length')
st = R.steady_state({'forces': history(500, lambda i: 10.0), 'flows': {}}, 300, 0.05)
check(not st['steady'], 'a run shorter than twice the window is never steady')
flow = {'inlet': {'time': list(range(1, 701)), 'massFlow': [-2.0] * 700}, 'outlet': {'time': list(range(1, 701)), 'massFlow': [2.0] * 700}}
st = R.steady_state({'forces': None, 'flows': flow}, 300, 0.05)
check(not st['steady'] and not st['physical'], 'the flow through the open boundaries alone is not enough when the inflow is given')
st = R.steady_state({'forces': None, 'flows': flow}, 300, 0.05, flow_is_result=True)
check(st['steady'] and st['physical'], 'where pressures drive the flow it is a result: a settled flow is steady')
roles = lambda **kw: {'boundaries': {n: {'role': r} for n, r in kw.items()}}     # noqa: E731
check(R.flow_is_a_result(roles(inlet='totalPressureInlet', outlet='pressureOutlet'))
      and not R.flow_is_a_result(roles(inlet='velocityInlet', outlet='pressureOutlet'))
      and not R.flow_is_a_result(roles(inlet='massFlowInlet', outlet='pressureOutlet'))
      and not R.flow_is_a_result(roles(around='farField'))
      and not R.flow_is_a_result(roles(inlet='supersonicInlet', outlet='supersonicOutlet')),
      'the flow is a result only where pressures drive it: not with a velocity, mass-flow or supersonic inlet or a far field')
rising = {'inlet': {'time': list(range(1, 701)), 'massFlow': [-2.0 - 0.002 * i for i in range(1, 701)]},
          'outlet': {'time': list(range(1, 701)), 'massFlow': [2.0 + 0.002 * i for i in range(1, 701)]}}
st = R.steady_state({'forces': None, 'flows': rising}, 300, 0.05, flow_is_result=True)
check(not st['steady'] and st['worst'][1] > 10, 'and a flow that still grows is not (%s: %.0f %%)' % st['worst'])
p = {'inlet': {'time': list(range(1, 701)), 'p': [50.0 + 30.0 * math.exp(-i / 50.0) for i in range(1, 701)]},
     'outlet': {'time': list(range(1, 701)), 'p': [0.0] * 700}}
st = R.steady_state({'forces': None, 'flows': flow, 'pressures': p}, 300, 0.05)
check(st['steady'] and st['physical'], 'a settled average pressure is (measured against the difference between the patches)')
# a run that continues an earlier one with other settings (the next stage: a new back pressure, a higher speed) is
# judged on its own iterations: the steady end of the run before must not stop it at once (2026-11-26)
st = R.steady_state({'forces': None, 'flows': flow}, 300, 0.05, flow_is_result=True, since=500)
check(not st['steady'], 'continued from iteration 500: 200 iterations of its own are fewer than twice the window, not steady yet')
st = R.steady_state({'forces': None, 'flows': flow}, 300, 0.05, flow_is_result=True, since=0)
check(st['steady'], 'started from 0: the same history is steady')

print('a real run (%s)' % BASHRC)
if not (SRC / 'constant' / 'polyMesh').is_dir():
    check(False, 'the test mesh is there (%s)' % SRC)
else:
    def case(name, steady_stop, speed=2e-4, iterations=2000):
        d = OUT / name
        shutil.rmtree(d, ignore_errors=True)
        (d / 'constant').mkdir(parents=True)
        (d / 'system').mkdir()
        shutil.copytree(SRC / 'constant' / 'polyMesh', d / 'constant' / 'polyMesh')
        m = S.load(d)
        for path, value in [('boundaries.inlet.role', 'velocityInlet'), ('boundaries.outlet.role', 'pressureOutlet'),
                            ('boundaries.inlet.speed', speed), ('physics.turbulence', 'laminar'), ('physics.fluid', 'water'),
                            ('monitors.forcePatches', ['orificeRegion']), ('numerics.residualTarget', 1e-14),
                            ('run.iterations', iterations), ('run.writeEvery', iterations), ('run.cores', 4),
                            ('run.steadyWindow', 60), ('run.steadyBand', 1.0), ('run.steadyStop', steady_stop)]:
            m = S.set_value(d, m, path, value)
        S.save(d, m)
        errs = [q['message'] for q in S.problems(d, m) if q['level'] == 'error']
        if errs:
            raise RuntimeError('; '.join(errs))
        S.write(d, m)
        R.start(d, m, BASHRC, fresh=True)
        return d, m

    try:
        d, m = case('on', True)
        t0 = time.time()
        while R.running(d) and time.time() - t0 < 600:
            time.sleep(2)
        st = R.status(d)
        pr = R.progress(d)
        check(st['state'] == 'CONVERGED' and 'monitored values changed by less than' in st['text'],
              'the run ends by itself with the reason in its status: %s' % st['text'][:150])
        check(120 <= pr['steps'] < 2000, 'well before its 2000 iterations (after %d), and not before twice the window' % pr['steps'])
        times = [t for t in R.time_dirs(d, parallel_too=False) if float(t) > 0]
        check(bool(times) and abs(float(times[-1]) - pr['steps']) < 1.5, 'with its last state saved and joined (time %s)' % (times[-1] if times else None))
        f = R.monitors(d, m)['forces']
        check(bool(f) and R.steady_state({'forces': f, 'flows': {}}, 60, 1.0)['steady'], 'and its force history is steady by the rule')
        fz_on = f['Fz'][-1]                          # the force along the pipe

        d2, m2 = case('off', False)
        t0 = time.time()
        while R.running(d2) and R.progress(d2)['steps'] < pr['steps'] + 150 and time.time() - t0 < 600:
            time.sleep(2)
        going = R.running(d2)
        steps2 = R.progress(d2)['steps']
        f2 = R.monitors(d2, m2)['forces']
        if going:
            R.stop(d2, BASHRC, how='abort')
        check(going and steps2 >= pr['steps'] + 150, 'with the option off the same case runs on (stopped by hand at iteration %d)' % steps2)
        if f2:
            check(abs(f2['Fz'][-1] / fz_on - 1) < 5e-3, 'and its force there is the one the early stop gave (%.6g against %.6g, %+.3f %%)'
                  % (f2['Fz'][-1], fz_on, 100 * (f2['Fz'][-1] / fz_on - 1)))

        d3, m3 = case('wandering', True, speed=0.01, iterations=500)
        t0 = time.time()
        while R.running(d3) and time.time() - t0 < 600:
            time.sleep(2)
        st3, f3 = R.status(d3), R.monitors(d3, m3)['forces']
        change = R.steady_state({'forces': f3, 'flows': {}}, 60, 1.0)['worst']
        check(st3['state'] == 'FINISHED' and R.progress(d3)['steps'] == 500,
              'a flow that does not settle (1 cm/s: %s changes by %.0f %% of its size) is not stopped: %s after %d iterations'
              % (change[0], change[1], st3['text'][:40], R.progress(d3)['steps']))

        print('pseudo-time marching')
        import re

        def pseudo(name, top):
            d = OUT / name
            shutil.rmtree(d, ignore_errors=True)
            (d / 'constant').mkdir(parents=True)
            (d / 'system').mkdir()
            shutil.copytree(SRC / 'constant' / 'polyMesh', d / 'constant' / 'polyMesh')
            m = S.load(d)
            for path, value in [('boundaries.inlet.role', 'velocityInlet'), ('boundaries.outlet.role', 'pressureOutlet'),
                                ('boundaries.inlet.speed', 2.0), ('physics.flow', 'compressible'), ('physics.time', 'pseudo'),
                                ('physics.turbulence', 'laminar'), ('numerics.pseudoCoMax', top), ('run.iterations', 600),
                                ('run.writeEvery', 600), ('run.cores', 4), ('run.steadyStop', False)] + (
                                    [('numerics.pseudoRampAfter', 100)] if top else []):
                m = S.set_value(d, m, path, value)
            S.save(d, m)
            S.write(d, m)
            first = re.search(r'^\s*maxCo\s+([\d.eE+-]+);', (d / 'system' / 'fvSolution').read_text(), re.M).group(1)
            R.start(d, m, BASHRC, fresh=True)
            t0 = time.time()
            while R.running(d) and time.time() - t0 < 900:
                time.sleep(2)
            last = re.search(r'^\s*maxCo\s+([\d.eE+-]+);', (d / 'system' / 'fvSolution').read_text(), re.M).group(1)
            note = d / '.solver' / 'pseudoRamp'
            return d, R.status(d), float(first), float(last), note.read_text().strip() if note.exists() else None

        d4, st4, c0, c1, note = pseudo('pseudo_ramp', 1.0)
        at = float(re.search(r'at iteration ([\d.]+)', note).group(1)) if note else -1
        check(st4['state'] == 'FINISHED' and c0 == 0.5 and c1 == 1.0 and note is not None and 100 <= at < 600,
              'the Courant number is raised once the start is over, in a running solver: %s (%s)' % (note, st4['text'][:30]))
        log = (d4 / R.LOG).read_text(errors='replace')
        scales = [float(x) for x in re.findall(r'^Flow time scale min/max = ([\d.eE+-]+)', log, re.M)]
        k = int(at)
        check(len(scales) >= 600 and min(scales[-50:]) > 1.5 * min(scales[max(0, k - 60):k - 10]),
              'and the solver marches with the larger step after it (smallest pseudo time step %.3g before, %.3g at the end)'
              % (min(scales[max(0, k - 60):k - 10]), min(scales[-50:])))
        d5, st5, c0, c1, note = pseudo('pseudo_plain', 0.0)
        check(st5['state'] == 'FINISHED' and c0 == 0.5 and c1 == 0.5 and note is None, 'left at 0, nothing is raised')
    except Exception as e:  # noqa: BLE001
        check(False, 'the run test went through (%s)' % str(e)[:200])

print('%d checks failed' % len(FAILED) if FAILED else 'all checks passed')
sys.exit(1 if FAILED else 0)
