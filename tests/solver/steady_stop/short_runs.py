#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""A steady run that settles in its first seconds is stopped there, not run to its last iteration.

    tests/solver/steady_stop/short_runs.py [--of 14 13] [--out DIR] [kind ...]

kinds: pressure explicit implicit (default: all three).

The steady-state stop writes stopAt writeNow into controlDict when the monitored values have settled. OpenFOAM takes
a file as changed only when its time stamp is more than 10 s past the one it read, so a stop written within 10 s of
the case files (a run that settles in its first seconds) used to be ignored: a run found steady at iteration 683
went on to all 3000. Here a small duct (blockMesh, 40 x 8 x 4 cells, walls all round) is run from the Solver tab's
start (tools/solver/run.py start) with the force on its walls monitored, a window of 30 iterations, a band of 1 %
and 20000 iterations allowed:
  pressure   laminar water at 1 cm/s, the pressure-based steady solver (SIMPLE)
  explicit   laminar air at Mach 2, density-based (densityFluid, AUSM+-up), explicit pseudo-time stepping
  implicit   the same with the implicit stepping
Each must end by itself with CONVERGED and the reason in its status, within 100 iterations of the iteration the
watcher found steady (its check comes every 5 s; the solver goes on meanwhile), with that last state saved. Each
run is on one core and takes a few seconds. The add-on libraries (density-based) are taken from $MESHER_OF_MODELS
(default <repo>/work/of_models). Exits 1 on a failure.
"""
import argparse
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / 'tools' / 'solver'))
ap = argparse.ArgumentParser()
ap.add_argument('--of', nargs='+', default=['14'], help='OpenFOAM versions (default 14)')
ap.add_argument('--out', default=str(REPO / 'work' / 'solver_tests' / 'steady_stop_short'))
ap.add_argument('kinds', nargs='*', default=['pressure', 'explicit', 'implicit'])
a = ap.parse_args()

FAILED = []
ITERATIONS, WINDOW, BAND, SLACK = 20000, 30, 1.0, 100


def check(ok, what):
    print(('  ok    ' if ok else '  FAIL  ') + what, flush=True)
    if not ok:
        FAILED.append(what)
    return ok


def duct(case, bashrc):
    (case / 'system').mkdir(parents=True)
    (case / 'constant').mkdir()
    (case / 'system' / 'controlDict').write_text(
        'FoamFile { format ascii; class dictionary; object controlDict; }\napplication blockMesh;\nstartTime 0;\n'
        'endTime 1;\ndeltaT 1;\nwriteControl timeStep;\nwriteInterval 1;\n')
    (case / 'system' / 'blockMeshDict').write_text("""FoamFile { format ascii; class dictionary; object blockMeshDict; }
convertToMeters 1;
vertices ((0 0 0) (0.2 0 0) (0.2 0.02 0) (0 0.02 0) (0 0 0.01) (0.2 0 0.01) (0.2 0.02 0.01) (0 0.02 0.01));
blocks (hex (0 1 2 3 4 5 6 7) (40 8 4) simpleGrading (1 1 1));
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }
);
""")
    r = subprocess.run(['bash', '-c', 'source %s >/dev/null 2>&1; cd "%s" && blockMesh > log.blockMesh 2>&1' % (bashrc, case)])
    if r.returncode != 0:
        raise RuntimeError('blockMesh failed: %s' % (case / 'log.blockMesh'))
    for f in ('controlDict', 'blockMeshDict'):
        (case / 'system' / f).unlink()


def settings(kind):
    common = [('monitors.forcePatches', ['walls']), ('run.iterations', ITERATIONS),
              ('run.writeEvery', ITERATIONS), ('run.cores', 1), ('run.steadyStop', True), ('run.steadyWindow', WINDOW),
              ('run.steadyBand', BAND), ('boundaries.walls.role', 'wall')]
    if kind == 'pressure':
        return [('physics.fluid', 'water'), ('physics.turbulence', 'laminar'), ('boundaries.inlet.role', 'velocityInlet'),
                ('boundaries.inlet.speed', 0.01), ('boundaries.outlet.role', 'pressureOutlet'),
                ('numerics.residualTarget', 1e-14)] + common
    u, p, t = 2.0 * 347.2, 1e5, 300.0                  # Mach 2 in air at 300 K
    return [('physics.flow', 'supersonic'), ('physics.fluid', 'air'), ('physics.inviscid', False),
            ('physics.turbulence', 'laminar'), ('numerics.densityFlux', 'ausm'), ('numerics.densityStepping', kind),
            ('boundaries.inlet.role', 'supersonicInlet'), ('boundaries.inlet.velocity', [u, 0, 0]),
            ('boundaries.inlet.p', p), ('boundaries.inlet.T', t), ('boundaries.outlet.role', 'supersonicOutlet'),
            ('initial.U', [u, 0, 0]), ('initial.p', p), ('initial.T', t)] + common


def run(ofv, kind, out):
    import importlib
    os.environ['MESHER_OPENFOAM_VERSION'] = ofv
    import setup as S
    import run as R
    importlib.reload(S)
    bashrc = '/opt/openfoam%s/etc/bashrc' % ofv
    d = out / ('of' + ofv) / kind
    shutil.rmtree(d, ignore_errors=True)
    duct(d, bashrc)
    m = S.load(d)
    for path, value in settings(kind):
        m = S.set_value(d, m, path, value)
    errs = [q['message'] for q in S.problems(d, m) if q['level'] == 'error']
    if not check(not errs, 'OF%s %s: the setup has no errors %s' % (ofv, kind, '; '.join(errs)[:200])):
        return
    S.save(d, m)
    S.write(d, m)
    t0 = time.time()
    R.start(d, m, bashrc, fresh=True)
    while R.running(d) and time.time() - t0 < 110:
        time.sleep(0.5)
    if R.running(d):
        R.stop(d, bashrc, how='abort')
        for _ in range(40):
            if not R.running(d):
                break
            time.sleep(0.5)
    seconds = time.time() - t0
    st, pr = R.status(d), R.progress(d)
    steady = d / '.solver' / 'steady'
    found = re.search(r'iteration ([\d.eE+-]+)\)', steady.read_text()) if steady.exists() else None
    at = float(found.group(1)) if found else None
    times = [t for t in R.time_dirs(d, parallel_too=False) if float(t) > 0]
    print('    OF%s %s: %s; found steady at iteration %s, ended after %d of %d iterations, %.0f s'
          % (ofv, kind, st['text'][:60], at, pr['steps'], ITERATIONS, seconds), flush=True)
    check(st['state'] == 'CONVERGED' and 'monitored values changed by less than' in st['text'],
          'OF%s %s: the run ends by itself, steady, with the reason in its status' % (ofv, kind))
    check(at is not None and 2 * WINDOW <= at and pr['steps'] <= at + SLACK,
          'OF%s %s: within %d iterations of being found steady (found at %s, ended at %d)' % (ofv, kind, SLACK, at, pr['steps']))
    check(bool(times) and abs(float(times[-1]) - pr['steps']) < 1.5, 'OF%s %s: its last state is saved (time %s)'
          % (ofv, kind, times[-1] if times else None))


out = Path(a.out)
for ofv in a.of:
    print('OpenFOAM %s' % ofv)
    for kind in a.kinds:
        try:
            run(ofv, kind, out)
        except Exception as e:  # noqa: BLE001
            check(False, 'OF%s %s: the run went through (%s)' % (ofv, kind, str(e)[:200]))
print('%d checks failed' % len(FAILED) if FAILED else 'all checks passed')
sys.exit(1 if FAILED else 0)
