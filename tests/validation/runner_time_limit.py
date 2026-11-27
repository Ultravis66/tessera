#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""The validation runner's time limit ends the whole solver run, not only its shell.

    tests/validation/runner_time_limit.py [--build PREFIX] [--out DIR]

A variant of the laminar pipe case (tests/validation/cases/pipe_laminar.py) on a coarse mesh, given far more
iterations than it can do and a solve time limit of 6 s, is run through the runner itself (run_variant), on one
core and on two (mpirun). When run_variant has returned, no process may be left with the variant's folder as its
working directory (looked for through /proc): not foamRun, not mpirun or its ranks, not the steady-run watcher.
Anything found is reported and then ended by its own process number, so a failing test leaves the machine as it
found it. Each run takes well under a minute (meshing included) on one or two cores. Exits 1 on a failure.
"""
import argparse
import os
import signal
import sys
import tempfile
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
ap = argparse.ArgumentParser()
ap.add_argument('--build', default=os.environ.get('VALIDATION_BUILD') or str(REPO / 'build-of14'),
                help='mesher build prefix (default: VALIDATION_BUILD, else <repo>/build-of14)')
ap.add_argument('--out', default=None, help='folder for the runs (default: a new temporary folder)')
a = ap.parse_args()
os.environ['VALIDATION_BUILD'] = str(Path(a.build).resolve())      # read by the runner when it is imported
os.environ['MESHER_BUILD'] = os.environ['VALIDATION_BUILD']
sys.path.insert(0, str(REPO / 'tools' / 'validation'))
import runner as V  # noqa: E402

FAIL = []


def check(ok, what):
    print('  %-4s %s' % ('ok' if ok else 'FAIL', what), flush=True)
    if not ok:
        FAIL.append(what)


def left_in(folder):
    """(pid, command) of every live process whose working directory is folder or below it."""
    folder = Path(folder).resolve()
    out = []
    for p in Path('/proc').iterdir():
        if not p.name.isdigit() or int(p.name) == os.getpid():
            continue
        try:
            cwd = Path(os.readlink(p / 'cwd'))
            stat = (p / 'stat').read_text()
            if stat[stat.rfind(')') + 2:].split()[0] == 'Z':
                continue
            cmd = (p / 'cmdline').read_bytes().replace(b'\0', b' ').decode(errors='replace').strip()
        except OSError:
            continue
        if cwd == folder or folder in cwd.parents:
            out.append((int(p.name), cmd[:100]))
    return out


root = Path(a.out) if a.out else Path(tempfile.mkdtemp(prefix='runner_time_limit_'))
root.mkdir(parents=True, exist_ok=True)
print('runs in %s, mesher build %s' % (root, V.BUILD))

print('a command with processes in the background (no solver: killed at once)')
q = root / 'background'
q.mkdir(exist_ok=True)
try:
    V.sh('sleep 300 & sleep 300 & sleep 300', q, q / 'log', 2)
    check(False, 'the time limit raises')
except RuntimeError as e:
    check('time limit' in str(e), 'the time limit raises: %s' % e)
left = left_in(q)
check(not left, 'and nothing it started is left%s' % ''.join('\n         left: %d %s' % x for x in left))
for pid, _ in left:
    os.kill(pid, signal.SIGKILL)
print('the runner stopped while a command runs')
import threading  # noqa: E402


def long_command():
    try:
        V.sh('sleep 300 & sleep 300', q, q / 'log', 300)
    except RuntimeError:            # 'the runner is being stopped'
        pass


th = threading.Thread(target=long_command, daemon=True)
th.start()
time.sleep(1.0)
V.end_all()
th.join(20)
left = left_in(q)
check(not th.is_alive() and not left, 'end_all ends it and everything it started%s' % ''.join('\n         left: %d %s' % x for x in left))
for pid, _ in left:
    os.kill(pid, signal.SIGKILL)
V._stopping.clear()
mod = V.load_case('pipe_laminar')
for cores in (1, 2):
    variant = {'name': 'time_limit_np%d' % cores, 'mesh': {'maxCellSize': V.load_case('pipe_laminar').D / 6},
               'setup': {'run.iterations': 1000000, 'run.writeEvery': 1000000, 'numerics.residualTarget': 1e-30},
               'meshMinutes': 3, 'solveMinutes': 0.1, 'note': 'time limit test'}
    print('%d core%s' % (cores, '' if cores == 1 else 's'))
    t0 = time.time()
    res = V.run_variant(mod, variant, root, cores, keep=True)
    d = root / 'pipe_laminar' / variant['name']
    left = left_in(d)
    log = (d / 'log.foamRun').read_text(errors='replace') if (d / 'log.foamRun').exists() else ''
    steps = log.count('\nTime = ')
    check(res.get('cells') is not None and steps > 0, 'the variant was meshed (%s cells) and solved for a while (%d steps)' % (res.get('cells'), steps))
    check('time limit' in str(res.get('error', '')), 'it ended on its time limit: %s' % str(res.get('error', ''))[:160])
    check(not left, 'no process is left in its folder after %.0f s%s' % (time.time() - t0, ''.join('\n         left: %d %s' % x for x in left)))
    for pid, _ in left:                 # clean up by exact process number
        try:
            os.kill(pid, signal.SIGKILL)
        except OSError:
            pass
print('%d checks failed' % len(FAIL) if FAIL else 'all checks passed')
sys.exit(1 if FAIL else 0)
