#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Does every kind of flow start with nothing but its default values? A box of 1728 cells with an inlet and an outlet; the flow is
chosen, then each turbulence model the form offers for it, and the run is started by the function behind the Run button.

    tests/solver/physics/defaults.py [flow ...] [--steps N] [--long]

Without --long a few steps of every pair (about a minute). --long: the first turbulence model only, with the number of steps the form
suggests, at most 40 s each; prints the ranges of the fields to look at. OpenFOAM: MESHER_OPENFOAM_VERSION, or 14."""
import os
import re
import shutil
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
os.environ.setdefault('MESHER_OPENFOAM_VERSION', '14')
import modules as M                                                                     # noqa: E402
S = M.S
import run as R                                                                         # noqa: E402

BASHRC = '/opt/openfoam%s/etc/bashrc' % os.environ['MESHER_OPENFOAM_VERSION']
# what a flow needs that no default can give: (flow, words of the message)
ASKS = {'film': 'not a film mesh'}
FATAL = re.compile(r'FOAM FATAL|Floating point exception|Foam::sigFpe|Segmentation')


def options(case, model, path):
    return [o for s in S.form(case, model)['sections'] for f in s['fields'] if f and f.get('path') == path for o in f['options']]


def ranges(case):
    """Lowest and highest value of the main fields in the last saved result."""
    import numpy as np
    times = sorted((d for d in case.iterdir() if re.fullmatch(r'\d[\d.e+-]*', d.name) and d.name != '0'), key=lambda d: float(d.name))
    out = []
    for f in sorted(times[-1].iterdir()) if times else []:
        if not f.is_file() or not re.fullmatch(r'(U|T|p|p_rgh|alpha|D|sigmaEq)(\.\w+)?', f.name):
            continue
        b = f.read_bytes()
        i = b.index(b'internalField')
        if b[i:i + 40].split()[1] == b'uniform':
            v = [float(x) for x in b[i:b.index(b';', i)].decode().replace('(', ' ').replace(')', ' ').split()[2:]]
            v = np.array([v])
        else:
            j = b.index(b'(', i)
            n, wide = int(b[i:j].split()[-1]), 3 if b'vector' in b[i:j] else 1
            v = np.frombuffer(b, '<f8', n * wide, j + 1) if b'binary' in b[:1500] else \
                np.array(b[j + 1:b.index(b'boundaryField', j)].replace(b'(', b' ').replace(b')', b' ').replace(b';', b' ').split()[:n * wide], float)
            v = v.reshape(n, wide)
        v = np.linalg.norm(v, axis=1) if v.shape[1] == 3 else v
        out.append('%s %.4g to %.4g' % (f.name, v.min(), v.max()))
    return '; at %s: %s' % (times[-1].name, ', '.join(out)) if out else ''


def one(root, flow, turbulence, steps, long):
    case = root / ('%s_%s' % (flow, turbulence or 'default'))
    M.box(case, 12)
    m = S.set_value(case, S.defaults(case), 'physics.flow', flow)
    if turbulence:
        m = S.set_value(case, m, 'physics.turbulence', turbulence)
    m['run']['cores'] = 1
    errors = [p['message'] for p in S.problems(case, m) if p['level'] == 'error']
    if errors and all('OpenFOAM add-ons' in e for e in errors):
        return flow, turbulence, True, 'not run: the add-ons are not built (or MESHER_OF_MODELS does not say where they are)'
    if errors:
        asked = ASKS.get(flow)
        return flow, turbulence, bool(asked) and any(asked in e for e in errors), 'asks first: ' + '; '.join(errors)[:300]
    if not long:
        no_more_than(m, steps)
    ok, say = few_steps(case, m, steps)
    return flow, turbulence, ok, say + (ranges(case) if long else '')


def no_more_than(m, steps):
    dt = float(m['run'].get('deltaT') or 1e-3)
    m['run'].update(iterations=steps, writeEvery=steps, endTime=steps * dt, writeInterval=steps * dt)


def few_steps(case, m, steps):
    """(did it run, what it said) of a run started by the function behind the Run button; stopped after 40 s."""
    S.write(case, m)
    R.start(case, m, BASHRC)
    end = time.time() + 40
    while R.running(case) and time.time() < end:
        time.sleep(0.2)
    cut = R.running(case)
    if cut:
        try:
            R.stop(case, BASHRC, 'kill')
        except R.RunError:                      # (it ended by itself in this moment)
            pass
    logs = {f.name: f.read_text(errors='replace') for f in case.glob('log.*')}
    text = logs.get('log.foamRun', '')
    done = re.findall(r'^Time = ([\d.e+-]+)', text, re.M)
    bad = next(((n, t) for n, t in logs.items() if FATAL.search(t)), None)
    say = '%s, %d steps to %s%s' % (m['physics']['time'], len(done), done[-1] if done else '-', ', cut off' if cut else '')
    if bad:
        i = FATAL.search(bad[1]).start()
        say += '; %s: %s' % (bad[0], ' '.join(bad[1][i:i + 420].split()))
    return bool(done) and not bad and (cut or len(done) >= min(steps, 3)), say


def main():
    long = '--long' in sys.argv
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    steps = 5
    if '--steps' in sys.argv:
        steps = int(args.pop(0)) if args and args[0].isdigit() else 5
    root = Path(tempfile.mkdtemp(prefix='physics_defaults_'))
    base = root / 'base'
    M.box(base, 12)
    jobs = []
    for k, _ in options(base, S.defaults(base), 'physics.flow'):
        if args and k not in args:
            continue
        models = [o[0] for o in options(base, S.set_value(base, S.defaults(base), 'physics.flow', k), 'physics.turbulence')]
        jobs += [(k, None)] if long or not models else [(k, t) for t in models]
    print('%d runs' % len(jobs), flush=True)
    with ThreadPoolExecutor(int(os.environ.get('JOBS', 8))) as ex:
        def go(j):
            try:
                return one(root, *j, steps, long)
            except Exception as e:                                                      # noqa: BLE001  (said in the list)
                return (*j, False, '%s: %s' % (type(e).__name__, e))
        for flow, turbulence, ok, say in ex.map(go, jobs):
            M.check(ok, '%s, %s: %s' % (flow, turbulence or 'default', say))
    if M.FAIL:
        print('the cases are in', root)
    else:
        shutil.rmtree(root, ignore_errors=True)
    print('%d failure%s' % (len(M.FAIL), '' if len(M.FAIL) == 1 else 's'))
    return 1 if M.FAIL else 0


if __name__ == '__main__':
    sys.exit(main())
