#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Passes per time step (outer correctors): any whole number can be set in the form, each of them is run, and with "end the
passes early" the number is the most that is run. A box of 1728 cells, started by the function behind the Run button.

    tests/solver/physics/passes.py

About half a minute. OpenFOAM: MESHER_OPENFOAM_VERSION, or 14."""
import re
import shutil
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import defaults as D                                                                    # noqa: E402
M, S = D.M, D.S
N = 'numerics.'
FLOWS = ('incompressible', 'species', 'vof')


def model(case, flow, **values):
    m = S.set_value(case, S.set_value(case, S.defaults(case), 'physics.flow', flow), 'physics.time', 'transient') if flow != 'vof' else \
        S.set_value(case, S.defaults(case), 'physics.flow', flow)
    for k, v in values.items():
        m = S.set_value(case, m, N + k, v)
    m['run']['cores'] = 1
    return m


def shown(case, m):
    return [f['path'] for s in S.form(case, m)['sections'] for f in s['fields'] if f and str(f.get('path', '')).startswith(N + 'outer')]


def run(root, flow, name, values):
    """Passes of every time step of a short run."""
    case = root / ('%s_%s' % (flow, name))
    M.box(case, 12)
    m = model(case, flow, **values)
    D.no_more_than(m, 5)
    ok, say = D.few_steps(case, m, 5)
    text = (case / 'log.foamRun').read_text()
    return ok, say, [len(re.findall(r'^PIMPLE: Iteration \d+', t, re.M)) for t in re.split(r'^Time = ', text, flags=re.M)[1:]], text


def main():
    root = Path(tempfile.mkdtemp(prefix='physics_passes_'))
    base = root / 'base'
    M.box(base, 12)
    for flow in FLOWS:
        M.check(shown(base, model(base, flow)) == [N + 'outerCorrectors'], '%s: one pass, one field' % flow)
        M.check(shown(base, model(base, flow, outerCorrectors=100)) == [N + 'outerCorrectors', N + 'outerStop'], '%s: 100 passes can be set, the early end is offered' % flow)
        M.check(len(shown(base, model(base, flow, outerCorrectors=100, outerStop=True))) == 4, '%s: its limits are shown once it is on' % flow)
    fast = lambda **v: model(base, 'supersonic', **v)                                   # noqa: E731
    M.check(shown(base, fast(outerCorrectors=100)) == [N + 'outerCorrectors'], 'supersonic: 100 passes can be set, no early end (no residuals to go by)')
    for bad in (0, -3, 2.5):
        try:
            got = model(base, FLOWS[0], outerCorrectors=bad)['numerics']['outerCorrectors']
        except S.SetupError:
            got = 'refused'
        M.check(got == 'refused' or (isinstance(got, int) and got >= 1), '%s passes: %s' % (bad, got))
    jobs = [(f, *j) for f in FLOWS for j in (('four', dict(outerCorrectors=4)), ('early', dict(outerCorrectors=100, outerStop=True, outerStopResidual=1e-3, outerStopDrop=0.2)))]
    jobs.append(('supersonic', 'four', dict(outerCorrectors=4)))
    with ThreadPoolExecutor(7) as ex:
        for (flow, name, _), (ok, say, passes, text) in zip(jobs, ex.map(lambda j: run(root, *j), jobs)):
            M.check(ok, '%s, %s: %s' % (flow, name, say))
            if name == 'four':
                M.check(passes and set(passes) == {4}, '%s: four passes in every step: %s' % (flow, passes))
            else:
                M.check(passes and max(passes) < 100 and 'PIMPLE: Converged in' in text, '%s: 100 allowed, ended early after %s' % (flow, passes))
    if M.FAIL:
        print('the cases are in', root)
    else:
        shutil.rmtree(root, ignore_errors=True)
    print('%d failure%s' % (len(M.FAIL), '' if len(M.FAIL) == 1 else 's'))
    return 1 if M.FAIL else 0


if __name__ == '__main__':
    sys.exit(main())
