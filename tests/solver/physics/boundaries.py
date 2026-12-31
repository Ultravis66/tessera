#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Does every kind of flow take every type of boundary the form offers for it? A small box with an inlet and an outlet: each type is
set on the inlet, then on the outlet, and each choice among its inputs is made once; everything else keeps its default value.

    tests/solver/physics/boundaries.py [flow ...] [--run]

Without --run the form, its warnings and the files are made (half a minute). --run: OpenFOAM does ten steps with each as well
(some minutes); what the form refuses with a message is not started, and a run may only stop where the form warned of it. OpenFOAM: MESHER_OPENFOAM_VERSION, or 14."""
import os
import shutil
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import defaults as D                                                                    # noqa: E402
S, M = D.S, D.M
ENDS = ('inlet', 'outlet')
CELLS = int(os.environ.get('CELLS', 6))                  # (along each side of the box)


def fields_of(case, model, patch):
    return next(b for b in S.form(case, model)['boundaries'] if b['patch'] == patch)['fields']


def variants(case, model):
    """[(name, [(path, value), ...])]"""
    out = []
    for patch in ENDS:
        for role in [r[0] if isinstance(r, (list, tuple)) else r.get('key') or r.get('role') for r in S.form(case, model)['roles']]:
            if role in ('periodic', 'unassigned', 'constraint'):
                continue                                                                # (needs a partner of the same shape)
            first = [('boundaries.%s.role' % patch, role)]
            out.append(('%s %s' % (patch, role), first))
            try:
                m = apply(case, model, first)
                fields = fields_of(case, m, patch)
            except Exception:                                                           # noqa: BLE001  (found by the first variant)
                continue
            for f in fields:
                if f.get('path') and f['type'] in ('choice', 'bool'):
                    for o in [o[0] for o in f['options']] if f['type'] == 'choice' else [True, False]:
                        if o != f['value']:
                            out.append(('%s %s, %s %s' % (patch, role, f['path'].split('.')[-1], o), first + [(f['path'], o)]))
    return out


def apply(case, model, pairs):
    for path, value in pairs:
        model = S.set_value(case, model, path, value)
    return model


def one(job):
    root, flow, name, pairs, run = job
    case = Path(root) / ('%s_%s' % (flow, ''.join(c if c.isalnum() else '_' for c in name)))
    try:
        M.box(case, max(CELLS, 12) if flow == 'flame' else CELLS)             # (OpenFOAM 14 loses the thin flame on 6 cells and divides by zero)
        m = apply(case, S.set_value(case, S.defaults(case), 'physics.flow', flow), pairs)
        m['run']['cores'] = 1
        S.form(case, m)
        said = S.problems(case, m)
        errors = [p['message'] for p in said if p['level'] == 'error' and 'OpenFOAM add-ons' not in p['message']]
        risks = [p['message'] for p in said if p.get('risk')]
        if errors:
            return flow, name, True, 'asks first: ' + '; '.join(errors)[:200]
        if any('OpenFOAM add-ons' in p['message'] for p in said):
            return flow, name, True, 'not made: the add-ons are not built (or MESHER_OF_MODELS does not say where they are)'
        S.generate(case, m)
        if not run:
            return flow, name, True, 'files made'
        D.no_more_than(m, 10)
        ok, say = D.few_steps(case, m, 10)
        if not ok and risks:
            return flow, name, True, 'stops, and the form said so: ' + '; '.join(risks)[:200]
        return flow, name, ok, say
    except Exception as e:                                                              # noqa: BLE001  (said in the list)
        import traceback
        at = traceback.extract_tb(e.__traceback__)[-1]
        return flow, name, False, '%s: %s (%s:%d)' % (type(e).__name__, str(e)[:300], Path(at.filename).name, at.lineno)


def main():
    run, args = '--run' in sys.argv, [a for a in sys.argv[1:] if not a.startswith('--')]
    root = Path(tempfile.mkdtemp(prefix='physics_boundaries_'))
    base = root / 'base'
    M.box(base, CELLS)
    jobs = []
    for flow, _ in D.options(base, S.defaults(base), 'physics.flow'):
        if args and flow not in args or flow in D.ASKS:
            continue
        jobs += [(str(root), flow, name, pairs, run) for name, pairs in variants(base, S.set_value(base, S.defaults(base), 'physics.flow', flow))]
    print('%d set-ups' % len(jobs), flush=True)
    with ProcessPoolExecutor(int(os.environ.get('JOBS', 8))) as ex:
        for flow, name, ok, say in ex.map(one, jobs, chunksize=4):
            M.check(ok, '%s, %s: %s' % (flow, name, say))
    if M.FAIL and run:
        print('the cases are in', root)
    else:
        shutil.rmtree(root, ignore_errors=True)
    print('%d failure%s' % (len(M.FAIL), '' if len(M.FAIL) == 1 else 's'))
    return 1 if M.FAIL else 0


if __name__ == '__main__':
    sys.exit(main())
