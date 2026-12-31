#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""A steady run in stages: a staged start (the rotor speed raised in steps, a boundary value changed in steps)
and a sweep of one boundary value (the back pressure of a speed line), each stage going on from the result of the
one before.

The plan is the setup's (setup.stage_plan: run.staged, run.stages, run.sweep, run.sweepValues, run.stageTarget).
The run is the Solver tab's own (run.start and its run script): start() calls begin(), which writes the files of
the first stage, and the run script calls `run.py --stage-end CASE BASHRC RC` after each pass of the solver, which
calls end(): the stage just finished is recorded and, when another follows, its files are written and the script
goes round once more (decomposing the latest time again for a parallel run). The setup itself (solverSetup.json)
is not changed: each stage runs with a copy of it (setup.stage_model) that has the stage's rotor speed, boundary
value and end. What a stage changes reaches the run as the validation runner does it (tools/validation/runner.py
restage): every file outside the time folders is written again (a new speed reaches constant/MRFProperties), and
in the field files of the time the stage starts from the boundary entries that differ between the two stages are
replaced; the internal fields are kept.

Files in <case>/.solver/:
  stage_plan.json  the plan and the setup it was made from (the run's own copy: the setup may change meanwhile)
  stage.json       the stage running: {index (from 0), total, label, start (time name), logOffset, startedAt}
  stages.json      the record: {case, started, finished, target, plan, rows}, one row per finished stage: index,
                   kind (stage | point), label, speedPercent, rpm, target, value, iterations, startTime, time (the
                   time name of its result), converged, steady (the steady stop's reason), stopped, failed,
                   seconds, massFlow {patch: kg/s, positive leaves}, balance, and performance: the JSON object of
                   tools/post/turbo.py performance CASE --time T --json where that script is there (else
                   performanceError says why not); for a case with a far field and monitored walls instead aero:
                   tools/post/aero.py point (alpha, Cl, Cd, CdPressure, CdFriction, Cm, yPlus statistics). With
                   run.sweepKeep 'last' (setup.sweep_keep) the results of earlier rows are deleted as each row is
                   finished: those rows get kept: false, the record deleted: [time names]
  stage_watch.sh   the steady watcher's lines for the next stage (sourced by the run script)
  stagesDone       the line for the run's final status when every stage has run
"""
import copy
import json
import re
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import setup as S  # noqa: E402

PLAN, CURRENT, RECORD, WATCH, DONE = 'stage_plan.json', 'stage.json', 'stages.json', 'stage_watch.sh', 'stagesDone'
NEXT = 3                    # exit code of run.py --stage-end when another stage follows
TIME_DIR = re.compile(r'^\d+(\.\d+)?([eE][+-]?\d+)?$')
TURBO = REPO / 'tools' / 'post' / 'turbo.py'
CONVERGED = re.compile(rb'reached convergence|SIMPLE solution converged|PIMPLE solution converged|solution converged')


class StageError(Exception):
    pass


def solver_dir(case):
    d = Path(case) / '.solver'
    d.mkdir(exist_ok=True)
    return d


def _read(path, default=None):
    try:
        return json.loads(Path(path).read_text())
    except (OSError, ValueError):
        return default


def _write(path, data):
    tmp = Path(str(path) + '.tmp')
    tmp.write_text(json.dumps(data, indent=1, default=float) + '\n')
    tmp.replace(path)


def latest_time(case):
    """The latest saved time of the case itself (a parallel run's times are joined after each pass): its name."""
    found = {}
    for d in Path(case).iterdir():
        if d.is_dir() and TIME_DIR.match(d.name):
            found[float(d.name)] = d.name
    return found[max(found)] if found else '0'


def _fields():
    sys.path.insert(0, str(REPO / 'tools' / 'post'))
    import fields
    return fields


def boundary_entries(text):
    """{patch: entry text} of the boundaryField of a field file the setup wrote."""
    F = _fields()
    raw = text.encode() if isinstance(text, str) else text
    return {name.decode(): raw[a:z].decode().strip('\n') for a, z, name in (F.patch_entry_spans(raw) or [])}


def restage(case, before, after, force=()):
    """The files of the next stage (after; before: those of the stage just run, both from setup.generate): every
    file outside the time folders written again, and in the field files of the latest time the boundary entries
    that differ between the two (and all entries of the patches in force) put in place. -> {field: [patches]}."""
    F = _fields()
    case = Path(case)
    import casefiles
    casefiles.put(case, {n: t for n, t in after.items() if not n.startswith('0/')}, why='Next stage of the run')
    latest = case / latest_time(case)
    changed = {}
    for name, text in after.items():
        if not name.startswith('0/'):
            continue
        old, new = boundary_entries(before.get(name, '')) if name in before else {}, boundary_entries(text)
        diff = {p: e for p, e in new.items() if old.get(p) != e or p in force}
        f = latest / name[2:]
        if diff and f.is_file():
            raw, done = F.replace_patch_entries(f.read_bytes(), diff)
            if done:
                f.write_bytes(raw)
                changed[name[2:]] = done
    return changed


def _log_size(case):
    f = Path(case) / 'log.foamRun'
    return f.stat().st_size if f.exists() else 0


def _set_current(case, plan, index, start):
    s = plan[index]
    _write(solver_dir(case) / CURRENT, {'index': index, 'total': len(plan), 'number': index + 1, 'label': s['label'],
                                        'kind': s['kind'], 'start': start, 'logOffset': _log_size(case),
                                        'startedAt': time.time()})


def begin(case, model, bashrc):
    """Before the run script starts: the plan and the record anew, the files of the first stage. -> the setup of the
    first stage (for the steady watcher of the first pass)."""
    case = Path(case)
    plan = S.stage_plan(case, model)
    if not plan:
        raise StageError('no stages to run')
    d = solver_dir(case)
    for name in (CURRENT, DONE, WATCH):
        (d / name).unlink(missing_ok=True)
    start = latest_time(case)
    first = S.stage_model(model, plan[0], float(start))
    target = plan[0].get('target')
    # (an angle of attack turns the far field's velocity: the entries of the patch are put in place; the initial
    # field inside stays as it is, the first point starts from it)
    restage(case, S.generate(case, model), S.generate(case, first), force=(target.split('.')[0],) if target else ())
    _write(d / PLAN, {'plan': plan, 'model': model, 'bashrc': str(bashrc), 'started': time.time()})
    _write(d / RECORD, {'case': str(case), 'started': time.time(), 'finished': None, 'target': target,
                        'plan': plan, 'rows': []})
    _set_current(case, plan, 0, start)
    return first


def performance(case, time_name):
    """The turbomachinery numbers of a result from tools/post/turbo.py (when it is there): (object, None), or
    (None, why not)."""
    if not TURBO.exists():
        return None, 'tools/post/turbo.py is not available'
    try:
        r = subprocess.run([sys.executable, str(TURBO), 'performance', str(case), '--time', str(time_name), '--json'],
                           capture_output=True, text=True, timeout=1800)
    except (OSError, subprocess.SubprocessError) as e:
        return None, str(e)[:300]
    if r.returncode != 0:
        return None, ('exit %d: ' % r.returncode + (r.stderr or r.stdout).strip()[-300:])
    try:
        obj = json.loads(r.stdout)
    except ValueError:
        obj = None
        for line in reversed(r.stdout.strip().splitlines()):
            try:
                obj = json.loads(line)
                break
            except ValueError:
                continue
    if not isinstance(obj, dict):
        return None, 'no JSON object in its output'
    return obj, None


def record_row(case, stage, cur, model, rc, time_name):
    """One row of the record for the stage just finished."""
    import run as R
    case = Path(case)
    d = solver_dir(case)
    start = float(cur['start'])
    new = float(time_name) > start
    steady = (d / 'steady').read_text().strip() if (d / 'steady').exists() else None
    try:
        with open(case / 'log.foamRun', 'rb') as f:
            f.seek(int(cur.get('logOffset', 0)))
            converged_log = bool(CONVERGED.search(f.read()))
    except OSError:
        converged_log = False
    row = {'index': stage['index'], 'kind': stage['kind'], 'label': stage['label'], 'speedPercent': stage['speed'],
           'rpm': stage['rpm'], 'target': stage['target'], 'value': stage['value'],
           'iterations': int(round(float(time_name) - start)) if new else 0, 'startTime': cur['start'],
           'time': time_name if new else None, 'converged': bool(steady) or converged_log, 'steady': steady,
           'stopped': (d / 'stop').exists(), 'failed': rc != 0, 'seconds': round(time.time() - float(cur.get('startedAt', time.time())), 1)}
    try:
        mon = R.monitors(case, model, max_points=None)
        flows = {}
        for patch, g in (mon.get('flows') or {}).items():
            pts = [(t, v) for t, v in zip(g['time'], g['massFlow']) if t > start]
            if pts:
                flows[patch] = pts[-1][1]
        row['massFlow'] = flows
        if flows:
            inflow = -sum(v for v in flows.values() if v < 0)
            net = sum(flows.values())
            row['balance'] = {'in': inflow, 'out': sum(v for v in flows.values() if v > 0), 'net': net,
                              'percent': 100.0 * net / inflow if inflow > 0 else None}
    except Exception as e:                          # noqa: BLE001  (the record still gets its row)
        row['massFlowError'] = str(e)[:300]
    aero = None
    if new:
        # a propeller in open water (tools/post/propeller.py): J, thrust, torque, KT, 10KQ, eta0 of the point; only for
        # a case with propeller settings or a turning frame or region with a velocity inlet and monitored walls
        try:
            sys.path.insert(0, str(REPO / 'tools' / 'post'))
            import propeller as P
            if P.wants_record(case, model):
                row['propeller'] = P.stage_point(case, model, time_name, start)
                aero = True
        except Exception as e:                      # noqa: BLE001  (the record still gets its row)
            row['propellerError'] = str(e)[:300]
    if new and not aero:
        # a wing or body in a far field (tools/post/aero.py): lift, drag and its parts, moment, wall y+; nothing for
        # other cases (no far field or no monitored walls), so their rows stay as they were
        try:
            sys.path.insert(0, str(REPO / 'tools' / 'post'))
            import aero as A
            aero = A.is_external(model)
            if aero:
                row['aero'] = A.stage_point(case, model, time_name, start)
        except Exception as e:                      # noqa: BLE001  (the record still gets its row)
            row['aeroError'] = str(e)[:300]
    if new and not aero:
        perf, why = performance(case, time_name)
        if perf is not None:
            row['performance'] = perf
        else:
            row['performanceError'] = why
    return row


def drop_results(case, rows, now):
    """'Last point only': the saved results of the rows before, except the start (the first saved time of the run)
    and the latest; each such row gets kept: False. -> the time names deleted."""
    import shutil
    case = Path(case)
    gone = []
    for r in rows:
        t = r.get('time')
        if not t or t == now or r.get('kept') is False:
            continue
        for d in [case / t] + [p / t for p in case.glob('processor*') if p.is_dir()]:
            if d.is_dir() and TIME_DIR.match(d.name):
                shutil.rmtree(d, ignore_errors=True)
        r['kept'] = False
        gone.append(t)
    return gone


def end(case, bashrc, rc):
    """After a pass of the solver (run.py --stage-end): the stage recorded; when another follows (and the run was
    neither stopped nor failed), its files written. -> NEXT when the run script is to go round again, else 0."""
    import run as R
    case = Path(case)
    d = solver_dir(case)
    doc, cur = _read(d / PLAN), _read(d / CURRENT)
    if not doc or not cur:
        raise StageError('no staged run in %s (%s or %s missing)' % (case, PLAN, CURRENT))
    plan, model, i = doc['plan'], doc['model'], int(cur['index'])
    stage = plan[i]
    now = latest_time(case)
    ran = S.stage_model(model, stage, float(cur['start']))
    row = record_row(case, stage, cur, ran, rc, now)
    rec = _read(d / RECORD) or {'case': str(case), 'started': doc.get('started'), 'target': stage.get('target'), 'plan': plan, 'rows': []}
    if row.get('time') and row.get('aero') and (model.get('run') or {}).get('pointPictures'):
        # the pictures of the point before its fields can go (G36)
        try:
            sys.path.insert(0, str(REPO / 'tools' / 'post'))
            import aero as A
            what = (stage.get('target') or 'value').split('.')[-1]
            row['pictures'] = A.point_pictures(case, now, 'point%d_%s%s' % (stage['index'], what, '%g' % float(stage['value'])
                                                                           if stage.get('value') is not None else ''),
                                               alpha=(row['aero'] or {}).get('alpha'))
        except Exception as e:                      # noqa: BLE001  (the record still gets its row)
            row['pictures'] = {'error': str(e)[:300]}
    rec['rows'] = [r for r in rec.get('rows', []) if r.get('index') != row['index']] + [row]
    if rc == 0 and row.get('time') and S.sweep_keep(model) == 'last':
        # only the latest result stays (the numbers of the others are in their rows)
        gone = drop_results(case, rec['rows'][:-1], now)
        if gone:
            rec['deleted'] = sorted(set(rec.get('deleted', []) + gone), key=float)
    (d / 'steady').unlink(missing_ok=True)
    if rc != 0 or (d / 'stop').exists() or (d / 'abort').exists():
        rec['finished'] = time.time()
        rec['ended'] = 'failed' if rc != 0 else 'stopped'
        _write(d / RECORD, rec)
        return 0
    if i + 1 >= len(plan):
        rec['finished'] = time.time()
        rec['ended'] = 'done'
        _write(d / RECORD, rec)
        settled = sum(1 for r in rec['rows'] if r.get('converged'))
        (d / DONE).write_text('all %d stages run (%d converged); one row each in .solver/%s\n' % (len(plan), settled, RECORD))
        return 0
    _write(d / RECORD, rec)
    nxt = plan[i + 1]
    following = S.stage_model(model, nxt, float(now))
    restage(case, S.generate(case, ran), S.generate(case, following))
    if (d / 'stop').exists() or (d / 'abort').exists():
        # a Stop pressed while this stage was recorded: the next one is not started (its controlDict, written just
        # now, would have overwritten the stop - G42)
        rec['finished'] = time.time()
        rec['ended'] = 'stopped'
        _write(d / RECORD, rec)
        return 0
    (d / WATCH).write_text('rm -f .solver/steady\n' + R.steady_watch_command(case, bashrc, following) + '\n')
    _set_current(case, plan, i + 1, now)
    print('%s: %s done at %s; %s next' % (time.strftime('%H:%M:%S'), stage['label'], now, nxt['label']), flush=True)
    return NEXT


def record(case):
    """The record of the last staged run of a case (None without one)."""
    return _read(Path(case) / '.solver' / RECORD)


def current(case):
    """The stage running now as the last staged run left it (None without one)."""
    return _read(Path(case) / '.solver' / CURRENT)


def plan_copy(case, model):
    """The plan as a run started now would go through it (for the Run dialog)."""
    return copy.deepcopy(S.stage_plan(case, model))
