#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""A steady run in stages: a staged start and a sweep of one boundary value, run by the Solver tab's own runner.

    tests/solver/stages/run.py [--of 14] [--out DIR] [--cores 2] [--no-run]

A small duct (blockMesh, 40 x 8 x 4 cells, laminar water, the pressure-based steady solver) is set up with
  - the setup checks (no OpenFOAM run): run.stageList refuses bad stages; the plan (setup.stage_plan) carries a
    stage's value on when the next leaves it empty, and puts the sweep's points after the stages; stage_model sets the
    stage's end and value; a sweep without a target, or without values, is an error; keeping only the last results
    while sweeping is a warning; the Run control section shows the stages only for a steady run
  - a run (tools/solver/run.py start, on --cores cores): two stages of the inlet speed (1 and 2 cm/s, 15 iterations
    each), then a sweep of it over 3 and 4 cm/s, each point ending when steady (the force on the walls, window 30
    iterations, band 1 %; at most 3000). It must end FINISHED with "all 4 stages run", with one row per stage in
    .solver/stages.json (times 15 and 30, then each point settled on its own iterations), each with its value and a
    mass flow in proportion to the inlet speed (within 2 %), a result saved per stage, the inlet entry of each start
    time set to the stage's value, and the setup itself (solverSetup.json) unchanged. A performance key or a performanceError (no
    tools/post/turbo.py result for a duct) is in each row.
  - the same duct with a far field given by speed and angle as its inlet: the angle as the sweep's value (speed and
    angle offered only then), stage_model turning the velocity and the drag and lift directions, the saved results
    (automatic: the last only for an angle sweep), the study button, the warning for a run ending between two
    saves, the sweep's rotor speed; and a run of three angles (0, 5, 10 degrees, 10 iterations each): a row each with
    its angle, lift and drag (tools/post/aero.py), no turbomachinery numbers, the first two results deleted.
Exits 1 on a failure.
"""
import argparse
import json
import math
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / 'tools' / 'solver'))
ap = argparse.ArgumentParser()
ap.add_argument('--of', default='14')
ap.add_argument('--out', default=str(REPO / 'work' / 'solver_tests' / 'stages'))
ap.add_argument('--cores', type=int, default=2)
ap.add_argument('--no-run', action='store_true')
a = ap.parse_args()

import setup as S  # noqa: E402
import run as R  # noqa: E402

FAILED = []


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


def errors(case, m):
    return [q for q in S.problems(case, m) if q['level'] == 'error']


def setup_checks(case):
    print('setup')
    m = S.load(case)
    for path, value in (('physics.fluid', 'water'), ('physics.turbulence', 'laminar'), ('boundaries.inlet.role', 'velocityInlet'),
                        ('boundaries.inlet.speed', 0.01), ('boundaries.outlet.role', 'pressureOutlet'), ('boundaries.walls.role', 'wall'),
                        ('run.cores', a.cores), ('run.steadyStop', True), ('numerics.residualTarget', 1e-14),
                        ('monitors.forcePatches', ['walls']), ('run.steadyWindow', 30), ('run.steadyBand', 1.0)):
        m = S.set_value(case, m, path, value)
    for bad in ('x', [{'speed': 'fast'}], [{'iterations': 0}], [{'value': 'high'}], [{'rpm': 3}]):
        try:
            S.set_value(case, m, 'run.stageList', bad)
            check(False, 'run.stageList refuses %r' % (bad,))
        except S.SetupError:
            check(True, 'run.stageList refuses %r' % (bad,))
    m = S.set_value(case, m, 'run.stageList', [{'value': 0.01, 'iterations': 15}, {'value': 0.02, 'iterations': 15}, {'value': '', 'iterations': 5}])
    check(m['run']['staged'] is True and len(S.stage_items(m)) == 3, 'run.stageList sets the stages and switches the staged start on')
    m = S.set_value(case, m, 'run.sweep', True)
    check(any(q['where'] == 'run.stageTarget' for q in errors(case, m)), 'a sweep without a boundary value is an error')
    m = S.set_value(case, m, 'run.stageTarget', 'inlet.speed')
    check(any(q['where'] == 'run.sweepValues' for q in errors(case, m)), 'a sweep without values is an error')
    m = S.set_value(case, m, 'run.sweepValues', [0.03, 0.04])
    m = S.set_value(case, m, 'run.sweepIterations', 15)
    m = S.set_value(case, m, 'run.sweepSteady', False)
    plan = S.stage_plan(case, m)
    check([(s['kind'], s['value'], s['iterations']) for s in plan] == [('stage', 0.01, 15), ('stage', 0.02, 15), ('stage', 0.02, 5),
                                                                      ('point', 0.03, 15), ('point', 0.04, 15)] and plan[0]['rpm'] is None,
          'the plan: an empty value keeps the one before, the points follow the stages, no rpm without rotation (%s)'
          % [(s['kind'], s['value'], s['iterations']) for s in plan])
    sm = S.stage_model(m, plan[3], 35)
    check(sm['run']['iterations'] == 50 and sm['run']['writeEvery'] == 50 and sm['boundaries']['inlet']['speed'] == 0.03
          and m['boundaries']['inlet']['speed'] == 0.01 and not sm['run']['staged'], 'stage_model: the stage\'s end, save and value on a copy')
    k = S.set_value(case, m, 'run.keepLast', 2)
    check(any(q['where'] == 'run.keepLast' and q['level'] == 'warning' for q in S.problems(case, k)), 'keeping only the last results while sweeping is a warning')
    form = S.form(case, m)
    runf = [f for s in form['sections'] if s['id'] == 'run' for f in s['fields']]
    check(any(f.get('path') == 'run.stages.s3.value' for f in runf) and any(f.get('action') == 'stage-add' for f in runf)
          and any(f.get('action') == 'stage-remove:s1' for f in runf), 'the Run control section lists the stages with add and remove')
    m = S.stage_edit(case, m, 'remove', 's3')
    check([k_ for k_, _ in S.stage_items(m)] == ['s1', 's2'], 'stage_edit removes a stage')
    m2 = S.stage_edit(case, m, 'add')
    check([k_ for k_, _ in S.stage_items(m2)] == ['s1', 's2', 's3'] and m2['run']['stages']['s3']['iterations'] == 15, 'stage_edit adds one like the last')
    t = S.set_value(case, m, 'physics.time', 'transient')
    tform = S.form(case, t)
    check(not any((f.get('path') or '').startswith('run.stage') for s in tform['sections'] for f in s['fields']) and S.stage_plan(case, t) == [],
          'a transient run has no stages')
    check(not errors(case, m), 'the staged setup has no errors %s' % [q['message'] for q in errors(case, m)])
    # the run: the points end when steady (window 30 iterations), at most 3000 iterations each
    m = S.set_value(case, m, 'run.sweepSteady', True)
    m = S.set_value(case, m, 'run.sweepIterations', 3000)
    return m


def run_checks(case, m, bashrc):
    print('run on %d core(s)' % a.cores)
    S.save(case, m)
    saved = (case / 'system' / 'solverSetup.json').read_text()
    S.write(case, m)
    t0 = time.time()
    R.start(case, m, bashrc, fresh=True)
    while R.running(case) and time.time() - t0 < 300:
        time.sleep(1)
    st = R.status(case)
    rec = json.loads((case / '.solver' / 'stages.json').read_text())
    rows = rec['rows']
    print('    %s (%.0f s)' % (st['text'], time.time() - t0))
    check(st['state'] == 'FINISHED' and 'all 4 stages run' in st['text'], 'the run goes through all stages and ends FINISHED (%s)' % st['text'])
    times = [r['time'] for r in rows]
    check(len(rows) == 4 and times[:2] == ['15', '30'] and [r['iterations'] for r in rows][:2] == [15, 15]
          and [r['value'] for r in rows] == [0.01, 0.02, 0.03, 0.04] and not rows[0]['converged'],
          'one row per stage: times, iterations and values (%s)' % [(r['time'], r['iterations'], r['value'], r['converged']) for r in rows])
    check(len(rows) == 4 and all(r['converged'] and 60 <= r['iterations'] < 3000 and r['steady'] for r in rows[2:])
          and abs(float(times[3]) - float(times[2]) - rows[3]['iterations']) < 1.5,
          'the sweep points end when steady, each judged on its own iterations (%s)' % [(r['time'], r['iterations'], (r['steady'] or '')[:40]) for r in rows[2:]])
    flows = [-r['massFlow'].get('inlet', 0.0) for r in rows]
    check(all(abs(f / flows[0] - v / 0.01) < 0.02 * v / 0.01 for f, v in zip(flows, [0.01, 0.02, 0.03, 0.04])) and flows[0] > 0,
          'the mass flow in each row follows the stage\'s inlet speed (%s)' % flows)
    check(all('performance' in r or 'performanceError' in r for r in rows), 'each row has its performance or why not')
    check(all(t and (case / t).is_dir() for t in times), 'the result of each stage is kept')
    for t, v in zip(times[:3], (0.02, 0.03, 0.04)):
        text = (case / t / 'U').read_bytes()
        mm = re.search(rb'\n    inlet\s*\{[^}]*\}', text)
        check(mm is not None and re.search(rb'[\s(-]%s[\s;)]' % re.escape(('%g' % v).encode()), mm.group(0)) is not None,
              'the start of the stage after %s has its inlet set to %g (%s)' % (t, v, mm.group(0).split() if mm else None))
    check((case / 'system' / 'solverSetup.json').read_text() == saved, 'the setup itself is unchanged by the stages')


def angle_checks(case):
    """A far field given by speed and angle as the duct's inlet: the angle of attack as the sweep's value (a polar on
    one mesh), its velocity and the drag and lift directions turned with each point, only the last result kept."""
    print('angle sweep: setup')
    m = S.load(case)
    for path, value in (('physics.fluid', 'water'), ('physics.turbulence', 'laminar'), ('boundaries.inlet.role', 'farField'),
                        ('boundaries.outlet.role', 'pressureOutlet'), ('boundaries.walls.role', 'wall'), ('run.cores', a.cores),
                        ('monitors.forcePatches', ['walls']), ('monitors.referenceArea', 0.002), ('numerics.residualTarget', 1e-14)):
        m = S.set_value(case, m, path, value)
    ctx = S.Ctx(case, m)
    targets = [t[0] for t in S.stage_targets(ctx)]
    check('inlet.alpha' not in targets and 'inlet.speed' not in targets, 'a far field given as a vector offers neither speed nor angle to the stages (%s)' % targets)
    for path, value in (('boundaries.inlet.given', 'angle'), ('boundaries.inlet.speed', 0.01), ('boundaries.inlet.alpha', 0.0)):
        m = S.set_value(case, m, path, value)
    targets = [t[0] for t in S.stage_targets(S.Ctx(case, m))]
    check('inlet.alpha' in targets and 'inlet.speed' in targets, 'given by speed and angle, both are stage values (%s)' % targets)
    for path, value in (('run.sweep', True), ('run.stageTarget', 'inlet.alpha'), ('run.sweepValues', '0 5 10'),
                        ('run.sweepIterations', 10), ('run.sweepSteady', False)):
        m = S.set_value(case, m, path, value)
    plan = S.stage_plan(case, m)
    sm = S.stage_model(m, plan[1], 10)
    u, dd, ld = sm['boundaries']['inlet']['velocity'], sm['monitors']['dragDirection'], sm['monitors']['liftDirection']
    c5, s5 = math.cos(math.radians(5)), math.sin(math.radians(5))
    check(abs(u[0] - 0.01 * c5) < 1e-12 and abs(u[1] - 0.01 * s5) < 1e-12 and abs(dd[1] - s5) < 1e-12 and abs(ld[0] + s5) < 1e-12
          and m['boundaries']['inlet']['velocity'][1] == 0.0, 'stage_model turns the velocity and the drag and lift directions with the angle (%s %s %s)' % (u, dd, ld))
    check(S.sweep_keep(m) == 'last' and S.sweep_keep(dict(m, run=dict(m['run'], sweepKeep='all'))) == 'all'
          and S.sweep_keep(dict(m, run=dict(m['run'], stageTarget='outlet.p'))) == 'all',
          'an angle sweep keeps the last result only by default, a sweep of another value all')
    runf = [f for s in S.form(case, m)['sections'] if s['id'] == 'run' for f in s['fields']]
    keep = next((f for f in runf if f.get('path') == 'run.sweepKeep'), None)
    check(keep is not None and 'last point only' in keep['options'][0][1] and any(f.get('action') == 'study' for f in runf),
          'Run control: the saved results of the sweep (automatic: last point only) and the study with the geometry turned')
    w = S.set_value(case, S.set_value(case, S.set_value(case, m, 'run.sweep', False), 'run.iterations', 40), 'run.writeEvery', 100)
    check(any(q['where'] == 'run.writeEvery' for q in S.problems(case, w)), 'a run ending between two saves is a warning')
    w = S.set_value(case, w, 'run.writeEvery', 20)
    check(not any(q['where'] == 'run.writeEvery' for q in S.problems(case, w)), 'no warning when the end is a save')
    rot = {'physics': {'rotation': True}, 'run': {'staged': True, 'stages': {'s1': {'speed': 50}, 's2': {'speed': 80}}}}
    check(S.sweep_speed(rot) == 80.0 and S.sweep_speed({'physics': {'rotation': False}, 'run': rot['run']}) == 100.0,
          'the sweep runs at the speed of the last stage (100 % without rotation)')
    check(not errors(case, m), 'the angle sweep has no errors %s' % [q['message'] for q in errors(case, m)])
    return m


def angle_run(case, m, bashrc):
    print('angle sweep: run on %d core(s)' % a.cores)
    S.save(case, m)
    S.write(case, m)
    t0 = time.time()
    R.start(case, m, bashrc, fresh=True)
    while R.running(case) and time.time() - t0 < 300:
        time.sleep(1)
    st = R.status(case)
    rec = json.loads((case / '.solver' / 'stages.json').read_text())
    rows = rec['rows']
    print('    %s (%.0f s)' % (st['text'], time.time() - t0))
    check(st['state'] == 'FINISHED' and len(rows) == 3, 'the three angles run (%s)' % st['text'])
    check(all(isinstance(r.get('aero'), dict) and r['aero'].get('Cl') is not None and r['aero'].get('alpha') == v for r, v in zip(rows, (0, 5, 10))),
          'each row has its angle, lift and drag (%s)' % [(r.get('aero') or {}).get('alpha') or r.get('aeroError') for r in rows])
    check(all('performance' not in r for r in rows), 'no turbomachinery numbers for a far-field case')
    times = [r['time'] for r in rows]
    check(rec.get('deleted') == times[:2] and not any((case / t).exists() for t in times[:2]) and (case / times[2]).is_dir()
          and [r.get('kept') for r in rows[:2]] == [False, False], 'only the last angle\'s result is kept (%s, deleted %s)' % (times, rec.get('deleted')))


bashrc = '/opt/openfoam%s/etc/bashrc' % a.of
case = Path(a.out) / 'duct'
shutil.rmtree(case, ignore_errors=True)
duct(case, bashrc)
model = setup_checks(case)
if not a.no_run:
    try:
        run_checks(case, model, bashrc)
    except Exception as e:  # noqa: BLE001
        check(False, 'the staged run went through (%s)' % str(e)[:300])
case2 = Path(a.out) / 'duct_angle'
shutil.rmtree(case2, ignore_errors=True)
duct(case2, bashrc)
model2 = angle_checks(case2)
if not a.no_run:
    try:
        angle_run(case2, model2, bashrc)
    except Exception as e:  # noqa: BLE001
        check(False, 'the angle sweep went through (%s)' % str(e)[:300])
print('%d checks failed' % len(FAILED) if FAILED else 'all checks passed')
sys.exit(1 if FAILED else 0)
