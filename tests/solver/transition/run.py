#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Transition models: what they are and what the setup makes of them, with the real solver.

    tests/solver/transition/run.py [plate] [frame] [switch] [copy]     (all without an argument; about a minute)

plate   ERCOFTAC T3A (OpenFOAM's tutorial), first cell at y+ 3 and layers growing by 1.24: with nothing switched on the
        add-on gives OpenFOAM's own answer; the held free stream keeps its k; the walls the setup writes for "All y+"
        leave the laminar part standing.
frame   the same plate seen from a frame that moves with it through still fluid: the add-on gives the same friction,
        OpenFOAM's model (which takes the absolute speed, here 0) turns turbulent early.
switch  a run with k-omega SST goes on with each transition model and back: velocity, pressure and flux of the saved time
        stay as they are, the turbulence fields fit the new model, the solver goes on.
copy    the GUI's copy of a case with its latest result goes on from it, the source stays as it is.

Needs OpenFOAM ($OPENFOAM_BASHRC, else /opt/openfoam14), the add-ons built (tools/solver/openfoam/build.sh) and, for switch and
copy, a meshed case ($SOLVER_TEST_MESH, see tests/solver/run_matrix.py)."""
import glob
import hashlib
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(REPO / 'tools' / 'solver'), str(REPO / 'gui')]
RC = os.environ.setdefault('OPENFOAM_BASHRC', '/opt/openfoam14/etc/bashrc')
V = os.environ['MESHER_OPENFOAM_VERSION'] = re.search(r'openfoam[-_]?(\d+)', RC).group(1)
import setup as S  # noqa: E402
import run as R  # noqa: E402

T3A = Path('/opt/openfoam%s/tutorials/incompressibleFluid/T3A' % V)
SRC = Path(os.environ.get('SOLVER_TEST_MESH', str(REPO / 'work' / 'regression' / 'runs' / 'singleOrifice')))
BAD = []


def check(what, ok, seen=''):
    print('%-4s %s%s' % ('ok' if ok else 'FAIL', what, '' if seen == '' else ': %s' % seen), flush=True)
    if not ok:
        BAD.append(what)


def foam(case, cmd):
    return subprocess.run(['bash', '-c', 'source %s >/dev/null 2>&1; cd "%s" && %s' % (RC, case, cmd)], capture_output=True, text=True)


# ---------------------------------------------------------------- the plate --
def plate(d, model=None, extra='', frame=False, walls=False, yplus=3.2, growth=1.24):
    """OpenFOAM's T3A with the first cell at y+ and layers of this growth; -> [(x from the edge, friction x 1000)], stream k."""
    shutil.copytree(T3A, d)

    def sub(name, a, b, flags=0):
        text, n = re.subn(a, b, (d / name).read_text(), flags=flags)
        assert n, (name, a)
        (d / name).write_text(text)

    h = 2 * yplus * 1.5e-5 / 0.27
    n = max(3, round(math.log(1 + 0.02 * (growth - 1) / h) / math.log(growth)))
    G = growth ** (n - 1)
    sub('system/blockMeshDict', r'\(40 20 1\) simpleGrading \(0\.022 1 1\)', '(%d 20 1) simpleGrading (%.7g 1 1)' % (n, 1 / G))
    sub('system/blockMeshDict', r'\((80|160|60) 40 1\) simpleGrading \(([\d.]+) 45\.455 1\)',
        lambda m: '(%s %d 1) simpleGrading (%s %.7g 1)' % (m.group(1), n, m.group(2), G))
    wall = lambda f, e: sub('0/' + f, r'(plate\s*\{)[^}]*\}', r'\1 %s }' % e)
    if walls:                       # as the setup writes "All y+" with a transition model
        wall('nut', 'type nutUSpaldingWallFunction; value uniform 0;')
        wall('k', 'type kqRWallFunction; value uniform 0.047633;')
    if model:
        sub('constant/momentumTransport', r'model\s+kOmegaSSTLM;', 'model %s; %s' % (model, extra))
        (d / 'system/controlDict').open('a').write('\nlibs ("%s");\n' % (S.addon_dir() / 'libtransitionModels.so'))
    if frame:
        far = 1e5                   # an axis so far away that the frame's motion is a translation at 5.4 m/s
        (d / 'constant/MRFProperties').write_text('FoamFile { format ascii; class dictionary; object MRFProperties; }\n'
                                                  'f { cellZone all; origin (0 %g 0); axis (0 0 1); omega %.12g; }\n' % (far, -5.4 / far))
        sub('0/U', r'uniform \(5\.4 0 0\)', 'uniform (0 0 0)')
        wall('U', 'type MRFnoSlip;')
        for p in ('above', 'top'):
            sub('0/U', r'(\b%s\s*\{)[^}]*\}' % p, r'\1 type MRFslip; }')
    r = foam(d, 'blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1; foamPostProcess -func writeCellCentres '
                '-latestTime > /dev/null 2>&1; tail -n 1 log.foamRun')
    f = sorted(glob.glob(str(d / 'postProcessing/wallShearStressGraph/*/*')), key=lambda q: float(q.split('/')[-2]))
    if not f:
        return None, None
    rows = [[float(v) for v in line.split()] for line in open(f[-1]) if line.strip() and line[0] not in '#x']
    t = f[-1].split('/')[-2]
    import study
    cells = S.mesh_cells(d)
    C, k = study.internal_field(d / t / 'C', cells), study.internal_field(d / t / 'k', cells)
    far_down = (abs(C[:, 0] - 2.9) < 0.05) & (C[:, 1] > 0.5)
    return [(q[0] - 0.04, -1e3 * q[1] / (0.5 * 5.4 ** 2)) for q in rows], float(k[far_down].mean())


def onset(c):
    return min((q for q in c if 0.1 < q[0] < 2.5), key=lambda q: q[1])[0]


def plates(root, which):
    jobs = {'stock': {}}
    if 'plate' in which:
        jobs.update(own=dict(model='transitionSST'), walls=dict(model='transitionSST', walls=True),
                    held=dict(model='transitionSST', extra='kFreeStream 0.047633; omegaFreeStream 264.63;'))
    if 'frame' in which:
        jobs.update(frame=dict(model='transitionSST', frame=True), stock_frame=dict(frame=True))
    with ThreadPoolExecutor(6) as ex:
        res = dict(zip(jobs, ex.map(lambda q: plate(root / q[0], **q[1]), jobs.items())))
    for name, (c, _) in res.items():
        check('plate %s ran' % name, bool(c))
    if BAD:
        return
    diff = lambda a, b: max(abs(p[1] - q[1]) / q[1] for p, q in zip(res[a][0], res[b][0]) if 0.05 < p[0] < 2.5)
    if 'plate' in which:
        check('nothing switched on: the same friction as kOmegaSSTLM', diff('own', 'stock') < 1e-6, '%.2g' % diff('own', 'stock'))
        check('the setup\'s walls for "All y+" keep the laminar part', 0.25 < onset(res['walls'][0]) < 0.45, 'transition from %.2f m' % onset(res['walls'][0]))
        check('held: k of the stream 2.9 m down as at the inlet', abs(res['held'][1] / 0.047633 - 1) < 0.01, '%.4g (left alone %.4g)' % (res['held'][1], res['own'][1]))
    if 'frame' in which:
        check('seen from the moving frame: the same friction', diff('frame', 'stock') < 0.01, '%.2g' % diff('frame', 'stock'))
        # (made anew at every iteration, they filled 50 GB in 190 iterations on 14 million cells, 2026-12-26)
        made = max(f.read_text(errors='replace').count('MRF zone list') for f in (root / 'frame').glob('log*'))
        check('the rotating zones are made once, not at every iteration', 0 < made <= 3, made)
        a, b = onset(res['stock_frame'][0]), onset(res['frame'][0])
        check('(OpenFOAM\'s model there: early)', a < b - 0.05, '%.2f m against %.2f m' % (a, b))


# --------------------------------------------------- going on with another --
def digest(case, t):
    return {f: hashlib.md5((case / t / f).read_bytes()).hexdigest() for f in ('U', 'p', 'phi')}


def base(root, name):
    d = root / name
    (d / 'constant').mkdir(parents=True)
    shutil.copytree(SRC / 'constant/polyMesh', d / 'constant/polyMesh')
    m = S.load(d)
    for p, v in (('boundaries.inlet.role', 'velocityInlet'), ('boundaries.outlet.role', 'pressureOutlet'), ('boundaries.inlet.speed', 2.0),
                 ('boundaries.orificeRegion.wallTreatment', 'blended'), ('boundaries.fixedWalls.wallTreatment', 'blended'),
                 ('run.iterations', 4), ('run.writeEvery', 4), ('run.cores', 2)):
        m = S.set_value(d, m, p, v)
    return d, m


def go(d, m, until):
    m = S.set_value(d, m, 'run.iterations', until)
    S.write(d, m)
    R.start(d, m, RC)
    for _ in range(600):
        time.sleep(0.2)
        if not R.running(d):
            break
    time.sleep(0.3)
    return m, (d / '.solver/STATUS').read_text().strip(), S.saved_times(d)


def wall_entry(d, t, f):
    raw = (d / t / f).read_bytes()
    import fields as F
    return next(raw[a:z].decode(errors='replace') for a, z, n in F.patch_entry_spans(raw) if n == b'fixedWalls')


def switch(root):
    sys.path.insert(0, str(REPO / 'tools' / 'post'))
    import study
    d, m = base(root, 'switch')
    m, st, times = go(d, m, 4)
    check('k-omega SST runs', times == ['4'], st)
    steps = [('kOmegaSSTLM', 8), ('kkLOmega', 12), ('kOmegaSSTLM', 16), ('kOmegaSST', 20), ('realizableKE', None)]
    for model, until in steps:
        t = times[-1]
        m = S.set_value(d, m, 'physics.turbulence', model)
        if until is None:
            # (a model with no field to take over from: the starting value)
            S.write(d, m)
            got = S.switch_turbulence(d, m, 'kOmegaSST')
            check('to %s: epsilon from the starting value' % model, 'starting value' in got.get('epsilon', ''), got)
            continue
        before = digest(d, t)
        cells = int(re.search(rb'List<scalar>\s*(\d+)', (d / t / 'omega').read_bytes()).group(1))
        w0 = study.internal_field(d / t / 'omega', cells)
        S.write(d, m)
        got = R.switch_turbulence(d, m, RC)
        w1 = study.internal_field(d / t / 'omega', cells)
        check('to %s: velocity, pressure and flux untouched' % model, digest(d, t) == before)
        ratio = float((w1 / w0).mean())
        want = {True: 0.09, False: 1.0}[model == 'kkLOmega'] if 'kt' not in got.get('k', '') else 1 / 0.09
        check('to %s: omega times %.4g' % (model, want), abs(ratio / want - 1) < 1e-6, got)
        check('to %s: omega at the wall as set up' % model, ('blended' in wall_entry(d, t, 'omega')) == (model == 'kOmegaSST'))
        m, st, times = go(d, m, until)
        check('to %s: goes on to %d' % (model, until), times[-1] == str(until) and not st.startswith('FAILED'), '%s %s' % (st, times))
        check('to %s: the solver used it' % model, re.findall(r'Selecting RAS turbulence model (\w+)', (d / R.LOG).read_text())[-1:]
              == [{'kOmegaSSTLM': 'transitionSST', 'kkLOmega': 'transitionKKL'}.get(model, model)])
        check('to %s: nothing to change a second time' % model, R.switch_turbulence(d, m, RC) == {})


def copy(root):
    import solve
    d, m = base(root, 'source')
    m, st, times = go(d, m, 4)
    before = {str(p.relative_to(d)): p.stat().st_mtime_ns for p in d.rglob('*') if p.is_file()}
    r = solve.copy_case(d, {'name': 'taken', 'withResult': True})
    out = Path(r['case'])
    check('the copy has the latest result and its history', r['result'] == '4' and digest(out, '4') == digest(d, '4') and (out / R.LOG).is_file(), r)
    mc = S.set_value(out, S.load(out), 'physics.turbulence', 'kOmegaSSTLM')
    mc, st, times = go(out, mc, 8)
    check('the copy goes on with another model', times == ['4', '8'], st)
    check('the source is as it was', before == {str(p.relative_to(d)): p.stat().st_mtime_ns for p in d.rglob('*') if p.is_file()})
    try:
        solve.copy_case(d, {'name': 'taken', 'withResult': True})
        check('a name that exists is refused', False)
    except solve.SolveError:
        check('a name that exists is refused', True)


if __name__ == '__main__':
    which = set(sys.argv[1:]) or {'plate', 'frame', 'switch', 'copy'}
    root = Path(tempfile.mkdtemp(prefix='transition_'))
    try:
        if which & {'plate', 'frame'}:
            plates(root, which)
        if 'switch' in which:
            switch(root)
        if 'copy' in which:
            copy(root)
    finally:
        if BAD and os.environ.get('KEEP'):
            print('kept', root)
        else:
            shutil.rmtree(root, ignore_errors=True)
    print('transition models: %s' % ('FAILED: ' + '; '.join(BAD) if BAD else 'all passed'))
    sys.exit(1 if BAD else 0)
