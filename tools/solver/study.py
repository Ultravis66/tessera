#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""An angle-of-attack study with the geometry turned: for each angle the case's surface is turned nose-up about the
axis of the angle's plane through the moment point, meshed with the case's own mesher settings, solved with the
case's own solver setup with the stream along x (the far field at 0 degrees: drag along x, lift across), and its
numbers recorded.

A mesh that fails checkMesh is not solved (the row says so). Each angle starts from the result of the last angle
that settled, mapped onto its own mesh (each cell from the nearest cell), as a sweep goes on from the point before; the first angle (or
every angle, with start 'potential') from potential flow. Started from potential flow, the NACA 0012 at 8 to 15
degrees never settled, on the turned meshes and on the unturned one alike (2026-12-10). A run settles when its
steady stop ends it (or the solver's own convergence) with finite coefficients and a positive friction drag; the
newest settled result is kept (with its mesh), the others are deleted once recorded (or all are kept, if asked): a
run that diverged or ended at its iteration cap is recorded but not kept. Each row has the convergence evidence
(how far Cl, Cd and Cm moved over the last 500 iterations) and, unless switched off, pictures of Cp and y+ along
the chord (pictures/study_a<angle>_cp_yplus.png/.csv in the case).

This is the second of the two ways to a polar. The first, a sweep of the far field's angle on one mesh (Run control,
"Sweep a boundary value", tools/solver/stages.py), is quicker; this one keeps the mesh aligned with the stream (a
wake refinement along x stays in the wake) at the price of a mesh per angle.

The whole surface is turned, the far field with it: it must be round about the axis (a disk or a sphere centred on
the axis), so that it stays where it was. Refinement boxes of the mesher settings stay where they are.

Files: <case>/study/a<angle>/ the case of each angle (system/meshDict and the turned surface, the setup, the logs;
its mesh and results deleted unless kept); <case>/.solver/study.json the record {case, started, finished, ended,
angles, plan, rows, kept}, one row per angle: index, kind 'study', label, alpha, folder, cells, meshStatus,
meshSeconds, meshFailed, start (what the run started from), seconds, time, state, converged, settled, failed,
stopped, kept, lastChange {iterations, Cl, Cd, Cm}, pictures and aero (tools/post/aero.py point: Cl, Cd, CdPressure,
CdFriction, Cm, y+);
<case>/.solver/study_state.json the angle running; <case>/.solver/study_stop asks the study to stop after the
running angle (its run is stopped and saved).

    study.py check CASE --angles 0 4 8
    study.py start CASE --angles 0 4 8 [--threads 8] [--keep last|all] [--build DIR] [--cores N]
                   [--start previous|potential] [--no-pictures]
    study.py run CASE          (what start launches in the background)
    study.py status CASE
    study.py stop CASE
"""
import argparse
import copy
import json
import math
import os
import re
import shlex
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
for d in (HERE, REPO / 'tools' / 'post', REPO / 'tools' / 'preprocess', REPO / 'tools' / 'summary'):
    if str(d) not in sys.path:
        sys.path.insert(0, str(d))
import setup as S  # noqa: E402
from mesh_verdict import launch_warning  # noqa: E402

RECORD, STATE, STOP, PLAN, LOG = 'study.json', 'study_state.json', 'study_stop', 'study_plan.json', 'study.out'
FOLDER = 'study'
LAST_WINDOW = 500                   # iterations: the convergence evidence of each angle (last_change)


class StudyError(Exception):
    pass


def _read(path, default=None):
    try:
        return json.loads(Path(path).read_text())
    except (OSError, ValueError):
        return default


def _write(path, data):
    tmp = Path(str(path) + '.tmp')
    tmp.write_text(json.dumps(data, indent=1, default=float) + '\n')
    tmp.replace(path)


def angle_name(a):
    """The folder of an angle: a4, a-2, a10.5."""
    return 'a' + ('%.6g' % float(a))


def parse_angles(value):
    if isinstance(value, (list, tuple)):
        words = value
    else:
        words = [w for w in re.split(r'[\s,;]+', str(value or '').strip()) if w]
    try:
        out = [float(w) for w in words]
    except (TypeError, ValueError):
        raise StudyError('the angles must be numbers, separated by spaces or commas')
    if not out or not all(math.isfinite(a) and -90 < a < 90 for a in out):
        raise StudyError('enter the angles of attack in degrees (between -90 and 90), in the order they are run')
    if len(set(out)) != len(out):
        raise StudyError('an angle is entered twice')
    return out


def axis_of(model):
    """The axis an angle turns the section about, nose-up positive: -z for the x-y plane, +y for the x-z plane."""
    import aero
    return np.array([0.0, 1.0, 0.0]) if aero.plane_of(model) == 'xz' else np.array([0.0, 0.0, -1.0])


def check(case, angles=None):
    """What the study needs, or a StudyError saying what is missing. -> {'surface', 'pivot', 'axis', 'farField',
    'walls', 'radiusSpread'}."""
    import aero
    import remesh as RM
    case = Path(case)
    if not S.is_saved(case):
        raise StudyError('the case has no solver setup yet: set it up in the Simulation tab first (it is used for every angle)')
    model = S.load(case)
    ff, b = aero.far_field(model)
    if not ff:
        raise StudyError('the setup has no far field: the study rotates a body inside a far field')
    walls = list((model.get('monitors') or {}).get('forcePatches') or [])
    if not walls:
        raise StudyError('select the walls under Monitors, "Force and moment on": the study records their lift and drag')
    if model['physics'].get('time') not in ('steady', 'pseudo'):
        raise StudyError('the study is for steady runs')
    try:
        path, g = RM.surface_of(case)
    except RM.RemeshError as e:
        raise StudyError(str(e))
    pivot = np.array([float(x) for x in model['monitors'].get('forceOrigin', [0, 0, 0])])
    axis = axis_of(model)
    names = [q['name'] for q in g.patches]
    if ff not in names:
        raise StudyError('the far field %s is not a patch of the surface %s' % (ff, path.name))
    P, T, R = np.array(g.P, float), np.array(g.T, int), np.array(g.R, int)
    pts = P[np.unique(T[R == names.index(ff)])]
    rel = pts - pivot
    radial = rel - np.outer(rel @ axis, axis)
    r = np.linalg.norm(radial, axis=1)
    spread = float((r.max() - r.min()) / max(r.max(), 1e-30))
    # a disk: its rim is round about the axis (its side faces lie across it); a sphere: every point at one distance
    rim = r > r.max() * (1 - 1e-3)
    sphere = float(np.ptp(np.linalg.norm(rel, axis=1)) / max(np.linalg.norm(rel, axis=1).max(), 1e-30))
    ok = sphere < 2e-3 or (rim.mean() > 0.2 and float(np.ptp(r[rim]) / r.max()) < 2e-3)
    if not ok:
        raise StudyError('the far field %s is not circular about the axis through the moment point (%s), so it would not stay '
                         'in place when rotated with the body. Centre a disk or a sphere on that point, or set the moment point to its centre'
                         % (ff, ', '.join('%g' % x for x in pivot)))
    missing = [w for w in walls if w not in names]
    if missing:
        raise StudyError('the walls %s are not patches of the surface' % ', '.join(missing))
    if angles is not None:
        parse_angles(angles)
    return {'surface': str(path.relative_to(case)), 'pivot': pivot.tolist(), 'axis': axis.tolist(), 'farField': ff,
            'walls': walls, 'radiusSpread': spread, 'given': b.get('given', 'vector')}


def angle_model(model, ff):
    """The setup of each angle: the stream along x (the far field by speed and angle, at 0 degrees; drag and lift
    follow it), one ordinary run (no stages, no sweep)."""
    m = copy.deepcopy(model)
    b = m['boundaries'][ff]
    if b.get('given') != 'angle':
        v = [float(x) for x in b.get('velocity', [1, 0, 0])]
        b.update(given='angle', speed=math.sqrt(sum(x * x for x in v)), alphaPlane=b.get('alphaPlane', 'xy'))
    b.update(alpha=0.0, forcesFollow='yes')
    S.freestream_from_angle(m, ff)
    # (saved once, at the end or when steady: OpenFOAM saves only at the save interval)
    m['run'].update(staged=False, sweep=False, writeEvery=int(m['run']['iterations']))
    return m


def turn(alpha, info):
    """The turn of the study by alpha degrees (about its axis through its pivot) as a function of an (n, 3) array."""
    import remesh as RM
    pivot, axis = np.array(info['pivot']), np.array(info['axis'])
    rot = RM.rotation(axis, math.radians(alpha))
    return lambda x: pivot + (np.asarray(x) - pivot) @ rot.T


def turned_surface(case, alpha, info):
    import remesh as RM
    path, g = RM.surface_of(case)
    pivot, axis = np.array(info['pivot']), np.array(info['axis'])
    rot = RM.rotation(axis, math.radians(alpha))
    names = [q['name'] for q in g.patches]
    return RM.moved_surface(g, names, to=lambda x: pivot + (np.asarray(x) - pivot) @ rot.T)


def layer_audit(work):
    """How many wall columns got far fewer layers than asked, from the mesher's last layer placement audit
    (log.cartesianMesh): {'columns', 'under10', 'single'} or None. The layer report's medians hide them: on the NACA
    0012 turned 10 and 12 degrees the planner left two nose columns whole (their split put faces on the wrong side of
    their cell) and its layer-count plan, two layers more per ring of faces, left 130 columns round them with 13 or
    fewer layers, across the span (2026-12-10)."""
    f = Path(work) / 'log.cartesianMesh'
    if not f.exists():
        return None
    lines = [l for l in f.read_text(errors='replace').splitlines() if 'PLACEMENT AUDIT' in l]
    if not lines:
        return None
    v = {k: int(n) for k, n in re.findall(r'\b(layers1|layers2to3|layers4to6|layers7to9|layers10to13|layers14|layersGt14)=(\d+)', lines[-1])}
    if 'layers1' not in v:
        return None
    return {'columns': sum(v.values()), 'under10': v['layers1'] + v.get('layers2to3', 0) + v.get('layers4to6', 0) + v.get('layers7to9', 0),
            'single': v['layers1']}


def _cells(work, status=''):
    m = re.search(r'cells=(\d+)', status or '')
    if m:
        return int(m.group(1))
    f = Path(work) / 'constant' / 'polyMesh' / 'owner'
    head = f.read_bytes()[:2000].decode('latin-1') if f.exists() else ''
    m = re.search(r'nCells:\s*(\d+)', head)
    return int(m.group(1)) if m else None


def _say(case, text):
    with open(Path(case) / '.solver' / LOG, 'a') as f:
        f.write('%s %s\n' % (time.strftime('%H:%M:%S'), text))


def clean(work, keep_setup=True):
    """The heavy parts of an angle's case: mesh, results, split folders (the setup, the surface and the logs stay)."""
    work = Path(work)
    for d in list(work.iterdir()) if work.is_dir() else []:
        if d.is_dir() and (re.fullmatch(r'\d+(\.\d+)?([eE][+-]?\d+)?', d.name) or d.name.startswith('processor')):
            if d.name != '0' or not keep_setup:
                shutil.rmtree(d, ignore_errors=True)
    shutil.rmtree(work / 'constant' / 'polyMesh', ignore_errors=True)
    for f in work.glob('0/*'):
        if f.is_file() and f.stat().st_size > 200_000:
            f.unlink()                          # (a potential-flow start writes whole fields into 0/)


STARTS = ('previous', 'potential')      # each angle from the last settled angle's result (mapped), or potential flow


def start(case, angles, threads=8, keep='last', build=None, minutes=60, cores=None, start_from='previous', pictures=True):
    """Check, write the plan and launch `study.py run CASE` in the background. -> the plan. cores: the solver's
    processes (default: Run control's); start_from: 'previous' (the result of the last settled angle mapped onto
    the new mesh, as a sweep goes on from the point before; the first angle from potential flow) or 'potential';
    pictures: Cp and y+ along the chord of each angle saved as pictures/study_a<angle>_cp_yplus.png/.csv."""
    import run as R
    case = Path(case)
    info = check(case, angles)
    if R.running(case):
        raise StudyError('the solver is running on this case: stop it first')
    st = _read(case / '.solver' / STATE)
    if st and st.get('pid') and _alive(st['pid']):
        raise StudyError('a study is running on this case already')
    if keep not in ('last', 'all'):
        raise StudyError('keep is last or all')
    if start_from not in STARTS:
        raise StudyError('start each angle from previous or potential')
    angles = parse_angles(angles)
    d = case / '.solver'
    d.mkdir(exist_ok=True)
    for name in (STOP, LOG):
        (d / name).unlink(missing_ok=True)
    build = Path(build) if build else __import__('remesh').default_build()
    if cores is not None and (int(cores) < 1):
        raise StudyError('the solver needs at least one core')
    plan = {'angles': angles, 'threads': int(threads), 'keep': keep, 'build': str(build), 'minutes': int(minutes),
            'cores': int(cores) if cores else None, 'start': start_from, 'pictures': bool(pictures),
            'info': info, 'started': time.time()}
    _write(d / PLAN, plan)
    _write(d / RECORD, {'case': str(case), 'started': time.time(), 'finished': None, 'angles': angles, 'plan': plan, 'rows': []})
    _write(d / STATE, {'state': 'starting', 'index': 0, 'total': len(angles)})
    p = subprocess.Popen([sys.executable, str(Path(__file__).resolve()), 'run', str(case)], stdin=subprocess.DEVNULL,
                         stdout=open(d / LOG, 'a'), stderr=subprocess.STDOUT, start_new_session=True, cwd=str(case))
    st = _read(d / STATE) or {}
    st['pid'] = p.pid
    _write(d / STATE, st)
    return plan


def _alive(pid):
    """Is the study's process alive? A study killed while the server that started it runs is a zombie until reaped:
    dead (run.pid_alive)."""
    import run as R
    try:
        return R.pid_alive(int(pid))
    except (TypeError, ValueError):
        return False


MAPPED = ('U', 'p', 'k', 'omega', 'nut', 'nuTilda', 'epsilon', 'T', 'p_rgh', 'alphat', 'gammaInt', 'ReThetat', 'kt', 'kl')


def internal_field(path, cells):
    """The cell values of a field file (ascii or binary, uniform or not) as an array (cells,) or (cells, 3)."""
    import numpy as np
    raw = Path(path).read_bytes()
    m = re.search(rb'internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\(', raw)
    if m is None:
        u = re.search(rb'internalField\s+uniform\s+([^;]+);', raw)
        v = np.array(u.group(1).replace(b'(', b' ').replace(b')', b' ').split(), float)
        return np.full(cells, v[0]) if v.size == 1 else np.tile(v, (cells, 1))
    width = {b'scalar': 1, b'vector': 3}[m.group(1)]
    n = int(m.group(2))
    if n != cells:
        raise ValueError('%s has %d values for %d cells' % (path, n, cells))
    if re.search(rb'format\s+binary', raw[:1000]):
        if re.search(rb'scalar=(\d+)', raw[:1000]) and not re.search(rb'scalar=64', raw[:1000]):
            raise ValueError('%s: not double precision' % path)
        v = np.frombuffer(raw, '<f8', count=n * width, offset=m.end()).copy()
    else:
        body = raw[m.end():raw.index(b';', m.end())]
        v = np.array(body.replace(b'(', b' ').replace(b')', b' ').split()[:n * width], float)
    return v if width == 1 else v.reshape(n, 3)


def cell_centres(case, time, bashrc):
    """The cell centres of a case's mesh (OpenFOAM's writeCellCentres at time; its files removed again)."""
    t = Path(case) / str(time)
    cmd = 'source "%s" >/dev/null 2>&1; foamPostProcess -func writeCellCentres -time %s > log.cellCentres 2>&1' % (bashrc, shlex.quote(str(time)))
    rc = subprocess.run(['bash', '-c', cmd], cwd=str(case)).returncode
    try:
        if rc != 0 or not (t / 'C').exists():
            raise RuntimeError('writeCellCentres failed in %s (exit %d)' % (case, rc))
        raw = (t / 'C').read_bytes()
        cells = int(re.search(rb'internalField\s+nonuniform\s+List<vector>\s*(\d+)', raw).group(1))
        return internal_field(t / 'C', cells)
    finally:
        for name in ('C', 'Cx', 'Cy', 'Cz', 'Ccx', 'Ccy', 'Ccz'):
            (t / name).unlink(missing_ok=True)
        (Path(case) / 'log.cellCentres').unlink(missing_ok=True)


def _ascii_list(v):
    if v.ndim == 1:
        kind, rows = 'scalar', '\n'.join('%.10g' % x for x in v)
    else:
        kind, rows = 'vector', '\n'.join('(%.10g %.10g %.10g)' % tuple(x) for x in v)
    return 'nonuniform List<%s> \n%d\n(\n%s\n)\n' % (kind, len(v), rows)


def map_nearest(source, t, work, bashrc, move=None):
    """The fields of source at time t onto the start (time 0) of work, each cell taking the value of the source cell
    whose centre is nearest (as mapFields -mapMethod mapNearest; the boundary conditions stay work's own). -> the
    names mapped. Seconds on a few hundred thousand cells, where mapFields took over 25 minutes on the turned NACA
    0012 meshes in a 500-chord disk (2026-12-10).

    move: a function of an (n, 3) array placing the source's cell centres where they belong in work, here the turn
    from the source's angle to work's, so that the boundary layer is carried with the wall (the values, velocities
    too, stay as they are: the stream is along x in both). Mapped in place instead, a turn of 4 degrees put the
    free stream into the wall cells at the trailing edge (5 cm off) and the run diverged within 40 iterations."""
    from scipy.spatial import cKDTree
    a, b = cell_centres(source, t, bashrc), cell_centres(work, 0, bashrc)
    if move is not None:
        a = np.asarray(move(a), float)
    near = cKDTree(a).query(b)[1]
    done = []
    for name in MAPPED:
        src, dst = Path(source) / str(t) / name, Path(work) / '0' / name
        if not (src.exists() and dst.exists()):
            continue
        raw = dst.read_text(errors='replace')
        if re.search(r'format\s+binary', raw[:1000]):
            raise ValueError('%s is binary' % dst)
        m = re.search(r'internalField\s+uniform\s+[^;]+;', raw)
        if m is None:
            raise ValueError('%s: no uniform internalField' % dst)
        v = internal_field(src, len(a))[near]
        dst.write_text(raw[:m.start()] + 'internalField   ' + _ascii_list(v) + ';' + raw[m.end():])
        done.append(name)
    return done


def map_start(source, work, bashrc, move=None):
    """The latest result of the case source (an angle before, its own mesh) mapped onto the mesh of work as the start
    of its run: each cell from the nearest source cell (map_nearest, its cell centres placed by move); without scipy,
    OpenFOAM's mapFields (cell volumes overlapped; slow on large meshes; not moved). -> (True, source time) or
    (False, why not)."""
    import stages
    t = stages.latest_time(source)
    if float(t) <= 0:
        return False, 'no result in %s' % source
    log = Path(work) / 'log.mapFields'
    try:
        import scipy.spatial                        # noqa: F401
    except ImportError:
        cmd = 'source "%s" >/dev/null 2>&1; mapFields %s -consistent -sourceTime %s > log.mapFields 2>&1' % (bashrc, shlex.quote(str(source)), t)
        rc = subprocess.run(['bash', '-c', cmd], cwd=str(work)).returncode
        if rc != 0:
            tail = log.read_text(errors='replace').strip().splitlines()[-3:] if log.exists() else []
            return False, 'mapFields failed (exit %d): %s' % (rc, ' '.join(tail)[:300])
        return True, t
    try:
        names = map_nearest(source, t, work, bashrc, move)
    except Exception as e:                          # noqa: BLE001
        log.write_text('nearest-cell mapping from %s time %s failed: %s\n' % (source, t, e))
        return False, 'mapping failed: %s' % str(e)[:300]
    log.write_text('nearest-cell mapping from %s time %s: %s\n' % (source, t, ' '.join(names)))
    if 'U' not in names:
        return False, 'nothing mapped (no U)'
    return True, t


def last_change(work, model, window=LAST_WINDOW):
    """The convergence evidence of an angle's run: how much each force coefficient moved over its last `window`
    iterations (largest minus smallest). -> {'iterations', 'Cl', 'Cd', 'Cm'} or None."""
    import run as R
    try:
        f = R.monitors(work, model, max_points=None).get('forces')
    except Exception:                               # noqa: BLE001
        return None
    qa = R.coefficient_scale(f)
    if not qa or not f.get('time'):
        return None
    cd, cl, _side, _mx, my, mz = R.coefficient_series(f, qa, float(f.get('referenceLength', 1.0)))
    t = f['time']
    k = next((j for j, x in enumerate(t) if x > t[-1] - window), 0)
    rng = lambda v: float(max(v[k:]) - min(v[k:]))   # noqa: E731
    import aero
    cm = my if aero.plane_of(model) == 'xz' else mz
    return {'iterations': int(round(t[-1] - t[k] + 1)), 'Cl': rng(cl), 'Cd': rng(cd), 'Cm': rng(cm)}


def usable(row):
    """May an angle's result be kept and be the start of the next angle? Its run settled (the steady stop, or the
    solver's own convergence) with finite coefficients and a positive friction drag. A run that ended at the iteration
    cap without settling, failed or diverged is recorded but neither kept nor used."""
    a = row.get('aero') or {}
    vals = [a.get(k) for k in ('Cl', 'Cd', 'CdFriction')]
    return bool(row.get('converged')) and not row.get('failed') and all(v is not None and math.isfinite(v) for v in vals) \
        and a['Cd'] > 0 and a['CdFriction'] > 0


def run_all(case):
    """The study itself (in the background): mesh, check, solve and record each angle in turn."""
    import aero
    import remesh as RM
    import run as R
    import stages
    case = Path(case)
    d = case / '.solver'
    plan = _read(d / PLAN)
    if not plan:
        raise StudyError('no study planned in %s' % case)
    rec = _read(d / RECORD) or {'case': str(case), 'started': time.time(), 'angles': plan['angles'], 'plan': plan, 'rows': []}
    model = S.load(case)
    info = plan['info']
    base = angle_model(model, info['farField'])
    if plan.get('cores'):
        base['run']['cores'] = int(plan['cores'])
    build = Path(plan['build'])
    bashrc = (build / 'openfoam_bashrc').read_text().strip() if (build / 'openfoam_bashrc').exists() else '/opt/openfoam13/etc/bashrc'
    rel = Path(info['surface'])
    angles = plan['angles']
    ended = 'done'
    settled = None                  # the folder of the last settled angle whose result is on disk: the next start, the one kept
    settled_alpha = None
    for i, a in enumerate(angles):
        if (d / STOP).exists():
            ended = 'stopped'
            break
        work = case / FOLDER / angle_name(a)
        state = {'state': 'meshing', 'index': i, 'number': i + 1, 'total': len(angles), 'alpha': a, 'folder': str(work),
                 'pid': os.getpid(), 'startedAt': time.time()}
        _write(d / STATE, state)
        _say(case, 'angle %g (%d of %d): meshing' % (a, i + 1, len(angles)))
        row = {'index': i + 1, 'kind': 'study', 'label': 'alpha %g' % a, 'alpha': a, 'value': a, 'folder': str(work.relative_to(case))}
        t0 = time.time()
        try:
            status = RM._mesh(case, work, rel, turned_surface(case, a, info), build, plan['threads'], plan['minutes'])
        except Exception as e:                      # noqa: BLE001
            status = 'FAIL %s' % e
        row.update(meshStatus=status, meshSeconds=round(time.time() - t0, 1), cells=_cells(work, status))
        audit = layer_audit(work)
        if audit:
            row['layerAudit'] = audit
            if audit['under10']:
                # recorded and shown, not refused: the mesh passes checkMesh, but a result on a wall without its
                # layers there is no validation
                row['meshWarning'] = '%d of %d wall columns with fewer than 10 layers (%d a single cell)' % (
                    audit['under10'], audit['columns'], audit['single'])
                _say(case, 'angle %g: %s' % (a, row['meshWarning']))
        if not (work / 'constant' / 'polyMesh' / 'owner').exists():
            row['failed'] = True
            _say(case, 'angle %g: no mesh (%s)' % (a, status))
            rec['rows'].append(row)
            _write(d / RECORD, rec)
            ended = 'failed'
            break
        warning = launch_warning(work)
        if warning:
            # recorded and shown, and solved all the same: a run that diverges fails this angle only
            row['meshVerdict'] = warning
            _say(case, 'angle %g: the mesh did not pass its checks (%s). %s Solving on it nevertheless' % (a, warning['verdict'], warning['text']))
        state.update(state='solving', meshed=time.time())
        _write(d / STATE, state)
        t1 = time.time()
        m = copy.deepcopy(base)
        try:
            S.save(work, m)
            S.write(work, m)
            row['start'] = 'potential flow' if m['initial'].get('potentialFlow') else 'the setup\'s initial values'
            if plan.get('start', 'previous') == 'previous' and settled is not None:
                ok, why = map_start(settled, work, bashrc, turn(a - settled_alpha, info))
                if ok:
                    m['initial']['potentialFlow'] = False
                    S.save(work, m)
                    row['start'] = 'mapped from %s (time %s)' % (Path(settled).name, why)
                else:
                    row['startError'] = why
            _say(case, 'angle %g: %s cells, solving from %s' % (a, row['cells'], row['start']))
            R.start(work, m, bashrc, fresh=True, mesh=warning)
            while R.running(work):
                if (d / STOP).exists() and not (work / '.solver' / 'stop').exists():
                    R.stop(work, bashrc, 'save')
                time.sleep(5)
            st = R.status(work)
            now = stages.latest_time(work)
            row.update(seconds=round(time.time() - t1, 1), time=now, state=st.get('state'), stopped=st.get('state') == 'STOPPED',
                       converged=st.get('state') == 'CONVERGED', failed=st.get('state') == 'FAILED')
            if float(now) > 0:
                p = aero.point(work, m, now)
                p['alpha'] = a                      # (the stream is at 0 to the turned section: its angle is a)
                row['aero'] = p
                row['lastChange'] = last_change(work, m)
                if plan.get('pictures', True):
                    row['pictures'] = aero.point_pictures(work, now, 'study_' + angle_name(a), into=case, alpha=a)
        except Exception as e:                      # noqa: BLE001  (recorded, the study goes on with the next angle)
            row.update(failed=True, error=str(e)[:400], seconds=round(time.time() - t1, 1))
        row['settled'] = usable(row)
        if row['settled']:
            # the newest settled result is the start of the next angle and the one kept (G41: a diverged last angle
            # was kept as "the result"); the one kept before goes, unless every angle is kept
            if settled is not None and plan['keep'] != 'all':
                clean(settled)
                for r in rec['rows']:
                    if r.get('folder') == str(Path(settled).relative_to(case)):
                        r['kept'] = False
            settled = work
            settled_alpha = a
            row['kept'] = True
        else:
            row['kept'] = plan['keep'] == 'all' or bool(row.get('stopped'))
            if not row['kept']:
                clean(work)
        rec['rows'] = [r for r in rec['rows'] if r.get('index') != row['index']] + [row]
        _write(d / RECORD, rec)
        a_, lc = row.get('aero') or {}, row.get('lastChange') or {}
        _say(case, 'angle %g: %s; Cl %s, Cd %s (change over the averaging window of %s iterations: Cl %s, Cd %s)%s'
             % (a, 'converged' if row['settled'] else 'NOT converged (%s)' % (row.get('state') or row.get('error', '?')), _fmt(a_.get('Cl')),
                _fmt(a_.get('Cd')), lc.get('iterations', '-'), _fmt(lc.get('Cl')), _fmt(lc.get('Cd')),
                '' if row['kept'] else '; mesh and result deleted'))
    rec['finished'] = time.time()
    rec['ended'] = ended
    rec['kept'] = str(Path(settled).relative_to(case)) if settled is not None else None
    _write(d / RECORD, rec)
    _write(d / STATE, {'state': ended, 'total': len(angles), 'finished': time.time()})
    (d / STOP).unlink(missing_ok=True)
    return rec


def _fmt(x):
    return '-' if x is None else '%.4g' % x


def status(case):
    d = Path(case) / '.solver'
    st = _read(d / STATE) or {}
    if st.get('pid') and st.get('state') in ('starting', 'meshing', 'solving') and not _alive(st['pid']):
        st['state'] = 'ended unexpectedly'
    log = (d / LOG).read_text(errors='replace').splitlines()[-30:] if (d / LOG).exists() else []
    return {'state': st, 'record': _read(d / RECORD), 'log': log,
            'running': bool(st.get('pid')) and st.get('state') in ('starting', 'meshing', 'solving') and _alive(st['pid'])}


def stop(case):
    d = Path(case) / '.solver'
    d.mkdir(exist_ok=True)
    (d / STOP).write_text('stop\n')
    return 'the study stops after the current angle (its run is being saved and stopped now)'


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('action', choices=['check', 'start', 'run', 'status', 'stop'])
    ap.add_argument('case')
    ap.add_argument('--angles', nargs='*')
    ap.add_argument('--threads', type=int, default=8)
    ap.add_argument('--keep', default='last')
    ap.add_argument('--build')
    ap.add_argument('--cores', type=int)
    ap.add_argument('--start', default='previous', choices=STARTS)
    ap.add_argument('--no-pictures', action='store_true')
    a = ap.parse_args(argv)
    try:
        if a.action == 'check':
            out = check(a.case, a.angles)
        elif a.action == 'start':
            out = start(a.case, a.angles, a.threads, a.keep, a.build, cores=a.cores, start_from=a.start, pictures=not a.no_pictures)
        elif a.action == 'run':
            out = {'ended': run_all(a.case).get('ended')}
        elif a.action == 'status':
            out = status(a.case)
        else:
            out = stop(a.case)
    except StudyError as e:
        print('error: %s' % e, file=sys.stderr)
        return 2
    print(json.dumps(out, indent=1, default=float))
    return 0


if __name__ == '__main__':
    sys.exit(main())
