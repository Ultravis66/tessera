#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Validation runs: geometry -> mesh -> solver setup -> solve -> compare with a known result.

    tools/validation/runner.py <case> [variant ...] [--jobs N] [--cores N] [--root DIR] [--keep]
    tools/validation/runner.py --report             # rewrite the summary pages from the saved results

A case is a module tests/validation/cases/<case>.py with:
    TITLE, ABOUT (text), REFERENCE (where the expected numbers come from)
    geometry()                    -> surface (tools/validation/geom.py), or the path of a surface file (.stl,
                                     .fms, ...; .xz or .gz compressed allowed): copied unchanged into
                                     constant/triSurface/ and named in the meshDict
    before_mesh(case, variant)    optional: files the mesh needs beside the surface (an edge file, ...)
    after_mesh(case, variant)     optional: changes to the mesh before the setup (a cell zone, couples, ...)
    VARIANTS = [{'name': ..., 'mesh': {meshDict entries}, 'setup': {path: value}, 'note': ...}]
    BASE_MESH, BASE_SETUP         -> shared by all variants (a variant's own entries win)
    post(ctx)                     -> {quantity: value}; ctx gives probes and plane averages
    EXPECTED = {quantity: (value, tolerance as a fraction, unit)}

A variant may carry, besides 'name', 'mesh', 'setup', 'note':
    'expected': {quantity: (value, tolerance, unit)}   compared with these instead of the case's EXPECTED
    'secondReference': {'label': text, 'expected': {as EXPECTED}, 'bracket': {quantity: (low, high)},
                        'bracketLabel': text, 'about': text}
                                  a second set of numbers it is also compared with, shown beside the first
                                  (information only: the verdict comes from the first)
    'verdict': False, 'verdictReason': text
                                  run and reported with every comparison, but without a verdict: its status is
                                  INFO (not PASS or MISS) and the report shows the reason. Decided from the
                                  case definition, also by --report for results saved with a PASS or MISS (and a result saved
                                  as INFO is judged again from its numbers once the mark is gone).

A variant may run in stages ('stages': [{'setup': {path: value}, 'iterations': total at its end,
'record': label}, ...]): each stage continues from the fields of the one before. All solver files the setup
writes are written again (system and constant: a new rotation speed reaches constant/MRFProperties), and the
boundary entries that the stage's settings change (a new back pressure, inlet total pressure, ...) are put into
the field files of the time it starts from; the internal fields are kept as they are. A stage with 'record'
has its results taken when it ends (the case's record(ctx), else post(ctx)) and saved under that label in
result.json 'records'; the case's post() finds them all in ctx.records (a speed line: one point per stage).

Each variant is written to <root>/<case>/<variant>/ (root: $MESHER_VALIDATION_ROOT, else ~/validation): the
case, logs, result.json. Intermediate time folders and processor folders are removed after
the run (--keep keeps them). <root>/<case>/README.md and <root>/RESULTS.md are rewritten.
"""
import argparse
import copy
import importlib.util
import json
import math
import os
import re
import shutil
import signal
import subprocess
import sys
import threading
import time
import traceback
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

# VTK loads an OpenMP runtime. With OMP_PROC_BIND enabled it can bind this
# Python thread to its first place during import. Workers and native solvers
# inherit that thread's CPU mask. Keep the CPUs assigned by the job launcher.
_launch_cpus = os.sched_getaffinity(0) if hasattr(os, 'sched_getaffinity') else None
try:
    import numpy as np
    import vtk  # noqa: F401  (import once before creating any workers)
finally:
    if _launch_cpus is not None and os.sched_getaffinity(0) != _launch_cpus:
        os.sched_setaffinity(0, _launch_cpus)

REPO = Path(__file__).resolve().parents[2]
for sub in ('tools/solver', 'tools/post', 'tools/schema', 'tools/validation'):
    sys.path.insert(0, str(REPO / sub))
import setup as SETUP  # noqa: E402
import run as RUN  # noqa: E402
import fields as FIELDS  # noqa: E402
import geom  # noqa: E402
from foamdict import dumps  # noqa: E402

# the mesher build: VALIDATION_BUILD, else the OpenFOAM 14 build (the tools' default version) when there is one
BUILD = Path(os.environ.get('VALIDATION_BUILD') or str(REPO / 'build-of14' if (REPO / 'build-of14' / 'bin' / 'cartesianMesh').exists() else REPO / 'build'))
BASHRC = (BUILD / 'openfoam_bashrc').read_text().strip() if (BUILD / 'openfoam_bashrc').exists() else '/opt/openfoam13/etc/bashrc'
# the solver setup writes for the OpenFOAM version of that build (it would otherwise take its own default)
_v = re.search(r'openfoam[-_]?(\d+)', BASHRC, re.I)
os.environ.setdefault('MESHER_OPENFOAM_VERSION', _v.group(1) if _v else '13')
CASES = REPO / 'tests' / 'validation' / 'cases'
TIME_DIR = re.compile(r'^\d+(\.\d+)?([eE][+-]?\d+)?$')

CONTROL = '''FoamFile { format ascii; class dictionary; object controlDict; }
application cartesianMesh; startFrom latestTime; startTime 0; stopAt endTime; endTime 1;
deltaT 1; writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 8;
writeCompression off; timeFormat general; timePrecision 8; runTimeModifiable true;
'''
SCHEMES = '''FoamFile { format ascii; class dictionary; object fvSchemes; }
ddtSchemes { default Euler; } gradSchemes { default Gauss linear; } divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; } interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
'''
SOLUTION = 'FoamFile { format ascii; class dictionary; object fvSolution; }\n'


def load_case(name):
    spec = importlib.util.spec_from_file_location('vcase_' + name, CASES / (name + '.py'))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def merge(a, b):
    out = copy.deepcopy(a)
    for k, v in (b or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = merge(out[k], v)
        else:
            out[k] = copy.deepcopy(v)
    return out


STOP_GRACE = 60.0       # s: after its time limit, how long a solver has to save its state and stop before it is killed
_groups = set()         # process groups of the commands running now (sh); ended when the runner itself is stopped
_groups_lock = threading.Lock()
_stopping = threading.Event()


def group_alive(pgid):
    """Is any process of the process group pgid still alive (zombies not counted)?"""
    for p in Path('/proc').iterdir():
        if not p.name.isdigit():
            continue
        try:
            s = (p / 'stat').read_text()
        except OSError:
            continue
        f = s[s.rfind(')') + 2:].split()          # state, parent, process group, ...
        if len(f) > 2 and f[0] != 'Z' and int(f[2]) == pgid:
            return True
    return False


def end_group(pgid, case=None, grace=0.0):
    """End every process of a command sh() started (its own process group: bash, the solver, mpirun and all its
    ranks, the steady-run watcher). grace > 0 and a case: first have the solver save its state and stop (stopAt
    writeNow, as the Solver tab's Stop does) and give it that many seconds; then SIGTERM, then SIGKILL, to the group."""
    if grace > 0 and case is not None and (Path(case) / 'system' / 'controlDict').exists():
        try:
            RUN.set_control(case, BASHRC, 'stopAt', 'writeNow')
        except OSError:
            pass
        end = time.time() + grace
        while time.time() < end and group_alive(pgid):
            time.sleep(0.5)
    for sig in (signal.SIGTERM, signal.SIGKILL):
        if not group_alive(pgid):
            return
        try:
            os.killpg(pgid, sig)
        except ProcessLookupError:
            return
        end = time.time() + 10
        while time.time() < end and group_alive(pgid):
            time.sleep(0.2)


def end_all():
    """The runner is being stopped: end every command it is running, and start no more."""
    _stopping.set()
    with _groups_lock:
        groups = list(_groups)
    for g in groups:
        end_group(g)


def sh(cmd, cwd, log, timeout, solver=False):
    """Run a shell command (OpenFOAM sourced) in the case folder cwd, output to log; its exit code. The command gets
    its own process group: at its time limit (timeout, s) the whole group is ended (end_group), not only the shell,
    which left foamRun, mpirun and its ranks running on (the next variant started on a busy machine). solver: a
    solver run, which is first asked to save its state and stop. Raises RuntimeError at the time limit."""
    if _stopping.is_set():
        raise RuntimeError('the runner is being stopped')
    with open(log, 'w') as f:
        p = subprocess.Popen(['bash', '-c', 'source "%s" >/dev/null 2>&1; %s' % (BASHRC, cmd)], cwd=str(cwd),
                             stdout=f, stderr=subprocess.STDOUT, start_new_session=True)
        with _groups_lock:
            _groups.add(p.pid)
        try:
            rc = p.wait(timeout=timeout)
            if group_alive(p.pid):        # the shell has ended, something it started in the background has not
                end_group(p.pid)
        except subprocess.TimeoutExpired:
            end_group(p.pid, cwd if solver else None, STOP_GRACE if solver else 0.0)
            p.wait()
            raise RuntimeError('time limit of %g minutes reached: %s ended%s'
                               % (timeout / 60.0, 'the solver' if solver else cmd.split()[0],
                                  ' (asked to save its state and stop first)' if solver else ''))
        except BaseException:
            end_group(p.pid)
            raise
        finally:
            with _groups_lock:
                _groups.discard(p.pid)
    if _stopping.is_set():
        raise RuntimeError('the runner is being stopped')
    return rc


# ------------------------------------------------------------------ post tools --
class Ctx:
    """What a case's post() can ask about the converged solution."""

    def __init__(self, case, model, time_name, records=None):
        self.case, self.model, self.time = Path(case), model, time_name
        self._data = None                       # the fields as VTK data, read when first asked for
        self.phys = FIELDS.Physics(model, case)
        # what the stages marked 'record' gave, by label: {'results', 'time', 'steady'}
        self.records = records if records is not None else {}

    @property
    def data(self):
        if self._data is None:
            self._data = FIELDS._data(self.case, self.time)
        return self._data

    @data.setter
    def data(self, value):
        self._data = value

    def values(self, pd, fid):
        return FIELDS.values(pd, fid, self.phys)

    def plane(self, origin, normal, cells=True):
        """The plane cut as (points, triangles, data): the cut cells' own values (cells=True,
        right for averages and fluxes) or values smoothed to points."""
        import vtk
        from vtk.util.numpy_support import vtk_to_numpy
        cut = FIELDS.cut_plane(self.data, origin, normal)
        tri = vtk.vtkTriangleFilter()
        tri.SetInputData(cut)
        tri.Update()
        t = tri.GetOutput()
        pts = vtk_to_numpy(t.GetPoints().GetData()).astype(float)
        conn = vtk_to_numpy(t.GetPolys().GetData()).reshape(-1, 4)[:, 1:]
        return pts, conn, (t.GetCellData() if cells else t.GetPointData())

    def plane_average(self, fid, origin, normal, weight='area'):
        """Area-weighted (or flux-weighted, weight='flux') mean of a field over a plane cut."""
        pts, conn, cd = self.plane(origin, normal)
        face = self.values(cd, fid)
        area = 0.5 * np.linalg.norm(np.cross(pts[conn[:, 1]] - pts[conn[:, 0]], pts[conn[:, 2]] - pts[conn[:, 0]]), axis=1)
        if weight == 'flux':
            n = np.asarray(normal, float) / np.linalg.norm(normal)
            un = self.values(cd, 'U:x') * n[0] + self.values(cd, 'U:y') * n[1] + self.values(cd, 'U:z') * n[2]
            w = area * np.abs(un)
        else:
            w = area
        return float((face * w).sum() / max(w.sum(), 1e-300))

    def plane_integral(self, fid, origin, normal):
        pts, conn, cd = self.plane(origin, normal)
        s = self.values(cd, fid)
        area = 0.5 * np.linalg.norm(np.cross(pts[conn[:, 1]] - pts[conn[:, 0]], pts[conn[:, 2]] - pts[conn[:, 0]]), axis=1)
        return float((s * area).sum()), float(area.sum())

    def probe(self, fid, points):
        """Field values at points (interpolated from the cells); NaN outside the mesh."""
        import vtk
        from vtk.util.numpy_support import numpy_to_vtk, vtk_to_numpy
        pts = np.atleast_2d(np.asarray(points, float))
        vp = vtk.vtkPoints()
        vp.SetData(numpy_to_vtk(np.ascontiguousarray(pts), deep=True))
        src = vtk.vtkPolyData()
        src.SetPoints(vp)
        pr = vtk.vtkProbeFilter()
        pr.SetInputData(src)
        pr.SetSourceData(self.data.grid)
        pr.Update()
        out = pr.GetOutput()
        ok = vtk_to_numpy(out.GetPointData().GetArray('vtkValidPointMask')).astype(bool)
        v = self.values(out.GetPointData(), fid)
        v = np.where(ok, v, np.nan)
        return v if len(v) > 1 else float(v[0])

    def patch(self, fid, name):
        rows = FIELDS.report(self.case, self.time, fid, [name], self.model)
        return rows[0] if rows else None

    def monitor(self):
        # Numerical comparisons need every native sample, including alternating loads.
        return RUN.monitors(self.case, self.model, max_points=None)

    def ensure(self, names):
        """Have OpenFOAM compute fields such as wallShearStress or yPlus into this time."""
        flow = self.model['physics']['flow']
        solver = {'compressible': 'fluid', 'supersonic': 'shockFluid', 'vof': 'incompressibleVoF'}.get(flow, 'incompressibleFluid')
        FIELDS.ensure(self.case, self.time, names, BASHRC, solver)
        self.data = FIELDS._data(self.case, self.time)

    def patch_cells(self, fid, name, areas=False):
        """(face centres, values) of a patch, from the face values themselves; areas=True: (centres, values, face areas)."""
        import vtk
        from vtk.util.numpy_support import vtk_to_numpy
        ds = self.data.patches[name]
        cc = vtk.vtkCellCenters()
        cc.SetInputData(ds)
        cc.Update()
        out = (vtk_to_numpy(cc.GetOutput().GetPoints().GetData()).astype(float), self.values(ds.GetCellData(), fid))
        if not areas:
            return out
        sz = vtk.vtkCellSizeFilter()
        sz.SetInputData(ds)
        sz.Update()
        return out + (vtk_to_numpy(sz.GetOutput().GetCellData().GetArray('Area')).astype(float),)


# --------------------------------------------------------------------- one run --
def run_variant(mod, variant, root, cores, keep):
    name = variant['name']
    d = Path(root) / mod.__name__.replace('vcase_', '') / name
    if d.exists():
        shutil.rmtree(d)
    (d / 'system').mkdir(parents=True)
    (d / 'constant').mkdir()
    t0 = time.time()
    res = {'variant': name, 'note': variant.get('note', ''), 'started': time.strftime('%Y-%m-%d %H:%M:%S'), 'cores': cores}
    try:
        surf = mod.geometry(variant) if mod.geometry.__code__.co_argcount else mod.geometry()
        if isinstance(surf, (str, Path)):
            # a surface file: copied as it is (unpacked when compressed)
            res['surfaceFile'] = surface_file = copy_surface(surf, d / 'constant' / 'triSurface')
        else:
            res['surfaceChecks'] = geom.write(surf, d / 'constant' / 'geometry.fms')
            surface_file = 'constant/geometry.fms'
        md = merge(merge({'surfaceFile': surface_file}, getattr(mod, 'BASE_MESH', {})), variant.get('mesh', {}))
        (d / 'system' / 'meshDict').write_text(dumps(md))
        (d / 'system' / 'controlDict').write_text(CONTROL)
        (d / 'system' / 'fvSchemes').write_text(SCHEMES)
        (d / 'system' / 'fvSolution').write_text(SOLUTION)
        if hasattr(mod, 'before_mesh'):
            mod.before_mesh(d, variant)
        # mesh, under the watchdog (memory guard, stall, time limit)
        env = dict(os.environ, EXTENDED='0')
        if variant.get('twoD'):
            env['MESHER_EXE'] = 'cartesian2DMesh'      # one cell thick between empty planes; the geometry is a ribbon
        subprocess.run([str(REPO / 'tests/tools/run_mesher.sh'), str(d), str(BUILD), str(cores),
                        str(variant.get('meshMinutes', 30)), '10'], env=env, stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT)
        res['mesh'] = (d / 'STATUS').read_text().strip() if (d / 'STATUS').exists() else 'NO STATUS'
        res['meshSeconds'] = round(time.time() - t0, 1)
        m = re.search(r'cells=(\d+)', res['mesh'])
        res['cells'] = int(m.group(1)) if m else None
        if not (d / 'constant' / 'polyMesh' / 'owner').exists():
            raise RuntimeError('no mesh: ' + res['mesh'])
        for key, pat in (('maxSkewness', r'maxSkew=([\d.eE+-]+)'), ('maxNonOrtho', r'maxNonOrtho=([\d.eE+-]+)')):
            mm = re.search(pat, res['mesh'])
            res[key] = float(mm.group(1)) if mm else None
        # a case may add to the mesh before the setup (a cell zone for a rotating frame, ...)
        # a mesh that fails checkMesh is not solved on: the numbers would mean nothing
        # (variant['solveBadMesh'] = True to look at what the solver does with it anyway)
        if res['mesh'].startswith('FAIL') and not variant.get('solveBadMesh'):
            res['status'] = 'BADMESH'
            raise RuntimeError('the mesh failed checkMesh; not solved')
        if hasattr(mod, 'after_mesh'):
            mod.after_mesh(d, variant)
        # solver setup
        model = SETUP.load(d)
        model = SETUP.set_value(d, model, 'run.cores', cores)
        present = {p['name'] for p in SETUP.read_patches(d)}
        # VALIDATION_SET: solver settings for every variant of this run, as JSON, applied last
        # (to re-run a case with another scheme without editing it: '{"numerics.gradient": "leastSquares"}')
        extra = json.loads(os.environ.get('VALIDATION_SET') or '{}')
        for path, value in list(getattr(mod, 'BASE_SETUP', {}).items()) + list(variant.get('setup', {}).items()) + list(extra.items()):
            if path.startswith('boundaries.') and path.split('.')[1] not in present:
                continue            # a patch this variant's geometry does not have
            model = SETUP.set_value(d, model, path, value)
        if extra:
            res['extraSetup'] = extra
        probs = [p['message'] for p in SETUP.problems(d, model)]
        res['setupProblems'] = probs
        SETUP.write(d, model)
        # solve; a variant may run in stages (e.g. a first-order start, then second order):
        # 'stages': [{'setup': {...}, 'iterations': total iterations at the end of the stage}, ...]
        t1 = time.time()
        hw = '--use-hwthread-cpus' if cores > RUN.physical_cores() else ''
        mpi = 'mpirun --allow-run-as-root %s -np %d' % (hw, cores)
        minutes = variant.get('solveMinutes', 60) * 60
        stages = [None] + list(variant.get('stages', []))
        logs = []
        rc = 0
        res['records'] = records = {}

        def watched(command):
            # as a run from the Solver tab: a steady run ends when its monitored values have stopped changing
            watch = RUN.steady_watch_command(d, BASHRC, model)
            return command if not watch else '{ %s\n%s; } ; rc=$?; kill $WATCH 2>/dev/null; ( exit $rc )' % (watch, command)

        for k, stage in enumerate(stages):
            if stage is not None:
                before = SETUP.generate(d, model)
                for path, value in stage.get('setup', {}).items():
                    model = SETUP.set_value(d, model, path, value)
                if stage.get('iterations'):
                    model = SETUP.set_value(d, model, 'run.iterations', stage['iterations'])
                    model = SETUP.set_value(d, model, 'run.writeEvery', stage['iterations'])
                files = SETUP.generate(d, model)
                restage(d, before, files)
                SETUP.save(d, model)
            if k == 0 and model['physics'].get('flow') == 'vof' and (d / 'system' / 'setFieldsDict').exists():
                # two fluids: where each starts, into the fields of time 0 (as the run script does)
                if sh('setFields', d, d / 'log.setFields', 600):
                    raise RuntimeError('setFields failed')
            if cores > 1:
                if k > 0:
                    for q in d.glob('processor*'):
                        shutil.rmtree(q)
                if sh('decomposePar -force' + (' -latestTime' if k > 0 else ''), d, d / 'log.decomposePar', 600):
                    raise RuntimeError('decomposePar failed')
                pre = ('%s potentialFoam -writep -parallel > log.potentialFoam 2>&1 && ' % mpi) if (k == 0 and model['initial'].get('potentialFlow')) else ''
                rc = sh(watched('%s%s foamRun -parallel' % (pre, mpi)), d, d / 'log.foamRun', minutes, solver=True)
                # (a variant whose comparison follows the flow in time, 'allTimes': True, needs every saved time)
                sh('reconstructPar' + ('' if variant.get('allTimes') else ' -latestTime'), d, d / 'log.reconstructPar', 1200)
            else:
                if k == 0 and model['initial'].get('potentialFlow'):
                    sh('potentialFoam -writep', d, d / 'log.potentialFoam', 600)
                rc = sh(watched('foamRun'), d, d / 'log.foamRun', minutes, solver=True)
            logs.append((d / 'log.foamRun').read_text(errors='replace'))
            if rc != 0:
                break
            if stage is not None and stage.get('record'):
                times_ = [t for t in FIELDS.time_dirs(d) if float(t) > 0]
                rec = {'time': times_[-1] if times_ else None, 'steady': (d / '.solver' / 'steady').exists(),
                       'setup': dict(stage.get('setup', {}))}
                if times_:
                    try:
                        sctx = Ctx(d, model, times_[-1], records)
                        rec['results'] = {k: (float(v) if v is not None else None)
                                          for k, v in (getattr(mod, 'record', None) or mod.post)(sctx).items()}
                    except Exception as e:      # the run goes on; the record says why it has no numbers
                        rec['error'] = str(e)
                records[stage['record']] = rec
        if len(logs) > 1:
            (d / 'log.foamRun').write_text('\n'.join(logs))
        res['solveSeconds'] = round(time.time() - t1, 1)
        log = logs[-1]
        res['solverExit'] = rc
        res['converged'] = bool(re.search(r'solution converged|reached convergence', log))
        steady = d / '.solver' / 'steady'
        if steady.exists():
            res['converged'] = True
            res['stoppedSteady'] = steady.read_text().strip()
        pr = RUN.progress(d)
        res['steps'] = pr['steps']
        res['finalResiduals'] = {k: v[-1] for k, v in pr['residuals'].items() if v and v[-1] is not None}
        if rc != 0:
            m_ = re.search(r'FOAM FATAL[^\n]*\n(.*?)\n\s*\n', log, re.S)
            raise RuntimeError('solver failed: ' + (m_.group(1).strip()[:300] if m_ else 'exit %s' % rc))
        times = [t for t in FIELDS.time_dirs(d) if float(t) > 0]
        if not times:
            raise RuntimeError('the solver saved no results')
        latest = times[-1]
        res['time'] = latest
        ctx = Ctx(d, model, latest, records)
        res['results'] = {k: (float(v) if v is not None else None) for k, v in mod.post(ctx).items()}
        res.update(judge(mod, variant, res['results']))
        # a mesh that fails checkMesh is never a pass, whatever the numbers say
        if str(res.get('mesh', '')).startswith('FAIL'):
            res['status'] = 'BADMESH'
    except Exception as e:
        res['status'] = 'BADMESH' if res.get('status') == 'BADMESH' else 'ERROR'
        res['error'] = str(e)
        res['trace'] = traceback.format_exc()[-1500:]
    res['seconds'] = round(time.time() - t0, 1)
    if not keep:
        trim(d)
        if variant.get('discardFields'):
            # a sweep: the numbers are the result; keep the mesh and logs, not the fields
            for q in d.iterdir():
                if q.is_dir() and TIME_DIR.match(q.name) and float(q.name) > 0:
                    shutil.rmtree(q)
    (d / 'result.json').write_text(json.dumps(res, indent=1, default=float))
    return res


def copy_surface(src, folder):
    """A surface file into the case (an .xz or .gz file unpacked): -> its path relative to the case."""
    import gzip
    import lzma
    src = Path(src)
    folder.mkdir(parents=True, exist_ok=True)
    opener = {'.xz': lzma.open, '.gz': gzip.open}.get(src.suffix)
    name = src.stem if opener else src.name
    with (opener or open)(src, 'rb') as f:
        (folder / name).write_bytes(f.read())
    return 'constant/triSurface/' + name


def boundary_entries(text):
    """{patch: entry text} of the boundaryField of a field file the setup wrote (ASCII)."""
    raw = text.encode()
    return {name.decode(): raw[a:z].decode().strip('\n') for a, z, name in (FIELDS.patch_entry_spans(raw) or [])}


def restage(d, before, after):
    """A stage's solver files: everything the setup writes outside the time folders again (system and constant),
    and in the field files of the latest time the boundary entries that differ between the setup before the
    stage (`before`, from generate) and after it, so that a new back pressure or inlet condition reaches the run
    that continues from there. -> {field: [patches changed]}."""
    d = Path(d)
    for name, text in after.items():
        if not name.startswith('0/'):
            (d / name).parent.mkdir(parents=True, exist_ok=True)
            (d / name).write_text(text)
    times = FIELDS.time_dirs(d)
    latest = d / (times[-1] if times else '0')
    changed = {}
    for name, text in after.items():
        if not name.startswith('0/') or name not in before:
            continue
        old, new = boundary_entries(before[name]), boundary_entries(text)
        diff = {p: e for p, e in new.items() if old.get(p) != e}
        f = latest / name[2:]
        if diff and f.exists():
            raw, done = FIELDS.replace_patch_entries(f.read_bytes(), diff)
            f.write_bytes(raw)
            if done:
                changed[name[2:]] = done
    return changed


def verdict_reason(variant):
    """None for a variant that is judged (PASS or MISS); the reason text for one marked 'verdict': False."""
    if variant.get('verdict', True) is not False:
        return None
    reason = str(variant.get('verdictReason') or '').strip()
    if not reason:
        raise ValueError("variant %s has 'verdict': False without a 'verdictReason'" % variant.get('name'))
    return reason


def second_comparison(results, ref):
    """Results against a variant's second reference: {'label', 'about', 'bracket', 'rows'} (information only)."""
    return {'label': ref['label'], 'about': ref.get('about', ''),
            'bracket': {q: list(b) for q, b in ref.get('bracket', {}).items()},
            'rows': compare_with(ref['expected'], results)}


def judge(mod, variant, results):
    """The comparisons of a variant's results and its status: PASS when every comparison with the first reference
    is within its tolerance, else MISS; INFO for a variant marked 'verdict': False, whatever the numbers."""
    out = {'comparison': compare(mod, results, variant.get('expected'))}
    if variant.get('secondReference'):
        out['secondComparison'] = second_comparison(results, variant['secondReference'])
    reason = verdict_reason(variant)
    if reason:
        out.update(status='INFO', verdictReason=reason)
    else:
        out['status'] = 'PASS' if out['comparison'] and all(c['ok'] for c in out['comparison']) else 'MISS'
    return out


def as_defined(mod, variant, r):
    """A saved result as the case defines the variant now: a variant marked 'verdict': False shows INFO in place
    of a saved PASS or MISS, with its comparisons formed again from the saved numbers against the references the
    case gives now (the saved file is not changed). Other results are returned as saved."""
    reason = verdict_reason(variant)
    if not reason and r.get('status') == 'INFO' and r.get('results'):
        return dict(r, savedStatus='INFO', **judge(mod, variant, r['results']))     # judged again since
    if not reason and r.get('status') in ('PASS', 'MISS') and r.get('results'):
        # the references or tolerances may have changed since the run (2026-11-27: the airfoil against the
        # measurements): judged again from the saved numbers
        again = judge(mod, variant, r['results'])
        return dict(r, savedStatus=r['status'], **again) if again['status'] != r['status'] or again['comparison'] != r.get('comparison') else r
    if not reason or r.get('status') not in ('PASS', 'MISS', 'INFO'):
        return r
    r = dict(r, status='INFO', verdictReason=reason, savedStatus=r.get('savedStatus', r.get('status')))
    if r.get('results'):
        r.update(judge(mod, variant, r['results']))
    return r


def compare(mod, results, own=None):
    """Results against the case's EXPECTED, or against the variant's own 'expected' (a sweep)."""
    expected = dict(getattr(mod, 'EXPECTED', {}))
    if own:
        expected.update(own)
    return compare_with(expected, results)


def compare_with(expected, results):
    out = []
    for q, (ref, tol, unit) in expected.items():
        v = results.get(q)
        if v is None or ref is None:
            out.append({'quantity': q, 'value': v, 'expected': ref, 'unit': unit, 'error': None, 'tolerance': tol, 'ok': False})
            continue
        err = (v - ref) / ref if ref != 0 else v
        out.append({'quantity': q, 'value': v, 'expected': ref, 'unit': unit, 'error': err, 'tolerance': tol, 'ok': abs(err) <= tol})
    return out


def trim(d):
    """Keep the mesh, the latest saved time, logs and postProcessing; drop the rest."""
    times = sorted([p for p in d.iterdir() if p.is_dir() and TIME_DIR.match(p.name) and float(p.name) > 0], key=lambda p: float(p.name))
    for p in times[:-1]:
        shutil.rmtree(p)
    for p in d.glob('processor*'):
        shutil.rmtree(p)
    for p in d.glob('*.vtk'):
        p.unlink()
    for p in (d / 'postProcessing').glob('**/*'):
        if p.is_file() and p.suffix in ('.vtk', '.vtp', '.raw') and p.stat().st_size > 2_000_000:
            p.unlink()


# ------------------------------------------------------------------- reports --
def fmtv(v):
    if v is None or (isinstance(v, float) and not math.isfinite(v)):
        return '–'
    a = abs(v)
    return ('%.3e' % v) if (a >= 1e5 or (a < 1e-3 and a != 0)) else ('%.4g' % v)


def case_report(root, name):
    mod = load_case(name)
    d = Path(root) / name
    rows, defs = [], {}
    for v in mod.VARIANTS:
        f = d / v['name'] / 'result.json'
        if f.exists():
            rows.append(as_defined(mod, v, json.loads(f.read_text())))
            defs[v['name']] = v
    lines = ['# %s' % mod.TITLE, '', mod.ABOUT.strip(), '', '**Reference:** ' + mod.REFERENCE.strip(), '']
    quantities = list(getattr(mod, 'EXPECTED', {}).keys())
    head = '| Variant | Status | Cells | Max skew | Mesh s | Solve s | Steps | ' + ' | '.join('%s (%s)' % (q, mod.EXPECTED[q][2]) for q in quantities) + ' |'
    lines += [head, '|' + '---|' * (7 + len(quantities))]
    lines.append('| *expected* | | | | | | | ' + ' | '.join('%s ±%g%%' % (fmtv(mod.EXPECTED[q][0]), 100 * mod.EXPECTED[q][1]) for q in quantities) + ' |')
    # second references (information): their numbers, with the bracket where the case gives one
    seconds = {}
    for r in rows:
        ref = defs[r['variant']].get('secondReference')
        if ref and r.get('secondComparison') and ref['label'] not in seconds:
            seconds[ref['label']] = ref
    for label, ref in seconds.items():
        cells = []
        for q in quantities:
            e = ref['expected'].get(q)
            b = ref.get('bracket', {}).get(q)
            cells.append('–' if not e else '%s ±%g%%%s' % (fmtv(e[0]), 100 * e[1], ' (%s%s to %s)' % (
                ref['bracketLabel'] + ': ' if ref.get('bracketLabel') else '', fmtv(b[0]), fmtv(b[1])) if b else ''))
        lines.append('| *%s* | | | | | | | %s |' % (label, ' | '.join(cells)))

    def value_cells(comparison, mark):
        comp = {c['quantity']: c for c in comparison or []}
        cells = []
        for q in quantities:
            c = comp.get(q)
            if not c or c['value'] is None or c['error'] is None:
                cells.append('–' if not c or c['value'] is None else fmtv(c['value']))
            else:
                cells.append('%s (%+.1f%%)%s' % (fmtv(c['value']), 100 * c['error'], '' if (c['ok'] or not mark) else ' ✗'))
        return cells
    for r in rows:
        info = r['status'] == 'INFO'
        # INFO: no verdict, so no mark against a tolerance; the reason in the status column
        status = 'INFO, no verdict: %s' % r['verdictReason'] if info else r['status']
        lines.append('| %s | %s | %s | %s | %s | %s | %s | %s |' % (
            r['variant'], status, r.get('cells') or '–', fmtv(r.get('maxSkewness')), r.get('meshSeconds', '–'),
            r.get('solveSeconds', '–'), r.get('steps', '–'), ' | '.join(value_cells(r.get('comparison'), not info))))
        sc = r.get('secondComparison')
        if sc:
            lines.append('| %s against the %s | | | | | | | %s |' % (r['variant'], sc['label'], ' | '.join(value_cells(sc['rows'], False))))
    lines.append('')
    for r in rows:
        bits = []
        if r.get('note'):
            bits.append(r['note'])
        if r.get('status') == 'INFO':
            bits.append('**No verdict:** ' + r['verdictReason'] + (' (saved as %s)' % r['savedStatus'] if r.get('savedStatus') not in (None, 'INFO') else ''))
        if r.get('status') in ('ERROR', 'BADMESH'):
            bits.append('**Error:** ' + r.get('error', ''))
        if r.get('setupProblems'):
            bits.append('setup notes: ' + '; '.join(r['setupProblems']))
        if 'converged' in r:
            bits.append('residual target %s after %s steps' % ('reached' if r['converged'] else 'not reached', r.get('steps')))
        if r.get('mesh'):
            bits.append('mesh: ' + r['mesh'].split(' time=')[0])
        lines.append('* **%s**: %s' % (r['variant'], ' · '.join(bits)))
    for label, ref in seconds.items():
        if ref.get('about'):
            lines += ['', '**%s:** %s' % (label[:1].upper() + label[1:], ref['about'].strip())]
    if hasattr(mod, 'NOTES'):
        lines += ['', mod.NOTES.strip()]
    (d / 'README.md').write_text('\n'.join(lines) + '\n')
    return mod, rows


STATUSES = ('PASS', 'MISS', 'ERROR', 'INFO')     # counted in the summary; INFO: shown without a verdict


def summary(root):
    root = Path(root)
    lines = ['# Validation results', '', 'Mesher and solver against known results. Each case folder has its own README.md, the cases and result.json per variant. '
             'Info: run and shown with its numbers, but without a verdict (the reason is in the case\'s table and below).', '',
             '| Case | Variants | Pass | Miss | Error | Info | Best result |', '|---|---|---|---|---|---|---|']
    infos = []
    for f in sorted(CASES.glob('*.py')):
        name = f.stem
        if not (root / name).is_dir():
            continue
        mod, rows = case_report(root, name)
        n = {s: sum(1 for r in rows if r.get('status') == s) for s in STATUSES}
        best = ''
        good = [r for r in rows if r.get('comparison') and r.get('status') != 'INFO']
        if good:
            r = min(good, key=lambda r: max(abs(c['error']) if c['error'] is not None else 9 for c in r['comparison']))
            best = '%s: ' % r['variant'] + ', '.join('%s %+.1f%%' % (c['quantity'], 100 * c['error']) for c in r['comparison'] if c['error'] is not None)
        lines.append('| [%s](%s/README.md) | %d | %d | %d | %d | %d | %s |' % (mod.TITLE, name, len(rows), n['PASS'], n['MISS'], n['ERROR'], n['INFO'], best))
        infos += ['* %s %s: %s' % (name, r['variant'], r['verdictReason']) for r in rows if r.get('status') == 'INFO']
    if infos:
        lines += ['', 'Shown without a verdict:'] + infos
    (root / 'RESULTS.md').write_text('\n'.join(lines) + '\n')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('case', nargs='?')
    ap.add_argument('variants', nargs='*')
    ap.add_argument('--jobs', type=int, default=4)
    ap.add_argument('--cores', type=int, default=None,
                    help='processes per run; given, it wins over a variant\'s own count (default: the variant\'s, else 4)')
    ap.add_argument('--root', default=os.environ.get('MESHER_VALIDATION_ROOT') or str(Path.home() / 'validation'),
                    help='results folder (default: $MESHER_VALIDATION_ROOT, else ~/validation)')
    ap.add_argument('--keep', action='store_true')
    ap.add_argument('--report', action='store_true')
    a = ap.parse_args()
    if a.report or not a.case:
        summary(a.root)
        print(Path(a.root, 'RESULTS.md').read_text())
        return
    mod = load_case(a.case)
    vs = [v for v in mod.VARIANTS if not a.variants or v['name'] in a.variants]
    for v in vs:
        verdict_reason(v)          # a variant without a verdict must say why, before anything is run
    # the commands run in process groups of their own (sh): when the runner is stopped (Ctrl-C, kill), they are
    # ended with it, as they were when they shared its group
    def stopped(signum, frame):
        raise SystemExit(128 + signum)
    for s_ in (signal.SIGTERM, signal.SIGHUP):
        signal.signal(s_, stopped)
    ex = ThreadPoolExecutor(max(1, a.jobs))
    try:
        results = list(ex.map(lambda v: run_variant(mod, v, a.root, a.cores if a.cores else v.get('cores', 4), a.keep), vs))
    except BaseException:
        end_all()
        ex.shutdown(wait=False, cancel_futures=True)
        raise
    ex.shutdown()
    for r in results:
        comp = ', '.join('%s %s (%+.1f%%)' % (c['quantity'], fmtv(c['value']), 100 * c['error']) for c in r.get('comparison') or [] if c['error'] is not None)
        if r.get('secondComparison'):
            comp += '; against the %s: ' % r['secondComparison']['label'] + ', '.join(
                '%+.1f%%' % (100 * c['error']) for c in r['secondComparison']['rows'] if c['error'] is not None)
        print('%-22s %-5s cells=%-8s %6.0fs  %s %s' % (r['variant'], r['status'], r.get('cells'), r['seconds'], comp, r.get('error', '')[:200]))
    summary(a.root)


if __name__ == '__main__':
    main()
