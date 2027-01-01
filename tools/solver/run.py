#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Running the solver of a case and reading its progress.

    start(case, model, bashrc, fresh=False)   write the run script, launch it detached
    status(case)                              state, times, wall-clock
    stop(case, how)                           'save' (write and end) or 'abort' (kill)
    progress(case)                            residuals, continuity, Courant number per step
    monitors(case, model)                     forces, coefficients and mass flows per step
    clear_plan(case) / clear(case)            results a fresh start removes

Everything the run writes about itself is in <case>/.solver/ (script, pid, STATUS).
"""
import bisect
import json
import math
import mmap
import os
import re
import shlex
import shutil
import signal
import subprocess
import sys
import time
from pathlib import Path

LOG = 'log.foamRun'
FILE_MODIFICATION_SKEW = 10.0        # s, OpenFOAM's default (etc/configDict, OptimisationSwitches)
TIME_DIR = re.compile(r'^\d+(\.\d+)?([eE][+-]?\d+)?$')


class RunError(Exception):
    pass


def rundir(case):
    d = Path(case) / '.solver'
    d.mkdir(exist_ok=True)
    return d


def time_dirs(case, parallel_too=True):
    """Saved result times (numbers), ascending; reconstructed ones, or the processor0 ones."""
    case = Path(case)
    out = {}
    roots = [case] + ([case / 'processor0'] if parallel_too else [])
    for root in roots:
        if root.is_dir():
            for d in root.iterdir():
                if d.is_dir() and TIME_DIR.match(d.name):
                    out.setdefault(float(d.name), d.name)
    return [out[k] for k in sorted(out)]


def pid_alive(pid):
    try:
        os.kill(pid, 0)
    except (OSError, ValueError):
        return False
    try:
        return 'Z' not in Path('/proc/%d/status' % pid).read_text().split('State:')[1].split('\n')[0]
    except (OSError, IndexError):
        return True


def read_pid(case):
    f = rundir(case) / 'pid'
    try:
        return int(f.read_text().strip())
    except (OSError, ValueError):
        return None


def running(case):
    pid = read_pid(case)
    return bool(pid and pid_alive(pid))


OLD_MESH = 'resultsOfOldMesh'


def mesh_replaced(case):
    """The case is about to be meshed again in its folder: what is saved of a run there (times, the split mesh of a parallel
    run) belongs to the mesh it had. Noted, so that no run goes on from it: with as many cores as before the solver would
    have gone on with the old mesh in the processor folders, else it broke off at the first field."""
    case = Path(case)
    times = [t for t in time_dirs(case) if float(t) != 0]
    if times or list(case.glob('processor[0-9]*')):
        (rundir(case) / OLD_MESH).write_text(json.dumps({'times': times}))


def results_of_old_mesh(case):
    """The saved times that belong to a mesh the case no longer has ([]: only its split mesh is left); None: there are none."""
    f = Path(case) / '.solver' / OLD_MESH
    if not f.exists():
        return None
    try:
        return json.loads(f.read_text()).get('times') or []
    except ValueError:
        return []


def set_aside_old_fields(case):
    """Start fields (files of 0/) that do not fit the mesh, moved to .solver/fieldsOfOldMesh -> their names. A copied case brings
    what the solver had worked out at time 0 (the wall y+); meshed again, the walls have other numbers of faces and splitting
    the mesh broke off there ("size 40978 is not equal to the given value of 53375"; a wing, 2027-01-01)."""
    case = Path(case)
    try:
        faces = {n: int(k) for n, k in re.findall(r'([^\s{}();]+)\s*\{[^{}]*?\bnFaces\s+(\d+)\s*;', (case / 'constant/polyMesh/boundary').read_text(errors='replace'))}
    except OSError:
        return []
    out = []
    for f in sorted(p for p in (case / '0').iterdir() if p.is_file() and p.stat().st_size):
        with open(f, 'rb') as h, mmap.mmap(h.fileno(), 0, access=mmap.ACCESS_READ) as raw:
            at = raw.rfind(b'boundaryField')
            for name, n in faces.items() if at >= 0 else ():
                # (the first list of values of the patch, before its closing bracket)
                q = re.compile(rb'\n\s*"?' + re.escape(name.encode()) + rb'"?\s*\{[^{}]*?\bnonuniform\s+List<\w+>\s*(\d+)\s*\(').search(raw, at)
                if q and int(q.group(1)) != n:
                    out.append(f.name)
                    break
    for name in out:
        to = rundir(case) / 'fieldsOfOldMesh'
        to.mkdir(exist_ok=True)
        os.replace(case / '0' / name, to / name)
    return out


def status(case):
    case = Path(case)
    d = rundir(case)
    st = (d / 'STATUS').read_text().strip() if (d / 'STATUS').exists() else 'NONE'
    alive = running(case)
    if st.startswith('RUNNING') and not alive:
        st = 'FAILED: the run ended without reporting (see %s)' % LOG
    times = time_dirs(case)
    out = {'state': st.split(':')[0].split()[0], 'text': st, 'running': alive, 'times': times,
           'latest': times[-1] if times else None, 'hasLog': (case / LOG).exists()}
    if out['state'] == 'FAILED':
        # the cause and the remedy of a crash the log shows (a floating-point exception in leastSquaresVectors, ...)
        here = str(Path(__file__).resolve().parent)
        if here not in sys.path:
            sys.path.insert(0, here)
        from crash_hints import crash_hint
        # (a step before the solver says in brackets which log it wrote)
        hint = next((h for h in (crash_hint(case / log) for log in re.findall(r'\((log\.[\w.]*\w)\)', st) + [LOG]) if h), '')
        if hint:
            out['hint'] = hint
            out['text'] = st + ' ' + hint
    info = d / 'run.json'
    if info.exists():
        try:
            out.update(json.loads(info.read_text()))
        except ValueError:
            pass
    # a run in stages (tools/solver/stages.py): the stage running, and the record of those finished
    if out.get('stages'):
        try:
            if alive:
                out['stage'] = json.loads((d / 'stage.json').read_text())
            out['stageRecord'] = json.loads((d / 'stages.json').read_text())
        except (OSError, ValueError):
            pass
    return out


def clear_plan(case):
    """What a fresh start removes: saved times above 0, processor folders, monitor output, logs."""
    case = Path(case)
    out = []
    for d in sorted(case.iterdir()):
        if d.is_dir() and TIME_DIR.match(d.name) and float(d.name) != 0:
            out.append(d.name)
        elif d.is_dir() and (re.match(r'^processor\d+$', d.name) or d.name == 'postProcessing'):
            out.append(d.name)
        elif d.is_file() and d.name in (LOG, 'log.decomposePar', 'log.reconstructPar', 'log.potentialFoam', 'log.setFields', 'log.fillshare', 'log.carry', 'log.formulas') \
                or d.is_file() and d.name.startswith('log.start.'):
            out.append(d.name)
    return out


def clear(case):
    if running(case):
        raise RunError('the solver is running; stop it first')
    case = Path(case)
    removed = clear_plan(case)
    (case / '.solver' / OLD_MESH).unlink(missing_ok=True)
    for name in removed:
        p = case / name
        if p.is_dir():
            shutil.rmtree(p)
        else:
            p.unlink()
    return removed


def _whole(folder):
    """Is there a saved flow in this time folder (of the case or of one of its parallel pieces)?"""
    return any(next(iter(folder.glob(q)), None) for q in ('p', 'p_rgh', '*/p', '*/p_rgh', 'T', 'D', '*/T'))


def go_on_states(case, model=None):
    """The saved states a run can go on from, ascending: joined in the case, or there in every one of its parallel
    pieces. None for a run in stages or one whose mesh is replaced on the way: those go on from the latest only."""
    case = Path(case)
    if model is not None:
        import setup as _setup
        if _setup.stage_plan(case, model) or (_setup.Ctx(case, model).moved_body and _setup.remesh_times(model)):
            return []
    pieces = [p for p in case.glob('processor[0-9]*') if p.is_dir()]
    return [t for t in time_dirs(case) if float(t) != 0
            and (_whole(case / t) or (pieces and all(_whole(p / t) for p in pieces)))]


def go_back(case, to, model=None):
    """Make the saved state `to` the latest one, so that a run goes on from it: the later states go, and the monitor
    files of the runs that started from it or later. The state itself and everything before it stay as they are.
    -> what was removed (nothing when `to` is the latest already)."""
    case = Path(case)
    if running(case):
        raise RunError('the solver is running; stop it first')
    states = go_on_states(case, model)
    name = next((t for t in states if float(t) == float(to)), None)
    if name is None:
        raise RunError('this run cannot continue from %s; it can continue from: %s' % (to, ', '.join(states) or 'its latest result only'))
    at = float(name)
    pieces = [p for p in case.glob('processor[0-9]*') if p.is_dir()]
    removed = []
    for root in [case] + pieces:
        for d in list(root.iterdir()):
            if d.is_dir() and TIME_DIR.match(d.name) and float(d.name) > at:
                shutil.rmtree(d)
                if d.name not in removed:
                    removed.append(d.name)
    if not removed:
        return []
    if pieces and not all(_whole(p / name) for p in pieces):
        for p in pieces:                        # the pieces do not have it: the joined state is split anew
            shutil.rmtree(p)
    post = case / 'postProcessing'
    for d in sorted(post.rglob('*'), reverse=True) if post.is_dir() else []:
        # (a monitor's folder has the name of the time its run started, a picture's or a cut's its own time)
        if d.is_dir() and TIME_DIR.match(d.name) and (float(d.name) > at or (float(d.name) == at and next(iter(d.glob('*.dat')), None))):
            shutil.rmtree(d)
    # the turbulence model of the last run says nothing about an earlier state: its own fields tell
    record = rundir(case) / 'run.json'
    try:
        r = json.loads(record.read_text())
        r.pop('turbulence', None)
        record.write_text(json.dumps(r))
    except (OSError, ValueError):
        pass
    with open(case / LOG, 'a') as f:
        f.write('\n# ---- going back to the saved state %s (removed: %s)\n' % (name, ', '.join(sorted(removed, key=float))))
    return sorted(removed, key=float)


SCRIPT = r'''#!/bin/bash
# written by the solver setup of the mesher GUI
cd "%(case)s" || exit 1
source "%(bashrc)s" > /dev/null 2>&1
S=.solver/STATUS
echo "RUNNING" > $S
fail() { echo "FAILED: $1" > $S; exit 1; }
%(potential)s
%(watch)s
REDECOMPOSE=%(redecompose)d
DECOMPOSE_TIMES="%(decomposetimes)s"
# (more than one pass only for a body moved by the flow whose mesh is made anew on the way, and for a run in
# stages: one pass per stage)
while true; do
%(bodywatch)s
if [ %(cores)d -gt 1 ]; then
    if [ ! -d processor0 ] || [ $REDECOMPOSE -eq 1 ]; then
        rm -rf processor[0-9]*
        decomposePar -force $DECOMPOSE_TIMES %(cellproc)s %(regions)s > log.decomposePar 2>&1 || fail "splitting the mesh for parallel (log.decomposePar)"
%(meshparts)s
    fi
%(aftersplit)s
    mpirun %(mpiroot)s -np %(cores)d %(exe)s -parallel >> %(log)s 2>&1
    rc=$?
    reconstructPar -newTimes %(cellproc)s %(regions)s > log.reconstructPar 2>&1
else
    %(exe)s >> %(log)s 2>&1
    rc=$?
fi
[ -n "$BODYWATCH" ] && kill $BODYWATCH 2>/dev/null
if [ -f .solver/remesh ] && [ $rc -eq 0 ] && [ ! -f .solver/abort ] && [ ! -f .solver/stop ]; then
    # the body has turned or travelled as far as the stretched mesh should take it: a mesh for where it is now
    cat .solver/remesh >> .solver/remeshes
    rm -f .solver/remesh
    %(remesh)s >> log.remesh 2>&1 || fail "making a mesh for the body where it has got to (log.remesh)"
    REDECOMPOSE=1
    continue
fi
%(stagenext)s
break
done
[ -n "$WATCH" ] && kill $WATCH 2>/dev/null
if [ -f .solver/abort ]; then echo "STOPPED: aborted" > $S; exit 0; fi
if [ $rc -ne 0 ]; then
    reason=$(grep -m1 -A3 "FOAM FATAL" %(log)s | sed -n 2,4p | tr '\n' ' ' | cut -c1-200)
    fail "the solver stopped with an error. ${reason}"
fi
if [ -f .solver/stagesDone ]; then
    echo "FINISHED: $(cat .solver/stagesDone)" > $S
elif [ -f .solver/steady ]; then
    echo "CONVERGED: $(cat .solver/steady)" > $S
elif grep -q "reached convergence\|SIMPLE solution converged\|PIMPLE solution converged\|solution converged" %(log)s; then
    echo "CONVERGED" > $S
elif [ -f .solver/stop ]; then
    echo "STOPPED: saved and stopped" > $S
else
    echo "FINISHED" > $S
fi
'''

# A run in stages (tools/solver/stages.py): after each pass of the solver the stage is recorded and, when another
# follows, its files are written; the script then goes round again with the latest time decomposed anew.
STAGE_NEXT = r'''if [ ! -f .solver/abort ]; then
    [ -n "$WATCH" ] && kill $WATCH 2>/dev/null
    WATCH=
    "%(python)s" "%(runpy)s" --stage-end "%(case)s" "%(bashrc)s" $rc >> .solver/stages.out 2>&1
    next=$?
    # (a Stop pressed while the stage was recorded: no next stage)
    if [ $next -eq 3 ] && [ ! -f .solver/stop ]; then
        [ -f .solver/stage_watch.sh ] && . .solver/stage_watch.sh
        REDECOMPOSE=1
        DECOMPOSE_TIMES=-latestTime
        continue
    fi
    if [ $next -ne 0 ] && [ $next -ne 3 ] && [ $rc -eq 0 ]; then fail "recording the stage or setting up the next one (.solver/stages.out)"; fi
fi'''


def physical_cores():
    try:
        out = subprocess.run(['lscpu', '-p=CORE,SOCKET'], capture_output=True, text=True).stdout
        return max(1, len({l for l in out.splitlines() if l and not l.startswith('#')}))
    except OSError:
        return os.cpu_count() or 1


def multi_region(case):
    """Does the case have solid regions beside its own mesh (conjugate heat transfer)?"""
    c = Path(case) / 'constant'
    return c.is_dir() and any((d / 'polyMesh' / 'boundary').exists() for d in c.iterdir() if d.is_dir() and d.name != 'polyMesh')


def switch_turbulence(case, model, bashrc):
    """A run that goes on: the turbulence fields of its latest time made to fit the setup's model when that is another one
    than the result was made with (setup.switch_turbulence). -> {field: source}, empty when nothing had to change."""
    import setup as _setup
    latest = max((t for t in time_dirs(case) if float(t) != 0), key=float)
    try:
        before = json.loads((rundir(case) / 'run.json').read_text()).get('turbulence')
    except (OSError, ValueError):
        before = None
    if latest not in _setup.saved_times(case):
        if before in (None, model['physics'].get('turbulence')):
            return {}                       # saved in pieces only, and no sign of another model: goes on from the pieces
        import sys as _sys
        _sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'post'))
        import fields as _fields
        _fields.join_time(case, latest, bashrc)
    try:
        return _setup.switch_turbulence(case, model, before)
    except _setup.SetupError as e:
        raise RunError(str(e))


def free_stream_potential(case):
    """0/Phi, the velocity potential that potentialFoam starts from, for a case with a free stream around it -> written or not.

    potentialFoam itself holds the potential at 0 wherever the pressure condition may fix a value, and freestreamPressure
    counts as one: around a body in a free stream that is the whole outer boundary, nothing drives the flow, and the start was
    still air (a wing in a stream of 68 m/s: 2 m/s everywhere, and the run blew up within 8 iterations; 2026-12-31). With a zero
    gradient there the velocity of the free stream goes in and out. It takes a 0/Phi that is there with its conditions. Without
    another opening the potential needs a reference cell then: potentialFlow/PhiRefCell, written by the setup."""
    (case / '0/Phi').unlink(missing_ok=True)
    try:
        p, control = (case / '0/p').read_bytes(), (case / 'system/fvSolution').read_text()
    except OSError:
        return False
    unit = re.search(rb'\bdimensions\s*\[\s*(\S+)', p)
    p = p[p.rfind(b'boundaryField'):] if b'boundaryField' in p else b''
    if b'freestreamPressure' not in p or not unit or unit.group(1) != b'0' or 'PhiRefCell' not in control:
        return False                            # (no free stream; a pressure in Pa, of a gas; an fvSolution made by hand)
    out = ''
    for name, entry in re.findall(r'([^\s{};]+)\s*\{([^{}]*)\}', p[len(b'boundaryField'):].decode('latin-1').lstrip().lstrip('{')):
        kind = re.search(r'\btype\s+(\w+)\s*;', entry)
        kind = kind.group(1) if kind else ''
        if kind in ('freestreamPressure', 'zeroGradient', 'fixedFluxPressure', 'fixedFluxExtrapolatedPressure'):
            entry = ' type zeroGradient; '
        elif not re.match('symmetry|empty|wedge|cyclic|nonConformal|processor', kind):
            entry = ' type fixedValue; value uniform 0; '
        out += '    %s {%s}\n' % (name, entry)
    (case / '0/Phi').write_text('FoamFile\n{\n    format ascii;\n    class volScalarField;\n    object Phi;\n}\n'
                                'dimensions [0 2 -1 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n%s}\n' % out)
    return True


def start(case, model, bashrc, fresh=False, mesh=None):
    """Launch the run. The case files must have been written. fresh removes earlier results first. mesh: what is known
    against the mesh (mesh_verdict.launch_warning), written into the log and the record of the run."""
    case = Path(case)
    if model.get('keep'):
        import asis                             # a case set up by hand or by a tutorial: run as it is
        if fresh:
            clear(case)
        return asis.start(case, model, bashrc, mesh)
    if running(case):
        raise RunError('the solver is already running on this case')
    if not (case / 'system' / 'controlDict').exists() or not (case / '0').is_dir():
        raise RunError('write the case files first')
    if fresh:
        clear(case)
    d = rundir(case)
    for f in ('abort', 'stop', 'steady', 'remesh', 'stagesDone', 'stage.json') + (() if [t for t in time_dirs(case) if float(t) != 0] else ('remeshes',)):
        if (d / f).exists():
            (d / f).unlink()
    continuing = bool([t for t in time_dirs(case) if float(t) != 0])
    aside = [] if continuing else set_aside_old_fields(case)
    switched = switch_turbulence(case, model, bashrc) if continuing else {}
    # a steady run in stages (a staged start, a sweep): the files of its first stage; the run script goes through
    # the rest (tools/solver/stages.py)
    import setup as _setup
    plan = _setup.stage_plan(case, model)
    if plan:
        import stages as _stages
        model = _stages.begin(case, model, bashrc)
    cores = max(1, int(model['run']['cores']))
    # a steady run is watched: it ends when the monitored values have stopped changing (watch_steady)
    watch = steady_watch_command(case, bashrc, model)
    # a continued run must not stop at once on an old "write now"
    set_control(case, bashrc, 'stopAt', 'endTime')
    potential = aftersplit = ''
    vof = model['physics'].get('flow') == 'vof'
    started_from = {}
    if not continuing:
        # setFields, potentialFoam and a start from another case write over the fields in 0/: copies of those a person made
        import casefiles
        known = casefiles.record(case) or {}
        casefiles.keep_before(case, [n for n in casefiles.listing_names(case) if n.startswith('0/') and not casefiles.untouched(case, n, known)],
                              why='Run: the start values')
    if not continuing and model['initial'].get('fromCase') and hasattr(_setup, 'start_from_case'):
        # the flow of another case's latest result (on the same mesh) as the start, with this setup's boundaries
        try:
            started_from = _setup.start_from_case(case, model)
        except _setup.SetupError as e:
            raise RunError(str(e))
    carried = '' if continuing or started_from else str(model['initial'].get('fromCase') or '')
    if carried and (vof or multi_region(case)):
        raise RunError('a case with two fluids or solid regions can only be initialised from a result on the same mesh; %s has a different mesh' % carried)
    if carried:
        # from another mesh: each cell takes the values of the nearest one there, before the mesh is split
        potential = '"%s" -B "%s" "%s" %s > log.carry 2>&1 || fail "taking over the flow of %s (log.carry)"' % (
            sys.executable, Path(__file__).resolve().parent / 'carry.py', case, shlex.quote(str(case.parent / carried)),
            re.sub(r'[^\w .+-]', '_', carried))
    elif model['initial'].get('potentialFlow') and not continuing and not vof and not started_from:
        failed = ' > log.potentialFoam 2>&1 || fail "the potential-flow start (log.potentialFoam)"'
        frame = model['physics'].get('rotation') and model['physics'].get('rotationMethod', 'frame') == 'frame'
        free = free_stream_potential(case)
        if free:
            failed += '; rm -f 0/Phi processor[0-9]*/0/Phi'
        if (frame or free) and cores > 1:
            # a rotor in its frame, a body in a free stream: solved on all cores once the mesh is split, the velocity alone (the
            # pressure of a potential flow at sharp blade edges, -writep, is no start: a thrust of -362,000 N on a 250 N propeller)
            aftersplit = 'if [ -n "$POTENTIAL" ]; then mpirun %(mpiroot)s -np %(cores)d potentialFoam -parallel' + failed + '; POTENTIAL=; fi'
            potential = 'POTENTIAL=1'
        else:
            potential = 'potentialFoam' + ('' if frame or free else ' -writep') + failed
    # the cells that the surface of a liquid cuts take their share of it (setFields fills whole cells; where this cannot
    # be done the run starts with those)
    shares = '"%s" -B "%s" "%s" > log.fillshare 2>&1 || true' % (sys.executable, Path(__file__).resolve().parent / 'fillshare.py', case)
    if vof and not continuing and (case / 'system' / 'setFieldsDict').exists():
        # two fluids: where each is at the start (system/setFieldsDict), put into the fields of time 0 before the mesh
        # is split for a parallel run; a run that goes on from saved results keeps them
        potential = 'setFields > log.setFields 2>&1 || fail "placing the two fluids at the start (log.setFields)"\n' + shares
    if not continuing:
        # what the modules of tools/solver/physics need done before the first step: [(command, what it does)]
        for command, what in _setup.px.gather_list(_setup.Ctx(case, model), 'commands'):
            log = 'log.start.' + Path(command.split()[0]).name
            potential += '\n%s > %s 2>&1 || fail "%s (%s)"' % (command, log, what, log)
            if command == 'setFields':
                potential += '\n' + shares
    if not continuing:
        # start values by shape, and values that vary in space (tools/solver/extras.py)
        import extras as _extras
        potential = '\n'.join(q for q in (potential, _extras.prerun(case, model, started=bool(started_from))) if q)
    if started_from:
        casefiles.mark(case)
    if potential:
        # the fields the setup wrote are its own still, with the start values in them
        potential += '\n"%s" -B "%s" mark "%s"' % (sys.executable, Path(__file__).resolve().parent / 'casefiles.py', case)
    n_proc = len(list(case.glob('processor[0-9]*')))
    bodywatch, remesh = body_watch_commands(case, bashrc, model)
    # a body moved as prescribed whose mesh is replaced on the way: the meshes it switches to are split for the
    # parallel run as well, and the pieces are joined by the record of which cell went where (as OpenFOAM's
    # own example of the mesh-to-mesh mapping does)
    swaps = [_setup.time_name(t) for t in _setup.remesh_times(model)] if _setup.Ctx(case, model).moved_body else []
    meshparts = ('        for t in %s; do decomposePar -mesh $t > log.decomposePar.$t 2>&1 || fail "splitting the mesh for time $t for parallel (log.decomposePar.$t)"; done'
                 % ' '.join(swaps)) if swaps else ''
    # Open MPI counts physical cores as slots; above that, use the hardware threads
    mpiroot = ('--allow-run-as-root ' if os.geteuid() == 0 else '') + ('--use-hwthread-cpus' if cores > physical_cores() else '')
    script = SCRIPT % {
        'aftersplit': aftersplit % {'mpiroot': mpiroot, 'cores': cores} if aftersplit else '', 'case': case, 'bashrc': bashrc, 'cores': cores, 'log': LOG, 'potential': potential, 'watch': watch,
        'bodywatch': bodywatch, 'remesh': remesh, 'cellproc': '-cellProc' if swaps else '', 'meshparts': meshparts,
        # (a run in stages: the first stage's boundary values are in the case's latest time, decomposed anew)
        # (with another turbulence model: its fields are in the joined latest time)
        'redecompose': int(n_proc != cores or not continuing or bool(plan) or bool(switched)),
        'decomposetimes': '-latestTime' if plan or switched else '',
        'stagenext': STAGE_NEXT % {'python': sys.executable, 'runpy': Path(__file__).resolve(), 'case': case, 'bashrc': bashrc}
                     if plan else '',
        # with solid regions beside the fluid: one solver per region, every region split and joined
        'exe': 'foamMultiRun' if multi_region(case) else 'foamRun', 'regions': '-allRegions' if multi_region(case) else '',
        'mpiroot': mpiroot,
    }
    (d / 'run.sh').write_text(script)
    (d / 'run.sh').chmod(0o755)
    with open(case / LOG, 'a') as f:
        f.write('\n# ---- run started %s (%d core%s%s)\n' % (time.strftime('%Y-%m-%d %H:%M:%S'), cores, '' if cores == 1 else 's',
                                                    ', continuing' if continuing else ''))
        if mesh:
            f.write('# ---- on a mesh that did not pass its checks: %s. %s\n' % (mesh['verdict'], mesh['text']))
        if aside:
            f.write('# ---- of another mesh, set aside (.solver/fieldsOfOldMesh): %s\n' % ', '.join('0/' + n for n in aside))
        if switched:
            f.write('# ---- going on with the turbulence model %s (%s)\n' % (model['physics']['turbulence'],
                                                                         ', '.join('%s from %s' % q for q in switched.items())))
        if started_from:
            f.write('# ---- starting from the flow of %s (%s)\n' % (model['initial'].get('fromCase'), ', '.join(sorted(started_from))))
        if carried:
            f.write('# ---- starting from the flow of %s, on another mesh (log.carry)\n' % carried)
    (d / 'STATUS').write_text('RUNNING\n')
    p = subprocess.Popen(['setsid', 'bash', str(d / 'run.sh')], stdin=subprocess.DEVNULL,
                         stdout=open(d / 'run.out', 'w'), stderr=subprocess.STDOUT, cwd=str(case))
    (d / 'pid').write_text('%d\n' % p.pid)
    (d / 'run.json').write_text(json.dumps({'started': time.time(), 'cores': cores, 'continued': continuing, 'stages': len(plan),
                                           'turbulence': model['physics'].get('turbulence'),
                                           **({'mesh': mesh['verdict']} if mesh else {})}))
    return status(case)


def set_control(case, bashrc, key, value, force=False):
    """Change one controlDict entry in place (the solver re-reads the file while it runs). force: write and move the
    time stamp also when the entry has that value already (a second Stop)."""
    f = Path(case) / 'system' / 'controlDict'
    text = f.read_text(errors='surrogateescape')
    new, n = re.subn(r'(^\s*%s\s+)[^;]*;' % re.escape(key), lambda m: m.group(1) + str(value) + ';', text, count=1, flags=re.M)
    if n and (new != text or force):
        before = f.stat().st_mtime
        import casefiles
        with casefiles.machine_edit(case, 'system/controlDict', 'Run: %s %s' % (key, value)):
            f.write_text(new, errors='surrogateescape')
        # OpenFOAM sees a file as changed only when its time stamp is more than fileModificationSkew (10 s)
        # past the stamp it read: a change within 10 s of the last write (a Stop soon after the start, which
        # writes this file) was never seen and the run went on. The stamp is moved past that window.
        # (a second more: it compares whole seconds, and a change 10.4 s later could count as 10)
        if f.stat().st_mtime < before + FILE_MODIFICATION_SKEW + 1:
            t = before + FILE_MODIFICATION_SKEW + 1
            os.utime(f, (t, t))
    return bool(n)


RESTAMP_AFTER = (20.0, 45.0, 90.0)      # s after a Stop: the stop written again while the solver still runs


def stop(case, bashrc, how='save'):
    case = Path(case)
    if not running(case):
        raise RunError('the solver is not running')
    d = rundir(case)
    if how == 'save':
        (d / 'stop').write_text('1\n')
        set_control(case, bashrc, 'stopAt', 'writeNow', force=True)
        # A solver that starts reading its controlDict after the Stop (the next point of a sweep starting, the
        # mesh being split) takes "writeNow" as its setting and runs on: OpenFOAM acts on it only when the file
        # changes (G42). The stop is written again, its stamp moved on, while the run lasts.
        subprocess.Popen([sys.executable, str(Path(__file__).resolve()), '--restamp', str(case), str(bashrc)],
                         stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, start_new_session=True)
        return 'the solver saves the current state and stops'
    (d / 'abort').write_text('1\n')
    pid = read_pid(case)
    try:
        os.killpg(os.getpgid(pid), signal.SIGTERM)
    except OSError:
        pass
    # the run script is killed with its solver and cannot say so itself: the status is written here (it said
    # RUNNING after an abort)
    for _ in range(50):
        if not pid or not pid_alive(pid):
            break
        time.sleep(0.1)
    (d / 'STATUS').write_text('STOPPED: aborted\n')
    return 'the solver was stopped'


def restamp(case, bashrc, delays=RESTAMP_AFTER):
    """After a Stop (in the background): while the solver runs and the stop stands, write it again at each delay."""
    case = Path(case)
    t0 = time.time()
    for delay in delays:
        time.sleep(max(0.0, t0 + delay - time.time()))
        if not running(case) or not (rundir(case) / 'stop').exists():
            return
        set_control(case, bashrc, 'stopAt', 'writeNow', force=True)


# ------------------------------- a body moved by the flow: a new mesh before the old gives out --
def mesher_build(bashrc):
    """The mesher build that makes a new mesh during a run under the OpenFOAM of bashrc: the one MESHER_BUILD names
    (the build the GUI and the tools are using) when it is made for that version, else <repo>/build-of<version>, else
    <repo>/build. (A checkout without builds of its own, such as a git worktree, has only MESHER_BUILD.)"""
    def version(text):
        m = re.search(r'openfoam[-_]?(\d+)', str(text), re.I)
        return m.group(1) if m else None
    v = version(bashrc)
    repo = Path(__file__).resolve().parents[2]
    for b in ([Path(os.environ['MESHER_BUILD'])] if os.environ.get('MESHER_BUILD') else []) + \
             ([repo / ('build-of' + v)] if v else []) + [repo / 'build']:
        if not (b / 'bin' / 'cartesianMesh').exists():
            continue
        f = b / 'openfoam_bashrc'
        bv = version(f.read_text()) if f.exists() else None
        if v is None or bv is None or bv == v:
            return b
    return repo / 'build'


def body_watch_commands(case, bashrc, model):
    """For a body moved by the flow whose mesh is to be made anew on the way: the shell lines that start its
    watcher beside the solver (kill $BODYWATCH when the solver has ended), and the command that makes the mesh for
    the body's new place and sets the case to go on. ('', 'true') where that does not apply."""
    import setup
    ctx = setup.Ctx(case, model)
    ph = ctx.ph
    if not ctx.body or not ph.get('bodyRemesh', True) or not (Path(case) / 'system' / 'meshDict').exists():
        return '', 'true'
    # (the watcher takes the limits anew at the start of each pass, from the distances the setup wrote last:
    # body_limits_now; these are the ones for the mesh as it is now, and for a case without that information)
    angle, travel = setup.body_remesh_limits(ph, setup.body_band(ctx))
    build = mesher_build(bashrc)
    here = Path(__file__).resolve().parent
    watch = ('"%s" "%s" --watch-body "%s" "%s" $$ %g %g > .solver/bodywatch.out 2>&1 &\nBODYWATCH=$!'
             % (sys.executable, here / 'run.py', case, bashrc, angle, travel))
    remesh = ('"%s" "%s" continue "%s" --build "%s" --threads %d'
              % (sys.executable, here / 'remesh.py', case, build, max(1, int(model['run']['cores']))))
    return watch, remesh


def body_place(case, since=0):
    """How far the body has turned (degrees) and travelled (m) since the mesh was made, from the mover's last
    report in the log. since: only what the log holds from that byte on (the reports of an earlier pass are about
    an earlier mesh). None before the first report."""
    import remesh
    import numpy as np
    f = Path(case) / LOG
    if not f.exists():
        return None
    with open(f, 'rb') as h:
        h.seek(0, 2)
        h.seek(max(since, h.tell() - 60000))
        tail = h.read().decode('utf-8', 'replace')
    c = re.findall(r'Centre of rotation: \(([^)]*)\)', tail)
    q = re.findall(r'Orientation: \(([^)]*)\)', tail)
    t = re.findall(r'^Time = ([\d.eE+-]+)', tail, re.M)
    if not c or not q or len(q[-1].split()) != 9:
        return None
    c0, q0 = remesh.mover_start(case)
    turn = np.array(q[-1].split(), float).reshape(3, 3) @ q0.T
    angle = float(np.degrees(np.arccos(max(-1.0, min(1.0, (np.trace(turn) - 1) / 2)))))
    return {'angle': angle, 'travel': float(np.linalg.norm(np.array(c[-1].split(), float) - c0)), 'time': float(t[-1]) if t else None}


def body_limits_now(case, angle, travel):
    """The limits of turning (degrees) and travel (m) for the mesh the solver runs on now. The band round the body
    is drawn in at each new mesh where another boundary is near (setup.body_band), and both limits follow it
    (setup.body_remesh_limits), so they change on the way: they are taken from the distances in
    constant/dynamicMeshDict, which the setup has just written for this mesh, and the case's saved setup. Where
    those cannot be read: the limits given."""
    try:
        import setup
        text = setup.strip_comments((Path(case) / 'constant' / 'dynamicMeshDict').read_text(errors='replace'))
        band = {k: float(re.search(r'^\s*%sDistance\s+([-+\d.eE]+)\s*;' % k, text, re.M).group(1)) for k in ('inner', 'outer')}
        ph = setup.load(case)['physics']
        if not ph.get('bodyMotion') or not 0 < float(ph.get('bodyInner', 0) or 0) < float(ph.get('bodyOuter', 0) or 0):
            return angle, travel                     # no saved setup of the body: the limits given
        a_now, t_now = setup.body_remesh_limits(ph, band)
        return (a_now if a_now > 0 else angle), (t_now if t_now > 0 else travel)
    except Exception:
        return angle, travel


def body_remesh_share(at, angle, travel):
    """How much of what the mesh round a moved body can take is used up at the place `at` (body_place): the turning
    and the travel since the mesh was made, each as a share of its limit (0: no limit), added as squares. The band
    between the body and the rest has to carry both at once: near both limits together it gives out (measured on
    the free flap of tests/solver/remesh/body_flow.py --free, 26 degrees with 0.147 m of the 25 and 0.135 allowed:
    Courant number 6), so either limit alone is the most the body may do while the other is at rest. 1 or more: a
    new mesh is due."""
    return math.hypot(at['angle'] / angle if angle > 0 else 0.0, at['travel'] / travel if travel > 0 else 0.0)


def watch_body(case, bashrc, pid, angle, travel, every=0.25):
    """Beside the solver of a body moved by the flow: when the body has turned by more than angle (degrees) or
    travelled more than travel (m) since the mesh was made, or done a share of each that comes to as much together
    (body_remesh_share), have the solver save its state and stop, and leave the reason in .solver/remesh; the run script then makes a mesh for the body's new place and starts the solver
    again. Ends with the process pid (the script), or when it has asked for the stop.
    every: seconds between looks at the log. A small case does a time step in a few tenths of a second; looking once
    a second, the watcher saw the limit 3 steps late, and in a band drawn in near another boundary (travel limit
    0.048 m, 0.003 m a step) that was the share of 1.21 at which the band had already folded (body_flow.py --free,
    OpenFOAM 14). The look reads the last 60 kB of the log."""
    case = Path(case)
    d = rundir(case)
    since = (case / LOG).stat().st_size if (case / LOG).exists() else 0      # what the solver of this pass writes
    given = travel
    given_angle = angle
    angle, travel = body_limits_now(case, angle, travel)
    print('remeshing limits for this pass: %g degrees, %g m%s' % (angle, travel, '' if (angle, travel) == (given_angle, given) else
                                                          ' (reduced by a nearby boundary on this mesh; %g degrees, %g m specified)' % (given_angle, given)), flush=True)
    while pid_alive(pid):
        time.sleep(every)
        if (d / 'stop').exists() or (d / 'abort').exists():
            return
        try:
            at = body_place(case, since)
        except Exception:                           # the log half written, the dictionary being rewritten: next time
            continue
        if at is None:
            continue
        if body_remesh_share(at, angle, travel) > 1.0:
            (d / 'remesh').write_text('at %s s the body had rotated by %.3g degrees and moved by %.3g m since its mesh was generated (limits %g degrees, %g m, combined)\n'
                                      % ('%g' % at['time'] if at['time'] is not None else '?', at['angle'], at['travel'], angle, travel))
            control = case / 'system' / 'controlDict'
            try:
                read_at = control.stat().st_mtime         # the file's time when the solver read it
            except OSError:
                read_at = 0.0
            set_control(case, bashrc, 'stopAt', 'writeNow')
            # OpenFOAM takes a file as changed only when its time is more than fileModificationSkew (10 s) past the
            # time it had when the solver read it. A pass shorter than that after the case was written (frequent new
            # meshes, as where the band is drawn in near another boundary) saw the stop up to 12 steps late, the body
            # beyond its limits, and the band folded (tests/solver/remesh/body_flow.py --free and --travel).
            # set_control puts the file's time that far past; it is kept there, and moving, until the solver has
            # ended (the run script then ends this watcher).
            ahead = read_at + FILE_MODIFICATION_SKEW + 1.0
            while True:
                try:
                    now = max(time.time(), ahead)
                    os.utime(control, (now, now))
                except OSError:
                    return
                if not pid_alive(pid):
                    return
                time.sleep(3.0)
                if (d / 'stop').exists() or (d / 'abort').exists() or not (d / 'remesh').exists():
                    return


# -------------------------------------------------- a steady run that has settled --
STEADY_COEFFICIENT = {'lift': 1e-4, 'drag': 1e-5}     # run.steadyLift, run.steadyDrag: absolute coefficient changes


def steady_state(mon, window, band_percent, flow_is_result=False, since=None, coefficient_tolerance=None):
    """Have the monitored values stopped changing?

    mon: what monitors() gives. Each series is looked at over its last `window` iterations: its largest
    minus its smallest value there, as a share of the size of the quantity (the whole force for a force
    component; for a moment component the whole moment, or the force times the reference length where
    that is larger: about a point of symmetry the moment is rounding noise and would never be steady
    against itself; the spread between the monitored patches or the
    range the series has covered since the start for a pressure or a temperature, the largest flow for a
    flow). -> {'steady', 'physical' (a force, pressure, temperature or heat monitor exists), 'iteration',
    'worst': (name, change in percent), 'text'}. The flow through the open boundaries is checked too. With
    a given inflow (a velocity, a mass flow, a far field) it is steady from the first iteration and is
    not enough by itself; where the flow is driven by pressures it is a result like a force
    (flow_is_result). since: the iteration the run started from; what was monitored before it (an earlier run
    that this one continues with other settings) is not looked at.

    The total force with reference values (dynamic pressure and area: the force coefficients) is judged per
    coefficient instead: drag, lift, side force and the three moment coefficients, each steady when its change is
    within band_percent of its own value or within an absolute change (coefficient_tolerance {'lift', 'drag'}; the
    lift's for the side force and the moments too; default STEADY_COEFFICIENT). Measured against the whole force, a
    lift that is nearly zero (a symmetric section at 0 degrees) had to settle to a share of the drag and never did
    (NACA 0012 study, G30)."""
    series = []                                    # (name, values, size, absolute tolerance)
    tol = dict(STEADY_COEFFICIENT, **(coefficient_tolerance or {}))

    def tail(t, v):
        if since is not None:
            k0 = 0
            while k0 < len(t) and t[k0] <= since:
                k0 += 1
            t, v = t[k0:], v[k0:]
        if len(t) < 3 or t[-1] - t[0] < 2 * window:
            return None
        k = len(t) - 1
        while k > 0 and t[k - 1] >= t[-1] - window:
            k -= 1
        return v[k:]

    physical, short = False, False
    total = mon.get('forces')
    length = float(total.get('referenceLength', 1.0)) if total else 1.0
    qa = coefficient_scale(total)
    if qa and total.get('time'):
        physical = True
        t = total['time']
        names = ('drag', 'lift', 'side force', 'moment x', 'moment y', 'moment z')
        coefs = [tail(t, values) for values in coefficient_series(total, qa, length)]
        if any(w is None for w in coefs):
            short = True
        else:
            # each against its own size or that of the whole force (as without reference values: a small component
            # beside a large one does not block), the drag of a body in a far field against its own size only; each
            # also within the absolute change
            whole = max(math.sqrt(a * a + b * b + c * c) for a, b, c in zip(*coefs[:3]))
            for name, w in zip(names, coefs):
                own = max(abs(x) for x in w)
                series.append(('%s coefficient' % name, w, own if (name == 'drag' and tol.get('external')) else max(own, whole), tol['drag' if name == 'drag' else 'lift']))
    for f, label in ([] if qa else [(total, '')]) + [(g, ' on ' + str(g.get('name'))) for g in mon.get('forceGroups') or []]:
        if not (f and f.get('time')):
            continue
        physical = True
        t = f['time']
        force = 0.0
        for comps, name in ((('Fx', 'Fy', 'Fz'), 'force'), (('Mx', 'My', 'Mz'), 'moment')):
            tails = [tail(t, f[c]) for c in comps]
            if tails[0] is None:
                short = True
                continue
            size = max(math.sqrt(sum(x * x for x in xs)) for xs in zip(*tails))
            if name == 'force':
                force = size
            else:
                size = max(size, force * length)
            for c, w in zip(comps, tails):
                series.append(('%s %s%s' % (name, c[1], label), w, size))
    for c in mon.get('custom') or []:
        # a monitored value: its change against the range it has covered since the start
        for q in c.get('series') or []:
            if not q.get('y'):
                continue
            physical = True
            w = tail(q['time'], q['y'])
            if w is None:
                short = True
                continue
            series.append(('%s (%s)' % (c.get('name'), c.get('what')), w, max(max(q['y']) - min(q['y']), 1e-9 * max(abs(x) for x in q['y']))))
    for key, field, name in (('pressures', 'p', 'pressure on'), ('temperatures', 'T', 'temperature of')):
        group = mon.get(key) or {}
        latest = [g[field][-1] for g in group.values() if g.get(field)]
        spread = (max(latest) - min(latest)) if len(latest) > 1 else 0.0
        for patch, g in group.items():
            if not g.get(field):
                continue
            physical = True
            w = tail(g['time'], g[field])
            if w is None:
                short = True
                continue
            series.append(('%s %s' % (name, patch), w, max(spread, max(g[field]) - min(g[field]))))
    for patch, g in (mon.get('heat') or {}).items():
        if not g.get('Q'):
            continue
        physical = True
        w = tail(g['time'], g['Q'])
        if w is None:
            short = True
            continue
        series.append(('heat flow rate through %s' % patch, w, max(abs(x) for x in w)))
    flows = mon.get('flows') or {}
    tails = {p: tail(g['time'], g['massFlow']) for p, g in flows.items() if g.get('massFlow')}
    if tails and flow_is_result:
        physical = True
        if any(w is None for w in tails.values()):
            short = True
    # a flow the boundaries set says nothing about the run (above), and through a far field it is the net of what
    # comes in and goes out across the same patch: about 1e-8 of noise that never "settles" against its own size,
    # so it kept every far-field run (the NACA 0012 sweep and study) from its steady stop. Only a flow that is a
    # result is judged.
    if tails and flow_is_result and all(w is not None for w in tails.values()):
        size = max(max(abs(x) for x in w) for w in tails.values())
        for p, w in tails.items():
            series.append(('mass flow rate through %s' % p, w, size))
    out = {'steady': False, 'physical': physical, 'worst': None, 'text': ''}
    if not physical or short or not series:
        return out
    judged = []                                    # (name, change in percent of its size, within tolerance)
    for e in series:
        n, w, s = e[:3]
        change = max(w) - min(w)
        percent = 100.0 * change / s if s > 0 else 0.0
        judged.append((n, percent, percent <= band_percent or change <= (e[3] if len(e) > 3 else 0.0)))
    moving = [j for j in judged if not j[2]]
    worst = max(moving or judged, key=lambda x: x[1])
    out['worst'] = (worst[0], worst[1])
    out['steady'] = not moving
    return out


def coefficient_scale(forces):
    """The dynamic pressure times the reference area of the total force (what monitors() gives), or None where the
    setup has no usable reference values."""
    if not forces or forces.get('referenceIssue'):
        return None
    try:
        q = 0.5 * float(forces['density']) * float(forces['referenceSpeed']) ** 2 * float(forces['referenceArea'])
    except (KeyError, TypeError, ValueError):
        return None
    return q if q > 0 and math.isfinite(q) else None


def coefficient_series(forces, qa, length):
    """[drag, lift, side force, moment x, moment y, moment z] coefficient series of the total force: drag and lift
    as monitors() split them (its Cd, Cl), the side force across both, the moments about the force origin over q A L."""
    cd = forces.get('Cd') or [d / qa for d in forces.get('drag') or []]
    cl = forces.get('Cl') or [x / qa for x in forces.get('lift') or []]
    side = []
    for fx, fy, fz, d, l in zip(forces['Fx'], forces['Fy'], forces['Fz'], forces.get('drag') or cd, forces.get('lift') or cl):
        side.append(math.sqrt(max(fx * fx + fy * fy + fz * fz - d * d - l * l, 0.0)) / qa)
    ml = qa * max(length, 1e-30)
    return [cd, cl, side] + [[m / ml for m in forces[k]] for k in ('Mx', 'My', 'Mz')]


def steady_tolerances(model):
    """{'lift', 'drag', 'external'}: the absolute coefficient changes the steady test accepts (run.steadyLift,
    run.steadyDrag), and whether the drag is the force the run is about (a body in a far field): judged then against
    its own size, not against the whole force (in a duct the 'drag' along x may be a small part of it)."""
    run = (model or {}).get('run') or {}
    out = dict(STEADY_COEFFICIENT)
    out['external'] = any(b.get('role') == 'farField' for b in ((model or {}).get('boundaries') or {}).values())
    for key, name in (('lift', 'steadyLift'), ('drag', 'steadyDrag')):
        try:
            v = float(run.get(name, out[key]))
            if v >= 0 and math.isfinite(v):
                out[key] = v
        except (TypeError, ValueError):
            pass
    return out


def steady_watch_command(case, bashrc, model):
    """The shell lines that start the watcher of a steady run beside its solver (it ends with the shell
    that started it; kill $WATCH when the solver has ended), or '' where the run is not to be watched."""
    from setup import pseudo_ramp
    from automatic import steady_test
    run = model['run']
    if model['physics'].get('time') not in ('steady', 'pseudo'):
        return ''
    window, band = steady_test(case, model) if run.get('steadyStop', True) else (0, 0.05)
    ramp = pseudo_ramp(model)
    if not window and not ramp and not settled_at(case, model):
        return ''
    rundir(case)
    return ('rm -f .solver/steady .solver/pseudoRamp\n"%s" "%s" --watch-steady "%s" "%s" %d %g $$ %s > .solver/watch.out 2>&1 &\nWATCH=$!'
            % (sys.executable, Path(__file__).resolve(), case, bashrc, window, band,
               ('%d %g %g' % ramp) if ramp else '0 0 0'))


def settled_at(case, model):
    """{field: first residual} below which a steady run of a kind of physics is done, where the module says so
    (tools/solver/physics, settled): the solver has no stop of its own then, or one that leaves results out."""
    import setup
    ctx = setup.Ctx(case, model)
    return (setup.px.ask(ctx, 'settled') or {}) if ctx.physics else {}


def residuals_below(case, targets, since):
    """The iteration at which every named field was solved with a first residual below its target, or None."""
    p = progress(case)
    if not p['time'] or p['time'][-1] - (since or 0) < 5:
        return None
    for name, limit in targets.items():
        now = [r[-1] if len(r) > 1 and r[-1] is not None else r[-2] if len(r) > 1 else None for f, r in p['residuals'].items()
               if re.fullmatch(re.escape(name) + '[xyz]?', f)]
        if not now or any(x is None or x > limit for x in now):
            return None
    return p['time'][-1]


def last_iteration(case):
    """The last 'Time = N' of the solver's log (None before the first)."""
    try:
        with open(Path(case) / LOG, 'rb') as f:
            f.seek(0, 2)
            f.seek(max(0, f.tell() - 20000))
            found = re.findall(rb'^\s*Time = ([\d.eE+-]+)s?\s*$', f.read(), re.M)
        return float(found[-1]) if found else None
    except OSError:
        return None


def flow_is_a_result(model):
    """Is the flow through the open boundaries something the run has to find (driven by pressures), so that its
    settling counts for the steady stop? Not where a boundary sets the flow rate: a velocity or mass-flow inlet, a
    far field, or a supersonic inlet (velocity, pressure and temperature given: the flow rate with them). There
    the flow is steady from the first iteration and says nothing."""
    fixed = ('velocityInlet', 'massFlowInlet', 'farField', 'supersonicInlet')
    return not any(b.get('role') in fixed for b in (model.get('boundaries') or {}).values())


def steady_since(since, model):
    """The iteration the steady test looks from: `since` (where this run started), or the end of the gentle start's
    rotation ramp where that is later (setup.rotation_ramp: the frame's speed is still rising before it). The test
    wants twice its window after it, so the earliest steady end is the ramp's end plus twice the window."""
    import setup
    hold = setup.rotation_ramp(model)
    return float(hold) if hold and (since is None or since < hold) else since


def watch_steady(case, bashrc, window, band_percent, pid, ramp=None, every=5.0):
    """Beside a running steady solver. (1) When the monitored values have stopped changing, have the solver
    save its state and stop, and leave the reason in .solver/steady (window 0: not watched). (2) A run
    marching in pseudo time: ramp = (iterations, Courant number at the start, after it): once the run has
    done that many iterations, write the larger number into fvSolution, which the solver reads again
    (.solver/pseudoRamp says when). Started by the run script; ends with the process `pid` (that script)."""
    import setup
    case = Path(case)
    d = rundir(case)
    model = setup.load(case)
    flow_is_result = flow_is_a_result(model)
    # the time this run starts from: a run that continues an earlier one (other settings, the next stage of a
    # validation run) is judged on its own iterations only, not stopped at once on the steady end of the last
    starts = [float(t) for t in time_dirs(case)]
    since = steady_since(max(starts) if starts else None, model)
    first = None
    targets = settled_at(case, model)
    while pid_alive(pid):
        time.sleep(every)
        if (d / 'stop').exists() or (d / 'abort').exists():
            return
        if ramp:
            it = last_iteration(case)
            if it is not None and first is None:
                first = it
            if it is not None and it - first >= ramp[0]:
                f = case / 'system' / 'fvSolution'
                text = f.read_text()
                new, n = re.subn(r'(^\s*maxCo\s+)[^;]*;', lambda m_: m_.group(1) + ('%g' % ramp[2]) + ';', text, count=1, flags=re.M)
                if n and new != text:
                    import casefiles
                    with casefiles.machine_edit(case, 'system/fvSolution'):
                        f.write_text(new)
                    (d / 'pseudoRamp').write_text('the pseudo-time Courant number was raised from %g to %g at iteration %g\n' % (ramp[1], ramp[2], it))
                ramp = None
        done = residuals_below(case, targets, since) if targets else None
        if done is not None:
            (d / 'steady').write_text('the initial residuals are below their target (%s) at iteration %g\n' % (', '.join('%s %g' % x for x in targets.items()), done))
            set_control(case, bashrc, 'stopAt', 'writeNow')
            return
        if not window:
            continue
        try:
            mon = monitors(case, model, max_points=None)
        except Exception:                           # a file half written: next time
            continue
        st = steady_state(mon, window, band_percent, flow_is_result, since, steady_tolerances(model))
        if st['steady']:
            f = mon.get('forces')
            it = None
            for g in [f] + list((mon.get('pressures') or {}).values()) + list((mon.get('temperatures') or {}).values()) \
                    + list((mon.get('flows') or {}).values()):
                if g and g.get('time'):
                    it = g['time'][-1]
                    break
            tl = steady_tolerances(model)
            (d / 'steady').write_text('the monitored values changed by less than %g %% (force coefficients: or by less than %g in lift and '
                                      'moment, %g in drag) over the last %d iterations (largest change: %s, %.3g %%; iteration %g)\n'
                                      % (band_percent, tl['lift'], tl['drag'], window, st['worst'][0], st['worst'][1], it if it is not None else -1))
            set_control(case, bashrc, 'stopAt', 'writeNow')
            return


# ------------------------------------------------------------------ progress --
RES = re.compile(r'Solving for ([\w.]+), Initial residual = ([\d.eE+-]+), Final residual = ([\d.eE+-]+)')
REGION = re.compile(r'^(\w+)\s+\w+:\s+Solving for ')          # a multi-region run names the region first
TIME = re.compile(r'^\s*Time = ([\d.eE+-]+)s?\s*$')
CONT = re.compile(r'continuity errors : sum local = ([\d.eE+-]+), global = ([\d.eE+-]+)')
COUR = re.compile(r'Courant Number mean: ([\d.eE+-]+) max: ([\d.eE+-]+)')
ALPHA_COUR = re.compile(r'^\s*Interface Courant Number mean: ([\d.eE+-]+) max: ([\d.eE+-]+)')   # two fluids (VoF)
DT = re.compile(r'^\s*deltaT = ([\d.eE+-]+)')
CLOCK = re.compile(r'ExecutionTime = ([\d.eE+-]+) s')
SPIN = re.compile(r'^\s*Angular velocity: \(([-\d.eE+]+) ([-\d.eE+]+) ([-\d.eE+]+)\)')   # a rigid body driven by the flow
# the density-based solver's implicit step (densityFluid): its residual norms (rho, rho U, the energy above its
# reference) and its automatic Courant number
IMPLICIT = re.compile(r'Implicit step: residual rho = ([\d.eE+-]+), rhoU = ([\d.eE+-]+), rhoE = [\d.eE+-]+, '
                      r'rhoE above its reference = ([\d.eE+-]+)')
CFL_AUTO = re.compile(r'Courant number \(automatic\): ([\d.eE+-]+) used, ([\d.eE+-]+) next')
BODY_CM = re.compile(r'^\s*Centre of mass: \(([^)]*)\)')
BODY_Q = re.compile(r'^\s*Orientation: \(([^)]*)\)')

_progress_cache = {}


def progress(case, max_points=1500):
    """Per step: the first residual of each field, continuity error, Courant number, time step.
    The log is read incrementally (it can be large). The implicit step of the density-based solver prints no
    'Solving for' lines: its residual norms (rho, rhoU, rhoE) are the residuals then, each divided by its largest
    value, and its automatic Courant number (the one used in the step) is the series 'cfl'."""
    case = Path(case)
    f = case / LOG
    if not f.exists():
        return {'steps': 0, 'time': [], 'residuals': {}, 'continuity': [], 'courant': [], 'deltaT': [], 'clock': 0, 'tail': ''}
    key = str(f)
    size = f.stat().st_size
    c = _progress_cache.get(key)
    if c is None or size < c['offset']:
        c = {'offset': 0, 'time': [], 'res': {}, 'cont': [], 'cour': [], 'dt': [], 'clock': 0.0, 'cur': None, 'pending_co': None, 'pending_dt': None,
             'spin': [], 'impl': {}, 'cfl': [], 'acour': [], 'pending_aco': None}
        _progress_cache[key] = c
    with open(f, 'rb') as fh:
        fh.seek(c['offset'])
        data = fh.read()
    # keep an unfinished last line for next time
    cut = data.rfind(b'\n') + 1
    c['offset'] += cut
    for line in data[:cut].decode('utf-8', 'replace').split('\n'):
        m = TIME.match(line)
        if m:
            t = float(m.group(1))
            if c['time'] and t <= c['time'][-1]:
                # the run went on from an earlier saved state: the steps it left behind no longer count
                keep = bisect.bisect_left(c['time'], t)
                for series in [c[k] for k in ('time', 'cont', 'cour', 'acour', 'dt', 'spin', 'cfl')] + list(c['res'].values()) + list(c['impl'].values()):
                    del series[keep:]
            c['time'].append(t)
            n = len(c['time'])
            for series in c['res'].values():
                series.extend([None] * (n - len(series)))
            c['cont'].append(None)
            c['cour'].append(c['pending_co'])
            c['acour'].append(c['pending_aco'])
            c['dt'].append(c['pending_dt'])
            c['cur'] = set()
            c['spin'].append(None)
            c['cfl'].append(None)
            continue
        m = SPIN.match(line)
        if m:
            if c['spin']:
                c['spin'][-1] = [float(m.group(i)) for i in (1, 2, 3)]      # the last report of the step
            continue
        m = ALPHA_COUR.match(line)
        if m:
            c['pending_aco'] = float(m.group(2))
            continue
        m = COUR.search(line)
        if m:
            c['pending_co'] = float(m.group(2))
            continue
        m = DT.match(line)
        if m:
            c['pending_dt'] = float(m.group(1))
            continue
        if c['cur'] is None:
            continue
        m = IMPLICIT.search(line)
        if m:
            for name, v in zip(('rho', 'rhoU', 'rhoE'), (m.group(1), m.group(2), m.group(3))):
                series = c['impl'].setdefault(name, [None] * len(c['time']))
                series.extend([None] * (len(c['time']) - len(series)))
                series[-1] = float(v)
            continue
        m = CFL_AUTO.search(line)
        if m:
            c['cfl'][-1] = float(m.group(1))
            continue
        m = RES.search(line)
        if m:
            name = m.group(1)
            r = REGION.match(line)
            if r and r.group(1) not in ('region0', 'fluid'):       # (the fluid: unnamed, or the region 'fluid')
                name = '%s (%s)' % (name, r.group(1))       # the solid's energy beside the fluid's
            if name not in c['cur']:
                c['cur'].add(name)
                series = c['res'].setdefault(name, [None] * len(c['time']))
                series.extend([None] * (len(c['time']) - len(series)))
                series[-1] = float(m.group(2))
            continue
        m = CONT.search(line)
        if m and c['cont'] and c['cont'][-1] is None:
            c['cont'][-1] = float(m.group(1))
            continue
        m = CLOCK.search(line)
        if m:
            c['clock'] = float(m.group(1))
    n = len(c['time'])
    stride = max(1, int(math.ceil(n / float(max_points))))
    pick = list(range(0, n, stride))
    if n and pick[-1] != n - 1:
        pick.append(n - 1)

    def thin(series):
        s = series + [None] * (n - len(series))
        return [s[i] for i in pick]

    # velocity components as one line: the largest of them
    res = {}
    comps = [k for k in c['res'] if k in ('Ux', 'Uy', 'Uz')]
    if comps:
        merged = []
        for i in range(n):
            vals = [c['res'][k][i] for k in comps if i < len(c['res'][k]) and c['res'][k][i] is not None]
            merged.append(max(vals) if vals else None)
        res['U'] = [merged[i] for i in pick]
    for k, v in c['res'].items():
        if k not in comps:
            res[k] = thin(v)
    for k, v in c['impl'].items():
        if k not in res:
            top = max([x for x in v if x is not None] + [0.0])
            res[k] = [None if x is None else (x / top if top > 0 else x) for x in thin(v)]
    tail = data[-3000:].decode('utf-8', 'replace') if data else ''
    if not tail:
        with open(f, 'rb') as fh:
            fh.seek(max(0, size - 3000))
            tail = fh.read().decode('utf-8', 'replace')
    return {'steps': n, 'time': [c['time'][i] for i in pick], 'residuals': res, 'continuity': thin(c['cont']),
            'courant': thin(c['cour']), 'deltaT': thin(c['dt']), 'clock': c['clock'],
            'spin': thin(c['spin']) if any(v is not None for v in c['spin']) else None,
            'cfl': thin(c['cfl']) if any(v is not None for v in c['cfl']) else None,
            'interfaceCourant': thin(c['acour']) if any(v is not None for v in c['acour']) else None,
            'tail': '\n'.join(tail.split('\n')[-25:])}


def _read_dat(path):
    """Rows of numbers from an OpenFOAM .dat file (comment lines skipped, brackets removed)."""
    rows = []
    try:
        with open(path) as f:
            for line in f:
                if line.startswith('#') or not line.strip():
                    continue
                try:
                    rows.append([float(x) for x in line.replace('(', ' ').replace(')', ' ').split()])
                except ValueError:
                    continue
    except OSError:
        pass
    return rows


def _latest_files(case, func, name, base=False):
    """All files <postProcessing>/<func>/<start time>/<name>, by start time (base: `case` is already
    the folder that holds <func>, as for a region's functions in postProcessing/<region>)."""
    d = (Path(case) if base else Path(case) / 'postProcessing') / func
    if not d.is_dir():
        return []
    out = []
    for t in d.iterdir():
        if t.is_dir() and TIME_DIR.match(t.name):
            for f in t.glob(name.split('.')[0] + '*.dat'):
                out.append((float(t.name), f.name, f))
    return [f for _, _, f in sorted(out)]


def body_log_states(case):
    """The state the rigid body's mover reports in the solver log, the last report of each time step:
    -> sorted list of (time, centre of mass (3), orientation (9, by rows)). A run continued on a new mesh appends to
    the same log; a time reported in two passes keeps the later report."""
    f = Path(case) / LOG
    if not f.exists():
        return []
    out, t, cm, q = {}, None, None, None
    with open(f, errors='replace') as fh:
        for line in fh:
            m = TIME.match(line)
            if m:
                if t is not None and cm is not None and q is not None:
                    out[t] = (cm, q)
                t, cm, q = float(m.group(1)), None, None
                continue
            m = BODY_CM.match(line)
            if m:
                cm = [float(x) for x in m.group(1).split()]
                continue
            m = BODY_Q.match(line)
            if m and len(m.group(1).split()) == 9:
                q = [float(x) for x in m.group(1).split()]
    if t is not None and cm is not None and q is not None:
        out[t] = (cm, q)
    return [(k, v[0], v[1]) for k, v in sorted(out.items())]


def body_axes(case, model, times):
    """For a moving body: at each of the given times, its axes (the model's axes, or the body's own system, as they
    stood at the start, turned with the body since), the point the moments are taken about (the centre of mass, or
    the moving axis point of a prescribed motion), and the angle the body has turned by since the start.
    -> {'axes': [3x3 per time, columns the axes in the model], 'about': [point per time], 'angle': [degrees],
        'what': 'centre of mass' | 'axis point'} or None (no moving body, or not known at those times).
    A body moved by the flow: from the mover's reports in the log, across new meshes made on the way
    (physics.bodyStateHistory). A prescribed motion (a body given by its walls, a sliding region turning steadily
    or to and fro): from the motion itself. A region driven by the flow behind a sliding interface: None."""
    import numpy as np
    import setup
    ctx = setup.Ctx(case, model)
    ph0 = dict(model['physics'])
    if ctx.body:
        states = body_log_states(case)
        if not states:
            return None
        hist = sorted(ph0.get('bodyStateHistory') or [], key=lambda h: float(h['time']))
        start = dict(ph0, bodyState=None)
        g = setup.motion_in_global(start)
        q0 = setup.body_frame(g)[1]
        b = np.array(g['bodyAxesMatrix'], float) if g.get('bodyAxes', 'global') == 'body' and g.get('bodyAxesMatrix') else np.eye(3)
        ts = np.array([s_[0] for s_ in states])
        # the orientation since the very start at each report: the mover's frame starts again from the model's axes
        # at each new mesh made on the way, for a body not free about all three axes (tools/solver/remesh.py)
        ws = [np.array(s_[2]).reshape(3, 3) for s_ in states]
        q_abs_all = []
        if hist:
            for k_, w in enumerate(ws):
                done = [h for h in hist if float(h['time']) < ts[k_] - 1e-12]
                q_abs_all.append(w @ np.array(done[-1]['turned'], float).reshape(3, 3) if done and done[-1].get('reset', True) else w)
        else:
            # (a run continued before that was recorded: a new mesh shows as a jump of the reported orientation back
            # to the model's axes, much larger than a step's turning)
            reset = sum(bool(ph0.get(x, True)) for x in ('bodyTurnX', 'bodyTurnY', 'bodyTurnZ')) < 3
            ang = lambda a, b_: math.acos(max(-1.0, min(1.0, (np.trace(a @ b_.T) - 1) / 2)))   # noqa: E731
            steps = sorted(ang(ws[i], ws[i - 1]) for i in range(1, len(ws))) or [0.0]
            typical = steps[len(steps) // 2]
            c = np.eye(3)
            for k_, w in enumerate(ws):
                if k_ and reset:
                    jump = ang(w, ws[k_ - 1])
                    if jump > max(math.radians(2.0), 20 * typical) and ang(w, np.eye(3)) < jump:
                        c = ws[k_ - 1] @ c
                q_abs_all.append(w @ c)
        axes, about, angle = [], [], []
        for t in times:
            k = int(np.argmin(np.abs(ts - t)))
            if abs(ts[k] - t) > 1e-9 * max(1.0, abs(t)) + 1e-12:
                axes.append(None); about.append(None); angle.append(None)
                continue
            r = q_abs_all[k] @ q0.T                            # turned since the very start, in the model's axes
            axes.append((r @ b).tolist())
            about.append(states[k][1])
            angle.append(math.degrees(math.acos(max(-1.0, min(1.0, (np.trace(r) - 1) / 2)))))
        return {'axes': axes, 'about': about, 'angle': angle, 'what': 'centre of mass'}
    if ctx.moved_body or (ctx.sliding and not ctx.free_rotation):
        g = setup.motion_in_global(ph0)
        mot = setup.moved_body_motion(g)
        if ctx.sliding and not ctx.oscillating:
            mot = dict(mot, velocity=[0.0, 0.0, 0.0], travelAmplitude=[0.0, 0.0, 0.0])
        b = np.eye(3)
        if ph0.get('rotationAxes', 'global') == 'body':
            bb, _ = setup.axes_matrix(ph0.get('rotationAxesX', [1, 0, 0]), ph0.get('rotationAxesY', [0, 1, 0]))
            if bb is not None:
                b = np.array(bb, float)
        n = np.array(mot['axis'], float)
        cross = np.array([[0, -n[2], n[1]], [n[2], 0, -n[0]], [-n[1], n[0], 0]])
        axes, about, angle = [], [], []
        for t in times:
            a, trav = setup.moved_body_place(mot, t)
            r = np.eye(3) + math.sin(a) * cross + (1 - math.cos(a)) * (cross @ cross)
            axes.append((r @ b).tolist())
            about.append([o + d for o, d in zip(mot['origin'], trav)])
            angle.append(math.degrees(a))
        return {'axes': axes, 'about': about, 'angle': angle, 'what': 'axis point'}
    return None


def _wall_heat_records(path):
    # wallHeatFlux.dat lists every patch separately at the same time.
    rows = {}
    try:
        with open(path) as f:
            for line in f:
                parts = line.split()
                if len(parts) >= 6 and not line.startswith('#'):
                    try:
                        time_value, heat = float(parts[0]), float(parts[4])
                    except ValueError:
                        continue
                    rows.setdefault(time_value, {})[parts[1]] = heat
    except OSError:
        pass
    return rows.items()


def _native_history(files, *, read_rows=_read_dat, record_lengths=None):
    """Keep the accepted branch of a restarted monitor, including its checkpoint."""
    # A newer run can resume below the start time of an abandoned restart.
    # Replay native files in write order; equal timestamps retain the numeric directory order.
    written = []
    for file in files:
        try:
            written.append((file.stat().st_mtime_ns, file))
        except FileNotFoundError:
            continue
    rows = []
    seen_folders = set()
    for _, file in sorted(written, key=lambda item: item[0]):
        folder = file.parent
        for row in read_rows(file):
            if len(row) < 2 or not math.isfinite(row[0]):
                continue
            if record_lengths is not None and len(row) not in record_lengths:
                continue
            if folder not in seen_folders:
                restart = float(folder.name)
                while rows and rows[-1][0] > restart:
                    rows.pop()
                seen_folders.add(folder)
            while rows and rows[-1][0] >= row[0]:
                rows.pop()
            rows.append(row)
    return rows


def monitors(case, model, max_points=1500):
    """Forces (total, split into drag and lift, with coefficients) and the mass flow of each open patch."""
    from setup import Ctx, mag, unit
    ctx = Ctx(case, model)
    mon = model['monitors']
    out = {'forces': None, 'flows': {}}
    import slices
    if slices.info(case):
        out['slice'] = dict(slices.info(case), text=slices.in_words(slices.info(case)))
    # the fluid's function objects write to postProcessing/<region> when the fluid is a named region
    pp = Path(case) / 'postProcessing' / ctx.fluid_region if ctx.fluid_region else Path(case) / 'postProcessing'

    def fluid_history(func, name, **kwargs):
        return _native_history(_latest_files(pp, func, name, base=True), **kwargs)

    def thin(rows, keep_last=1):
        if max_points is None or len(rows) <= max_points:
            return rows
        if max_points < 1:
            raise ValueError('max_points must be positive or None')
        if max_points == 1:
            return rows[-1:]
        keep_last = min(keep_last, max_points - 1)
        prefix_length = len(rows) - keep_last
        stride = math.ceil(prefix_length / (max_points - keep_last))
        return rows[:prefix_length:stride] + rows[prefix_length:]

    def force_group(func):
        """Force and moment of one forces function: the total and its pressure, friction (and porous) parts."""
        rows = fluid_history(func, 'forces.dat', record_lengths=(7, 13, 19))
        if not rows:
            return None
        rows = thin(rows, keep_last=100)
        g = {'time': [r[0] for r in rows]}
        keys = ('Fx', 'Fy', 'Fz', 'Mx', 'My', 'Mz')
        for k in keys:
            g[k] = []
        parts = {}
        for r in rows:
            count = (len(r) - 1) // 6
            vectors = [r[i:i + 3] for i in range(1, len(r), 3)]
            both = [vectors[:count], vectors[count:]]
            total = [sum(axis) for axis in zip(*both[0])] + [sum(axis) for axis in zip(*both[1])]
            for k, v in zip(keys, total):
                g[k].append(v)
            for i, name in enumerate(('pressure', 'friction', 'porous')):
                if count > 1 and i < count:
                    p = parts.setdefault(name, {k: [None] * (len(g['Fx']) - 1) for k in keys})
                    for k, v in zip(keys, list(both[0][i]) + list(both[1][i])):
                        p[k].append(v)
            for p in parts.values():
                for k in keys:
                    if len(p[k]) < len(g['Fx']):
                        p[k].append(None)
        g['parts'] = parts
        return g

    def read_rows(base, func, name):
        return _native_history(_latest_files(base, func, name, base=True))

    def probe_rows(base, func, field):
        d = base / func
        files = []
        if d.is_dir():
            for t in d.iterdir():
                if t.is_dir() and TIME_DIR.match(t.name) and (t / field).is_file():
                    files.append((float(t.name), t / field))
        return _native_history([p for _, p in sorted(files)])

    # the further monitors of the setup (setup.monitor_items): forces on parts, values on patches, in regions, at points
    from setup import monitor_items, px, MONITOR_OPERATIONS
    p_scale = 1.0 if ctx.compressible or ctx.vof else ctx.rho          # incompressible pressure is kinematic
    out['forceGroups'], out['custom'] = [], []
    px_labels = px.gather(ctx, 'results')
    for it in monitor_items(ctx):
        func = 'mon_' + it['id']
        if it['kind'] == 'force':
            g = force_group(func)
            if g:
                out['forceGroups'].append(dict(g, id=it['id'], name=it['name'], patches=it['patches'], origin=it['origin']))
            continue
        base = Path(case) / 'postProcessing' / it['region'] if it['region'] else pp
        field = it['field']
        quantity, units = {'p': ('pressure', 'Pa'), 'T': ('temperature', 'K'), 'U': ('velocity', 'm/s'), 'magU': ('speed', 'm/s')}.get(field) \
            or tuple(px_labels.get(field, (field, '')))                       # (a field of tools/solver/physics)
        if quantity[1:2].islower():
            quantity = quantity[:1].lower() + quantity[1:]                    # (names such as T or DO rays stay)
        factor = p_scale if field == 'p' else 1.0
        entry = {'id': it['id'], 'name': it['name'], 'kind': it['kind'], 'quantity': quantity, 'unit': units, 'series': []}
        if it['kind'] == 'probe':
            rows = thin(probe_rows(base, func, field))
            entry['what'] = '%s at (%s)' % (quantity, ', '.join('%g' % x for x in it['point']))
            if rows and len(rows[0]) >= 4:
                for i, c in enumerate('xyz'):
                    entry['series'].append({'name': c, 'time': [r[0] for r in rows], 'y': [r[1 + i] * factor for r in rows]})
            elif rows:
                entry['series'].append({'name': it['name'], 'time': [r[0] for r in rows], 'y': [r[1] * factor for r in rows]})
        else:
            op = dict((o[0], o[1]) for o in MONITOR_OPERATIONS[it['kind']])[it['operation']]
            where = ', '.join(it['patches']) if it['kind'] == 'surface' else ('solid ' + it['region'] if it['region'] else 'the fluid')
            entry['what'] = '%s %s %s %s' % (op.lower(), quantity, 'on' if it['kind'] == 'surface' else 'in', where)
            if it['operation'] == 'areaIntegrate':
                entry['unit'] = {'Pa': 'N', 'K': 'K m2'}.get(units, units + ' m2')
            elif it['operation'] == 'volIntegrate':
                entry['unit'] = units + ' m3'
            rows = thin(read_rows(base, func, 'surfaceFieldValue.dat' if it['kind'] == 'surface' else 'volFieldValue.dat'))
            if rows:
                entry['series'].append({'name': it['name'], 'time': [r[0] for r in rows], 'y': [r[1] * factor for r in rows]})
        if entry['series']:
            out['custom'].append(entry)
    # histories that a flow of tools/solver/physics records by itself (charts): one line per column of the file
    for it in px.gather_list(ctx, 'charts'):
        rows = thin(read_rows(pp, it['function'], it['file']))
        rows = [r for r in rows if len(r) == len(it['series']) + 1]
        if rows:
            entry = {k: it[k] for k in ('id', 'name', 'quantity', 'what', 'unit')}
            entry.update(kind='chart', series=[{'name': n, 'time': [r[0] for r in rows], 'y': [r[i] for r in rows]} for i, n in enumerate(it['series'], 1)])
            out['custom'].append(entry)
    if model.get('extras'):
        import extras as _extras
        out['custom'] += _extras.curves(case, ctx, thin)
    out['custom'] += px.gather_list(ctx, 'monitors', case, thin)          # curves of the physics modules
    # y+ on every wall, at each saved solution: smallest, largest, average
    yplus = {}
    for file in _latest_files(pp, 'yPlus', 'yPlus.dat', base=True):
        try:
            with open(file) as lines:
                for line in lines:
                    q = line.split()
                    if len(q) != 5 or line.startswith('#'):
                        continue
                    try:
                        t, lo, hi, mean = float(q[0]), float(q[2]), float(q[3]), float(q[4])
                    except ValueError:
                        continue
                    g = yplus.setdefault(q[1], {'time': [], 'min': [], 'max': [], 'average': []})
                    while g['time'] and g['time'][-1] >= t:
                        for k in g:
                            g[k].pop()
                    g['time'].append(t)
                    g['min'].append(lo)
                    g['max'].append(hi)
                    g['average'].append(mean)
        except OSError:
            pass
    if yplus:
        out['yPlus'] = yplus

    # Fixed-origin records contain total, pressure/shear, or pressure/shear/porous vectors.
    rows = fluid_history('forces', 'forces.dat', record_lengths=(7, 13, 19))
    total_group = force_group('forces')
    if rows:
        rows = thin(rows, keep_last=100)
        drag, lift = unit(mon['dragDirection']), unit(mon['liftDirection'], (0.0, 0.0, 1.0))
        area, density, speed, reference_issue = ctx.force_reference()
        scale = None if reference_issue else 0.5 * density * speed * speed * area
        drag_coefficients = {name: [] for name in ('pressure', 'viscous', 'porous')}
        t, fd, fl, cd, cl, fx, fy, fz, mx, my, mz = [], [], [], [], [], [], [], [], [], [], []
        for r in rows:
            count = (len(r) - 1) // 6
            vectors = [r[i:i + 3] for i in range(1, len(r), 3)]
            force_parts, moment_parts = vectors[:count], vectors[count:]
            F = [sum(axis) for axis in zip(*force_parts)]
            M = [sum(axis) for axis in zip(*moment_parts)]
            for i, series in enumerate(drag_coefficients.values()):
                value = None
                if scale and count > 1 and i < count:
                    value = sum(a * b for a, b in zip(force_parts[i], drag)) / scale
                series.append(value)
            t.append(r[0])
            d_, l_ = sum(a * b for a, b in zip(F, drag)), sum(a * b for a, b in zip(F, lift))
            fd.append(d_)
            fl.append(l_)
            cd.append(d_ / scale if scale else None)
            cl.append(l_ / scale if scale else None)
            fx.append(F[0]); fy.append(F[1]); fz.append(F[2])
            mx.append(M[0]); my.append(M[1]); mz.append(M[2])
        out['forces'] = {'time': t, 'drag': fd, 'lift': fl, 'Cd': cd, 'Cl': cl, 'Fx': fx, 'Fy': fy, 'Fz': fz,
                         'Mx': mx, 'My': my, 'Mz': mz, 'compressible': ctx.compressible,
                         'referenceSpeed': speed if speed is not None and math.isfinite(speed) else None,
                         'density': density if math.isfinite(density) else None,
                         'referenceArea': area if math.isfinite(area) else None,
                         'referenceIssue': reference_issue[1] if reference_issue else None,
                         'referenceLength': float(mon.get('referenceLength', 1.0)),
                         'coefficients': bool(mon.get('coefficients')), 'parts': (total_group or {}).get('parts', {}),
                         'patches': [p for p in mon['forcePatches']], 'origin': [float(x) for x in mon.get('forceOrigin', [0, 0, 0])],
                         'dragComponents': {k: v for k, v in drag_coefficients.items() if any(x is not None for x in v)}}
        # a moving body: the same force along its own axes, the moment about its centre (or moving axis point)
        try:
            ba = body_axes(case, model, t)
        except Exception:                            # a half-written log: next time
            ba = None
        if ba:
            import numpy as np
            o = np.array([float(x) for x in mon.get('forceOrigin', [0, 0, 0])])
            rows_b = {'time': [], 'Fx': [], 'Fy': [], 'Fz': [], 'Mx': [], 'My': [], 'Mz': [], 'angle': []}
            for i, ti in enumerate(t):
                if ba['axes'][i] is None:
                    continue
                a = np.array(ba['axes'][i])
                F = np.array([fx[i], fy[i], fz[i]])
                M = np.array([mx[i], my[i], mz[i]]) - np.cross(np.array(ba['about'][i]) - o, F)
                Fb, Mb = a.T @ F, a.T @ M
                rows_b['time'].append(ti)
                for k_, v_ in zip(('Fx', 'Fy', 'Fz', 'Mx', 'My', 'Mz'), list(Fb) + list(Mb)):
                    rows_b[k_].append(float(v_))
                rows_b['angle'].append(ba['angle'][i])
            if rows_b['time']:
                out['bodyAxes'] = dict(rows_b, about=ba['what'],
                                       axes='the body-fixed system' if model['physics'].get('bodyAxes' if ctx.body else 'rotationAxes', 'global') == 'body'
                                       else 'the model axes at the initial position')
    # Incompressible flow and pressure outputs are kinematic. Positive flow leaves the domain.
    scale = 1.0 if ctx.compressible or ctx.vof else ctx.rho
    for p in ctx.patches:
        rows = thin(fluid_history('flow_' + p['name'], 'surfaceFieldValue.dat'))
        if rows:
            out['flows'][p['name']] = {'time': [r[0] for r in rows], 'massFlow': [r[1] * scale for r in rows]}
    out['pressures'] = {}
    for p in ctx.patches:
        rows = thin(fluid_history('pressure_' + p['name'], 'surfaceFieldValue.dat'))
        if rows:
            out['pressures'][p['name']] = {'time': [r[0] for r in rows], 'p': [r[1] * scale for r in rows]}
    # conjugate heat transfer: the mean temperature of each solid and of each wall shared with one, and the
    # heat through those walls (positive into the fluid)
    out['temperatures'], out['heat'] = {}, {}
    for r in ctx.regions:
        files = _latest_files(Path(case) / 'postProcessing' / r, 'T_' + r, 'volFieldValue.dat', base=True)
        rows = thin(_native_history(files))
        if rows:
            out['temperatures']['solid ' + r] = {'time': [x[0] for x in rows], 'T': [x[1] for x in rows]}
    for q in ctx.patches:
        if not (q['type'].startswith('mapped') or q['type'].startswith('nonConformalMapped')):
            continue
        rows = thin(fluid_history('Twall_' + q['name'], 'surfaceFieldValue.dat'))
        if rows:
            out['temperatures']['wall ' + q['name']] = {'time': [x[0] for x in rows], 'T': [x[1] for x in rows]}
    per = {}
    for t, patches in fluid_history('wallHeatFlux', 'wallHeatFlux.dat', read_rows=_wall_heat_records):
        for name, heat in patches.items():
            per.setdefault(name, []).append((t, heat))
    for name, series in per.items():
        rows = thin(series)
        out['heat'][name] = {'time': [t for t, _ in rows], 'Q': [v for _, v in rows]}
    if ctx.vof:
        # two fluids: the volume of fluid 1 in the domain (postProcessing/fluidVolume)
        rows = thin(fluid_history('fluidVolume', 'volFieldValue.dat'))
        if rows and len(rows[0]) == 2:               # (of three and more fluids the module draws them all)
            v = [r[1] for r in rows]
            out['volume'] = {'fluid': ctx.phase1, 'time': [r[0] for r in rows], 'volume': v,
                             'change': (100.0 * (v[-1] - v[0]) / v[0]) if v[0] != 0 else None}
    if out['flows']:
        last = {k: v['massFlow'][-1] for k, v in out['flows'].items() if v['massFlow']}
        inflow = -sum(v for v in last.values() if v < 0)
        net = sum(last.values())
        out['balance'] = {'in': inflow, 'out': sum(v for v in last.values() if v > 0), 'net': net,
                          'percent': (100.0 * net / inflow) if inflow > 0 else None}
    return out


def monitor_csv(case, model):
    """Every monitored history at full length, as CSV text: {file name: text}. One file per monitor (the series of a
    file share their times); the first column is the iteration or the time."""
    from setup import Ctx
    mon = monitors(case, model, max_points=None)
    x = 'iteration' if Ctx(case, model).iterating else 'time_s'
    files = {}

    def safe(name):
        return ''.join(ch if ch.isalnum() or ch in '-_' else '_' for ch in str(name)) or 'monitor'

    def table(name, time, columns):
        columns = [(k, v) for k, v in columns if v is not None and len(v) == len(time)]
        if not time or not columns:
            return
        lines = [','.join([x] + [k for k, _ in columns])]
        for i, t in enumerate(time):
            lines.append(','.join(['%.10g' % t] + ['' if v[i] is None else '%.10g' % v[i] for _, v in columns]))
        n, k = safe(name), 2
        while n + '.csv' in files:
            n, k = '%s_%d' % (safe(name), k), k + 1
        files[n + '.csv'] = '\n'.join(lines) + '\n'

    def force_columns(g):
        cols = [(k + ('_N' if k[0] == 'F' else '_Nm'), g[k]) for k in ('Fx', 'Fy', 'Fz', 'Mx', 'My', 'Mz')]
        for part, p in (g.get('parts') or {}).items():
            cols += [('%s_%s_%s' % (k, part, 'N' if k[0] == 'F' else 'Nm'), p[k]) for k in ('Fx', 'Fy', 'Fz', 'Mx', 'My', 'Mz')]
        return cols

    f = mon.get('forces')
    if f:
        cols = force_columns(f)
        if f.get('coefficients'):
            cols += [('drag_N', f['drag']), ('lift_N', f['lift'])]
            if not f.get('referenceIssue'):
                cols += [('Cd', f['Cd']), ('Cl', f['Cl'])]
        table('forces_total', f['time'], cols)
    for g in mon.get('forceGroups') or []:
        table('forces_' + g['name'], g['time'], force_columns(g))
    for c in mon.get('custom') or []:
        unit = safe(c['unit'])
        table(c['name'], c['series'][0]['time'], [('%s_%s' % (safe(q['name']) if len(c['series']) > 1 else safe(c['quantity']), unit), q['y']) for q in c['series']])
    for key, field, name, unit in (('flows', 'massFlow', 'mass_flow', 'kg_per_s'), ('pressures', 'p', 'average_pressure', 'Pa'),
                                   ('temperatures', 'T', 'mean_temperature', 'K'), ('heat', 'Q', 'heat_through_walls', 'W')):
        group = mon.get(key) or {}
        lengths = {len(g['time']) for g in group.values()}
        if len(lengths) == 1:
            first = next(iter(group.values()))
            table(name, first['time'], [('%s_%s' % (safe(n), unit), g[field]) for n, g in group.items()])
        else:
            for n, g in group.items():
                table('%s_%s' % (name, n), g['time'], [(unit, g[field])])
    for patch, g in (mon.get('yPlus') or {}).items():
        table('yPlus_' + patch, g['time'], [('min', g['min']), ('average', g['average']), ('max', g['max'])])
    return files


if __name__ == '__main__':
    if len(sys.argv) == 7 and sys.argv[1] == '--watch-body':
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        watch_body(sys.argv[2], sys.argv[3], int(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6]))
    elif len(sys.argv) == 4 and sys.argv[1] == '--restamp':
        # (started by stop(): the stop written again while the solver still runs)
        restamp(sys.argv[2], sys.argv[3])
    elif len(sys.argv) == 5 and sys.argv[1] == '--stage-end':
        # (from the run script of a run in stages: the stage recorded, the next one's files; exit 3 when one follows)
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        import stages
        sys.exit(stages.end(sys.argv[2], sys.argv[3], int(sys.argv[4])))
    elif len(sys.argv) == 10 and sys.argv[1] == '--watch-steady':
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        ramp = (int(sys.argv[7]), float(sys.argv[8]), float(sys.argv[9])) if int(sys.argv[7]) > 0 else None
        watch_steady(sys.argv[2], sys.argv[3], int(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6]), ramp)
