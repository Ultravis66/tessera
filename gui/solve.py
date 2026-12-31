# SPDX-License-Identifier: GPL-3.0-or-later
"""Solver and Results tabs of the GUI: the endpoints behind /api/solve/... and /api/results/...

The work is done by tools/solver (setup.py: the saved setup and the case files; run.py:
running and monitoring) and tools/post (fields.py: surfaces with field values). This module
only maps requests onto them. The case's setup is saved in system/solverSetup.json at every
change; the OpenFOAM files are written only by 'write' and 'run'.
"""
import difflib
import sys
from threading import Lock
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
sys.path.insert(0, str(REPO / 'tools' / 'solver'))
sys.path.insert(0, str(REPO / 'tools' / 'post'))

import setup  # noqa: E402
import casefiles  # noqa: E402
import asis  # noqa: E402
import run  # noqa: E402
import startup  # noqa: E402
import stability  # noqa: E402
import fields  # noqa: E402
import parcels  # noqa: E402
import scenes  # noqa: E402
import stitch  # noqa: E402
import sliding  # noqa: E402
import cht  # noqa: E402
import turbo  # noqa: E402
import aero  # noqa: E402
import propeller  # noqa: E402
import video  # noqa: E402
import study  # noqa: E402
import extras  # noqa: E402


class SolveError(Exception):
    pass


# what holds meshes and results for the views; called when a run starts (the server adds its own)
HELD = [fields._DATA.clear, turbo.clear]
ERRORS = (SolveError, casefiles.FilesError, stability.TestError, setup.SetupError, run.RunError, fields.PostError, scenes.SceneError, stitch.StitchError, turbo.TurboError,
          aero.AeroError, propeller.PropellerError, video.VideoError, study.StudyError, extras.ExtrasError)
EDITABLE = ('0/', 'constant/', 'system/')


def bashrc_of(build):
    f = Path(build) / 'openfoam_bashrc'
    return f.read_text().strip() if f.exists() else '/opt/openfoam13/etc/bashrc'


def has_mesh(case):
    """A mesh of its own; for a case kept as it is the mesh of a region will do."""
    return own_mesh(case) or casefiles.any_mesh(case)


def own_mesh(case):
    return (Path(case) / 'constant' / 'polyMesh' / 'boundary').exists()


def state(case):
    """Everything the Solver tab shows for a case."""
    if not has_mesh(case):
        files = casefiles.foreign(case)
        return dict({'hasMesh': False, 'files': files}, **(as_it_is(case, None) if files else {}))
    model = setup.load(case)
    if model.get('keep') or not own_mesh(case):
        return dict(as_it_is(case, model), hasMesh=True)
    out = setup.form(case, model)
    out['hasMesh'] = True
    out['stability'] = stability.stored(case, model)
    out['pieceLimit'] = stability.MAX_CELLS
    out['status'] = run.status(case)
    out['manualFiles'] = model.get('manualFiles', [])
    try:
        # a run in stages: what Run would go through
        out['stagePlan'] = [{k: s[k] for k in ('label', 'iterations', 'steady')} for s in setup.stage_plan(case, model)]
    except setup.SetupError:
        out['stagePlan'] = []
    # what was added beyond the form, and the direct choices (tools/solver/extras.py)
    try:
        out['extras'] = extras.page(setup.Ctx(case, model), setup.generate(case, model) if out['ready'] else None)
    except (setup.SetupError, extras.ExtrasError) as e:
        out['extras'] = {'error': str(e), 'items': []}
    return out


def as_it_is(case, model):
    """What the tab shows of a case that was set up by hand or by a tutorial: what its files say it is."""
    about = casefiles.describe(case)
    return {'keep': True, 'about': about, 'status': run.status(case), 'canForm': own_mesh(case), 'stagePlan': [], 'problems': [], 'sections': [], 'boundaries': [],
            'manualFiles': [], 'meshCommands': asis.mesh_commands(case) if model is None else [], 'notFollowed': asis.not_followed(case),
            'run': {'cores': (model or {}).get('run', {}).get('cores') or about['cores'] or 1, 'setFields': (model or {}).get('run', {}).get('setFields', True),
                    'maxCores': setup.physical_cores()}}


def tutorials(build):
    return {'tutorials': asis.tutorials(bashrc_of(build))}


def copy_tutorial(body, folder, build):
    """A copy of an example case; with mesh: True its mesh is made at once."""
    out = asis.copy_tutorial(bashrc_of(build), body.get('path', ''), folder, body.get('name', ''))
    answer = {'case': str(out), 'name': out.name}
    if body.get('mesh'):
        try:
            answer.update(asis.mesh(out, bashrc_of(build)))
        except casefiles.FilesError as e:
            answer['meshError'] = str(e)                # (the copy stays: the reason is in its log.mesh)
    return answer


def test_files(case, bashrc):
    """Start one small time step in a copy of the case. With the form in use: of the files it would write now."""
    model = setup.load(case) if has_mesh(case) else {}
    if not (casefiles.any_mesh(case)):
        raise SolveError('the case has no mesh yet: OpenFOAM needs one to read the fields')
    files, prepare = None, []
    if not model.get('keep'):
        files = setup.generate(case, model)
        if 'system/setFieldsDict' in files:
            prepare.append('setFields')
        prepare += [c for c, _ in setup.px.gather_list(setup.Ctx(case, model), 'commands')]
        prepare = [c for c in prepare if casefiles.re.fullmatch(r'[\w ./-]+', c)]
    elif (case / 'system' / 'setFieldsDict').exists() and model['run'].get('setFields', True):
        prepare.append('setFields')
    casefiles.start_test(case, bashrc, files, prepare)
    # a small case answers at once; a large one goes on in the background and the page asks again (solve/dryrun)
    import time
    for _ in range(40):
        s = casefiles.test_state(case)
        if s['done']:
            return s
        time.sleep(0.1)
    return s


def safe_name(case, name):
    """A file of the case the tab may show or edit: a plain file below 0/, constant/ or system/."""
    name = str(name).replace('\\', '/')
    if not name.startswith(EDITABLE) or '..' in name.split('/') or name.startswith('constant/polyMesh'):
        raise SolveError('not a case file the solver tab handles: %s' % name)
    p = (Path(case) / name).resolve()
    if Path(case).resolve() not in p.parents:
        raise SolveError('not inside the case: %s' % name)
    return p


def mesher_at_work(case):
    """Is the mesher writing this case's mesh at this moment? (STATUS is its last file; a run of the mesher removes it first)"""
    try:
        pid = int((Path(case) / 'run.pid').read_text())
    except (OSError, ValueError):
        return False
    return pid > 0 and not (Path(case) / 'STATUS').exists() and run.pid_alive(pid)


def get(route, case, arg):
    if route == 'state':
        return state(case)
    if route == 'status':
        model = setup.load(case)
        out = {'status': run.status(case), 'progress': run.progress(case)}
        try:
            # a sweep of a far field's angle running: drag and lift of the monitor along the stream of the point
            # running (the earlier points' coefficients are then drawn with its directions too; their own are in
            # their rows of .solver/stages.json)
            import stages
            cur = stages.current(case) if run.running(case) else None
            doc = stages._read(Path(case) / '.solver' / stages.PLAN) if cur else None
            if cur and doc and str((doc['model']['run'].get('stageTarget') or '')).endswith('.alpha'):
                model = setup.stage_model(doc['model'], doc['plan'][int(cur['index'])], float(cur['start']))
                out['monitorDirections'] = 'point %d' % (int(cur['index']) + 1)
        except Exception:                            # noqa: BLE001  (the setup's directions then)
            pass
        out['monitors'] = run.monitors(case, model)
        return out
    if route == 'monitors_csv':
        # every monitored history at full length; also written into the case (monitors/), to be found again
        files = run.monitor_csv(case, setup.load(case))
        folder = Path(case) / 'monitors'
        folder.mkdir(exist_ok=True)
        for name, text in files.items():
            (folder / name).write_text(text)
        return {'folder': str(folder), 'files': [{'name': n, 'text': t} for n, t in files.items()]}
    if route == 'startup':
        return startup.preflight(case, setup.load(case), fresh=True)
    if route == 'review':
        model = setup.load(case)
        r = setup.review(case, model)
        r['clear'] = run.clear_plan(case)
        r['states'] = run.go_on_states(case, model)
        r['oldMesh'] = bool(run.results_of_old_mesh(case))      # saved before the case was meshed again: only a fresh start
        if arg('startup') == '1':
            r['startup'] = startup.preflight(case, model, fresh=True)
            from mesh_verdict import launch_warning
            r['meshWarning'] = launch_warning(case)     # the Run dialog shows both, and runs all the same
            r['risks'] = [p['message'] for p in setup.problems(case, model) if p.get('risk')]
        return r
    if route == 'catalogue':
        # models of OpenFOAM by name, description or keyword; without words the ones asked for most
        ctx = setup.Ctx(case, setup.load(case))
        r = extras.search(arg('q', ''), arg('table', ''), ctx, fit=arg('fits') == '1')
        r['quick'] = extras.quick(ctx)
        return r
    if route == 'catalogue_entry':
        return extras.describe(arg('table', ''), arg('name', ''), setup.Ctx(case, setup.load(case)))
    if route == 'files':
        # every file of the case below 0/, constant/ and system/
        model = setup.load(case) if has_mesh(case) else {'keep': True}
        error = None
        try:
            generated = None if model.get('keep') else setup.generate(case, model)
        except setup.SetupError as e:
            generated, error = {}, str(e)
        return {'files': casefiles.tree(case, generated, model.get('manualFiles', [])), 'keep': bool(model.get('keep')), 'error': error,
                'before': casefiles.sets(case)}
    if route == 'read':
        # one file, or a kept copy of it (before: the set), or two of them to compare
        name = arg('name', '')
        if arg('before'):
            return casefiles.read_kept(case, arg('before'), name)
        return casefiles.read(case, name)
    if route == 'dryrun':
        return casefiles.test_state(case)
    if route == 'compare':
        # the file as it is now against the one the setup would write (other: 'setup') or a kept copy (its set)
        name, other = arg('name', ''), arg('other', '')
        try:
            now = casefiles.read(case, name)['text']
        except casefiles.FilesError:
            now = ''                                    # (it is gone: everything of the copy is new)
        if other == 'setup':
            then, words = setup.generate(case, dict(setup.load(case), manualFiles=[])).get(name), 'as written by the setup'
            if then is None:
                raise SolveError('the setup does not write %s' % name)
        else:
            then, words = casefiles.read_kept(case, other, name)['text'], 'backup copy'
        return {'diff': '\n'.join(difflib.unified_diff(then.splitlines(), now.splitlines(), words, 'now', lineterm=''))}
    if route == 'file':
        # the text the setup would write and the text on disk, with their differences
        name = arg('name', '')
        p = safe_name(case, name)
        model = setup.load(case)
        generated = setup.generate(case, model).get(name) if setup.form(case, model)['ready'] else None
        disk = p.read_text(errors='replace') if p.is_file() and p.stat().st_size < 2_000_000 else None
        diff = ''
        if disk is not None and ('nonuniform' in disk or '\x00' in disk or any(len(l) > 4000 for l in disk.splitlines())):
            # field data written by a tool (a potential-flow start, a mapped field): not readable as text
            disk = None
            diff = 'The file on disk holds field data written by a tool; writing the setup replaces it.'
        elif generated is not None and disk is not None and generated != disk:
            diff = '\n'.join(list(difflib.unified_diff(disk.splitlines(), generated.splitlines(), 'on disk', 'from the setup', lineterm=''))[:400])
        return {'name': name, 'generated': generated, 'disk': disk, 'diff': diff, 'manual': name in model.get('manualFiles', [])}
    if route == 'periodic':
        # the periodic sides of a sector: the pairs to choose from, and for the pair asked (or the likeliest) the
        # angle and the order measured on the mesh
        return periodic_measure(case, arg('a', ''), arg('b', ''), arg('axis', '') or None, arg('origin', '') or None)
    if route == 'study':
        # an angle-of-attack study with the geometry turned (tools/solver/study.py): the angle running, the record
        out = study.status(case)
        try:
            out['check'] = study.check(case)
        except study.StudyError as e:
            out['checkError'] = str(e)
        try:
            out['cores'] = int(setup.load(case)['run']['cores'])
        except Exception:                           # noqa: BLE001  (the dialog then offers its own number)
            pass
        return out
    raise SolveError('unknown endpoint')


def periodic_candidates(case, model):
    """What the "Periodic sides" dialog offers: the patches that can be a periodic side, the pairs whose names
    suggest it (sides already set as periodic first), and the axis of the Rotation section."""
    ctx = setup.Ctx(case, model)
    free = [q for q in ctx.patches if q['type'] not in setup.CONSTRAINT_TYPES and not setup.is_coupled(q) and not q.get('coupleSide')]
    pairs = []
    for q in free:
        if ctx.role(q) == 'periodic':
            other = setup.periodic_partner(ctx, q['name'])
            if other and tuple(sorted((q['name'], other))) not in pairs:
                pairs.append(tuple(sorted((q['name'], other))))
    for a, b in setup.periodic_pairs_of(ctx.patches):
        if (a, b) not in pairs and (b, a) not in pairs:
            pairs.append((a, b))
    joined = sorted({q['originalPatch'] for q in ctx.patches if q['type'] == 'nonConformalCyclic' and q.get('originalPatch')})
    return {'patches': [q['name'] for q in free], 'pairs': [list(p) for p in pairs], 'joined': joined,
            'rotation': bool(ctx.ph['rotation']), 'axis': [float(x) for x in ctx.ph['rotationAxis']],
            'origin': [float(x) for x in ctx.ph['rotationOrigin']]}


def periodic_axis(case, model, a):
    ctx = setup.Ctx(case, model)
    q = next((x for x in ctx.patches if x['name'] == a), None)
    b = setup.bvalues(ctx, q) if q and ctx.role(q) == 'periodic' else {}
    if not b:
        return ([float(x) for x in ctx.ph['rotationAxis']], [float(x) for x in ctx.ph['rotationOrigin']]) if ctx.ph['rotation'] \
            else ([0.0, 0.0, 1.0], [0.0, 0.0, 0.0])
    return setup.periodic_axis(ctx, b)


def _vector(v, what):
    if v in (None, '', []):
        return None
    if isinstance(v, str):
        v = v.replace(',', ' ').split()
    try:
        out = [float(x) for x in v]
    except (TypeError, ValueError):
        raise SolveError('%s: give three numbers' % what)
    if len(out) != 3:
        raise SolveError('%s: give three numbers' % what)
    return out


def periodic_measure(case, a='', b='', axis=None, origin=None):
    model = setup.load(case)
    out = periodic_candidates(case, model)
    if not a and out['pairs']:
        a, b = out['pairs'][0]
    if a and b:
        ax, og = periodic_axis(case, model, a)
        try:
            out['measure'] = sliding.measure_periodic(case, a, b, _vector(axis, 'axis') or ax, _vector(origin, 'axis point') or og)
        except sliding.SlidingError as e:
            raise SolveError(str(e))
    return out


def periodic_join(case, body, bashrc):
    """Join two periodic sides (sliding.join_periodic): the angle and order from the mesh, the coverage checked."""
    if run.running(case):
        raise SolveError('the solver is running on this case: stop it first')
    a, b = str(body.get('a') or ''), str(body.get('b') or '')
    if not a or not b:
        raise SolveError('choose the two periodic boundaries')
    model = setup.load(case)
    ax, og = periodic_axis(case, model, a)
    angle = body.get('angle')
    if angle in (None, '', 0, 0.0):
        q = model['boundaries'].get(a) or {}
        angle = q.get('angle') if q.get('role') == 'periodic' else None
    try:
        r = sliding.join_periodic(case, a, b, angle, _vector(body.get('axis'), 'axis') or ax,
                                  _vector(body.get('origin'), 'axis point') or og, bashrc, allow_partial=bool(body.get('allowPartial')))
    except (sliding.SlidingError, setup.SetupError, OSError, ValueError) as e:
        raise SolveError(str(e))
    out = state(case)
    out['periodic'] = {k: r[k] for k in ('couple', 'patches', 'coverage', 'log', 'measure', 'name')}
    return out


def post(route, body, case, build):
    bashrc = bashrc_of(build)
    if route == 'set':
        model = setup.set_value(case, setup.load(case), body['path'], body.get('value'))
        setup.save(case, model)
        return state(case)
    if route == 'monitor':
        # the list of further monitors: add one of a kind, or remove one
        model = setup.monitor_edit(case, setup.load(case), body.get('action'), kind=body.get('kind'), mid=body.get('id'))
        setup.save(case, model)
        return state(case)
    if route == 'lint':
        return {'remarks': casefiles.lint(str(body.get('text', '')))}
    if route == 'rows':
        # a list that a module of tools/solver/physics keeps (species, phases, injectors): add a row, or take one out
        model = setup.px.row_edit(case, setup.load(case), str(body.get('module')), str(body.get('list')), body.get('action'),
                                  kind=body.get('kind'), row=body.get('row'))
        setup.save(case, model)
        return state(case)
    if route == 'physics':
        # a button in a section of such a module
        model, text = setup.px.act(case, setup.load(case), str(body.get('module')), str(body.get('action')), dict(body, build=str(build)), bashrc)
        if model is not None:
            setup.save(case, model)
        return dict(state(case), done=text)
    if route == 'setmany':
        model = setup.set_many(case, setup.load(case), body.get('patches', []), body['key'], body.get('value'))
        setup.save(case, model)
        return state(case)
    if route == 'extra':
        # what is added beyond the form: add, set, remove, on, off
        model, xid = extras.edit(setup.load(case), body.get('action'), body.get('item'), body.get('id'))
        base = extras.base_turbulence(setup.TURBULENCE, body.get('item')) if body.get('action') == 'add' else None
        if base and model['physics'].get('turbulence') != base:
            model = setup.set_value(case, model, 'physics.turbulence', base)
        setup.save(case, model)
        return dict(state(case), extra=xid, baseTurbulence=base)
    if route == 'stage':
        # the list of stages of a staged start: add one, or remove one
        model = setup.stage_edit(case, setup.load(case), body.get('action'), body.get('id'))
        setup.save(case, model)
        return state(case)
    if route == 'periodic':
        return periodic_join(case, body, bashrc)
    if route == 'add_solid':
        # conjugate heat transfer: a new case beside the open one, with a solid wall behind the chosen walls
        import re
        name = str(body.get('name', '')).strip()
        if not re.fullmatch(r'[A-Za-z0-9_.-]+', name) or name.startswith('.'):
            raise SolveError('the name of the new case may contain only letters, digits, _ - .')
        out = (Path(str(body['folder'])).expanduser().resolve() if body.get('folder') else Path(case).parent) / name
        if out.exists():
            raise SolveError('%s exists already: choose another name' % out)
        try:
            return cht.add_solid(case, out, list(body.get('patches') or []), body.get('thickness'), body.get('layers', 10),
                                 str(body.get('region') or 'solid'), body.get('material', 'steel'), bashrc)
        except (cht.ChtError, ValueError, TypeError) as e:
            import shutil
            shutil.rmtree(out, ignore_errors=True)
            raise SolveError(str(e))
    if route == 'split_regions':
        # a new case beside the open one, some of whose cells (a cell zone, a shape) are a region of their own
        import regions_mesh as RG
        name = str(body.get('name', '')).strip()
        import re
        if not re.fullmatch(r'[A-Za-z0-9_.-]+', name) or name.startswith('.'):
            raise SolveError('the name of the new case may contain only letters, digits, _ - .')
        out = (Path(str(body['folder'])).expanduser().resolve() if body.get('folder') else Path(case).parent) / name
        if out.exists():
            raise SolveError('%s exists already: choose another name' % out)
        try:
            return RG.split(case, out, [RG.read_spec(r) if isinstance(r, str) else r for r in body.get('regions') or []], bashrc)
        except (RG.RegionsError, cht.ChtError, ValueError) as e:
            raise SolveError(str(e))
    if route == 'remesh':
        # prescribed motion of a body given by its walls: the meshes for its later places (tools/solver/remesh.py)
        import remesh as RM
        try:
            if body.get('action', 'places') == 'meshes':
                made = RM.make_meshes(case, threads=int(body.get('threads', 4)), force=bool(body.get('force')), say=lambda x: None)
                return {'made': made, 'plan': RM.plan(case)}
            return RM.plan(case)
        except (RM.RemeshError, setup.SetupError) as e:
            raise SolveError(str(e))
    if route == 'parts':
        # meshing part by part: the open case is the project that holds the whole geometry
        import sys as _sys
        _sys.path.insert(0, str(REPO / 'tools' / 'parts'))
        import parts as P
        try:
            action = body.get('action', 'status')
            if action == 'define':
                from foamdict import load as _load
                surface = str(_load(Path(case) / 'system' / 'meshDict').get('surfaceFile', '')).strip('"')
                P.define(case, surface, {q['name']: {k: q[k] for k in ('kind', 'patches', 'mesh', 'material') if k in q} for q in body.get('parts') or []})
            elif action == 'find':
                r = P.find(case, str(__import__('foamdict').load(Path(case) / 'system' / 'meshDict').get('surfaceFile', '')).strip('"'))
                r.pop('model')
                return r
            elif action == 'prepare':
                return P.prepare(case, body['part'], bool(body.get('force')))
            elif action == 'meshAll':
                import subprocess
                import time
                if P.meshing(case):
                    raise SolveError('the parts are being meshed already')
                (Path(case) / 'parts').mkdir(exist_ok=True)
                cmd = [_sys.executable, '-B', str(REPO / 'tools' / 'parts' / 'parts.py'), 'mesh-all', str(case), '--threads', str(int(body.get('threads') or 8))]
                cmd += (['--build', str(body['build'])] if body.get('build') else []) + (['--again'] if body.get('again') else [])
                with open(Path(case) / 'parts' / 'log.meshAll', 'w') as log:
                    subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT, start_new_session=True)
                for _ in range(50):                  # (the list shows it at work from the first look on)
                    if P.meshing(case):
                        break
                    time.sleep(0.1)
            elif action == 'stopMeshing':
                P.stop_meshing(case)
            elif action == 'assemble':
                return P.assemble(case, bashrc=bashrc)
            elif action == 'patches':
                return {'patches': P.surface_patches(case, {'surface': str(__import__('foamdict').load(Path(case) / 'system' / 'meshDict').get('surfaceFile', '')).strip('"')})}
            if not (Path(case) / P.PARTS_FILE).exists():
                from foamdict import load as _load
                surface = str(_load(Path(case) / 'system' / 'meshDict').get('surfaceFile', '')).strip('"')
                return {'defined': False, 'patches': P.surface_patches(case, {'surface': surface})}
            return dict(P.status(case), defined=True, patches=P.surface_patches(case, P.load(case)))
        except (P.PartsError, KeyError, OSError) as e:
            raise SolveError(str(e))
    if route == 'assemble':
        # the open case is the stator; a new case beside it holds the two meshes joined
        import re
        name = str(body.get('name', '')).strip()
        if not re.fullmatch(r'[A-Za-z0-9_.-]+', name) or name.startswith('.'):
            raise SolveError('the name of the new case may contain only letters, digits, _ - .')
        out = (Path(str(body['folder'])).expanduser().resolve() if body.get('folder') else Path(case).parent) / name
        if out.exists():
            raise SolveError('%s exists already: choose another name' % out)
        try:
            r = sliding.assemble(case, body['rotorDir'], out, body.get('statorPatch') or None, body.get('rotorPatch') or None,
                                 bashrc=bashrc, axis=body.get('axis'), origin=body.get('origin'), rpm=body.get('rpm'),
                                 method='frame' if body.get('method') == 'frame' else 'slidingMesh')
        except sliding.SlidingError as e:
            import shutil
            shutil.rmtree(out, ignore_errors=True)
            raise SolveError(str(e))
        return r
    if route == 'write':
        model = setup.load(case)
        r = setup.write(case, model)
        out = state(case)
        out['written'] = r
        return out
    if route == 'stability':
        return stability.test_piece(case, setup.load(case), bashrc)
    if route == 'run':
        # A mesh that did not pass its checks is a warning (the Run dialog shows it), not a refusal. Only a mesh that is
        # being made at this moment cannot be run: its files change under the solver.
        from mesh_verdict import launch_warning
        if mesher_at_work(case):
            raise SolveError('the mesher is still working on this case: wait until it has finished, or stop it')
        warning = launch_warning(case)
        model = setup.load(case)
        if run.running(case):
            raise SolveError('the solver is already running on this case')
        for clear in HELD:                          # the solver needs the memory the views hold; they read again when asked
            clear()
        fields.give_back()
        fresh = bool(body.get('fresh'))
        old = run.results_of_old_mesh(case)
        if old and not fresh:
            raise SolveError('the saved results (up to time %s) belong to the mesh this case had before: choose Start fresh, which removes them. '
                             'The setup stays as it is.' % old[-1])
        if fresh or old is not None:                # (no saved time, only the old mesh in the processor folders: nothing to ask)
            run.clear(case)
        elif body.get('from') not in (None, ''):
            run.go_back(case, body['from'], model)
            fields._DATA.drop(case)
        setup.write(case, model)
        run.start(case, model, bashrc, mesh=warning)
        return state(case)
    if route == 'study':
        # an angle-of-attack study with the geometry turned: start it (in the background) or stop it
        action = body.get('action', 'start')
        if action == 'stop':
            return {'done': study.stop(case), 'study': study.status(case)}
        if action != 'start':
            raise SolveError('unknown action %s' % action)
        plan = study.start(case, body.get('angles'), int(body.get('threads', 8)), str(body.get('keep', 'last')), build=build,
                           cores=int(body['cores']) if body.get('cores') else None, start_from=str(body.get('start', 'previous')),
                           pictures=bool(body.get('pictures', True)))
        return {'plan': plan, 'study': study.status(case)}
    if route == 'stop':
        text = run.stop(case, bashrc, body.get('how', 'save'))
        out = state(case)
        out['done'] = text
        return out
    if route == 'clear':
        removed = run.clear(case)
        fields._DATA.drop(case)
        out = state(case)
        out['removed'] = removed
        return out
    if route == 'savefile':
        # a hand edit: the file is written as given (a copy of the old one is kept) and the setup stops generating it
        name = casefiles.check_name(body.get('name'))
        casefiles.save(case, name, str(body.get('text', '')), new=bool(body.get('new')))
        by_hand(case, [name])
        return state(case)
    if route == 'deletefile':
        name = casefiles.check_name(body.get('name'))
        kept = casefiles.delete(case, name)
        if has_mesh(case):
            model = setup.load(case)
            if name in model.get('manualFiles', []):
                model['manualFiles'].remove(name)       # (the setup writes it again, if it is one of its files)
                setup.save(case, model)
        return dict(state(case), kept=kept)
    if route == 'putback':
        # a file, or everything, as it was before a write
        r = casefiles.put_back(case, str(body.get('id')), body.get('name') or None)
        if r['keep']:
            model = setup.load(case)
            model.update(keep=True, manualFiles=[])
            setup.save(case, model)
        else:
            by_hand(case, [n for n in r['files'] if not casefiles.is_mesh(n)])
        return dict(state(case), back=r)
    if route == 'keep':
        # "Keep as it is" or the form; run: cores and setFields of a case kept as it is
        if not has_mesh(case):
            raise SolveError('generate the mesh first')
        model = setup.load(case)
        if 'keep' in body:
            model['keep'] = bool(body['keep'])
            if not model['keep']:
                model.pop('keep')
        for key, kind in (('cores', int), ('setFields', bool)):
            if key in body:
                model['run'][key] = max(1, min(kind(body[key]), 1024)) if kind is int else kind(body[key])
        setup.save(case, model)
        return state(case)
    if route == 'dryrun':
        if body.get('action') == 'stop':
            return {'stopped': casefiles.stop_test(case)}
        return test_files(case, bashrc)
    if route == 'mesh':
        # the mesh of a copied tutorial, with the commands of its own script
        return dict(state_after_mesh(case, bashrc))
    if route == 'release':
        model = setup.load(case)
        model['manualFiles'] = [n for n in model['manualFiles'] if n != body['name']]
        setup.save(case, model)
        return state(case)
    if route == 'scene_add':
        # the snapshot set up in the Simulation tab (Snapshots, "New snapshot") added as a recorded view
        model = setup.scene_from_draft(case, setup.load(case))
        setup.save(case, model)
        return state(case)
    if route == 'copy':
        # a copy of this case beside it: mesh, setup and starting files, without results (a rigid-body-motion run
        # beside the rotating-frame one, say; it can start from that one's result: Starting values), or with the
        # latest result to go on from
        return copy_case(case, body)
    raise SolveError('unknown endpoint')


def by_hand(case, names):
    """These files are a person's from now on: the setup writes them no more (nothing to do for a case kept as it is)."""
    if not has_mesh(case):
        return
    model = setup.load(case)
    if model.get('keep'):
        return
    for name in names:
        if name not in model['manualFiles']:
            model['manualFiles'].append(name)
    setup.save(case, model)


def state_after_mesh(case, bashrc):
    done = asis.mesh(case, bashrc)
    return dict(state(case), made=done)


def copy_case(case, body):
    import re
    import shutil
    name = str(body.get('name', '')).strip()
    if not re.fullmatch(r'[A-Za-z0-9_.-]+', name) or name.startswith('.'):
        raise SolveError('the name of the new case may contain only letters, digits, _ - .')
    src = Path(case)
    out = src.parent / name
    if out.exists():
        raise SolveError('%s exists already: choose another name' % out)
    out.mkdir()
    try:
        for sub in ('constant', 'system', '0'):
            if (src / sub).is_dir():
                shutil.copytree(src / sub, out / sub, symlinks=True)
        for f in src.iterdir():
            # (STATUS and run_summary.json go together: the checks of a mesh hold for a copy of it)
            if f.is_file() and (f.suffix in ('.stl', '.obj', '.vtk', '.fms', '.ftr', '.json') or f.name == 'STATUS' or f.name.startswith('log.checkMesh')):
                shutil.copy2(f, out / f.name)
        (out / (name + '.foam')).touch()
        if (src / '.solver' / 'written.json').is_file():
            (out / '.solver').mkdir()                   # (which of the files are the setup's own)
            shutil.copy2(src / '.solver' / 'written.json', out / '.solver' / 'written.json')
        times = setup.saved_times(src)
        if body.get('withResult'):
            # the latest result and the history before it: "Continue" goes on from there, and this case stays as it is
            if run.running(src):
                raise SolveError('the solver is running on this case: stop it first')
            if not times:
                raise SolveError('this case has no saved result to copy')
            shutil.copytree(src / times[-1], out / times[-1], symlinks=True)
            if (src / 'postProcessing').is_dir():
                shutil.copytree(src / 'postProcessing', out / 'postProcessing', symlinks=True)
            for f in (run.LOG, '.solver/run.json'):
                if (src / f).is_file():
                    (out / f).parent.mkdir(exist_ok=True)
                    shutil.copy2(src / f, out / f)
        elif body.get('startFrom', True):
            model = setup.load(out)
            if setup.saved_times(src):
                model['initial']['fromCase'] = src.name
            setup.save(out, model)
    except Exception:
        shutil.rmtree(out, ignore_errors=True)
        raise
    return {'case': str(out), 'name': name, 'startFrom': src.name if times and not body.get('withResult') else None,
            'result': times[-1] if body.get('withResult') else None}


# ------------------------------------------------------------------ results --
def _model(case):
    return setup.load(case) if has_mesh(case) else None


def results_get(route, case, arg, build):
    model = _model(case)
    if route == 'info':
        t = arg('time')
        times, split = fields.all_times(case)
        if t in split:
            fields.join_time(case, t, bashrc_of(build))
        out = fields.info(case, model, t)
        out['clouds'] = parcels.clouds(case, out['time']) if out.get('time') else []
        out['running'] = run.running(case)
        out['compressible'] = bool(model and (model['physics']['flow'] in ('compressible', 'supersonic') or (
            setup.px.flow_of(model) and setup.Ctx(case, model).compressible)))
        # counted in iterations (steady, pseudo-time): the pictures say "iteration", not a time in seconds
        out['iterating'] = bool(model and model['physics'].get('time') in ('steady', 'pseudo'))     # (as Ctx.iterating)
        # a machine whose turbomachinery setup was confirmed (system/turboPost.json): its quantities (relative Mach
        # number, relative total pressure, loss, ...) for plane cuts and surfaces too, as turbo:<id>
        if (Path(case) / turbo.SETUP_FILE).exists() and out.get('times'):
            try:
                tq = turbo.quantities(case, t if t and t in fields.time_dirs(case) else None)
                have = {f['id'] for f in out.get('fields', [])}
                for c in tq['quantities']:
                    if c['group'] in ('relative frame', 'flow') and c['id'] not in have:
                        out['fields'].append({'id': 'turbo:' + c['id'], 'label': c['label'] + ' (turbomachinery)',
                                              'unit': c['unit'], 'group': 'turbomachinery'})
            except turbo.TurboError:
                pass
        return out
    if route == 'stats':
        ensure_fields(case, arg('time'), [arg('field')], model, build)
        return fields.field_stats(case, arg('time'), arg('field'), model)
    if route == 'scenes':
        # the recorded views of the case, each with the times recorded so far
        running = run.running(case)
        return {'scenes': scenes.listing(case, model, settled=running) if model else [], 'running': running}
    if route == 'turbo_setup':
        # turbomachinery: what the case knows (axis, speed, sector, hub/casing/blade/inflow/outflow patches) and the
        # quantities of the time (tools/post/turbo.py)
        out = {'setup': turbo.setup(case, model)}
        t = arg('time')
        if t:
            times, split = fields.all_times(case)
            if t in split:
                fields.join_time(case, t, bashrc_of(build))
            out.update(turbo.quantities(case, t))
        out['stages'] = turbo.stage_rows(case)
        return out
    if route == 'views':
        # the named camera views kept with the case (<case>/pictures/views.json; also the Mesh tab's)
        return {'views': turbo.read_views(case)}
    if route == 'aero_info':
        # external aerodynamics (tools/post/aero.py): far field, walls, reference values, the recorded points
        return aero.info(case)
    if route == 'propeller_info':
        # open-water propeller numbers (tools/post/propeller.py): settings and where they come from, recorded points
        return propeller.info(case)
    if route == 'video_status':
        # a video of a recorded view being made on the server (tools/post/video.py)
        return video.status(case, arg('name') or '')
    raise SolveError('unknown endpoint')


# ----------------------------------------------- pictures and saved views --
def save_picture(case, body):
    """A picture the browser drew (data URL), written into <case>/pictures/<name>.png."""
    import base64
    import binascii
    data = body.get('image') or ''
    if not (isinstance(data, str) and data.startswith('data:image/png;base64,')):
        raise SolveError('not a PNG image')
    try:
        raw = base64.b64decode(data.split(',', 1)[1], validate=True)
    except (ValueError, binascii.Error) as e:
        raise SolveError('invalid image data') from e
    if len(raw) > 200 * 1024 * 1024:
        raise SolveError('the image is too large')
    return turbo.save_files(case, body.get('name') or 'picture', png=raw)


def ensure_fields(case, time, ids, model, build):
    names = {fields.name_parts(i)[0] for i in ids if i}
    flow = model['physics']['flow'] if model else 'incompressible'
    solver = {'compressible': 'fluid', 'supersonic': 'shockFluid', 'vof': 'incompressibleVoF'}.get(flow, 'incompressibleFluid')
    if model and setup.px.flow_of(model):
        solver = setup.Ctx(case, model).solver
    if model and model.get('keep'):
        solver = casefiles.describe(case)['solver'] or solver
    fields.ensure(case, time, names, bashrc_of(build), solver)


IMAGE_TYPES = {'data:image/png;base64,': ('png', bytes.fromhex('89504e470d0a1a0a')),
               'data:image/jpeg;base64,': ('jpg', bytes.fromhex('ffd8ff'))}
_FRAME_LOCK = Lock()


def save_frame(case, body):
    """One frame of an animation, or a snapshot, as the browser drew it: <case>/images/<name>/frame_0001.png (or .jpg).
    index 'next': the number after the highest one in the folder."""
    import base64
    import binascii
    import re
    from tempfile import NamedTemporaryFile

    name = re.sub(r'[^A-Za-z0-9_.-]', '_', str(body.get('name') or 'movie'))[:80].lstrip('.') or 'movie'
    data = body.get('image') or body.get('png', '')
    image_type = next((kind for head, kind in IMAGE_TYPES.items() if isinstance(data, str) and data.startswith(head)), None)
    if image_type is None:
        raise SolveError('not a PNG or JPEG image')
    ext, signature = image_type
    try:
        raw = base64.b64decode(data.split(',', 1)[1], validate=True)
    except (ValueError, binascii.Error) as e:
        raise SolveError('invalid image data') from e
    if len(raw) > 64 * 1024 * 1024:
        raise SolveError('the image is too large')
    if not raw.startswith(signature):
        raise SolveError('the image does not match its format')
    folder = Path(case) / 'images' / name
    folder.mkdir(parents=True, exist_ok=True)
    with _FRAME_LOCK:
        index = body.get('index', 1)
        if index == 'next':
            have = [int(m[1]) for f in folder.iterdir() if (m := stitch.FRAME.fullmatch(f.name))]
            index = max(have, default=0) + 1
        else:
            try:
                index = int(index)
            except (TypeError, ValueError) as e:
                raise SolveError('invalid frame number') from e
        if index < 1:
            raise SolveError('the frame number must be positive')
        target = folder / ('frame_%04d.%s' % (index, ext))
        with NamedTemporaryFile(dir=folder, delete=False) as tmp:
            temp = Path(tmp.name)
            try:
                tmp.write(raw)
                tmp.close()
                temp.replace(target)
            finally:
                temp.unlink(missing_ok=True)
    return {'folder': str(folder), 'name': name, 'file': target.name, 'index': index}


def save_scene(case, body, build):
    """A view of the Results tab kept for recording during the run (tools/solver/setup.py, set_scene), with the size
    of one frame measured on the saved time it was set up on."""
    if not has_mesh(case):
        raise SolveError('this case has no mesh')
    model = setup.load(case)
    scene = dict(body.get('scene') or {})
    time = body.get('time')
    model = setup.set_scene(case, model, body.get('name', ''), scene)
    name = str(body.get('name')).strip()
    if time:
        try:
            times, split = fields.all_times(case)
            if time in split:
                fields.join_time(case, time, bashrc_of(build))
            ensure_fields(case, time, [L.get('of') for L in model['scenes'][name]['layers']], model, build)
            model['scenes'][name]['bytesPerFrame'] = scenes.estimate(case, model, model['scenes'][name], time)
        except (fields.PostError, scenes.SceneError, KeyError) as e:
            model['scenes'][name].pop('bytesPerFrame', None)
            model['scenes'][name]['estimateError'] = str(e)
    setup.save(case, model)
    ctx = setup.Ctx(case, model)
    return {'scenes': scenes.listing(case, model, settled=run.running(case)), 'disk': setup.scene_disk_text(ctx, model['scenes'][name]),
            'problems': [p for p in setup.problems(case, model) if p['where'].startswith('scenes.')]}


def results_post(route, body, case, build):
    if route == 'frame':
        return save_frame(case, body)
    if route == 'scene':
        return save_scene(case, body, build)
    if route == 'scene_remove':
        model = setup.remove_scene(setup.load(case), str(body.get('name', '')))
        setup.save(case, model)
        return {'scenes': scenes.listing(case, model, settled=run.running(case))}
    if route == 'sceneframe':
        return scenes.frame(case, _model(case), str(body.get('name', '')), str(body.get('time', '')),
                            mesh_lines=[int(i) for i in body.get('meshLines') or []])
    if route == 'stitch':
        # the frames of a recording as an animation (and an MP4 when ffmpeg is there): tools/post/stitch.py
        import re
        name = re.sub(r'[^A-Za-z0-9_.-]', '_', str(body.get('name') or ''))[:80].lstrip('.')
        folder = Path(case) / 'images' / name
        if not name or not folder.is_dir():
            raise SolveError('no frames folder images/%s in this case' % name)
        return stitch.stitch(folder, fps=float(body.get('fps', 10)))
    if route == 'picture':
        return save_picture(case, body)
    if route == 'view':
        return {'views': turbo.save_view(case, body.get('name'), body.get('camera'), bool(body.get('remove')))}
    if route == 'turbo_setup':
        return {'setup': turbo.save_setup(case, body.get('values') or {})}
    if route == 'aero':
        # external aerodynamics drawn by the server: the numbers of a result, Cp and y+ along the chord, the polar
        # against reference data (tools/post/aero.py)
        return aero.run_view(case, str(body.get('view', '')), body.get('options') or {}, save=body.get('save') or None,
                             join=lambda t: fields.join_time(case, t, bashrc_of(build)))
    if route == 'propeller':
        # open-water propeller numbers drawn by the server: KT, 10KQ, eta0 of a result, thrust and torque against time,
        # the open-water curve against a reference (tools/post/propeller.py)
        return propeller.run_view(case, str(body.get('view', '')), body.get('options') or {}, save=body.get('save') or None,
                                  join=lambda t: fields.join_time(case, t, bashrc_of(build)))
    if route == 'video':
        # frames of a recorded view drawn on the server and stitched into a video (tools/post/video.py)
        return video.start(case, str(body.get('name', '')), fps=body.get('fps', 30), results=bool(body.get('fromResults')),
                           every=body.get('every', 1), size=body.get('size') or None, bashrc=bashrc_of(build),
                           mesh_lines=bool(body.get('meshLines')))
    if route == 'turbo':
        # a turbomachinery view drawn by the server (PNG, CSV) or the performance numbers: tools/post/turbo.py
        return turbo.run_view(case, str(body.get('view', '')), body.get('options') or {}, save=body.get('save') or None,
                              join=lambda t: fields.join_time(case, t, bashrc_of(build)))
    model = _model(case)
    time, fid = body.get('time'), body.get('field', 'p')
    times, split = fields.all_times(case)
    if time in split:
        fields.join_time(case, time, bashrc_of(build))
    if route == 'surface':
        kind = body.get('kind')
        seed = body.get('seed') or {}
        if kind == 'streamlines' and isinstance(seed, dict) and seed.get('tipgap'):
            # the leakage paths over a blade tip, followed in the rotating frame (tools/post/turbo.py)
            return {'parts': [turbo.tip_paths_lines(case, time, body.get('count', 90))]}
        if isinstance(fid, str) and fid.startswith('turbo:') and kind in ('slice', 'patches'):
            # a quantity of the turbomachinery views (relative Mach number, loss, ...) on a plane cut or patches
            parts = turbo.layer(case, time, kind, fid[len('turbo:'):], body.get('origin'), body.get('normal'), body.get('patches'))
            if kind == 'slice' and body.get('meshLines') and parts:
                parts[0].update(fields.plane_lines(case, time, 'p', body['origin'], body['normal'], model))
            return {'parts': parts}
        if kind == 'particles':
            return {'parts': [parcels.payload(case, time, str(fid), str(body.get('cloud', '')), bashrc_of(build))]}
        ensure_fields(case, time, [fid, body.get('of')], model, build)
        if kind == 'outline':
            return {'parts': [fields.outline(case, time, body.get('patches'))]}
        if kind == 'patches':
            return {'parts': fields.patches(case, time, fid, body.get('patches', []), model)}
        if kind == 'slice':
            part = fields.slice(case, time, fid, body['origin'], body['normal'], model)
            if body.get('meshLines'):                   # (only when asked for: on a large mesh they are as much again)
                part.update(fields.plane_lines(case, time, fid, body['origin'], body['normal'], model))
            return {'parts': [part]}
        if kind == 'iso':
            return {'parts': [fields.iso(case, time, body['of'], body['value'], fid, model, max(0.0, float(body.get('offWalls') or 0.0)))]}
        if kind == 'streamlines':
            return {'parts': [fields.streamlines(case, time, fid, body.get('seed', {}), body.get('count', 100), model)]}
        if kind == 'vectors':
            return {'parts': [fields.vectors(case, time, fid, body['origin'], body['normal'], body.get('count', 1500),
                                             body.get('scale', 1.0), model)]}
        raise SolveError('unknown kind of surface: %s' % kind)
    if route == 'line':
        ids = [i for i in (body.get('fields') or [fid]) if i][:6]
        ensure_fields(case, time, ids, model, build)
        return fields.along_line(case, time, ids, body['from'], body['to'], body.get('points', 200), model)
    if route == 'report':
        ensure_fields(case, time, [fid], model, build)
        return {'rows': fields.report(case, time, fid, body.get('patches', []), model)}
    raise SolveError('unknown endpoint')
