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
import run  # noqa: E402
import fields  # noqa: E402
import scenes  # noqa: E402
import stitch  # noqa: E402
import sliding  # noqa: E402
import cht  # noqa: E402


class SolveError(Exception):
    pass


ERRORS = (SolveError, setup.SetupError, run.RunError, fields.PostError, scenes.SceneError, stitch.StitchError)
EDITABLE = ('0/', 'constant/', 'system/')


def bashrc_of(build):
    f = Path(build) / 'openfoam_bashrc'
    return f.read_text().strip() if f.exists() else '/opt/openfoam13/etc/bashrc'


def has_mesh(case):
    return (Path(case) / 'constant' / 'polyMesh' / 'boundary').exists()


def state(case):
    """Everything the Solver tab shows for a case."""
    if not has_mesh(case):
        return {'hasMesh': False}
    model = setup.load(case)
    out = setup.form(case, model)
    out['hasMesh'] = True
    out['status'] = run.status(case)
    out['manualFiles'] = model.get('manualFiles', [])
    return out


def safe_name(case, name):
    """A file of the case the tab may show or edit: a plain file below 0/, constant/ or system/."""
    name = str(name).replace('\\', '/')
    if not name.startswith(EDITABLE) or '..' in name.split('/') or name.startswith('constant/polyMesh'):
        raise SolveError('not a case file the solver tab handles: %s' % name)
    p = (Path(case) / name).resolve()
    if Path(case).resolve() not in p.parents:
        raise SolveError('not inside the case: %s' % name)
    return p


def get(route, case, arg):
    if route == 'state':
        return state(case)
    if route == 'status':
        model = setup.load(case)
        return {'status': run.status(case), 'progress': run.progress(case), 'monitors': run.monitors(case, model)}
    if route == 'monitors_csv':
        # every monitored history at full length; also written into the case (monitors/), to be found again
        files = run.monitor_csv(case, setup.load(case))
        folder = Path(case) / 'monitors'
        folder.mkdir(exist_ok=True)
        for name, text in files.items():
            (folder / name).write_text(text)
        return {'folder': str(folder), 'files': [{'name': n, 'text': t} for n, t in files.items()]}
    if route == 'review':
        model = setup.load(case)
        r = setup.review(case, model)
        r['clear'] = run.clear_plan(case)
        return r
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
    raise SolveError('unknown endpoint')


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
    if route == 'setmany':
        model = setup.set_many(case, setup.load(case), body.get('patches', []), body['key'], body.get('value'))
        setup.save(case, model)
        return state(case)
    if route == 'add_solid':
        # conjugate heat transfer: a new case beside the open one, with a solid wall behind the chosen walls
        import re
        name = str(body.get('name', '')).strip()
        if not re.fullmatch(r'[A-Za-z0-9_.-]+', name) or name.startswith('.'):
            raise SolveError('give the new case a name of letters, digits, _ - .')
        out = (Path(str(body['folder'])).expanduser().resolve() if body.get('folder') else Path(case).parent) / name
        if out.exists():
            raise SolveError('%s exists already: choose another name' % out)
        try:
            return cht.add_solid(case, out, list(body.get('patches') or []), body.get('thickness'), body.get('layers', 10),
                                 'solid', body.get('material', 'steel'), bashrc)
        except (cht.ChtError, ValueError, TypeError) as e:
            import shutil
            shutil.rmtree(out, ignore_errors=True)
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
            elif action == 'prepare':
                return P.prepare(case, body['part'], bool(body.get('force')))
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
            raise SolveError('give the new case a name of letters, digits, _ - .')
        out = (Path(str(body['folder'])).expanduser().resolve() if body.get('folder') else Path(case).parent) / name
        if out.exists():
            raise SolveError('%s exists already: choose another name' % out)
        try:
            r = sliding.assemble(case, body['rotorDir'], out, body.get('statorPatch') or None, body.get('rotorPatch') or None,
                                 bashrc=bashrc, axis=body.get('axis'), origin=body.get('origin'), rpm=body.get('rpm'))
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
    if route == 'run':
        model = setup.load(case)
        if run.running(case):
            raise SolveError('the solver is already running on this case')
        fresh = bool(body.get('fresh'))
        if fresh:
            run.clear(case)
        setup.write(case, model)
        run.start(case, model, bashrc)
        return state(case)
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
        # a hand edit: the file is written as given and the setup stops generating it
        name = body['name']
        p = safe_name(case, name)
        model = setup.load(case)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(body.get('text', ''))
        if name not in model['manualFiles']:
            model['manualFiles'].append(name)
        setup.save(case, model)
        return state(case)
    if route == 'release':
        model = setup.load(case)
        model['manualFiles'] = [n for n in model['manualFiles'] if n != body['name']]
        setup.save(case, model)
        return state(case)
    raise SolveError('unknown endpoint')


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
        out['running'] = run.running(case)
        out['compressible'] = bool(model and model['physics']['flow'] in ('compressible', 'supersonic'))
        # counted in iterations (steady, pseudo-time): the pictures say "iteration", not a time in seconds
        out['iterating'] = bool(model and model['physics'].get('time') in ('steady', 'pseudo'))     # (as Ctx.iterating)
        return out
    if route == 'stats':
        ensure_fields(case, arg('time'), [arg('field')], model, build)
        return fields.field_stats(case, arg('time'), arg('field'), model)
    if route == 'scenes':
        # the recorded views of the case, each with the times recorded so far
        running = run.running(case)
        return {'scenes': scenes.listing(case, model, settled=running) if model else [], 'running': running}
    raise SolveError('unknown endpoint')


def ensure_fields(case, time, ids, model, build):
    names = {i.split(':')[0] for i in ids if i}
    flow = model['physics']['flow'] if model else 'incompressible'
    solver = {'compressible': 'fluid', 'supersonic': 'shockFluid', 'vof': 'incompressibleVoF'}.get(flow, 'incompressibleFluid')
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
        return scenes.frame(case, _model(case), str(body.get('name', '')), str(body.get('time', '')))
    if route == 'stitch':
        # the frames of a recording as an animation (and an MP4 when ffmpeg is there): tools/post/stitch.py
        import re
        name = re.sub(r'[^A-Za-z0-9_.-]', '_', str(body.get('name') or ''))[:80].lstrip('.')
        folder = Path(case) / 'images' / name
        if not name or not folder.is_dir():
            raise SolveError('no frames folder images/%s in this case' % name)
        return stitch.stitch(folder, fps=float(body.get('fps', 10)))
    model = _model(case)
    time, fid = body.get('time'), body.get('field', 'p')
    times, split = fields.all_times(case)
    if time in split:
        fields.join_time(case, time, bashrc_of(build))
    if route == 'surface':
        kind = body.get('kind')
        ensure_fields(case, time, [fid, body.get('of')], model, build)
        if kind == 'outline':
            return {'parts': [fields.outline(case, time, body.get('patches'))]}
        if kind == 'patches':
            return {'parts': fields.patches(case, time, fid, body.get('patches', []), model)}
        if kind == 'slice':
            return {'parts': [fields.slice(case, time, fid, body['origin'], body['normal'], model)]}
        if kind == 'iso':
            return {'parts': [fields.iso(case, time, body['of'], body['value'], fid, model)]}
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
