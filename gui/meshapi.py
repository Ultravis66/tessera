# SPDX-License-Identifier: GPL-3.0-or-later
"""Mesh steps and OpenFOAM's own programs, for the page (/api/mesh/...): make a mesh 2D, scale, mirror, refine or join
meshes, read the mesh of another program (tools/solver/meshsteps.py), and run any OpenFOAM program on a case
(tools/solver/programs.py)."""
import re
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
_d = str(HERE.parent / 'tools' / 'solver')
if _d not in sys.path:
    sys.path.insert(0, _d)

import meshsteps  # noqa: E402
import programs  # noqa: E402
sys.path.insert(1, str(HERE.parent / 'tools' / 'preprocess'))
import outline  # noqa: E402

ERRORS = (meshsteps.StepError, outline.OutlineError)


def _dst(mcp, body, beside=None):
    """The folder of the new case: its name, in the chosen folder, or beside the case it is made from."""
    name = str(body.get('name') or '').strip().replace(' ', '_')
    if not re.fullmatch(r'[A-Za-z0-9_][A-Za-z0-9_.+-]*', name):
        raise meshsteps.StepError('give the new case a name of letters, digits, _ . -')
    folder = str(body.get('folder') or '').strip()
    if folder:
        parent = Path(folder).expanduser()
        if not parent.is_dir():
            raise meshsteps.StepError('no such folder: %s' % parent)
        parent = parent.resolve()
    elif beside is not None:
        parent = beside.parent if mcp.root_of(beside.parent) is not None and beside != mcp.root_of(beside) else mcp.WORK_ROOT
    else:
        parent = mcp.WORK_ROOT
    if (parent / 'system' / 'meshDict').exists():
        raise meshsteps.StepError('%s is itself a case: choose the folder above it' % parent)
    if mcp.root_of(parent / name) is None:
        mcp.add_case_root(str(parent))
    dst = (parent / name).resolve()
    if dst.exists():
        raise meshsteps.StepError('%s exists already; choose another name' % dst)
    return dst


def _threads(body):
    try:
        return max(1, min(256, int(body.get('threads') or 8)))
    except (TypeError, ValueError):
        return 8


def browse(where, exts, mcp):
    """The folders and files of a folder, for the page's file dialog. exts: the endings to show, separated by commas; empty: all."""
    d = Path(where or str(mcp.WORK_ROOT)).expanduser()
    if d.is_file():
        d = d.parent
    if not d.is_dir():
        raise meshsteps.StepError('no such folder: %s' % d)
    d = d.resolve()
    want = {e for e in exts.lower().split(',') if e}
    folders, files = [], []
    try:
        for e in sorted(d.iterdir(), key=lambda e: e.name.lower()):
            if e.name.startswith('.'):
                continue
            if e.is_dir():
                folders.append(e.name)
            elif not want or e.suffix.lower() in want:
                files.append({'name': e.name, 'size': e.stat().st_size})
    except OSError as e:
        raise meshsteps.StepError('cannot read %s: %s' % (d, e.strerror or e))
    return {'dir': str(d), 'parent': str(d.parent) if d.parent != d else None, 'folders': folders, 'files': files[:2000]}


def get(route, arg, mcp):
    if route == 'steps':
        return {'steps': meshsteps.catalogue()}
    if route == 'outlines':
        return {'shapes': outline.catalogue()}
    if route == 'browse':
        return browse(arg('dir', ''), arg('ext', ''), mcp)
    case = mcp.case_dir(arg('case', '')) if arg('case') else None
    if route == 'form':
        return meshsteps.step_form(case, arg('step', ''))
    if route == 'programs':
        return {'programs': programs.catalogue(mcp.BUILD)}
    if route == 'program':
        return programs.describe(mcp.BUILD, arg('name', ''), case)
    if route == 'program_template':
        return {'text': programs.template_text(mcp.BUILD, arg('path', ''))}
    if case is None:
        raise meshsteps.StepError('open a case first')
    if route == 'program_state':
        return programs.state(case)
    if route == 'state':
        return meshsteps.state(case)
    if route == 'patches':
        return {'patches': meshsteps.patches_of(case)}
    raise meshsteps.StepError('unknown request: %s' % route)


def outline_view(body):
    """The drawing of an outline while it is typed; with a file: the rows in it."""
    if body.get('file'):
        try:
            return {'rows': outline.read_table(Path(str(body['file'])).expanduser().read_text(errors='replace'))}
        except OSError as e:
            raise outline.OutlineError('cannot read the file: %s' % (e.strerror or e))
    rows, own = (body['rows'], None) if body.get('rows') is not None else outline.shape(str(body.get('shape')), body.get('values'))
    out = dict(outline.preview(rows, body.get('segments') or outline.SEGMENTS), rows=rows)
    if own:
        out['thickness'] = own
    return out


def post(route, body, mcp, busy):
    """busy(case): does a mesher or a solver work in this case?"""
    if route == 'outline':
        return outline_view(body)
    if route == 'program_example':
        return programs.copy_example(mcp.BUILD, body.get('example'), _dst(mcp, body))
    if route == 'step':
        s = meshsteps.STEPS.get(str(body.get('step')))
        if s is None:
            raise meshsteps.StepError('no such step: %s' % body.get('step'))
        values = dict(body.get('values') or {})
        if values.get('upload'):
            up = (mcp.WORK_ROOT / '.uploads' / str(values.pop('upload'))).resolve()
            if (mcp.WORK_ROOT / '.uploads') not in up.parents or not up.is_file():
                raise meshsteps.StepError('upload not found; send the file again')
            values['file'] = str(up)
        if values.get('other'):
            values['other'] = str(mcp.case_dir(values['other']))
        if s.creates:
            meshsteps.prepare(None, s.id, values)              # says no before a folder is made
            dst = _dst(mcp, body)
            r = meshsteps.start(None, mcp.BUILD, s.id, values, dst, _threads(body))
            r['title'] = s.title
            return r
        case = mcp.case_dir(body.get('case', ''))
        if busy(case):
            raise meshsteps.StepError('the case is being worked on; wait until that has finished')
        with mcp.case_operation(case.parent):
            dst = None
            if not body.get('inPlace'):
                meshsteps.prepare(case, s.id, values)
                dst = _dst(mcp, body, beside=case)
            r = meshsteps.start(case, mcp.BUILD, s.id, values, dst, _threads(body))
        r['title'] = s.title
        return r
    case = mcp.case_dir(body.get('case', ''))
    if route == 'program_test':
        return {'problem': programs.test_dict(mcp.BUILD, case, str(body.get('dictPath') or ''), str(body.get('dictText') or ''))}
    if route == 'program_stop':
        if programs.running(case):
            (case / 'STOP').touch()
        return {'stopping': True}
    if busy(case) or programs.running(case):
        raise meshsteps.StepError('the case is being worked on; wait until that has finished')
    if route == 'program_run':
        with mcp.case_operation(case.parent):
            return programs.start(case, mcp.BUILD, str(body.get('name') or ''), body.get('values') or {}, body.get('dictPath'), body.get('dictText'), body.get('keep', True) is not False)
    if route == 'program_back':
        with mcp.case_operation(case.parent):
            return programs.put_back(case)
    if route == 'undo':
        with mcp.case_operation(case.parent):
            return meshsteps.undo(case)
    raise meshsteps.StepError('unknown request: %s' % route)


def drop_upload(folder):
    shutil.rmtree(folder, ignore_errors=True)
