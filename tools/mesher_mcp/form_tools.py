# SPDX-License-Identifier: GPL-3.0-or-later
"""Two tools of the assistant that the solver form alone does not give it: the lists of a setup (porous regions, heat
sources, fans, species, injectors, monitors, stages: solver_rows) and looking at a picture (look_at_picture).

The lists are the ones the Simulation page shows with "Add ...": read from the same form, changed by the same functions
as its buttons (gui/solve.py, routes rows, monitor and stage), so a list that a later version adds is there at once.

A picture goes to the model as a picture: the result carries it under IMAGE, and whoever talks to the model (the MCP
protocol in server.py, the chat in gui/server.py) puts it where that model wants pictures."""
import base64
import io
import time
from pathlib import Path

m = None                    # tools/mesher_mcp/server.py, set by bind()
IMAGE = '_image'            # the key of a result that holds a picture: {'mime', 'data' (base64)}
ASKED = {}                  # pictures the 3D view was asked for: name -> when (it makes them a moment later)
SIDE = 1568                 # longest side sent, in pixels: more is scaled down by the models anyway


# ------------------------------------------------------------------ lists of a solver setup ---

def _lists(form):
    """The lists of the form: {name: {title, section, kinds, rows}}, as its "Add" entries and "Remove" buttons say."""
    out = {}
    for s in form['sections']:
        for f in s['fields']:
            action = f.get('action') or ''
            if f.get('type') == 'add':
                out.setdefault(f.get('list') or 'monitors', {'rows': []}).update(
                    title=f['label'], section=s['id'], help=f.get('help'),
                    kinds={o[0]: o[1] for o in f.get('options') or [] if isinstance(o, (list, tuple)) and o[0]})
            elif action == 'stage-add':
                out.setdefault('stages', {'rows': []}).update(title=f['label'], section=s['id'], help=f.get('help'), kinds={})
            for start, name in (('row-remove:', None), ('monitor-remove:', 'monitors'), ('stage-remove:', 'stages')):
                if action.startswith(start):
                    where = action[len(start):]
                    key, row = (name, where) if name else where.rsplit('.', 1)
                    out.setdefault(key, {'rows': []})['rows'].append({'row': row, 'what': f['label']})
    return {k: v for k, v in out.items() if 'title' in v or v['rows']}


def _edit(S_, p, model, name, action, kind=None, row=None):
    if name == 'monitors':
        return S_.monitor_edit(p, model, action, kind=kind, mid=row)
    if name == 'stages':
        return S_.stage_edit(p, model, action, row)
    module, key = name.split('.', 1)
    return S_.px.row_edit(p, model, module, key, action, kind=kind, row=row)


def _of_row(paths, row):
    return [q for q in paths if q and '.%s.' % row in q]


def t_solver_rows(a):
    S_, R_ = m._solver()
    p = m._solver_case(a)
    action = a.get('action') or 'list'
    form = S_.form(p, S_.load(p))
    lists = _lists(form)
    if action == 'list':
        values = m._form_values(form)
        for v in lists.values():
            for r in v['rows']:
                r['values'] = {q: values[q] for q in _of_row(values, r['row'])}
        return {'case': str(p), 'lists': lists,
                'note': 'add: list, kind and values; remove: list and row; a value of a row that is there is changed with solver_set'}
    name = a.get('list')
    if name not in lists:
        raise m.ToolError('no list %s in this setup; the lists are: %s. Lists of a model (species, injectors, ...) appear when '
                          'the model is chosen (solver_get, solver_set)' % (name, ', '.join(lists) or 'none'))
    f = p / S_.SETUP_FILE
    saved = f.read_text() if f.exists() else None
    before = m._form_values(form)
    try:
        if action == 'remove':
            rows = [r['row'] for r in lists[name]['rows']]
            if a.get('row') not in rows:
                raise m.ToolError('no row %s in %s; its rows: %s' % (a.get('row'), name, ', '.join(rows) or 'none'))
            S_.save(p, _edit(S_, p, S_.load(p), name, 'remove', row=a['row']))
            form, row = S_.form(p, S_.load(p)), a['row']
        elif action == 'add':
            kinds = lists[name].get('kinds') or {}
            if kinds and a.get('kind') not in kinds:
                raise m.ToolError('kind is one of %s' % ', '.join('%s (%s)' % k for k in kinds.items()))
            had = {r['row'] for r in lists[name]['rows']}
            S_.save(p, _edit(S_, p, S_.load(p), name, 'add', kind=a.get('kind')))
            form = S_.form(p, S_.load(p))
            new = [r['row'] for r in _lists(form)[name]['rows'] if r['row'] not in had]
            if len(new) != 1:
                raise m.ToolError('the row could not be added')
            row = new[0]
            form = _fill(S_, p, form, row, a.get('values') or {})
        else:
            raise m.ToolError('action is list, add or remove')
    except Exception as e:
        # all or nothing: the setup goes back to what it was
        if saved is None:
            f.unlink(missing_ok=True)
        else:
            f.write_text(saved)
        if isinstance(e, S_.SetupError):
            raise m.ToolError('%s (nothing was changed)' % e)
        raise
    m._browser_refresh('solve', p)
    after = m._form_values(form)
    out = {'case': str(p), 'list': name, 'row': row, 'problems': m._problems(form['problems']), 'ready': form['ready'],
           'note': 'saved in the setup (%s); the OpenFOAM files are written by solver_write' % S_.SETUP_FILE}
    if action == 'add':
        out['fields'] = [m._field_short(q) for s in form['sections'] for q in s['fields'] if q.get('path') and '.%s.' % row in q['path']]
    others = [k for k in after if k in before and before[k] != after[k]]
    if others:
        out['changed'] = [{'path': k, 'from': before[k], 'to': after[k]} for k in others]
    return out


def _fill(S_, p, form, row, values):
    """The values of a new row, by the last part of their path ("shape") or the whole path. One value can bring another
    field into the form (a box has corners, a sphere a radius), so what is not there yet waits for the others."""
    if not isinstance(values, dict):
        raise m.ToolError('values: an object of field -> value, e.g. {"shape": "box"}')
    left = dict(values)
    while left:
        there = {q.split('.%s.' % row, 1)[1]: q for q in _of_row(m._form_values(form), row)}
        done = [k for k in left if k in there or k in there.values()]
        if not done:
            raise m.ToolError('%s: no such value here (nothing was changed); this row has %s' % (', '.join(left), ', '.join(there)))
        for k in done:
            value = left.pop(k)
            m.no_code(value)
            try:
                S_.save(p, S_.set_value(p, S_.load(p), there.get(k, k), value))
            except S_.SetupError as e:
                raise m.ToolError('%s: %s (nothing was changed)' % (k, e))
        form = S_.form(p, S_.load(p))
    return form


# ------------------------------------------------------------------------------- pictures ---

def _pictures(p):
    files = [f for f in p.rglob('*') if f.suffix.lower() in ('.png', '.jpg', '.jpeg') and f.is_file()
             and not f.name.startswith('frame_')]
    return sorted(files, key=lambda f: -f.stat().st_mtime)


def fresh(f):
    return time.time() - f.stat().st_mtime < 20


def whole(f):
    """Is a picture written to its end? (one that is being written this moment is waited for)"""
    with open(f, 'rb') as h:
        head = h.read(8)
        h.seek(max(0, f.stat().st_size - 16))
        end = h.read()
    return b'IEND' in end if head[:4] == b'\x89PNG' else b'\xff\xd9' in end if head[:2] == b'\xff\xd8' else False


def _find(a):
    name = str(a.get('picture') or '')
    base = m.case_dir(a['case']) if a.get('case') else None
    cands = [Path(name)] if name.startswith('/') else [q / name for q in ([base / 'pictures', base] if base else [])]
    if not name.startswith('/'):
        cands.append(m.assistant_home() / 'work' / name)
        if name.startswith('.assistant/work/'):         # (as its scripts report the path)
            cands.append(m.assistant_home().parent / name)
    cands += [Path(str(c) + '.png') for c in cands if not c.suffix]
    # one the 3D view was asked for a moment ago is made by the page: wait for it (not for ever: no page may be open)
    asked = ASKED.get(Path(name).stem, 0)
    until = time.time() + (30 if asked else 0)
    if not asked and any(c.is_file() and fresh(c) for c in cands):
        until += 5
    while True:
        for c in cands:
            if c.is_file() and c.stat().st_mtime >= asked - 1 and (not fresh(c) or whole(c)):
                return c.resolve()
        if time.time() >= until:
            break
        time.sleep(0.5)
    for c in cands:
        if c.is_file() and not asked:
            return c.resolve()
    if asked:
        raise m.ToolError('the page has not made the picture %s: the GUI must be open in a browser, with this case selected' % name)
    raise m.ToolError('no picture %s%s; look_at_picture without a name lists them' % (name, ' in ' + str(base) if base else ''))


def shrink(data):
    """A picture as the models want it: at most SIDE pixels, PNG, or JPEG where that is much smaller. -> (mime, bytes, size)"""
    try:
        from PIL import Image
    except ImportError:
        kind = 'image/png' if data[:4] == b'\x89PNG' else 'image/jpeg' if data[:2] == b'\xff\xd8' else None
        if kind is None or len(data) > 3_500_000:
            raise m.ToolError('this picture is too large to send as it is (the Python package Pillow would scale it down)')
        return kind, data, None
    try:
        im = Image.open(io.BytesIO(data))
        im.load()
    except Exception as e:          # noqa: BLE001  (Pillow raises many kinds for a broken file)
        raise m.ToolError('this file is not a readable picture: %s' % e)
    size = im.size
    im = im.convert('RGBA') if im.mode in ('P', 'LA', 'RGBA') else im.convert('RGB')
    if im.mode == 'RGBA':           # on white, as a page shows it
        white = Image.new('RGBA', im.size, (255, 255, 255, 255))
        im = Image.alpha_composite(white, im).convert('RGB')
    if max(im.size) > SIDE:
        k = SIDE / max(im.size)
        im = im.resize((max(1, round(im.size[0] * k)), max(1, round(im.size[1] * k))), Image.LANCZOS)
    out = io.BytesIO()
    im.save(out, 'PNG', optimize=True)
    if out.tell() > 1_200_000:
        out = io.BytesIO()
        im.save(out, 'JPEG', quality=88)
        return 'image/jpeg', out.getvalue(), size
    return 'image/png', out.getvalue(), size


def t_look_at_picture(a):
    if not a.get('picture'):
        if not a.get('case'):
            raise m.ToolError('case and picture, or a case alone for the list of its pictures')
        p = m.case_dir(a['case'])
        found = _pictures(p)
        return {'case': str(p), 'pictures': [{'picture': str(f.relative_to(p)), 'made': time.strftime('%Y-%m-%d %H:%M', time.localtime(f.stat().st_mtime))}
                                             for f in found[:60]], 'more': max(0, len(found) - 60)}
    f = _find(a)
    if m.root_of(f) is None:
        raise m.ToolError('only pictures inside the case folders can be looked at')
    if f.suffix.lower() not in ('.png', '.jpg', '.jpeg'):
        raise m.ToolError('only .png and .jpg pictures can be looked at')
    if f.stat().st_size > 40_000_000:
        raise m.ToolError('the file is larger than 40 MB')
    mime, data, size = shrink(f.read_bytes())
    return {'picture': str(f), 'pixels': list(size) if size else None, IMAGE: {'mime': mime, 'data': base64.b64encode(data).decode()}}


def bind(server):
    global m
    m = server
    case = {'case': {'type': 'string'}}
    tools = {
        'solver_rows': (m._guarded(t_solver_rows), 'The lists of a solver setup, as the "Add ..." entries of the Simulation page: porous regions '
                        '(also conducting fins and foams), heat sources, body forces, fans, actuator disks, temperature limits '
                        '(porous.items), species, injectors, bodies of a chosen model, monitors, stages of a staged start. action list: '
                        'every list with its kinds and rows; add: a row of a kind with its values {field: value} (fields by their short '
                        'name, e.g. {"name": "fins", "shape": "zone_core", "d": 1e8}; add without values first shows them); remove: a row. '
                        'Only add or remove after the user agreed. All or nothing: a refused value leaves the setup as it was.',
                        case | {'action': {'type': 'string', 'enum': ['list', 'add', 'remove']}, 'list': {'type': 'string'},
                                'kind': {'type': 'string'}, 'row': {'type': 'string'}, 'values': {'type': 'object'}}, ['case']),
        'look_at_picture': (m._guarded(t_look_at_picture), 'Look at a picture (.png, .jpg): you get the picture itself, so say what you see in it, '
                            'not what you expect. Without picture: the list of a case\'s pictures. To see the 3D view: viewer action '
                            'picture with save <a new name>, then look_at_picture with that name (the page makes it within seconds; the GUI must be '
                            'open with the case selected). Pictures of the results tools and of your own scripts '
                            '(file name in the scripts\' folder, without a case) can be looked at too.',
                            case | {'picture': {'type': 'string'}}, []),
    }
    return tools, {'look_at_picture'}
