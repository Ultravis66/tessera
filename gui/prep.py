# SPDX-License-Identifier: GPL-3.0-or-later
"""Pre-processor tab: one working surface held in memory, edited through the
operations of tools/preprocess/surface.py, with undo, and exported as a geometry
file or a new case. Nothing is written until the user exports.

The tab works on STATE. Every function takes an optional session (new_session()) instead:
the assistant's pre-processing tools (tools/mesher_mcp/server.py, prep_inspect and
prep_apply) go through the same functions on a session of their own, so they never
replace the surface the user has open in the tab."""
import base64
import re
import sys
import tempfile
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'tools' / 'preprocess'))
from surface import Model, OpError  # noqa: E402

GEOMETRY_TYPES = ('.stl', '.fms', '.ftr', '.obj', '.vtk')
# CAD files (exact geometry): read through the optional CAD import (tools/preprocess/cad.py)
CAD_TYPES = ('.step', '.stp', '.iges', '.igs', '.brep')
OPEN_TYPES = GEOMETRY_TYPES + CAD_TYPES


def cad_available():
    """Whether CAD files can be read here (the optional Gmsh package is found)."""
    try:
        import cad
        return cad.available()
    except Exception:
        return False
UNDO_LEVELS = 15


def new_session():
    return {'model': None, 'history': [], 'undo': []}


STATE = new_session()


class PrepError(Exception):
    pass


def _b64(a, dtype):
    return base64.b64encode(np.ascontiguousarray(a, dtype=dtype).tobytes()).decode()


def _model(st=None):
    st = STATE if st is None else st
    if st['model'] is None:
        raise PrepError('open a geometry file first')
    return st['model']


def state(st=None):
    st = STATE if st is None else st
    m = st['model']
    if m is None:
        return {'loaded': False, 'history': [], 'canUndo': False}
    s = m.state()
    s.update(loaded=True, history=list(st['history']), canUndo=bool(st['undo']))
    return s


def open_file(path, st=None, per_circle=48, max_size=0.05):
    """per_circle, max_size: how fine a CAD file's triangles are (tools/preprocess/cad.py)."""
    st = STATE if st is None else st
    path = Path(path).expanduser().resolve()
    if not path.is_file():
        raise PrepError('no such file: %s' % path)
    if path.suffix.lower() not in OPEN_TYPES:
        raise PrepError('geometry must be one of %s' % ', '.join(OPEN_TYPES))
    try:
        m = Model.load(path, per_circle, max_size)
    except OpError as e:
        raise PrepError(str(e))
    except Exception as e:
        raise PrepError('could not read %s: %s' % (path.name, e))
    if not len(m.T):
        raise PrepError('%s holds no triangles' % path.name)
    st.update(model=m, history=['open %s' % path.name] + ['  %s' % n for n in getattr(m, 'notes', [])], undo=[])
    return state(st)


def geometry():
    """Every patch as its own surface, in the format the viewer builds from.
    Triangles keep the model's order within the patch, so a picked triangle's
    index in the viewer is its index within the patch."""
    m = _model()
    out = []
    for i, p in enumerate(m.patches):
        tri = m.T[m.R == i]
        used, inv = np.unique(tri, return_inverse=True)
        local = inv.reshape(-1, 3)
        pts = m.P[used]
        e = np.sort(np.vstack([local[:, [0, 1]], local[:, [1, 2]], local[:, [2, 0]]]), 1)
        e = np.unique(e, axis=0) if len(e) else e
        out.append({'name': p['name'], 'type': p['type'],
                    'positions': _b64(pts, np.float32), 'triangles': _b64(local, np.uint32),
                    'edgePositions': _b64(pts, np.float32), 'edges': _b64(e, np.uint32),
                    'nTriangles': int(len(tri)), 'nFaces': int(len(tri))})
    lo, hi = m.P.min(0), m.P.max(0)
    return {'patches': out, 'bounds': [lo.tolist(), hi.tolist()]}


# Operations that make a shape of their own: with nothing open they start a new geometry (a wing section made
# here, a box or a sphere as the first part) instead of asking for a file.
NEW_SHAPE_OPS = ('add_airfoil', 'add_outline', 'add_box', 'add_sphere', 'add_cylinder')


def apply(op, args, st=None):
    st = STATE if st is None else st
    if st['model'] is None and op in NEW_SHAPE_OPS:
        st.update(model=Model(np.zeros((0, 3)), np.zeros((0, 3), np.int64), np.zeros(0, np.int64), [], 'new'),
                  history=['new geometry'], undo=[])
    m = _model(st)
    before = m.copy()
    try:
        text = m.apply(op, **(args or {}))
    except OpError as e:
        st['model'] = before
        raise PrepError(str(e))
    except Exception as e:
        st['model'] = before
        raise PrepError('%s failed: %s' % (op, e))
    st['undo'].append((before, len(st['history'])))
    del st['undo'][:-UNDO_LEVELS]
    st['history'].append(text)
    s = state(st)
    s['done'] = text
    return s


def undo(st=None):
    st = STATE if st is None else st
    if not st['undo']:
        raise PrepError('nothing to undo')
    model, n = st['undo'].pop()
    st['model'] = model if len(model.T) else None     # back before a shape made from nothing: nothing open
    del st['history'][n:]
    if st['model'] is None:
        st['history'] = []
    return state(st)


def export_target(body, work_root):
    """The file export() writes: <work root>/.preprocess/<name>.<format>."""
    name = re.sub(r'[^A-Za-z0-9_.-]', '_', (body.get('name') or '').strip())
    if not name or name.startswith('.'):
        raise PrepError('give it a name (letters, digits, _ - .)')
    fmt = body.get('format') or 'fms'
    if fmt not in ('fms', 'stl'):
        raise PrepError('format is fms or stl')
    # a geometry file saved for its own sake goes where the user says (the project folder); the one a new case
    # is made from is only a step on the way (the case gets its own copy)
    if body.get('folder') and not body.get('newCase'):
        d = Path(str(body['folder'])).expanduser()
        if not d.is_dir():
            raise PrepError('no such folder: %s' % d)
        return name, d.resolve() / ('%s.%s' % (name, fmt))
    return name, Path(work_root) / '.preprocess' / ('%s.%s' % (name, fmt))


def export(body, work_root, new_case, st=None):
    """Export a surface file or create a case with the patch types set here."""
    st = STATE if st is None else st
    m = _model(st)
    name, f = export_target(body, work_root)
    if f.exists() and '.preprocess' not in f.parts and not body.get('replace'):
        raise PrepError('%s exists already; choose another name' % f.name)
    c = m.checks()
    angle = body.get('featureAngle')
    feature_angle = float(angle) if angle else None
    if body.get('newCase'):
        work_root = Path(work_root)
        work_root.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix='.preprocess-', dir=work_root) as temporary:
            surface = Path(temporary) / f.name
            m.write(surface, feature_angle=feature_angle)
            r = new_case({'name': name, 'path': str(surface), 'template': body.get('template') or 'blank',
                          'replace': body.get('replace'), 'folder': body.get('folder') or None},
                         patch_types={p['name']: p['type'] for p in m.patches})
        out = {'file': str(Path(r['case']) / 'constant' / 'triSurface' / f.name),
               'checks': c, 'case': r['case']}
    else:
        m.write(f, feature_angle=feature_angle)
        out = {'file': str(f), 'checks': c}
    st['history'].append('export %s' % f.name + (' and case %s' % name if body.get('newCase') else ''))
    return out
