# SPDX-License-Identifier: GPL-3.0-or-later
"""Puts the values that vary in space into the fields of time 0, on the mesh of the case, just before a run.

    python3 formulas.py CASE [all|boundaries]    (tools/solver/run.py runs it; by hand after writing the files and before
                                                 foamRun. boundaries: the start fields came from another result and stay)

The setup keeps a profile or a formula as such (tools/solver/extras.py), so it holds for any mesh of the case. OpenFOAM's
own way to a formula, code compiled when the run starts, refuses to run for the user root and needs a compiler; here the
formula is worked out at the centres of the cells or faces and written as numbers:
  - a profile on a boundary: 'value nonuniform' of its fixedValue (p0 of a total pressure);
  - one that varies in time too: constant/boundaryData/<patch>, for timeVaryingMappedFixedValue at the face centres;
  - a start field: internalField;
  - the pressure of the still fluid outside an opening of a flow with gravity (physics/buoyant.py): it falls with height.
"""
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'summary'))
_MESH = {}


def mesh(case):
    from layer_report import read_patches
    from surface_fidelity import read_faces_flat, read_list
    import numpy as np
    pm = Path(case).resolve() / 'constant' / 'polyMesh'
    stamp = tuple((f.stat().st_mtime_ns, f.stat().st_size) for f in (pm / 'points', pm / 'faces', pm / 'boundary'))
    if _MESH.get('key') != (str(pm), stamp):
        off, idx = read_faces_flat(pm / 'faces')
        _MESH.clear()
        _MESH.update(key=(str(pm), stamp), P=np.asarray(read_list(pm / 'points', 'points'), float), off=off, idx=idx, patches={q['name']: q for q in read_patches(pm / 'boundary')})
    return _MESH


def patch_points(case, name):
    """The points of the faces of a patch."""
    import numpy as np
    m = mesh(case)
    q = m['patches'][name]
    if q['n'] <= 0:
        raise ValueError('patch %s has no faces' % name)
    return m['P'][np.unique(m['idx'][m['off'][q['start']]:m['off'][q['start'] + q['n']]])]


def patch_faces(case, name):
    """(centres, area vectors) of the faces of a patch."""
    from layer_report import polygon_geometry
    m = mesh(case)
    q = m['patches'].get(name)
    if q is None:
        raise ValueError('the mesh has no patch %s' % name)
    if q['n'] <= 0:
        raise ValueError('patch %s has no faces' % name)
    c, a = polygon_geometry(m['P'], m['off'], m['idx'], q['start'], q['start'] + q['n'], area_centres=True)[:2]
    return c, a


def listing(v, binary=False):
    """OpenFOAM's text (bytes) of a list of numbers or vectors."""
    import numpy as np
    kind = b'vector' if v.ndim == 2 else b'scalar'
    if binary:
        return b'nonuniform List<' + kind + b'> \n%d\n(' % len(v) + np.ascontiguousarray(v, dtype='<f8').tobytes() + b')'
    rows = '\n'.join('(%.10g %.10g %.10g)' % tuple(q) for q in v) if v.ndim == 2 else '\n'.join('%.10g' % q for q in v)
    return b'nonuniform List<' + kind + b'> \n%d\n(\n' % len(v) + rows.encode() + b'\n)'


def head_binary(raw):
    return re.sub(rb'format\s+ascii;', b'format      binary;\n    arch        "LSB;label=32;scalar=64";', raw, count=1)


def times(ctx, x):
    """The times at which a boundary that varies in time and space is written: fine enough for its fastest part."""
    import numpy as np
    end = float(ctx.m['run'].get('endTime') or 1.0)
    t = x.get('time') or {}
    step = end / 200
    if t.get('frequency'):
        step = min(step, 1 / float(t['frequency']) / 40)
    n = int(min(max(np.ceil(end / step), 2), 4000))
    out = np.linspace(0, end, n + 1)
    if t.get('kind') in ('table', 'file'):
        import extras
        out = np.unique(np.concatenate([out, [q[0] for q in extras.rows_of(ctx, t) if 0 <= q[0] <= end]]))
    return out


def still_outside(case, ctx, say, given=(), folder='0'):
    """The pressure of the still fluid outside, for each face of the openings that ask for it. A condition somebody has
    changed since the form wrote it stays; given: the patches whose pressure has a course of its own."""
    import foamtext as FT
    import numpy as np
    import setup as S
    from physics import buoyant
    openings = buoyant.still_openings(ctx)
    f = case / folder / 'p_rgh'
    if not openings or not f.is_file():
        return []
    g = np.array([float(q) for q in ctx.px(ctx.m['physics']['flow'])['gravity']])
    raw = f.read_bytes()
    text, done, lists = raw.decode('latin-1'), [], {}
    for name, b in openings:
        if name in given:
            continue
        kind, key, _ = buoyant.OPENINGS[b['role']]
        here = ['boundaryField', name]
        want = [kind, S.uniform(float(b[key]) - buoyant.level(ctx))]
        if [' '.join(str(FT.get(text, here + [k])).split()) for k in ('type', key)] != [' '.join(str(q).split()) for q in want]:
            continue
        C, _ = patch_faces(ctx.case, name)
        v = buoyant.face_pressure(ctx, b, C @ g)
        mark = '@@OUT%d@@' % len(lists)
        lists[mark] = v
        text = FT.set_value(text, here + [key], mark)
        done.append('p_rgh on %s: hydrostatic pressure of the ambient fluid, %.5g kg/m3, %d faces, %.6g to %.6g Pa' % (name, buoyant.outside(ctx, b)[0], len(v), v.min(), v.max()))
    put(f, text, lists)
    for line in done:
        say(line)
    return done


def put(f, text, lists):
    """Write a field file with the lists where their marks stand."""
    raw = text.encode('latin-1')
    marks = [m for m in lists if m.encode() in raw]
    if not marks:
        return
    binary = sum(len(lists[m]) for m in marks) > 20000 or re.search(rb'format\s+binary', raw[:1000]) is not None
    if binary:
        raw = head_binary(raw)
    for m in marks:
        raw = raw.replace(m.encode(), listing(lists[m], binary))
    f.write_bytes(raw)


def apply(case, say=print, what='all'):
    """-> the lines of what was put in."""
    import numpy as np
    import carry
    import extras as X
    import foamtext as FT
    import setup as S
    case = Path(case)
    model = S.load(case)
    ctx = S.Ctx(case, model)
    items = [x for x in X.active(model) if x.get('vary') and x.get('space') or x.get('start') == 'formula' and what == 'all']
    done, lists, inside, texts = [], {}, {}, {}
    varied = {x['vary'].split('.')[-2] for x in items if x.get('vary') and x['vary'].split('.')[-1] in ('p', 'p0')}
    if not getattr(ctx, 'fluid_region', None):
        done += still_outside(case, ctx, say, varied)
    if ctx.cht:
        from physics import regions
        for r in regions.fluids(ctx):
            done += still_outside(case, regions.fluid_ctx(ctx, r), say, (), '0/' + r)
    if not items:
        return done

    def text_of(field):
        f = case / X.region_file(ctx, '0/' + field)
        if f not in texts:
            raw = f.read_bytes()
            texts[f] = raw.decode('latin-1')
        return f
    if getattr(ctx, 'fluid_region', None):
        raise ValueError('profiles and formulas are not yet available where the fluid is a named region')
    for x in items:
        if x.get('vary'):
            p, role, key, _ = X.vary_target(ctx, x)
            field = X.field_of(ctx, role, key)
            C, A = patch_faces(case, p['name'])
            area = np.linalg.norm(A, axis=1)
            if x.get('time') or X.uses_time(x['space']):
                d = case / 'constant' / 'boundaryData' / p['name']
                d.mkdir(parents=True, exist_ok=True)
                (d / 'points').write_text('(\n%s\n)\n' % '\n'.join('(%.12g %.12g %.12g)' % tuple(q) for q in C))
                ts = times(ctx, x)
                for old in [q for q in d.iterdir() if q.is_dir()]:
                    (old / field).unlink(missing_ok=True)
                    if not any(old.iterdir()):
                        old.rmdir()
                for t in ts:
                    v = X.space_values(ctx, x, C, A, float(t))
                    q = d / ('%.10g' % t)
                    q.mkdir(exist_ok=True)
                    (q / field).write_bytes(b'(\n' + listing(v).split(b'(\n', 1)[1] + b'\n')
                done.append('%s on %s: %s, %d faces at %d times' % (field, p['name'], X.course(x), len(C), len(ts)))
                continue
            v = X.space_values(ctx, x, C, A)
            f, mark = text_of(field), '@@LIST%d@@' % len(lists)
            lists[mark] = v
            names = ['p0'] if role == 'totalPressureInlet' else ['p'] if field == 'p_rgh' else []
            for n in names + ['value']:
                texts[f] = FT.set_value(texts[f], ['boundaryField', p['name'], n], mark)
            size = np.linalg.norm(v, axis=1) if v.ndim == 2 else v
            done.append('%s on %s: %s, %d faces, mean %.6g, %.6g to %.6g' % (field, p['name'], X.course(x), len(C), (size * area).sum() / area.sum(), size.min(), size.max()))
        elif x.get('start') == 'formula':
            f = text_of(x['field'])
            c = inside.get('centres')
            if c is None:
                c = inside['centres'] = carry.centres(case)
            names = {'x': c[:, 0], 'y': c[:, 1], 'z': c[:, 2]}
            q = [X.formula(part, names, len(c)) for part in X.parts_of(x.get('text'))]
            if len(q) != (3 if 'volVectorField' in texts[f] else 1):
                raise ValueError('the initial condition of %s needs %s' % (x['field'], 'three formulas separated by commas' if len(q) == 1 else 'one formula'))
            v = np.stack(q, axis=1) if len(q) == 3 else q[0]
            if x['field'] == 'p':
                v = v * (ctx.p_file(1.0) - ctx.p_file(0.0)) + ctx.p_file(0.0)
            mark = '@@LIST%d@@' % len(lists)
            lists[mark] = v
            texts[f] = FT.set_value(texts[f], ['internalField'], mark)
            done.append('%s, initial condition: %s, %d cells, %.6g to %.6g' % (x['field'], x['text'], len(c), v.min(), v.max()))
    for f, text in texts.items():
        put(f, text, lists)
    for line in done:
        say(line)
    return done


if __name__ == '__main__':
    try:
        apply(sys.argv[1], what=(sys.argv[2:] or ['all'])[0])
    except Exception as e:                           # noqa: BLE001  (one line for the page: what went wrong)
        sys.exit('ERROR: %s' % e)
