# SPDX-License-Identifier: GPL-3.0-or-later
"""The assistant's tools for the Results tab's turbomachinery views (tools/post/turbo.py), merged into the MCP
server's TOOLS by server.py (bind()). The pictures are drawn by the server (matplotlib) and written into
<case>/pictures/<name>.png with their numbers (<name>.csv); the tool returns the paths and what was drawn (the
picture itself does not go back to the model: a tool's answer to the chat is text)."""
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
if str(REPO / 'tools' / 'post') not in sys.path:
    sys.path.insert(0, str(REPO / 'tools' / 'post'))

SRV = None          # the MCP server module (bind(): server.py may run as __main__, and gui/ has a server.py too)


def bind(srv):
    global SRV
    SRV = srv
    return TOOLS, READ


def _case(a):
    p = SRV.case_dir(a.get('case') or '')
    if not (p / 'constant' / 'polyMesh' / 'boundary').exists():
        raise SRV.ToolError('%s has no mesh' % p)
    return p


def _join(case):
    import fields
    return lambda t: fields.join_time(case, t, SRV._bashrc())


def _call(fn):
    def w(a):
        import turbo
        import fields
        import aero
        import propeller
        import video
        sys.path.insert(0, str(REPO / 'tools' / 'solver'))
        import study
        try:
            return fn(a)
        except (turbo.TurboError, fields.PostError, aero.AeroError, study.StudyError, propeller.PropellerError,
                video.VideoError) as e:
            raise SRV.ToolError(str(e))
    w.__name__ = fn.__name__
    w.__doc__ = fn.__doc__
    return w


def _clean(d):
    return {k: v for k, v in d.items() if v is not None}


def _view(view, a, opts, default_name):
    import turbo
    case = _case(a)
    out = turbo.run_view(case, view, opts, save=turbo.safe_name(a.get('save') or default_name), join=_join(case))
    out.pop('png', None)
    csv = out.pop('csv', None)
    if csv:
        n = csv.count('\n')
        out['csvRows'] = max(n - 1, 0)
        if len(csv) <= 3000:
            out['csv'] = csv
    out['shown'] = 'the picture is in %s: tell the user where it is (the Results tab shows it too)' % out['saved'].get('png')
    return out


def t_results_info(a):
    """Times, the quantities the turbomachinery views can show, the turbomachinery setup and the pictures saved."""
    import turbo
    import fields
    case = _case(a)
    times, split = fields.all_times(case)
    out = {'times': times, 'split': sorted(split, key=float)}
    t = a.get('time')
    if t in split:
        _join(case)(t)
    elif t is None and split and not [x for x in times if x not in split]:
        t = max(split, key=float)
        _join(case)(t)
    try:
        q = turbo.quantities(case, t)
        out['time'], out['quantities'] = q['time'], q['quantities']
    except turbo.TurboError as e:
        out['quantitiesError'] = str(e)
    s = turbo.setup(case)
    out['turbo'] = {k: s.get(k) for k in ('axis', 'origin', 'rpm', 'rotating', 'axialDirection', 'sectorAngle', 'sectors',
                                          'bladeCount', 'hub', 'casing', 'blades', 'inflow', 'outflow', 'periodic',
                                          'inflowStation', 'outflowStation', 'notes', 'saved') if s.get(k) is not None}
    pics = case / turbo.PICTURES
    out['pictures'] = sorted(p.name for p in pics.iterdir()) if pics.is_dir() else []
    st = turbo.stage_rows(case)
    out['operatingPoints'] = {'file': st.get('file'), 'rows': len(st.get('rows') or [])}
    out['views'] = sorted(turbo.read_views(case))
    return out


def t_results_turbo_set(a):
    """Confirm or correct the turbomachinery setup of a case (kept in system/turboPost.json)."""
    import turbo
    case = _case(a)
    s = turbo.save_setup(case, a.get('values') or {})
    return {'saved': s.get('saved'), 'setup': {k: s.get(k) for k in turbo.EDITABLE if s.get(k) is not None}}


def t_results_blade_to_blade(a):
    opts = _clean({'time': a.get('time'), 'spans': a.get('spans'), 'quantity': a.get('quantity'), 'passages': a.get('passages'),
                   'levels': ({'step': a['levelStep']} if a.get('levelStep') else a.get('levels')), 'edges': a.get('edges'),
                   'range': a.get('range'), 'xaxis': a.get('xaxis'), 'xrange': a.get('xrange'), 'cmap': a.get('cmap'),
                   'yrange': a.get('yrange'), 'note': a.get('note'), 'arrows': a.get('arrows'), 'outline': a.get('outline'), 'dpi': a.get('dpi'),
                   'title': a.get('title')})
    q = a.get('quantity') or 'MaRel'
    name = 'b2b_%s_%s' % (q, '_'.join('%g' % round(100 * float(s)) for s in (a.get('spans') or [0.5])))
    return _view('b2b', a, opts, name)


def t_results_meridional(a):
    opts = _clean({'time': a.get('time'), 'quantities': a.get('quantities'), 'weight': a.get('weight'), 'levels': a.get('levels'),
                   'ranges': a.get('ranges'), 'xrange': a.get('xrange'), 'cmap': a.get('cmap'), 'dpi': a.get('dpi'),
                   'title': a.get('title')})
    return _view('meridional', a, opts, 'meridional_' + '_'.join(a.get('quantities') or ['default']))


def t_results_profiles(a):
    opts = _clean({'time': a.get('time'), 'station': a.get('station'), 'slab': a.get('slab'), 'inflow': a.get('inflow'),
                   'reference': a.get('reference'), 'bins': a.get('bins'), 'dpi': a.get('dpi'), 'title': a.get('title'),
                   'referenceLabel': a.get('referenceLabel'), 'label': a.get('label'), 'band': a.get('band')})
    st = a.get('station')
    return _view('profiles', a, opts, 'profiles_%s' % ('%gmm' % round(1000 * float(st), 2) if st is not None else 'outflow'))


def t_results_performance(a):
    import turbo
    case = _case(a)
    opts = _clean({'time': a.get('time'), 'inflow': a.get('inflow'), 'outflow': a.get('outflow'), 'slab': a.get('slab')})
    return turbo.run_view(case, 'performance', opts, join=_join(case))


def t_results_speedline(a):
    opts = _clean({'rows': a.get('rows'), 'reference': a.get('reference'), 'dpi': a.get('dpi'), 'title': a.get('title'),
                   'allStages': a.get('allStages'), 'recompute': a.get('recompute'), 'referenceLabel': a.get('referenceLabel'),
                   'label': a.get('label')})
    return _view('speedline', a, opts, 'speedline')


def t_results_section(a):
    opts = _clean({k: a.get(k) for k in ('time', 'at', 'span', 'where', 'across', 'radius', 'quantity', 'arrows', 'edges',
                                         'levels', 'range', 'cmap', 'note', 'dpi', 'title')})
    return _view('section', a, opts, 'section_%s_%s' % (a.get('where') or 'tip', a.get('quantity') or 'mesh'))


def t_results_tip_leakage(a):
    opts = _clean({k: a.get(k) for k in ('time', 'count', 'vortexChord', 'fit', 'references', 'cmap', 'dpi', 'title')})
    return _view('tipleakage', a, opts, 'tip_leakage_paths')


def t_results_planes(a):
    opts = _clean({k: a.get(k) for k in ('time', 'stations', 'labels', 'quantity', 'sectors', 'range', 'levels', 'cmap',
                                         'dpi', 'title')})
    return _view('planes', a, opts, 'planes_%s' % (a.get('quantity') or 'loss'))


def t_results_view(a):
    """Named camera views of a case for the 3D viewers (kept in <case>/pictures/views.json)."""
    import turbo
    case = _case(a)
    if a.get('camera') is None and not a.get('remove'):
        return {'views': turbo.read_views(case)}
    return {'views': turbo.save_view(case, a.get('name'), a.get('camera'), bool(a.get('remove')))}


# ---- external aerodynamics (tools/post/aero.py) and the polar with the geometry turned (tools/solver/study.py)
def _aero_view(view, a, default_name):
    import aero
    case = _case(a)
    opts = _clean({'time': a.get('time'), 'reference': a.get('reference'), 'dpi': a.get('dpi'), 'title': a.get('title')})
    out = aero.run_view(case, view, opts, save=aero.safe_name(a.get('save') or default_name), join=_join(case))
    out.pop('png', None)
    csv = out.pop('csv', None)
    if csv and len(csv) <= 3000:
        out['csv'] = csv
    out['shown'] = 'the picture is in %s: tell the user where it is (Results, External aerodynamics shows it too)' % out['saved'].get('png')
    return out


def t_results_aero_point(a):
    """Lift, drag (pressure and friction parts), moment and wall y+ statistics of a saved result."""
    import aero
    case = _case(a)
    return aero.run_view(case, 'point', _clean({'time': a.get('time')}), join=_join(case))


def t_results_aero_surface(a):
    return _aero_view('surface', a, 'cp_yplus_' + str(a.get('time') or 'latest'))


def t_results_aero_polar(a):
    return _aero_view('polar', a, 'polar')


def t_solver_study_start(a):
    """Start the polar with the geometry turned (a mesh per angle) in the background."""
    import study
    case = _case(a)
    SRV.no_code_in_case(case, 'system', 'constant', '0')
    plan = study.start(case, a.get('angles'), int(a.get('threads', 8)), str(a.get('keep', 'last')), build=SRV.BUILD)
    return {'started': plan['angles'], 'keep': plan['keep'], 'folder': str(case / study.FOLDER),
            'note': 'each angle: mesh, solve (the setup\'s iterations), record into .solver/study.json; follow with solver_study_status'}


def t_solver_study_status(a):
    import study
    case = _case(a)
    out = study.status(case)
    rec = out.pop('record', None) or {}
    out['rows'] = [{k: r.get(k) for k in ('alpha', 'cells', 'meshSeconds', 'seconds', 'converged', 'failed', 'kept', 'error')}
                   | {k: (r.get('aero') or {}).get(k) for k in ('Cl', 'Cd', 'CdPressure', 'CdFriction', 'Cm')}
                   | {'yPlus': (r.get('aero') or {}).get('yPlus')} for r in rec.get('rows', [])]
    out['ended'] = rec.get('ended')
    try:
        out['check'] = study.check(case)
    except study.StudyError as e:
        out['checkError'] = str(e)
    return out


def t_solver_study_stop(a):
    import study
    return {'done': study.stop(_case(a))}


# ---- open-water propeller numbers (tools/post/propeller.py)
PROP_KEYS = ('time', 'diameter', 'density', 'speed', 'rpm', 'axis', 'origin', 'flowDirection', 'patches', 'window',
             'reference', 'dpi', 'title')


def _prop_opts(a):
    return _clean({k: a.get(k) for k in PROP_KEYS})


def _prop_view(view, a, default_name):
    import propeller
    case = _case(a)
    out = propeller.run_view(case, view, _prop_opts(a), save=propeller.safe_name(a.get('save') or default_name), join=_join(case))
    out.pop('png', None)
    csv = out.pop('csv', None)
    if csv and len(csv) <= 3000:
        out['csv'] = csv
    out['shown'] = 'the picture is in %s: tell the user where it is (Results, Propeller and rotor performance shows it too)' % out['saved'].get('png')
    return out


def t_results_propeller_point(a):
    """J, thrust, torque, KT, 10KQ, eta0 and wall y+ of a saved result."""
    import propeller
    case = _case(a)
    opts = _prop_opts(a)
    if a.get('keep'):
        opts['keep'] = True
    return propeller.run_view(case, 'point', opts, join=_join(case))


def t_results_propeller_history(a):
    return _prop_view('history', a, 'thrust_torque_history')


def t_results_propeller_curve(a):
    return _prop_view('curve', a, 'open_water_curve')


# ---- snapshots (recorded views) and their videos (tools/solver/setup.py, tools/post/video.py)
SNAP_ORDER = ('name', 'show', 'walls', 'field', 'cutOrigin', 'cutNormal', 'meshLines', 'isoValue', 'rangeMin', 'rangeMax', 'camera',
              'every', 'steps', 'interval', 'degrees')


def t_solver_snapshot_add(a):
    """Add a snapshot (a view the solver records while it runs) from the given settings over the defaults."""
    sys.path.insert(0, str(REPO / 'tools' / 'solver'))
    import setup
    case = _case(a)
    values = a.get('values') or {}
    unknown = sorted(set(values) - set(SNAP_ORDER))
    if unknown:
        raise SRV.ToolError('unknown snapshot settings %s (known: %s)' % (', '.join(unknown), ', '.join(SNAP_ORDER)))
    try:
        model = setup.load(case)
        model['sceneDraft'] = {}
        for k in SNAP_ORDER:
            if k in values:
                model = setup.set_value(case, model, 'sceneDraft.' + k, values[k])
        model = setup.scene_from_draft(case, model)
        setup.save(case, model)
    except setup.SetupError as e:
        raise SRV.ToolError(str(e))
    name = setup.snapshot_draft(setup.Ctx(case, model))['name'] if not values.get('name') else values['name']
    s = (model.get('scenes') or {}).get(name) or {}
    return {'added': name, 'every': s.get('every'), 'steps': s.get('steps'), 'degrees': s.get('degrees'),
            'interval': s.get('interval'), 'layers': [L.get('kind') for L in s.get('layers') or []],
            'note': 'the next run records it; make the video afterwards with results_video'}


def t_results_video(a):
    """Make (in the background) or look at the video of a recorded view."""
    import video
    case = _case(a)
    name = str(a.get('name') or '')
    if a.get('action', 'start') == 'status':
        return video.status(case, name)
    return video.start(case, name, fps=a.get('fps', 12), results=bool(a.get('fromResults')), every=a.get('every', 1),
                       size=a.get('size') or None, bashrc=SRV._bashrc(), mesh_lines=bool(a.get('meshLines')))


CASE = {'case': {'type': 'string'}}
PIC = {'time': {'type': 'string', 'description': 'saved time (default: the latest)'},
       'save': {'type': 'string', 'description': 'file name in <case>/pictures/ (default: made from the settings)'},
       'dpi': {'type': 'integer'}, 'title': {'type': 'string', 'description': 'title over the picture ("" for none)'}}
NUM2 = {'type': 'array', 'items': {'type': 'number'}}
CAM = {'type': 'object', 'description': 'position, target, up: [x, y, z] in m; fov in degrees'}
NUM3 = {'type': 'array', 'items': {'type': 'number'}}
PROP = {'diameter': {'type': 'number', 'description': 'm (default: measured from the walls)'},
        'density': {'type': 'number'}, 'speed': {'type': 'number', 'description': 'inflow speed V, m/s'},
        'rpm': {'type': 'number'}, 'axis': NUM3, 'origin': NUM3, 'flowDirection': NUM3,
        'patches': {'type': 'array', 'items': {'type': 'string'}},
        'window': {'type': 'number', 'description': 'average over the last this much time (s) or iterations'},
        'reference': {'type': 'string', 'description': '"marine" or a CSV path'}}

TOOLS = {
    'results_info': (_call(t_results_info), "A solved case's results for the turbomachinery views: saved times, the quantities "
                     '(relative Mach number, relative total pressure and the like when the case turns in a rotating frame), the '
                     'turbomachinery setup (axis, speed, sector angle, blade count, which patches are hub, casing, blades, '
                     'inflow and outflow: guessed from the solver setup, the names and the geometry until confirmed with '
                     'results_turbo_set), the pictures in <case>/pictures, the recorded operating points of a speed line '
                     'and the saved camera views.', CASE | {'time': {'type': 'string'}}, ['case']),
    'results_performance': (_call(t_results_performance), 'Performance of a turbomachine: mass flow (of the whole wheel, from '
                            'the sector), mass-averaged total-pressure ratio, total-temperature ratio and adiabatic efficiency '
                            'between an inflow and an outflow station (default: a little inside the inflow and outflow patches; '
                            'or axial positions in m).',
                            CASE | {'time': {'type': 'string'}, 'inflow': {'type': 'number'}, 'outflow': {'type': 'number'},
                                    'slab': {'type': 'number', 'description': 'station thickness, m'}}, ['case']),
    'results_turbo_set': (_call(t_results_turbo_set), 'Confirm or correct the turbomachinery setup of a case (only after the user '
                          'agreed): values {hub, casing, blades, inflow, outflow: [patch names], sectorAngle (deg), bladeCount '
                          '(blades on the whole wheel), axialDirection [x,y,z] (along the flow), inflowStation, outflowStation '
                          '(axial positions in m of the performance stations), slab (m)}; null removes a value (back to the '
                          'guess). Kept in system/turboPost.json.', CASE | {'values': {'type': 'object'}}, ['case', 'values']),
    'results_blade_to_blade': (_call(t_results_blade_to_blade), 'Blade-to-blade picture: surfaces of constant span between hub and '
                               'casing unrolled to (axial position, r*theta), the sector repeated over N blade passages, '
                               'coloured by a quantity with optional contour lines and mesh edges; quantity "mesh" draws the '
                               'mesh only. PNG and CSV written into <case>/pictures/.',
                               CASE | PIC | {'spans': {'type': 'array', 'items': {'type': 'number'}, 'description': 'span fractions, e.g. [0.1, 0.5, 0.9]'},
                                             'quantity': {'type': 'string', 'description': 'MaRel, p, pTotalRel, W, T, entropy, ... or mesh'},
                                             'passages': {'type': 'integer'}, 'levels': {'type': 'integer', 'description': 'number of contour lines'},
                                             'levelStep': {'type': 'number', 'description': 'a contour line every this much (pressure in kPa)'},
                                             'edges': {'type': 'boolean'}, 'range': NUM2, 'xrange': NUM2,
                                             'xaxis': {'type': 'string', 'enum': ['a', 'm'], 'description': 'a: axial position, m: meridional distance'},
                                             'yrange': {**NUM2, 'description': 'circumferential window r*theta in the picture\'s length unit (mm): a close-up, e.g. of the leading edge with xrange'},
                                             'note': {'type': 'string', 'description': 'a short note in the corner of the first panel'},
                                             'arrows': {'type': 'boolean', 'description': 'arrows of the relative velocity in the surface'},
                                             'outline': {'type': 'number', 'description': 'span fraction of a white outline of the blade, e.g. just under the tip for a surface in the gap'},
                                             'cmap': {'type': 'string'}}, ['case']),
    'results_meridional': (_call(t_results_meridional), 'Meridional picture: circumferential (pitch) averages in the axial-radial '
                           'plane, volume- or mass-weighted, with hub, casing and the performance stations. PNG and CSV into '
                           '<case>/pictures/.', CASE | PIC | {'quantities': {'type': 'array', 'items': {'type': 'string'}},
                                                               'weight': {'type': 'string', 'enum': ['volume', 'mass']},
                                                               'levels': {'type': 'integer'}, 'ranges': {'type': 'object'},
                                                               'xrange': NUM2, 'cmap': {'type': 'string'}}, ['case']),
    'results_profiles': (_call(t_results_profiles), 'Radial profiles at an axial station: pitch-wise mass-averaged total-pressure '
                         'ratio and total-temperature ratio (to the inflow station), adiabatic efficiency and absolute flow '
                         'angle against span, with reference points from a CSV (a span column in % or 0-1, and columns named '
                         'like total_pressure_ratio, total_temperature_ratio, efficiency, flow_angle). PNG and CSV into '
                         '<case>/pictures/.', CASE | PIC | {'station': {'type': 'number', 'description': 'axial position, m (default: the outflow station)'},
                                                             'slab': {'type': 'number'}, 'inflow': {'type': 'number', 'description': 'axial position of the inflow station, m'},
                                                             'reference': {'type': 'string', 'description': 'path of a CSV with measured values, or a table in a spreadsheet: FILE.xlsx#sheet#heading above the table (e.g. rotor37_exp_data.xlsx#exit data#peak efficiency)'},
                                                             'referenceLabel': {'type': 'string'}, 'label': {'type': 'string', 'description': 'legend of the computed line'},
                                                             'band': {**NUM2, 'description': 'a band of span (%) to shade, e.g. [90, 100]'},
                                                             'bins': {'type': 'integer'}}, ['case']),
    'results_speedline': (_call(t_results_speedline), 'Speed-line picture: total-pressure ratio and efficiency against mass flow '
                          'of the operating points a staged run recorded (.solver/stages.json, at the stations each point was '
                          'recorded with - the legend says which), with reference points from a CSV (columns mass flow, '
                          'pressure ratio, efficiency); recompute: the points again from their saved fields at the stations '
                          'of the setup (drawn beside the recorded ones). PNG and CSV into <case>/pictures/.',
                          CASE | PIC | {'rows': {'type': 'string', 'description': 'another JSON file of operating points'},
                                        'reference': {'type': 'string'}, 'allStages': {'type': 'boolean'},
                                        'recompute': {'type': 'boolean'}, 'referenceLabel': {'type': 'string'},
                                        'label': {'type': 'string'}}, ['case']),
    'results_section': (_call(t_results_section), 'Picture in a plane across a blade (normal to the blade where it crosses '
                        'axial position at, at span), in (distance across the blade, radius): the mesh (quantity mesh: walls '
                        'red, cells white, solid grey) of the tip gap (where tip), the blade-hub corner (hub) or mid-span, '
                        'or a quantity; Wacross: the relative velocity across the blade (positive towards the suction '
                        'side), with arrows of the in-plane relative velocity: the jet through the tip gap. PNG and CSV '
                        'into <case>/pictures/.',
                        CASE | PIC | {'at': {'type': 'number', 'description': 'axial position, m (default: middle of the blade row)'},
                                      'span': {'type': 'number', 'description': 'span fraction where the blade is found (default 0.97 tip, 0.05 hub)'},
                                      'where': {'type': 'string', 'enum': ['tip', 'hub', 'mid']},
                                      'across': {**NUM2, 'description': 'window across the blade (mm)'}, 'radius': {**NUM2, 'description': 'window in radius (mm)'},
                                      'quantity': {'type': 'string', 'description': 'mesh, Wacross, or a quantity of results_info'},
                                      'arrows': {'type': 'boolean'}, 'edges': {'type': 'boolean'}, 'range': NUM2,
                                      'cmap': {'type': 'string'}, 'note': {'type': 'string'}}, ['case']),
    'results_tip_leakage': (_call(t_results_tip_leakage), 'Tip leakage picture: paths of the flow that crosses one blade tip, '
                            'followed in the rotating frame from 40 % and 70 % of the gap height between 2 and 90 % of the '
                            'axial chord, seen from the casing and coloured by where they start; the mean path of the flow '
                            'from the front of the tip and its angle from the blade (between 10 and 50 % of the chord), with '
                            'reference angles. Returns the angle. PNG and CSV into <case>/pictures/. For the paths in 3D: '
                            'viewer action layers with a streamlines layer seed tipgap.',
                            CASE | PIC | {'count': {'type': 'integer', 'description': 'paths (default 90)'},
                                          'vortexChord': {'type': 'number', 'description': 'share of the axial chord whose paths make the mean path (0.12)'},
                                          'fit': NUM2, 'references': {'type': 'array', 'items': {'type': 'array'}, 'description': '[[angle, label], ...]'},
                                          'cmap': {'type': 'string'}}, ['case']),
    'results_planes': (_call(t_results_planes), 'A quantity on planes across the axis (constant axial position, up to four), '
                       'seen from upstream; default the total-pressure loss 1 - p0/p0 loss-free from the inflow station: the '
                       'loss behind the blades. PNG and CSV into <case>/pictures/. For the planes in 3D: viewer action '
                       'layers with slice layers of field turbo:loss.',
                       CASE | PIC | {'stations': {'type': 'array', 'items': {'type': 'number'}, 'description': 'axial positions, m'},
                                     'labels': {'type': 'array', 'items': {'type': 'string'}},
                                     'quantity': {'type': 'string'}, 'sectors': {'type': 'integer'}, 'range': NUM2,
                                     'cmap': {'type': 'string'}}, ['case']),
    'results_view': (_call(t_results_view), 'Named camera views of a case, shared by the Mesh and Results viewers (Views menu): '
                     'without camera lists them; with name and camera keeps one; with remove forgets it. To show a view '
                     'in the viewer use viewer action camera.',
                     CASE | {'name': {'type': 'string'}, 'camera': CAM, 'remove': {'type': 'boolean'}}, ['case']),
    'results_aero_point': (_call(t_results_aero_point), 'External aerodynamics of a saved result of a body in a far field: lift '
                           'and drag coefficients (drag split into pressure and friction), nose-up moment coefficient about the '
                           'moment point, and wall y+ over the monitored walls (largest, 95th percentile and mean by area, area '
                           'share under 1 and under 5), all walls together and each.', CASE | {'time': {'type': 'string'}}, ['case']),
    'results_aero_surface': (_call(t_results_aero_surface), 'Pressure coefficient and wall y+ along the chord (x/c) of the monitored '
                             'walls of a saved result, with reference Cp points ("ladson": NACA 0012, Re 6 million, the angle '
                             'within 1 degree; or a file). PNG and CSV into <case>/pictures/.',
                             CASE | PIC | {'reference': {'type': 'string'}}, ['case']),
    'results_aero_polar': (_call(t_results_aero_polar), 'Polar of the recorded points (an angle sweep on one mesh, '
                           '.solver/stages.json; a study with the geometry turned, .solver/study.json): Cl, Cd (with pressure and '
                           'friction parts) against the angle and Cl against Cd, with a reference ("ladson": NACA 0012, Ladson, '
                           'Re 6 million; or a file of rows alpha cl cd) and the differences per point. PNG and CSV into '
                           '<case>/pictures/.', CASE | PIC | {'reference': {'type': 'string'}}, ['case']),
    'solver_study_start': (_call(t_solver_study_start), 'Polar with rotated geometry: for each angle the surface is turned '
                           'nose-up about the moment point (Monitors), meshed with the case\'s mesher settings in '
                           '<case>/study/a<angle>, solved with the case\'s setup with the stream along x for its iterations, and '
                           'recorded (lift, drag, moment, y+) in .solver/study.json; the mesh and result of each angle are deleted '
                           'when the next is recorded, unless keep is all. Runs in the background. The far field must be round about '
                           'the moment point (a disk or sphere centred on it). Ask the user first: it meshes and solves once per angle.',
                           CASE | {'angles': NUM2, 'threads': {'type': 'integer', 'description': 'mesher threads (default 8)'},
                                   'keep': {'type': 'string', 'enum': ['last', 'all']}}, ['case', 'angles']),
    'solver_study_status': (_call(t_solver_study_status), 'The polar study with the geometry turned of a case: the angle running, '
                            'the recorded rows (cells, times, Cl, Cd, Cm, y+), the log, and whether the case can run one.',
                            CASE, ['case']),
    'solver_study_stop': (_call(t_solver_study_stop), 'Stop the polar study after the angle running (its run is saved and stopped).',
                          CASE, ['case']),
    'results_propeller_point': (_call(t_results_propeller_point), 'Open-water numbers of a propeller (rotating frame or sliding '
                                'mesh, monitored walls): advance ratio J = V/(nD), thrust (force against the stream) and torque '
                                '(what the shaft gives, about the axis) averaged over the last revolution of a transient run or '
                                'the last tenth of a steady one, KT = T/(rho n^2 D^4), 10KQ, eta0 = J KT/(2 pi KQ), and wall y+. '
                                'Settings come from the setup unless given (the diameter is measured from the walls unless '
                                'given); keep=true saves the given ones in system/propellerPost.json (used by sweeps too).',
                                CASE | PROP | {'keep': {'type': 'boolean'}}, ['case']),
    'results_propeller_history': (_call(t_results_propeller_history), 'Thrust and torque of a propeller against time or iteration '
                                  'with a running mean over one revolution and the averaged part shaded. PNG and CSV into '
                                  '<case>/pictures/.', CASE | PIC | PROP, ['case']),
    'results_propeller_curve': (_call(t_results_propeller_curve), 'Open-water curve: KT, 10KQ and eta0 against J of the recorded '
                                'points of a sweep of the inlet speed (.solver/stages.json; the result itself when none), with '
                                'a reference ("marine": the published marine propeller case, J 0.4155; or a CSV with columns J, '
                                'KT, 10KQ or KQ, eta) and the differences per point. PNG and CSV into <case>/pictures/.',
                                CASE | PIC | PROP, ['case']),
    'solver_snapshot_add': (_call(t_solver_snapshot_add), 'Add a snapshot to the solver setup: a view the run records while it '
                            'runs (small surface files), made into frames and a video afterwards with results_video. values '
                            '(all optional): name, show (walls | wallsCut | wallsIso | cut), walls [patches], field (p, U, U:x, '
                            'vorticity, k), cutOrigin, cutNormal [x,y,z], meshLines (the cell edges on the cut), isoValue (Q, 1/s2), rangeMin, rangeMax (both 0: the '
                            'range over the run without the extreme 1 %), camera (iso | axis | side | view:<named view>), every '
                            '(steps | time | degrees), steps, interval (s), degrees (a turn of the rotor). Ask the user first.',
                            CASE | {'values': {'type': 'object'}}, ['case']),
    'results_video': (_call(t_results_video), 'Video of a recorded view (snapshot), drawn on the server: frames into '
                      '<case>/pictures/<name>/frame_0001.png ..., the video <case>/pictures/<name>.mp4 when ffmpeg is installed '
                      'else .avi (Motion-JPEG), and a .gif. action start (default; runs in the background) or status. '
                      'fromResults draws every saved result instead of the recorded frames, meshLines the cell edges on all plane cuts.',
                      CASE | {'name': {'type': 'string'}, 'action': {'type': 'string', 'enum': ['start', 'status']},
                              'fps': {'type': 'number'}, 'every': {'type': 'integer', 'description': 'every Nth frame'},
                              'size': {'type': 'string', 'description': 'WIDTHxHEIGHT, e.g. 1280x720'},
                              'fromResults': {'type': 'boolean'}, 'meshLines': {'type': 'boolean'}}, ['case', 'name']),
}
# read access: look only (the picture tools write into the case)
READ = {'results_info', 'results_performance', 'results_aero_point', 'solver_study_status', 'results_propeller_point'}
