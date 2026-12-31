# SPDX-License-Identifier: GPL-3.0-or-later
"""Prescribed motions: walls that move and take the mesh along, cell zones that slide in the rest, or the whole mesh (a tank that
is shaken). Every motion OpenFOAM has a function for; several on one thing are put together.

setup.py's own Motion section has the turning zone, the turning or travelling body with new meshes on the way and the body moved by
the flow. Here the mesh is not made anew: the motions are the ones a stretching mesh can follow."""
import math
from pathlib import Path

import setup as S
from physics import _moving as M

ADDITION = ('motion', 'Prescribed motions', 'Walls, cell zones or the whole mesh with prescribed motion: oscillation, translation, rotation, a table or a file. Motions can be combined.')
KINDS = [['linear', 'Constant translation'], ['swing', 'Oscillating translation'], ['turn', 'Constant rotation'], ['rock', 'Oscillating rotation'],
         ['table', 'Table or file (displacement and angles)'], ['ship', 'Ship in waves (roll, heave, sway)']]
WHAT = [['walls', 'Walls (deforming mesh)'], ['zone', 'Cell zone (sliding interface)'], ['mesh', 'Entire mesh (e.g. sloshing tank)']]
ROW = {'name': 'motion', 'what': 'walls', 'patches': [], 'zone': '', 'kind': 'swing', 'velocity': [0.0, 0.0, 0.0], 'amplitude': [0.0, 0.0, 0.0], 'frequency': 1.0,
       'origin': [0.0, 0.0, 0.0], 'axis': [0.0, 0.0, 1.0], 'rpm': 0.0, 'angles': [0.0, 0.0, 0.0], 'table': '0 0 0 0 0 0 0, 1 0 0 0 0 0 0', 'file': '',
       'roll': 10.0, 'rollLeast': 2.0, 'heave': 0.1, 'sway': 0.1, 'period': 10.0, 'naturalPeriod': 10.0, 'width': 2.0, 'periodStep': 0.0, 'stepTime': 1000.0, 'scale': 1.0}
SPREAD = [['inverse', 'Stiff near the moving walls (quadratic inverse distance)'], ['quadratic', 'Moderately stiff near the moving walls (inverse distance)'], ['uniform', 'Uniform']]


def defaults(model):
    return {'motions': {}, 'spread': 'quadratic', 'turning': False, 'rounds': 0.0, 'dry': False}


def rows(ctx):
    return {r: dict(ROW, **{k: x for k, x in v.items() if x is not None}) for r, v in S.px.rows(ctx, 'motion', 'motions')}


def fits(ctx):
    return M.moves(ctx)


def new_row(ctx, key, kind):
    return dict(ROW, kind=kind or 'swing', name='motion%d' % (len(rows(ctx)) + 1))


def what(ctx):
    """'walls', 'zone' or 'mesh': what the motions move (one kind of thing in one case), '' without a motion."""
    return next((v['what'] for v in rows(ctx).values()), '')


def zone_walls(ctx, zone):
    """The walls beside the cells of a zone."""
    import numpy as np
    from regions_mesh import zone_cells
    import sys
    d = str(Path(S.__file__).resolve().parent.parent / 'summary')
    if d not in sys.path:
        sys.path.append(d)
    from layer_report import read_labels, read_patches
    pm = Path(ctx.case) / 'constant' / 'polyMesh'
    own = read_labels(pm / 'owner')
    cells = np.asarray(zone_cells(ctx.case, zone))
    inside = np.zeros(int(max(own.max(), cells.max() if len(cells) else 0)) + 1, bool)
    inside[cells] = True
    return [p['name'] for p in read_patches(pm / 'boundary') if p['n'] and inside[own[p['start']:p['start'] + p['n']]].all()]


def moving(ctx):
    """The walls whose points move."""
    if not hasattr(ctx, '_moved_walls'):
        out = set()
        for v in rows(ctx).values():
            if v['what'] == 'walls':
                out |= set(v['patches'])
            elif v['what'] == 'mesh':
                out |= {p['name'] for p in ctx.patches}
            elif v['zone'] in ctx.zones:
                try:
                    out |= set(zone_walls(ctx, v['zone']))
                except Exception:                       # (a mesh that cannot be read here: said by problems())
                    pass
        ctx._moved_walls = out
    return ctx._moved_walls


def context(ctx):
    ctx.driven = True                       # (what moves drives the flow)
    if ctx.px('motion')['dry']:
        M.only_the_mesh(ctx)


def field_bc(ctx, field, patch, b, init):
    return M.wall_velocity(ctx, moving(ctx), field, patch, b, init)


def table(v, case=None):
    """[[t, x, y, z, rx, ry, rz]] of the motion, from its file or its text."""
    text = str(v['table'])
    if str(v['file']).strip():
        f = Path(str(v['file']).strip()).expanduser()
        f = f if f.is_absolute() or case is None else Path(case) / f
        try:
            text = '\n'.join(x for x in f.read_text(errors='replace').split('\n') if not x.lstrip().startswith(('#', '%', '//')))
        except OSError as e:
            raise S.SetupError('the motion file cannot be read: %s' % e)
        one_line = '\n'
    else:
        one_line = ','
        text = text.replace(';', ',').replace('\n', ',')
    out = []
    for line in text.split(one_line):
        w = line.replace(',', ' ').replace('(', ' ').replace(')', ' ').replace(';', ' ').split()
        if not w:
            continue
        try:
            x = [float(q) for q in w]
        except ValueError:
            if not out:
                continue                            # (a heading line)
            raise S.SetupError('"%s" is not a line of numbers' % line.strip()[:60])
        if len(x) not in (4, 7):
            raise S.SetupError('a line of the motion table must be "time x y z" or "time x y z and three angles": "%s"' % line.strip()[:60])
        out.append(x + [0.0] * (7 - len(x)))
    if len(out) < 2:
        raise S.SetupError('a table needs at least two lines')
    if any(b[0] <= a[0] for a, b in zip(out, out[1:])):
        raise S.SetupError('the times of the table must be increasing')
    return out


def function(v, case=None):
    """(name, values) of OpenFOAM's solidBodyMotionFunction."""
    e = lambda key, x: S.Raw('%-15s %s;' % (key, S.vec(x)))                                             # noqa: E731
    k = v['kind']
    if k == 'linear':
        return 'linearMotion', {'velocity': e('velocity', v['velocity'])}
    if k == 'swing':
        return 'oscillatingLinearMotion', {'amplitude': e('amplitude', v['amplitude']), 'omega': S.num(2 * math.pi * float(v['frequency']))}
    if k == 'turn':
        return 'rotatingMotion', {'origin': e('origin', v['origin']), 'axis': e('axis', S.unit(v['axis'])), 'omega': S.num(float(v['rpm']) * math.pi / 30)}
    if k == 'rock':
        return 'oscillatingRotatingMotion', {'origin': e('origin', v['origin']), 'amplitude': e('amplitude', v['angles']), 'omega': S.num(2 * math.pi * float(v['frequency']))}
    if k == 'table':
        t = table(v, case)
        col = lambda key, a: S.Raw('%-15s table\n(\n%s\n);' % (key, '\n'.join('    (%s %s)' % (S.num(x[0]), S.vec(x[a:a + 3])) for x in t)))        # noqa: E731
        return 'sixDoFMotion', {'CofG': e('CofG', v['origin']), 'translation': col('translation', 1), 'rotation': col('rotation', 4)}
    return 'SDA', {'CofG': e('CofG', v['origin']), 'lambda': float(v['scale']), 'rollAmax': math.radians(float(v['roll'])), 'rollAmin': math.radians(float(v['rollLeast'])),
                   'heaveA': float(v['heave']), 'swayA': float(v['sway']), 'Q': float(v['width']), 'Tp': float(v['period']), 'Tpn': float(v['naturalPeriod']),
                   'dTi': float(v['stepTime']), 'dTp': float(v['periodStep']) or 1e-6}


def motion_entries(parts, case=None):
    """The entries that say how a thing moves: one motion, or several one on top of the other."""
    if len(parts) == 1:
        name, d = function(parts[0], case)
        return dict({'solidBodyMotionFunction': name}, **d)
    if int(S.openfoam_version()) >= 14:
        each = [function(p, case) for p in parts]
        return {'solidBodyMotionFunction': dict({'type': 'multiMotion'}, **{'m%d' % i: dict({'type': name}, **d) for i, (name, d) in enumerate(each, 1)})}
    return {'solidBodyMotionFunction': 'multiMotion', 'multiMotionCoeffs': {'m%d' % i: motion_entries([p], case) for i, p in enumerate(parts, 1)}}


def groups(ctx):
    """[(what, patches or zone, [motions])]: the motions of one and the same thing together."""
    out = []
    for v in rows(ctx).values():
        key = (v['what'], tuple(sorted(v['patches'])) if v['what'] == 'walls' else v['zone'] if v['what'] == 'zone' else '')
        for g in out:
            if g[0] == key:
                g[1].append(v)
                break
        else:
            out.append((key, [v]))
    return [(k[0], k[1], parts) for k, parts in out]


def files(ctx, files):
    v, all_ = ctx.px('motion'), groups(ctx)
    if not all_:
        return
    new = int(S.openfoam_version()) >= 14
    kind = all_[0][0]
    points = S.Raw('libs            ("%s");' % ('libpointMeshMovers.so' if new else 'libfvMotionSolvers.so'))
    if kind == 'walls':
        libs = S.Raw('libs            ("libfvMotionSolvers.so"%s);' % (' "libpointMeshMovers.so"' if new else ''))
        name = 'displacementSBRStress' if v['turning'] else 'displacementLaplacian'
        walls = ' '.join(sorted(moving(ctx)))
        spread = {'uniform': 'uniform', 'inverse': 'inverseDistance (%s)' % walls, 'quadratic': 'quadratic inverseDistance (%s)' % walls}[v['spread']]
        mover = dict({'type': name, 'libs': libs} if new else {'type': 'motionSolver', 'libs': libs, 'motionSolver': name}, diffusivity=S.Raw('diffusivity     %s;' % spread))
        conditions = {}
        for _, patches, parts in all_:
            for p in patches:
                conditions[p] = dict({'type': 'rigidBodyMotionDisplacement' if new else 'solidBodyMotionDisplacement'}, **motion_entries(parts, ctx.case))
        files['0/pointDisplacement'] = M.point_displacement(ctx, moving(ctx), conditions)
    elif kind == 'mesh' or len(all_) == 1:
        mover = {'type': 'solidBody', 'libs': points} if new else {'type': 'motionSolver', 'libs': points, 'motionSolver': 'solidBody'}
        mover['cellZone'] = all_[0][1] if kind == 'zone' else 'all'
        mover.update(motion_entries(all_[0][2], ctx.case))
    else:
        mover = {'type': 'multiSolidBody', 'libs': points} if new else {'type': 'motionSolver', 'libs': points, 'motionSolver': 'multiSolidBodyMotionSolver'}
        for _, zone, parts in all_:
            mover[zone] = motion_entries(parts, ctx.case)
    M.add_entries(files, {'mover': mover})


def change(ctx, name, body):
    if name == 'system/fvSolution' and rows(ctx):
        M.solve_on_moving_mesh(ctx, body)
        if what(ctx) == 'walls':
            body['solvers']['"cellDisplacement.*"'] = {'solver': 'PCG', 'preconditioner': 'DIC', 'tolerance': 1e-9, 'relTol': 0}
            M.damped_rounds(ctx, body, M.share_of(ctx, ctx.px('motion')['rounds']))
    M.without_flow(ctx, name, body)


def row_fields(ctx, F, base, v, walls):
    out = [F(base + 'what', 'Moving part', 'choice', v['what'], options=WHAT)]
    if v['what'] == 'walls':
        out.append(F(base + 'patches', 'Walls', 'patches', [p for p in v['patches'] if p in walls], options=walls, help='They move as prescribed; the mesh between them and the stationary walls deforms.'))
    elif v['what'] == 'zone':
        out.append(F(base + 'zone', 'Cell zone', 'choice', v['zone'] if v['zone'] in ctx.zones else '', options=([['', 'choose…']] if v['zone'] not in ctx.zones else []) + [[z, z] for z in ctx.zones],
                     help='The cells move rigidly. The zone boundary must be a sliding interface (Sliding mesh… below).'))
    out.append(F(base + 'kind', 'Motion', 'choice', v['kind'], options=KINDS))
    k = v['kind']
    if k == 'linear':
        out.append(F(base + 'velocity', 'Velocity', 'vector', v['velocity'], unit='m/s'))
    elif k == 'swing':
        out += [F(base + 'amplitude', 'Amplitude', 'vector', v['amplitude'], unit='m'), F(base + 'frequency', 'Frequency', 'number', v['frequency'], unit='Hz', min=0)]
    elif k == 'turn':
        out += [F(base + 'origin', 'Point on the axis', 'vector', v['origin'], unit='m'), F(base + 'axis', 'Rotation axis', 'vector', v['axis']), F(base + 'rpm', 'Rotational speed', 'number', v['rpm'], unit='rpm')]
    elif k == 'rock':
        out += [F(base + 'origin', 'Rotation centre', 'vector', v['origin'], unit='m'), F(base + 'angles', 'Angular amplitude about x, y, z', 'vector', v['angles'], unit='deg'),
                F(base + 'frequency', 'Frequency', 'number', v['frequency'], unit='Hz', min=0)]
    elif k == 'table':
        out += [F(base + 'origin', 'Rotation centre', 'vector', v['origin'], unit='m'),
                F(base + 'table', 'Table', 'text', v['table'], unit='s, m, deg', help='"time x y z rx ry rz", separated by commas: displacement in m and angles about x, y, z in degrees. The three angles are optional.'),
                F(base + 'file', 'Motion file', 'text', v['file'], help='A text file with one such line per time (separated by blanks, tabs or commas; lines with # are skipped). Full path, or name inside the case. Overrides the table when specified; the values are copied into the case.'
                  '')]
    else:
        out += [F(base + 'origin', 'Centre of roll', 'vector', v['origin'], unit='m', help='Roll is about x, sway along y, heave along z.'),
                F(base + 'roll', 'Maximum roll', 'number', v['roll'], unit='deg', min=0), F(base + 'rollLeast', 'Minimum roll', 'number', v['rollLeast'], unit='deg', min=0),
                F(base + 'heave', 'Heave', 'number', v['heave'], unit='m', min=0), F(base + 'sway', 'Sway', 'number', v['sway'], unit='m', min=0),
                F(base + 'period', 'Initial period', 'number', v['period'], unit='s', min=0),
                F(base + 'periodStep', 'Period change', 'number', v['periodStep'], unit='s', help='Over the sweep time below (period sweep).'),
                F(base + 'stepTime', 'in', 'number', v['stepTime'], unit='s', min=0),
                F(base + 'naturalPeriod', 'Natural period of roll', 'number', v['naturalPeriod'], unit='s', min=0, help='The roll amplitude peaks when the period passes this value.'),
                F(base + 'width', 'Resonance peak width', 'number', v['width'], unit='s2', min=0), F(base + 'scale', 'Model scale', 'number', v['scale'], min=1, help='40: a 1:40 scale model of the full-scale ship.')]
    return out


def sections(ctx, sections):
    F, v = S._field, ctx.px('motion')
    walls = [p['name'] for p in ctx.patches if ctx.role(p) == 'wall']
    fields = []
    for r, x in rows(ctx).items():
        fields.append(S.px.row_head(F, 'motion', 'motions', r, 'Motion ' + r[1:]))
        fields += row_fields(ctx, F, 'px.motion.motions.%s.' % r, x, walls)
    fields.append(S.px.list_fields(F, 'motion', 'motions', 'Add motion', KINDS, help='Motions applied to the same walls are superimposed: a wing in heave and pitch.'))
    if what(ctx) == 'walls':
        fields += [F('px.motion.spread', 'Mesh stiffness (diffusivity)', 'choice', v['spread'], options=SPREAD, help='Stiff near the moving walls: the boundary layer cells keep their shape and cells further out deform.'),
                   F('px.motion.turning', 'Large rotation angles (SBR stress solver)', 'bool', bool(v['turning']), help='The mesh near a rotating wall rotates with it instead of shearing (displacementSBRStress; slower).'),
                   M.rounds_field('px.motion.rounds', v['rounds'], ctx)]
    if rows(ctx):
        fields += [F('px.motion.dry', 'Mesh motion only (no flow solution)', 'bool', bool(v['dry']),
                     help='No flow is solved: a quick check of the motion and mesh deformation before the full run. Save a few times and inspect them on the Results page.')]
    S.insert_section(sections, 'rotation', {'id': 'motion', 'title': 'Prescribed motions', 'fields': fields})


def problems(ctx, roles, add):
    v, all_ = ctx.px('motion'), rows(ctx)
    if ctx.iterating:
        add('error', 'physics.time', 'prescribed motion requires a transient run')
    if M.own_motion(ctx):
        add('error', 'px.motion.on', '%s is also enabled under Motion: only one mesh motion method can be active' % M.own_motion(ctx))
    if S.px.switched_on(ctx.m, 'bodies'):
        add('error', 'px.motion.on', 'prescribed motions cannot be combined with flow-driven bodies: disable one of them')
    if not all_:
        add('error', 'px.motion.on', 'no motion defined: add one under Prescribed motions')
        return
    if len({x['what'] for x in all_.values()}) > 1:
        add('error', 'px.motion.on', 'walls, cell zones and the entire mesh cannot be moved in the same case: use the same type of moving part for every motion')
    seen = {}
    for k, name, _ in groups(ctx):
        for p in (name if k == 'walls' else ()):
            if p in seen:
                add('error', 'px.motion.on', 'wall %s is part of two motions with different wall selections' % p)
            seen[p] = 1
    for r, x in all_.items():
        here, n = 'px.motion.motions.%s.' % r, 'motion ' + r[1:]
        if x['what'] == 'walls' and not [p for p in x['patches'] if roles.get(p) == 'wall']:
            add('error', here + 'patches', '%s: select the moving walls' % n)
        if x['what'] == 'zone':
            if x['zone'] not in ctx.zones:
                add('error', here + 'zone', '%s: select the moving cell zone%s' % (n, '' if ctx.zones else ' (this mesh has none)'))
            elif not any(p['type'].startswith('nonConformal') for p in ctx.patches):
                add('warning', here + 'zone', '%s: the zone has no sliding interface around it: its cells would shear and invert. Create one first (Sliding mesh…)' % n)
        zero = {'linear': 'velocity', 'swing': 'amplitude', 'rock': 'angles', 'turn': 'axis'}.get(x['kind'])
        if zero and S.mag(x[zero]) == 0:
            add('error' if zero == 'axis' else 'warning', here + zero, '%s: the motion is zero (all values 0)' % n)
        if x['kind'] == 'table':
            try:
                t = table(x, ctx.case)
                if t[-1][0] < float(ctx.m['run']['endTime']):
                    add('warning', here + 'table', '%s: the table ends at %g s, before the end time of the run: OpenFOAM stops there' % (n, t[-1][0]))
                if t[0][0] > 0:
                    add('warning', here + 'table', '%s: the table starts at %g s, after the start of the run' % (n, t[0][0]))
            except S.SetupError as e:
                add('error', here + 'table', '%s: %s' % (n, e))
        if x['kind'] == 'ship' and (float(x['period']) <= 0 or float(x['stepTime']) <= 0 or float(x['width']) <= 0):
            add('error', here + 'period', '%s: the period, sweep time and peak width must be above zero' % n)
    if not v['dry']:
        M.slide_problems(ctx, moving(ctx), add)
    if not v['dry'] and what(ctx) == 'walls':
        M.rounds_problems(ctx, 'px.motion.rounds', v['rounds'], add)
