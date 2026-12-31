# SPDX-License-Identifier: GPL-3.0-or-later
"""Several bodies moved by the flow, joined by hinges and slides, with springs, dampers and forces (OpenFOAM's rigidBodyMotion).

One body alone that turns or travels far stays with setup.py's "Body moved by the flow": it makes a new mesh on the way. Here the
mesh only stretches. The dictionaries are made in tools/solver/bodies.py."""
import math

import bodies as B
import setup as S
from physics import _moving as M

ADDITION = ('bodies', 'Multiple flow-driven bodies (rigid body dynamics)',
            'Rigid bodies connected to the ground or to each other by joints: hinges, sliders, ball joints, springs, dampers. The mesh between them deforms (no remeshing during motion, unlike the single body under Motion).'
            '')


def defaults(model):
    return {'bodies': {}, 'links': {}, 'gravity': [0.0, 0.0, 0.0], 'relax': 0.7, 'rounds': 0.0, 'dry': False, 'edgeInner': 0.0, 'edgeOuter': 0.0}


def rows(ctx, key):
    base = B.BODY if key == 'bodies' else B.LINK
    return {r: dict(base, **{k: x for k, x in v.items() if x is not None}) for r, v in S.px.rows(ctx, 'bodies', key)}


def fits(ctx):
    # (several phases: OpenFOAM's force on a body needs one velocity and one density, and stops with "Could not find U, p")
    return M.moves(ctx) and ctx.m['physics']['flow'] != 'euler'


def new_row(ctx, key, kind):
    if key == 'bodies':
        taken = {b['name'] for b in rows(ctx, 'bodies').values()}
        return dict(B.BODY, name=next('body%d' % i for i in range(1, 99) if 'body%d' % i not in taken), joint=kind if kind in [j[0] for j in B.JOINTS] else 'free')
    names = [b['name'] for b in rows(ctx, 'bodies').values()]
    return dict(B.LINK, kind=kind or 'spring', body=names[0] if names else '')


def moving(ctx):
    return [p for b in rows(ctx, 'bodies').values() for p in b['patches']]


def weight(ctx):
    """The acceleration on the bodies: the flow's own gravity where it has one, else the one given here."""
    return None if (ctx.vof or 'p_rgh' in ctx.fields) else [float(x) for x in ctx.px('bodies')['gravity']]


def context(ctx):
    ctx.driven = True                       # (what moves drives the flow)
    if ctx.px('bodies')['dry']:
        M.only_the_mesh(ctx)


def field_bc(ctx, field, patch, b, init):
    return M.wall_velocity(ctx, moving(ctx), field, patch, b, init)


def change(ctx, name, body):
    v = ctx.px('bodies')
    if name == 'system/fvSolution':
        M.solve_on_moving_mesh(ctx, body, with_flow=True)
        M.damped_rounds(ctx, body, M.share_of(ctx, v['rounds']))
    M.without_flow(ctx, name, body)


def force_entry(k):
    from physics import _solidprops as P
    t = []
    for part in str(k.get('forceTable') or '').replace(';', ',').split(','):
        w = part.split()
        if len(w) == 4:
            t.append([float(x) for x in w])
    if len(t) > 1:
        return S.Raw('force           table (%s);' % ' '.join('(%s %s)' % (S.num(x[0]), S.vec(x[1:])) for x in t))
    return S.Raw('force           constant %s;' % S.vec(k['force']))


def files(ctx, files):
    v, all_ = ctx.px('bodies'), rows(ctx, 'bodies')
    if not all_:
        return
    g = weight(ctx)
    if g is None:
        g = [float(x) for x in ctx.ph.get('gravity', [0, 0, 0])] if v['dry'] else [0, 0, 0]          # (from constant/g else)
    mover = B.dictionary(all_, rows(ctx, 'links'), {'gravity': g, 'rho': None if ctx.compressible or ctx.vof or ctx.pascal else ctx.rho, 'relax': v['relax'],
                                                    'test': v['dry'], 'rounds': 5}, S.Raw, S.vec, S.num, int(S.openfoam_version()), force_entry)
    if int(S.openfoam_version()) >= 14 and float(v['edgeOuter']) > 0:
        mover['exterior'] = {'innerDistance': float(v['edgeInner']), 'outerDistance': float(v['edgeOuter'])}
    M.add_entries(files, {'mover': mover})
    if int(S.openfoam_version()) < 14:
        files['0/pointDisplacement'] = M.point_displacement(ctx, moving(ctx))



def changed(case, model, path, value):
    import re
    m = re.match(r'^px\.bodies\.bodies\.(\w+)\.(density|patches)$', path)
    if not m:
        m2 = re.match(r'^px\.bodies\.bodies\.(\w+)\.(mass|centre|inertia|products)$', path)
        if m2:
            model['px']['bodies']['bodies'][m2.group(1)]['density'] = 0.0
        return
    b = dict(B.BODY, **model['px']['bodies']['bodies'][m.group(1)])
    if float(b['density'] or 0) > 0 and b['patches']:
        r = S.body_shape_properties(case, b['patches'], float(b['density']))
        if r['open'] > 1e-3:
            raise S.SetupError('the walls %s do not form a closed body: specify its mass, centre of mass and moments of inertia' % ', '.join(b['patches']))
        tidy = lambda x, size: 0.0 if abs(x) < 1e-9 * size else float('%.8g' % x)                          # noqa: E731
        big = max(r['inertia'])
        model['px']['bodies']['bodies'][m.group(1)].update(
            mass=float('%.8g' % r['mass']), centre=[tidy(x, r['volume'] ** (1 / 3)) for x in r['centre']], inertia=[tidy(x, big) for x in r['inertia']],
            products=[tidy(x, big) for x in r['products']])


def fields_of_body(F, base, b, others, walls):
    out = [F(base + 'patches', 'Body walls', 'patches', [p for p in b['patches'] if p in walls], options=walls, help='They move with the body; no further wall settings are required.'),
           F(base + 'parent', 'Connected to', 'choice', b['parent'] if b['parent'] in others else B.WORLD, options=[[B.WORLD, 'Ground (fixed)']] + [[n, 'Body ' + n] for n in others],
             help='A body connected to a parent body moves with it: the lower arm of a double pendulum is connected to the upper one.'),
           F(base + 'joint', 'Joint', 'choice', b['joint'], options=B.JOINTS)]
    k = b['joint']
    if k in ('hinge', 'ball', 'slideTurn'):
        out.append(F(base + 'point', 'Point on the axis' if k != 'ball' else 'Joint centre', 'vector', b['point'], unit='m', help='Initial position of the joint in global coordinates.'))
    if k != 'ball' and k != 'free':
        out.append(F(base + 'axis', {'plane': 'Plane normal'}.get(k, 'Axis' if k == 'hinge' else 'Translation direction'), 'vector', b['axis']))
    if k == 'slideTurn':
        out.append(F(base + 'turnAxis', 'Rotation axis', 'vector', b['turnAxis']))
    out += [F(base + 'density', 'Body density', 'number', b['density'], unit='kg/m3', min=0,
              help='Above 0: mass, centre of mass and moments of inertia are calculated from the volume enclosed by the body walls. 0: specified below.'),
            F(base + 'mass', 'Mass', 'number', b['mass'], unit='kg', min=0), F(base + 'centre', 'Centre of mass', 'vector', b['centre'], unit='m'),
            F(base + 'inertia', 'Moments of inertia Ixx, Iyy, Izz', 'vector', b['inertia'], unit='kg m2', help='About the centre of mass, in global axes.'),
            F(base + 'products', 'Products of inertia Ixy, Ixz, Iyz', 'vector', b['products'], unit='kg m2', help='As the entries of the inertia matrix; 0 for a body symmetric about the coordinate planes.')]
    if k in ('slide', 'slideTurn'):
        out.append(F(base + 'speed', 'Initial speed', 'number', b['speed'], unit='m/s', help='Along the translation direction.'))
    if k in ('hinge', 'slideTurn', 'plane'):
        out.append(F(base + 'turnRate', 'Initial angular velocity', 'number', b['turnRate'], unit='rad/s'))
    if k in ('free', 'plane'):
        out.append(F(base + 'velocity', 'Initial velocity', 'vector', b['velocity'], unit='m/s'))
    if k in ('free', 'ball'):
        out.append(F(base + 'spin', 'Initial angular velocity', 'vector', b['spin'], unit='rad/s'))
    return out + [F(base + 'inner', 'Inner distance (mesh moves rigidly with the body)', 'number', b['inner'], unit='m', min=0, help='Must contain the boundary layer mesh.'),
                  F(base + 'outer', 'Outer distance (mesh stationary beyond)', 'number', b['outer'], unit='m', min=0,
                    help='The mesh deforms between the two distances: a wider zone allows larger motion. Twice the distance to the nearest wall or body is a good starting value, more for bodies that approach each other (the mesh remains fixed at the other walls).')]


def fields_of_link(F, base, k, names):
    kind = k['kind']
    out = [F(base + 'body', 'Body', 'choice', k['body'] if k['body'] in names else (names[0] if names else ''), options=[[n, n] for n in names])]
    if kind in ('spring', 'stop'):
        out += [F(base + 'anchor', 'Anchor point (fixed)', 'vector', k['anchor'], unit='m'),
                F(base + 'attach', 'Attachment point on the body', 'vector', k['attach'], unit='m', help='Initial position of the attachment point.'),
                F(base + 'stiffness', 'Stiffness', 'number', k['stiffness'], unit='N/m', min=0),
                F(base + 'restLength', 'Rest length' if kind == 'spring' else 'Engagement length', 'number', k['restLength'], unit='m', min=0,
                  help=None if kind == 'spring' else 'No force while the two points are closer than this. OpenFOAM has no hard joint limits: use a stiff stop to limit the motion.'),
                F(base + 'damping', 'Damping', 'number', k['damping'], unit='N s/m', min=0)]
    elif kind == 'turnSpring':
        out += [F(base + 'axis', 'Axis', 'vector', k['axis']), F(base + 'stiffness', 'Stiffness', 'number', k['stiffness'], unit='N m/rad', min=0,
                  help='Restoring moment towards the initial orientation (relative to the ground, also for a body connected to another body).'),
                F(base + 'damping', 'Damping', 'number', k['damping'], unit='N m s/rad', min=0)]
    elif kind == 'force':
        out += [F(base + 'force', 'Force', 'vector', k['force'], unit='N'),
                F(base + 'forceTable', 'Time variation', 'text', k['forceTable'], unit='s, N', help='Empty: constant. Otherwise "time Fx Fy Fz", separated by commas: 0 0 0 0, 1 0 0 5.'),
                F(base + 'attach', 'Point of application', 'vector', k['attach'], unit='m', help='Fixed in space (does not move with the body).')]
    else:
        out.append(F(base + 'damping', 'Damping coefficient', 'number', k['damping'], unit='N s/m' if kind == 'damper' else 'N m s/rad', min=0,
                     help='Opposes the translational velocity of the body\'s joint.' if kind == 'damper' else 'Opposes the angular velocity.'))
    return out


def sections(ctx, sections):
    F, v = S._field, ctx.px('bodies')
    all_, links = rows(ctx, 'bodies'), rows(ctx, 'links')
    walls = [p['name'] for p in ctx.patches if ctx.role(p) == 'wall']
    names = [b['name'] for b in all_.values()]
    fields = []
    for r, b in all_.items():
        base = 'px.bodies.bodies.%s.' % r
        fields.append(S.px.row_head(F, 'bodies', 'bodies', r, 'Body ' + b['name']))
        fields.append(F(base + 'name', 'Name', 'text', b['name']))
        fields += fields_of_body(F, base, b, [n for n in names if n != b['name']], walls)
    fields.append(S.px.list_fields(F, 'bodies', 'bodies', 'Add body', B.JOINTS))
    for r, k in links.items():
        fields.append(S.px.row_head(F, 'bodies', 'links', r, dict(map(tuple, B.LINKS)).get(k['kind'], k['kind'])))
        fields += fields_of_link(F, 'px.bodies.links.%s.' % r, k, names)
    if names:
        fields.append(S.px.list_fields(F, 'bodies', 'links', 'Add spring, damper or force', B.LINKS))
    if weight(ctx) is not None:
        fields.append(F('px.bodies.gravity', 'Gravitational acceleration on the bodies', 'vector', v['gravity'], unit='m/s2',
                        help='Applied to the body mass, for example 0 0 -9.81. Gravity is not included in this flow, so there is no buoyancy: specify the net (weight minus buoyancy) acceleration where it matters.'))
    fields += [F('px.bodies.relax', "Acceleration relaxation factor", 'number', v['relax'], min=0.01, max=1,
                 help='Fraction of the new acceleration applied in each outer corrector. Without it a light body in a dense fluid becomes unstable (added-mass instability): about 1 / (1 + added mass / body mass). Neutrally buoyant sphere: 0.67; foam sphere in water: 0.05 to 0.1.'
                      ''),
               M.rounds_field('px.bodies.rounds', v['rounds'], ctx)]
    if int(S.openfoam_version()) >= 14:
        fields += [F('px.bodies.edgeInner', 'Fixed-mesh distance from other boundaries (inner)', 'number', v['edgeInner'], unit='m', min=0, help='For bodies near a wall: cells within this distance of the other boundaries remain stationary.'),
                   F('px.bodies.edgeOuter', 'Fixed-mesh distance from other boundaries (outer)', 'number', v['edgeOuter'], unit='m', min=0, help='0: no constraint from the other boundaries.')]
    fields.append(F('px.bodies.dry', 'Mesh motion only (no flow solution)', 'bool', bool(v['dry']),
                    help='The bodies move under gravity, springs and initial velocities only and no flow is solved: a quick check of the motion and mesh deformation before the full run.'))
    S.insert_section(sections, 'rotation', {'id': 'bodies', 'title': 'Moving bodies', 'fields': fields})


def problems(ctx, roles, add):
    v, all_ = ctx.px('bodies'), rows(ctx, 'bodies')
    base = 'px.bodies.bodies.'
    if ctx.iterating:
        add('error', 'physics.time', 'flow-driven bodies require a transient run')
    if M.own_motion(ctx):
        add('error', 'px.bodies.on', '%s is also enabled under Motion: only one mesh motion method can be active' % M.own_motion(ctx))
    if not all_:
        add('error', 'px.bodies.on', 'no body defined: add one under Moving bodies')
        return
    names, seen = [b['name'] for b in all_.values()], {}
    if len(B.order(all_)) < len(all_):
        add('error', 'px.bodies.on', 'the bodies are connected in a closed loop: one of them must be connected to the ground')
    for r, b in all_.items():
        here, n = base + r + '.', b['name']
        import re
        if not re.fullmatch(r'[A-Za-z_]\w*', str(n)) or names.count(n) > 1 or n in (B.WORLD, 'root', 'exterior'):
            add('error', here + 'name', 'body "%s": every body needs a unique name of letters, digits and _' % n)
        if not [p for p in b['patches'] if roles.get(p) == 'wall']:
            add('error', here + 'patches', 'body %s: select the walls of the body' % n)
        for p in b['patches']:
            if p in seen:
                add('error', here + 'patches', 'wall %s is assigned to both body %s and body %s' % (p, seen[p], n))
            seen[p] = n
        if float(b['mass']) <= 0:
            add('error', here + 'mass', 'body %s: the mass must be above zero' % n)
        if min(float(x) for x in b['inertia']) <= 0:
            add('error', here + 'inertia', 'body %s: the moments of inertia must be above zero' % n)
        if b['joint'] not in ('free', 'ball') and S.mag(b['axis']) == 0 or b['joint'] == 'slideTurn' and S.mag(b['turnAxis']) == 0:
            add('error', here + 'axis', 'body %s: an axis has zero length' % n)
        if not 0 <= float(b['inner']) < float(b['outer']):
            add('error', here + 'inner', 'body %s: specify the inner distance (mesh moves with the body) and a larger outer distance (mesh stationary)' % n)
        elif float(b['inner']) == 0:
            add('warning', here + 'inner', 'body %s: the mesh deforms directly from the wall: the boundary layer cells are distorted' % n)
    if not 0 < float(v['relax']) <= 1:
        add('error', 'px.bodies.relax', 'relaxation factor: above 0, at most 1')
    for r, k in rows(ctx, 'links').items():
        if k['body'] not in names:
            add('warning', 'px.bodies.links.%s.body' % r, 'a spring, damper or force is not assigned to a body: ignored')
        if k['kind'] == 'turnSpring' and S.mag(k['axis']) == 0:
            add('error', 'px.bodies.links.%s.axis' % r, 'the axis of the torsional spring has zero length')
        if k['kind'] == 'force' and str(k['forceTable']).strip() and any(len(x.split()) not in (0, 4) for x in str(k['forceTable']).replace(';', ',').split(',')):
            add('error', 'px.bodies.links.%s.forceTable' % r, 'the force table must be "time Fx Fy Fz", separated by commas')
    if not v['dry']:
        M.rounds_problems(ctx, 'px.bodies.rounds', v['rounds'], add)
    if not v['dry'] and int(ctx.m['numerics'].get('outerCorrectors', 1)) < 2:
        add('warning', 'numerics.outerCorrectors', 'flow-driven bodies: use 2 or more outer correctors per time step (a light body in a dense fluid needs more)')
