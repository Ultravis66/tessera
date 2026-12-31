# SPDX-License-Identifier: GPL-3.0-or-later
"""Three or more fluids that do not mix, with a free surface between each two (OpenFOAM's incompressibleMultiphaseVoF and
compressibleMultiphaseVoF, 13 and 14): oil on water under air, a lens of oil, mercury, water and air in one tank.

Made on top of the VOF flow of setup.py (ctx.vof is set); a list holds the fluids, each pair has its surface tension, and
every fluid has a phase fraction of its own.
"""
from itertools import combinations

import setup as S

from . import _fluids as fl
from . import compressible_vof as cv
from . import vof_surface as vs

FLOW = ('multiphase_vof', 'Multiphase flow with free surfaces (VOF, three or more fluids)',
        'any number of immiscible fluids with a surface tension for each pair (oil on water under air); incompressible, or compressible with heat transfer (OpenFOAM\'s incompressibleMultiphaseVoF and compressibleMultiphaseVoF); transient only.'
        '')
TIMES = ('transient',)
FREE_SURFACE = True


def compressible(model):
    return bool(((model.get('px') or {}).get('multiphase_vof') or {}).get('compressible'))


def ABSOLUTE(model):                        # noqa: N802  (the registry's name)
    return compressible(model)


def row(name, preset):
    return dict(fl.law_defaults(preset), name=name)


def defaults(model):
    return {'compressible': False, 'phases': {'r1': row('water', 'water'), 'r2': row('oil', 'oil'), 'r3': row('air', 'air')},
            'fillFluid': 'r1', 'base': 'r3', 'sharp': 1.0, 'subSteps': 0, 'sound': 0.0}


def new_row(ctx, key, kind):
    names = [v['name'] for _, v in ctx.fluids] if getattr(ctx, 'fluids', None) else []
    name, n = kind if kind in fl.NAMED else 'fluid', 2
    base = name
    while name in names:
        name, n = '%s%d' % (base, n), n + 1
    return row(name, kind if kind in fl.NAMED else 'water')


def key(a, b):
    """The key of a pair of rows (each pair once, the smaller name first)."""
    return '%s_%s' % tuple(sorted((a, b), key=lambda k: (len(k), k)))


# surface tensions (N/m, 20 C) of pairs from the list of fluids: what stands in the form until a number is typed
TENSIONS = {('air', 'water'): 0.0728, ('air', 'seawater'): 0.0735, ('air', 'oil'): 0.031, ('air', 'petrol'): 0.0216, ('air', 'ethanol'): 0.0223,
            ('air', 'glycerine'): 0.063, ('air', 'mercury'): 0.485, ('oil', 'water'): 0.05, ('petrol', 'water'): 0.05, ('mercury', 'water'): 0.415,
            ('mercury', 'oil'): 0.36}


def sigma(ctx, a, b):
    v = ctx.px('multiphase_vof').get('sigma_' + key(a, b))
    if v is not None:
        return float(v)
    kinds = dict((k, q.get('preset')) for k, q in ctx.fluids)
    return TENSIONS.get(tuple(sorted((str(kinds[a]), str(kinds[b])))), 0.07)


def context(ctx):
    v, ini = ctx.px('multiphase_vof'), ctx.m['initial']
    full = lambda q: S.merge(row('fluid', q.get('preset') if q.get('preset') in fl.NAMED else 'water'), q)      # noqa: E731
    ctx.fluids = [(k, full(q)) for k, q in S.px.rows(ctx, 'multiphase_vof', 'phases')] or [('r1', row('water', 'water'))]
    ctx.compressible = bool(v['compressible'])
    ctx.vof, ctx.liquid, ctx.pascal = True, False, True
    ctx.solver = 'compressibleMultiphaseVoF' if ctx.compressible else 'incompressibleMultiphaseVoF'
    ctx.energy = 'e' if ctx.compressible else ctx.energy
    p, T = max(float(ini['p']), 1.0), max(float(ini.get('T', fl.T0)), 1.0)
    ctx.fluid_rho = [(k, fl.law_rho(q, p, T) if ctx.compressible else float(q['rho0'])) for k, q in ctx.fluids]
    ctx.sigmas = {(a, b): sigma(ctx, a, b) for (a, _), (b, _) in combinations(ctx.fluids, 2)}
    heavy = max(range(len(ctx.fluids)), key=lambda i: ctx.fluid_rho[i][1])
    light = min(range(len(ctx.fluids)), key=lambda i: ctx.fluid_rho[i][1])
    # (setup.py's two fluids: the heaviest and the lightest, for levels, reference values and advice)
    ctx.phase1, ctx.phase2 = ctx.fluids[heavy][1]['name'], ctx.fluids[light][1]['name']
    ctx.alpha = 'alpha.' + ctx.phase1
    ctx.rho1, ctx.rho2 = ctx.fluid_rho[heavy][1], ctx.fluid_rho[light][1]
    ctx.mu1, ctx.mu2 = (float(ctx.fluids[i][1]['mu']) for i in (heavy, light))
    ctx.rho, ctx.mu = ctx.rho1, ctx.mu1
    ctx.nu = ctx.mu / ctx.rho if ctx.rho > 0 else 1e-6
    ctx.fractions = ['alpha.' + q['name'] for _, q in ctx.fluids]
    ctx.fields = ['U'] + (['p'] if ctx.compressible else []) + ['p_rgh'] + (['T'] if ctx.compressible else []) + ctx.fractions + list(ctx.tfields) \
        + (['nut'] if ctx.turbulent else [])
    ctx.dims.update({f: '[0 0 0 0 0 0 0]' for f in ctx.fractions}, p='[1 -1 -2 0 0 0 0]')
    ctx.flux, ctx.driven = 'rhoPhi', True
    ctx.laws, ctx.sound = [q for _, q in ctx.fluids], float(v['sound'])


def switch(case, model, on):
    if on:
        cv.switch(case, model, on)


def changed(case, model, path, value):
    parts = path.split('.')
    if path == 'px.multiphase_vof.compressible':
        S.gauge_or_absolute(model, bool(value))
    if parts[:3] == ['px', 'multiphase_vof', 'phases'] and len(parts) == 5:
        kept = model['px']['multiphase_vof']['phases']
        start = defaults(model)['phases'].get(parts[3]) or row('fluid', 'water')
        v = S.merge(start, kept.get(parts[3]) or {})
        fl.law_changed(v, parts[4], value)
        kept[parts[3]] = v


def start(ctx, init):
    for f in ctx.fractions:
        init[f] = 0.0
    if ctx.compressible:
        cv.start(ctx, init)


# -------------------------------------------------------------- boundaries --
def boundary_fields(ctx, role, fields):
    if ctx.compressible:
        fields = cv.boundary_fields(ctx, role, fields)
    if role == 'wall':
        fields = [f for f in fields if f['key'] not in ('contactAngle',)]
        i = next((i for i, f in enumerate(fields) if f['key'] == 'wetting'), len(fields))
        fields[i:i + 1] = [S.F('wetting', 'Contact angles', 'choice', 'none', options=[['none', 'None (90 degrees everywhere)'], ['angle', 'Specified for each pair']],
                               help='Angle between the fluid interface and the wall, measured through the first fluid of the pair: below 90 degrees that fluid wets the wall.',
                               when=lambda b: b['motion'] != 'slip')]
        for (a, qa), (b, qb) in combinations(ctx.fluids, 2):
            fields.insert(i + 1, S.F('angle_' + key(a, b), 'Contact angle of %s against %s' % (qa['name'], qb['name']), 'number', 90.0, 'deg',
                                     when=lambda b_: b_['motion'] != 'slip' and b_.get('wetting') == 'angle', min=0))
            i += 1
    elif role == 'velocityInlet':
        fields = [f for f in fields if f['key'] != 'level']
        for f in fields:
            if f['key'] == 'fluid':
                f.update(options=vs.fluid_options(ctx), default=ctx.fluids[0][0], help=None)
    return fields


def field_bc(ctx, field, patch, b, init):
    if ctx.compressible:
        out = cv.field_bc(ctx, field, patch, b, init)
        if out is not None:
            return out
    if not field.startswith('alpha.'):
        return None
    role = b['role']
    if role == 'wall':
        if b.get('motion') == 'slip' or b.get('wetting') != 'angle':
            return {'type': 'zeroGradient'}
        me = next(k for k, q in ctx.fluids if 'alpha.' + q['name'] == field)
        angles = {}
        for k, q in ctx.fluids:
            if k == me:
                continue
            given = float(b.get('angle_' + key(me, k), 90.0))
            first = [x for x, _ in ctx.fluids if x in (me, k)][0] == me
            angles[q['name']] = {'theta0': S.num(given if first else 180.0 - given)}
        return {'type': 'alphaContactAngle', 'contactAngleProperties': angles, 'value': S.uniform(0)}
    if role == 'velocityInlet':
        return {'type': 'fixedValue', 'value': vs._held(b['fluid'], ctx, field)}
    if role == 'atmosphere':
        v = vs._held(vs.lighter(ctx), ctx, field)
        return {'type': 'inletOutlet', 'inletValue': v, 'value': v}
    return {'type': 'zeroGradient'}


# ------------------------------------------------------------------- files --
def change(ctx, name, body):
    v = ctx.px('multiphase_vof')
    if ctx.compressible and name != 'system/setFieldsDict':
        cv.change(ctx, name, body)
    if name == 'constant/phaseProperties':
        body['phases'] = [q['name'] for _, q in ctx.fluids]
        body.pop('sigma', None)
        names = dict((k, q['name']) for k, q in ctx.fluids)
        body['sigmas'] = S.Raw('sigmas\n(\n%s\n);' % '\n'.join('    (%s %s) %s' % (names[a], names[b], S.num(s)) for (a, b), s in ctx.sigmas.items()))
    elif name == 'system/fvSchemes':
        div = body['divSchemes']
        div['div(phi,alpha)'], div['div(phirb,alpha)'] = 'Gauss vanLeer', 'Gauss linear'
        if ctx.compressible:
            div['div(phi,rho)'], div['div(rhoPhi,T)'] = 'Gauss upwind', div['div(alphaRhoPhi,T)']
            for k in ('div(alphaRhoPhi,e)', 'div(alphaRhoPhi,T)', 'div(phid1,p_rgh)', 'div(phid2,p_rgh)', 'div(phid,p_rgh)'):
                div.pop(k)
    elif name == 'system/fvSolution':
        for k in [k for k in body['solvers'] if k.strip('"').startswith('alpha.')]:
            body['solvers'].pop(k)
        n = int(v['subSteps'])
        body['solvers'] = dict({'"alpha.*"': {'nSubCycles': n if n > 0 else S.Raw('nSubCycles      polynomial (0 2);'), 'cAlpha': float(v['sharp'])}}, **body['solvers'])
    elif name == 'system/setFieldsDict':
        # one fluid everywhere, one below the fill level; the start regions follow (vof_surface.change)
        body['defaultValues'] = {f: x for f, x in vs.fractions(ctx, vs.known(ctx, v['base'])).items()}
        body['zones'] = {k: z for k, z in body['zones'].items() if k == 'fillLevel'}
        if 'fillLevel' in body['zones']:
            body['zones']['fillLevel']['values'] = dict(vs.fractions(ctx, vs.known(ctx, v['fillFluid'])))
        if ctx.compressible:
            cv.change(ctx, name, body)
    elif name == 'system/controlDict':
        f = body.get('functions', {}).get('fluidVolume')
        if f:
            f['fields'] = volumes(ctx)


def volumes(ctx):
    """The fractions in the order their volumes are recorded: that of setup.py's fluid 1 first (the run monitor takes it)."""
    return [ctx.alpha] + [f for f in ctx.fractions if f != ctx.alpha]


def files(ctx, files):
    for k in [k for k in files if k.startswith('constant/physicalProperties')]:
        files.pop(k)
    for _, q in ctx.fluids:
        if ctx.compressible:
            files['constant/physicalProperties.' + q['name']] = fl.law_file(ctx, q['name'], q)
        else:
            files['constant/physicalProperties.' + q['name']] = S.case_file(ctx, 'constant', 'physicalProperties.' + q['name'], {
                'viscosityModel': 'constant', 'nu': S.num(float(q['mu']) / float(q['rho0'])), 'rho': S.num(float(q['rho0']))})


def commands(ctx):
    return [('setFields', 'initialising the phase distribution')]


def fv_constraints(ctx):
    return cv.fv_constraints(ctx) if ctx.compressible else {}


# -------------------------------------------------------------------- form --
def sections(ctx, sections):
    f, v = S._field, ctx.px('multiphase_vof')
    base = 'px.multiphase_vof.'
    physics, fluids, initial, num = (S.section(sections, k) for k in ('physics', 'fluid', 'initial', 'numerics'))
    S.drop_fields(physics, 'physics.densityLaw', 'physics.transonic')
    physics['fields'].append(f(base + 'compressible', 'Compressible with heat transfer', 'bool', bool(v['compressible']),
                               help='Each fluid has a pressure- and temperature-dependent density, and the energy equation is solved.'))
    out = []
    for n, (k, q) in enumerate(ctx.fluids, 1):
        b = base + 'phases.%s.' % k
        out += [S.px.row_head(f, 'multiphase_vof', 'phases', k, 'Fluid %d' % n),
                f(b + 'name', 'Name', 'text', q['name'], help='Letters, digits and _ only; used in the file names, e.g. alpha.%s.' % q['name'])]
        if ctx.compressible:
            out += fl.law_fields(b, q, 'Properties', ctx)
        else:
            out += [f(b + 'preset', 'Fluid', 'choice', q['preset'], options=fl.presets(), help='Selecting a fluid sets its density and viscosity; changing either switches the selection to Custom.'),
                    f(b + 'rho0', 'Density', 'number', q['rho0'], unit='kg/m3', min=1e-12), f(b + 'mu', 'Dynamic viscosity', 'number', q['mu'], unit='Pa s', min=0)]
    out.append(S.px.list_fields(f, 'multiphase_vof', 'phases', 'Add fluid', [[k, x['label']] for k, x in fl.NAMED.items()]))
    out.append(f(None, 'Surface tension of each pair', 'info', '', heading=True))
    for (a, qa), (b, qb) in combinations(ctx.fluids, 2):
        out.append(f(base + 'sigma_' + key(a, b), '%s and %s' % (qa['name'], qb['name']), 'number', ctx.sigmas[(a, b)], unit='N/m', min=0,
                     help='Defaults are typical values at 20 C for library fluids and 0.07 for others. Water-air 0.073, oil-air 0.03, water-oil 0.02 to 0.05, mercury-air 0.485. 0: none.' if (a, b) == next(iter(ctx.sigmas)) else None))
    fluids['fields'] = out
    choices = vs.fluid_options(ctx)
    keep = [x for x in initial['fields'] if not str(x.get('path', '')).startswith(('initial.region', 'initial.potentialFlow'))]
    i = next(i for i, x in enumerate(keep) if x.get('path') == 'initial.fill')
    keep[i].update(label='Initial fill', options=[['level', 'One fluid below a level'], ['none', 'None (initial regions below only)']],
                   help='One fluid below a level and one in the rest of the domain; the initial regions are applied on top, in list order.')
    more = [f(base + 'base', 'Fluid in the rest of the domain', 'choice', vs.known(ctx, v['base']), options=choices)]
    if ctx.m['initial'].get('fill', 'level') == 'level':
        more.insert(0, f(base + 'fillFluid', 'Fluid below the level', 'choice', vs.known(ctx, v['fillFluid']), options=choices))
        i += 1
    keep[i + 1:i + 1] = more
    initial['fields'] = keep
    num['fields'] = [x for x in num['fields'] if x['label'] != 'Free surface'] + [
        f(base + 'sharp', 'Interface compression coefficient', 'number', v['sharp'], unit='-', min=0, max=4, help='1 keeps the interfaces 2 to 3 cells thick; with 0 they become diffuse.'),
        f(base + 'subSteps', 'Phase-fraction sub-cycles', 'number', v['subSteps'], min=0, max=20, integer=True, help='0: automatic, based on the Courant number (two per unit).')]
    if ctx.compressible:
        cv.sound_fields(ctx, sections, base + 'sound')
    mon = S.section(sections, 'monitors')
    for x in mon['fields']:
        if x['label'] == 'Volume of fluid 1':
            x.update(label='Volume of each fluid', value='recorded every time step: constant in a closed domain (a check of volume conservation)')


def problems(ctx, roles, add):
    names = [q['name'] for _, q in ctx.fluids]
    for k, q in ctx.fluids:
        where = 'px.multiphase_vof.phases.%s.' % k
        if not S.VOF_NAME.match(str(q['name'])):
            add('error', where + 'name', 'name %s: use letters, digits and _ only, starting with a letter (it is used in OpenFOAM file names)' % (q['name'] or '(empty)'))
        elif names.count(q['name']) > 1:
            add('error', where + 'name', 'two fluids are named %s' % q['name'])
        if ctx.compressible:
            fl.law_problems(q, where, q['name'], add)
    if len(names) < 2:
        add('error', 'px.multiphase_vof.base', 'add a second fluid')
    elif len(names) == 2:
        add('warning', 'px.multiphase_vof.base', 'for two fluids the two-phase VOF flow is faster and keeps the interface sharper')
    # a drop of c between a and b spreads without end where the tension between a and b is above the sum of the other two
    for (a, qa), (b, qb) in combinations(ctx.fluids, 2):
        for c, qc in ctx.fluids:
            if c not in (a, b):
                s, t = ctx.sigmas[(a, b)], sum(ctx.sigmas[p] for p in ctx.sigmas if c in p and (a in p or b in p))
                if s > t > 0:
                    add('warning', 'px.multiphase_vof.sigma_' + key(a, b), '%s spreads into a film between %s and %s (%.3g N/m exceeds the sum of its own two surface tensions, %.3g): the film thickness is limited by the cell size of this mesh'
                        % (qc['name'], qa['name'], qb['name'], s, t))


# ------------------------------------------------------------------ results --
def monitors(ctx, case, thin):
    rows = [r for r in thin(fl.history(ctx, case, 'fluidVolume', 'volFieldValue.dat')) if len(r) > len(ctx.fractions)]
    if not rows:
        return []
    return [{'id': 'fluidVolumes', 'name': 'Volume of each fluid', 'kind': 'volume', 'quantity': 'volume', 'unit': 'm3', 'what': 'domain total',
             'series': [{'name': f[6:], 'time': [r[0] for r in rows], 'y': [r[1 + i] for r in rows]} for i, f in enumerate(volumes(ctx))]}]


def results(ctx):
    out = cv.results(ctx) if ctx.compressible else {}
    out['alphas'] = ('Phase index (%s)' % ', '.join('%d: %s' % (i, q['name']) for i, (_, q) in enumerate(ctx.fluids)), '-')
    return out
