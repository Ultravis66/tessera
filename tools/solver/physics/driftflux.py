# SPDX-License-Identifier: GPL-3.0-or-later
"""Settling and sludge: fine solids that sink through a liquid, solved as one mixture (OpenFOAM's
incompressibleDriftFlux).

The mixture has one velocity; the solids drift through it at a speed that follows from their share. Cheaper than two
velocities (euler.py) and right where the solids follow the liquid but for their sinking: settling tanks, thickeners,
sludge, dredged silt. Follows incompressibleDriftFlux/dahl and tank3D, which 13 and 14 share.
"""
import math
import re

import setup as S
from physics import _vessel as VESSEL

FLOW = ('driftflux', 'Drift-flux mixture (settling, sludge)',
        'sedimentation of fine solids in a liquid: settling tanks, thickeners, sludge. One mixture velocity plus a settling velocity for the solids; much faster than solving every phase.'
        '')
LIKE = 'incompressible'
ABSOLUTE = False
TIMES = ('transient',)

SETTLING = {'simple': 'Dahl (exponential hindered settling)', 'general': 'Takacs (double exponential)', 'MichaelsBolger': 'Michaels-Bolger (limited by maximum packing)'}
VISCOSITY = {'slurry': 'Thomas (slurry of spherical particles)', 'plastic': 'Plastic viscosity (sludge without yield stress)', 'BinghamPlastic': 'Bingham plastic (sludge with yield stress)',
             'Quemada': 'Quemada (limited by maximum packing)'}       # (Herschel-Bulkley is left out: OpenFOAM 13 and 14 cap it at the viscosity of the liquid, and it stops at the start)
PACKING = {'none': 'None', 'Green': 'Green', 'Landman': 'Landman', 'DeClercq': 'De Clercq'}
RAS = ('laminar', 'kEpsilon', 'kOmegaSST')

PRESETS = {
    'tank': ('Settling tank', 'sludge in slow-moving water, as in Dahl\'s test tank',
             {'solids': 'sludge', 'rhoSolids': 1996.0, 'rhoLiquid': 996.0, 'nu': 1.7871e-6, 'law': 'simple', 'given': 'speed', 'speed': 0.0021984, 'a': 285.84,
              'viscosity': 'BinghamPlastic', 'coeff': 0.00023143, 'exponent': 179.26, 'yieldCoeff': 0.0005966, 'yieldExponent': 1050.8, 'yieldOffset': 0.0,
              'muMax': 10.0, 'packing': 'none', 'alpha': 0.001, 'fill': 'uniform', 'alphaMax': 1.0, 'buoyant': True}),
    'column': ('Settling column', 'fine sand or silt in still water: a clear layer develops from the top',
               {'solids': 'silt', 'rhoSolids': 2650.0, 'rhoLiquid': 998.2, 'nu': 1.004e-6, 'law': 'MichaelsBolger', 'given': 'size', 'd': 5e-5, 'a0': 0.0, 'a1Power': 4.65,
                'viscosity': 'slurry', 'packing': 'Green', 'alpha': 0.1, 'fill': 'uniform', 'alphaMax': 0.62, 'buoyant': False}),
}


def defaults(model):
    return {'solids': 'solids', 'liquid': 'water', 'rhoSolids': 2650.0, 'rhoLiquid': 998.2, 'nu': 1.004e-6,
            'gravity': [0.0, 0.0, -9.81],
            'law': 'simple', 'given': 'speed', 'speed': 0.002, 'd': 5e-5, 'a': 5.0, 'a1': 0.1, 'residualAlpha': 0.0, 'a0': 0.0, 'a1Power': 4.65,
            'viscosity': 'slurry', 'coeff': 0.00023143, 'exponent': 179.26, 'yieldCoeff': 0.0005966, 'yieldExponent': 1050.8, 'yieldOffset': 0.0,
            'muMax': 10.0, 'q': 2.0,
            # (without a pressure in the packed layer the cells on the floor fill up to solids alone, and the solver divides
            # by the share of the liquid: a run with a = 2 ended after 37 s)
            'packing': 'Green', 'sigma0': 0.3, 'packingN': 9.0, 'beta': 0.05, 'alphaGel': 0.55, 'alphaMax': 1.0,
            'buoyant': True, 'fill': 'uniform', 'alpha': 0.05, 'alphaAbove': 0.0, 'level': 0.0, 'maxDeltaT': 1.0}


def values(ctx):
    return ctx.px('driftflux')


def stokes(d, rho_s, rho, nu, g):
    """The speed at which a ball sinks by itself: Stokes, with the drag of Schiller and Naumann where it is not slow."""
    w = abs(rho_s / rho - 1) * g * d * d / (18 * nu)
    for _ in range(100):
        f = 1 + 0.15 * (w * d / nu) ** 0.687
        new = abs(rho_s / rho - 1) * g * d * d / (18 * nu * f)
        if abs(new - w) < 1e-12 * max(new, 1e-30):
            break
        w = 0.5 * (w + new)
    return w


def single_speed(v):
    """The settling speed of one grain by itself [m/s], given or from its size."""
    if v['given'] == 'size':
        return stokes(float(v['d']), float(v['rhoSolids']), max(float(v['rhoLiquid']), 1e-9), max(float(v['nu']), 1e-12), S.mag(v['gravity']))
    return abs(float(v['speed']))


def context(ctx):
    v = values(ctx)
    ctx.solver = 'incompressibleDriftFlux'
    ctx.ph = dict(ctx.ph, gravity=v['gravity'])
    ctx.solids = 'alpha.' + v['solids']
    ctx.fields = ['U', 'p_rgh', ctx.solids] + list(ctx.tfields) + (['nut'] if ctx.turbulent else [])
    ctx.dims.update({'p_rgh': '[1 -1 -2 0 0 0 0]', ctx.solids: '[0 0 0 0 0 0 0]', 'p': '[1 -1 -2 0 0 0 0]'})
    ctx.pascal, ctx.driven = True, True
    ctx.rho, ctx.nu = float(v['rhoLiquid']), float(v['nu'])
    ctx.mu = ctx.rho * ctx.nu
    ctx.flux = 'rhoPhi'


def roles(ctx):
    return ['wall', 'velocityInlet', 'pressureOutlet', 'symmetry']


def boundary_fields(ctx, role, fields):
    v = values(ctx)
    if role in ('velocityInlet', 'massFlowInlet'):
        return fields + [S.F('solids', 'Inlet volume fraction of %s' % v['solids'], 'number', float(v['alpha']), '-', '0.01 is 1 % by volume.', min=0)]
    if role == 'pressureOutlet':
        out = [f for f in fields if f['key'] in ('p', 'backflow')]
        for f in out:
            if f['key'] == 'p':
                f['label'], f['unit'] = 'Pressure', 'Pa gauge'
                f['help'] = 'Excluding the hydrostatic head: 0 for a standard outlet, a weir or an open end.'
        return out
    return fields


def switch(case, model, on):
    if not on:
        return
    model['initial'].update(potentialFlow=False, U=[0.0, 0.0, 0.0], p=0.0)
    model['physics'].update(rotation=False, bodyMotion=False)
    if model['physics'].get('turbulence') not in RAS:
        model['physics']['turbulence'] = 'kEpsilon'
    model['run'].update(adjustTimeStep=True, maxCo=1.0)


def clean_name(text, other):
    n = re.sub(r'[^A-Za-z0-9]', '', str(text)) or 'solids'
    n = n if n[0].isalpha() else 'p' + n
    return n + '2' if n == other else n


def changed(case, model, path, value):
    if path in ('px.driftflux.solids', 'px.driftflux.liquid'):
        kept = model['px']['driftflux']
        now = S.merge(defaults(model), kept)
        key = path.split('.')[-1]
        kept[key] = clean_name(value, now['liquid' if key == 'solids' else 'solids'])


def action(case, model, action, body, bashrc):
    name = action.partition('_')[2]
    if name not in PRESETS:
        raise S.SetupError('no action %s here' % action)
    old = (model.get('px') or {}).get('driftflux') or {}
    model.setdefault('px', {})['driftflux'] = dict(PRESETS[name][2], **{k: old[k] for k in ('gravity', 'level') if k in old})
    model['physics']['turbulence'] = 'laminar' if name == 'column' else 'kEpsilon'
    model['run'].update(adjustTimeStep=True, maxCo=1.0 if name == 'column' else 2.0, deltaT=0.01 if name == 'column' else 0.1)
    return model, '%s: the solids, settling velocity and mixture viscosity models are set. Now specify the inlets and the initial conditions of the vessel.' % PRESETS[name][0]


def start(ctx, init):
    v = values(ctx)
    init['p_rgh'] = init['p']
    init[ctx.solids] = float(v['alphaAbove' if v['fill'] == 'level' else 'alpha'])


def field_bc(ctx, field, patch, b, init):
    role = b['role']
    if field == 'p_rgh':
        if role == 'pressureOutlet':
            return {'type': 'fixedValue', 'value': S.uniform(float(b['p']))}
        return {'type': 'fixedFluxPressure', 'value': S.uniform(init['p_rgh'])}
    if field == ctx.solids:
        if role in ('velocityInlet', 'massFlowInlet'):
            return {'type': 'fixedValue', 'value': S.uniform(float(b['solids']))}
        if role == 'pressureOutlet':
            return {'type': 'inletOutlet', 'inletValue': S.uniform(0.0), 'value': S.uniform(init[field])}
        return {'type': 'zeroGradient'}


def phase_properties(ctx):
    v = values(ctx)
    g = S.mag(v['gravity']) or 9.81
    vc = single_speed(v) / g                # (OpenFOAM multiplies it by the acceleration)
    law = {'simple': {'a': float(v['a'])}, 'general': {'a': float(v['a']), 'a1': float(v['a1']), 'residualAlpha': float(v['residualAlpha'])},
           'MichaelsBolger': {'a0': float(v['a0']), 'a1': float(v['a1Power'])}}[v['law']]
    body = {'phases': [v['solids'], v['liquid']], 'alphaMax': float(v['alphaMax']), 'relativeVelocityModel': v['law'], v['law'] + coeffs(): dict({'Vc': vc}, **law)}
    if v['packing'] != 'none':
        more = {'beta': float(v['beta'])} if v['packing'] == 'DeClercq' else {'n': float(v['packingN'])}
        body['packingDispersionModel'] = v['packing']
        body[v['packing'] + coeffs()] = dict({'sigma0': float(v['sigma0']), 'alphaGel': float(v['alphaGel'])}, **more)
    return body


def coeffs():
    return '' if int(S.openfoam_version()) >= 14 else 'Coeffs'


def solids_properties(ctx):
    v = values(ctx)
    model = v['viscosity']
    plastic = {'coeff': float(v['coeff']), 'exponent': float(v['exponent']), 'muMax': float(v['muMax'])}
    more = {'plastic': plastic,
            'BinghamPlastic': dict(plastic, BinghamCoeff=float(v['yieldCoeff']), BinghamExponent=float(v['yieldExponent']), BinghamOffset=float(v['yieldOffset'])),
            'Quemada': {'q': float(v['q']), 'muMax': float(v['muMax'])}}.get(model, {})
    # (the densest packing stands here too: a run that reads the file again takes it from here)
    # (the Bingham model reads the part of the plastic one under that name)
    key = '"(plastic|BinghamPlastic)%s"' % coeffs() if model == 'BinghamPlastic' else model + coeffs()
    return {'viscosityModel': model, **({key: more} if more else {}), 'rho': float(v['rhoSolids']), 'alphaMax': float(v['alphaMax'])}


def change(ctx, name, body):
    v = values(ctx)
    if name == 'system/fvSchemes':
        old = body['divSchemes']
        flow, scalar = old['div(phi,U)'], next((old['div(phi,%s)' % f] for f in ctx.tfields), 'Gauss upwind')
        body['ddtSchemes'] = {'default': 'Euler'}
        body['divSchemes'] = dict({'default': 'Gauss linear', 'div(rhoPhi,U)': flow, '"div\\(phi,alpha.*\\)"': 'Gauss vanLeer'},
                                  **{'div(rhoPhi,%s)' % f: scalar for f in ctx.tfields})
        body['gradSchemes'] = {k: x for k, x in body['gradSchemes'].items() if k != 'grad(p)'}
    elif name == 'system/fvSolution':
        s = body['solvers']
        smooth = {'solver': 'smoothSolver', 'smoother': 'symGaussSeidel', 'tolerance': 1e-8, 'relTol': 0, 'minIter': 1}
        new = {'"alpha.*"': dict({'nCorrectors': 2, 'nSubCycles': 1, 'MULESCorr': True, 'alphaApplyPrevCorr': True, 'MULES': {'nIter': 3, 'globalBounds': True}}, **smooth),
               '"alpha.*Diffusion"': {'solver': 'PCG', 'preconditioner': 'DIC', 'tolerance': 1e-8, 'relTol': 0, 'minIter': 1},
               'p_rgh': {'solver': 'GAMG', 'smoother': 'DICGaussSeidel', 'tolerance': 1e-7, 'relTol': 0.01},
               'p_rghFinal': {'$p_rgh': S.Raw('$p_rgh;'), 'relTol': 0}, '"pcorr.*"': {'$p_rgh': S.Raw('$p_rgh;'), 'tolerance': 1e-3, 'relTol': 0}}
        new.update({k: x for k, x in s.items() if k not in ('p', 'pFinal', 'Phi')})
        body['solvers'] = new
        loop = body['PIMPLE']
        loop.update(momentumPredictor=False, nCorrectors=max(3, int(loop['nCorrectors'])))
        loop.pop('pRefCell', None)
        loop.pop('pRefValue', None)
        body.pop('potentialFlow', None)
        if not ctx.fixes_pressure():
            point = S.vof_reference_point(ctx)
            loop.update({'pRefPoint': S.vec(point)} if point else {'pRefCell': 0}, pRefValue=0.0)
    elif name == 'constant/momentumTransport' and v['buoyant'] and ctx.model_name == 'kEpsilon':
        ras = body['RAS']
        ras['model'] = 'buoyantKEpsilon'
        ras['buoyantKEpsilon' + coeffs()] = {'Cg': 0.85}
    elif name == 'system/controlDict':
        if body.get('adjustTimeStep'):
            new = dict(body)
            body.clear()
            for k, x in new.items():
                body[k] = x
                if k == 'maxCo':
                    body['maxDeltaT'] = float(v['maxDeltaT'])
        lib = S.Raw('libs            ("libfieldFunctionObjects.so");')
        every = {'writeFields': False, 'writeControl': 'timeStep', 'writeInterval': 1, 'log': False}
        funcs = body.setdefault('functions', {})
        funcs['holdUp'] = dict({'type': 'volFieldValue', 'libs': lib, 'cellZone': 'all', 'fields': [ctx.solids], 'operation': 'volAverage'}, **every)


def zones(ctx):
    v = values(ctx)
    return {'belowLevel': dict(S.vof_below(ctx, v['level']), values={ctx.solids: float(v['alpha'])})} if v['fill'] == 'level' else {}


def commands(ctx):
    return [('setFields', 'initialising the solids distribution')] if zones(ctx) else []


def files(ctx, files):
    v = values(ctx)
    files.pop('constant/physicalProperties', None)
    files['constant/phaseProperties'] = S.case_file(ctx, 'constant', 'phaseProperties', phase_properties(ctx))
    files['constant/physicalProperties.' + v['solids']] = S.case_file(ctx, 'constant', 'physicalProperties.' + v['solids'], solids_properties(ctx))
    files['constant/physicalProperties.' + v['liquid']] = S.case_file(
        ctx, 'constant', 'physicalProperties.' + v['liquid'], {'viscosityModel': 'constant', 'nu': float(v['nu']), 'rho': float(v['rhoLiquid'])})
    files['constant/g'] = S.foam_file('uniformDimensionedVectorField', 'constant', 'g', {'dimensions': '[0 1 -2 0 0 0 0]', 'value': S.vec(v['gravity'])})
    if zones(ctx):
        files['system/setFieldsDict'] = S.case_file(ctx, 'system', 'setFieldsDict', {'defaultValues': {ctx.solids: float(v['alphaAbove'])}, 'zones': zones(ctx)})


LEFT = ('0/alpha.*', '0/p_rgh', 'constant/phaseProperties', 'constant/physicalProperties.*', 'constant/g', 'system/setFieldsDict')


def _f(path, label, type_, value, **kw):
    return S._field('px.driftflux.' + path, label, type_, value, **kw)


def options(table, keys=None):
    return [[k, table[k]] for k in (keys or table)]


def sections(ctx, sections):
    v = values(ctx)
    sections[:] = [s for s in sections if s['id'] != 'rotation']        # (a turning frame has not been tried with this solver)
    physics, fluid, initial = S.section(sections, 'physics'), S.section(sections, 'fluid'), S.section(sections, 'initial')
    for f in physics['fields']:
        if f.get('path') == 'physics.turbulence':
            f['options'] = [o for o in f['options'] if o[0] in RAS or o[0] == f['value']]
            f.pop('help', None)
    physics['fields'].append(_f('gravity', 'Gravity', 'vector', v['gravity'], unit='m/s2', help='0 0 -9.81 when z points up.'))
    if ctx.model_name == 'kEpsilon':
        physics['fields'].append(_f('buoyant', 'Buoyancy damping of turbulence (stratification)', 'bool', v['buoyant'],
                                    help='Stable density stratification damps the turbulence (OpenFOAM\'s buoyantKEpsilon). Recommended for settling tanks.'))
    physics['fields'].append(S._field(None, 'Preset case', 'info', '', heading=True))
    for k, (label, text, _) in PRESETS.items():
        physics['fields'].append(S._field(None, label, 'info', text, action='px:driftflux:preset_' + k, actionLabel='Use'))
    fluid.update(title='Liquid and solids', plain=True, fields=[
        _f('liquid', 'Liquid name', 'text', v['liquid'], help='Letters and digits only.'),
        _f('rhoLiquid', 'Liquid density', 'number', v['rhoLiquid'], unit='kg/m3', min=0),
        _f('nu', 'Liquid kinematic viscosity', 'number', v['nu'], unit='m2/s', min=0, help='Dynamic viscosity divided by density: water at 20 C 1.004e-6.'),
        _f('solids', 'Solids name', 'text', v['solids']),
        _f('rhoSolids', 'Solids density', 'number', v['rhoSolids'], unit='kg/m3', min=0, help='True density of the solids, excluding interstitial water. Sand 2650; sludge flocs are only slightly denser than water.'),
        _f('alphaMax', 'Maximum packing fraction', 'number', v['alphaMax'], min=0, max=1, help='Upper limit of the solids volume fraction: 0.6 to 0.64 for granular solids; 1 where it is not relevant.')])
    law = [_f('law', 'Hindered settling model', 'choice', v['law'], options=options(SETTLING),
              help='Settling velocity as a function of the solids volume fraction. The first two are for sludge, the last for granular solids and gels.'),
           _f('given', 'Single-particle settling velocity', 'choice', v['given'], options=[['speed', 'User-defined'], ['size', 'From particle diameter']])]
    if v['given'] == 'size':
        law += [_f('d', 'Particle diameter', 'number', v['d'], unit='m', min=0),
                S._field(None, 'Resulting settling velocity', 'info', '%.4g m/s (sphere: Stokes, with Schiller-Naumann drag)' % single_speed(v))]
    else:
        law.append(_f('speed', 'Settling velocity', 'number', v['speed'], unit='m/s', min=0))
    if v['law'] == 'simple':
        law.append(_f('a', 'Hindered settling exponent (a)', 'number', v['a'], min=0, help='The velocity is multiplied by 10^(-a x volume fraction).'))
    elif v['law'] == 'general':
        law += [_f('a', 'Hindered settling exponent (a)', 'number', v['a'], min=0, help='Velocity = single-particle velocity x (exp(-a s) - exp(-a1 s)), where s is the volume fraction minus the non-settling fraction.'),
                _f('a1', 'Low-concentration exponent (a1)', 'number', v['a1'], min=0, help='Must exceed a: the velocity tends to zero at low volume fraction.'),
                _f('residualAlpha', 'Non-settling volume fraction', 'number', v['residualAlpha'], min=0)]
    else:
        law += [_f('a1Power', 'Exponent', 'number', v['a1Power'], min=0, help='Velocity = single-particle velocity x (1 - volume fraction / maximum packing) raised to this exponent. 4.65 for small spherical particles (Richardson-Zaki).'),
                _f('a0', 'Residual settling fraction', 'number', v['a0'], help='Fraction of the single-particle velocity retained at any volume fraction. Normally 0.')]
    law.append(_f('packing', 'Solids pressure model (compression settling)', 'choice', v['packing'], options=options(PACKING),
                  help='Above the gel point the solids form a load-bearing network: the sediment layer stops settling and slowly consolidates.'))
    if v['packing'] != 'none':
        law += [_f('alphaGel', 'Gel point (volume fraction)', 'number', v['alphaGel'], min=0, max=1), _f('sigma0', 'Solids pressure coefficient', 'number', v['sigma0'], unit='m2/s2', min=0, help='Stress divided by the solids density. Granular solids: 0.3 at a gel point of 0.55; sludge: 0.0008 to 0.002 at 0.005 to 0.1.')]
        law.append(_f('beta', 'Width', 'number', v['beta'], min=0) if v['packing'] == 'DeClercq' else _f('packingN', 'Exponent', 'number', v['packingN'], min=0))
    vis = [_f('viscosity', 'Mixture viscosity model', 'choice', v['viscosity'], options=options(VISCOSITY))]
    m = v['viscosity']
    if m in ('plastic', 'BinghamPlastic'):
        vis += [_f('coeff', 'Viscosity coefficient', 'number', v['coeff'], unit='Pa s', min=0, help='Added to the liquid viscosity: coefficient x (10^(exponent x volume fraction) - 1).'),
                _f('exponent', 'Viscosity exponent', 'number', v['exponent'], min=0)]
    if m == 'BinghamPlastic':
        vis += [_f('yieldCoeff', 'Yield stress coefficient', 'number', v['yieldCoeff'], unit='Pa', min=0), _f('yieldExponent', 'Yield stress exponent', 'number', v['yieldExponent'], min=0),
                _f('yieldOffset', 'Yield stress volume fraction offset', 'number', v['yieldOffset'], min=0)]
    if m == 'Quemada':
        vis.append(_f('q', 'Exponent', 'number', v['q'], min=0))
    if m in ('plastic', 'BinghamPlastic', 'Quemada'):
        vis.append(_f('muMax', 'Maximum viscosity', 'number', v['muMax'], unit='Pa s', min=0))
    S.insert_section(sections, 'fluid', {'id': 'driftSettling', 'title': 'Settling velocity', 'fields': law})
    S.insert_section(sections, 'driftSettling', {'id': 'driftViscosity', 'title': 'Mixture rheology', 'fields': vis})
    S.drop_fields(initial, 'initial.potentialFlow')
    level = v['fill'] == 'level'
    first = [_f('fill', 'Initial solids distribution', 'choice', v['fill'], options=[['uniform', 'Uniformly mixed'], ['level', 'Below a level']]),
             _f('alpha', 'Initial volume fraction of ' + v['solids'] + (' below the level' if level else ''), 'number', v['alpha'], min=0, max=1, help='Volume fraction, 0 to 1.')]
    if level:
        first += [_f('level', 'Level', 'number', v['level'], unit='m', help='Height opposite to gravity: the z coordinate when gravity is 0 0 -9.81.'),
                  _f('alphaAbove', 'Initial volume fraction above the level', 'number', v['alphaAbove'], min=0, max=1)]
    initial['fields'] = first + initial['fields']
    numerics = S.section(sections, 'numerics')
    numerics['fields'].append(_f('maxDeltaT', 'Maximum time step', 'number', v['maxDeltaT'], unit='s', min=0))
    monitors = S.section(sections, 'monitors')
    monitors['fields'].append(S._field(None, 'Volume fraction of ' + v['solids'], 'info', 'the volume average over the vessel is recorded every time step'))


def monitor_fields(ctx, kind, options):
    return options + [[ctx.solids, 'Volume fraction of ' + values(ctx)['solids']]]


def charts(ctx):
    return [{'id': 'holdUp', 'name': 'Volume fraction of %s in the vessel' % values(ctx)['solids'], 'quantity': 'share', 'what': 'volume average', 'unit': '-', 'function': 'holdUp',
             'file': 'volFieldValue.dat', 'series': [values(ctx)['solids']]}]


def results(ctx):
    n = values(ctx)['solids']
    return {ctx.solids: ('Volume fraction of ' + n, '-'), 'p_rgh': ('Pressure minus hydrostatic head of the mixture (p_rgh)', 'Pa'),
            'rho': ('Density of the mixture', 'kg/m3'), 'mu': ('Viscosity of the mixture', 'Pa s'), 'Udm': ('Drift velocity of the %s' % n, 'm/s')}


def snapshot(ctx):
    return VESSEL.upright_cut(ctx)


def crowded_speed(v, share):
    """The settling speed at a share of solids, as a part of that of a grain by itself."""
    if v['law'] == 'simple':
        return 10 ** (-float(v['a']) * share)
    if v['law'] == 'general':
        s = max(share - float(v['residualAlpha']), 0.0)
        return math.exp(-float(v['a']) * s) - math.exp(-float(v['a1']) * s)
    return float(v['a0']) + max(1 - share / max(float(v['alphaMax']), 1e-9), 0.0) ** float(v['a1Power'])


def problems(ctx, roles, add):
    v = values(ctx)
    if v['packing'] == 'none' and crowded_speed(v, 0.9) > 1e-4:
        add('risk', 'px.driftflux.packing', 'nothing prevents the settled solids from reaching a volume fraction of 100 %, at which the run fails: select a solids pressure model (section Settling velocity)'
                                            '')
    if min(float(v['rhoSolids']), float(v['rhoLiquid']), float(v['nu'])) <= 0:
        add('error', 'px.driftflux.rhoSolids', 'densities and viscosity must be above zero')
    if float(v['rhoSolids']) < float(v['rhoLiquid']):
        add('warning', 'px.driftflux.rhoSolids', 'the solids are lighter than the liquid, but the settling models still move them down: use "Eulerian multiphase" for buoyant particles')
    if S.mag(v['gravity']) == 0:
        add('warning', 'px.driftflux.gravity', 'gravity is zero: there is no settling')
    if v['law'] == 'general' and float(v['a1']) <= float(v['a']):
        add('warning', 'px.driftflux.a1', 'with a1 below a the solids would rise: a1 must exceed a')
    for key in ('alpha', 'alphaAbove') if v['fill'] == 'level' else ('alpha',):
        if float(v[key]) > float(v['alphaMax']):
            add('error', 'px.driftflux.' + key, 'the solids volume fraction exceeds the maximum packing fraction of %g' % float(v['alphaMax']))
    if v['law'] == 'MichaelsBolger' and float(v['alphaMax']) >= 1:
        add('warning', 'px.driftflux.alphaMax', 'this settling model uses the maximum packing fraction: specify it (0.6 to 0.64 for granular solids)')
    if single_speed(v) > 0.05:
        add('warning', 'px.driftflux.speed', 'the solids settle fast (single-particle velocity %.2g m/s): the drift-flux model is valid for small slip velocities; use "Eulerian multiphase"' % single_speed(v))
    if v['fill'] == 'level':
        VESSEL.level_warning(ctx, float(v['level']), 'px.driftflux.level', add)
    if ctx.turbulent and ctx.model_name not in RAS:
        add('error', 'physics.turbulence', 'the drift-flux model supports laminar flow, k-epsilon and k-omega SST only')
    for q in ctx.patches:
        if roles[q['name']] in ('velocityInlet', 'massFlowInlet') and float(S.bvalues(ctx, q)['solids']) > float(v['alphaMax']):
            add('error', 'boundaries.%s.solids' % q['name'], '%s: the solids volume fraction exceeds the maximum packing fraction' % q['name'])
    if any(r in ('velocityInlet', 'massFlowInlet') for r in roles.values()) and not ctx.fixes_pressure():
        add('error', 'boundaries', 'there is an inlet but no outlet: set one boundary to pressure outlet')
