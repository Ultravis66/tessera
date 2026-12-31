# SPDX-License-Identifier: GPL-3.0-or-later
"""Two fluids with a free surface that can be compressed and carry heat (OpenFOAM's compressibleVoF, 13 and 14): gas
pockets, bubbles that ring, water hammer, shocks on a bubble or a drop, cavitation at high pressure, melting.

Everything the VOF flow of setup.py has is there too (its files are made by the same functions, ctx.vof is set); here come
the law of each fluid, the energy, p and T, and the schemes of the compressible solver.
"""
import setup as S

from . import _fluids as fl
from . import vof_surface as vs

FLOW = ('compressible_vof', 'Compressible two-phase flow with a free surface (VOF, with heat transfer)',
        'two-phase VOF with compressible fluids and heat transfer: compressed gas pockets, oscillating bubbles, acoustic waves and shocks in liquid and gas, wall heat transfer (OpenFOAM\'s compressibleVoF); transient only.'
        '')
LIKE = 'compressible'
ABSOLUTE = True
TIMES = ('transient',)
FREE_SURFACE = True


def defaults(model):
    return {'f1': fl.law_defaults('water'), 'f2': fl.law_defaults('air'), 'sound': 0.0,
            'melting': False, 'Tmelt': 273.15, 'Tsolid': 273.0, 'L': 334000.0}


def fluid(ctx, i):
    return ctx.px('compressible_vof')['f%d' % i]


def context(ctx):
    ph, ini = ctx.ph, ctx.m['initial']
    p, T = max(float(ini['p']), 1.0), max(float(ini.get('T', fl.T0)), 1.0)
    ctx.vof, ctx.liquid = True, False
    ctx.solver, ctx.energy = 'compressibleVoF', 'e'
    ctx.phase1, ctx.phase2 = str(ph.get('phase1', 'water')), str(ph.get('phase2', 'air'))
    ctx.alpha = 'alpha.' + ctx.phase1
    a, b = fluid(ctx, 1), fluid(ctx, 2)
    # (the densities at the start: for the force coefficients, the levels and the advice)
    ctx.rho1, ctx.mu1, ctx.rho2, ctx.mu2 = fl.law_rho(a, p, T), fl.law_mu(a), fl.law_rho(b, p, T), fl.law_mu(b)
    ctx.rho, ctx.mu = ctx.rho1, ctx.mu1
    ctx.nu = ctx.mu / ctx.rho if ctx.rho > 0 else 1e-6
    ctx.fields = ['U', 'p', 'p_rgh', 'T', ctx.alpha] + list(ctx.tfields) + (['nut'] if ctx.turbulent else [])
    ctx.dims['p'] = '[1 -1 -2 0 0 0 0]'
    ctx.flux = 'rhoPhi'
    ctx.driven = True
    ctx.laws, ctx.sound = [a, b], float(ctx.px('compressible_vof')['sound'])


def switch(case, model, on):
    if not on:
        return
    model['physics']['transonic'] = False
    model['initial']['potentialFlow'] = False


def changed(case, model, path, value):
    parts = path.split('.')
    if parts[:2] == ['px', 'compressible_vof'] and len(parts) == 4 and parts[2] in ('f1', 'f2'):
        kept = model['px']['compressible_vof']
        v = S.merge(defaults(model)[parts[2]], kept.get(parts[2]) or {})
        fl.law_changed(v, parts[3], value)
        kept[parts[2]] = v


def start(ctx, init):
    init['p'] = init['p_rgh'] = float(ctx.m['initial']['p'])
    init['T'] = float(ctx.m['initial']['T'])


# -------------------------------------------------------------- boundaries --
def boundary_fields(ctx, role, fields):
    if role in ('pressureOutlet', 'atmosphere', 'totalPressureInlet', 'massFlowInlet', 'channelInlet', 'channelOutlet', 'waveInlet') \
            and not any(f['key'] in ('T', 'T0') for f in fields):
        fields = fields + [S.F('T', 'Temperature' if role in ('totalPressureInlet', 'massFlowInlet', 'channelInlet', 'waveInlet') else 'Backflow temperature',
                               'number', 288.15, 'K', min=0)]
    if role == 'pressureOutlet':
        fields = fields + [S.F('waves', 'Acoustic outlet treatment', 'choice', 'fixed', options=[['fixed', 'Reflecting (fixed pressure)'], ['through', 'Non-reflecting']],
                               help='A fixed pressure reflects all pressure waves. Non-reflecting: outgoing waves pass and the pressure relaxes to the specified value over the length below; for bubbles and shocks in an open domain.'
                                    ''),
                           S.F('soundFluid', 'Fluid at the outlet', 'choice', vs.fluid_options(ctx)[-1][0], options=vs.fluid_options(ctx), help='The fluid present at this outlet; its speed of sound is used.'
                               '', when=lambda b: b.get('waves') == 'through'),
                           S.F('waveLength', 'Relaxation length (lInf)', 'number', 1.0, 'm', 'A few times the size of the domain.', when=lambda b: b.get('waves') == 'through', min=1e-12)]
    return fields


def field_bc(ctx, field, patch, b, init):
    role = b['role']
    if field == 'p':
        return {'type': 'calculated', 'value': S.uniform(init['p'])}
    if field == 'T':
        if role == 'wall':
            return S.field_bc(ctx, 'T', patch, init)
        T = S.uniform(float(b.get('T', init['T'])))
        if role in ('velocityInlet', 'massFlowInlet'):
            return {'type': 'fixedValue', 'value': T}
        return {'type': 'inletOutlet', 'inletValue': T, 'value': T}
    if field == 'p_rgh' and role == 'pressureOutlet' and b.get('waves') == 'through':
        which = vs.known(ctx, b.get('soundFluid'))
        i = [k for k, _ in vs.fluid_options(ctx)].index(which)
        if fl.law_c(ctx.laws[i]):                    # (sound has no speed in a fluid of constant density: held then)
            # (the condition takes sqrt(gamma/psi) for the speed of sound; psi of a liquid is 1/c^2 already)
            gas = ctx.laws[i]['law'] == 'gas'
            gamma = fl.law_c(ctx.laws[i], 300.0) ** 2 * float(ctx.laws[i]['W']) / (fl.R * 300.0) if gas else 1.0
            return {'type': 'waveTransmissive', 'gamma': S.num(round(gamma, 5)), 'phi': 'phi', 'rho': 'rho', 'psi': 'psi.' + dict(vs.fluid_options_names(ctx))[which],
                    'fieldInf': S.num(ctx.p_file(b['p'])), 'lInf': S.num(float(b['waveLength'])), 'value': S.uniform(ctx.p_file(b['p']))}
    return None


# ------------------------------------------------------------------- files --
def change(ctx, name, body):
    if name == 'system/fvSchemes':
        div = body['divSchemes']
        accurate = ctx.m['numerics']['accuracy'] == 'accurate'
        scalar = 'Gauss limitedLinear 1' if accurate else 'Gauss upwind'
        vl = 'Gauss vanLeer' if ctx.m['numerics']['accuracy'] != 'robust' else 'Gauss upwind'
        if div.get('div(rhoPhi,U)', '').startswith('Gauss linearUpwind'):
            div['div(rhoPhi,U)'] = 'Gauss vanLeerV'      # (second-order upwind overshoots at a shock)
        div.update({'div(alphaRhoPhi,e)': vl, 'div(alphaRhoPhi,T)': vl, 'div(rhoPhi,K)': vl, 'div(phi,p)': vl, 'div(phid1,p_rgh)': vl, 'div(phid2,p_rgh)': vl,
                    'div(phid,p_rgh)': vl})
        for f in ctx.tfields:
            div['div(rhoPhi,%s)' % f] = scalar
    elif name == 'system/fvSolution':
        s = body['solvers']
        old = [k for k in s if '|' in k or k == '"(U)"' or k == '"(U)Final"']
        for k in old:
            s.pop(k)
        others = ['U', 'T', 'e'] + list(ctx.tfields)
        s['".*(rho|rhoFinal)"'] = {'solver': 'diagonal'}
        base = {'solver': 'PBiCGStab', 'preconditioner': 'DILU', 'tolerance': 1e-9, 'relTol': 0.1}
        s['"(%s)"' % '|'.join(others)] = dict(base)
        s['"(%s)Final"' % '|'.join(others)] = dict(base, relTol=0)
        for k in ('pRefPoint', 'pRefCell', 'pRefValue'):
            body['PIMPLE'].pop(k, None)              # (a closed box holds its mass: the pressure follows from it)
    elif name == 'system/fvConstraints':
        for k in [k for k in body if k != 'pressureFloor' and k.startswith('limit')]:
            body.pop(k)                              # (setup.py's limits on p and T are for one gas)
    elif name == 'system/setFieldsDict':
        # one start region of its own pressure or temperature: the others start from the values of the form
        if any(r['more'] for _, r in vs.region_rows(ctx)):
            ini = ctx.m['initial']
            p = S.num(float(ini['p']))
            body['defaultValues'].update({'p': p, 'p_rgh': p, 'T': S.num(float(ini['T']))})
    elif name == 'system/controlDict':
        step = sound_step(ctx)
        if step and ctx.m['run']['adjustTimeStep']:
            body['maxDeltaT'] = min(step, body.get('maxDeltaT', step))


def sound_step(ctx):
    """The time step in which sound crosses the number of cells asked for, or None (0: not asked for)."""
    c = [x for x in (fl.law_c(v, ctx.m['initial'].get('T', fl.T0)) for v in ctx.laws) if x]
    h = fl.cell_size(ctx) if ctx.sound > 0 else None
    return float('%.3g' % (ctx.sound * h / max(c))) if c and h else None


def files(ctx, files):
    for i, name in ((1, ctx.phase1), (2, ctx.phase2)):
        files['constant/physicalProperties.' + name] = fl.law_file(ctx, name, fluid(ctx, i))


def commands(ctx):
    return [('setFields', 'initialising the phase distribution')]


def fv_constraints(ctx):
    # (the pressure cannot fall below 0; a cell that tries to stops the run: OpenFOAM's throttle example holds it too)
    return {'pressureFloor': {'type': 'bound', 'field': 'p', 'min': 100}}


def fv_models(ctx):
    v = ctx.px('compressible_vof')
    if not v['melting']:
        return {}
    a, b = sorted((float(v['Tsolid']), float(v['Tmelt'])))
    return {'melting': {'type': 'VoFSolidificationMelting', 'cellZone': 'all', 'alphaSolidT': S.Raw('alphaSolidT     table ((%s 1) (%s 0));' % (S.num(a), S.num(max(b, a + 0.01)))),
                        'L': float(v['L'])}}


# -------------------------------------------------------------------- form --
def sections(ctx, sections):
    f, v = S._field, ctx.px('compressible_vof')
    physics, fluids, initial = S.section(sections, 'physics'), S.section(sections, 'fluid'), S.section(sections, 'initial')
    S.drop_fields(physics, 'physics.densityLaw', 'physics.transonic')
    kept = {x.get('path'): x for x in fluids['fields']}
    out = []
    for i in (1, 2):
        out.append(kept['physics.phase%d' % i])
        out += fl.law_fields('px.compressible_vof.f%d.' % i, v['f%d' % i], 'Fluid %d' % i, ctx)
    tail = fluids['fields'][next(n for n, x in enumerate(fluids['fields']) if x.get('path') not in kept or str(x.get('path', '')).startswith(('physics.sigma', 'px.surface'))):]
    tail = [x for x in tail if x['label'] != 'Derived' and not str(x.get('path', '')).startswith(('physics.phase', 'physics.rho', 'physics.mu'))]
    c = [fl.law_c(v['f%d' % i], ctx.m['initial'].get('T', fl.T0)) for i in (1, 2)]
    out += tail + [f(None, 'Initial state', 'info', 'densities %.5g and %.5g kg/m3; speed of sound %s' % (
        ctx.rho1, ctx.rho2, ' and '.join('%.4g m/s' % x if x else 'infinite (incompressible)' for x in c)))]
    fluids['fields'] = out
    physics['fields'] += [f('px.compressible_vof.melting', 'Solidification and melting', 'bool', bool(v['melting']),
                            help='Below the melting range the liquid is immobilised and releases its latent heat (OpenFOAM\'s VoFSolidificationMelting).')]
    if v['melting']:
        physics['fields'] += [f('px.compressible_vof.Tsolid', 'Solidus temperature', 'number', v['Tsolid'], unit='K', min=0),
                              f('px.compressible_vof.Tmelt', 'Liquidus temperature', 'number', v['Tmelt'], unit='K', min=0, help='For a pure substance a few tenths of a kelvin above the solidus; for an alloy its melting range.'),
                              f('px.compressible_vof.L', 'Latent heat of fusion', 'number', v['L'], unit='J/kg', min=0, help='Water 334000, steel 270000, tin 59000.')]
    for x in initial['fields']:
        if x.get('path') == 'initial.p':
            x['help'] = 'Absolute pressure: 1 atm is 101325 Pa. Applied to the whole domain initially, except where an initial region specifies its own value.'
    sound_fields(ctx, sections, 'px.compressible_vof.sound')


def sound_fields(ctx, sections, path):
    if not ctx.m['run']['adjustTimeStep']:
        return
    f, run = S._field, S.section(sections, 'run')
    i = next((i for i, x in enumerate(run['fields']) if x.get('path') == 'run.maxAlphaCo'), len(run['fields']) - 1)
    more = [f(path, 'Maximum acoustic Courant number', 'number', ctx.sound, unit='cells', min=0, max=100,
              help='0: the time step is limited by the flow only and acoustic waves are damped (heat transfer, sloshing, slow gas pockets). To resolve acoustic waves, shocks or bubble oscillation: the number of cells sound may cross per time step, 0.5 to 2. An oscillating bubble also needs at least 20 cells over its radius: with 10 the frequency was 5 to 6 % too low.'
                   '')]
    step = sound_step(ctx)
    if step:
        more.append(f(None, 'Resulting time step', 'info', 'up to %.3g s' % step))
    run['fields'][i + 1:i + 1] = more


def problems(ctx, roles, add):
    v = ctx.px('compressible_vof')
    for i in (1, 2):
        fl.law_problems(v['f%d' % i], 'px.compressible_vof.f%d.' % i, 'fluid %d' % i, add)
    if float(ctx.m['initial']['p']) < 1000:
        add('warning', 'initial.p', 'the initial pressure is %.4g Pa: pressures are absolute here, 1 atm is 101325' % float(ctx.m['initial']['p']))
    if v['melting'] and float(v['Tmelt']) <= float(v['Tsolid']):
        add('warning', 'px.compressible_vof.Tmelt', 'the liquidus temperature must be above the solidus temperature')
    if all(fluid(ctx, i)['law'] in ('constant', 'library') for i in (1, 2)):
        add('warning', 'px.compressible_vof.f1.law', 'neither fluid is compressible: the pressure in a closed domain is then undetermined; use the incompressible two-phase flow for that')
    if ctx.turbulent and ctx.model_name not in ('kOmegaSST', 'kEpsilon', 'kOmega', 'realizableKE', 'RNGkEpsilon'):
        add('warning', 'physics.turbulence', 'this turbulence model has not been tested with compressible two-phase flow; k-omega SST has')


def results(ctx):
    out = {'T': ('Temperature', 'K'), 'rho': ('Density', 'kg/m3'), 'vDot': ('Volumetric expansion rate', '1/s')}
    for _, name in vs.fluid_options_names(ctx):
        out['T.' + name], out['vDot.' + name] = ('Temperature of ' + name, 'K'), ('Volumetric expansion rate of ' + name, '1/s')
    return out
