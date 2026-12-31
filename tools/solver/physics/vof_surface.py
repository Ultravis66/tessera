# SPDX-License-Identifier: GPL-3.0-or-later
"""The options of every flow with a free surface: how the surface is kept sharp, sub-cycles, the surface tension by
temperature, dynamic contact angles, more start regions (also from a surface file, also moving), channel inlets and
outlets, gauges of the surface height, damping of the turbulence at the surface.

No switch: it belongs to the VOF flow of setup.py and to compressible_vof.py and multiphase_vof.py. With every value as it
is by default it writes nothing: the files of a plain two-fluid case stay as they were.
"""
import numpy as np

import automatic
import setup as S

from . import _fluids as fl

ADDITION = ('surface', 'Free surface', 'free surface options')
ALWAYS = True                       # part of the flow, not a switch (the registry)

ROLES = {
    'channelInlet': {'label': 'Open channel inlet (flow rate)', 'colour': '#0ea5e9'},
    'channelOutlet': {'label': 'Open channel outlet', 'colour': '#f97316'},
}

SCHEMES = {
    'compression': ('Interface compression, van Leer (recommended)', 'Gauss interfaceCompression vanLeer %s'),
    'vanAlbada': ('Interface compression, van Albada (smoother)', 'Gauss interfaceCompression vanAlbada %s'),
    'PLIC': ('PLIC (piecewise-linear interface reconstruction)', 'Gauss PLIC interfaceCompression vanLeer %s'),
    'PLICU': ('PLICU (PLIC, velocity-weighted)', 'Gauss PLICU interfaceCompression vanLeer %s'),
    'MPLIC': ('MPLIC (multi-plane PLIC, sharpest)', 'Gauss MPLIC'),
    'MPLICU': ('MPLICU (MPLIC, velocity-weighted)', 'Gauss MPLICU'),
    'none': ('No interface compression, van Leer (cavitation, mist)', 'Gauss noInterfaceCompression vanLeer'),
}
SCHEME_HELP = ('Limits numerical diffusion of the interface. Interface compression is robust and fast on any mesh, with an interface thickness of 2 to 3 cells. PLIC and MPLIC reconstruct the interface within each cell and keep it about one cell thick; recommended for waves, drops and thin films. They cost about 25 % more time and require an interface Courant number below 0.5. No compression: for bubbly or cavitating flow, where the fluids are mixed within the cells.'
               '')


def defaults(model):
    return {'scheme': 'compression', 'compression': 1.0, 'subCycles': 1, 'correctors': 2,
            'sigmaLaw': 'constant', 'sigmaT0': 293.15, 'sigmaSlope': -1.5e-4, 'sigmaTable': '293 0.0728, 323 0.0679, 373 0.0589',
            'sigmaLiquid': 'H2O', 'damping': False, 'dampingLength': 1e-4, 'regions': {}, 'gauges': {}}


def free_surface(ctx):
    return ctx.vof or bool(getattr(ctx.physics, 'FREE_SURFACE', False))


def fits(ctx):
    return free_surface(ctx)


def multi(ctx):
    return getattr(ctx, 'fluids', None) is not None      # (multiphase_vof: each fluid has a fraction of its own)


def fluid_options(ctx):
    """[[key, label]] of the fluids: phase1 and phase2, or the rows of the list of fluids."""
    if multi(ctx):
        return [[k, v['name']] for k, v in ctx.fluids]
    return [['phase1', 'Fluid 1 (%s)' % ctx.phase1], ['phase2', 'Fluid 2 (%s)' % ctx.phase2]]


def known(ctx, which):
    """A fluid of this case for a choice that may have been made for another flow or a fluid since removed."""
    keys = [o[0] for o in fluid_options(ctx)]
    return which if which in keys else keys[-1] if which == 'phase2' else keys[0]


def fractions(ctx, which):
    """The value of each phase fraction the solver reads where the fluid <which> is alone: {field: 0 or 1}."""
    if multi(ctx):
        return {'alpha.' + v['name']: int(k == which) for k, v in ctx.fluids}
    return {ctx.alpha: 0 if which == 'phase2' else 1}


def density(ctx, which):
    if multi(ctx):
        return dict(ctx.fluid_rho).get(which, ctx.rho1)
    return ctx.rho2 if which == 'phase2' else ctx.rho1


def lighter(ctx):
    """The lightest fluid: what flows in from the open air."""
    return min((o[0] for o in fluid_options(ctx)), key=lambda k: density(ctx, k))


def heavier(ctx):
    return max((o[0] for o in fluid_options(ctx)), key=lambda k: density(ctx, k))


def context(ctx):
    ctx.pressure_roles = tuple(ctx.pressure_roles) + ('atmosphere',)
    ctx.open_roles = tuple(ctx.open_roles) + ('channelInlet', 'channelOutlet')


def roles(ctx):
    return ['totalPressureInlet', 'massFlowInlet', 'channelInlet', 'channelOutlet']


def fixes_pressure(ctx):
    """Does one of these boundaries set the pressure level? (vof_fixes_pressure asks)"""
    for q in ctx.patches:
        r = ctx.role(q)
        if r == 'totalPressureInlet' or (r == 'channelOutlet' and S.bvalues(ctx, q)['outlet'] == 'level'):
            return True
    return None


# ------------------------------------------------------------- boundaries --
def _turbulence(ctx):
    return [f for f in S.one_fluid_boundary_fields(ctx, 'massFlowInlet') if f['key'] in ('intensity', 'lengthScale')]


def boundary_fields(ctx, role, fields):
    F = S.F
    unit = 'Pa abs' if ctx.absolute else 'Pa gauge'
    level = 101325.0 if ctx.absolute else 0.0
    options = fluid_options(ctx)
    for f in fields:
        if f['key'] in ('p', 'p0') and f.get('unit') in ('Pa gauge', 'Pa abs'):
            f['unit'], f['default'] = unit, level
    if role == 'wall' and not multi(ctx):
        i = next((i for i, f in enumerate(fields) if f['key'] == 'wetting'), None)
        if i is not None:
            wet = fields[i]
            wet['options'] = wet['options'] + [['dynamic', 'Dynamic (depends on contact line velocity)']] + (
                [['temperature', 'Temperature-dependent (table)']] if ctx.compressible else [])
            slip, angle = (lambda b: b.get('motion') != 'slip'), fields[i + 1]
            angle['when'] = lambda b: b.get('motion') != 'slip' and b.get('wetting') in ('angle', 'dynamic')
            moving = lambda b: slip(b) and b.get('wetting') == 'dynamic'                     # noqa: E731
            fields[i + 2:i + 2] = [
                F('angleAdvancing', 'Advancing contact angle', 'number', 110.0, 'deg', 'Maximum angle, reached at high advancing contact line velocity. Water on glass about 60, on plastic 100 to 110.'
                  '', when=moving, min=0),
                F('angleReceding', 'Receding contact angle', 'number', 50.0, 'deg', 'Minimum angle, reached at high receding contact line velocity.', when=moving, min=0),
                F('angleSpeed', 'Contact line velocity scale', 'number', 0.1, 'm/s', 'Velocity scale of the tanh transition from the static angle to the advancing or receding angle; 0.01 to 0.1 m/s is typical for water.'
                  '', when=moving, min=1e-12),
                F('angleTable', 'Contact angle vs temperature', 'text', '293 90, 373 70', None, 'Pairs of temperature (K) and angle (degrees), separated by commas.',
                  when=lambda b: slip(b) and b.get('wetting') == 'temperature'),
            ]
    elif role == 'pressureOutlet':
        fields[0]['label'] = 'Pressure'                 # (where it holds is the next choice)
        fields[1:1] = [
            F('at', 'Pressure specified', 'choice', 'level', options=[['level', 'At the reference height (hydrostatic profile)'], ['face', 'On the face (uniform)']],
              help='At the reference height: the hydrostatic pressure is added below it (a tank or channel side). On the face: uniform static pressure over the whole outlet (a nozzle or orifice into a chamber).'
                   '')]
        fields.append(F('backFluid', 'Backflow composition', 'choice', 'same', options=[['same', 'Last fluid at the outlet']] + options,
                        help='The fluid outside the outlet, e.g. water for a tube that draws water from a bath.', when=lambda b: b.get('backflow') == 'allow'))
    elif role == 'totalPressureInlet':
        fields = [f for f in S.one_fluid_boundary_fields(ctx, role) if f['key'] != 'T0']
        fields[0]['unit'], fields[0]['default'] = unit, level
        fields[1:1] = [F('fluid', 'Inflow fluid', 'choice', options[0][0], options=options)]
    elif role == 'massFlowInlet':
        fields = [f for f in S.one_fluid_boundary_fields(ctx, role) if f['key'] != 'T']
        fields[1:1] = [F('fluid', 'Inflow fluid', 'choice', options[0][0], options=options)]
    elif role == 'channelInlet':
        fields = [
            F('flow', 'Liquid volume flow rate', 'number', 0.1, 'm3/s', 'Total through the inlet; it enters only through the submerged part of the face.', min=0),
            F('levelGiven', 'Water level at the inlet', 'choice', 'free', options=[['free', 'Free (adjusts to the flow rate)'], ['given', 'Specified']],
              help='Free: for a flume or weir, where the upstream level is a result. Specified: for a river or a towing tank of known depth; the velocity follows from flow rate and depth.'
                   ''),
            F('level', 'Water level', 'number', 0.0, 'm', 'Height opposite to gravity, as for the fill level.', when=lambda b: b.get('levelGiven') == 'given'),
        ] + _turbulence(ctx)
    elif role == 'channelOutlet':
        fields = [
            F('outlet', 'Outlet specification', 'choice', 'fall', options=[['fall', 'Free outfall (or supercritical flow)'], ['level', 'Fixed downstream water level'],
                                                                      ['mean', 'Specified mean velocity']],
              help='Free outfall: no downstream control. Fixed level: hydrostatic pressure of a downstream water body with this level. Mean velocity: the outflow balances the inflow so that the level is maintained; for a towing tank or a wave channel with a current.'
                   ''),
            F('level', 'Downstream water level', 'number', 0.0, 'm', 'Height opposite to gravity, as for the fill level.', when=lambda b: b.get('outlet') == 'level'),
            F('p0', 'Air pressure above the water', 'number', level, unit, when=lambda b: b.get('outlet') == 'level'),
            F('speed', 'Mean water velocity', 'number', 1.0, 'm/s', 'Averaged over the submerged part of the outlet; positive outwards.',
              when=lambda b: b.get('outlet') == 'mean', min=0),
        ]
    return fields


def is_fraction(ctx, field):
    return field.startswith('alpha.')


def _held(which, ctx, field):
    return S.uniform(float(fractions(ctx, known(ctx, which))[field]))


def field_bc(ctx, field, patch, b, init):
    role = b['role']
    frac = is_fraction(ctx, field)
    if role == 'wall':
        if field == ctx.alpha and not multi(ctx) and b.get('motion') != 'slip':
            if b.get('wetting') == 'dynamic':
                return {'type': 'contactAngle', 'limit': 'gradient', 'contactAngle': {
                    'type': 'dynamic', 'theta0': S.num(float(b['contactAngle'])), 'uTheta': S.num(float(b['angleSpeed'])),
                    'thetaAdv': S.num(float(b['angleAdvancing'])), 'thetaRec': S.num(float(b['angleReceding']))}, 'value': S.uniform(0)}
            if b.get('wetting') == 'temperature' and ctx.compressible:
                return {'type': 'contactAngle', 'limit': 'gradient', 'contactAngle': {
                    'type': 'temperatureDependent', 'theta0': fl.table('theta0', fl.pairs(b['angleTable']))}, 'value': S.uniform(0)}
        return None
    if role == 'pressureOutlet':
        if field == 'p_rgh' and b.get('at') == 'face':
            return {'type': 'prghPressure', 'p': S.uniform(ctx.p_file(b['p'])), 'value': S.uniform(ctx.p_file(b['p']))}
        if frac and b.get('backflow') == 'allow' and b.get('backFluid', 'same') != 'same':
            v = _held(b['backFluid'], ctx, field)
            return {'type': 'inletOutlet', 'inletValue': v, 'value': v}
        return None
    if role in ('totalPressureInlet', 'massFlowInlet'):
        if frac:
            v = _held(b['fluid'], ctx, field)
            if role == 'totalPressureInlet':
                # (where the flow leaves again through it, the fluid of the cell leaves: a fixed value there drew the
                # fraction of the cells in front of it far below 0)
                return {'type': 'inletOutlet', 'inletValue': v, 'value': v}
            return {'type': 'fixedValue', 'value': v}
        if field == 'p_rgh':
            if role == 'massFlowInlet':
                return {'type': 'fixedFluxPressure', 'value': S.uniform(init['p_rgh'])}
            return {'type': 'prghTotalPressure', 'p0': S.uniform(ctx.p_file(b['p0'])), 'value': S.uniform(ctx.p_file(b['p0']))}
        if field == 'U' and role == 'massFlowInlet':
            return {'type': 'flowRateInletVelocity', 'volumetricFlowRate': S.num(float(b['massFlow']) / density(ctx, known(ctx, b['fluid']))), 'value': S.uniform([0, 0, 0])}
        return S.field_bc(ctx, field, patch, init) if field in ('U', 'nut') or field in ctx.tfields else None
    if role == 'channelInlet':
        liquid = 'alpha.' + dict(fluid_options_names(ctx))[heavier(ctx)]
        if field == 'U':
            return {'type': 'variableHeightFlowRateInletVelocity', 'flowRate': S.num(float(b['flow'])), 'alpha': liquid, 'value': S.uniform([0, 0, 0])}
        if field == 'p_rgh':
            return {'type': 'zeroGradient'}
        if frac:
            # (a given level: setFields puts the liquid on the faces below it, as on a velocity inlet)
            if b.get('levelGiven') == 'given' or multi(ctx) or field != liquid:
                return {'type': 'fixedValue', 'value': _held(lighter(ctx), ctx, field)}
            return {'type': 'variableHeightFlowRate', 'lowerBound': 0, 'upperBound': 1, 'value': S.uniform(0)}
        if field in ctx.tfields or field == 'nut':
            return _channel_turbulence(ctx, field, b, init)
        return None
    if role == 'channelOutlet':
        kind = b['outlet']
        if field == 'U':
            if kind == 'mean':
                return {'type': 'outletPhaseMeanVelocity', 'UnMean': S.num(float(b['speed'])), 'alpha': 'alpha.' + dict(fluid_options_names(ctx))[heavier(ctx)],
                        'value': S.uniform([0, 0, 0])}
            if kind == 'level':
                return {'type': 'pressureInletOutletVelocity', 'value': S.uniform([0, 0, 0])}
            return {'type': 'inletOutlet', 'inletValue': S.uniform([0, 0, 0]), 'value': S.uniform([0, 0, 0])}
        if field == 'p_rgh':
            if kind == 'level':
                # (the part under water gets the weight of its fluid by setFields: held_level)
                return {'type': 'fixedValue', 'value': S.uniform(held_level(ctx, b)[1])}
            return {'type': 'fixedFluxPressure', 'value': S.uniform(init['p_rgh'])} if kind == 'mean' else {'type': 'zeroGradient'}
        if frac:
            return {'type': 'zeroGradient'}
        if field in ctx.tfields:
            return {'type': 'inletOutlet', 'inletValue': S.uniform(init[field]), 'value': S.uniform(init[field])}
        if field == 'nut':
            return {'type': 'calculated', 'value': S.uniform(0)}
    return None


def fluid_options_names(ctx):
    return [[k, v['name']] for k, v in ctx.fluids] if multi(ctx) else [['phase1', ctx.phase1], ['phase2', ctx.phase2]]


def _channel_turbulence(ctx, field, b, init):
    """The turbulence a channel inlet brings: intensity and length scale, as another inlet."""
    if field == 'nut':
        return {'type': 'calculated', 'value': S.uniform(0)}
    I, L = float(b.get('intensity', 0.05)), max(float(b.get('lengthScale', 0.01)), 1e-9)
    if field in ('k', 'kt'):
        return {'type': 'turbulentIntensityKineticEnergyInlet', 'intensity': S.num(I), 'value': S.uniform(init[field])}
    if field == 'omega':
        return {'type': 'turbulentMixingLengthFrequencyInlet', 'mixingLength': S.num(L), 'value': S.uniform(init[field])}
    if field == 'epsilon':
        return {'type': 'turbulentMixingLengthDissipationRateInlet', 'mixingLength': S.num(L), 'value': S.uniform(init[field])}
    return {'type': 'inletOutlet', 'inletValue': S.uniform(init[field]), 'value': S.uniform(init[field])}


def held_level(ctx, b):
    """p_rgh on an outlet into water with a level of its own: (below the level, above it). p_rgh is p less the weight of the
    fluid counted from the reference height, so in still water it is one number under the level and another in the air."""
    g, rise = S.mag(ctx.ph.get('gravity', [0, 0, -9.81])), float(b['level']) - S.vof_reference_height(ctx)
    p0 = ctx.p_file(b['p0'])
    return p0 + density(ctx, heavier(ctx)) * g * rise, p0 + density(ctx, lighter(ctx)) * g * rise


# ------------------------------------------------------------ start regions --
def region_rows(ctx):
    return [(k, S.merge(fl.region_new('box', heavier(ctx)), v)) for k, v in S.px.rows(ctx, 'surface', 'regions')]


def region_values(ctx, r):
    """The fields a start region sets: {field: value}."""
    out = {} if r['fluid'] == 'keep' else dict(fractions(ctx, r['fluid']))
    if r['more']:
        out['U'] = S.vec(r['U'])
        if ctx.compressible:
            out.update(p=S.num(float(r['p'])), p_rgh=S.num(float(r['p'])), T=S.num(float(r['T'])))
    return out


def dry_at_start(ctx, name, role, b):
    """Whether a channel's inlet or an outlet with a given mean speed has no face under water at the start (False where the start
    regions make it uncertain)."""
    ini = ctx.m['initial']
    if role == 'channelInlet' and b['levelGiven'] == 'given':
        level = float(b['level'])
    elif role == 'channelOutlet' and b['outlet'] != 'mean' or ini.get('fill', 'level') != 'level' or region_rows(ctx) or int(ini.get('regions') or 0):
        return False
    else:
        level = float(ini.get('fillLevel', 0.0))
    low = S.lowest_face(ctx.case, name, S.vof_up(ctx))
    return low is not None and low >= level


def region_zones(ctx):
    """What stands in system/setFieldsDict behind the zones of setup.py: the start regions of the list, and the faces
    under water of the channel's inlets and outlets."""
    zones = {}
    for k, r in region_rows(ctx):
        values = region_values(ctx, r)
        if values:
            zones['start_' + k] = dict(fl.region_zone(ctx, r), values=values)
    for q in ctx.patches:
        role = ctx.role(q)
        if role not in ('channelInlet', 'channelOutlet'):
            continue
        b = S.bvalues(ctx, q)
        if role == 'channelInlet' and b['levelGiven'] == 'given':
            values = dict(fractions(ctx, heavier(ctx)))
        elif role == 'channelOutlet' and b['outlet'] == 'level':
            values = {'p_rgh': S.num(held_level(ctx, b)[0])}
        else:
            continue
        zones['level_' + q['name']] = dict(S.vof_below(ctx, b['level']), zoneType='face', zone={'type': 'patch', 'patch': q['name']}, values=values)
    return zones


def new_row(ctx, key, kind):
    if key == 'regions':
        r = fl.region_new(kind, heavier(ctx))
        r['p'], r['T'] = float(ctx.m['initial']['p']), float(ctx.m['initial'].get('T', fl.T0))
        return r
    names = {g['name'] for _, g in S.px.rows(ctx, 'surface', 'gauges')}
    return {'name': next(n for n in ('Gauge %d' % i for i in range(1, len(names) + 2)) if n not in names), 'point': [0.0, 0.0, 0.0]}


# -------------------------------------------------------------------- files --
def tensions(ctx):
    """[(surface tension, sum of the two densities)] of the pairs of fluids that have one (automatic.capillary_step)."""
    if multi(ctx):
        rho = dict(ctx.fluid_rho)
        return [(float(s), rho[a] + rho[b]) for (a, b), s in ctx.sigmas.items() if float(s) > 0]
    return [(s, ctx.rho1 + ctx.rho2) for s in [sigma_at(ctx)] if s > 0]


def sigma_at(ctx, T=None):
    """The surface tension (N/m) at a temperature, as the chosen law gives it."""
    v = ctx.px('surface')
    T = float(ctx.m['initial'].get('T', fl.T0)) if T is None else T
    law = v['sigmaLaw'] if ctx.compressible else 'constant'
    if law == 'linear':
        return max(float(ctx.ph.get('sigma', 0.07)) + float(v['sigmaSlope']) * (T - float(v['sigmaT0'])), 0.0)
    if law == 'table':
        t = fl.pairs(v['sigmaTable'])
        return float(np.interp(T, [a for a, _ in t], [b for _, b in t])) if t else 0.0
    if law == 'liquid':
        return fl.tension(v['sigmaLiquid'], T) or 0.0
    return float(ctx.ph.get('sigma', 0.07))


def sigma_entry(ctx):
    v = ctx.px('surface')
    law = v['sigmaLaw'] if ctx.compressible else 'constant'
    if law == 'constant':
        return None
    if law == 'linear':
        T0, s0, a = float(v['sigmaT0']), float(ctx.ph.get('sigma', 0.07)), float(v['sigmaSlope'])
        end = T0 - s0 / a if a < 0 else T0 + 1000.0      # (where the tension is gone)
        rows = [(1.0, s0 + a * (1.0 - T0)), (end, max(s0 + a * (end - T0), 0.0))]
        rows.append((end + 5000.0, rows[-1][1]))
    elif law == 'table':
        rows = fl.pairs(v['sigmaTable'])
    else:
        lo, hi = fl.LIQUIDS[v['sigmaLiquid']][4], fl.LIQUIDS[v['sigmaLiquid']][2]
        rows = [(round(lo + (hi - 0.5 - lo) * i / 24.0, 2), 0.0) for i in range(25)]
        rows = [(t, float('%.5g' % (fl.tension(v['sigmaLiquid'], t) or 0.0))) for t, _ in rows]
    return {'type': 'temperatureDependent', 'sigma': fl.table('sigma', rows)}


def change(ctx, name, body):
    v = ctx.px('surface')
    if name == 'system/fvSchemes' and not multi(ctx):
        if v['scheme'] != 'compression' or float(v['compression']) != 1:
            text = SCHEMES[v['scheme']][1]
            body['divSchemes']['div(phi,alpha)'] = text % S.num(float('%g' % float(v['compression']))) if '%s' in text else text
    elif name == 'system/fvSolution':
        for k, s in body['solvers'].items():
            if k.strip('"').startswith('alpha.') and 'MULES' in s:
                s['nCorrectors'], s['nSubCycles'] = max(1, int(v['correctors'])), max(1, int(v['subCycles']))
    elif name == 'constant/phaseProperties' and not multi(ctx):
        entry = sigma_entry(ctx)
        if entry:
            body['sigma'] = entry
    elif name == 'system/setFieldsDict':
        for k, z in region_zones(ctx).items():
            body['zones'][k] = z
        if any(r['more'] for _, r in region_rows(ctx)):
            body['defaultValues'].setdefault('U', S.vec(ctx.m['initial']['U']))
    elif name == 'system/controlDict':
        limit = automatic.longest_step(ctx)
        if limit:
            body['maxDeltaT'] = limit
        gauges = S.px.rows(ctx, 'surface', 'gauges')
        if gauges:
            body.setdefault('functions', {})['surfaceHeight'] = {
                'type': 'interfaceHeight', 'libs': S.Raw('libs            ("libfieldFunctionObjects.so");'),
                'alpha': 'alpha.' + dict(fluid_options_names(ctx))[heavier(ctx)],
                'liquid': True, 'locations': S.Raw('locations       (%s);' % ' '.join(S.vec(g['point']) for _, g in gauges)),
                'writeControl': 'timeStep', 'writeInterval': 1, 'log': False}


def fv_models(ctx):
    v = ctx.px('surface')
    if v['damping'] and ctx.turbulent and not multi(ctx) and ({'omega', 'epsilon'} & set(ctx.tfields)):
        return {'surfaceDamping': {'type': ('compressible::' if ctx.compressible else '') + 'VoFTurbulenceDamping', 'delta': float(v['dampingLength'])}}
    return {}


# --------------------------------------------------------------------- form --
def sections(ctx, sections):
    f, v = S._field, ctx.px('surface')
    num, fluid, initial = S.section(sections, 'numerics'), S.section(sections, 'fluid'), S.section(sections, 'initial')
    run, mon = S.section(sections, 'run'), S.section(sections, 'monitors')
    if not multi(ctx):
        # (the line that said what is fixed: now it can be chosen)
        num['fields'] = [x for x in num['fields'] if x['label'] != 'Free surface']
        num['fields'].append(f('px.surface.scheme', 'Interface capturing scheme', 'choice', v['scheme'], options=[[k, s[0]] for k, s in SCHEMES.items()], help=SCHEME_HELP))
        if '%s' in SCHEMES[v['scheme']][1]:
            num['fields'].append(f('px.surface.compression', 'Interface compression coefficient', 'number', v['compression'], unit='-', min=0, max=4,
                                   help='Default: 1; 0: none; up to 2 for a sharper interface, at the cost of small interface wrinkles. These reduce the accuracy of surface tension: for drops, bubbles and capillaries 0.25 was closer to the reference solution in three of our cases.'
                                        ''))
    if not multi(ctx):
        num['fields'] += [
            f('px.surface.subCycles', 'Phase-fraction sub-cycles', 'number', v['subCycles'], min=1, max=20, integer=True,
              help='Number of phase-fraction sub-steps per time step. 1 is standard when the time step is limited by the interface Courant number; 2 to 5 allow a larger time step (raise the maximum interface Courant number by the same factor).'
                   ''),
            f('px.surface.correctors', 'Phase-fraction correctors', 'number', v['correctors'], min=1, max=10, integer=True, help='Default: 2; 1 is faster, 3 keeps it bounded at Courant numbers near 1.'),
        ]
    if ctx.turbulent and not multi(ctx) and ({'omega', 'epsilon'} & set(ctx.tfields)):
        phys = S.section(sections, 'physics')
        phys['fields'].append(f('px.surface.damping', 'Turbulence damping at the free surface', 'bool', bool(v['damping']),
                                help='Turbulence models overpredict turbulence at interfaces with a large density ratio; the damping acts like a wall at the interface (Frederix 2018). For stratified flow and wind-driven waves.'
                                     ''))
        if v['damping']:
            phys['fields'].append(f('px.surface.dampingLength', 'Damping length', 'number', v['dampingLength'], unit='m', min=1e-12,
                                    help='Approximately the viscous sublayer thickness at the interface: 0.0001 m in the OpenFOAM tutorials. Smaller values increase the damping. A sensitivity check with two values is recommended.'))
    if ctx.compressible and not multi(ctx):
        i = next((i for i, x in enumerate(fluid['fields']) if x.get('path') == 'physics.sigma'), None)
        if i is not None:
            more = [f('px.surface.sigmaLaw', 'Surface tension model', 'choice', v['sigmaLaw'],
                      options=[['constant', 'Constant'], ['linear', 'Linear in temperature'], ['table', 'Table vs temperature'], ['liquid', 'Liquid library']],
                      help='Surface tension decreases with temperature and drives flow from warm to cold regions of the interface (Marangoni convection).')]
            if v['sigmaLaw'] == 'linear':
                fluid['fields'][i]['label'] = 'Reference surface tension'
                more += [f('px.surface.sigmaT0', 'Reference temperature', 'number', v['sigmaT0'], unit='K', min=0),
                         f('px.surface.sigmaSlope', 'Temperature coefficient of surface tension', 'number', v['sigmaSlope'], unit='N/(m K)', help='Water about -0.00015 N/(m K).')]
            elif v['sigmaLaw'] == 'table':
                more.append(f('px.surface.sigmaTable', 'Surface tension vs temperature', 'text', v['sigmaTable'], help='Pairs of temperature (K) and tension (N/m), separated by commas; constant beyond the end values.'))
            elif v['sigmaLaw'] == 'liquid':
                more.append(f('px.surface.sigmaLiquid', 'Liquid', 'choice', v['sigmaLiquid'], options=fl.liquid_options()))
            if v['sigmaLaw'] in ('table', 'liquid'):
                fluid['fields'].pop(i)
                i -= 1
            if v['sigmaLaw'] != 'constant':
                T = float(ctx.m['initial'].get('T', fl.T0))
                more.append(f(None, 'Initial range', 'info', '%.4g N/m at %.5g K, %.4g N/m at %.5g K' % (sigma_at(ctx, T), T, sigma_at(ctx, T + 50), T + 50)))
            fluid['fields'][i + 1:i + 1] = more
    # start regions
    unit = 'Pa abs' if ctx.absolute else 'Pa gauge'
    at = next((i for i, x in enumerate(initial['fields']) if x.get('path') == 'initial.fromCase'), len(initial['fields']))
    rows = []
    for n, (k, r) in enumerate(region_rows(ctx), 1):
        rows.append(S.px.row_head(f, 'surface', 'regions', k, 'Initial region %d' % n))
        rows += fl.region_fields('px.surface.regions.%s.' % k, r, fluid_options(ctx), ctx.compressible, unit)
    rows.append(S.px.list_fields(f, 'surface', 'regions', 'Add initial region', fl.SHAPES,
                                 help='A region initially filled with one fluid: a drop, a bubble, a water column, a pool, or a volume from a surface file. Regions are applied in list order; later regions overwrite earlier ones.'
                                      ''))
    initial['fields'][at:at] = rows
    # the longest time step (the plain flow of two fluids has it already)
    if not ctx.vof:
        i = next((i for i, x in enumerate(run['fields']) if x.get('path') == 'run.maxAlphaCo'), len(run['fields']) - 1)
        run['fields'][i + 1:i + 1] = S.surface_step_fields(ctx)
    # gauges
    at = next((i for i, x in enumerate(mon['fields']) if x.get('path') == 'monitors.flowRates'), len(mon['fields']))
    rows = []
    for k, g in S.px.rows(ctx, 'surface', 'gauges'):
        rows += [S.px.row_head(f, 'surface', 'gauges', k, 'Free surface height gauge'),
                 f('px.surface.gauges.%s.name' % k, 'Name', 'text', g['name']),
                 f('px.surface.gauges.%s.point' % k, 'Point', 'vector', g['point'], unit='m',
                   help='Any point inside the domain on the vertical line of the gauge. The height of the free surface on this line is recorded every time step.')]
    rows.append(S.px.list_fields(f, 'surface', 'gauges', 'Record free surface height', [['gauge', 'At a point (wave gauge, level sensor)']]))
    mon['fields'][at:at] = rows


def problems(ctx, roles, add):
    v = ctx.px('surface')
    for n, (k, r) in enumerate(region_rows(ctx), 1):
        fl.region_problems(ctx, r, 'px.surface.regions.%s.' % k, 'initial region %d' % n, add)
        if r['fluid'] not in [o[0] for o in fluid_options(ctx)] + ['keep']:
            add('error', 'px.surface.regions.%s.fluid' % k, 'initial region %d: its fluid is no longer in the fluid list' % n)
        if r['fluid'] == 'keep' and not r['more']:
            add('warning', 'px.surface.regions.%s.fluid' % k, 'initial region %d has no effect: specify a fluid or a velocity' % n)
    alphaCo = float(ctx.m['run'].get('maxAlphaCo', 1.0))
    if not multi(ctx) and v['scheme'] in ('PLIC', 'PLICU', 'MPLIC', 'MPLICU') and alphaCo / max(1, int(v['subCycles'])) > 0.5 and ctx.m['run']['adjustTimeStep']:
        add('warning', 'run.maxAlphaCo', 'geometric interface reconstruction (%s) requires a maximum interface Courant number of 0.5 or less per sub-cycle (now %g)' % (v['scheme'], alphaCo / max(1, int(v['subCycles']))))
    if not multi(ctx) and int(v['subCycles']) > 1 and alphaCo / int(v['subCycles']) < 0.2:
        add('warning', 'px.surface.subCycles', 'sub-cycles add cost without benefit while the interface Courant number is limited to %g: raise the limit, or use 1 sub-cycle' % alphaCo)
    if not ctx.vof:
        S.surface_step_problems(ctx, add)
    law = v['sigmaLaw'] if ctx.compressible and not multi(ctx) else 'constant'
    if law == 'table' and len(fl.pairs(v['sigmaTable'])) < 2:
        add('error', 'px.surface.sigmaTable', 'the surface tension table needs two or more pairs with increasing temperatures: 293 0.0728, 373 0.0589')
    for p in ctx.patches:
        name, role = p['name'], roles[p['name']]
        if role not in ('wall', 'channelInlet', 'channelOutlet', 'massFlowInlet', 'totalPressureInlet'):
            continue
        b = S.bvalues(ctx, p)
        if role == 'wall' and not multi(ctx):
            if b.get('wetting') in ('angle', 'dynamic') and not 0 <= float(b['contactAngle']) <= 180:
                add('error', 'boundaries.%s.contactAngle' % name, '%s: the contact angle must be between 0 and 180 degrees' % name)
            if b.get('wetting') == 'dynamic' and not float(b['angleReceding']) <= float(b['contactAngle']) <= float(b['angleAdvancing']):
                add('warning', 'boundaries.%s.angleAdvancing' % name, '%s: the static contact angle normally lies between the receding and advancing angles' % name)
            if b.get('wetting') == 'temperature' and ctx.compressible and len(fl.pairs(b['angleTable'])) < 2:
                add('error', 'boundaries.%s.angleTable' % name, '%s: the contact angle table needs two or more pairs with increasing temperatures' % name)
        elif role == 'channelInlet' and float(b['flow']) <= 0:
            add('warning', 'boundaries.%s.flow' % name, '%s: no flow rate specified' % name)
        elif role == 'channelOutlet' and b['outlet'] == 'level' and not any(r in ('atmosphere',) for r in roles.values()):
            add('warning', 'boundaries.%s.outlet' % name, '%s has a fixed water level, but the top is not open to the atmosphere: the air above the water then enters and leaves here' % name)
        if role in ('channelInlet', 'channelOutlet') and dry_at_start(ctx, name, role, b):
            add('risk', 'boundaries.%s.role' % name, '%s: this boundary is initially dry, and OpenFOAM divides by the submerged area: the run can fail at the first time step. Raise the fill level above its lowest cells%s'
                '' % (name, ', or specify the water level at the inlet' if role == 'channelInlet' and b['levelGiven'] == 'free' else ''))
    if any(r == 'channelInlet' for r in roles.values()) and S.mag(ctx.ph.get('gravity', [0, 0, 0])) == 0:
        add('warning', 'physics.gravity', 'open channel flow requires gravity')


# ------------------------------------------------------------------ results --
def monitors(ctx, case, thin):
    """The curves of the gauges and of the volume of each fluid, for the run monitor (tools/solver/run.py)."""
    out = []
    gauges = S.px.rows(ctx, 'surface', 'gauges')
    if gauges:
        up = S.vof_up(ctx)
        rows = thin(fl.history(ctx, case, 'surfaceHeight', 'height.dat'))
        entry = {'id': 'surfaceHeight', 'name': 'Free surface height', 'kind': 'surface', 'quantity': 'height', 'unit': 'm',
                 'what': 'vertical position at the gauges', 'series': []}
        for i, (_, g) in enumerate(gauges):
            z = sum(float(a) * b for a, b in zip(g['point'], up))
            use = [r for r in rows if len(r) > 2 + 2 * i and abs(r[2 + 2 * i]) < 1e10]
            if use:
                entry['series'].append({'name': g['name'], 'time': [r[0] for r in use], 'y': [z + r[2 + 2 * i] for r in use]})
        if entry['series']:
            out.append(entry)
    return out


def results(ctx):
    return {'p_rgh': ('Pressure minus hydrostatic head (p_rgh)', 'Pa')}
