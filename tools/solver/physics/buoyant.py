# SPDX-License-Identifier: GPL-3.0-or-later
"""Buoyant flow of one fluid: a gas or a liquid with energy and gravity (OpenFOAM's 'fluid' with p_rgh).

Follows fluid/buoyantCavity (gas law), fluid/hotRoomBoussinesq (density linear in the temperature) and the liquid of
fluid/squareBendLiq of OpenFOAM 13 and 14, which take the same files.

The pressure p_rgh = p - rho g h is written less the pressure at the start (constant/pRef) wherever the pressure counts
from vacuum. With 101325 Pa in p_rgh itself a closed box of gas as a plain steady run failed after 10 to 1200 iterations:
the differences of a slow flow (0.01 Pa) are at the rounding of the level, the system is nearly singular (only a cell or
the small compressibility holds the level), and a solver asked for 1e-9 breaks down there. With the level taken out and a
tolerance of 1e-8 the same box converges steadily (2 cm, 16^3 cells, 20 K: 2500 iterations, residual 1e-6). Multigrid, alone
or as the preconditioner, still ran away in a closed slab of air that is hot on top, where next to nothing flows (20 x 4 x 4
cells, after 150 to 230 iterations); conjugate gradients with DIC converged in 465: that is what a closed box gets."""
import math

import setup as S
from physics import _thermo, properties

FLOW = ('buoyant', 'Buoyant flow (natural and mixed convection)',
        'flow driven by density differences due to temperature (a heated room, a hot plate, a differentially heated cavity).')
RECORDS_HEAT = True
LIKE = 'compressible'                       # as the gas with energy: T, thermophysical properties, wall heat


def law(model):
    return ((model.get('px') or {}).get('buoyant') or {}).get('law', 'gas')


def ABSOLUTE(model):                        # noqa: N802  (the registry's name)
    return law(model) != 'boussinesq'       # with the Boussinesq law the pressure is a level only


def defaults(model):
    return {'law': 'gas', 'gravity': [0.0, 0.0, -9.81], 'beta': 3.4e-3, 'T0': 288.15, 'rho0': 1.225}


def values(ctx):
    return ctx.px('buoyant')


def context(ctx):
    ctx.boussinesq = law(ctx.m) == 'boussinesq'
    ctx.material = ctx.px('properties') if law(ctx.m) == 'material' else None
    ctx.solver = 'fluid'
    ctx.liquid = False                      # (a choice left over from the flow without gravity)
    ctx.energy = 'h'
    with_gravity(ctx)
    if ctx.boussinesq:
        ctx.energy = 'e'
        ctx.rho = float(values(ctx)['rho0'])
        ctx.nu = ctx.mu / ctx.rho if ctx.rho > 0 else ctx.nu
    elif ctx.material:
        _thermo.take_over(ctx, ctx.material)


def roles(ctx):
    return ['wall', 'velocityInlet', 'massFlowInlet', 'totalPressureInlet', 'pressureOutlet', 'symmetry']


# ------------------------------------------- shared with the other flows that take p_rgh --
def with_gravity(ctx):
    """The context of a gas or liquid solved with p_rgh and gravity."""
    if 'p_rgh' not in ctx.fields:
        ctx.fields.insert(2, 'p_rgh')
    ctx.dims['p_rgh'] = '[1 -1 -2 0 0 0 0]'
    ctx.driven = True                       # gravity drives it: no inlet is needed
    ctx.weighs = True                       # (its openings are written here: pressure_bc)


def level(ctx):
    """The part of the pressure kept out of p_rgh (constant/pRef)."""
    return max(float(ctx.m['initial']['p']), 0.0) if ctx.absolute else 0.0


# The pressure outside an opening. What stands outside weighs too: the same pressure at every height is out of balance with
# the fluid inside, 12 Pa for each metre of air, and it falls through the domain (warm fins, open on all sides, 0.33 m
# high: the air ran down over them, Nusselt number 5.1 in place of 1.6; a flue between two openings has no draught). The
# pressure of a fluid at rest is worked out for every face when the run starts (tools/solver/formulas.py): the plain way
# of the tutorials, p_rgh = 0 outside, takes the weight of the fluid at the face, which is wrong where warm air leaves.
OPENINGS = {'pressureOutlet': ('prghPressure', 'p', 'T'), 'totalPressureInlet': ('prghTotalPressure', 'p0', 'T0')}   # role: (condition, pressure, temperature outside)


def still_fluid(ctx, b):
    """The fluid at rest outside an opening: (density at the given pressure, does it follow the pressure: a gas), or None
    where only OpenFOAM knows the density (its liquids, a real gas)."""
    _, key, warm = OPENINGS[b['role']]
    p, T = float(b[key]), float(b[warm])
    if law(ctx.m) == 'boussinesq':
        v = values(ctx)
        return float(v['rho0']) * (1 - float(v['beta']) * (T - float(v['T0']))), False
    if ctx.material:
        kind = ctx.material['material']
        return None if kind in ('liquid', 'real') else (_thermo.state(ctx.material, p, T)[0], kind == 'gasJanaf')
    return p / (ctx.Rgas * T), True


def outside(ctx, b):
    """still_fluid of the flow in use, None too where it cannot be worked out."""
    try:
        out = S.px.ask(ctx, 'still_fluid', b)
        return out if out and out[0] > 0 and math.isfinite(out[0]) else None
    except (ValueError, ZeroDivisionError, OverflowError, KeyError, IndexError):
        return None


def face_pressure(ctx, b, height):
    """The pressure outside (as it stands in the files) at faces where gravity times the place, g . x, is 'height' (an array)."""
    import numpy as np
    p, (rho, gas) = float(b[OPENINGS[b['role']][1]]), outside(ctx, b)
    # (a gas gets thinner upwards: with one density 100 m of air are 7 Pa off)
    return (p * np.exp(rho / p * height) if gas and p > 0 else p + rho * height) - level(ctx)


def still_openings(ctx):
    """[(patch, its values)] whose pressure is worked out face by face when the run starts."""
    out = []
    if getattr(ctx, 'weighs', False):
        for q in ctx.patches:
            if ctx.role(q) in OPENINGS:
                b = S.bvalues(ctx, q)
                if b.get('outside') == 'still' and outside(ctx, b):
                    out.append((q['name'], b))
    return out


def pressure_bc(ctx, field, b, init):
    if field == 'p':
        return {'type': 'calculated', 'value': S.uniform(init['p'])}
    if field == 'p_rgh':
        if b['role'] in OPENINGS:
            kind, key, _ = OPENINGS[b['role']]
            p = float(b[key]) - level(ctx)
            if b.get('outside') == 'still' and not outside(ctx, b):
                # (p_rgh is the pressure less the weight: held at one value, the weight is that of the fluid at the face)
                kind, key = {'prghPressure': ('fixedValue', None), 'prghTotalPressure': ('totalPressure', 'p0')}[kind]
            return dict({'type': kind}, **{k: S.uniform(p) for k in (key, 'value') if k})
        return {'type': 'fixedFluxPressure', 'value': S.uniform(init['p_rgh'])}
    if b['role'] == 'totalPressureInlet' and field == 'T':
        # (an opening to still surroundings: what comes in has their temperature)
        return {'type': 'inletOutlet', 'inletValue': S.uniform(b['T0']), 'value': S.uniform(b['T0'])}


def pressure_change(ctx, name, body):
    """fvSchemes, fvSolution, fvConstraints of a flow solved for p_rgh, from those of the flow solved for p."""
    if name == 'system/fvSchemes':
        b = 'bounded ' if ctx.steady else ''
        body['divSchemes']['div(phi,(p|rho))'] = b + 'Gauss linear'
    elif name == 'system/fvSolution':
        s = body['solvers']
        final = s.pop('pFinal')['relTol']
        s.pop('p')
        s['p_rgh'] = {'solver': 'GAMG', 'smoother': 'DICGaussSeidel', 'tolerance': 1e-8, 'relTol': 0.01, 'maxIter': 50}
        if not ctx.fixes_pressure():
            # a closed box: the plain conjugate gradients of buoyantCavity (see above)
            s['p_rgh'] = {'solver': 'PCG', 'preconditioner': 'DIC', 'tolerance': 1e-8, 'relTol': 0.01}
        s['p_rghFinal'] = {'$p_rgh': S.Raw('$p_rgh;'), 'relTol': final}
        loop = body['PIMPLE']
        loop['momentumPredictor'] = False
        if 'residualControl' in loop:
            loop['residualControl'] = {('p_rgh' if k == 'p' else k): x for k, x in loop['residualControl'].items()}
        relax = body['relaxationFactors'].get('fields')
        if relax:
            # the density must follow the temperature, or the buoyancy lags behind it
            relax['p_rgh'], relax['rho'] = relax.pop('p'), 1.0
        if not ctx.fixes_pressure():
            loop.update(S.held_level(ctx, 0.0 if ctx.absolute else ctx.p_file(ctx.m['initial']['p'])))
    elif name == 'system/fvConstraints':
        body.pop('limitPressure', None)     # (it limits p, which here carries the weight of the fluid)


def pressure_files(ctx, files, g):
    files['constant/g'] = S.foam_file('uniformDimensionedVectorField', 'constant', 'g', {'dimensions': '[0 1 -2 0 0 0 0]', 'value': S.vec(g)})
    if level(ctx):
        files['constant/pRef'] = S.foam_file('uniformDimensionedScalarField', 'constant', 'pRef', {'dimensions': '[1 -1 -2 0 0 0 0]', 'value': level(ctx)})


# The relaxation of a steady run: buoyancy ties the velocity to the temperature, so the velocity is held back and the
# pressure is let go (as in buoyantCavity). With the usual 0.7 and 0.3 a 5 cm cavity gave a speed 20 times too high after
# 600 iterations. The energy keeps the usual 0.7: with the 0.3 of the tutorial the heat between two cylinders (Ra 1e4)
# was still 3 % off after 3000 iterations, with 0.7 it stood still after 1500.
# The Courant number of the pseudo time step: 0.3, not 0.5 (setup.emptied: a closed box lost all the gas in one cell).
RELAX = {'relaxU': (0.7, 0.3), 'relaxP': (0.3, 0.7), 'pseudoCo': (0.5, 0.3)}      # (usual, here)
# The kind of run: a plain steady one has no inertia, so nothing holds the buoyancy back while the fluid is still at rest.
# A turbulent room of 10 x 5 x 10 m between 310 and 290 K went to 60 m/s and 336 K and had not come back after 1000
# iterations; marched in pseudo-time it stayed at 0.5 m/s and between the two temperatures. Where both get there (square
# cavity, Ra 1e5 and 1e6) they give the same Nusselt number within 0.1 %; the plain one is up to three times as fast.
TIME = ('steady', 'pseudo')                               # (usual, here)


def switch(case, model, on):
    if on:
        model['physics']['transonic'] = False
        model['initial']['potentialFlow'] = False
        model.setdefault('px', {}).setdefault('wallheat', {})['on'] = True      # (the heat through the walls: what such a run is made for)
    elif not getattr(S.px.flow_of(model), 'RECORDS_HEAT', False):
        (model.get('px') or {}).pop('wallheat', None)
    settle(model, on)


def settle(model, on):
    """The relaxation and the kind of run a flow driven by gravity needs, or back to the usual ones."""
    n = model['numerics']
    for key, (usual, here) in RELAX.items():
        if n.get(key) == (usual if on else here):       # (a value somebody chose stays)
            n[key] = here if on else usual
    if model['physics'].get('time') == TIME[not on]:
        model['physics']['time'] = TIME[on]


def changed(case, model, path, value):
    if path == 'px.buoyant.law':
        S.gauge_or_absolute(model, ABSOLUTE(model))


def start(ctx, init):
    # p_rgh = p - rho g h - pRef: with p_rgh 0 everywhere, p follows the weight of the fluid by itself
    init['p_rgh'] = init['p'] - level(ctx)


def field_bc(ctx, field, patch, b, init):
    return pressure_bc(ctx, field, b, init)


def change(ctx, name, body):
    v = values(ctx)
    if name == 'constant/physicalProperties':
        thermo = body['thermoType']
        thermo['type'] = 'heRhoThermo'
        if ctx.boussinesq:
            thermo.update(thermo='eConst', equationOfState='Boussinesq', energy='sensibleInternalEnergy')
            mix = body['mixture']
            mix['equationOfState'] = {'rho0': float(v['rho0']), 'T0': float(v['T0']), 'beta': float(v['beta'])}
            # (OpenFOAM's Boussinesq gas has Cp = Cv: the specific heat given counts)
            mix['thermodynamics'] = {'Cv': ctx.Cp, 'hf': 0}
        elif ctx.material:
            body['thermoType'], body['mixture'] = _thermo.body(ctx.material)
    pressure_change(ctx, name, body)
    if name == 'system/fvConstraints' and ctx.material:
        properties.limits(ctx, ctx.material, body)


def files(ctx, files):
    pressure_files(ctx, files, values(ctx)['gravity'])


def sections(ctx, sections):
    v = values(ctx)
    physics, fluid = S.section(sections, 'physics'), S.section(sections, 'fluid')
    S.drop_fields(physics, 'physics.densityLaw', 'physics.transonic')
    S.drop_fields(S.section(sections, 'initial'), 'initial.potentialFlow')
    physics['fields'] += [
        S._field('px.buoyant.law', 'Density model', 'choice', v['law'],
                 options=[['gas', 'Ideal gas (any temperature difference)'], ['boussinesq', 'Boussinesq (small differences, gas or liquid)'],
                          ['material', 'Temperature-dependent: gas or liquid library, polynomials, table, real gas']],
                 help='Ideal gas: density from pressure and temperature. Boussinesq: density decreases linearly with temperature, valid for differences up to about 30 K in air and 10 K in water. Temperature-dependent: selected under Fluid.'
                      ''),
        S._field('px.buoyant.gravity', 'Gravity', 'vector', v['gravity'], unit='m/s2', help='0 0 -9.81 when z points up.'),
    ]
    if ctx.material:
        S.drop_fields(fluid, *_thermo.FLUID_FIELDS)
        fluid['fields'] = _thermo.fields('px.properties', ctx.material) + [properties.derived(ctx)] + [f for f in fluid['fields'] if f.get('type') != 'info']
    if ctx.boussinesq:
        # (one viscosity, and no molar mass: the density is that at the reference temperature)
        S.drop_fields(fluid, 'physics.molWeight')
        fluid['fields'] += [
            S._field('px.buoyant.rho0', 'Reference density', 'number', v['rho0'], unit='kg/m3', min=0,
                     help='At the reference temperature. Air at 15 C: 1.225; water at 20 C: 998.2.'),
            S._field('px.buoyant.T0', 'Reference temperature', 'number', v['T0'], unit='K', min=0,
                     help='Approximately the mean temperature of the case.'),
            S._field('px.buoyant.beta', 'Thermal expansion coefficient', 'number', v['beta'], unit='1/K', min=0,
                     help='Relative volume increase per kelvin. Ideal gas: 1/T (0.0034 at 293 K); water at 20 C: 0.00021.'),
        ]
        numbers = rayleigh(ctx)
        if numbers:
            fluid['fields'].append(S._field(None, 'Rayleigh number', 'info', numbers))


def rayleigh(ctx):
    """g beta / (nu alpha): what the cube of the size (m) and the temperature difference (K) are multiplied with."""
    v = values(ctx)
    try:
        return '%.4g x length^3 (m) x temperature difference (K)' % (
            S.mag(v['gravity']) * float(v['beta']) * ctx.Pr / ctx.nu ** 2)
    except (ZeroDivisionError, ValueError):
        return ''


def boundary_fields(ctx, role, fields):
    if role not in OPENINGS:
        return fields
    # an opening to still surroundings
    out = [f for f in fields if f['key'] not in ('direction', 'vector')]
    for i, f in enumerate(out):
        if f['key'] in ('p', 'p0'):
            f.update(help='At the elevation of the origin (where the coordinate along gravity is 0). Atmospheric: %s.' % ('101325 Pa absolute' if ctx.absolute else '0 gauge'))
            if role == 'totalPressureInlet':
                f.update(label='Ambient static pressure')
            at = i + 1
        if f['key'] in ('T', 'T0'):
            f.update(label='Ambient temperature', default=float(ctx.m['initial']['T']), help='Of the quiescent ambient fluid and of the inflow from it. Default: the initial temperature.')
    out.insert(at, S.F('outside', 'Ambient pressure profile', 'choice', 'still', options=[['still', 'Hydrostatic (decreases with height)'], ['same', 'Uniform (independent of height)']],
                       help='Hydrostatic: the pressure of the quiescent ambient fluid including its own weight, at every height of the opening. Uniform neglects that weight: 12 Pa per metre of air. This drives an artificial downward flow between openings at different heights, and through a tall opening.'
                            ''))
    return out


def opening_problems(ctx, roles, add, gravity):
    """The same pressure at every height is said, except for the one opening that lies level."""
    openings = [q['name'] for q in ctx.patches if roles[q['name']] in OPENINGS]
    g = S.mag(gravity)
    for q in ctx.patches:
        if q['name'] not in openings or g == 0 or S.bvalues(ctx, q).get('outside') != 'same':
            continue
        flat = S.patch_plane(ctx, q['name'])
        if len(openings) == 1 and flat and flat['planar'] > 0.9 and abs(sum(a * float(c) for a, c in zip(flat['normal'], gravity))) > 0.999 * g:
            continue
        add('warning', 'boundaries.%s.outside' % q['name'], '%s: a uniform ambient pressure neglects the weight of the ambient fluid (12 Pa per metre of air): this drives an artificial downward flow through %s. Set Ambient pressure profile to "Hydrostatic"'
                                                            '' % (q['name'], 'the openings' if len(openings) > 1 else 'the opening'))


def problems(ctx, roles, add):
    v = values(ctx)
    if S.mag(v['gravity']) == 0:
        add('warning', 'px.buoyant.gravity', 'gravity is zero: there is no buoyancy')
    opening_problems(ctx, roles, add, v['gravity'])
    if ctx.boussinesq and min(float(v['rho0']), float(v['T0'])) <= 0:
        add('error', 'px.buoyant.rho0', 'the reference density and temperature must be above zero')
    if ctx.material:
        properties.material_problems(ctx, ctx.material, add)
        if ctx.material['material'] not in _thermo.COMPRESSIBLE and not ctx.fixes_pressure() and not ctx.iterating:
            add('warning', 'px.properties.material', 'closed domain with a density that is independent of pressure: mass is not conserved while the mean temperature changes. Use a gas with the full equation of state, or add an opening'
                                                     '')
    # nothing else that could bring in heat (recording the heat through the walls does not count)
    alone = all(q is ctx.physics or q.__name__.split('.')[-1] == 'wallheat' for q in ctx.active)
    walls = [S.bvalues(ctx, p) for p in ctx.patches if roles[p['name']] == 'wall']
    temperatures = {float(b['T']) for b in walls if b.get('thermal') == 'temperature'} | {float(ctx.m['initial']['T'])}
    if len(temperatures) < 2 and all(b.get('thermal', 'adiabatic') in ('adiabatic', 'temperature') for b in walls) and not ctx.cht \
            and not any(r in ('velocityInlet', 'massFlowInlet', 'totalPressureInlet') for r in roles.values()) and alone:
        add('warning', 'boundaries', 'every wall is at the initial temperature or insulated: there is no driving temperature difference')
    if ctx.m['physics']['time'] == 'steady' and ctx.turbulent and not ctx.cht:
        add('warning', 'physics.time', 'turbulent buoyant flow with the standard steady solver: started from rest it often strongly overshoots velocity and temperature and needs thousands of iterations to recover. Pseudo-time marching avoids this'
                                       '')
    # a closed box takes long to warm up or cool down as a whole
    held = [float(b['T']) for b in walls if b.get('thermal') == 'temperature']
    start_T = float(ctx.m['initial']['T'])
    if held and ctx.iterating and not ctx.fixes_pressure() and not ctx.cht and alone and not min(held) <= start_T <= max(held):
        add('warning', 'initial.T', 'the initial fluid temperature of %g K lies outside the range of the wall temperatures (%g to %g K): in a closed domain it takes a long time to adjust. Start in between, for example at %g K'
                                    '' % (start_T, min(held), max(held), round((min(held) + max(held)) / 2, 2)))


def results(ctx):
    return {'p_rgh': ('Pressure minus hydrostatic head%s (p_rgh)' % (' and initial pressure' if level(ctx) else ''), 'Pa')}
