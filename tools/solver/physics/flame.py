# SPDX-License-Identifier: GPL-3.0-or-later
"""Flames that run through a gas mixed beforehand (Weller's b-Xi model): OpenFOAM's XiFluid.

Follows XiFluid/1Dlaminar, 1D, moriyoshiHomogeneous and kivaTest of OpenFOAM 13 and 14. One share b is solved, 1 in the
mixture and 0 in the burnt gas; it burns at the laminar flame speed times the wrinkling Xi. OpenFOAM 14 has the unburnt and
the burnt gas as two gases (T.u, T.b), 13 one mean temperature (T) and that of the unburnt gas (Tu)."""
import math

import setup as S
from physics import _thermo, _zones
from physics import _fluids as fl

FLOW = ('flame', 'Premixed combustion (flame front, explosion)',
        'flame propagation through premixed fuel and air: engines, gas explosions in vessels or ducts, Bunsen flames.')
LIKE = 'compressible'
ABSOLUTE = True
TIMES = ('transient',)
# fuel: (carbon, hydrogen atoms, NASA coefficients or None (in the list), laminar speed at 1 atm, 300 K, as mixed exactly, Guelder's coefficients)
FUELS = {
    'CH4': ('Methane', 1, 4, None, 0.37, ('Methane', 0.422, 0.15, 5.18, 2.0, -0.5)),
    'C3H8': ('Propane', 3, 8, None, 0.42, ('Propane', 0.446, 0.12, 4.95, 1.77, -0.2)),
    'C8H18': ('Gasoline/petrol (iso-octane)', 8, 18, {'W': 114.23, 'T': [298.15, 1000.0, 5000.0], 'high': [19.3963, 0.0488137, -1.55798e-05, 2.17831e-09, -1.08391e-13, -37133.9, -78.8531],
                                              'low': [0.429357, 0.0765769, 8.41306e-06, -5.86603e-08, 2.79414e-11, -30446.4, 25.6735]}, 0.35,
              ('IsoOctane', 0.4658, -0.326, 4.48, 1.56, -0.22)),
    'H2': ('Hydrogen', 0, 2, None, 2.3, None),
}
OWN = 'own'


def defaults(model):
    return dict(_zones.defaults('sphere'), fuel='CH4', Phi=1.0, Wu=28.0, Cpu=1200.0, q=2.4e6, Wb=28.0, Cpb=1200.0, mu=1.8e-5, Pr=0.7,
                speed='constant', Su=0.37, wrinkling='none', Xi=1.0, light='spark', radius=0.003, start=0.0, duration=1.0e-3, strength=2.0, kernel='spherical', part=1.0,
                thickness=0.001, correct=0.01)


def is14():
    return S.openfoam_version() != '13'


# ----------------------------------------------------------------- the gases --
def mixture(v):
    """The unburnt and the burnt gas as NASA coefficients, and the air-fuel ratio by mass of the exact mixture."""
    if v['fuel'] not in FUELS:
        return (_thermo.constant_gas(float(v['Wu']), float(v['q']), float(v['Cpu'])), _thermo.constant_gas(float(v['Wb']), 0.0, float(v['Cpb'])), 15.0)
    name, C, H, own, _, _ = FUELS[v['fuel']]
    G = dict(_thermo.GASES)
    if own:
        G[v['fuel']] = own
    phi, need = max(float(v['Phi']), 1e-3), C + H / 4.0                                  # O2 per fuel, by moles
    before = {v['fuel']: phi / need, 'O2': 1.0, 'N2': 3.76}                              # (per mole of oxygen)
    burnt = min(phi, 1.0) / need
    after = {'CO2': burnt * C, 'H2O': burnt * H / 2.0, 'O2': 1.0 - min(phi, 1.0), 'N2': 3.76, v['fuel']: before[v['fuel']] - burnt}
    return blend(G, before), blend(G, after), (32.0 + 3.76 * 28.0134) * need / G[v['fuel']]['W']


def blend(G, moles):
    total = sum(moles.values())
    x = {n: m / total for n, m in moles.items() if m > 1e-12}
    out = {'W': sum(xi * G[n]['W'] for n, xi in x.items()), 'T': [200.0, 1000.0, min(G[n]['T'][2] for n in x)]}
    for part in ('high', 'low'):
        out[part] = [sum(xi * G[n][part][i] for n, xi in x.items()) for i in range(7)]
    return out


def burnt_temperature(u, b, T):
    """The temperature of the burnt gas at constant pressure (nothing broken up: some 100 K too high for exact mixtures)."""
    h, lo, hi = _thermo.enthalpy(u, T), 200.0, 6000.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if _thermo.enthalpy(b, mid) < h else (lo, mid)
    return 0.5 * (lo + hi)


# ------------------------------------------------------------------- context --
def context(ctx):
    v = ctx.px('flame')
    ctx.solver, ctx.liquid, ctx.energy = 'XiFluid', False, 'h'
    ctx.driven = True
    u, b, afr = mixture(v)
    T = float(ctx.m['initial']['T'])
    ctx.flame = {'u': u, 'b': b, 'afr': afr, 'Tb': burnt_temperature(u, b, T)}
    ctx.W, ctx.Rgas, ctx.Cp = u['W'], _thermo.R / u['W'], _thermo.cp(u, T)
    ctx.gamma = ctx.Cp / (ctx.Cp - ctx.Rgas) if ctx.Cp > ctx.Rgas else 1.4
    ctx.mu, ctx.Pr = (float(v['mu']), float(v['Pr'])) if v['fuel'] not in FUELS else (_thermo.viscosity('N2', T), 0.7)
    ctx.rho = max(float(ctx.m['initial']['p']), 1.0) / (ctx.Rgas * T)
    ctx.nu = ctx.mu / ctx.rho
    swap = {'T': ['T.u', 'T.b'], 'alphat': ['alphat.u', 'alphat.b']} if is14() else {'T': ['T', 'Tu']}
    ctx.fields = [n for f in ctx.fields for n in swap.get(f, [f])] + ['b', 'Xi']
    if not is14() and 'alphat' not in ctx.fields:
        ctx.fields.append('alphat')         # (13 reads it in a laminar flow too)
    one, warm, diffusion = '[0 0 0 0 0 0 0]', '[0 0 0 1 0 0 0]', '[1 -1 -1 0 0 0 0]'
    ctx.dims.update({'T.u': warm, 'T.b': warm, 'Tu': warm, 'b': one, 'Xi': one, 'alphat.u': diffusion, 'alphat.b': diffusion})


def roles(ctx):
    return ['wall', 'velocityInlet', 'massFlowInlet', 'pressureOutlet', 'symmetry']


def switch(case, model, on):
    if on:
        model['physics']['time'] = 'transient'
        model['physics']['transonic'] = False
        model['initial']['potentialFlow'] = False


# ---------------------------------------------------------------------- form --
def sections(ctx, sections):
    v = ctx.px('flame')
    f = lambda key, label, type, **kw: S._field('px.flame.' + key, label, type, v[key], **kw)       # noqa: E731
    S.drop_fields(S.section(sections, 'physics'), 'physics.densityLaw', 'physics.transonic')
    S.drop_fields(S.section(sections, 'initial'), 'initial.potentialFlow')
    fluid = S.section(sections, 'fluid')
    S.drop_fields(fluid, *_thermo.FLUID_FIELDS)
    gas = [f('fuel', 'Fuel-air mixture', 'choice', options=[[k, x[0]] for k, x in FUELS.items()] + [[OWN, 'User-defined']],
             help='The properties of the unburnt and burnt gas are calculated from the fuel and air.')]
    if v['fuel'] in FUELS:
        gas.append(f('Phi', 'Equivalence ratio', 'number', min=0, help='Fuel-air ratio relative to stoichiometric: 1 stoichiometric, 0.6 lean, 1.3 rich.'))
    else:
        gas += [f('Wu', 'Molar mass of the mixture', 'number', unit='kg/kmol', min=0, help='Methane and air 27.6, propane and air 29.5.'), f('Cpu', 'Specific heat capacity', 'number', unit='J/(kg K)', min=0, help='1000 to 1400.'),
                f('q', 'Heat release per kg of mixture', 'number', unit='J/kg', help='2.4e6 to 2.9e6 for stoichiometric fuel-air mixtures.'),
                f('Wb', 'Molar mass of the burnt gas', 'number', unit='kg/kmol', min=0, help='About 28.'), f('Cpb', 'Specific heat capacity', 'number', unit='J/(kg K)', min=0, help='1200 to 1500.'),
                f('mu', 'Viscosity', 'number', unit='Pa s', min=0, help='1.8e-5 cold, 6e-5 burnt.'), f('Pr', 'Prandtl number', 'number', min=0, help='0.7.')]
    grow = ctx.flame['Tb'] / max(float(ctx.m['initial']['T']), 1.0) * ctx.flame['u']['W'] / ctx.flame['b']['W']
    gas.append(S._field(None, 'Burnt gas', 'info', '%.0f K at constant pressure, expansion ratio %.2f' % (ctx.flame['Tb'], grow)))
    fluid['fields'] = gas + fluid['fields']
    burn = [f('speed', 'Laminar flame speed', 'choice', options=[['constant', 'Constant'], ['gulder', 'Gulder correlation (pressure and temperature)']],
              help='Flame speed relative to the unburnt mixture. Gulder correlation: methane, propane and iso-octane, 0.7 to 1.3 equivalence ratio.')]
    if v['speed'] == 'constant':
        burn.append(f('Su', 'Flame speed value', 'number', unit='m/s', min=0, help='At 1 bar and 300 K, stoichiometric: methane 0.37, propane 0.42, petrol 0.35, hydrogen 2.3. Lower in lean mixtures, increases with temperature.'))
    burn.append(f('wrinkling', 'Flame wrinkling model (Xi)', 'choice',
                  options=[['none', 'Constant (1: laminar flame)'], ['equilibrium', 'Algebraic, equilibrium (Gulder)'], ['transport', 'Transport equation']],
                  help='Ratio of the wrinkled to the smooth flame surface area; the burning rate increases by the same factor.'))
    if v['wrinkling'] == 'none':
        burn.append(f('Xi', 'Wrinkling factor', 'number', min=1, help='1 for a smooth flame, 2 to 10 in turbulence.'))
    burn.append(f('light', 'Ignition', 'choice', options=[['spark', 'Timed spark'], ['part', 'Initial burnt region']], help='With an initial burnt region the flame starts immediately at its surface.'))
    where = [dict(x, label=x['label'] if x['key'] != 'px.flame.shape' else 'Location') if 'key' in x else x for x in _zones.fields(ctx, 'px.flame', v, all_=False)]
    burn += where
    if v['light'] == 'spark':
        burn += [f('start', 'Ignition time', 'number', unit='s', min=0), f('duration', 'Duration', 'number', unit='s', min=0, help='1e-4 to 1e-3.'),
                 f('strength', 'Ignition strength', 'number', min=0, help='Amount of mixture converted to burnt gas over the spark duration: 1 to 2 in the OpenFOAM tutorials; 5 to 10 if ignition fails.'),
                 f('kernel', 'Flame kernel shape', 'choice', options=[['none', 'As resolved by the mesh'], ['spherical', 'Spherical'], ['cylindrical', 'Cylindrical (2D meshes)']],
                   help='The early flame kernel is smaller than the mesh can resolve; its surface area is calculated from the burnt volume and this shape.')]
        if v['kernel'] != 'none':
            burn.append(f('part', 'Fraction of the kernel in the model', 'number', min=0, help='1 full kernel, 0.5 on a symmetry plane, 0.25 in a corner.'))
            burn.append(f('correct', 'Kernel model duration', 'number', unit='s', min=0, help='After ignition; until the flame is about 10 cells across.'))
        if v['kernel'] == 'cylindrical':
            burn.append(f('thickness', '2D mesh thickness', 'number', unit='m', min=0, help='Length of the cylindrical kernel.'))
    S.insert_section(sections, 'fluid', {'id': 'flame', 'title': 'Premixed combustion', 'fields': burn})


# --------------------------------------------------------------------- files --
def start(ctx, init):
    init.update({'T.u': init['T'], 'Tu': init['T'], 'T.b': round(ctx.flame['Tb'], 2), 'b': 1.0, 'Xi': max(float(ctx.px('flame')['Xi']), 1.0) if ctx.px('flame')['wrinkling'] == 'none' else 1.0,
                 'alphat.u': 0.0, 'alphat.b': 0.0})


def field_bc(ctx, field, patch, b, init):
    if field in ('T.u', 'T.b', 'Tu'):
        if b['role'] == 'wall':
            if b.get('thermal') == 'temperature':
                return {'type': 'fixedValue', 'value': S.uniform(b['T'])}
            return {'type': 'zeroGradient'}
        if b['role'] == 'pressureOutlet':
            return {'type': 'zeroGradient'}
        return {'type': 'fixedValue', 'value': S.uniform(init['T.b'] if field == 'T.b' else b['T'])}
    if field in ('b', 'Xi'):
        if b['role'] in ('velocityInlet', 'massFlowInlet'):
            return {'type': 'fixedValue', 'value': S.uniform(init[field])}
        return {'type': 'zeroGradient'}
    if field in ('alphat.u', 'alphat.b'):
        return {'type': 'zeroGradient'} if b['role'] == 'pressureOutlet' else {'type': 'calculated', 'value': S.uniform(0)}


def gas(ctx, which, v):
    g = ctx.flame[which]
    if v['fuel'] in FUELS:
        As, Ts = _thermo.sutherland('N2')
        return {'specie': {'molWeight': float('%.6g' % g['W'])},
                'thermodynamics': {'Tlow': 200, 'Thigh': g['T'][2], 'Tcommon': 1000, 'highCpCoeffs': _thermo.numbers(g['high']), 'lowCpCoeffs': _thermo.numbers(g['low'])},
                'transport': {'As': float('%.6g' % As), 'Ts': Ts}}
    return {'specie': {'molWeight': g['W']}, 'thermodynamics': {'Cp': float(v['Cpu' if which == 'u' else 'Cpb']), 'hf': float(v['q']) if which == 'u' else 0.0},
            'transport': {'mu': float(v['mu']), 'Pr': float(v['Pr'])}}


def files(ctx, files):
    v = ctx.px('flame')
    listed = v['fuel'] in FUELS
    law = {'transport': 'sutherland' if listed else 'const', 'thermo': 'janaf' if listed else 'hConst', 'equationOfState': 'perfectGas', 'specie': 'specie'}
    afr, phi = float('%.6g' % ctx.flame['afr']), float(v['Phi']) if listed else 1.0
    put = lambda name, body: files.__setitem__('constant/' + name, S.foam_file('dictionary', 'constant', name, body))         # noqa: E731
    if is14():
        files.pop('constant/physicalProperties', None)
        put('physicalProperties.u', {'thermoType': dict({'type': 'uRhoThermo', 'mixture': 'uHomogeneous', 'energy': 'sensibleEnthalpy'}, **law),
                                     'stoichiometricAirFuelMassRatio': afr, 'Phi': phi, 'reactants': gas(ctx, 'u', v)})
        put('physicalProperties.b', {'thermoType': dict({'type': 'bRhoThermo', 'mixture': 'bHomogeneous', 'energy': 'sensibleEnthalpy'}, **law), 'products': gas(ctx, 'b', v)})
        kind = 'laminar' if not ctx.turbulent else ctx.turb['kind']
        for side in ('.u', '.b'):
            put('momentumTransport' + side, {'simulationType': kind})
    else:
        put('physicalProperties', {'thermoType': dict({'type': 'heheuPsiThermo', 'mixture': 'homogeneousMixture', 'energy': 'absoluteEnthalpy'}, **law),
                                   'stoichiometricAirFuelMassRatio': afr, 'reactants': gas(ctx, 'u', v), 'products': gas(ctx, 'b', v)})
    speed = {'model': 'constant', 'Su': '%.10g [m/s]' % float(v['Su'])}
    table = FUELS[v['fuel']][5] if listed else None
    if v['speed'] == 'gulder' and table:
        name, *c = table
        speed = {'model': 'Gulder', 'fuel': name, name: dict(zip(('W', 'eta', 'xi', 'alpha', 'beta'), c), f=2.3)}
    if not is14():
        speed['equivalenceRatio'] = phi
    wrinkle = {'model': 'uniformConstant', 'Xi': max(float(v['Xi']), 1.0)}
    if v['wrinkling'] != 'none':
        # (13 calls the wrinkling in equilibrium "equilibrium", 14 "eq")
        wrinkle = {'model': v['wrinkling'], 'eq' if is14() else 'equilibrium': {'model': 'Gulder'}, 'profile': {'model': 'linear'}, 'generationRate': {'model': 'KTS'}}
    put('combustionProperties', {'laminarFlameSpeed': {'model': 'unstrained', 'unstrainedLaminarFlameSpeed': speed}, 'flameWrinkling': wrinkle})
    if v['light'] == 'part':
        made = _zones.shape(v) or {'type': 'lookup', 'name': v['shape'][len('zone_'):], 'zoneType': 'cell'}
        values = {'b': 0.0}
        if not is14():
            values['T'] = round(ctx.flame['Tb'], 2)
        files['system/setFieldsDict.flame'] = S.foam_file('dictionary', 'system', 'setFieldsDict.flame', {'zones': {'burnt': dict(made, values=values)}})
    _zones.write(ctx, files)


def commands(ctx):
    return [('setFields -dict system/setFieldsDict.flame', 'initialising the burnt gas')] if ctx.px('flame')['light'] == 'part' else []


def fv_models(ctx):
    v = ctx.px('flame')
    if v['light'] == 'part':
        return {'ignition': {'type': 'bXiIgnited'}}
    out = {'ignition': {'type': 'constantbXiIgnition', 'cellZone': _zones.zone(ctx, 'ignition', v), 'start': float(v['start']), 'duration': float(v['duration']), 'strength': float(v['strength'])}}
    kernel = {'type': v['kernel']}
    kernel.update({'cylindrical': {'thickness': float(v['thickness']), 'cylinderFraction': float(v['part'])}}.get(v['kernel'], {'sphereFraction': float(v['part'])}))
    if is14():
        if v['kernel'] != 'none':
            out['correction'] = {'type': 'bXiKernelCorr', 'cellZone': 'all', 'ignition': 'ignition', 'duration': float(v['correct']), 'kernelShape': kernel}
    else:
        if v['kernel'] == 'none':
            # (13 always has one: a share so large that it never acts)
            kernel = {'type': 'spherical', 'sphereFraction': 1.0, 'bMin': 0.999}
        # (13 corrects as long as the spark lasts: a longer spark of the same rate, as in kivaTest of 13 and 14)
        long = max(float(v['duration']), float(v['correct'])) if v['kernel'] != 'none' else float(v['duration'])
        out['ignition'].update(duration=long, strength=float(v['strength']) * long / max(float(v['duration']), 1e-12))
        out['ignition']['XiCorr'] = dict({'cellZone': 'all'}, **kernel)
    return out


def change(ctx, name, body):
    if name == 'system/fvSchemes':
        div = body['divSchemes']
        robust = ctx.m['numerics']['accuracy'] == 'robust'
        scalar = 'Gauss upwind' if robust else 'Gauss limitedLinear 1'
        if is14():
            div.update({'div(phi,b)': 'Gauss upwind' if robust else 'Gauss vanLeer', 'div(phiXi,Xi)': scalar, 'div(alphaPhi,h)': scalar, 'div(alphaPhi,K)': scalar})
        else:
            share = 'upwind' if robust else 'limitedLinear01 1'
            div['div(phi,ft_b_ha_hau)'] = 'Gauss multivariateSelection { ft %s; fu %s; b %s; egr %s; ha %s; hau %s; }' % (share, share, share, share, *(['upwind' if robust else 'limitedLinear 1'] * 2))
            div.update({'div(phi,(p|rho))': 'Gauss upwind', 'div(phiXi,Xi)': scalar, 'div(phiSt,b)': 'Gauss ' + share})
    elif name == 'system/fvSolution':
        body['solvers']['"(b|Xi|Su|ha|hau|h.u|h.b).*"'] = {'solver': 'PBiCGStab', 'preconditioner': 'DILU', 'tolerance': 1e-10, 'relTol': 0}
    elif name == 'system/fvConstraints':
        for k in list(body):
            if k.startswith('limitT') or k == 'limitPressure':
                del body[k]                             # (they look for the one gas that XiFluid does not have)
    elif name == 'system/controlDict':
        add = body.setdefault('functions', {})
        common = {'type': 'volFieldValue', 'libs': S.Raw('libs            ("libfieldFunctionObjects.so");'), 'cellZone': 'all', 'writeFields': False, 'writeControl': 'timeStep', 'writeInterval': 1, 'log': False}
        add['flameMean'] = dict(common, fields=['b', 'p'], operation='volAverage')


def problems(ctx, roles, add):
    v = ctx.px('flame')
    _zones.problems(ctx, v, 'px.flame', 'the spark' if v['light'] == 'spark' else 'the burnt region', add)
    if v['speed'] == 'gulder' and (v['fuel'] not in FUELS or not FUELS[v['fuel']][5]):
        add('error', 'px.flame.speed', 'the Gulder correlation has no coefficients for this fuel: specify a constant flame speed')
    if v['fuel'] in FUELS and not 0.5 <= float(v['Phi']) <= 1.6 and v['fuel'] != 'H2':
        add('warning', 'px.flame.Phi', 'the flammability range of this fuel is an equivalence ratio of about 0.5 to 1.6')
    if v['wrinkling'] != 'none' and not ctx.turbulent:
        add('error', 'px.flame.wrinkling', 'this wrinkling model requires a turbulence model: select one, or use a constant value')
    if v['fuel'] not in FUELS and min(float(v[k]) for k in ('Wu', 'Wb', 'Cpu', 'Cpb', 'mu', 'Pr')) <= 0:
        add('error', 'px.flame.Wu', 'the gas properties must be above zero')
    if v['speed'] == 'constant' and float(v['Su']) <= 0:
        add('error', 'px.flame.Su', 'the flame speed must be above zero')


def monitors(ctx, case, thin):
    rows = thin(fl.history(ctx, case, 'flameMean', 'volFieldValue.dat'))
    if not rows:
        return []
    t = [r[0] for r in rows]
    return [{'id': 'flame_burnt', 'name': 'Burnt volume fraction', 'kind': 'volume', 'quantity': 'share', 'unit': '-', 'what': 'volume average', 'series': [{'name': 'burnt', 'time': t, 'y': [1.0 - r[1] for r in rows]}]},
            {'id': 'flame_p', 'name': 'Mean pressure', 'kind': 'volume', 'quantity': 'pressure', 'unit': 'Pa', 'what': 'volume average', 'series': [{'name': 'pressure', 'time': t, 'y': [r[2] for r in rows]}]}]


def results(ctx):
    return {'b': ('Unburnt mass fraction (b)', '-'), 'Xi': ('Flame wrinkling factor (Xi)', '-'), 'T.u': ('Unburnt gas temperature', 'K'), 'T.b': ('Burnt gas temperature', 'K'),
            'Tu': ('Unburnt gas temperature', 'K'), 'Su': ('Laminar flame speed', 'm/s')}
