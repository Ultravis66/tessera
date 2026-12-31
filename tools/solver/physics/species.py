# SPDX-License-Identifier: GPL-3.0-or-later
"""Mixtures of gases (or of liquids) that flow, spread into each other and react: OpenFOAM's multicomponentFluid.

Follows multicomponentFluid/counterFlowFlame2D, smallPoolFire2D, verticalChannelSteady, lockExchange, nc7h16 (a reactor
without flow) and SandiaD_LTS (reactions from CHEMKIN files) of OpenFOAM 13 and 14. The heat capacities of the gases in the
list are those of the GRI 3.0 file in OpenFOAM's tutorials; a gas of your own has one heat capacity."""
import math
import re
import shlex
from pathlib import Path

import setup as S
from physics import _thermo, _zones, buoyant
from physics import _fluids as fl

FLOW = ('species', 'Species transport and reactions (gas or liquid mixtures)',
        'multicomponent flow with diffusion and optional chemical reactions: gas leaks, exhaust, methane flames, reactors.')
LIKE = 'compressible'
ABSOLUTE = True
RECORDS_HEAT = True
AIR = {'O2': 0.232, 'N2': 0.768}                    # by mass
OWN = 'own'
# One-step reactions with oxygen: (what, equation, A in kmol, m3, s, exponent of T, activation temperature in K)
# methane: OpenFOAM's counterFlowFlame2D (Bui-Pham 1992); hydrogen: Marinov 1996; the others: Westbrook and Dryer 1981
REACTIONS = {
    'CH4': ('Methane combustion, one step', 'CH4 + 2O2 = CO2 + 2H2O', 5.2e16, 0.0, 14906.0),
    'H2': ('Hydrogen combustion, one step', 'H2 + 0.5O2^0.5 = H2O', 5.69e11, 0.0, 17614.0),
    'C3H8': ('Propane combustion, one step', 'C3H8^0.1 + 5O2^1.65 = 3CO2 + 4H2O', 4.84e9, 0.0, 15098.0),
    'C2H6': ('Ethane combustion, one step', 'C2H6^0.1 + 3.5O2^1.65 = 2CO2 + 3H2O', 6.19e9, 0.0, 15098.0),
    'C2H4': ('Ethylene combustion, one step', 'C2H4^0.1 + 3O2^1.65 = 2CO2 + 2H2O', 1.125e10, 0.0, 15098.0),
    'C2H2': ('Acetylene combustion, one step', 'C2H2^0.5 + 2.5O2^1.25 = 2CO2 + H2O', 3.655e10, 0.0, 15098.0),
}
COMBUSTION = [['laminar', 'Laminar finite-rate (laminar flow or a flame-resolving mesh)'], ['EDC', 'Eddy dissipation concept, EDC (turbulent flames)'],
              ['PaSR', 'Partially stirred reactor, PaSR (turbulent flames)'], ['infinitelyFastChemistry', 'Infinitely fast chemistry (one reaction, mixing-controlled)']]
# A reaction that runs away makes these solvers go backwards when a step is longer than the time in which it grows: both of
# their answers agree on it, so no tolerance sees it, the temperature falls to 0 and the run dies (methane into air of 1500 K,
# with the seulex, 0.1 and 1e-7 s of the tutorials; OpenFOAM 13 and 14). Rosenbrock with 1e-4 that starts every time step
# with a very short one of its own and lets it grow no more than fourfold ran the same jet; about twice the time.
FIRST = 1e-10
ODE = [['Rosenbrock34', 'Rosenbrock 3(4) (robust for ignition)'], ['seulex', 'seulex (extrapolation; faster for established flames)'], ['rodas23', 'rodas 2(3)'], ['SIBS', 'SIBS (semi-implicit)'], ['EulerSI', 'Euler, semi-implicit']]


def gas_row(name):
    g = _thermo.GASES.get(name)
    return {'gas': name if g else OWN, 'name': name, 'W': g['W'] if g else 28.0, 'Cp': 1005.0, 'hf': 0.0, 'mu': 1.8e-5, 'Pr': 0.71, 'rho': 1000.0, 'D': 2.0e-5}


def defaults(model):
    return {'phase': 'gas', 'gases': {'r1': gas_row('N2'), 'r2': gas_row('O2'), 'r3': gas_row('CH4')}, 'main': 'N2', 'basis': 'mass', 'mix': 'air',
            'zones': {}, 'gravityOn': False, 'gravity': [0.0, 0.0, -9.81],
            'diffusion': 'lewis', 'law': 'constant', 'D0T': 293.15, 'D0p': 101325.0, 'Prt': 0.85, 'Sct': 0.7,
            'chemistry': 'none', 'reactions': {}, 'chemkin': '', 'chemkinThermo': '', 'combustion': 'laminar', 'Cmix': 1.0, 'C': 5.0,
            'ode': 'Rosenbrock34', 'absTol': 1e-10, 'relTol': 1e-4, 'inletFlux': 'stream', 'follow': False}


def new_row(ctx, key, kind):
    v = ctx.px('species')
    if key == 'gases':
        if kind in _thermo.GASES:
            return gas_row(kind)
        have = {g['name'] for _, g in S.px.rows(ctx, 'species', 'gases')}
        return gas_row(next(n for n in ['A', 'B', 'C1', 'D1', 'E1'] + ['X%d' % i for i in range(1, 99)] if n not in have))
    if key == 'reactions':
        if kind in REACTIONS:
            what, eq, A, beta, Ta = REACTIONS[kind]
            return {'name': what, 'equation': eq, 'A': A, 'beta': beta, 'Ta': Ta, 'both': False}
        return {'name': 'reaction', 'equation': 'A = B', 'A': 1.0e6, 'beta': 0.0, 'Ta': 12000.0, 'both': False}
    return dict(_zones.defaults('box'), mix=v['mix'], T=float(ctx.m['initial']['T']))


# ------------------------------------------------------------------ mixtures --
def parse_mix(text, W, basis='mass', main=None):
    """{species: mass share} of 'CH4 0.1, air 0.9'. Air is oxygen and nitrogen; shares given by moles are turned into mass
    shares with the molar masses W; what is missing to 1 is the main species; more than 1 is scaled down."""
    amounts = {}
    items = [x for x in re.split(r'[,;\n]+', str(text or '')) if x.strip()]
    for x in items:
        parts = x.replace('=', ' ').replace(':', ' ').split()
        if len(parts) == 1 and len(items) == 1:
            parts.append('1')
        if len(parts) != 2:
            raise ValueError('"%s": a species and its fraction are expected, as in CH4 0.1, air 0.9' % x.strip())
        if re.match(r'^[\d.]', parts[0]) and not re.match(r'^[\d.]', parts[1]):
            parts.reverse()
        name, share = parts[0], float(parts[1])
        if share < 0:
            raise ValueError('%s: a fraction must not be negative' % name)
        if name.lower() == 'air' and name not in W:
            part = AIR if basis == 'mass' else {'O2': 0.21, 'N2': 0.79}
        else:
            part = {name: 1.0}
        for n, s in part.items():
            if n not in W:
                raise ValueError('%s is not in the list of species%s' % (n, ' (air needs O2 and N2)' if len(part) > 1 else ''))
            amounts[n] = amounts.get(n, 0.0) + share * s
    total = sum(amounts.values())
    if total <= 0 and not main:
        raise ValueError('no species is given')
    if total < 1 and main in W:
        amounts[main] = amounts.get(main, 0.0) + 1.0 - total
        total = 1.0
    if basis == 'mole':
        amounts = {n: x * W[n] for n, x in amounts.items()}
        total = sum(amounts.values())
    return {n: x / total for n, x in amounts.items() if x > 0}


def mix(ctx, text):
    """The mass shares, for the files: a text that cannot be read gives the main species (problems() says so)."""
    v = ctx.px('species')
    try:
        return parse_mix(text, ctx.molar, v['basis'], ctx.main)
    except ValueError:
        return {ctx.main: 1.0}


# ------------------------------------------------------------- CHEMKIN files --
def chemkin_species(path):
    """The species of a CHEMKIN reaction file, in its order."""
    text = '\n'.join(line.split('!')[0] for line in Path(path).read_text(errors='replace').splitlines())
    m = re.search(r'^\s*SPEC(?:IES)?\b(.*?)^\s*(?:END|REAC|THERMO)', text, re.S | re.M | re.I)
    if not m:
        raise ValueError('it contains no species list (SPECIES ... END)')
    return m.group(1).split()


def chemkin(ctx, v):
    try:
        return chemkin_species(v['chemkin']) if v['chemkin'] else []
    except (OSError, ValueError):
        return []


# ------------------------------------------------------------------- context --
def context(ctx):
    v = ctx.px('species')
    ctx.solver, ctx.liquid, ctx.energy = 'multicomponentFluid', False, 'e' if v['phase'] == 'liquid' else 'h'
    rows = [g for _, g in S.px.rows(ctx, 'species', 'gases')]
    if v['chemistry'] == 'chemkin':
        names = chemkin(ctx, v) or [g['name'] for g in rows]
        rows = [dict(gas_row(n), gas=n) for n in names]
    ctx.gases = {g['name']: S.merge(gas_row(g['gas'] if g['gas'] in _thermo.GASES else ''), g) for g in rows if g.get('name')}
    ctx.species = list(ctx.gases)
    ctx.molar = {n: (_thermo.GASES[g['gas']]['W'] if g['gas'] in _thermo.GASES and v['phase'] == 'gas' else max(float(g['W']), 1e-3)) for n, g in ctx.gases.items()}
    ctx.main = v['main'] if v['main'] in ctx.gases else (ctx.species or ['N2'])[0]
    # (a mechanism with many species: a file for those the case starts or comes in with, one default for the rest)
    named = {ctx.main}
    for text in [v['mix']] + [z.get('mix') for _, z in S.px.rows(ctx, 'species', 'zones')] + [b.get('mix') for b in (ctx.m.get('boundaries') or {}).values() if isinstance(b, dict)]:
        named |= set(mix(ctx, text or v['mix']))
    ctx.written = [n for n in ctx.species if n in named or len(ctx.species) <= 12]
    ctx.fields += ctx.written + (['Ydefault'] if len(ctx.written) < len(ctx.species) else [])
    ctx.dims.update({n: '[0 0 0 0 0 0 0]' for n in ctx.written + ['Ydefault']})
    ctx.driven = True                       # (mixing and reactions need no flow)
    if v['gravityOn']:
        buoyant.with_gravity(ctx)
    state(ctx, v)


def state(ctx, v):
    """Density, viscosity, heat capacity of the mixture at the start: for y+, the turbulence and the time step."""
    T, p, Y = float(ctx.m['initial']['T']), max(float(ctx.m['initial']['p']), 1.0), mix(ctx, v['mix'])
    try:
        if v['phase'] == 'liquid':
            ctx.rho = 1.0 / sum(y / float(ctx.gases[n]['rho']) for n, y in Y.items())
            ctx.mu = sum(y * float(ctx.gases[n]['mu']) for n, y in Y.items())
            ctx.Cp = sum(y * float(ctx.gases[n]['Cp']) for n, y in Y.items())
            ctx.Pr = sum(y * float(ctx.gases[n]['Pr']) for n, y in Y.items())
        else:
            W = 1.0 / sum(y / ctx.molar[n] for n, y in Y.items())
            ctx.W, ctx.Rgas = W, _thermo.R / W
            ctx.rho = p / (ctx.Rgas * T)
            ctx.Cp = sum(y * _thermo.cp(nasa(ctx.gases[n]), T) for n, y in Y.items())
            x = {n: y * W / ctx.molar[n] for n, y in Y.items()}
            ctx.mu = sum(xi * mu_of(ctx.gases[n], T) * math.sqrt(ctx.molar[n]) for n, xi in x.items()) / sum(xi * math.sqrt(ctx.molar[n]) for n, xi in x.items())
            ctx.Pr, ctx.gamma = 0.71, ctx.Cp / (ctx.Cp - ctx.Rgas) if ctx.Cp > ctx.Rgas else 1.4
        ctx.nu = ctx.mu / ctx.rho
    except (ValueError, ZeroDivisionError, KeyError, OverflowError):
        pass


def transport(g):
    if g['gas'] in _thermo.GASES:
        return _thermo.sutherland(g['gas'])
    return float(g['mu']) * (300.0 + 110.4) / 300.0 ** 1.5, 110.4        # (the viscosity given holds at 300 K)


def mu_of(g, T):
    As, Ts = transport(g)
    return As * math.sqrt(T) / (1 + Ts / T)


def nasa(g):
    return _thermo.GASES[g['gas']] if g['gas'] in _thermo.GASES else _thermo.constant_gas(float(g['W']), float(g['hf']), float(g['Cp']))


def roles(ctx):
    return ['wall', 'velocityInlet', 'massFlowInlet', 'totalPressureInlet', 'pressureOutlet', 'symmetry']


# ---------------------------------------------------------------------- form --
def boundary_fields(ctx, role, fields):
    v = ctx.px('species')
    if v['gravityOn']:
        fields = buoyant.boundary_fields(ctx, role, fields)
    if role in ('velocityInlet', 'massFlowInlet', 'totalPressureInlet'):
        fields = fields + [S.F('mix', 'Inlet composition', 'text', v['mix'], None, mix_help(v))]
    elif role == 'pressureOutlet':
        fields = fields + [S.F('mix', 'Backflow composition', 'text', v['mix'], None, mix_help(v))]
    return fields


def mix_help(v):
    return 'Species and their %s fractions, as in: CH4 0.1, air 0.9. Air is oxygen and nitrogen; the remainder to 1 is the main (inert) species.' % ('mole (volume)' if v['basis'] == 'mole' else 'mass')


def sections(ctx, sections):
    v = ctx.px('species')
    f = lambda key, label, type, **kw: S._field('px.species.' + key, label, type, v[key], **kw)        # noqa: E731
    physics, fluid, start = S.section(sections, 'physics'), S.section(sections, 'fluid'), S.section(sections, 'initial')
    S.drop_fields(physics, 'physics.densityLaw', 'physics.transonic')
    S.drop_fields(start, 'initial.potentialFlow')
    S.drop_fields(fluid, *_thermo.FLUID_FIELDS)
    liquid, mechanism = v['phase'] == 'liquid', v['chemistry'] == 'chemkin'
    physics['fields'].append(f('gravityOn', 'Gravity', 'bool', help='Buoyancy due to density differences: required for leaks, fires and low-speed flames.'))
    if v['gravityOn']:
        physics['fields'].append(f('gravity', 'Gravity vector', 'vector', unit='m/s2', help='0 0 -9.81 when z points up.'))
    fields = [f('phase', 'Mixture type', 'choice', options=[['gas', 'Gas mixture (perfect gas)'], ['liquid', 'Miscible liquids (constant density per species)']],
                help='Gases: each with its molar mass, temperature-dependent heat capacity and viscosity. Liquids: salt and fresh water, dye, sludge.')]
    known = _thermo.gas_options()
    options = [[n, n] for n in ctx.species]
    if mechanism:
        fields.append(S._field(None, 'Species in the mechanism file', 'info', '%d: %s' % (len(ctx.species), ', '.join(ctx.species[:30]) + (' ...' if len(ctx.species) > 30 else '')) if chemkin(ctx, v)
                               else 'the file cannot be read yet (see Reactions)'))
    else:
        for row, g in S.px.rows(ctx, 'species', 'gases'):
            g = S.merge(gas_row(''), g)
            r = lambda key, label, type, **kw: S._field('px.species.gases.%s.%s' % (row, key), label, type, g[key], **kw)       # noqa: E731, B023
            listed = g['gas'] in _thermo.GASES and not liquid
            fields.append(S.px.row_head(S._field, 'species', 'gases', row, _thermo.label(g['name']) if listed else g['name'] + (' (user-defined)' if not liquid else '')))
            if listed:
                gas = _thermo.GASES[g['gas']]
                fields.append(S._field(None, 'Library data', 'info', 'molar mass %.4g kg/kmol, heat capacity %.4g J/(kg K) at 300 K, heat of formation %.4g MJ/kg'
                                       % (gas['W'], _thermo.cp(gas, 300.0), round(_thermo.enthalpy(gas, 298.15) / 1e6, 3))))
            else:
                fields.append(r('name', 'Name', 'text', help='Letters and digits, starting with a letter: it is used in mixtures and reactions.'))
                if liquid:
                    fields.append(r('rho', 'Density', 'number', unit='kg/m3', min=0, help='Of the pure liquid: fresh water 998, sea water 1025.'))
                fields += [r('W', 'Molar mass', 'number', unit='kg/kmol', min=0, help='Water 18, nitrogen 28.' + (' For liquids used only for mole fractions.' if liquid else '')),
                           r('Cp', 'Heat capacity', 'number', unit='J/(kg K)', min=0, help='Independent of temperature. Water 4182, air 1005.'),
                           r('mu', 'Viscosity%s' % ('' if liquid else ' at 300 K'), 'number', unit='Pa s', min=0, help='Water 0.001, air 1.8e-5.' + ('' if liquid else ' Increases with temperature according to Sutherland\'s law.'))]
                fields.append(r('Pr', 'Prandtl number', 'number', min=0, help='Viscosity x heat capacity / thermal conductivity. Water 7.') if liquid
                              else r('hf', 'Heat of formation', 'number', unit='J/kg', help='The difference between reactants and products is the heat of reaction. 0 without reactions.'))
            if v['diffusion'] == 'fickian':
                fields.append(r('D', 'Diffusion coefficient in the mixture', 'number', unit='m2/s', min=0,
                                help='Gases in air at 20 C, 1 atm: methane 2.1e-5, hydrogen 7e-5, carbon dioxide 1.6e-5, water vapour 2.4e-5. Salt in water 1.5e-9.'))
        fields.append(S.px.list_fields(S._field, 'species', 'gases', 'Add species', [] if liquid else known, 'Or a user-defined species.') if not liquid
                      else S.px.list_fields(S._field, 'species', 'gases', 'Add species', [[OWN, 'User-defined liquid']]))
        if not liquid:
            fields[-1]['options'] = known + [[OWN, 'User-defined gas']]
    fields += [S._field('px.species.main', 'Main (inert) species', 'choice', ctx.main, options=options, help='The most abundant species (nitrogen in air): not solved, but calculated as the remainder to 1.'),
               f('basis', 'Composition specified by', 'choice', options=[['mass', 'Mass fraction'], ['mole', 'Mole fraction (volume fraction for gases)']], help='Applies to all compositions of this setup. The results are mass fractions.')]
    S.insert_section(sections, 'fluid', {'id': 'species', 'title': 'Species', 'fields': fields})
    turb = ctx.turbulent
    spread = [f('diffusion', 'Diffusion model', 'choice', options=[['lewis', 'Unity Lewis number'], ['fickian', 'Diffusion coefficient per species']],
                help='Unity Lewis number is suitable for most gas flames and turbulent mixing. Coefficients: laminar mixing of gases with very different molar mass (hydrogen), and liquids.')]
    if v['diffusion'] == 'fickian' and not liquid:
        spread.append(f('law', 'Coefficient dependence', 'choice', options=[['constant', 'Constant'], ['gas', 'Proportional to T^1.75 / p']]))
        if v['law'] == 'gas':
            spread += [f('D0T', 'Reference temperature', 'number', unit='K', min=0, help='293.15 for the values listed in the help text.'), f('D0p', 'Reference pressure', 'number', unit='Pa', min=0, help='101325 for the values listed in the help text.')]
    if turb:
        spread += [f('Prt', 'Turbulent Prandtl number', 'number', min=0, help='0.85 near walls, 0.7 in jets.'), f('Sct', 'Turbulent Schmidt number', 'number', min=0, help='Typical: 0.7 (range 0.5 to 0.9). With unity Lewis number the turbulent Prandtl number applies to both.')]
    if not liquid:
        spread.append(f('inletFlux', 'Inlet composition applies to', 'choice', options=[['stream', 'Total species flux (convective and diffusive)'], ['plane', 'Fixed value at the inlet face']],
                        help='Total flux: the inflow of each species is exactly the mass flow times its mass fraction. Fixed value: diffusion adds to this, significantly at low inlet velocity (OpenFOAM\'s standard condition). For an exact fuel flow use a mass flow inlet: with a velocity inlet the flow depends on the local density, which changes with composition.'))
    S.insert_section(sections, 'species', {'id': 'spread', 'title': 'Species diffusion', 'fields': spread})
    S.insert_section(sections, 'spread', {'id': 'reactions', 'title': 'Reactions', 'fields': reaction_fields(ctx, v, f)})
    start['fields'].append(f('mix', 'Initial composition', 'text', help=mix_help(v)))
    for row, z in S.px.rows(ctx, 'species', 'zones'):
        z = S.merge(new_row(ctx, 'zones', None), z)
        path = 'px.species.zones.' + row
        start['fields'] += [S.px.row_head(S._field, 'species', 'zones', row, 'Specify initial region')] + _zones.fields(ctx, path, z, all_=False) \
            + [S._field(path + '.mix', 'Composition in the region', 'text', z['mix'], help=mix_help(v)),
               S._field(path + '.T', 'Temperature in the region', 'number', z['T'], unit='K', min=0, help='2000 K in a combustible mixture ignites the flame.')]
    start['fields'].append(S.px.list_fields(S._field, 'species', 'zones', 'Add a region with a different composition or temperature', [['zone', 'Initial region']],
                                            'A tube half filled with another gas, a spark (a hot sphere).'))


def reaction_fields(ctx, v, f):
    if v['phase'] == 'liquid':
        return [S._field(None, 'Reactions', 'info', 'for gases only')]
    out = [f('chemistry', 'Reactions', 'choice', options=[['none', 'None'], ['list', 'From list or user-defined'], ['chemkin', 'From CHEMKIN files']],
             help='CHEMKIN files: the reaction file and the thermodynamic file of a published mechanism (e.g. GRI 3.0).')]
    if v['chemistry'] == 'none':
        return out
    if v['chemistry'] == 'chemkin':
        out += [f('chemkin', 'Reaction file', 'text', help='The full path on this computer, with ELEMENTS, SPECIES and REACTIONS. OpenFOAM\'s tutorials have GRI 3.0: '
                                                           '/opt/openfoam14/tutorials/multicomponentFluid/SandiaD_LTS/chemkin/grimech30.dat'),
                f('chemkinThermo', 'Thermodynamic file', 'text', help='The full path: NASA polynomials of the species, thermo30.dat for GRI 3.0.')]
    else:
        for row, r in S.px.rows(ctx, 'species', 'reactions'):
            r = S.merge(new_row(ctx, 'reactions', None), r)
            g = lambda key, label, type, **kw: S._field('px.species.reactions.%s.%s' % (row, key), label, type, r[key], **kw)       # noqa: E731, B023
            out += [S.px.row_head(S._field, 'species', 'reactions', row, r['name']),
                    g('equation', 'Reaction', 'text', help='For example CH4 + 2O2 = CO2 + 2H2O. A reaction order different from the stoichiometric coefficient: O2^1.3.'),
                    g('A', 'Pre-exponential factor A', 'number', min=0, help='Of the rate A T^b exp(-Ta/T) times the concentrations in kmol/m3; units of kmol, m3 and s. From cm3 and mol: times 1000^(1 - sum of the exponents).'),
                    g('beta', 'Temperature exponent b', 'number', help='Often 0.'),
                    g('Ta', 'Activation temperature Ta', 'number', unit='K', help='Activation energy divided by the gas constant: 100 kJ/mol corresponds to 12027 K.'),
                    g('both', 'Reversible reaction', 'bool', help='The reverse rate is calculated from the equilibrium constant.')]
        out.append(S.px.list_fields(S._field, 'species', 'reactions', 'Add reaction', [[k, REACTIONS[k][0]] for k in REACTIONS] + [['typed', 'User-defined reaction']],
                                    'One-step reactions give the heat release and an approximate flame speed, but no intermediate species; the flame temperature is overpredicted by up to about 200 K.'))
    out += [f('combustion', 'Turbulence-chemistry interaction', 'choice', options=COMBUSTION, help='In turbulent flow the reaction rate is limited by subgrid mixing: use EDC or PaSR. Infinitely fast chemistry needs no kinetics: fuel and oxygen react as soon as they mix.'
                                                                                         '')]
    if v['combustion'] == 'PaSR':
        out.append(f('Cmix', 'Mixing constant', 'number', min=0, help='Default: 1; smaller values give faster mixing.'))
    if v['combustion'] == 'infinitelyFastChemistry':
        out.append(f('C', 'Infinitely fast chemistry constant C', 'number', min=0, help='Default: 5; the fraction of fuel and oxygen that reacts per time step is 1/C.'))
    else:
        out += [f('ode', 'Chemistry ODE solver', 'choice', options=ODE), f('relTol', 'Relative tolerance', 'number', min=0, help='Default: 1e-4. OpenFOAM\'s tutorials use 0.1, which is faster for established flames but can fail during ignition.'),
                f('absTol', 'Absolute tolerance', 'number', min=0, help='Default: 1e-10; use 1e-12 with radicals.')]
        if ctx.m['physics']['time'] == 'transient':
            out.append(f('follow', 'Limit time step by chemical time scale', 'bool', help='Reduces the time step during fast reactions, for ignition delay studies. A stationary flame runs about 10 times faster without it. Requires the automatic time step.'))
    return out


# --------------------------------------------------------------------- files --
def start(ctx, init):
    Y = mix(ctx, ctx.px('species')['mix'])
    init.update({n: float('%.8g' % Y.get(n, 0.0)) for n in ctx.written}, Ydefault=0.0)
    if ctx.px('species')['gravityOn']:
        buoyant.start(ctx, init)


def field_bc(ctx, field, patch, b, init):
    v = ctx.px('species')
    if field in ctx.written or field == 'Ydefault':
        y = 0.0 if field == 'Ydefault' else float('%.8g' % mix(ctx, b.get('mix') or v['mix']).get(field, 0.0))
        if b['role'] in ('velocityInlet', 'massFlowInlet'):
            if v['phase'] == 'gas' and v['inletFlux'] == 'stream':
                # (with the share fixed at the inlet itself, diffusion brings in more: at 0.02 m/s from the floor of a duct 1.7 times)
                return {'type': 'totalFlowRateAdvectiveDiffusive', 'massFluxFraction': y, 'value': S.uniform(y)}
            return {'type': 'fixedValue', 'value': S.uniform(y)}
        if b['role'] in ('pressureOutlet', 'totalPressureInlet'):
            return {'type': 'inletOutlet', 'inletValue': S.uniform(y), 'value': S.uniform(init[field])}
        return {'type': 'zeroGradient'}
    if v['gravityOn']:
        return buoyant.pressure_bc(ctx, field, b, init)


def still_fluid(ctx, b):
    """The mixture at rest outside an opening (buoyant.py)."""
    v = ctx.px('species')
    _, key, warm = buoyant.OPENINGS[b['role']]
    Y = mix(ctx, b.get('mix') or v['mix'])
    if v['phase'] == 'liquid':
        return 1.0 / sum(y / float(ctx.gases[n]['rho']) for n, y in Y.items()), False
    return float(b[key]) / (_thermo.R * sum(y / ctx.molar[n] for n, y in Y.items()) * float(b[warm])), True


def reacting(v):
    return v['chemistry'] != 'none' and v['phase'] == 'gas'


def change(ctx, name, body):
    v = ctx.px('species')
    if v['gravityOn']:
        buoyant.pressure_change(ctx, name, body)
    if name == 'constant/physicalProperties':
        for k in [k for k in body if k not in ('FoamFile',)]:
            del body[k]
        body.update(properties(ctx, v))
        if reacting(v) and v['combustion'] == 'infinitelyFastChemistry':
            body['fuel'] = fuel(ctx) or ctx.main
    elif name == 'system/fvSchemes':
        div = body['divSchemes']
        # (these multivariate schemes have no "bounded" form; the steady tutorial verticalChannelSteady takes upwind)
        div['div(phi,Yi_h)'] = ('Gauss upwind' if ctx.m['numerics']['accuracy'] == 'robust' or ctx.steady else 'Gauss limitedLinear 1')
        div.pop('div(phi,%s)' % ctx.energy, None)
    elif name == 'system/fvSolution':
        body['solvers']['"Yi.*"'] = {'solver': 'PBiCGStab', 'preconditioner': 'DILU', 'tolerance': 1e-10, 'relTol': 0.1 if ctx.steady else 0, 'minIter': 1}
        relax = body['relaxationFactors'].get('equations', {})
        if ctx.steady and ctx.species:
            relax['"(%s)"' % '|'.join(re.escape(n) for n in ctx.species)] = float(ctx.m['numerics'].get('relaxTurbulence', 0.7))
        control = body.get('PIMPLE', {})
        if ctx.steady and 'residualControl' in control:
            control['residualControl']['Yi'] = float(ctx.m['numerics']['residualTarget'])
        if (S.mesh_cells(ctx.case) or 1000) < 500:
            # (a vessel without flow is a few cells: too few for multigrid)
            for key in [k for k in ('p', 'p_rgh') if k in body['solvers']]:
                body['solvers'][key] = {'solver': 'PCG', 'preconditioner': 'DIC', 'tolerance': 1e-9, 'relTol': 0.01}
        if v['phase'] == 'liquid' and not ctx.fixes_pressure():
            control.update(S.held_level(ctx, 0.0 if v['gravityOn'] else ctx.p_file(ctx.m['initial']['p'])))
    elif name == 'system/fvConstraints':
        limit = body.get('limitTemperature')
        if limit and v['phase'] == 'gas' and ctx.gases:
            limit.update(min=150 if v['chemistry'] != 'chemkin' else 200, max=min([5000.0] + [_thermo.GASES[g['gas']]['T'][2] for g in ctx.gases.values() if g['gas'] in _thermo.GASES]))
        if v['phase'] == 'liquid':
            body.pop('limitPressure', None)
    elif name == 'system/controlDict':
        add = body.setdefault('functions', {})
        # (the solver's field functions: hottest place, mass of each species, heat of the reactions)
        add['Tmax'] = volume(ctx, ['T'], 'max')
        add['speciesMean'] = volume(ctx, ctx.written[:12], 'volAverage', weightField='rho')
        if reacting(v):
            lib = 'libreactionModels.so' if S.openfoam_version() != '13' else 'libcombustionModels.so'
            add['Qdot'] = {'type': 'Qdot', 'libs': S.Raw('libs            ("%s");' % lib), 'writeControl': 'writeTime', 'executeControl': 'timeStep', 'executeInterval': 1, 'log': False}
            add['heatReleased'] = volume(ctx, ['Qdot'], 'volIntegrate')
            if v['follow'] and ctx.m['physics']['time'] == 'transient' and v['combustion'] != 'infinitelyFastChemistry':
                add['stepOfReactions'] = {'type': 'adjustTimeStepToChemistry', 'libs': S.Raw('libs            ("libchemistryModel.so");')}


def volume(ctx, fields, operation, **more):
    out = dict({'type': 'volFieldValue', 'libs': S.Raw('libs            ("libfieldFunctionObjects.so");'), 'fields': list(fields), 'operation': operation, 'cellZone': 'all',
                'writeFields': False, 'writeControl': 'timeStep', 'writeInterval': 1, 'log': False}, **more)
    if ctx.fluid_region:
        out['region'] = ctx.fluid_region
    return out


def properties(ctx, v):
    if v['phase'] == 'liquid':
        body = {'thermoType': {'type': 'heRhoThermo', 'mixture': 'multicomponentMixture', 'transport': 'const', 'thermo': 'hConst', 'energy': 'sensibleInternalEnergy',
                               'equationOfState': 'rhoConst', 'specie': 'specie'}, 'species': words(ctx.species), 'defaultSpecie': ctx.main}
        for n, g in ctx.gases.items():
            body[n] = {'specie': {'molWeight': ctx.molar[n]}, 'equationOfState': {'rho': float(g['rho'])}, 'thermodynamics': {'Cp': float(g['Cp']), 'hf': 0},
                       'transport': {'mu': float(g['mu']), 'Pr': float(g['Pr'])}}
        return body
    body = {'thermoType': {'type': 'hePsiThermo', 'mixture': 'coefficientWilkeMulticomponentMixture', 'transport': 'sutherland', 'thermo': 'janaf', 'energy': 'sensibleEnthalpy',
                           'equationOfState': 'perfectGas', 'specie': 'specie'}, 'defaultSpecie': ctx.main}
    if v['chemistry'] == 'chemkin':
        body['mechanism'] = S.Raw('#include "thermo.mechanism"')         # (made by chemkinToFoam before the first step, with the list of species)
        return body
    body['species'] = words(ctx.species)
    for n, g in ctx.gases.items():
        body[n] = _thermo.janaf_entry(n, nasa(g), transport(g))
    return body


def fuel(ctx):
    """What burns in the one reaction of "mixed is burnt": the first thing named in it that is not oxygen."""
    for _, r in S.px.rows(ctx, 'species', 'reactions'):
        try:
            left = [n for n in balance(str(r.get('equation')).split('=')[0] + '=' + str(r.get('equation')).split('=')[0], ctx.molar)[0] if n not in ('O2', 'N2')]
            return left[0] if left else None
        except ValueError:
            pass


def words(names):
    return '(%s)' % ' '.join(names)


def reaction_dict(ctx, rows):
    out = {}
    for i, (_, r) in enumerate(rows):
        r = S.merge(new_row(ctx, 'reactions', None), r)
        out['reaction%d' % (i + 1)] = {'type': 'reversibleArrhenius' if r['both'] else 'irreversibleArrhenius', 'reaction': '"%s"' % str(r['equation']).replace('"', ''),
                                       'A': float(r['A']), 'beta': float(r['beta']), 'Ta': float(r['Ta'])}
    return out


def files(ctx, files):
    v = ctx.px('species')
    new = S.openfoam_version() != '13'
    sub = '' if new else 'Coeffs'
    if v['gravityOn']:
        buoyant.pressure_files(ctx, files, v['gravity'])
    files['constant/thermophysicalTransport'] = S.foam_file('dictionary', 'constant', 'thermophysicalTransport', spreading(ctx, v))
    react = reacting(v)
    rows = S.px.rows(ctx, 'species', 'reactions') if v['chemistry'] == 'list' else []
    model = v['combustion'] if react else 'none'
    what = {'reactionModel' if new else 'combustionModel': model}
    if model == 'EDC':
        what['EDC' + sub] = {'version': 'v2005'}
    elif model == 'PaSR':
        what['PaSR' + sub] = {'Cmix': float(v['Cmix'])}
    elif model == 'infinitelyFastChemistry':
        what[model + sub] = {'semiImplicit': False, 'C': float(v['C'])}
        for r in reaction_dict(ctx, rows[:1]).values():
            what['reaction'] = {'reaction': r['reaction']}
    name = 'reactionProperties' if new else 'combustionProperties'
    files['constant/' + name] = S.foam_file('dictionary', 'constant', name, what)
    if react and model != 'infinitelyFastChemistry':
        solver = {'solver': v['ode'], 'absTol': float(v['absTol']), 'relTol': float(v['relTol'])}
        if v['ode'] != 'seulex':
            solver['maxScale'] = 4
        body = {'chemistry': 'on', 'initialChemicalTimeStep': FIRST, 'maxChemicalTimeStep': FIRST}      # (the longest first step of a time step, not of all)
        body.update({'ode': solver} if new else {'chemistryType': {'solver': 'ode'}, 'odeCoeffs': solver})
        if v['chemistry'] == 'chemkin':
            body['mechanism'] = S.Raw('#include "reactions.mechanism"')
            files['constant/transport.mechanism'] = S.foam_file('dictionary', 'constant', 'transport.mechanism', dict(
                [('".*"', {'transport': {'As': 1.512e-06, 'Ts': 120.0}})] + [('"%s"' % n, {'transport': dict(zip(('As', 'Ts'), (float('%.6g' % x) for x in _thermo.sutherland(n))))})
                                                                               for n in ctx.species if n in _thermo.SUTHERLAND]))
        else:
            body['reactions'] = reaction_dict(ctx, rows)
        files['constant/chemistryProperties'] = S.foam_file('dictionary', 'constant', 'chemistryProperties', body)
    zones = {}
    for i, (_, z) in enumerate(S.px.rows(ctx, 'species', 'zones')):
        z = S.merge(new_row(ctx, 'zones', None), z)
        Y = mix(ctx, z['mix'])
        values = {n: float('%.8g' % Y.get(n, 0.0)) for n in ctx.written}
        values['T'] = float(z['T'])
        made = _zones.shape(z) or {'type': 'lookup', 'name': z['shape'][len('zone_'):], 'zoneType': 'cell'}
        zones['part%d' % (i + 1)] = dict(made, values=values)
    if zones:
        files['system/setFieldsDict.species'] = S.foam_file('dictionary', 'system', 'setFieldsDict.species', {'zones': zones})


def commands(ctx):
    v, out = ctx.px('species'), []
    region = ' -region %s' % ctx.fluid_region if ctx.fluid_region else ''
    if v['chemistry'] == 'chemkin' and reacting(v):
        folder = 'constant/' + (ctx.fluid_region + '/' if ctx.fluid_region else '')
        out.append(('chemkinToFoam %s %s %stransport.mechanism %sreactions.mechanism %sthermo.mechanism' % (shlex.quote(v['chemkin']), shlex.quote(v['chemkinThermo'] or v['chemkin']), folder, folder, folder),
                    'reading the CHEMKIN files'))
    if S.px.rows(ctx, 'species', 'zones'):
        out.append(('setFields%s -dict system/%ssetFieldsDict.species' % (region, ctx.fluid_region + '/' if ctx.fluid_region else ''), 'initialising the composition'))
    return out


def spreading(ctx, v):
    D = {}
    for n, g in ctx.gases.items():
        d = float(g['D'])
        if v['law'] == 'gas' and v['phase'] == 'gas':
            T0, p0 = float(v['D0T']), float(v['D0p'])
            P = [10.0 ** (2 + i * 0.02) for i in range(301)]                                  # 1e2 to 1e8 Pa in steps of 5 %
            T = [100.0 * 1.03 ** i for i in range(135)]                                         # 100 to 5250 K in steps of 3 %
            pairs = lambda xs, fn: '((%s))' % ') ('.join('%.6g %.6g' % (x, fn(x)) for x in xs)  # noqa: E731
            D[n] = {'type': 'product', 'value1': S.Raw('value1          table %s;' % pairs(P, lambda p: p0 / p)),
                    'value2': S.Raw('value2          table %s;' % pairs(T, lambda t: d * (t / T0) ** 1.75))}
        else:
            D[n] = d
    given = {'mixtureDiffusionCoefficients': True, 'Dm': D}
    if not ctx.turbulent:
        if v['diffusion'] == 'lewis':
            return {'laminar': {'model': 'unityLewisFourier'}}
        return {'laminar': dict({'model': 'FickianFourier'}, **given)}
    kind = 'LES' if ctx.turb['kind'] == 'LES' else 'RAS'
    if v['diffusion'] == 'fickian':
        return {kind: dict({'model': 'FickianEddyDiffusivity', 'Prt': float(v['Prt']), 'Sct': float(v['Sct'])}, **given)}
    if v['phase'] == 'liquid' or abs(float(v['Sct']) - float(v['Prt'])) < 1e-9:
        return {kind: {'model': 'unityLewisEddyDiffusivity', 'Prt': float(v['Prt'])}}
    return {kind: {'model': 'nonUnityLewisEddyDiffusivity', 'Prt': float(v['Prt']), 'Sct': float(v['Sct'])}}


# --------------------------------------------------------------- what is wrong --
def changed(case, model, path, value):
    if path == 'px.species.gravityOn':
        # (a plain steady run of a duct open at both ends with the usual relaxation failed within 25 iterations)
        buoyant.settle(model, bool(value))
    if path == 'px.species.reactions' and value in REACTIONS:
        # a reaction of the list brings the gases it lacks
        ctx = S.Ctx(case, model)
        if ctx.px('species')['phase'] == 'gas':
            have = {g['name'] for _, g in S.px.rows(ctx, 'species', 'gases')}
            for name in balance(REACTIONS[value][1], {})[0]:
                if name not in have and name in _thermo.GASES:
                    new = S.px.row_edit(case, model, 'species', 'gases', 'add', kind=name)
                    model['px'] = new['px']
                    have.add(name)


def balance(equation, molar):
    """(species named, relative difference of the mass on both sides) of a reaction text."""
    sides = re.split(r'\s*=\s*', str(equation).replace('^', ' ^ ').strip())
    if len(sides) != 2 or not all(sides):
        raise ValueError('one = between reactants and products is expected')
    names, mass = [], []
    for side in sides:
        total = 0.0
        for term in side.split(' + ') if ' + ' in side else side.split('+'):
            m = re.match(r'^\s*([\d.]*)\s*([A-Za-z][\w()*-]*?)\s*(?:\^\s*([\d.]+))?\s*$', term)
            if not m:
                raise ValueError('"%s" is not understood' % term.strip())
            names.append(m.group(2))
            total += float(m.group(1) or 1) * molar.get(m.group(2), float('nan'))
        mass.append(total)
    return names, abs(mass[0] - mass[1]) / max(mass[0], 1e-30)


def problems(ctx, roles, add):
    v = ctx.px('species')
    names = [g.get('name') for _, g in S.px.rows(ctx, 'species', 'gases')]
    if not ctx.species:
        add('error', 'px.species.gases', 'no species defined: add at least one')
    if v['gravityOn'] and ctx.species:
        buoyant.opening_problems(ctx, roles, add, v['gravity'])
    if ctx.steady and not v['gravityOn'] and not ctx.fixes_pressure():
        # (heat and shares then drift with the small errors of the mass balance: a 10 cm box between 300 and 320 K went to 338 K)
        add('warning', 'physics.time', 'a closed vessel without gravity has no steady flow: use a transient run (or enable gravity)')
    for row, g in S.px.rows(ctx, 'species', 'gases') if v['chemistry'] != 'chemkin' else []:
        g = S.merge(gas_row(''), g)
        path = 'px.species.gases.%s.' % row
        if not re.match(r'^[A-Za-z][A-Za-z0-9]*$', str(g['name'] or '')) or g['name'] in ('T', 'U', 'p', 'k', 'epsilon', 'omega', 'G', 'air', 'all', 'none', 'a', 'h', 'e', 'rho'):
            add('error', path + 'name', '"%s" is not a valid species name: use letters and digits, and not the name of another field (T, U, p, k, G ...)' % g['name'])
        if names.count(g['name']) > 1:
            add('error', path + 'name', 'the species %s is listed twice' % g['name'])
        if g['gas'] not in _thermo.GASES or v['phase'] == 'liquid':
            low = [k for k in ('W', 'Cp', 'mu') + (('rho', 'Pr') if v['phase'] == 'liquid' else ()) if float(g[k]) <= 0]
            if low:
                add('error', path + low[0], '%s: the values must be above zero' % g['name'])
            if v['phase'] == 'gas' and float(g['W']) > 0 and float(g['Cp']) <= _thermo.R / float(g['W']):
                add('error', path + 'Cp', '%s: the heat capacity of a gas must exceed R/W = %.4g J/(kg K)' % (g['name'], _thermo.R / float(g['W'])))
    texts = [('px.species.mix', 'the initial composition', v['mix'])]
    for row, z in S.px.rows(ctx, 'species', 'zones'):
        z = S.merge(new_row(ctx, 'zones', None), z)
        texts.append(('px.species.zones.%s.mix' % row, 'the composition in an initial region', z['mix']))
        _zones.problems(ctx, z, 'px.species.zones.' + row, 'the initial region', add)
    for p in ctx.patches:
        if roles[p['name']] in ('velocityInlet', 'massFlowInlet', 'totalPressureInlet', 'pressureOutlet'):
            texts.append(('boundaries.%s.mix' % p['name'], p['name'], S.bvalues(ctx, p).get('mix') or v['mix']))
    for path, what, text in texts:
        try:
            parse_mix(text, ctx.molar, v['basis'], ctx.main)
        except ValueError as e:
            add('error', path, '%s: %s' % (what, e))
    if v['diffusion'] == 'fickian' and v['chemistry'] == 'chemkin':
        add('warning', 'px.species.diffusion', 'all species of the mechanism have the same diffusion coefficient (2e-5 m2/s): use unity Lewis number')
    if not reacting(v):
        return
    turbulent = ctx.turbulent
    if v['chemistry'] == 'chemkin':
        try:
            if not v['chemkin']:
                raise ValueError('no reaction file is specified')
            listed = chemkin_species(v['chemkin'])
            Path(v['chemkinThermo'] or v['chemkin']).stat()
            if '"' in v['chemkin'] + v['chemkinThermo'] or '$' in v['chemkin'] + v['chemkinThermo'] or '`' in v['chemkin'] + v['chemkinThermo']:
                raise ValueError('a path without quotes and $ is expected')
            unknown = [n for n in listed if n not in _thermo.GASES]
            if unknown and v['basis'] == 'mole':
                add('warning', 'px.species.basis', 'the molar mass of %s is unknown (28 is used to convert mole fractions): specify mass fractions' % ', '.join(unknown[:5]))
        except OSError as e:
            add('error', 'px.species.chemkin', 'the CHEMKIN file cannot be read: %s' % (e.strerror or e))
        except ValueError as e:
            add('error', 'px.species.chemkin', 'CHEMKIN: %s' % e)
    else:
        rows = S.px.rows(ctx, 'species', 'reactions')
        if not rows:
            add('error', 'px.species.chemistry', 'no reaction is defined: add one')
        if len(rows) > 1 and v['combustion'] == 'infinitelyFastChemistry':
            add('error', 'px.species.combustion', 'infinitely fast chemistry supports one reaction only, %d are defined' % len(rows))
        for row, r in rows:
            r = S.merge(new_row(ctx, 'reactions', None), r)
            path = 'px.species.reactions.%s.equation' % row
            try:
                used, off = balance(r['equation'], ctx.molar)
                missing = [n for n in used if n not in ctx.gases]
                if missing:
                    add('error', path, '%s: %s is not in the species list: add it under Species' % (r['equation'], ', '.join(dict.fromkeys(missing))))
                elif off > 0.002:
                    add('warning', path, '%s: the mass of reactants and products differs by %.1f %%: the reaction is not balanced' % (r['equation'], 100 * off))
            except ValueError as e:
                add('error', path, '%s: %s' % (r['equation'], e))
    if v['combustion'] in ('EDC', 'PaSR') and not turbulent:
        add('error', 'px.species.combustion', 'this combustion model takes its mixing time scale from the turbulence model: select one, or use laminar finite-rate')
    if v['combustion'] == 'laminar' and turbulent:
        add('warning', 'px.species.combustion', 'laminar finite-rate in turbulent flow: valid only on a mesh that resolves the flame (0.1 mm); normally EDC or PaSR is used')
    if v['combustion'] == 'PaSR' and v['chemistry'] == 'list' and 0 < len(S.px.rows(ctx, 'species', 'reactions')) < 4:
        # (its share tc / (tc + mixing time) is taken of what burnt within the time step, and tc of a one-step reaction is 1e-6 s)
        add('warning', 'px.species.combustion', 'PaSR with a one-step reaction gives almost no combustion: use it with a CHEMKIN mechanism; for one-step reactions use EDC or infinitely fast chemistry')
    if ctx.steady and v['combustion'] != 'infinitelyFastChemistry':
        add('warning', 'physics.time', 'flames with finite-rate chemistry rarely converge with the standard steady solver: use pseudo-time marching or a transient run')
    hot = [float(ctx.m['initial']['T'])] + [float(S.merge(new_row(ctx, 'zones', None), z)['T']) for _, z in S.px.rows(ctx, 'species', 'zones')]
    if max(hot) < 750 and v['combustion'] != 'infinitelyFastChemistry' and not any(m is not ctx.physics and getattr(m, 'ADDITION', ('',))[0] == 'porous' for m in ctx.active):
        add('warning', 'px.species.zones', 'there is no ignition source: the initial temperature is %g K. Use a high initial temperature (2000 K), or add a hot region under Initial conditions' % max(hot))


# ------------------------------------------------------------------- results --
def monitor_fields(ctx, kind, options):
    return options + [[n, 'Mass fraction of ' + n] for n in ctx.written[:20]]


def monitors(ctx, case, thin):
    v = ctx.px('species')
    out = []
    rows = thin(fl.history(ctx, case, 'Tmax', 'volFieldValue.dat'))
    if rows:
        out.append({'id': 'species_Tmax', 'name': 'Maximum temperature', 'kind': 'volume', 'quantity': 'temperature', 'unit': 'K', 'what': 'over the fluid volume',
                    'series': [{'name': 'highest', 'time': [r[0] for r in rows], 'y': [r[1] for r in rows]}]})
    rows = thin(fl.history(ctx, case, 'speciesMean', 'volFieldValue.dat'))
    if rows:
        out.append({'id': 'species_mean', 'name': 'Mean mass fractions', 'kind': 'volume', 'quantity': 'mass fraction', 'unit': '-', 'what': 'mass-weighted average',
                    'series': [{'name': n, 'time': [r[0] for r in rows], 'y': [r[i + 1] for r in rows]} for i, n in enumerate(ctx.written[:12]) if len(rows[0]) > i + 1]})
    rows = thin(fl.history(ctx, case, 'heatReleased', 'volFieldValue.dat')) if reacting(v) else []
    if rows:
        out.append({'id': 'species_heat', 'name': 'Heat release rate', 'kind': 'volume', 'quantity': 'power', 'unit': 'W', 'what': 'volume integral',
                    'series': [{'name': 'heat release rate', 'time': [r[0] for r in rows], 'y': [r[1] for r in rows]}]})
    return out


def results(ctx):
    out = {n: ('Mass fraction of %s' % _thermo.label(n), '-') for n in ctx.species}
    out['Qdot'] = ('Heat release rate', 'W/m3')
    if ctx.px('species')['gravityOn']:
        out.update(buoyant.results(ctx))
    return out


def switch(case, model, on):
    if on:
        model['physics']['transonic'] = False
        model['initial']['potentialFlow'] = False
    if ((model.get('px') or {}).get('species') or {}).get('gravityOn'):
        buoyant.settle(model, on)
