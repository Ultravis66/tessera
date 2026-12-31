# SPDX-License-Identifier: GPL-3.0-or-later
"""Properties of fluids for the modules beside this file: gases with their heat capacity by temperature, liquids, real
gases, polynomials and tables, written as OpenFOAM's thermophysical models.

OpenFOAM has a fixed list of combinations compiled in, and refuses to compile another one for the administrator (most
people here are). So a polynomial, a gas of constant pressure and a real gas are written as tables, which are in the list:
by temperature (icoTabulated) or by pressure and temperature (tabulated).

The heat capacities (NASA polynomials, gases.json) are those of the GRI 3.0 file that comes with OpenFOAM's SandiaD
tutorial."""
import json
import math
from pathlib import Path

import setup as S

R = 8314.46261815324                     # J/(kmol K)
TSTD = 298.15
GASES = json.loads((Path(__file__).parent / 'gases.json').read_text())

# common name, and Sutherland's law: viscosity mu0 (Pa s) at T0 (K), temperature S (K) (F.M. White, Viscous Fluid Flow, and
# the CRC handbook); the others take the constants of the GRI file of OpenFOAM's tutorials
NAMES = {'N2': 'Nitrogen', 'O2': 'Oxygen', 'CO2': 'Carbon dioxide', 'H2O': 'Water vapour', 'CH4': 'Methane', 'H2': 'Hydrogen',
         'AR': 'Argon', 'HE': 'Helium', 'CO': 'Carbon monoxide', 'C2H4': 'Ethylene', 'C2H6': 'Ethane', 'C3H8': 'Propane', 'C2H2': 'Acetylene',
         'NH3': 'Ammonia', 'NO': 'Nitric oxide', 'NO2': 'Nitrogen dioxide', 'CH3OH': 'Methanol vapour', 'CH2O': 'Formaldehyde',
         'OH': 'Hydroxyl (radical)', 'H': 'Hydrogen atom', 'O': 'Oxygen atom'}
SUTHERLAND = {'N2': (1.663e-5, 273, 107), 'O2': (1.919e-5, 273, 139), 'H2': (8.411e-6, 273, 97), 'CO2': (1.370e-5, 273, 222),
              'CO': (1.657e-5, 273, 136), 'AR': (2.125e-5, 273, 144), 'H2O': (1.12e-5, 350, 1064), 'HE': (1.865e-5, 273, 79.4),
              'CH4': (1.026e-5, 273, 198), 'C2H6': (8.6e-6, 273, 252), 'C3H8': (7.5e-6, 273, 290), 'C2H4': (9.4e-6, 273, 225),
              'C2H2': (9.6e-6, 273, 215), 'NH3': (9.2e-6, 273, 503), 'NO': (1.78e-5, 273, 128)}
# critical temperature (K), critical pressure (Pa), acentric factor
CRITICAL = {'CO2': (304.13, 7.377e6, 0.2239), 'N2': (126.19, 3.396e6, 0.0372), 'O2': (154.58, 5.043e6, 0.0222), 'CH4': (190.56, 4.599e6, 0.0114),
            'H2O': (647.1, 22.064e6, 0.3443), 'NH3': (405.4, 11.333e6, 0.256), 'C3H8': (369.8, 4.251e6, 0.1521), 'C2H6': (305.3, 4.872e6, 0.0995),
            'C2H4': (282.35, 5.042e6, 0.0866), 'H2': (33.15, 1.296e6, -0.219), 'AR': (150.69, 4.863e6, 0.0), 'CO': (132.86, 3.494e6, 0.0497)}
# the liquids of OpenFOAM's library: (name in the list, molar mass)
LIQUIDS = {'H2O': 'Water', 'C2H5OH': 'Ethanol', 'CH3OH': 'Methanol', 'C3H6O': 'Acetone', 'C7H16': 'Heptane', 'C8H18': 'Octane', 'C10H22': 'Decane',
           'C12H26': 'Dodecane', 'C6H6': 'Benzene', 'C7H8': 'Toluene', 'NH3': 'Ammonia (liquid)', 'N2': 'Nitrogen (liquid)', 'C3H8': 'Propane (liquid)',
           'nC3H8O': 'Propanol', 'iC3H8O': 'Isopropanol'}
# density, heat capacity, viscosity, conductivity near room temperature (what the form estimates y+ and the start with)
LIQUID_AT_293 = {'H2O': (998.0, 4182.0, 1.0e-3, 0.6)}


def label(name):
    return '%s (%s)' % (NAMES[name], name) if name in NAMES else name


def gas_options(first=()):
    names = [n for n in NAMES if n in GASES] + sorted(n for n in GASES if n not in NAMES)
    return [[n, label(n)] for n in list(first) + [n for n in names if n not in first]]


# ------------------------------------------------------------------- one gas --
def sutherland(name):
    """(As, Ts) of Sutherland's law As sqrt(T)/(1 + Ts/T)."""
    if name in SUTHERLAND:
        mu0, T0, s = SUTHERLAND[name]
        return mu0 * (T0 + s) / T0 ** 1.5, float(s)
    return 1.512e-06, 120.0


def constant_gas(W, hf, Cp):
    """NASA coefficients of a gas with one heat capacity (hf: heat of formation, J/kg at 298.15 K)."""
    r = R / W
    a = [Cp / r, 0.0, 0.0, 0.0, 0.0, (hf - Cp * TSTD) / r, 0.0]
    return {'W': W, 'T': [200.0, 1000.0, 6000.0], 'high': a, 'low': list(a)}


def cp(g, T):
    a = g['low'] if T < g['T'][1] else g['high']
    return R / g['W'] * sum(a[i] * T ** i for i in range(5))


def enthalpy(g, T):
    """Absolute enthalpy (with the heat of formation), J/kg."""
    a = g['low'] if T < g['T'][1] else g['high']
    return R / g['W'] * (a[5] + sum(a[i] * T ** (i + 1) / (i + 1) for i in range(5)))


def viscosity(name, T):
    As, Ts = sutherland(name)
    return As * math.sqrt(T) / (1 + Ts / T)


def eucken(g, mu, T):
    """Conductivity as OpenFOAM's Sutherland transport computes it (the modified Eucken law)."""
    cv = cp(g, T) - R / g['W']
    return mu * cv * (1.32 + 1.77 * (R / g['W']) / cv)


def janaf_entry(name, g, transport=None):
    As, Ts = transport or sutherland(name)
    out = {'specie': {'molWeight': g['W']},
           'thermodynamics': {'Tlow': min(200.0, g['T'][0]), 'Thigh': g['T'][2], 'Tcommon': g['T'][1],
                              'highCpCoeffs': numbers(g['high']), 'lowCpCoeffs': numbers(g['low'])},
           'transport': {'As': float('%.6g' % As), 'Ts': Ts}}
    if g.get('el'):
        out['elements'] = {k: int(n) for k, n in g['el'].items()}
    return out


def numbers(values):
    return '(%s)' % ' '.join('%.9g' % float(x) for x in values)


# ---------------------------------------------------------------- one material --
# the kinds offered under "Material"; which of them have a density that depends on the pressure
KINDS = [['gasJanaf', 'Gas from the library, temperature-dependent Cp and viscosity'],
         ['gasLevel', 'Gas at constant pressure: density depends on temperature only (low Mach number)'],
         ['liquid', 'Liquid from the library, temperature-dependent properties'],
         ['polynomial', 'Polynomials in temperature'],
         ['table', 'Table vs temperature'],
         ['real', 'Real gas (Peng-Robinson), pressure- and temperature-dependent']]
COMPRESSIBLE = ('gasJanaf', 'real')


def defaults():
    return {'material': 'gasJanaf', 'gas': 'air', 'liquid': 'H2O', 'pLevel': 101325.0, 'Tlow': 250.0, 'Thigh': 1000.0,
            'pLow': 1.0e4, 'pHigh': 1.0e6,
            # water between 5 and 95 C as an example of polynomials: density, heat capacity, viscosity, conductivity
            'rhoCoeffs': '760.6091 1.839962 -0.003515909', 'CpCoeffs': '4185', 'muCoeffs': '1.670584 -0.02442025 0.0001433293 -4.21679e-07 6.213625e-10 -3.666667e-13', 'kappaCoeffs': '-0.7368691 0.007355455 -9.545455e-06',
            'polyLow': 278.0, 'polyHigh': 368.0,
            'table': '280 999.9 4199 0.001433 0.574; 300 996.6 4181 0.000854 0.610; 320 989.4 4180 0.000577 0.640; 340 979.4 4189 0.000422 0.660; 360 967.2 4203 0.000326 0.674'}


AIR = {'N2': 0.767, 'O2': 0.233}                       # by mass


def gas_mix(shares):
    """One set of NASA coefficients for a mixture that keeps its composition ({gas: mass share})."""
    W = 1.0 / sum(y / GASES[n]['W'] for n, y in shares.items())
    x = {n: y * W / GASES[n]['W'] for n, y in shares.items()}
    out = {'W': W, 'T': [200.0, 1000.0, min(GASES[n]['T'][2] for n in shares)]}
    for part in ('high', 'low'):
        out[part] = [sum(x[n] * GASES[n][part][i] for n in shares) for i in range(7)]
    return out


def gas_of(name):
    """(NASA coefficients, (As, Ts)) of a gas of the list, or of air."""
    if name == 'air':
        return gas_mix(AIR), (1.4579e-06, 110.4)
    g = GASES[name]
    return g, sutherland(name)


def coeffs(text):
    out = [float(x) for x in str(text).replace(',', ' ').replace('(', ' ').replace(')', ' ').split()]
    if not out:
        raise ValueError('no numbers')
    return out


def poly(c, T):
    return sum(a * T ** i for i, a in enumerate(c))


def table_rows(text):
    """[(T, rho, Cp, mu, kappa)] from 'T rho Cp mu kappa; ...'."""
    rows = []
    for part in str(text).replace('\n', ';').split(';'):
        if part.strip():
            r = coeffs(part)
            if len(r) != 5:
                raise ValueError('five values per temperature are required: %s' % part.strip())
            rows.append(tuple(r))
    rows.sort()
    if len(rows) < 2 or any(a[0] == b[0] for a, b in zip(rows, rows[1:])):
        raise ValueError('at least two different temperatures are required')
    return rows


def ico_rows(v):
    """The rows (T, rho, Cp, mu, kappa) a material whose density follows the temperature only is written with."""
    kind = v['material']
    if kind == 'table':
        return table_rows(v['table'])
    if kind == 'polynomial':
        lo, hi = float(v['polyLow']), float(v['polyHigh'])
        c = [coeffs(v[k + 'Coeffs']) for k in ('rho', 'Cp', 'mu', 'kappa')]
        n = 60
        return [(T,) + tuple(poly(x, T) for x in c) for T in (lo + (hi - lo) * i / n for i in range(n + 1))]
    # a gas at one pressure
    lo, hi = float(v['Tlow']), float(v['Thigh'])
    g, (As, Ts) = gas_of(v['gas'])
    n = max(20, int(math.ceil(math.log(hi / lo) / math.log(1.01))))       # 1 % steps: the density between them to 1e-5
    out = []
    for i in range(n + 1):
        T = lo * (hi / lo) ** (i / n)
        mu = As * math.sqrt(T) / (1 + Ts / T)
        out.append((T, float(v['pLevel']) * g['W'] / (R * T), cp(g, T), mu, eucken(g, mu, T)))
    return out


def at(rows, T):
    """The properties at one temperature, straight between the rows (constant beyond the ends)."""
    if T <= rows[0][0]:
        return rows[0][1:]
    for a, b in zip(rows, rows[1:]):
        if T <= b[0]:
            f = (T - a[0]) / (b[0] - a[0])
            return tuple(x + f * (y - x) for x, y in zip(a[1:], b[1:]))
    return rows[-1][1:]


# ------------------------------------------------------------ Peng and Robinson --
def peng_robinson(name, p, T):
    """Density, enthalpy (absolute) and the heat capacities Cp and Cv of a gas: the largest root (the vapour)."""
    g, _ = gas_of(name)
    Tc, pc, w = CRITICAL[name]
    r = R / g['W']
    k = 0.37464 + 1.54226 * w - 0.26992 * w * w
    a0, b = 0.45724 * (r * Tc) ** 2 / pc, 0.0778 * r * Tc / pc
    s = 1 + k * (1 - math.sqrt(T / Tc))
    a = a0 * s * s
    da = -a0 * s * k / math.sqrt(T * Tc)
    d2a = a0 * k * (1 + k) / (2 * T * math.sqrt(T * Tc))
    A, B = a * p / (r * T) ** 2, b * p / (r * T)
    import numpy as np
    roots = np.roots([1.0, B - 1.0, A - 3 * B * B - 2 * B, B ** 3 + B * B - A * B])
    z = max(x.real for x in roots if abs(x.imag) < 1e-9 * max(1.0, abs(x.real)) and x.real > B)
    q = 2 * math.sqrt(2.0)
    L = math.log((z + (1 + math.sqrt(2)) * B) / (z + (1 - math.sqrt(2)) * B))
    h = enthalpy(g, T) + r * T * (z - 1) + (T * da - a) / (q * b) * L
    v = z * r * T / p
    dpdT = r / (v - b) - da / (v * v + 2 * b * v - b * b)
    dpdv = -r * T / (v - b) ** 2 + 2 * a * (v + b) / (v * v + 2 * b * v - b * b) ** 2
    cv = cp(g, T) - r + T * d2a / (q * b) * L
    return 1.0 / v, h, cv - T * dpdT ** 2 / dpdv, cv


def grid(v, nP=41, nT=61):
    lo, hi = (float(v['pLow']), float(v['Tlow'])), (float(v['pHigh']), float(v['Thigh']))
    return lo, hi, [lo[0] + (hi[0] - lo[0]) * i / (nP - 1) for i in range(nP)], [lo[1] + (hi[1] - lo[1]) * i / (nT - 1) for i in range(nT)]


def table2(lo, hi, P, T, f):
    rows = '\n                '.join('(%s)' % ' '.join('%.8g' % f(p, t) for t in T) for p in P)
    return {'low': '(%.9g %.9g)' % lo, 'high': '(%.9g %.9g)' % hi, 'values': '%d %d\n                (\n                %s\n                )' % (len(P), len(T), rows)}


# ---------------------------------------------------------------- what is written --
def body(v):
    """(thermoType, mixture) of physicalProperties for a material."""
    kind = v['material']
    pure = {'type': 'heRhoThermo', 'mixture': 'pureMixture'}
    if kind == 'gasJanaf':
        g, tr = gas_of(v['gas'])
        entry = janaf_entry(v['gas'], g, tr)
        entry.pop('elements', None)
        return dict(pure, transport='sutherland', thermo='janaf', equationOfState='perfectGas', specie='specie', energy='sensibleEnthalpy'), entry
    if kind == 'liquid':
        return dict(pure, properties='liquid', energy='sensibleEnthalpy'), {v['liquid']: S.Raw(v['liquid'] + ';')}
    if kind == 'real':
        lo, hi, P, T = grid(v)
        g, (As, Ts) = gas_of(v['gas'])
        have = {(p, t): peng_robinson(v['gas'], p, t) for p in P for t in T}
        mu = lambda p, t: As * math.sqrt(t) / (1 + Ts / t)                                     # noqa: E731
        h0 = enthalpy(g, TSTD)
        tab = lambda f: table2(lo, hi, P, T, f)                                                # noqa: E731
        return dict(pure, transport='tabulated', thermo='hTabulated', equationOfState='rhoTabulated', specie='specie', energy='sensibleEnthalpy'), {
            'specie': {'molWeight': g['W']}, 'equationOfState': {'rho': tab(lambda p, t: have[p, t][0])},
            'thermodynamics': {'hf': 0, 'sf': 0, 'hs': tab(lambda p, t: have[p, t][1] - h0), 'Cp': tab(lambda p, t: have[p, t][2]), 'Cv': tab(lambda p, t: have[p, t][3])},
            'transport': {'mu': tab(mu), 'kappa': tab(lambda p, t: eucken(g, mu(p, t), t))}}
    rows = ico_rows(v)
    # (beyond its ends OpenFOAM would stop: the last values go on)
    ends = ([(1.0,) + rows[0][1:]] if rows[0][0] > 1 else []) + rows + ([(1.0e4,) + rows[-1][1:]] if rows[-1][0] < 1.0e4 else [])

    def tab(i):
        return {'values': '(%s)' % ' '.join('(%.8g %.8g)' % (r[0], r[i]) for r in ends)}
    W = gas_of(v['gas'])[0]['W'] if kind == 'gasLevel' else 18.0
    return dict(pure, transport='icoTabulated', thermo='hIcoTabulated', equationOfState='icoTabulated', specie='specie', energy='sensibleEnthalpy'), {
        'specie': {'molWeight': W}, 'equationOfState': {'rho': tab(1)}, 'thermodynamics': {'hf': 0, 'sf': 0, 'Cp': tab(2)},
        'transport': {'mu': tab(3), 'kappa': tab(4)}}


def state(v, p, T):
    """(density, heat capacity, viscosity, conductivity, molar mass) at one state, or None where only OpenFOAM knows it."""
    kind = v['material']
    if kind == 'gasJanaf':
        g, (As, Ts) = gas_of(v['gas'])
        mu = As * math.sqrt(T) / (1 + Ts / T)
        return p * g['W'] / (R * T), cp(g, T), mu, eucken(g, mu, T), g['W']
    if kind == 'real':
        g, (As, Ts) = gas_of(v['gas'])
        mu = As * math.sqrt(T) / (1 + Ts / T)
        rho, _, c, _ = peng_robinson(v['gas'], p, T)
        return rho, c, mu, eucken(g, mu, T), g['W']
    if kind == 'liquid':
        have = LIQUID_AT_293.get(v['liquid'])
        return have + (18.0,) if have else (800.0, 2200.0, 1.0e-3, 0.15, 50.0)
    return at(ico_rows(v), T) + (gas_of(v['gas'])[0]['W'] if kind == 'gasLevel' else 18.0,)


def faults(v):
    """[(key, text)]: what cannot be written."""
    out = []
    kind = v['material']
    try:
        if kind == 'table':
            rows = table_rows(v['table'])
            if any(min(r) <= 0 for r in rows):
                out.append(('table', 'every value in the table must be above zero'))
        elif kind == 'polynomial':
            if not 0 < float(v['polyLow']) < float(v['polyHigh']):
                out.append(('polyHigh', 'the upper temperature limit of the polynomials must exceed the lower limit'))
            else:
                bad = [n for n, i in (('density', 1), ('heat capacity', 2), ('viscosity', 3), ('conductivity', 4)) if min(r[i] for r in ico_rows(v)) <= 0]
                if bad:
                    out.append(('polyHigh', 'the polynomial for the %s is zero or negative between %g and %g K' % (bad[0], v['polyLow'], v['polyHigh'])))
        elif kind in ('gasLevel', 'real'):
            if not 0 < float(v['Tlow']) < float(v['Thigh']):
                out.append(('Thigh', 'the upper temperature must exceed the lower one'))
            if kind == 'gasLevel' and float(v['pLevel']) <= 0:
                out.append(('pLevel', 'the pressure is absolute: it must be above zero'))
            if kind == 'real':
                if v['gas'] not in CRITICAL:
                    out.append(('gas', 'no real-gas data for this gas: choose one of ' + ', '.join(sorted(CRITICAL))))
                elif not 0 < float(v['pLow']) < float(v['pHigh']):
                    out.append(('pHigh', 'the upper pressure must exceed the lower one'))
                elif float(v['Tlow']) < CRITICAL[v['gas']][0] and float(v['pHigh']) > saturation(v['gas'], float(v['Tlow'])):
                    out.append(('Tlow', 'at %g K this gas condenses below the highest pressure of the table (about %.3g bar): the table covers the gas phase only'
                                % (float(v['Tlow']), saturation(v['gas'], float(v['Tlow'])) / 1e5)))
    except (ValueError, ZeroDivisionError, OverflowError) as e:
        out.append(('table' if kind == 'table' else 'rhoCoeffs', str(e)))
    return out


def saturation(name, T):
    """Vapour pressure from the acentric factor (Lee's law simplified: log10 p/pc = 7/3 (1 + w)(1 - Tc/T))."""
    Tc, pc, w = CRITICAL[name]
    return pc * 10 ** (7.0 / 3.0 * (1 + w) * (1 - Tc / T))


def fields(path, v):
    """The inputs of a material for the form (path: 'px.properties')."""
    f = lambda key, text, kind, **kw: S._field('%s.%s' % (path, key), text, kind, v[key], **kw)      # noqa: E731
    kind = v['material']
    out = [f('material', 'Material', 'choice', options=KINDS,
             help='Source of the density, specific heat, viscosity and thermal conductivity. Use a gas at constant pressure for low-Mach flow with large temperature differences, and the full gas law where the pressure varies by more than a few percent.'
                  '')]
    if kind in ('gasJanaf', 'gasLevel'):
        out.append(f('gas', 'Gas', 'choice', options=[['air', 'Air']] + gas_options(),
                     help='Heat capacity from the NASA polynomials (200 to 3500 K), viscosity from Sutherland\'s law, conductivity from both (Eucken).'))
    if kind == 'real':
        out.append(f('gas', 'Gas', 'choice', options=[['', 'choose']] * (v['gas'] not in CRITICAL) + [[n, label(n)] for n in CRITICAL],
                     help='Peng-Robinson: density and heat capacity of a gas at high pressure. The viscosity is the low-pressure value.'))
    if kind == 'gasLevel':
        out.append(f('pLevel', 'Pressure', 'number', unit='Pa abs', min=0, help='Reference pressure at which the density is evaluated. Atmospheric: 101325.'))
    if kind in ('gasLevel', 'real'):
        out += [f('Tlow', 'Minimum temperature', 'number', unit='K', min=0, help='Lower limit of the property table: slightly below the lowest temperature in the domain.'),
                f('Thigh', 'Maximum temperature', 'number', unit='K', min=0, help='Upper limit of the property table: slightly above the highest temperature in the domain.')]
    if kind == 'real':
        out += [f('pLow', 'Minimum pressure', 'number', unit='Pa abs', min=0, help='Lower limit of the property table: well below the lowest pressure in the flow (the run stops outside the table).'),
                f('pHigh', 'Maximum pressure', 'number', unit='Pa abs', min=0, help='Upper limit of the property table: well above the highest pressure in the flow.')]
    if kind == 'liquid':
        out.append(f('liquid', 'Liquid', 'choice', options=[[k, x] for k, x in LIQUIDS.items()], help='OpenFOAM\'s built-in liquid property library.'))
    if kind == 'polynomial':
        what = 'Coefficients a0 a1 a2 ... of a0 + a1 T + a2 T^2 + ..., T in kelvin, up to eight. A single value: constant.'
        out += [f('rhoCoeffs', 'Density (kg/m3)', 'text', help=what), f('CpCoeffs', 'Heat capacity (J/(kg K))', 'text', help=what),
                f('muCoeffs', 'Viscosity (Pa s)', 'text', help=what), f('kappaCoeffs', 'Thermal conductivity (W/(m K))', 'text', help=what),
                f('polyLow', 'Valid from', 'number', unit='K', min=0, help='Below this temperature the properties are held at their values here.'),
                f('polyHigh', 'Valid to', 'number', unit='K', min=0, help='Above this temperature the properties are held at their values here.')]
    if kind == 'table':
        out.append(f('table', 'Table', 'text', help='Five values per temperature: T (K), density (kg/m3), heat capacity (J/(kg K)), viscosity (Pa s), '
                                                    'conductivity (W/(m K)); rows separated by semicolons. Linear interpolation.'))
    return out


def take_over(ctx, v):
    """Put the properties at the starting state into the context: what y+, turbulence and the density estimates are made
    of. A material that cannot be worked out keeps what is there (faults() says what is wrong with it)."""
    try:
        rho, c, mu, kappa, W = state(v, max(float(ctx.m['initial']['p']), 1.0), float(ctx.m['initial']['T']))
        if min(rho, c, mu, kappa) <= 0:
            return
    except (ValueError, ZeroDivisionError, OverflowError, KeyError):
        return
    ctx.rho, ctx.Cp, ctx.mu, ctx.nu, ctx.Pr, ctx.W = rho, c, mu, mu / rho, mu * c / kappa, W
    ctx.Rgas = R / W
    ctx.gamma = c / (c - ctx.Rgas) if v['material'] in COMPRESSIBLE and c > ctx.Rgas else 1.0001
    ctx.energy, ctx.liquid = 'h', False


FLUID_FIELDS = ('physics.fluid', 'physics.molWeight', 'physics.Cp', 'physics.viscosityLaw', 'physics.mu', 'physics.Pr', 'physics.rho')
