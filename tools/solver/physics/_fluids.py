# SPDX-License-Identifier: GPL-3.0-or-later
"""What the modules with a free surface share (a helper: neither a flow nor an addition).

    NAMED, PRESETS          fluids by name, with their properties at 20 C and 1 atm
    saturation, tension     vapour pressure and surface tension of the liquids OpenFOAM's library knows, by temperature
    law_*                   the property laws of a compressible fluid: form fields, file, density, speed of sound
    region_*                parts of the domain filled with one fluid at the start (setFields zones)
    contact_angle, table    pieces of dictionaries
"""
import math
from pathlib import Path

import numpy as np

import setup as S

R = S.R_UNIVERSAL                   # J/(kmol K)
P0, T0 = 101325.0, 293.15

# rho kg/m3, mu Pa s, Cp J/(kg K), Pr, c speed of sound m/s, W kg/kmol; gas: a gas (its density follows from p and T)
NAMED = {
    'water': {'label': 'Water', 'rho': 998.2, 'mu': 1.002e-3, 'Cp': 4182.0, 'Pr': 7.0, 'c': 1482.0, 'W': 18.015, 'liquid': 'H2O'},
    'seawater': {'label': 'Sea water', 'rho': 1025.0, 'mu': 1.08e-3, 'Cp': 3990.0, 'Pr': 7.2, 'c': 1522.0, 'W': 18.4, 'liquid': 'H2O'},
    'oil': {'label': 'Light machine oil', 'rho': 870.0, 'mu': 0.03, 'Cp': 1900.0, 'Pr': 430.0, 'c': 1450.0, 'W': 300.0},
    'petrol': {'label': 'Gasoline/petrol (iso-octane)', 'rho': 702.0, 'mu': 5.4e-4, 'Cp': 2220.0, 'Pr': 9.0, 'c': 1170.0, 'W': 114.23, 'liquid': 'C8H18'},
    'ethanol': {'label': 'Ethanol', 'rho': 789.0, 'mu': 1.2e-3, 'Cp': 2440.0, 'Pr': 17.0, 'c': 1160.0, 'W': 46.069, 'liquid': 'C2H5OH'},
    'glycerine': {'label': 'Glycerine', 'rho': 1261.0, 'mu': 1.41, 'Cp': 2400.0, 'Pr': 12000.0, 'c': 1920.0, 'W': 92.09},
    'mercury': {'label': 'Mercury', 'rho': 13546.0, 'mu': 1.526e-3, 'Cp': 139.0, 'Pr': 0.025, 'c': 1451.0, 'W': 200.59},
    'air': {'label': 'Air', 'rho': 1.204, 'mu': 1.81e-5, 'Cp': 1005.0, 'Pr': 0.71, 'c': 343.0, 'W': 28.964, 'gas': True},
    'helium': {'label': 'Helium', 'rho': 0.1664, 'mu': 1.96e-5, 'Cp': 5193.0, 'Pr': 0.67, 'c': 1007.0, 'W': 4.0026, 'gas': True},
    'hydrogen': {'label': 'Hydrogen', 'rho': 0.0838, 'mu': 8.8e-6, 'Cp': 14300.0, 'Pr': 0.70, 'c': 1310.0, 'W': 2.016, 'gas': True},
    'co2': {'label': 'Carbon dioxide', 'rho': 1.842, 'mu': 1.47e-5, 'Cp': 844.0, 'Pr': 0.77, 'c': 267.0, 'W': 44.01, 'gas': True},
    'methane': {'label': 'Methane', 'rho': 0.668, 'mu': 1.10e-5, 'Cp': 2220.0, 'Pr': 0.72, 'c': 446.0, 'W': 16.043, 'gas': True},
    # (steam in balance with water at 20 C: what fills a cavity in cold water)
    'vapour': {'label': 'Water vapour (20 C)', 'rho': 0.0173, 'mu': 9.7e-6, 'Cp': 1860.0, 'Pr': 1.0, 'c': 423.0, 'W': 18.015, 'gas': True},
}


def presets():
    return [[k, v['label']] for k, v in NAMED.items()] + [['custom', 'Custom']]


# --------------------------------------------- vapour pressure, surface tension --
# OpenFOAM's own library (thermophysicalProperties/liquidProperties, 14): the vapour pressure exp(a + b/T + c ln T + d T^e)
# in Pa, and the critical temperature with the surface tension a (1 - Tr)^(b + c Tr + d Tr^2)
LIQUIDS = {
    'H2O': ('Water', (73.649, -7258.2, -7.3037, 4.1653e-06, 2), 647.13, (0.18548, 2.717, -3.554, 2.047), 273.16),
    'C2H5OH': ('Ethanol', (59.796, -6595.0, -5.0474, 6.3e-07, 2), 516.25, None, 159.05),
    'CH3OH': ('Methanol', (109.93, -7471.3, -13.988, 0.015281, 1), 512.58, (0.04327, 0.7676, 0, 0), 175.47),
    'C3H6O': ('Acetone', (70.72, -5685.0, -7.351, 6.3e-06, 2), 508.20, (0.0622, 1.124, 0, 0), 178.45),
    'C6H6': ('Benzene', (78.05, -6275.5, -8.4443, 6.26e-06, 2), 562.16, (0.07195, 1.2389, 0, 0), 278.68),
    'C7H16': ('n-Heptane', (87.829, -6996.4, -9.8802, 7.2099e-06, 2), 540.20, (0.054143, 1.2512, 0, 0), 182.57),
    'C8H18': ('n-Octane (petrol surrogate)', (96.084, -7900.2, -11.003, 7.1802e-06, 2), 568.70, (0.052789, 1.2323, 0, 0), 216.38),
    'C12H26': ('n-Dodecane (diesel/kerosene surrogate)', (137.47, -11976.0, -16.698, 8.0906e-06, 2), 658.0, (0.055493, 1.3262, 0, 0), 263.57),
    'C3H8': ('Propane', (59.078, -3492.6, -6.0669, 1.0919e-05, 2), 369.83, (0.05092, 1.2197, 0, 0), 85.47),
    'NH3': ('Ammonia', (90.451, -4669.0, -11.601, 1.7183e-02, 1), 405.65, (0.0912, 1.1028, 0, 0), 195.41),
    'N2': ('Nitrogen', (59.826, -1097.6, -8.6689, 0.046346, 1), 126.10, (0.02898, 1.2457, 0, 0), 63.15),
}


def liquid_options():
    return [[k, v[0]] for k, v in LIQUIDS.items()]


def saturation(name, T):
    """The vapour pressure (Pa) of a liquid of the library at T kelvin; None outside freezing point to critical point."""
    _, (a, b, c, d, e), Tc, _, Tt = LIQUIDS[name]
    T = float(T)
    return math.exp(a + b / T + c * math.log(T) + d * T ** e) if Tt - 0.02 <= T <= Tc else None


def antoine(name, T):
    """(A, B, C) of ln p = A + B/(C + T) through the library's vapour pressure at T and 30 K to each side (within 0.1 % of it
    there, 1 % at 60 K): the form OpenFOAM 13 and 14 both take."""
    Tt, Tc = LIQUIDS[name][4], LIQUIDS[name][2]
    T2 = min(max(float(T), Tt + 31), Tc - 31)
    T1, T3 = T2 - 30, T2 + 30
    y = [math.log(saturation(name, x)) for x in (T1, T2, T3)]
    r = (y[0] - y[1]) / (y[1] - y[2])
    C = ((T2 - T1) * T3 - r * (T3 - T2) * T1) / (r * (T3 - T2) - (T2 - T1))
    B = (y[0] - y[2]) / (1 / (C + T1) - 1 / (C + T3))
    return tuple(float('%.8g' % v) for v in (y[1] - B / (C + T2), B, C))


def tension(name, T):
    """The surface tension (N/m) of a liquid of the library against its vapour; None where it is not known."""
    Tc, s = LIQUIDS[name][2], LIQUIDS[name][3]
    if name == 'C2H5OH':
        return max(3.7640e-02 - 2.1570e-05 * T - 1.025e-07 * T * T, 0.0)
    if s is None or not 0 < T < Tc:
        return None
    Tr = float(T) / Tc
    return s[0] * (1 - Tr) ** (s[1] + s[2] * Tr + s[3] * Tr * Tr)


# ----------------------------------------------- the law of a compressible fluid --
LAWS = [['gas', 'Perfect gas'],
        ['liquid', 'Compressible liquid (density and speed of sound)'],
        ['water', 'Water, density as a function of pressure and temperature'],
        ['constant', 'Constant density'],
        ['library', 'Liquid from the OpenFOAM library (temperature-dependent properties)']]
LAW_HELP = ('Perfect gas: density from pressure and temperature. Compressible liquid: the density increases with pressure according to the speed of sound (Tait equation), so acoustic waves and shocks are resolved.'
            ' Water by pressure and temperature: also includes thermal expansion; for cavitation at high pressure. Constant: incompressible. Library: density, viscosity, specific heat and thermal conductivity of the named liquid as functions of temperature; independent of pressure.'
            '')
# Water's rPolynomial of OpenFOAM's compressibleVoF tutorials (1/rho as a polynomial in T and p)
WATER_POLY = (0.001278, -2.1055e-06, 3.9689e-09, 4.3772e-13, -2.0225e-16)
TAIT_GAMMA = 7.15


def law_defaults(preset):
    n = NAMED[preset]
    return {'preset': preset, 'law': 'gas' if n.get('gas') else 'liquid', 'W': n['W'], 'Cp': n['Cp'], 'mu': n['mu'], 'Pr': n['Pr'],
            'rho0': n['rho'], 'c': n['c'], 'viscosity': 'constant', 'library': n.get('liquid', 'H2O')}


def law_rho(v, p, T):
    """The density of a fluid at p (Pa, absolute) and T."""
    law, p, T = v['law'], float(p), max(float(T), 1.0)
    if law == 'gas':
        return p * float(v['W']) / (R * T)
    if law == 'water':
        a = WATER_POLY
        return 1.0 / (a[0] + a[1] * T + a[2] * T * T - a[3] * p - a[4] * p * T)
    if law == 'liquid':
        rho0, c = float(v['rho0']), float(v['c'])
        B = rho0 * c * c / TAIT_GAMMA - P0
        return rho0 * max((p + B) / (P0 + B), 1e-6) ** (1.0 / TAIT_GAMMA)
    if law == 'library' and v.get('library') != 'H2O':
        return next((n['rho'] for n in NAMED.values() if n.get('liquid') == v['library']), 700.0)
    return float(v['rho0']) if law == 'constant' else 998.0


def law_c(v, T=T0):
    """The speed of sound (m/s) of a fluid; None: taken as infinite."""
    if v['law'] == 'gas':
        r = R / float(v['W'])
        g = float(v['Cp']) / (float(v['Cp']) - r) if float(v['Cp']) > r else 1.4
        return math.sqrt(g * r * float(T))
    return {'liquid': float(v['c']), 'water': 1500.0}.get(v['law'])


def law_mu(v):
    return {'water': 1.002e-3, 'library': 1.0e-3}.get(v['law'], float(v['mu']))


def law_fields(base, v, title, ctx):
    """The form fields of a fluid's law; base: the path in front of its keys."""
    f = S._field
    law = v['law']
    out = [
        f(base + 'preset', title, 'choice', v['preset'], options=presets(),
          help='Selecting a fluid sets its equation of state and properties below; changing any of them switches the selection to Custom.'),
        f(base + 'law', '%s: density' % title, 'choice', law, options=LAWS, help=LAW_HELP),
    ]
    if law == 'library':
        return out + [f(base + 'library', '%s: liquid' % title, 'choice', v['library'], options=liquid_options(),
                        help='Density, viscosity, specific heat and thermal conductivity are taken from the OpenFOAM library as functions of temperature.')]
    if law == 'water':
        return out + [f(None, '%s: properties' % title, 'info', 'water as in OpenFOAM\'s cavitation examples: Cv 4195 J/(kg K), viscosity 3.645e-4 Pa s (at '
                        '80 C), Prandtl number 2.289; initial density %.5g kg/m3' % law_rho(v, ctx.m['initial']['p'], ctx.m['initial']['T']))]
    if law == 'gas':
        out.append(f(base + 'W', '%s: molar mass' % title, 'number', v['W'], unit='kg/kmol', min=1e-6, help='Air 28.96, helium 4.003, steam 18.02.'))
    else:
        out.append(f(base + 'rho0', '%s: density' % title if law == 'constant' else '%s: density at 1 atm' % title, 'number', v['rho0'], unit='kg/m3', min=1e-6))
    if law == 'liquid':
        out.append(f(base + 'c', '%s: speed of sound' % title, 'number', v['c'], unit='m/s', min=1e-3,
                     help='Water at 20 C: 1482. Determines the compressibility of the liquid.'))
    out.append(f(base + 'Cp', '%s: specific heat capacity (Cp)' % title, 'number', v['Cp'], unit='J/(kg K)', min=1e-6, help='At constant pressure. Air 1005, water 4182.'))
    if law == 'gas':
        out.append(f(base + 'viscosity', '%s: viscosity' % title, 'choice', v['viscosity'],
                     options=[['constant', 'Constant'], ['sutherland', 'Sutherland law (air, temperature-dependent)']]))
    if law != 'gas' or v['viscosity'] == 'constant':
        out += [f(base + 'mu', '%s: dynamic viscosity' % title, 'number', v['mu'], unit='Pa s', min=0),
                f(base + 'Pr', '%s: Prandtl number' % title, 'number', v['Pr'], unit='-', min=1e-6,
                  help='Viscosity x specific heat / thermal conductivity: air 0.71, water at 20 C 7.')]
    return out


def law_changed(v, key, value):
    """What follows in a fluid's values when one of them was changed."""
    if key == 'preset' and value != 'custom':
        v.update(law_defaults(value))
    elif key in ('W', 'Cp', 'mu', 'Pr', 'rho0', 'c', 'law', 'library', 'viscosity'):
        v['preset'] = 'custom'


def law_file(ctx, name, v):
    """constant/physicalProperties.<name> of a fluid with energy."""
    law = v['law']
    if law == 'library':
        body = {'thermoType': {'type': 'heRhoThermo', 'mixture': 'pureMixture', 'properties': 'liquid', 'energy': 'sensibleInternalEnergy'},
                'mixture': {v['library']: S.Raw('%s;' % v['library'])}}
        return S.case_file(ctx, 'constant', 'physicalProperties.' + name, body)
    thermo = {'type': 'heRhoThermo', 'mixture': 'pureMixture', 'transport': 'const', 'thermo': 'eConst', 'equationOfState': 'perfectGas',
              'specie': 'specie', 'energy': 'sensibleInternalEnergy'}
    mix = {'specie': {'molWeight': float(v['W'])}, 'thermodynamics': {'Cv': float(v['Cp']), 'hf': 0},
           'transport': {'mu': float(v['mu']), 'Pr': float(v['Pr'])}}
    if law == 'gas':
        thermo['thermo'], mix['thermodynamics'] = 'hConst', {'Cp': float(v['Cp']), 'hf': 0}
        if v['viscosity'] == 'sutherland':
            thermo['transport'], mix['transport'] = 'sutherland', {'As': 1.4792e-06, 'Ts': 116}
    elif law == 'liquid':
        rho0, c = float(v['rho0']), float(v['c'])
        thermo['equationOfState'] = 'adiabaticPerfectFluid'
        mix['equationOfState'] = {'rho0': rho0, 'p0': P0, 'gamma': TAIT_GAMMA, 'B': rho0 * c * c / TAIT_GAMMA - P0}
    elif law == 'water':
        thermo['equationOfState'] = 'rPolynomial'
        mix['specie']['molWeight'] = 18.0153
        mix['equationOfState'] = {'C': S.Raw('C               (%s);' % ' '.join('%g' % x for x in WATER_POLY))}
        mix['thermodynamics'], mix['transport'] = {'Cv': 4195, 'hf': 0}, {'mu': 3.645e-4, 'Pr': 2.289}
    else:
        thermo['equationOfState'], mix['equationOfState'] = 'rhoConst', {'rho': float(v['rho0'])}
    return S.case_file(ctx, 'constant', 'physicalProperties.' + name, {'thermoType': thermo, 'mixture': mix})


def law_problems(v, where, title, add):
    if v['law'] == 'gas' and float(v['Cp']) <= R / float(v['W']):
        add('error', where + 'Cp', '%s: the specific heat capacity must be larger than the gas constant R = %.1f J/(kg K)' % (title, R / float(v['W'])))
    if v['law'] == 'liquid' and float(v['rho0']) * float(v['c']) ** 2 / TAIT_GAMMA <= P0:
        add('error', where + 'c', '%s: with this density and speed of sound the liquid is more compressible than a gas: use Perfect gas' % title)


# ------------------------------------------------------------- start regions --
SHAPES = [['box', 'Box'], ['sphere', 'Sphere'], ['cylinder', 'Cylinder'], ['below', 'Region below a level'], ['surface', 'Closed surface (file)']]


def region_new(kind, fluid):
    return {'shape': kind or 'box', 'fluid': fluid, 'min': [0.0, 0.0, 0.0], 'max': [0.0, 0.0, 0.0], 'centre': [0.0, 0.0, 0.0], 'radius': 0.0,
            'point1': [0.0, 0.0, 0.0], 'point2': [0.0, 0.0, 0.0], 'level': 0.0, 'file': '', 'scale': 1.0, 'more': False,
            'U': [0.0, 0.0, 0.0], 'p': P0, 'T': T0}


def region_fields(base, r, fluids, energy, unit='Pa gauge'):
    """The form fields of one start region. energy: it can have a pressure and a temperature of its own."""
    f = S._field
    shape = r['shape']
    out = [f(base + 'shape', 'Shape', 'choice', shape, options=SHAPES)]
    out.append(f(base + 'fluid', 'Initial fluid', 'choice', r['fluid'], options=fluids + ([['keep', 'Unchanged (only the values below)']])))
    if shape == 'box':
        out += [f(base + 'min', 'Minimum corner', 'vector', r['min'], unit='m'), f(base + 'max', 'Maximum corner', 'vector', r['max'], unit='m')]
    elif shape == 'sphere':
        out += [f(base + 'centre', 'Centre', 'vector', r['centre'], unit='m'), f(base + 'radius', 'Radius', 'number', r['radius'], unit='m', min=0)]
    elif shape == 'cylinder':
        out += [f(base + 'point1', 'Axis start point', 'vector', r['point1'], unit='m'), f(base + 'point2', 'Axis end point', 'vector', r['point2'], unit='m'),
                f(base + 'radius', 'Radius', 'number', r['radius'], unit='m', min=0)]
    elif shape == 'below':
        out.append(f(base + 'level', 'Level', 'number', r['level'], unit='m', help='Height opposite to gravity, as for the fill level (for gravity along -z: the z coordinate).'))
    else:
        out += [f(base + 'file', 'Surface file', 'text', r['file'],
                  help='A closed surface as STL or OBJ: its name in the folder constant/geometry of the case, or its full path (/data/drop.stl). Every cell whose centre lies inside is filled with the fluid.'
                       ''),
                f(base + 'scale', 'Scale', 'number', r['scale'], unit='-', min=1e-12, help='0.001 when the file is in millimetres.')]
    out.append(f(base + 'more', 'Specify velocity, pressure, temperature' if energy else 'Specify initial velocity', 'bool', bool(r['more'])))
    if r['more']:
        out.append(f(base + 'U', 'Velocity', 'vector', r['U'], unit='m/s', help='Initial velocity of this region (a falling drop, a jet).'))
        if energy:
            out += [f(base + 'p', 'Pressure', 'number', r['p'], unit=unit, help='Initial pressure of this region (a compressed bubble, the gas behind a shock).'),
                    f(base + 'T', 'Temperature', 'number', r['T'], unit='K', min=0)]
    return out


def region_zone(ctx, r):
    """The zone of setFields a region is (without its values)."""
    shape = r['shape']
    if shape == 'sphere':
        return {'type': 'sphere', 'centre': S.vec(r['centre']), 'radius': S.num(float(r['radius']))}
    if shape == 'cylinder':
        return {'type': 'cylinder', 'point1': S.vec(r['point1']), 'point2': S.vec(r['point2']), 'radius': S.num(float(r['radius']))}
    if shape == 'below':
        return S.vof_below(ctx, r['level'])
    if shape == 'surface':
        out = {'type': 'insideSurface', 'surface': 'closedTriSurface', 'file': '"%s"' % str(r['file']).replace('"', '')}
        if float(r['scale']) != 1:
            out['scale'] = float(r['scale'])
        return out
    return {'type': 'box', 'box': '%s %s' % (S.vec(r['min']), S.vec(r['max']))}


def region_problems(ctx, r, where, title, add):
    shape = r['shape']
    if shape == 'box' and any(float(a) >= float(b) for a, b in zip(r['min'], r['max'])):
        add('error', where + 'max', '%s: each coordinate of the maximum corner must exceed that of the minimum corner' % title)
    elif shape in ('sphere', 'cylinder') and float(r['radius']) <= 0:
        add('error', where + 'radius', '%s: the radius must be above zero' % title)
    elif shape == 'cylinder' and S.mag([float(a) - float(b) for a, b in zip(r['point1'], r['point2'])]) == 0:
        add('error', where + 'point2', '%s: the axis start and end points must differ' % title)
    elif shape == 'surface':
        from pathlib import Path
        name = str(r['file']).strip()
        f = Path(name) if name.startswith('/') else ctx.case / 'constant' / 'geometry' / name
        if not name or not f.is_file():
            add('error', where + 'file', '%s: the surface file %s was not found' % (title, name or '(none given)'))


# -------------------------------------------------------- pieces of dictionaries --
def pairs(text):
    """'293 0.0728, 373 0.0589' -> [(293.0, 0.0728), (373.0, 0.0589)]; [] when it cannot be read."""
    import re
    try:
        v = [float(x) for x in re.split(r'[\s,;()]+', str(text).strip()) if x]
    except ValueError:
        return []
    out = list(zip(v[::2], v[1::2]))
    return out if len(v) % 2 == 0 and all(a[0] < b[0] for a, b in zip(out, out[1:])) else []


def table(name, rows):
    """A Function1 entry by a table of (x, y)."""
    return {'type': 'table', 'values': S.Raw('values          (%s);' % ' '.join('(%s %s)' % (S.num(a), S.num(b)) for a, b in rows))}


def cell_size(ctx):
    """The smallest width of the smaller usual cells (m; the 2 % smallest are left out: cut slivers); None where the mesh
    cannot be read or is very large. The free surface is where the mesh is fine, so this is about its cell size."""
    got = _cells(ctx)
    return got['size'] if got else None


def cell_height(ctx, up, level, band):
    """The usual height of the cells within <band> of a level (against gravity), or None."""
    got = _cells(ctx)
    if not got:
        return None
    up = np.array([float(x) for x in up])
    near = np.abs(got['centre'] @ up - float(level)) <= max(float(band), 1.5 * got['size'])
    if not near.any():
        return None
    # (a cell's volume over the area it shows along the direction)
    return float(np.median(1.0 / np.maximum(np.abs(up) @ got['inverse'][:, near], 1e-300)))


_CELLS = {}
MOST_CELLS = 4e8                    # bytes of constant/polyMesh/faces: about 4 million cells, some seconds to read


def _cells(ctx):
    import sys
    from pathlib import Path
    f = ctx.case / 'constant' / 'polyMesh' / 'faces'
    try:
        stat = f.stat()
        key = (str(f), stat.st_mtime_ns, stat.st_size)
        if key in _CELLS:
            return _CELLS[key]
        if stat.st_size > MOST_CELLS:
            return None
        here = str(Path(__file__).resolve().parents[2] / 'summary')
        if here not in sys.path:
            sys.path.insert(0, here)
        from layer_report import Mesh
        if ctx._mesh is None:
            ctx._mesh = Mesh(str(ctx.case))
        m = ctx._mesh
        V = np.maximum(np.asarray(m.cVol, float), 1e-300)
        # per axis: 1 / the cell's width along it = the area it shows along the axis / its volume
        inverse, flat = np.empty((3, m.nCells)), set()
        for k in range(3):
            a = np.abs(m.fArea[:, k])
            inverse[k] = 0.5 * (np.bincount(m.own, a, m.nCells) + np.bincount(m.nei, a[:m.nInt], m.nCells)) / V
        for q in ctx.patches:
            if q['type'] in ('empty', 'wedge') and q['faces']:
                s = next(x['start'] for x in m.patches if x['name'] == q['name'])
                flat.add(int(np.argmax(np.abs(m.fArea[s]))))      # (the direction a 2D mesh has no cells in)
        use = [k for k in range(3) if k not in flat] or [0, 1, 2]
        size = np.sort(1.0 / inverse[use].max(0))
        out = {'size': float(size[int(0.02 * (len(size) - 1))]), 'inverse': inverse, 'centre': m.cCentre}
    except Exception:                               # noqa: BLE001  (advice only)
        return None
    if len(_CELLS) > 3:
        _CELLS.clear()
    _CELLS[key] = out
    return out


def history(ctx, case, function, file, **kwargs):
    """The rows [time, values ...] a function object of the case has written so far, over all starts of the run."""
    from run import _latest_files, _native_history
    base = Path(case) / 'postProcessing'
    return _native_history(_latest_files(base / ctx.fluid_region if ctx.fluid_region else base, function, file, base=True), **kwargs)
