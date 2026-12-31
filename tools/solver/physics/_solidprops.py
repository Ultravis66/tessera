# SPDX-License-Identifier: GPL-3.0-or-later
"""What the solids of a case have in common, whether the solid is the case's own mesh (solid.py, solidstress.py) or a region
beside it (regions.py): the properties (constant, by temperature, different along three axes), the heat sources, electric
heating and the heat condition of a surface. No kind of physics by itself (the name starts with _)."""
import re

import setup as S

# E in Pa, nu, linear thermal expansion in 1/K, for the materials of setup.SOLIDS (handbook values at 20 C)
ELASTIC = {
    'steel': (193e9, 0.29, 17.3e-6), 'carbonSteel': (207e9, 0.29, 11.5e-6), 'aluminium': (68.9e9, 0.33, 23.6e-6), 'copper': (117e9, 0.34, 16.5e-6),
    'glass': (70e9, 0.22, 9.0e-6), 'brass': (103e9, 0.34, 20.0e-6), 'titanium': (113.8e9, 0.342, 8.6e-6), 'castIron': (110e9, 0.26, 10.8e-6),
    'inconel718': (200e9, 0.29, 13.0e-6), 'magnesium': (45e9, 0.35, 26.0e-6), 'tungsten': (400e9, 0.28, 4.5e-6), 'alumina': (370e9, 0.22, 7.4e-6),
    'silicon': (130e9, 0.28, 2.6e-6), 'concrete': (30e9, 0.2, 10e-6), 'abs': (2.3e9, 0.35, 90e-6), 'pvc': (3.0e9, 0.38, 70e-6), 'hdpe': (1.0e9, 0.42, 120e-6),
    'ptfe': (0.5e9, 0.46, 124e-6), 'nylon': (2.7e9, 0.39, 80e-6), 'epoxyGlass': (24e9, 0.14, 14e-6), 'ice': (9.3e9, 0.33, 51e-6),
}
# electrical conductivity in S/m at 20 C
CONDUCTIVITY = {'steel': 1.4e6, 'carbonSteel': 6.0e6, 'aluminium': 2.5e7, 'copper': 5.8e7, 'brass': 1.6e7, 'titanium': 5.6e5, 'castIron': 1.0e6,
                'inconel718': 8.0e5, 'magnesium': 1.2e7, 'tungsten': 1.8e7}

DEFAULTS = {
    'properties': 'constant', 'kappaTable': '300 16.2, 800 22', 'CpTable': '300 500, 800 580', 'kappaXYZ': [10.0, 1.0, 1.0],
    'axes': 'global', 'axesX': [1.0, 0.0, 0.0], 'axesY': [0.0, 1.0, 0.0], 'axesPoint': [0.0, 0.0, 0.0], 'axesAlong': [0.0, 0.0, 1.0],
    'source': 'none', 'power': 1.0, 'powerDensity': 1e5, 'sourceTable': '', 'sourceZone': 'all', 'sigma': 1e6, 'sigmaSlope': 0.0, 'sigmaT0': 293.15,
}

SURFACE = {'thermal': 'adiabatic', 'T': 300.0, 'h': 10.0, 'Ta': 300.0, 'q': 0.0, 'Q': 0.0, 'emissivity': 0.0, 'overTime': '', 'electric': 'insulated', 'V': 0.0}
THERMAL = [['adiabatic', 'Adiabatic (no heat flow)'], ['temperature', 'Fixed temperature'], ['convection', 'Convection to ambient'],
           ['flux', 'Heat flux'], ['power', 'Total heat flow'], ['radiation', 'Radiation to ambient']]
# the value of a condition that can change over time: (key, name, unit)
VARIES = {'temperature': ('T', 'temperature', 'K'), 'convection': ('Ta', 'ambient temperature', 'K'),
          'radiation': ('Ta', 'ambient temperature', 'K'), 'flux': ('q', 'heat flux', 'W/m2'), 'power': ('Q', 'heat', 'W')}


def pairs(text):
    """[(x, y)] of a table typed as '0 300, 10 350' (pairs parted by commas, semicolons or new lines, the two numbers by a
    blank or a colon). SetupError when it is no table."""
    out = []
    for part in re.split(r'[,;\n]+', str(text or '')):
        words = part.replace(':', ' ').replace('(', ' ').replace(')', ' ').split()
        if not words:
            continue
        try:
            x, y = [float(w) for w in words]
        except ValueError:
            raise S.SetupError('a table is pairs of numbers, "0 300, 10 350": "%s" is not one' % part.strip())
        out.append((x, y))
    if any(b[0] <= a[0] for a, b in zip(out, out[1:])):
        raise S.SetupError('the first column of a table must be increasing')
    return out


def table_problem(text, least=2, positive=False):
    """What is wrong with a table, or ''."""
    try:
        p = pairs(text)
    except S.SetupError as e:
        return str(e)
    if p and len(p) < least:
        return 'a table needs at least %d pairs' % least
    if positive and any(y <= 0 for _, y in p):
        return 'the values of the table must be above zero'
    return ''


def over_time(key, value, text, steady=False):
    """The entry of a value that is constant, or follows a table over time (not in a steady run: that has no time)."""
    p = [] if steady else pairs(text)
    if len(p) < 2:
        return S.Raw('%-15s constant %s;' % (key, S.num(float(value))))
    return S.Raw('%-15s table (%s);' % (key, ' '.join('(%s %s)' % (S.num(x), S.num(y)) for x, y in p)))


def _wide(p):
    """A table by temperature with its end values carried on: OpenFOAM stops where a table ends, and a cell can be colder or
    hotter than the table for a moment."""
    p = ([(1.0, p[0][1])] if p[0][0] > 1 else []) + p
    return p + ([(10000.0, p[-1][1])] if p[-1][0] < 10000 else [])


# ------------------------------------------------------------------- properties --
def property_fields(base, v, plain):
    """The fields behind density, specific heat and conductivity: how these are given. base: the path in front of the keys;
    plain: the paths of the plain specific heat and conductivity, which a table or three conductivities replace.
    -> (new fields, paths to leave out)."""
    F, out, drop = S._field, [], []
    out.append(F(base + 'properties', 'Property definition', 'choice', v['properties'],
                 options=[['constant', 'Constant'], ['table', 'Temperature-dependent (tables)'], ['anisotropic', 'Anisotropic conductivity']],
                 help='Constant: the values above. Tables: thermal conductivity and specific heat are functions of temperature. Anisotropic: wood, '
                      'carbon fibre, laminates and coils conduct better along one direction than across it.'))
    if v['properties'] == 'table':
        drop = [plain['Cp'], plain['kappa']]
        out += [F(base + 'kappaTable', 'Thermal conductivity vs temperature', 'text', v['kappaTable'], unit='K, W/(m K)',
                  help='Pairs "temperature conductivity", separated by commas: 300 16.2, 800 22. Linear interpolation, constant beyond the end values.'),
                F(base + 'CpTable', 'Specific heat vs temperature', 'text', v['CpTable'], unit='K, J/(kg K)',
                  help='Pairs "temperature specific heat", separated by commas: 300 500, 800 580.')]
    elif v['properties'] == 'anisotropic':
        drop = [plain['kappa']]
        out += [F(base + 'kappaXYZ', 'Principal conductivities', 'vector', v['kappaXYZ'], unit='W/(m K)',
                  help='Along the first, second and third principal axis below. Pine wood: 0.26 along the grain, 0.12 across it.'),
                F(base + 'axes', 'Principal axes', 'choice', v['axes'],
                  options=[['global', 'Global x, y, z'], ['own', 'User-defined axes'], ['round', 'Cylindrical: radial, circumferential, axial']])]
        if v['axes'] == 'own':
            out += [F(base + 'axesX', 'First axis', 'vector', v['axesX'], help='Direction in global coordinates; need not be normalised.'),
                    F(base + 'axesY', 'Second axis (approximate)', 'vector', v['axesY'], help='Direction that defines the second axis; it is orthogonalised to the first.')]
        elif v['axes'] == 'round':
            out += [F(base + 'axesPoint', 'Point on the axis', 'vector', v['axesPoint'], unit='m'),
                    F(base + 'axesAlong', 'Axis direction', 'vector', v['axesAlong'], help='The third conductivity applies along it (a wound coil: the axis of the coil).')]
    return out, drop


def physical_properties(rho, Cp, kappa, v):
    """The dictionary physicalProperties of a solid."""
    if v['properties'] == 'table':
        k, c = _wide(pairs(v['kappaTable'])), _wide(pairs(v['CpTable']))
        table = lambda name, p: S.Raw('%s\n        {\n            values          (%s);\n        }' % (name, ' '.join('(%s %s)' % (S.num(x), S.num(y)) for x, y in p)))     # noqa: E731
        return {'thermoType': {'type': 'heSolidThermo', 'mixture': 'pureMixture', 'transport': 'tabulatedSolid', 'thermo': 'eIcoTabulated',
                               'equationOfState': 'rhoConst', 'specie': 'specie', 'energy': 'sensibleInternalEnergy'},
                'mixture': {'specie': {'molWeight': 50}, 'equationOfState': {'rho': float(rho)},
                            'thermodynamics': {'Cv': table('Cv', c), 'hf': 0, 'sf': 0}, 'transport': {'kappa': table('kappa', k)}}}
    out = {'thermoType': 'constSolidThermo', 'rho': {'type': 'uniform', 'value': float(rho)}, 'Cv': {'type': 'uniform', 'value': float(Cp)}}
    if v['properties'] == 'anisotropic':
        out['thermoType'] = 'constAnisoSolidThermo'
        out['Kappa'] = {'type': 'uniform', 'value': S.Raw('value           %s;' % S.vec(v['kappaXYZ']))}
    else:
        out['kappa'] = {'type': 'uniform', 'value': float(kappa)}
    return out


def transport_file(v, location):
    """constant/.../thermophysicalTransport: the axes of a conductivity that differs by direction, or None."""
    if v['properties'] != 'anisotropic':
        return None
    if v['axes'] == 'round':
        turn = {'type': 'cylindrical', 'e3': S.Raw('e3              %s;' % S.vec(v['axesAlong']))}
        origin = v['axesPoint']
    else:
        x, y = (v['axesX'], v['axesY']) if v['axes'] == 'own' else ([1, 0, 0], [0, 1, 0])
        turn = {'type': 'axesRotation', 'e1': S.Raw('e1              %s;' % S.vec(x)), 'e2': S.Raw('e2              %s;' % S.vec(y))}
        origin = [0, 0, 0]
    return S.foam_file('dictionary', location, 'thermophysicalTransport', {
        'model': 'anisotropic', 'coordinateSystem': {'type': 'cartesian', 'origin': S.Raw('origin          %s;' % S.vec(origin)), 'coordinateRotation': turn}})


def property_problems(add, base, name, rho, Cp, kappa, v):
    need = {'density': rho}
    if v['properties'] != 'table':
        need['specific heat'] = Cp
        if v['properties'] == 'constant':
            need['conductivity'] = kappa
    bad = [k for k, x in need.items() if float(x) <= 0]
    if bad:
        add('error', base + 'properties', '%s: the %s must be above zero' % (name, ' and the '.join(bad)))
    if v['properties'] == 'table':
        for key, what in (('kappaTable', 'conductivity'), ('CpTable', 'specific heat')):
            e = table_problem(v[key], positive=True) or ('' if pairs(v[key]) else 'the table is empty')
            if e:
                add('error', base + key, '%s, %s vs temperature: %s' % (name, what, e))
    if v['properties'] == 'anisotropic':
        if min(float(x) for x in v['kappaXYZ']) <= 0:
            add('error', base + 'kappaXYZ', '%s: the three conductivities must be above zero' % name)
        if v['axes'] == 'own' and S.axes_matrix(v['axesX'], v['axesY'])[0] is None:
            add('error', base + 'axesX', '%s: %s' % (name, S.axes_matrix(v['axesX'], v['axesY'])[1]))
        if v['axes'] == 'round' and S.mag(v['axesAlong']) == 0:
            add('error', base + 'axesAlong', '%s: the axis direction has zero length' % name)


# ----------------------------------------------------------------- heat sources --
def electric_here():
    """OpenFOAM has a model for the current in a solid (solidElectricalConduction) from version 14 on."""
    return int(S.openfoam_version()) >= 14


def source_fields(base, v, zones=(), steady=False):
    F = S._field
    out = [F(base + 'source', 'Volumetric heat source', 'choice', v['source'],
             options=[['none', 'None'], ['power', 'Total, in W'], ['density', 'Per volume, in W/m3'], ['electric', 'Joule heating (electric current)']],
             help='Heat generated by a chip, a winding or a chemical reaction. Total: distributed uniformly over the volume. Joule heating: the electric potential is solved in the solid and the current heats it (OpenFOAM 14 only).'
                  '')]
    if v['source'] in ('power', 'density'):
        key, unit = ('power', 'W') if v['source'] == 'power' else ('powerDensity', 'W/m3')
        out.append(F(base + key, 'Heat source', 'number', v[key], unit=unit, help='Negative values remove heat.'))
        if not steady:
            out.append(F(base + 'sourceTable', 'Heat source vs time', 'text', v['sourceTable'], unit='s, ' + unit,
                         help='Empty: constant, the value above. Otherwise pairs "time heat", separated by commas: 0 0, 10 5, 60 5. Linear interpolation.'))
        if zones:
            out.append(F(base + 'sourceZone', 'Location', 'choice', v['sourceZone'] if v['sourceZone'] in zones else 'all',
                         options=[['all', 'Entire domain']] + [[z, 'Cell zone ' + z] for z in zones]))
    elif v['source'] == 'electric':
        out += [F(base + 'sigma', 'Electrical conductivity', 'number', v['sigma'], unit='S/m', min=0,
                  help='Copper 5.8e7, aluminium 2.5e7, stainless steel 1.4e6, graphite 1e5.'),
                F(base + 'sigmaSlope', 'Temperature coefficient of resistance', 'number', v['sigmaSlope'], unit='1/K',
                  help='Relative increase of the resistance per kelvin: copper and aluminium 0.0039. 0: constant.'),
                F(base + 'sigmaT0', 'Reference temperature of the conductivity', 'number', v['sigmaT0'], unit='K', min=0) if float(v['sigmaSlope']) else None,
                F(None, 'Electric potential', 'info', 'specified at the surfaces: current enters or leaves through surfaces with a fixed voltage; the others are insulated')]
    return [f for f in out if f]


def source_models(v, zones=(), steady=False):
    """The entries of fvModels."""
    if v['source'] in ('power', 'density'):
        key, value = ('Q', v['power']) if v['source'] == 'power' else ('q', v['powerDensity'])
        return {'heating': {'type': 'heatSource', 'cellZone': v['sourceZone'] if v['sourceZone'] in zones else 'all',
                            key: over_time(key, value, v['sourceTable'], steady)}}
    if v['source'] == 'electric':
        s0, a, T0 = float(v['sigma']), float(v['sigmaSlope']), float(v['sigmaT0'])
        d = {'type': 'solidElectricalConduction', 'sigma': s0}
        if a:
            # sigma0 / (1 + a (T - T0)) as a table: the resistance grows in a straight line
            T = [t for t in range(50, 3001, 50) if 1 + a * (t - T0) > 0.05]
            d['sigma'] = S.Raw('sigma\n    {\n        type            fieldFunction;\n        field           T;\n        function\n        {\n'
                               '            type            table;\n            values          (%s);\n        }\n    }'
                               % ' '.join('(%d %s)' % (t, S.num(float('%.6g' % (s0 / (1 + a * (t - T0)))))) for t in T))
            d['writeSigma'] = True
        return {'current': d}
    return {}


def source_problems(add, base, name, v, surfaces):
    """surfaces: the values of every surface of the solid."""
    if v['source'] in ('power', 'density'):
        e = table_problem(v['sourceTable'])
        if e:
            add('error', base + 'sourceTable', '%s, heat source vs time: %s' % (name, e))
        if not any(b.get('thermal') in ('temperature', 'convection', 'radiation', 'coupled') for b in surfaces):
            add('warning', base + 'source', '%s: there is a volumetric heat source but no surface can remove the heat (all are insulated or have a specified heat flux): no steady state exists'
                                            '' % name)
    if v['source'] == 'electric':
        if not electric_here():
            add('error', base + 'source', '%s: Joule heating requires OpenFOAM 14 (model solidElectricalConduction); it is not available in version %s. Specify the heat in W instead'
                                          ' (voltage times current)' % (name, S.openfoam_version()))
        if float(v['sigma']) <= 0:
            add('error', base + 'sigma', '%s: the electrical conductivity must be above zero' % name)
        volts = {float(b['V']) for b in surfaces if b.get('electric') == 'voltage'}
        if len(volts) < 2:
            add('warning', base + 'source', '%s: a current requires two surfaces with different voltages' % name if volts else
                '%s: no surface has a specified voltage: no current flows (and the potential has no reference level: the run fails)' % name)


def potential_bc(b):
    return {'type': 'fixedValue', 'value': S.uniform(float(b['V']))} if b.get('electric') == 'voltage' else {'type': 'zeroGradient'}


# ------------------------------------------------------------------- surfaces --
def surface_fields(b, electric=False, steady=False, radiation=True):
    """The heat condition of a surface as fields: [(key, label, type, value, {more})]."""
    t = b['thermal']
    out = [('thermal', 'Thermal condition', 'choice', t, dict(options=[o for o in THERMAL if radiation or o[0] != 'radiation']))]
    if t == 'temperature':
        out.append(('T', 'Temperature', 'number', b['T'], dict(unit='K', min=0)))
    elif t == 'convection':
        out += [('h', 'Heat transfer coefficient', 'number', b['h'], dict(unit='W/(m2 K)', min=0, help='Natural convection in air 5 to 10, forced air 20 to 100, water 500 to 10 000.')),
                ('Ta', 'Ambient temperature', 'number', b['Ta'], dict(unit='K', min=0))]
        if radiation:
            out.append(('emissivity', 'Emissivity', 'number', b['emissivity'], dict(min=0, max=1,
                        help='Above 0 the surface also radiates to the ambient at the same temperature. Polished metal 0.05, painted or oxidised 0.8 to 0.95.')))
    elif t == 'radiation':
        out += [('emissivity', 'Emissivity', 'number', b['emissivity'], dict(min=0, max=1, help='Polished metal 0.05, painted or oxidised 0.8 to 0.95.')),
                ('Ta', 'Ambient temperature', 'number', b['Ta'], dict(unit='K', min=0))]
    elif t == 'flux':
        out.append(('q', 'Heat flux into the solid', 'number', b['q'], dict(unit='W/m2', help='Negative values remove heat.')))
    elif t == 'power':
        out.append(('Q', 'Total heat flow into the solid', 'number', b['Q'], dict(unit='W', help='Over the whole surface, uniformly distributed. Negative values remove heat.')))
    if t in VARIES and not steady:
        _, what, unit = VARIES[t]
        out.append(('overTime', 'Time variation', 'text', b['overTime'],
                    dict(unit='s, ' + unit, help='Empty: constant. Otherwise pairs "time %s", separated by commas: 0 300, 60 350. Linear interpolation.' % what)))
    if electric:
        out.append(('electric', 'Electrical condition', 'choice', b['electric'], dict(options=[['insulated', 'Insulated (no current)'], ['voltage', 'Fixed voltage']])))
        if b['electric'] == 'voltage':
            out.append(('V', 'Voltage', 'number', b['V'], dict(unit='V')))
    return out


def surface_bc(b, T0, steady=False, shift=0.0):
    """The condition of T on a surface that is not shared with another region. shift: a temperature taken off all (stress)."""
    t = b['thermal']
    start = S.uniform(float(T0) - shift)
    table = [(x, y - shift) for x, y in pairs(b.get('overTime'))] if t in ('temperature', 'convection', 'radiation') else pairs(b.get('overTime'))
    text = ', '.join('%r %r' % p for p in table)
    if t == 'temperature':
        if len(table) > 1 and not steady:
            return {'type': 'uniformFixedValue', 'uniformValue': over_time('uniformValue', 0, text), 'value': start}
        return {'type': 'fixedValue', 'value': S.uniform(float(b['T']) - shift)}
    if t in ('convection', 'radiation'):
        d = {'type': 'externalTemperature'}
        if t == 'convection':
            d['h'] = S.Raw('h               uniform %s;' % S.num(float(b['h'])))
        if float(b.get('emissivity') or 0) > 0:
            d['emissivity'] = float(b['emissivity'])
        if t == 'radiation' and 'emissivity' not in d:
            return {'type': 'zeroGradient'}
        d['Ta'] = over_time('Ta', float(b['Ta']) - shift, text, steady)
        return dict(d, value=start)
    if t in ('flux', 'power'):
        key = 'q' if t == 'flux' else 'Q'
        if len(table) < 2 or steady:
            return {'type': 'externalTemperature', key: S.Raw('%-15s uniform %s;' % (key, S.num(float(b[key])))), 'value': start}
        return {'type': 'externalTemperature', key: over_time(key, b[key], text), 'value': start}
    return {'type': 'zeroGradient'}


def surface_problems(add, base, name, b):
    if b['thermal'] in VARIES:
        e = table_problem(b.get('overTime'))
        if e:
            add('error', base + 'overTime', '%s, time variation: %s' % (name, e))
    if b['thermal'] == 'radiation' and float(b['emissivity']) <= 0:
        add('warning', base + 'emissivity', '%s: with an emissivity of 0 there is no radiation' % name)


# ----------------------------------------------------------------- the solution --
def schemes(ctx, d2dt2=None):
    """fvSchemes of a solid that is the case's own mesh: the correction for slanted faces from the mesh, as the flows have it."""
    _, tail, _ = ctx.non_orth()
    scheme = ctx.m['numerics'].get('timeScheme', 'Euler')
    body = {'ddtSchemes': {'default': 'steadyState' if ctx.steady else scheme}, 'gradSchemes': {'default': 'Gauss linear'}, 'divSchemes': {'default': 'none'},
            'laplacianSchemes': {'default': 'Gauss linear ' + tail}, 'interpolationSchemes': {'default': 'linear'}, 'snGradSchemes': {'default': tail}}
    return dict({'d2dt2Schemes': {'default': d2dt2}}, **body) if d2dt2 else body
