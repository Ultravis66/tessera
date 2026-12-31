# SPDX-License-Identifier: GPL-3.0-or-later
"""Passive scalars: dye, smoke, a trace of a pollutant, carried by the flow and spreading in it without changing it
(OpenFOAM's function object scalarTransport, solved after every step on any flow of one fluid)."""
import re

import setup as S
from physics import _zones
from physics import _fluids as fl

ADDITION = ('scalars', 'Passive scalars (tracers)', 'Dye, smoke or a trace gas transported by the flow without affecting it: mixing, residence time, ventilation.')
TAKEN = ('T', 'U', 'p', 'k', 'epsilon', 'omega', 'nut', 'nuTilda', 'alphat', 'G', 'b', 'Xi', 'rho', 'phi', 'h', 'e', 'a', 'qr')


def defaults(model):
    return {'on': False, 'items': {'r1': row('tracer')}}


def row(name):
    return dict(_zones.defaults('box'), name=name, D=1.0e-9, Sc=1.0, Sct=0.7, given='D', start=0.0, part=False, partValue=1.0)


def new_row(ctx, key, kind):
    have = [v['name'] for _, v in items(ctx)]
    return row(next(n for n in ['tracer'] + ['tracer%d' % i for i in range(2, 99)] if n not in have))


def items(ctx):
    return [(r, S.merge(row('tracer'), v)) for r, v in S.px.rows(ctx, 'scalars', 'items')]


def fits(ctx):
    return _zones.one_fluid(ctx) and not ctx.density_based


def context(ctx):
    for _, v in items(ctx):
        if v['name'] not in ctx.fields:
            ctx.fields.append(v['name'])
        ctx.dims[v['name']] = '[0 0 0 0 0 0 0]'


def boundary_fields(ctx, role, fields):
    out = list(fields)
    for r, v in items(ctx):
        key = 'scalar_' + r
        if role in ('velocityInlet', 'massFlowInlet', 'totalPressureInlet'):
            out.append(S.F(key, 'Inlet concentration of %s' % v['name'], 'number', 0.0, '-', 'In any consistent unit: 1 for undiluted, ppm, kg/kg.'))
        elif role == 'pressureOutlet':
            out.append(S.F(key, 'Backflow concentration of %s' % v['name'], 'number', 0.0, '-', '0 for clean surroundings.'))
        elif role == 'wall':
            out += [S.F(key + '_on', 'Fixed concentration of %s at the wall' % v['name'], 'bool', False, None, 'On: the concentration at the wall is specified (emitting wall). Off: zero flux through the wall.'),
                    S.F(key, 'Wall concentration', 'number', 1.0, '-', None, when=lambda b, k=key: b.get(k + '_on'))]
    return out


def sections(ctx, sections):
    fields = []
    for r, v in items(ctx):
        path = 'px.scalars.items.' + r
        f = lambda key, label, type, **kw: S._field('%s.%s' % (path, key), label, type, v[key], **kw)        # noqa: E731, B023
        fields += [S.px.row_head(S._field, 'scalars', 'items', r, v['name']),
                   f('name', 'Name', 'text', help='Letters and digits, starting with a letter; used as the name in the results.'),
                   f('given', 'Diffusion model', 'choice', options=[['D', 'Constant diffusion coefficient (no turbulent diffusion)'], ['Sc', 'Schmidt number (laminar and turbulent diffusion)'], ['none', 'No diffusion (convection only)']],
                     help='In turbulent flow use the Schmidt number: turbulent diffusion dominates over molecular diffusion.')]
        if v['given'] == 'D':
            fields.append(f('D', 'Diffusion coefficient', 'number', unit='m2/s', min=0, help='Dye or salt in water 1e-9, a gas in air 2e-5.'))
        elif v['given'] == 'Sc':
            fields.append(f('Sc', 'Schmidt number', 'number', min=0, help='Kinematic viscosity / diffusion coefficient: gases in air 0.7 to 1.3, dye in water 1000.'))
            if ctx.turbulent:
                fields.append(f('Sct', 'Turbulent Schmidt number', 'number', min=0, help='Typical: 0.7 (range 0.5 to 0.9).'))
        fields += [f('start', 'Initial concentration', 'number', help='Uniform over the domain.'), f('part', 'Specify initial region', 'bool', help='A region with a different initial concentration, e.g. a cloud or a filled half.')]
        if v['part']:
            fields += _zones.fields(ctx, path, v, all_=False) + [f('partValue', 'Concentration in the region', 'number')]
    fields.append(S.px.list_fields(S._field, 'scalars', 'items', 'Add scalar', [['tracer', 'Passive scalar']]))
    S.insert_section(sections, 'fluid', {'id': 'scalars', 'title': 'Passive scalars', 'fields': fields})


def start(ctx, init):
    init.update({v['name']: float(v['start']) for _, v in items(ctx)})


def field_bc(ctx, field, patch, b, init):
    for r, v in items(ctx):
        if v['name'] == field:
            value = float(b.get('scalar_' + r, 0.0) or 0.0)
            if b['role'] in ('velocityInlet', 'massFlowInlet') or b['role'] == 'wall' and b.get('scalar_%s_on' % r):
                return {'type': 'fixedValue', 'value': S.uniform(value)}
            if b['role'] in ('pressureOutlet', 'totalPressureInlet', 'farField', 'freestream'):
                return {'type': 'inletOutlet', 'inletValue': S.uniform(value), 'value': S.uniform(init[field])}
            return {'type': 'zeroGradient'}


def change(ctx, name, body):
    names = [v['name'] for _, v in items(ctx)]
    if not names:
        return
    if name == 'system/controlDict':
        for _, v in items(ctx):
            f = {'type': 'scalarTransport', 'libs': S.Raw('libs            ("libsolverFunctionObjects.so");'), 'field': v['name'], 'diffusivity': {'D': 'constant', 'Sc': 'viscosity'}.get(v['given'], 'none')}
            if v['given'] == 'D':
                f['D'] = float(v['D'])
            elif v['given'] == 'Sc':
                f.update(alphal=1.0 / max(float(v['Sc']), 1e-12), alphat=1.0 / max(float(v['Sct']), 1e-12))
            if ctx.fluid_region:
                f['region'] = ctx.fluid_region
            f.update(executeControl='timeStep', executeInterval=1, writeControl='writeTime')
            body.setdefault('functions', {})['carry_' + v['name']] = f
            body['functions']['mean_' + v['name']] = dict({'type': 'volFieldValue', 'libs': S.Raw('libs            ("libfieldFunctionObjects.so");'), 'fields': [v['name']], 'operation': 'volAverage',
                                                           'cellZone': 'all', 'writeFields': False, 'writeControl': 'timeStep', 'writeInterval': 1, 'log': False}, **({'region': ctx.fluid_region} if ctx.fluid_region else {}))
    elif name == 'system/fvSchemes':
        b = 'bounded ' if ctx.steady else ''
        for n in names:
            body['divSchemes']['div(phi,%s)' % n] = b + ('Gauss upwind' if ctx.m['numerics']['accuracy'] == 'robust' else 'Gauss limitedLinear01 1' if not ctx.steady else 'Gauss limitedLinear 1')
    elif name == 'system/fvSolution':
        group = '"(%s)"' % '|'.join(names)
        body['solvers'][group] = {'solver': 'PBiCGStab', 'preconditioner': 'DILU', 'tolerance': 1e-10, 'relTol': 0.01, 'minIter': 1}
        if ctx.steady:
            body['relaxationFactors'].setdefault('equations', {})[group] = 0.9


def files(ctx, files):
    zones = {}
    for r, v in items(ctx):
        if v['part']:
            made = _zones.shape(v) or {'type': 'lookup', 'name': v['shape'][len('zone_'):], 'zoneType': 'cell'}
            zones['part_' + v['name']] = dict(made, values={v['name']: float(v['partValue'])})
    if zones:
        files['system/setFieldsDict.tracers'] = S.foam_file('dictionary', 'system', 'setFieldsDict.tracers', {'zones': zones})


def commands(ctx):
    if not any(v['part'] for _, v in items(ctx)):
        return []
    region, folder = (' -region ' + ctx.fluid_region, ctx.fluid_region + '/') if ctx.fluid_region else ('', '')
    return [('setFields%s -dict system/%ssetFieldsDict.tracers' % (region, folder), 'initialising the passive scalars')]


def problems(ctx, roles, add):
    names = [v['name'] for _, v in items(ctx)]
    own = set(getattr(ctx, 'species', []))
    for r, v in items(ctx):
        path = 'px.scalars.items.%s.' % r
        if not re.match(r'^[A-Za-z][A-Za-z0-9]*$', str(v['name'])) or v['name'] in TAKEN or v['name'] in own:
            add('error', path + 'name', '"%s" is not a valid scalar name: use letters and digits, and not the name of another field' % v['name'])
        if names.count(v['name']) > 1:
            add('error', path + 'name', 'two scalars are named %s' % v['name'])
        if v['given'] == 'D' and ctx.turbulent:
            add('warning', path + 'given', '%s: a constant diffusion coefficient excludes turbulent diffusion: use the Schmidt number' % v['name'])
        if v['part']:
            _zones.problems(ctx, v, path[:-1], 'the initial region of ' + str(v['name']), add)


def monitor_fields(ctx, kind, options):
    return options + [[v['name'], 'Passive scalar ' + v['name']] for _, v in items(ctx)]


def monitors(ctx, case, thin):
    series = []
    for _, v in items(ctx):
        rows = thin(fl.history(ctx, case, 'mean_' + v['name'], 'volFieldValue.dat'))
        if rows:
            series.append({'name': v['name'], 'time': [r[0] for r in rows], 'y': [r[1] for r in rows]})
    return [{'id': 'scalars_mean', 'name': 'Mean concentration of the passive scalars', 'kind': 'volume', 'quantity': 'amount', 'unit': '-', 'what': 'volume average', 'series': series}] if series else []


def results(ctx):
    return {v['name']: ('Passive scalar ' + v['name'], '-') for _, v in items(ctx)}
