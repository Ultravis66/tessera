# SPDX-License-Identifier: GPL-3.0-or-later
"""The heat through the walls of the fluid, recorded while it runs and written with each saved solution: W and W/m2, the wall
temperature, the heat transfer coefficient and the Nusselt number (the inputs of the walls themselves: _wallheat.py)."""
import setup as S
from physics import _wallheat
from physics import _fluids as fl

ADDITION = ('wallheat', 'Record wall heat flux',
            'Reports the heat flow of every wall in the run monitor (positive: into the fluid) and writes the wall heat flux as a result field.')


def defaults(model):
    return {'on': False, 'reference': False, 'Tref': 293.15, 'length': 1.0}


def fits(ctx):
    return _wallheat.offered(ctx) and ctx.m['physics'].get('flow') in ('compressible', 'buoyant', 'species', 'flame')


def walls(ctx):
    return [p['name'] for p in ctx.patches if ctx.role(p) == 'wall' and S.bvalues(ctx, p).get('motion') != 'slip']


def change(ctx, name, body):
    if name != 'system/controlDict' or not walls(ctx):
        return
    lib = S.Raw('libs            ("libfieldFunctionObjects.so");')
    f = body.setdefault('functions', {})
    every = {'writeControl': 'timeStep', 'writeInterval': 1, 'log': False}
    f['wallHeatFlux'] = dict({'type': 'wallHeatFlux', 'libs': lib, 'patches': walls(ctx), 'objects': S.Raw('objects         ();')}, **every)
    f['wallHeatFluxField'] = {'type': 'wallHeatFlux', 'libs': lib, 'patches': walls(ctx), 'executeControl': 'writeTime', 'writeControl': 'writeTime', 'log': False}
    for w in walls(ctx):
        f['Twall_' + w] = dict({'type': 'surfaceFieldValue', 'libs': lib, 'select': 'patch', 'patch': w, 'fields': ['T'],
                                'operation': 'areaAverage', 'writeFields': False}, **every)
    if ctx.fluid_region:
        for k in ['wallHeatFlux', 'wallHeatFluxField'] + ['Twall_' + w for w in walls(ctx)]:
            f[k]['region'] = ctx.fluid_region


def sections(ctx, sections):
    v = ctx.px('wallheat')
    fields = [S._field('px.wallheat.reference', 'Heat transfer coefficient and Nusselt number', 'bool', bool(v['reference']),
                       help='From the mean heat flux q and the mean temperature Tw of each wall: h = q/(Tw - T reference), Nu = h x length / conductivity of the fluid.')]
    if v['reference']:
        fields += [S._field('px.wallheat.Tref', 'Reference temperature', 'number', v['Tref'], unit='K', min=0, help='Fluid reference: the free-stream temperature, or the opposite wall temperature in a cavity.'),
                   S._field('px.wallheat.length', 'Reference length', 'number', v['length'], unit='m', min=0, help='Pipe diameter, cavity width or plate length.'),
                   S._field(None, 'Fluid thermal conductivity', 'info', '%.4g W/(m K)' % conductivity(ctx))]
    S.insert_section(sections, 'monitors', {'id': 'wallheat', 'title': 'Wall heat transfer', 'fields': fields})


def conductivity(ctx):
    return ctx.mu * ctx.Cp / ctx.Pr if ctx.Pr > 0 else 0.0


def heat_rows(path):
    """{time: {wall: heat flux in W/m2}} of one wallHeatFlux.dat (time, patch, min, max, Q, q)."""
    rows = {}
    try:
        with open(path) as f:
            for line in f:
                p = line.split()
                if len(p) >= 6 and not line.startswith('#'):
                    try:
                        rows.setdefault(float(p[0]), {})[p[1]] = float(p[5])
                    except ValueError:
                        continue
    except OSError:
        pass
    return rows.items()


def monitors(ctx, case, thin):
    v = ctx.px('wallheat')
    flux = {}
    for t, patches in fl.history(ctx, case, 'wallHeatFlux', 'wallHeatFlux.dat', read_rows=heat_rows):
        for name, q in patches.items():
            flux.setdefault(name, []).append((t, q))
    temperature = {w: dict((r[0], r[1]) for r in fl.history(ctx, case, 'Twall_' + w, 'surfaceFieldValue.dat')) for w in walls(ctx)}
    out = []

    def curves(key, name, quantity, unit, what, of):
        series = []
        for w in walls(ctx):
            rows = thin([(t, of(q, temperature[w].get(t))) for t, q in flux.get(w, []) if of(q, temperature[w].get(t)) is not None])
            if rows:
                series.append({'name': w, 'time': [r[0] for r in rows], 'y': [r[1] for r in rows]})
        if series:
            out.append({'id': 'wallheat_' + key, 'name': name, 'kind': 'surface', 'quantity': quantity, 'unit': unit, 'what': what, 'series': series})
    curves('q', 'Wall heat flux', 'heat flux', 'W/m2', 'average over each wall, positive into the fluid', lambda q, T: q)
    # (at a wall with a given heat flow the heat is right from the first step, the temperature tells when the run is steady)
    curves('T', 'Wall temperature', 'temperature', 'K', 'average over each wall', lambda q, T: T)
    if v['reference']:
        Tref, L, k = float(v['Tref']), float(v['length']), conductivity(ctx)
        h = lambda q, T: q / (T - Tref) if T is not None and abs(T - Tref) > 1e-6 else None                    # noqa: E731
        curves('h', 'Heat transfer coefficient', 'heat transfer coefficient', 'W/(m2 K)', 'mean flux over (mean wall temperature - %g K)' % Tref, h)
        curves('Nu', 'Nusselt number', 'Nusselt number', '-', 'h x %g m / %.4g W/(m K)' % (L, k),
               lambda q, T: None if h(q, T) is None else h(q, T) * L / k)
    return out


def problems(ctx, roles, add):
    v = ctx.px('wallheat')
    if v['reference'] and (float(v['length']) <= 0 or float(v['Tref']) <= 0):
        add('warning', 'px.wallheat.length', 'the reference length and temperature must be above zero to calculate the Nusselt number')


def results(ctx):
    return {'wallHeatFlux': ('Wall heat flux (into the fluid)', 'W/m2')}
