# SPDX-License-Identifier: GPL-3.0-or-later
"""Properties that change with the temperature (and the pressure) for the gas or liquid with energy: a gas or a liquid of a
library, polynomials, a table, a real gas (_thermo.py); and the heat of friction inside the fluid (viscous heating).

The buoyant flow (buoyant.py) has the same materials under its own density list; both keep them in px.properties."""
import setup as S
from physics import _thermo

ADDITION = ('properties', 'Temperature-dependent fluid properties',
            'Density, heat capacity, viscosity and conductivity from a gas and liquid library, polynomials, a table or a real-gas equation of state, instead of constant values.'
            '')


def defaults(model):
    return dict(_thermo.defaults(), on=False)


def fits(ctx):
    return ctx.m['physics'].get('flow') == 'compressible'


def switch(case, model, on):
    if on:
        model['physics']['densityLaw'] = 'perfectGas'       # (the pressure counts from vacuum from here on)
        S.gauge_or_absolute(model, True)


def context(ctx):
    v = ctx.px('properties')
    ctx.material = v
    ctx.absolute = True
    _thermo.take_over(ctx, v)


def change(ctx, name, body):
    if name == 'constant/physicalProperties':
        body['thermoType'], body['mixture'] = _thermo.body(ctx.material)
    elif name == 'system/fvConstraints':
        limits(ctx, ctx.material, body)


def limits(ctx, v, body):
    """The run stops outside the tables of a real gas: keep the state inside them."""
    if v['material'] == 'real':
        lo, hi, _, _ = _thermo.grid(v)
        if 'limitPressure' in body:
            body['limitPressure'] = {'type': 'limitPressure', 'min': lo[0] * 1.0001, 'max': hi[0] * 0.9999}
        body['limitTemperature'].update(min=lo[1] * 1.0001, max=hi[1] * 0.9999)


def sections(ctx, sections):
    fluid = S.section(sections, 'fluid')
    S.drop_fields(S.section(sections, 'physics'), 'physics.densityLaw')
    S.drop_fields(fluid, *_thermo.FLUID_FIELDS)
    fluid['fields'] = _thermo.fields('px.properties', ctx.material) + [derived(ctx)] + [f for f in fluid['fields'] if f.get('type') != 'info']


def derived(ctx):
    return S._field(None, 'At initial conditions', 'info', 'density %.4g kg/m3, heat capacity %.4g J/(kg K), viscosity %.3g Pa s, conductivity %.3g W/(m K), Prandtl number %.3g'
                    % (ctx.rho, ctx.Cp, ctx.mu, ctx.mu * ctx.Cp / ctx.Pr if ctx.Pr > 0 else 0.0, ctx.Pr))


def problems(ctx, roles, add):
    material_problems(ctx, ctx.material, add)


def material_problems(ctx, v, add):
    for key, text in _thermo.faults(v):
        add('error', 'px.properties.' + key, text)
    temps = [float(ctx.m['initial']['T'])]
    for p in ctx.patches:
        b = S.bvalues(ctx, p)
        temps += [float(b[k]) for k in ('T', 'T0') if k in b and (k != 'T' or b.get('role') != 'wall' or b.get('thermal') == 'temperature')]
    span = {'polynomial': ('polyLow', 'polyHigh'), 'gasLevel': ('Tlow', 'Thigh'), 'real': ('Tlow', 'Thigh')}.get(v['material'])
    try:
        lo, hi = (float(v[span[0]]), float(v[span[1]])) if span else (lambda r: (r[0][0], r[-1][0]))(_thermo.table_rows(v['table'])) \
            if v['material'] == 'table' else (200.0, 3500.0) if v['material'] == 'gasJanaf' else (0.0, 1e9)
    except ValueError:
        return
    out = [t for t in temps if not lo <= t <= hi]
    if out:
        add('warning', 'px.properties.material', 'a temperature in the case (%g K) lies outside the range of the property data (%g to %g K): the end values are used there'
            % (out[0], lo, hi))
