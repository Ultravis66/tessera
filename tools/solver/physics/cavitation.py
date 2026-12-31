# SPDX-License-Identifier: GPL-3.0-or-later
"""Cavitation in a flow with a free surface: liquid that boils where the pressure falls below its vapour pressure, and
condenses where it rises again (OpenFOAM's fvModel VoFCavitation, 13 and 14, for incompressibleVoF and compressibleVoF).

One of the two fluids is the liquid (the heavier one), the other its vapour. The pressures of the case count from vacuum
once this is on. OpenFOAM has the models of Schnerr and Sauer, Kunz, Merkle and (with energy) Saito; it has none of Zwart.
"""
import setup as S

from . import _fluids as fl

ADDITION = ('cavitation', 'Cavitation',
            'Phase change between liquid and vapour where the pressure falls below the vapour pressure. For orifices, valves, hydrofoils, pumps and propellers. One fluid is the liquid, the other its vapour; pressures are then absolute.'
            '')

MODELS = {
    'SchnerrSauer': 'Schnerr-Sauer (bubble growth from nuclei; recommended)',
    'Kunz': 'Kunz (rates scaled by free-stream velocity and time)',
    'Merkle': 'Merkle (rates scaled by free-stream velocity and time)',
    'Saito': 'Saito (rates from kinetic theory)',
}


def defaults(model):
    return {'model': 'SchnerrSauer', 'pSatBy': 'liquid', 'liquid': 'H2O', 'T': 293.15, 'pSat': 2339.0,
            'n': 1.6e13, 'dNuc': 2.0e-6, 'Cc': 1.0, 'Cv': 1.0,
            'UInf': 10.0, 'L': 0.1, 'KunzCc': 1000.0, 'KunzCv': 1000.0, 'MerkleCc': 80.0, 'MerkleCv': 1e-3,
            'Ca': 0.1, 'alphaNuc': 0.001, 'SaitoCc': 1.0, 'SaitoCv': 1.0}


def fits(ctx):
    return ctx.m['physics']['flow'] in ('vof', 'compressible_vof')


def context(ctx):
    ctx.absolute = True


def switch(case, model, on):
    if model['physics']['flow'] == 'vof':
        S.gauge_or_absolute(model, on)


def changed(case, model, path, value):
    # (choosing the flow takes the pressures of the plain two-fluid flow back to gauge)
    if path == 'physics.flow' and value == 'vof':
        S.gauge_or_absolute(model, True)


def liquid(ctx):
    """(name, density) of the liquid and of the vapour: the heavier and the lighter fluid."""
    a, b = (ctx.phase1, ctx.rho1), (ctx.phase2, ctx.rho2)
    return (a, b) if a[1] >= b[1] else (b, a)


def temperature(ctx):
    """The temperature the vapour pressure is taken at for the advice (with energy it follows the field)."""
    return float(ctx.m['initial']['T']) if ctx.compressible else float(ctx.px('cavitation')['T'])


def vapour_pressure(ctx):
    v = ctx.px('cavitation')
    return fl.saturation(v['liquid'], temperature(ctx)) if v['pSatBy'] == 'liquid' else float(v['pSat'])


def fv_models(ctx):
    v = ctx.px('cavitation')
    name = v['model'] if v['model'] != 'Saito' or ctx.compressible else 'SchnerrSauer'
    p = vapour_pressure(ctx)
    c = {'liquid': liquid(ctx)[0][0], 'pSat': float('%.6g' % (p or 0.0))}
    if ctx.compressible and v['pSatBy'] == 'liquid':
        c['pSat'] = dict(zip(('type', 'A', 'B', 'C'), ('Antoine',) + fl.antoine(v['liquid'], temperature(ctx))))      # (by the temperature of each cell)
    if name == 'SchnerrSauer':
        c.update(n=float(v['n']), dNuc=float(v['dNuc']), Cc=float(v['Cc']), Cv=float(v['Cv']))
    elif name == 'Saito':
        c.update(Ca=float(v['Ca']), alphaNuc=float(v['alphaNuc']), Cc=float(v['SaitoCc']), Cv=float(v['SaitoCv']))
    else:
        c.update(UInf=float(v['UInf']), tInf=float('%.6g' % (float(v['L']) / max(float(v['UInf']), 1e-12))), Cc=float(v[name + 'Cc']), Cv=float(v[name + 'Cv']))
    return {'cavitation': {'type': ('compressible::' if ctx.compressible else '') + 'VoFCavitation', 'model': name,
                           name + ('' if int(S.openfoam_version()) >= 14 else 'Coeffs'): c}}


def sections(ctx, sections):
    f, v = S._field, ctx.px('cavitation')
    base = 'px.cavitation.'
    (lname, lrho), (vname, vrho) = liquid(ctx)
    p = vapour_pressure(ctx)
    models = [[k, t] for k, t in MODELS.items() if k != 'Saito' or ctx.compressible]
    fields = [
        f(None, 'Phases', 'info', 'liquid: %s (%.4g kg/m3); vapour: %s (%.4g kg/m3)' % (lname, lrho, vname, vrho)),
        f(base + 'model', 'Cavitation model', 'choice', v['model'], options=models,
          help='Schnerr-Sauer requires only the nuclei density and diameter and suits most cases. Kunz and Merkle scale their rates with a reference velocity and length of the case and need calibration.'
               ''),
        f(base + 'pSatBy', 'Vapour pressure', 'choice', v['pSatBy'], options=[['liquid', 'From liquid library at temperature'], ['given', 'User-defined']]),
    ]
    if v['pSatBy'] == 'liquid':
        fields.append(f(base + 'liquid', 'Liquid', 'choice', v['liquid'], options=fl.liquid_options()))
        if not ctx.compressible:
            fields.append(f(base + 'T', 'Temperature', 'number', v['T'], unit='K', min=1, help='Liquid temperature; 20 C is 293.15.'))
        fields.append(f(None, 'Resulting vapour pressure', 'info', ('%.5g Pa at %.5g K' % (p, temperature(ctx)) + (', evaluated at the temperature of each cell' if ctx.compressible else '')) if p
                        else 'no vapour pressure at %.5g K: solid or above the critical point' % temperature(ctx)))
    else:
        fields.append(f(base + 'pSat', 'Saturation pressure', 'number', v['pSat'], unit='Pa abs', min=0, help='Water: 2339 Pa at 20 C, 1228 at 10 C, 12350 at 50 C.'))
    if v['model'] == 'SchnerrSauer' or (v['model'] == 'Saito' and not ctx.compressible):
        fields += [
            f(base + 'n', 'Nuclei number density', 'number', v['n'], unit='1/m3', min=1, help='Number of nuclei per cubic metre of liquid: 1.6e13 is typical for tap water; lower for degassed water.'),
            f(base + 'dNuc', 'Nucleus diameter', 'number', v['dNuc'], unit='m', min=1e-12, help='Typical: 2e-6 m.'),
            f(base + 'Cv', 'Vaporisation coefficient', 'number', v['Cv'], unit='-', min=0, help='1 is the model as published.'),
            f(base + 'Cc', 'Condensation coefficient', 'number', v['Cc'], unit='-', min=0, help='1 is the model as published; 0.1 to 0.2 gives cavities that extend further downstream.'),
        ]
    elif v['model'] == 'Saito':
        fields += [f(base + 'Ca', 'Interfacial area coefficient', 'number', v['Ca'], unit='1/m', min=0, help='OpenFOAM default: 0.1.'),
                   f(base + 'alphaNuc', 'Nuclei volume fraction', 'number', v['alphaNuc'], unit='-', min=0, max=1, help='OpenFOAM default: 0.001.'),
                   f(base + 'SaitoCv', 'Vaporisation coefficient', 'number', v['SaitoCv'], unit='-', min=0), f(base + 'SaitoCc', 'Condensation coefficient', 'number', v['SaitoCc'], unit='-', min=0)]
    else:
        m = v['model']
        fields += [f(base + 'UInf', 'Free-stream velocity', 'number', v['UInf'], unit='m/s', min=1e-12, help='Velocity of the undisturbed flow, or in the orifice.'),
                   f(base + 'L', 'Characteristic length', 'number', v['L'], unit='m', min=1e-12, help='Chord, diameter or orifice length. Length divided by velocity is the time scale of the rates.'),
                   f(base + m + 'Cv', 'Vaporisation constant', 'number', v[m + 'Cv'], unit='-', min=0, help='%s in the OpenFOAM tutorial.' % ('1000' if m == 'Kunz' else '0.001')),
                   f(base + m + 'Cc', 'Condensation constant', 'number', v[m + 'Cc'], unit='-', min=0, help='%s in the OpenFOAM tutorial.' % ('1000' if m == 'Kunz' else '80'))]
    U = ctx.reference_speed(fallback=None)
    out = [S.bvalues(ctx, q) for q in ctx.patches if ctx.role(q) == 'pressureOutlet']
    if U and p and out:
        fields.append(f(None, 'Cavitation number', 'info', '%.3g = (outlet pressure - vapour pressure) / (1/2 density velocity^2), at %.4g m/s: below about 1 to 2 cavitation is expected at bodies and edges'
                        % ((float(out[0]['p']) - p) / (0.5 * lrho * U * U), U)))
    S.insert_section(sections, 'fluid', {'id': 'cavitation', 'title': 'Cavitation', 'fields': fields})


def problems(ctx, roles, add):
    v, p = ctx.px('cavitation'), vapour_pressure(ctx)
    if p is None:
        add('error', 'px.cavitation.' + ('liquid' if ctx.compressible else 'T'), 'this liquid has no vapour pressure at %.5g K' % temperature(ctx))
        return
    if v['model'] == 'Saito' and not ctx.compressible:
        add('warning', 'px.cavitation.model', 'the Saito model applies to the compressible two-phase flow only: Schnerr-Sauer is used')
    (lname, lrho), (vname, vrho) = liquid(ctx)
    start = float(ctx.m['initial']['p'])
    if start <= p:
        add('warning', 'initial.p', 'the initial pressure of %.4g Pa is not above the vapour pressure (%.4g Pa): all the liquid would vaporise immediately' % (start, p))
    for q in ctx.patches:
        role, b = roles[q['name']], S.bvalues(ctx, q)
        key = {'pressureOutlet': 'p', 'atmosphere': 'p0', 'totalPressureInlet': 'p0'}.get(role)
        if key and float(b[key]) < 2 * p:
            add('warning', 'boundaries.%s.%s' % (q['name'], key), '%s: %.4g Pa is %s the vapour pressure (%.4g Pa): pressures are absolute here, 1 atm is 101325'
                % (q['name'], float(b[key]), 'below' if float(b[key]) < p else 'close to', p))
    if v['pSatBy'] == 'liquid' and vrho > 0:
        true = p * fl.NAMED['vapour']['W'] / (fl.R * temperature(ctx)) if v['liquid'] == 'H2O' else None
        if true and vrho > 20 * true and not ctx.compressible and vrho < 1.3:
            add('warning', 'physics.rho2' if vname == ctx.phase2 else 'physics.rho1',
                'the vapour density is set to %.3g kg/m3; saturated steam at this temperature has %.3g. A higher vapour density (up to about 1) improves stability and has little effect on the cavity while it remains far below the liquid density'
                '' % (vrho, true))
    if vrho > 1.3 and not ctx.compressible:
        add('warning', 'physics.rho2' if vname == ctx.phase2 else 'physics.rho1', '%s represents the vapour, but %.3g kg/m3 is too high for a vapour: select "Water vapour" for it' % (vname, vrho))
