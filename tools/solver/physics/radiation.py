# SPDX-License-Identifier: GPL-3.0-or-later
"""Heat radiation in a fluid with energy: P1, discrete ordinates (fvDOM) and view factors, with an emissivity per wall.

Follows fluid/hotRadiationRoom, hotRadiationRoomFvDOM and concentricCylinders (a transparent gap) of OpenFOAM 13 and 14.
Neither version has a model of the sun: sunlight goes in as a heat flux on the walls it falls on (or, with view factors, as
the radiation a wall receives from outside)."""
import math

import setup as S
from physics import _zones
from physics import _fluids as fl

ADDITION = ('radiation', 'Thermal radiation', 'Radiative heat transfer between walls and with an absorbing gas: relevant above about 200 C, in flames, furnaces and vacuum, and alongside natural convection.')
SIGMA = 5.670374e-8
MODELS = [['P1', 'P1 (fast; for absorbing gases, smoke, flames)'], ['fvDOM', 'Discrete ordinates (any optical thickness; slower)'],
          ['viewFactor', 'Surface-to-surface, view factors (transparent gas)']]
# Planck mean absorption coefficients (1/(m atm)) as polynomials in 1/T, of OpenFOAM's pool-fire tutorials (after RADCAL)
GASES = {
    'CO2': (True, '18.741 -121.31e3 273.5e6 -194.05e9 56.31e12 -5.8169e15'), 'H2O': (True, '-0.23093 -1.12390e3 9.4153e6 -2.99885e9 0.51382e12 -1.868e10'),
    'CH4': (False, '6.6334 -0.0035686 1.6682e-8 2.5611e-10 -2.6558e-14 0'),
}


def defaults(model):
    return {'on': False, 'model': 'P1', 'absorption': 'constant', 'a': 0.1, 'scatter': 0.0, 'nPhi': 3, 'nTheta': 4, 'every': 0, 'still': False, 'faces': 10}


def fits(ctx):
    return _zones.with_energy(ctx) and not ctx.density_based


def gases(ctx):
    """The gases of the mixture whose absorption is known (a flow with species)."""
    return [g for g in GASES if g in getattr(ctx, 'species', [])]


def context(ctx):
    v = ctx.px('radiation')
    ctx.radiation = v['model']
    ctx.radiation_every = every(ctx, v)
    field = {'P1': 'G', 'fvDOM': 'IDefault', 'viewFactor': 'qr'}[v['model']]
    ctx.fields.append(field)
    ctx.dims[field] = '[1 0 -3 0 0 0 0]'
    if v['still']:
        ctx.driven = True


def start(ctx, init):
    init.update(G=4 * SIGMA * float(ctx.m['initial']['T']) ** 4, IDefault=0.0, qr=0.0)


def boundary_fields(ctx, role, fields):
    if role == 'wall':
        fields = fields + [S.F('emissivity', 'Emissivity', 'number', 0.9, '-', 'Fraction of black-body emission: 0.9 paint, brick, skin, oxidised steel; 0.3 dull metal; 0.05 polished metal. The absorptivity of the wall is equal to this value.'
                               '', min=0)]
        if ctx.radiation == 'viewFactor':
            fields.append(S.F('qro', 'External radiation', 'number', 0.0, 'W/m2', 'Incident radiation on this wall from outside the model, e.g. solar radiation through a window (up to 1000).', min=0))
    return fields


def field_bc(ctx, field, patch, b, init):
    e = float(b.get('emissivity', 0.9)) if b['role'] == 'wall' else 1.0        # (an opening: the black surroundings at the temperature there)
    given = {'emissivityMode': 'lookup', 'emissivity': S.uniform(min(max(e, 0.0), 1.0))}
    if field == 'G':
        return dict({'type': 'MarshakRadiation', 'T': 'T'}, **given, value=S.uniform(0))
    if field == 'IDefault':
        return dict({'type': 'greyDiffusiveRadiation', 'T': 'T'}, **given, value=S.uniform(0))
    if field == 'qr':
        return dict({'type': 'greyDiffusiveRadiationViewFactor', 'qro': S.uniform(float(b.get('qro', 0) or 0))}, **given, value=S.uniform(0))
    if field == 'T' and S.is_coupled(patch):
        return {'type': 'coupledTemperature', 'qr': 'qr', 'qrNbr': 'none', 'value': S.uniform(init['T'])}


def fv_models(ctx):
    return {'radiation': {'type': 'radiation', 'libs': S.Raw('libs            ("libradiationModels.so");')}}


def every(ctx, v):
    n = int(v['every'])
    return n if n > 0 else 1 if v['model'] == 'P1' else 10


def files(ctx, files):
    v = ctx.px('radiation')
    body = {'radiation': 'on', 'radiationModel': v['model'], 'solverFreq': every(ctx, v)}
    sub = '' if S.openfoam_version() != '13' else 'Coeffs'
    if v['model'] == 'fvDOM':
        body['fvDOM' + sub] = {'nPhi': max(1, int(v['nPhi'])), 'nTheta': max(1, int(v['nTheta'])), 'tolerance': 1e-3, 'maxIter': 10}
    if v['model'] == 'viewFactor':
        body['viewFactor' + sub] = {'smoothing': True, 'constantEmissivity': True}
    known = gases(ctx)
    a = float(v['a']) if v['model'] != 'viewFactor' else 0.0
    if v['absorption'] == 'gases' and known and v['model'] != 'viewFactor':
        body['absorptionEmissionModel'] = 'greyMean'
        body['greyMean' + sub] = dict({'lookUpTableFileName': 'none', 'EhrrCoeff': 0.0}, **{g: {
            'Tcommon': 200, 'Tlow': 200, 'Thigh': 2500, 'invTemp': GASES[g][0], 'loTcoeffs': '(0 0 0 0 0 0)', 'hiTcoeffs': '(%s)' % GASES[g][1]} for g in known})
    else:
        # (the solver divides by the absorption: a transparent gas is one that absorbs next to nothing)
        body['absorptionEmissionModel'] = 'constant'
        body['constant' + sub] = {'absorptivity': max(a, 1e-8), 'emissivity': max(a, 1e-8), 'E': 0}
    body['scatterModel'] = 'none'
    if v['model'] == 'P1' and max(float(v['scatter']), 0.0 if v['absorption'] == 'gases' and known else a) < 0.01:
        # P1 divides by absorption plus scattering: beside a flame, in air that takes up nothing, the equation for G was
        # solved to noise and the run failed within 5 steps. A mean free path of 100 m changes nothing else.
        body.update(scatterModel='constant', sigma=0.01, C=0)
    elif float(v['scatter']) > 0 and v['model'] == 'P1':
        body.update(scatterModel='constant', sigma=float(v['scatter']), C=0)
    body['sootModel'] = 'none'
    files['constant/radiationProperties'] = S.foam_file('dictionary', 'constant', 'radiationProperties', body)
    if v['model'] == 'viewFactor':
        n = max(1, int(v['faces']))
        body = {'writeFacesAgglomeration': True, 'debug': 0, 'dumpRays': False, 'writeViewFactorMatrix': False}
        for p in ctx.patches:
            if ctx.role(p) != 'constraint':
                body[p['name']] = {'nFacesInCoarsestLevel': max(1, int(math.ceil(p['faces'] / n))), 'featureAngle': 10}
        files['system/viewFactorsDict'] = S.foam_file('dictionary', 'system', 'viewFactorsDict', body)


def region_files(ctx, files):
    """The walls shared with a solid: what the wall takes up by radiation goes into the solid."""
    for r in ctx.regions:
        name = '0/%s/T' % r
        if name in files:
            files[name] = files[name].replace('coupledTemperature;', 'coupledTemperature;\n        qrNbr           qr;')


def change(ctx, name, body):
    v = ctx.px('radiation')
    if name == 'system/fvSchemes' and v['model'] == 'fvDOM':
        body['divSchemes']['div(Ji,Ii_h)'] = 'Gauss upwind'
    elif name == 'system/fvSolution':
        key = {'P1': '"G.*"', 'fvDOM': '"Ii.*"'}.get(v['model'])
        if key:
            body['solvers'][key] = {'solver': 'PCG', 'preconditioner': 'DIC', 'tolerance': 1e-8, 'relTol': 0.05} if v['model'] == 'P1' \
                else {'solver': 'PBiCGStab', 'preconditioner': 'DILU', 'tolerance': 1e-6, 'relTol': 0.05}
        control = body.get('PIMPLE', {}).get('residualControl')
        if control:
            # (the strong exchange with the radiation makes the residual of the energy small long before the heat balance is
            # right: a slab of gas with P1 stopped after 56 iterations, 10 % out of balance, at the usual 1e-5)
            for k in list(control):
                if k.strip('"()') in ('h', 'e', 'h|e'):
                    control[k] = min(float(control[k]), 1e-5) * 0.01
        if v['still'] and 'PIMPLE' in body:
            body['PIMPLE']['flow'] = 'off'
            for k in [k for k in control or {} if k in ('p', 'p_rgh', 'U')]:
                del control[k]
    elif name == 'system/controlDict':
        walls = [p['name'] for p in ctx.patches if ctx.role(p) == 'wall']
        for w in walls:
            f = {'type': 'surfaceFieldValue', 'libs': S.Raw('libs            ("libfieldFunctionObjects.so");'), 'select': 'patch', 'patch': w,
                 'fields': ['qr'], 'operation': 'areaIntegrate', 'writeFields': False, 'writeControl': 'timeStep', 'writeInterval': 1, 'log': False}
            if ctx.fluid_region:
                f['region'] = ctx.fluid_region
            body.setdefault('functions', {})['radiation_' + w] = f


def monitors(ctx, case, thin):
    series = []
    for p in ctx.patches:
        rows = thin(fl.history(ctx, case, 'radiation_' + p['name'], 'surfaceFieldValue.dat')) if ctx.role(p) == 'wall' else []
        if rows:
            series.append({'name': p['name'], 'time': [r[0] for r in rows], 'y': [r[1] for r in rows]})
    return [{'id': 'radiation_q', 'name': 'Radiative heat flow at the walls', 'kind': 'surface', 'quantity': 'radiative heat flow', 'unit': 'W',
             'what': 'net absorbed per wall (negative: the wall emits more than it absorbs)', 'series': series}] if series else []


def commands(ctx):
    if ctx.px('radiation')['model'] != 'viewFactor':
        return []
    return [('faceAgglomerate', 'agglomerating wall faces for the view factors'), ('viewFactorsGen', 'calculating view factors')]


def changed(case, model, path, value):
    if path == 'px.radiation.model' and value == 'viewFactor':
        model['run']['cores'] = 1                           # (the view factors are worked out for the mesh in one piece)


def sections(ctx, sections):
    v = ctx.px('radiation')
    f = lambda key, label, type, **kw: S._field('px.radiation.' + key, label, type, v[key], **kw)      # noqa: E731
    fields = [f('model', 'Radiation model', 'choice', options=MODELS,
                help='P1 is valid for optically thick media (absorption coefficient x length above about 1) and overpredicts the heat flux in thin media. Discrete ordinates solve the transfer equation along fixed directions and are valid for any optical thickness. View factors: wall-to-wall exchange only, with a non-participating gas.'
                     '')]
    if v['model'] == 'fvDOM':
        fields += [f('nPhi', 'Azimuthal divisions per quadrant (nPhi)', 'number', min=1, help='2 to 4; higher values reduce the ray effect of small hot spots.'),
                   f('nTheta', 'Polar divisions (nTheta)', 'number', min=1, help='2 to 8; the polar axis is z. Use 1 for a flow that is uniform along z.'),
                   S._field(None, 'Rays', 'info', '%d transport equations, solved every %d steps' % (4 * int(v['nPhi']) * int(v['nTheta']), every(ctx, v)))]
    if v['model'] == 'viewFactor':
        fields.append(f('faces', 'Faces per agglomerated group', 'number', min=1, help='View factors are calculated between groups of faces. Cost and memory scale with the square of the number of groups: keep it below about 5000. The exchange is not exactly conservative in OpenFOAM: emitted and absorbed wall heat differed by 1.4 and 3.7 % in our tests.'
                                                                                   ''))
        total = sum(p['faces'] for p in ctx.patches if ctx.role(p) != 'constraint')
        fields.append(S._field(None, 'Number of face groups', 'info', 'about %d' % (total / max(1, int(v['faces'])))))
    else:
        options = [['constant', 'Constant']] + ([['gases', 'From the gas composition (%s)' % ', '.join(gases(ctx))]] if gases(ctx) else [])
        if len(options) > 1 or v['absorption'] != 'constant':
            fields.append(f('absorption', 'Gas absorption model', 'choice', options=options, help='From the gas composition: Planck mean absorption of carbon dioxide, water vapour and methane at the local temperature and concentration.'))
        if v['absorption'] == 'constant' or not gases(ctx):
            fields.append(f('a', 'Absorption coefficient', 'number', unit='1/m', min=0, help='Fraction absorbed per metre. 0: transparent (dry air, nitrogen). Room air 0.01; flue gas 0.2 to 0.5; smoke 1 and more.'))
        if v['model'] == 'P1':
            fields.append(f('scatter', 'Scattering coefficient', 'number', unit='1/m', min=0, help='Isotropic scattering by droplets, dust or soot. 0: none.'))
    fields += [f('every', 'Solution interval', 'number', unit='steps', min=0, help='Radiation is updated once per interval, in steps. 0: automatic (every step for P1, every 10th step for the other models).'),
               f('still', 'Fluid at rest (no flow solution)', 'bool', help='Only heat conduction and radiation are solved: for gaps without convection or an initial estimate.')]
    S.insert_section(sections, 'fluid', {'id': 'radiation', 'title': 'Thermal radiation', 'fields': fields})


def problems(ctx, roles, add):
    v = ctx.px('radiation')
    if v['model'] == 'viewFactor':
        if int(ctx.m['run'].get('cores', 1)) > 1:
            add('error', 'run.cores', 'view factors require an undecomposed mesh: run on one core, or use discrete ordinates')
        turned = [n for n, r in roles.items() if r in ('constraint', 'symmetry', 'periodic')]
        if turned:
            add('error', 'px.radiation.model', 'view factors do not support symmetry, wedge or periodic boundaries (%s): model the full geometry, or use discrete ordinates' % ', '.join(turned))
    if v['model'] == 'fvDOM' and any(r == 'symmetry' for r in roles.values()) and int(v['nTheta']) > 1:
        add('warning', 'px.radiation.model', 'with discrete ordinates a symmetry plane is not reflective (OpenFOAM lets the rays pass): valid only where nothing varies across it. Model the full geometry where that matters; for a flow that is uniform along z use 1 polar division'
                                             '')
    if v['model'] == 'P1' and v['absorption'] == 'constant':
        L = S.domain_length(ctx)
        if L and float(v['a']) * L < 0.5:
            add('warning', 'px.radiation.a', 'P1 overpredicts the heat flux in optically thin media (optical thickness = %.2g, below about 1): use discrete ordinates' % (float(v['a']) * L))
    for p in ctx.patches:
        b = S.bvalues(ctx, p)
        if roles[p['name']] == 'wall' and not 0 <= float(b.get('emissivity', 0.9)) <= 1:
            add('error', 'boundaries.%s.emissivity' % p['name'], '%s: the emissivity must be between 0 and 1' % p['name'])


def results(ctx):
    return {'G': ('Incident radiation (G)', 'W/m2'), 'qr': ('Net radiative wall heat flux', 'W/m2'), 'qin': ('Incident radiative wall heat flux', 'W/m2'),
            'qem': ('Emitted radiative wall heat flux', 'W/m2'), 'a': ('Gas absorption coefficient', '1/m')}
