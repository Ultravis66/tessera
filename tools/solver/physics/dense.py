# SPDX-License-Identifier: GPL-3.0-or-later
"""A gas or liquid with so many particles that they take up room and press on each other: fluidised beds, hoppers,
risers, cyclones with much dust (OpenFOAM's incompressibleDenseParticleFluid with its MPPIC cloud; 13 and 14 take the same
files, those of incompressibleDenseParticleFluid/cyclone and GoldschmidtMPPIC).

The particles themselves (sizes, sources, walls, packing) are the addition particles.py, which this flow switches on. The
solver names every field of the fluid but the pressure after its phase (U.air): the files setup.py makes for the
incompressible flow are renamed here.
"""
import re

import setup as S

FLOW = ('dense', 'Dense particulate flow (fluidised beds, hoppers)',
        'gas or liquid flow with a high particle volume fraction, where displacement and particle contact matter (fluidised bed, riser, hopper). For dilute particles: use a single-phase flow with Particles enabled.'
        '')
TIMES = ('transient',)
MODELS = ('laminar', 'kEpsilon', 'kOmegaSST', 'Smagorinsky', 'kEqn')      # what OpenFOAM has for a fluid that shares its room
NAMES = r'(?<![\w.:])(U|k|omega|epsilon|nut|nuTilda)(?![\w.:(])'


def defaults(model):
    return {'maxAlpha': 0.9}


def switch(case, model, on):
    model.setdefault('px', {}).setdefault('particles', {})['on'] = bool(on)
    if on:
        if model['physics']['turbulence'] not in MODELS:
            model['physics']['turbulence'] = 'laminar'
        model['initial']['potentialFlow'] = False


def context(ctx):
    name = str(ctx.m['physics'].get('fluid', 'air'))
    ctx.dense_phase = name if re.match(r'^[A-Za-z]\w*$', name) and name != 'custom' else 'fluid'
    ctx.solver = 'incompressibleDenseParticleFluid'
    ctx.flux = 'alphaPhi.' + ctx.dense_phase
    ctx.driven = True


def roles(ctx):
    return ['wall', 'velocityInlet', 'pressureOutlet', 'symmetry', 'periodic']


def field_bc(ctx, field, patch, b, init):
    if field == 'p' and b['role'] != 'pressureOutlet':
        return {'type': 'fixedFluxPressure', 'value': S.uniform(init['p'])}


def named(ctx, text):
    """The names of the fluid's fields with that of the phase."""
    return re.sub(NAMES, lambda m: '%s.%s' % (m.group(1), ctx.dense_phase), text)


def change(ctx, name, body):
    ph = ctx.dense_phase
    if name.startswith('0/'):
        for patch, bc in body['boundaryField'].items():
            if not isinstance(bc, dict):
                continue
            if name == '0/U' and bc.get('type') == 'fixedValue' and ctx.boundary(patch).get('role') == 'velocityInlet':
                # the speed given is that of the flow over the whole section, also where particles take part of it
                bc.update(type='interstitialInletVelocity', inletVelocity=bc['value'], phi='phi.' + ph, alpha='alpha.' + ph)
            elif name == '0/U' and bc.get('type') == 'surfaceNormalFixedValue':
                # the same for a speed normal to the inlet, whatever its shape: the flow is the speed times the area
                speed = -float(re.search(r'-?[\d.eE+-]+$', str(bc['refValue'])).group(0))
                bc.clear()
                bc.update(type='flowRateInletVelocity', meanVelocity=speed, alpha='alpha.' + ph, value=S.uniform([0.0, 0.0, 0.0]))
            elif bc.get('type') in ('pressureInletOutletVelocity', 'inletOutlet', 'outletInlet', 'flowRateInletVelocity', 'pressureInletVelocity'):
                bc['phi'] = 'phi.' + ph
            elif bc.get('type') in ('turbulentMixingLengthFrequencyInlet', 'turbulentMixingLengthDissipationRateInlet'):
                bc.update(phi='phi.' + ph, k='k.' + ph)
            elif bc.get('type') == 'turbulentIntensityKineticEnergyInlet':
                bc.update(phi='phi.' + ph, U='U.' + ph)
    elif name == 'constant/physicalProperties':
        nu = body.get('nu', ctx.nu)
        body.clear()
        body.update({'continuousPhaseName': ph, 'rho.' + ph: ctx.rho, 'viscosityModel': 'constant', 'nu': nu})
    elif name == 'system/fvSchemes':
        div = {}
        for k, v in body['divSchemes'].items():
            if k == 'div((nuEff*dev2(T(grad(U)))))':
                k = 'div(((alpha.%s*nuEff.%s)*dev2(T(grad(U.%s)))))' % (ph, ph, ph)
            else:
                k = re.sub(r'^div\(phi,(\w+)\)$', r'div(alphaPhi.%s,\1.%s)' % (ph, ph), k)
            div[k] = v
        div['div(phiGByA,cloud:alpha)'] = 'Gauss linear'
        body['divSchemes'] = div
        body['d2dt2Schemes'] = {'default': 'Euler'}
        body['gradSchemes'] = {re.sub(r'^grad\((U|k|omega|epsilon)\)$', r'grad(\1.%s)' % ph, k): v for k, v in body['gradSchemes'].items()}
    elif name == 'system/fvSolution':
        solvers = {}
        for k, v in body['solvers'].items():
            if k == 'Phi':
                continue
            m = re.match(r'^"\((.*)\)(Final)?"$', k)
            solvers['"(%s).%s%s"' % (m.group(1), ph, m.group(2) or '') if m else k] = v
        body['solvers'] = {'alpha.' + ph: {'max': float(ctx.px('dense')['maxAlpha'])}, **solvers,
                           '"cloud:alpha.*"': {'solver': 'GAMG', 'smoother': 'GaussSeidel', 'tolerance': 1e-6, 'relTol': 0.1}}
        body.pop('potentialFlow', None)
        if not ctx.fixes_pressure():
            body['PIMPLE'].update(pRefCell=0, pRefValue=0)
    elif name == 'system/controlDict':
        functions = body.get('functions') or {}
        for k in [k for k, f in functions.items() if isinstance(f, dict) and f.get('type') in ('forces', 'forceCoeffs', 'yPlus', 'wallShearStress')]:
            functions.pop(k)                # (they look for the fields of a flow without a phase)
        for q in ctx.patches:               # the pressure below a bed carries its weight: always recorded
            if ctx.role(q) in ('velocityInlet', 'massFlowInlet'):
                functions.setdefault('pressure_' + q['name'], {
                    'type': 'surfaceFieldValue', 'libs': S.Raw('libs            ("libfieldFunctionObjects.so");'), 'select': 'patch',
                    'patch': q['name'], 'fields': ['p'], 'operation': 'areaAverage', 'writeFields': False,
                    'writeControl': 'timeStep', 'writeInterval': 1, 'log': False})
        body['functions'] = functions
        for f in functions.values():
            for k, v in (f.items() if isinstance(f, dict) else ()):
                if k in ('fields', 'field', 'U'):
                    if isinstance(v, list):
                        f[k] = [named(ctx, str(x)) for x in v]
                    else:
                        f[k] = type(v)(named(ctx, str(v))) if isinstance(v, str) else v


def files(ctx, files):
    ph = ctx.dense_phase
    for name in [n for n in files if n.startswith('0/') and n != '0/p' and not n.startswith('0/point') and '.' not in n]:
        text = files.pop(name)
        files[name + '.' + ph] = re.sub(r'(object\s+)%s;' % name[2:], r'\g<1>%s.%s;' % (name[2:], ph), text)
    files['constant/momentumTransport.' + ph] = files.pop('constant/momentumTransport').replace('momentumTransport;', 'momentumTransport.%s;' % ph)


def sections(ctx, sections):
    physics = S.section(sections, 'physics')
    for f in physics['fields']:
        if f['path'] == 'physics.turbulence':
            f['options'] = [o for o in f['options'] if o[0] in MODELS]
    S.drop_fields(S.section(sections, 'initial'), 'initial.potentialFlow')


def problems(ctx, roles, add):
    if ctx.m['physics']['turbulence'] not in MODELS:
        add('error', 'physics.turbulence', 'this turbulence model is not available for dense particulate flow: use laminar, k-epsilon, k-omega SST, Smagorinsky or the k-equation model')
    if ctx.body or ctx.free_rotation:
        add('error', 'physics.bodyMotion', 'a flow-driven body is not available in dense particulate flow: OpenFOAM calculates the force on a body from single-phase fluid fields')
    if ctx.m['monitors'].get('forcePatches'):
        add('warning', 'monitors.forcePatches', 'wall forces are not recorded in dense particulate flow (OpenFOAM\'s forces function does not account for the phase fraction)')


def results(ctx):
    return {'alpha.' + ctx.dense_phase: ('Volume fraction of the fluid', '-')}
