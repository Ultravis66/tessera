# SPDX-License-Identifier: GPL-3.0-or-later
"""Heat conduction in a solid with no flow (OpenFOAM's 'solid'): the case's own mesh is the solid.

Steady or over time. The surfaces have a fixed temperature, a heat flux, convection or radiation to the surroundings; heat can
be made inside, by an electric current too (OpenFOAM 14). Further layers or parts of another material are regions beside it
(regions.py). The properties, surfaces and sources are those of _solidprops.py, which the solid regions share."""
import setup as S
from physics import _solidprops as P

FLOW = ('solid', 'Heat conduction in a solid (no flow)', 'steady or transient conduction in a solid body, optionally with volumetric heat sources.')
LIKE = 'compressible'                       # has a temperature
ABSOLUTE = False
TIMES = ('steady', 'transient')             # ('solid' has no local time steps)


def defaults(model):
    m = S.SOLIDS['steel']
    return dict({'material': 'steel', 'rho': m['rho'], 'Cp': m['Cp'], 'kappa': m['kappa']}, **P.DEFAULTS)


def values(ctx):
    return ctx.px('solid')


def no_flow(ctx, solver, fields):
    """The context of a flow list entry that carries no fluid."""
    ctx.no_flow = True
    ctx.solver, ctx.fields = solver, fields
    ctx.tfields, ctx.turbulent, ctx.transition = (), False, False
    ctx.turb, ctx.model_name = S.TURBULENCE['laminar'], 'laminar'
    ctx.driven, ctx.pascal = True, True
    ctx.pressure_roles, ctx.open_roles = (), ()


def context(ctx):
    v = values(ctx)
    ctx.electric = v['source'] == 'electric' and P.electric_here()
    no_flow(ctx, 'solid', ['T'] + (['phi'] if ctx.electric else []))
    ctx.dims['phi'] = '[1 2 -3 0 0 -1 0]'
    ctx.energy = 'e'


def surfaces_are_walls(case, model):
    """Choosing a solid: every surface of the mesh is a surface of the solid (a symmetry stays one)."""
    for q in S.read_patches(case):
        if q['type'] in S.CONSTRAINT_TYPES:
            continue
        b = model['boundaries'].setdefault(q['name'], {})
        if b.get('role') != 'symmetry':
            b['role'] = 'wall'


def switch(case, model, on):
    if not on:
        return
    surfaces_are_walls(case, model)
    model['initial']['potentialFlow'] = False
    model['run'].update(adjustTimeStep=False, staged=False, sweep=False)
    model['physics']['rotation'] = model['physics']['bodyMotion'] = False
    model['monitors'].update(forcePatches=[], pressurePatches=[], flowRates=False)


def changed(case, model, path, value):
    mine = model.setdefault('px', {}).setdefault('solid', {}) if path.startswith('px.solid.') else None
    if path == 'px.solid.material' and value != 'custom':
        for k in ('rho', 'Cp', 'kappa'):
            mine[k] = S.SOLIDS[value][k]
        if value in P.CONDUCTIVITY:
            mine['sigma'] = P.CONDUCTIVITY[value]
    elif path in ('px.solid.rho', 'px.solid.Cp', 'px.solid.kappa'):
        mine['material'] = 'custom'


def roles(ctx):
    return ['wall', 'symmetry']


def role_words(ctx):
    return {'wall': 'Solid surface'}         # (free, held, loaded, heated or cooled: its inputs say which)


def boundary_fields(ctx, role, fields):
    if role != 'wall':
        return fields
    electric = ctx.px('solid')['source'] == 'electric' if ctx.physics.FLOW[0] == 'solid' else False
    shows = lambda key: (lambda b: any(f[0] == key for f in P.surface_fields(dict(P.SURFACE, **b), electric, ctx.steady, ctx.physics.FLOW[0] == 'solid')))    # noqa: E731
    more = {}                                                   # (label, type and help of each input, whatever condition it belongs to)
    for t, _ in P.THERMAL:
        for f in P.surface_fields(dict(P.SURFACE, thermal=t, electric='voltage'), electric, ctx.steady, ctx.physics.FLOW[0] == 'solid'):
            more.setdefault(f[0], f)
    order = [k for k in more if k not in ('electric', 'V')] + [k for k in ('electric', 'V') if k in more]
    more = {k: more[k] for k in order}
    return [S.F(k, f[1], f[2], P.SURFACE[k], f[4].get('unit'), f[4].get('help'), options=f[4].get('options'), when=shows(k), min=f[4].get('min')) for k, f in more.items()]


def start(ctx, init):
    init['phi'] = 0.0


def surface(ctx, patch):
    return dict(P.SURFACE, **{k: v for k, v in S.bvalues(ctx, patch).items() if v is not None})


def field_bc(ctx, field, patch, b, init):
    if field == 'phi':
        return P.potential_bc(dict(P.SURFACE, **b))
    if S.is_coupled(patch) or patch.get('coupleSide') == 'mapped':
        return {'type': 'coupledTemperature', 'value': S.uniform(init['T'])}        # (the region behind it)
    return P.surface_bc(dict(P.SURFACE, **b), init['T'], ctx.steady)


def fv_models(ctx):
    v = values(ctx)
    return P.source_models(v, ctx.zones, ctx.steady) if v['source'] != 'electric' or P.electric_here() else {}


def change(ctx, name, body):
    v = values(ctx)
    if name == 'constant/physicalProperties':
        body.clear()
        body.update(P.physical_properties(v['rho'], v['Cp'], v['kappa'], v))
    elif name == 'system/fvSchemes':
        body.clear()
        body.update(P.schemes(ctx))
    elif name == 'system/fvSolution':
        body.clear()
        body.update(solution(ctx))
    elif name == 'system/fvConstraints':
        body.clear()                                            # (limits for a gas; the file is written empty, or an old one would count)
    elif name == 'system/controlDict':
        funcs = body.setdefault('functions', {})
        funcs.pop('forces', None)
        # the heat through every surface, each step: what goes in must come out
        funcs['wallHeatFlux'] = {'type': 'wallHeatFlux', 'libs': S.Raw('libs            ("libfieldFunctionObjects.so");'),
                                 'patches': [p['name'] for p in ctx.patches if ctx.role(p) == 'wall' and not p['type'].startswith('nonConformal')],
                                 'writeControl': 'timeStep', 'writeInterval': 1, 'log': False}


def solution(ctx):
    _, _, ncorr = ctx.non_orth()
    solve = {'solver': 'PCG', 'preconditioner': {'preconditioner': 'GAMG', 'smoother': 'DICGaussSeidel', 'tolerance': 1e-5, 'relTol': 0},
             'tolerance': 1e-10, 'relTol': 0.01 if ctx.steady else 0}
    body = {'solvers': {'"e.*"': solve}, 'PIMPLE': {'nNonOrthogonalCorrectors': max(1, ncorr)}, 'relaxationFactors': {'equations': {'".*"': 1}}}
    if ctx.steady:
        body['PIMPLE']['residualControl'] = {'e': float(ctx.m['numerics']['residualTarget'])}
    else:
        body['PIMPLE']['nOuterCorrectors'] = max(1, int(ctx.m['numerics']['outerCorrectors']))
    if getattr(ctx, 'electric', False):
        body['solvers']['phi'] = dict(solve, relTol=0, tolerance=1e-12, nCorr=max(1, ncorr))
    return body


def files(ctx, files):
    files.pop('constant/momentumTransport', None)
    t = P.transport_file(values(ctx), 'constant')
    if t:
        files['constant/thermophysicalTransport'] = t


def drop_flow_fields(sections):
    """The inputs that belong to a fluid."""
    S.drop_fields(S.section(sections, 'physics'), 'physics.turbulence', 'physics.densityLaw', 'physics.transonic', 'physics.holdTurbulence')
    S.drop_fields(S.section(sections, 'initial'), 'initial.U', 'initial.p', 'initial.referenceSpeed', 'initial.intensity', 'initial.viscosityRatio',
                  'initial.potentialFlow')
    num = S.section(sections, 'numerics')
    keep = ('numerics.nonOrthCorrection', 'numerics.nonOrthCorrectors', 'numerics.residualTarget', 'numerics.timeScheme', 'numerics.outerCorrectors')
    num['fields'] = [f for f in num['fields'] if f.get('path') in keep or f.get('label') == 'Automatic (mesh-based)']
    S.section(sections, 'rotation')['fields'] = []
    mon = S.section(sections, 'monitors')
    mon['fields'] = [f for f in mon['fields'] if not str(f.get('path') or '').startswith(('monitors.force', 'monitors.coeff', 'monitors.ref', 'monitors.drag',
                                                                                        'monitors.lift', 'monitors.flow', 'monitors.pressure', 'monitors.yPlus'))]
    for f in mon['fields']:
        if f['type'] == 'add':
            f['options'] = [o for o in f['options'] if o[0] != 'force']
    run = S.section(sections, 'run')
    S.drop_fields(run, 'run.adjustTimeStep', 'run.maxCo', 'run.steadyStop', 'run.steadyWindow', 'run.steadyBand', 'run.staged', 'run.sweep')


def material_fields(base, v):
    F = S._field
    plain = {k: base + k for k in ('rho', 'Cp', 'kappa')}
    more, drop = P.property_fields(base, v, plain)
    out = [F(base + 'material', 'Material', 'choice', v['material'], options=[[k, m['label']] for k, m in S.SOLIDS.items()],
             help='Selecting a material sets the properties below; changing any of them switches the selection to Custom.'),
           F(plain['rho'], 'Density', 'number', v['rho'], unit='kg/m3', min=0),
           F(plain['Cp'], 'Specific heat', 'number', v['Cp'], unit='J/(kg K)', min=0),
           F(plain['kappa'], 'Thermal conductivity', 'number', v['kappa'], unit='W/(m K)', min=0)] + more
    return [f for f in out if f.get('path') not in drop]


def sections(ctx, sections):
    v = values(ctx)
    drop_flow_fields(sections)
    solid = S.section(sections, 'fluid')
    solid['title'] = 'Solid'
    solid['fields'] = material_fields('px.solid.', v)
    if v['properties'] == 'constant' and float(v['rho']) * float(v['Cp']) > 0:
        solid['fields'].append(S._field(None, 'Derived', 'info', 'thermal diffusivity = %.3g m2/s' % (float(v['kappa']) / (float(v['rho']) * float(v['Cp'])))))
    solid['fields'] += P.source_fields('px.solid.', v, ctx.zones, ctx.steady)


def problems(ctx, roles, add):
    v = values(ctx)
    P.property_problems(add, 'px.solid.', 'the solid', v['rho'], v['Cp'], v['kappa'], v)
    surfaces = []
    for p in ctx.patches:
        if roles[p['name']] != 'wall':
            continue
        b = surface(ctx, p)
        if S.is_coupled(p) or p.get('coupleSide') == 'mapped':
            b['thermal'] = 'coupled'
        else:
            P.surface_problems(add, 'boundaries.%s.' % p['name'], p['name'], b)
        surfaces.append(b)
    P.source_problems(add, 'px.solid.', 'the solid', v, surfaces)
    if ctx.steady and not any(b['thermal'] in ('temperature', 'convection', 'radiation', 'coupled') for b in surfaces):
        add('warning', 'boundaries', 'no surface has a specified temperature or convection: the temperature level of a steady run is undetermined')


def monitor_fields(ctx, kind, options):
    return [['T', 'Temperature']] + ([['phi', 'Electric potential']] if getattr(ctx, 'electric', False) else [])


def results(ctx):
    return {'phi': ('Electric potential', 'V')} if getattr(ctx, 'electric', False) else {}
