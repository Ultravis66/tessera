# SPDX-License-Identifier: GPL-3.0-or-later
"""Stress and deformation of a solid (OpenFOAM's 'solidDisplacement'): the case's own mesh is a linear elastic body, small
deformations, one material.

Its surfaces are held, loaded (pressure, a force, a stress) or free. With thermal stress the temperature is solved too, and what
expands more than its surroundings allow is stressed. Steady: the shape at rest. Over time: vibration, or a slow change where the
temperature leads.

OpenFOAM counts thermal expansion from 0 K. The temperature is therefore written as the difference to the temperature at which
the part is free of stress; form and labels say so."""
import math

import setup as S
from physics import _moving as M
from physics import _solidprops as P
from physics import solid as H

FLOW = ('solidstress', 'Structural stress in a solid (linear elastic, no flow)', 'deformation and stress of a linear elastic body under mechanical and thermal loads.')
LIKE = 'compressible'                       # has a temperature, when thermal stress is on
ABSOLUTE = False
TIMES = ('steady', 'transient')
LOADS = [['free', 'Free (no load)'], ['fixed', 'Fixed support'], ['pressure', 'Pressure'], ['force', 'Total force'], ['traction', 'Traction (force per area)'],
         ['displacement', 'Prescribed displacement']]
SURFACE = {'load': 'free', 'pressureLoad': 1e5, 'pressureTable': '', 'force': [0.0, 0.0, 0.0], 'traction': [0.0, 0.0, 0.0], 'displacement': [0.0, 0.0, 0.0]}


def defaults(model):
    m, e = S.SOLIDS['steel'], P.ELASTIC['steel']
    return dict({'material': 'steel', 'rho': m['rho'], 'Cp': m['Cp'], 'kappa': m['kappa'], 'E': e[0], 'nu': e[1], 'alpha': e[2],
                 'plane': 'strain', 'thermal': False, 'T0': 293.15, 'gravity': [0.0, 0.0, 0.0], 'enlarge': 0.0}, **P.DEFAULTS)


def values(ctx):
    return ctx.px('solidstress')


def flat(ctx):
    """Has the mesh one layer of cells (a 2D case)?"""
    return M.one_cell_thick(ctx) and not any(p['type'] == 'wedge' for p in ctx.patches)


def context(ctx):
    v = values(ctx)
    ctx.thermalStress = bool(v['thermal'])
    ctx.electric = False
    H.no_flow(ctx, 'solidDisplacement', ['D', 'T'])
    ctx.dims['D'] = '[0 1 0 0 0 0 0]'
    ctx.energy = 'e'


def switch(case, model, on):
    H.switch(case, model, on)
    if on:
        model['run'].update(iterations=5000, writeEvery=5000)


def changed(case, model, path, value):
    if not path.startswith('px.solidstress.'):
        return
    mine = model['px']['solidstress']
    if path == 'px.solidstress.material' and value != 'custom':
        for k in ('rho', 'Cp', 'kappa'):
            mine[k] = S.SOLIDS[value][k]
        if value in P.ELASTIC:
            mine['E'], mine['nu'], mine['alpha'] = P.ELASTIC[value]
    elif path.split('.')[-1] in ('rho', 'Cp', 'kappa', 'E', 'nu', 'alpha'):
        mine['material'] = 'custom'


def roles(ctx):
    return ['wall', 'symmetry']


role_words = H.role_words


def surface(b):
    return dict(P.SURFACE, **dict(SURFACE, **{k: v for k, v in b.items() if v is not None}))


def boundary_fields(ctx, role, fields):
    if role != 'wall':
        return fields
    is_ = lambda *names: (lambda b: b.get('load', 'free') in names)                                  # noqa: E731
    out = [S.F('load', 'Mechanical condition', 'choice', 'free', options=LOADS,
               help='Free: no load. Fixed support: zero displacement. For a frictionless support (sliding in its own plane) use the boundary type Symmetry (it must be flat).'),
           S.F('pressureLoad', 'Pressure', 'number', 1e5, 'Pa', 'Compressive on the surface; 1 bar = 1e5 Pa. Negative: tensile.', when=is_('pressure')),
           S.F('force', 'Force', 'vector', [0.0, 0.0, 0.0], 'N', 'Total force, uniformly distributed over the surface.', when=is_('force')),
           S.F('traction', 'Traction', 'vector', [0.0, 0.0, 0.0], 'Pa', 'Force per unit area in global x, y, z.', when=is_('traction')),
           S.F('displacement', 'Displacement', 'vector', [0.0, 0.0, 0.0], 'm', 'Displacement of the surface in global x, y, z.', when=is_('displacement'))]
    if not ctx.steady:
        out.insert(2, S.F('pressureTable', 'Pressure vs time', 'text', '', 's, Pa',
                          'Empty: constant. Otherwise pairs "time pressure", separated by commas: 0 0, 0.01 1e5.', when=is_('pressure')))
    if ctx.thermalStress:
        out += [f for f in H.boundary_fields(ctx, role, fields) if f['key'] not in ('electric', 'V')]
    return out


def start(ctx, init):
    init['D'] = [0.0, 0.0, 0.0]
    init['T'] = float(ctx.m['initial']['T']) - float(values(ctx)['T0']) if ctx.thermalStress else 0.0


def field_bc(ctx, field, patch, b, init):
    b = surface(b)
    if field == 'T':
        if not ctx.thermalStress:
            return {'type': 'zeroGradient'}
        T0 = float(values(ctx)['T0'])
        return P.surface_bc(b, init['T'] + T0, ctx.steady, T0)
    load = b['load']
    if load == 'fixed':
        return {'type': 'fixedValue', 'value': S.Raw('value           uniform (0 0 0);')}
    if load == 'displacement':
        return {'type': 'fixedValue', 'value': S.Raw('value           uniform %s;' % S.vec(b['displacement']))}
    pull, press = [0.0, 0.0, 0.0], S.Raw('pressure        constant 0;')
    if load == 'pressure':
        press = P.over_time('pressure', b['pressureLoad'], b['pressureTable'], ctx.steady)
    elif load == 'traction':
        pull = b['traction']
    elif load == 'force':
        area = patch_area(ctx, patch)
        pull = [float('%.9g' % (float(x) / area)) for x in b['force']] if area > 0 else pull
    return {'type': 'tractionDisplacement', 'traction': S.Raw('traction        uniform %s;' % S.vec(pull)), 'pressure': press,
            'value': S.Raw('value           uniform (0 0 0);')}


_AREAS = {}


def patch_area(ctx, patch):
    """The area of a patch in m2, from the mesh."""
    f = ctx.case / 'constant' / 'polyMesh' / 'points'
    f = f if f.exists() else f.with_name('points.gz')
    try:
        key = (str(ctx.case), f.stat().st_mtime_ns, f.stat().st_size)
    except OSError:
        return 0.0
    if key not in _AREAS:
        import sys
        from pathlib import Path
        folder = str(Path(S.__file__).resolve().parent.parent / 'summary')
        if folder not in sys.path:
            sys.path.append(folder)
        from layer_report import Mesh
        m = Mesh(str(ctx.case))
        _AREAS.clear()
        _AREAS[key] = {p['name']: float(m.fMag[p['start']:p['start'] + p['n']].sum()) for p in m.patches}
    return _AREAS[key].get(patch['name'], 0.0)


def fv_models(ctx):
    v = values(ctx)
    out = P.source_models(v, ctx.zones, ctx.steady) if ctx.thermalStress and v['source'] != 'electric' else {}
    g = [float(x) for x in v['gravity']]
    if any(g):
        # (a speed that rises by g every second: the solver takes the acceleration from it)
        out['weight'] = {'type': 'acceleration' if int(S.openfoam_version()) >= 14 else 'accelerationSource', 'cellZone': 'all', 'U': 'D',
                         'velocity': S.Raw('velocity        table ((-1e6 %s) (1e6 %s));' % (S.vec([-1e6 * x for x in g]), S.vec([1e6 * x for x in g])))}
    return out


def change(ctx, name, body):
    v = values(ctx)
    if name == 'constant/physicalProperties':
        one = lambda x: {'type': 'uniform', 'value': float(x)}                                          # noqa: E731
        body.clear()
        body.update({'rho': one(v['rho']), 'nu': one(v['nu']), 'E': one(v['E']), 'Cv': one(v['Cp']), 'kappa': one(v['kappa']), 'alphav': one(v['alpha']),
                     'planeStress': flat(ctx) and v['plane'] == 'stress', 'thermalStress': ctx.thermalStress})
    elif name == 'system/fvSchemes':
        body.clear()
        body.update(schemes(ctx))
    elif name == 'system/fvSolution':
        body.clear()
        body.update(solution(ctx))
    elif name == 'system/fvConstraints':
        body.clear()
    elif name == 'system/controlDict':
        H.change(ctx, name, body)
        if not ctx.thermalStress:
            body['functions'].pop('wallHeatFlux', None)
            if not body['functions']:
                body.pop('functions')


def schemes(ctx):
    body = P.schemes(ctx, 'steadyState' if ctx.steady else 'Euler')
    body['gradSchemes'] = {'default': 'leastSquares'}
    if ctx.m['numerics'].get('nonOrthCorrection', 'auto') == 'auto':
        # The full correction for slanted faces. The limited one the flows use there leaves part of the strain out, and the
        # stress is the strain: a plate with a hole on cut cells (faces up to 80 degrees off) had 0.85 of the load as rms error
        # in the cells at the hole with "limited corrected 0.33", and 0.048 with "corrected" (snapped cells: 0.038).
        body['laplacianSchemes'] = {'default': 'Gauss linear corrected'}
        body['snGradSchemes'] = {'default': 'corrected'}
    body['divSchemes']['div(sigmaD)'] = 'Gauss linear'
    return body


def solution(ctx):
    _, _, ncorr = ctx.non_orth()
    n = ctx.m['numerics']
    amg = {'preconditioner': 'GAMG', 'smoother': 'DICGaussSeidel', 'tolerance': 1e-5, 'relTol': 0}
    body = {'solvers': {'"(D|e).*"': {'solver': 'PCG', 'preconditioner': amg, 'tolerance': 1e-12, 'relTol': 0.1 if ctx.steady else 0.01}},
            'PIMPLE': {'compactNormalStress': True, 'nNonOrthogonalCorrectors': max(1, ncorr) if ctx.thermalStress else 0},
            'relaxationFactors': {'equations': {'".*"': 1}}}
    if not ctx.steady:
        # the three directions are solved one after another: rounds until they agree
        body['PIMPLE'].update(nCorrectors=max(50, int(n['pressureCorrectors'])), D=float(n['residualTarget']))
    return body


def settled(ctx):
    """When a steady run is done: {field: first residual}. (The solver's own stop, residualControl, ends the run without
    writing the stresses: they are made only at a planned write.)"""
    t = float(ctx.m['numerics']['residualTarget'])
    return dict({'D': t}, **({'e': t} if ctx.thermalStress else {})) if ctx.steady else {}


def files(ctx, files):
    files.pop('constant/momentumTransport', None)


def sections(ctx, sections):
    F, v = S._field, values(ctx)
    base = 'px.solidstress.'
    H.drop_flow_fields(sections)
    solid = S.section(sections, 'fluid')
    solid['title'] = 'Solid'
    derived = float(v['E']) / (2 * (1 + float(v['nu']))) if float(v['nu']) > -1 else 0
    solid['fields'] = [F(base + 'material', 'Material', 'choice', v['material'], options=[[k, m['label']] for k, m in S.SOLIDS.items() if k in P.ELASTIC or k == 'custom'],
                         help='Selecting a material sets the properties below; changing any of them switches the selection to Custom.'),
                       F(base + 'E', "Young's modulus", 'number', v['E'], unit='Pa', min=0, help='Elastic modulus: steel 2e11, aluminium 7e10, plastics 1e9 to 3e9.'),
                       F(base + 'nu', "Poisson's ratio", 'number', v['nu'], min=0, max=0.49, help='Ratio of transverse to axial strain. Metals 0.3, rubber near 0.5 (not supported here).'),
                       F(base + 'rho', 'Density', 'number', v['rho'], unit='kg/m3', min=0),
                       F(None, 'Derived', 'info', 'shear modulus = %.4g Pa' % derived)]
    if flat(ctx):
        solid['fields'].append(F(base + 'plane', '2D assumption', 'choice', v['plane'], options=[['strain', 'Plane strain (long body)'], ['stress', 'Plane stress (thin sheet)']],
                                 help='Plane strain for long bodies such as pipes or dams, plane stress for thin plates. (For plane stress the OpenFOAM files contain a spurious out-of-plane stress; the Results page excludes it, also from the von Mises stress.)'
                                      ''))
    solid['fields'] += [F(base + 'gravity', 'Gravity (self-weight)', 'vector', v['gravity'], unit='m/s2', help='0 0 -9.81: gravity along -z. All 0: no self-weight.'),
                        F(base + 'thermal', 'Thermal stress', 'bool', bool(v['thermal']), help='Also solves the temperature: material above the stress-free temperature expands.')]
    if v['thermal']:
        solid['fields'] += [F(base + 'alpha', 'Thermal expansion coefficient', 'number', v['alpha'], unit='1/K', min=0, help='Per kelvin: steel 1.2e-5 to 1.7e-5, aluminium 2.4e-5, glass 0.9e-5.'),
                            F(base + 'T0', 'Stress-free temperature', 'number', v['T0'], unit='K', min=0,
                              help='Manufacturing or assembly temperature. The result files store the temperature relative to this value.'),
                            F(base + 'Cp', 'Specific heat', 'number', v['Cp'], unit='J/(kg K)', min=0), F(base + 'kappa', 'Thermal conductivity', 'number', v['kappa'], unit='W/(m K)', min=0)]
        heat = P.source_fields(base, dict(v, source=v['source'] if v['source'] != 'electric' else 'none'), ctx.zones, ctx.steady)
        heat[0]['options'] = [o for o in heat[0]['options'] if o[0] != 'electric']
        heat[0]['help'] = 'Heat generated by a chip, a winding or a chemical reaction. Total: distributed uniformly over the volume.'
        solid['fields'] += heat
    else:
        S.section(sections, 'initial')['fields'] = []
        S.drop_fields(S.section(sections, 'physics'), 'physics.T')
    S.drop_fields(S.section(sections, 'numerics'), 'numerics.outerCorrectors')
    if ctx.m['numerics'].get('nonOrthCorrection', 'auto') == 'auto':
        for f in S.section(sections, 'numerics')['fields']:
            if f.get('label') == 'Automatic (mesh-based)':
                f['value'] = 'full non-orthogonal correction, as required for the stress calculation'
    S.section(sections, 'monitors')['fields'].append(
        F(base + 'enlarge', 'Deformation scale factor', 'number', v['enlarge'], unit='times', min=0,
          help='Used on the Results page. Deformations are small: 100 or 1000 makes them visible. 0: undeformed shape.'))


def problems(ctx, roles, add):
    v = values(ctx)
    base = 'px.solidstress.'
    if float(v['E']) <= 0 or float(v['rho']) <= 0:
        add('error', base + 'E', "Young's modulus and the density must be above zero")
    if not 0 <= float(v['nu']) < 0.5:
        add('error', base + 'nu', "Poisson's ratio must be between 0 and 0.5 (0.5, incompressible rubber, is not supported)")
    elif float(v['nu']) > 0.45:
        add('warning', base + 'nu', "Poisson's ratio above 0.45: the run needs many more iterations")
    if ctx.regions:
        add('error', 'physics.flow', 'the stress analysis uses the main mesh only and cannot be combined with additional regions')
    held, loaded = False, any(float(x) for x in v['gravity']) or ctx.thermalStress
    symmetric = [p for p in ctx.patches if roles[p['name']] == 'symmetry' or p['type'] in ('symmetry', 'symmetryPlane')]
    if flat(ctx):
        n = (S.counted_cells(ctx.case) or 0)
        symmetric = [p for p in symmetric if p['faces'] != n]          # (the two sides of the slab hold nothing in its plane)
    for p in ctx.patches:
        if roles[p['name']] != 'wall':
            continue
        b = surface(S.bvalues(ctx, p))
        where = 'boundaries.%s.' % p['name']
        held |= b['load'] in ('fixed', 'displacement')
        loaded |= b['load'] not in ('free', 'fixed')
        e = P.table_problem(b['pressureTable']) if b['load'] == 'pressure' else ''
        if e:
            add('error', where + 'pressureTable', '%s, pressure vs time: %s' % (p['name'], e))
        if b['load'] == 'force' and patch_area(ctx, p) <= 0:
            add('error', where + 'force', '%s: the surface area could not be read from the mesh; specify the traction instead' % p['name'])
        if ctx.thermalStress:
            P.surface_problems(add, where, p['name'], b)
            if b['thermal'] in ('convection', 'radiation') and float(b['Ta']) < float(v['T0']):
                add('error', where + 'Ta', '%s: an ambient temperature (%g K) below the stress-free temperature (%g K) is not supported; use a fixed temperature or a heat flux there'
                    % (p['name'], float(b['Ta']), float(v['T0'])))
            if b['thermal'] == 'radiation' or (b['thermal'] == 'convection' and float(b['emissivity'])):
                add('error', where + 'thermal', '%s: radiation is not available in a stress analysis (the temperature is stored relative to the stress-free temperature)' % p['name'])
    if not held and len(symmetric) < (2 if flat(ctx) else 3) and ctx.steady:
        add('warning', 'boundaries', 'the body is not constrained: apply a fixed support to a surface, or symmetry to %s flat surfaces. With an unconstrained direction the solution drifts, does not converge or stops with an error. For a round part: mesh a quarter of it, with symmetry on the two cut planes'
            % ('two' if flat(ctx) else 'three'))
    if not loaded:
        add('warning', 'boundaries', 'no load is defined (no surface load, gravity or thermal load): the result will be zero')


def monitor_fields(ctx, kind, options):
    return ([['D', 'Displacement']] if kind == 'probe' else []) + ([['T', 'Temperature relative to the stress-free temperature']] if ctx.thermalStress else []) or [['T', 'Temperature']]


def results(ctx):
    return {'D': ('Displacement', 'm'), 'sigma': ('Stress', 'Pa'), 'sigmaEq': ('Von Mises stress', 'Pa'), 'T': ('Temperature relative to the stress-free temperature', 'K')}


def shown(ctx):
    """How the results page draws it: moved by the displacement, enlarged."""
    v = values(ctx)
    out = {'moveBy': 'D', 'enlarge': float(v['enlarge']), 'first': 'sigmaEq', 'hide': [] if v['thermal'] else ['T']}
    if flat(ctx) and v['plane'] == 'stress':
        # In a thin sheet nothing pulls through the thickness. OpenFOAM gets the stresses in the plane right and writes one across
        # it that is not there (nu / (1 + nu) of their sum), which its von Mises stress counts: 10 % low beside a hole.
        out['freeAcross'] = thickness_axis(ctx)
    return out


def thickness_axis(ctx):
    """0, 1 or 2: the direction a flat mesh is one cell thick in."""
    size = [float(b) - float(a) for a, b in zip(*(ctx.quality.get('bounds') or [[0, 0, 0], [1, 1, 0]]))]
    return size.index(min(size))
