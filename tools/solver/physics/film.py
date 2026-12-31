# SPDX-License-Identifier: GPL-3.0-or-later
"""A liquid film running over a wall (OpenFOAM's modules isothermalFilm and film, 13 and 14).

The film lives on a mesh of its own: one layer of cells on a wall of a meshed case, whose cells know the film's thickness
(field delta), not its shape. The button "Make the film's mesh" draws it out of a wall with OpenFOAM's extrudeToRegionMesh
(cut cells or snapped, both work) and puts it in a new case beside this one, with this flow chosen; from there on it is a
case like any other (results, monitor, parallel). The film alone: no gas above it, no drops falling on it.

A laminar film with a free top has the wall friction 3 mu U / delta (the parabola of Nusselt). OpenFOAM takes 2 mu U / delta
(filmFvPatch::deltaCoeffs: a straight line to half the thickness), which makes a film that runs down a wall 12.6 % too thin on
any mesh. The input "friction" puts it right by a viscosity 1.5 times as large (the thermal conductivity stays).
"""
import re
import shutil
import subprocess
from pathlib import Path

import casefiles as CF
import setup as S

FLOW = ('film', 'Thin liquid film', 'a gravity-driven wall film on a single-layer mesh extruded from that wall.')
LIKE = 'compressible'                       # absolute pressure, a temperature, thermophysical properties
ABSOLUTE = True
TIMES = ('transient',)
ROLES = {
    'filmWall': {'label': 'Film substrate wall', 'colour': '#3b82f6', 'patch': 'filmWall'},
    'filmSurface': {'label': 'Film free surface', 'colour': '#93c5fd', 'patch': 'filmSurface'},
    'filmInlet': {'label': 'Film inlet', 'colour': '#22c55e', 'patch': 'patch'},
    'filmOutlet': {'label': 'Film outlet', 'colour': '#ef4444', 'patch': 'patch'},
    'filmEdge': {'label': 'Film side edge (wall)', 'colour': '#9ca3af', 'patch': 'wall'},
}
WALL, TOP = 'wetWall', 'filmTop'           # the names of the patches made


def libs():
    """The library that knows the patch types filmWall and filmSurface; it has another name in OpenFOAM 14."""
    return S.Raw('libs            ("%s");' % ('libisothermalFilmSolver.so' if int(S.openfoam_version()) >= 14 else 'libisothermalFilm.so'))


def defaults(model):
    return {'wall': '', 'side': 'inside', 'depth': 5e-4, 'rho': 998.2, 'mu': 1.002e-3, 'sigma': 0.0728, 'Cp': 4182.0, 'kappa': 0.6,
            'gravity': [0.0, 0.0, -9.81], 'friction': 'laminar', 'heat': False, 'start': 1e-4, 'angle': 0.0}


def values(ctx):
    return ctx.px('film')


def film_mesh(ctx):
    return any(p['type'] == 'filmWall' for p in ctx.patches)


def switch(case, model, on):
    if on:
        model['physics'].update(turbulence='laminar', transonic=False)
        model['initial']['potentialFlow'] = False
        model['run'].update(adjustTimeStep=True, maxCo=0.2)


def context(ctx):
    v = values(ctx)
    ctx.solver = 'film' if v['heat'] else 'isothermalFilm'
    ctx.fields = ['p', 'T', 'U', 'delta']
    ctx.dims.update({'p': '[1 -1 -2 0 0 0 0]', 'T': '[0 0 0 1 0 0 0]', 'U': '[0 1 -1 0 0 0 0]', 'delta': '[0 1 0 0 0 0 0]'})
    ctx.pascal = ctx.driven = True
    ctx.flux = 'alphaRhoPhi'
    ctx.open_roles = ('filmInlet', 'filmOutlet')
    ctx.pressure_roles = ('filmOutlet',)
    ctx.rho = float(v['rho'])
    ctx.nu = float(v['mu']) / ctx.rho if ctx.rho > 0 else ctx.nu


def roles(ctx):
    return ['filmWall', 'filmSurface', 'filmInlet', 'filmOutlet', 'filmEdge', 'symmetry'] if film_mesh(ctx) else ['wall', 'symmetry']


def boundary_fields(ctx, role, fields):
    v = values(ctx)
    if role == 'filmInlet':
        out = [S.F('filmFlow', 'Mass flow rate per unit width', 'number', 0.02, 'kg/(s m)', min=0, help='Inlet mass flow rate per metre of this edge.'),
               S.F('filmThickness', 'Inlet film thickness', 'number', 0.0, 'm', min=0, help='0: Nusselt thickness of a smooth laminar film at this flow rate. The velocity follows from the flow rate and the thickness.')]
        return out + ([S.F('filmT', 'Temperature', 'number', 293.15, 'K', min=0)] if v['heat'] else [])
    if role == 'filmWall' and v['heat']:
        return [S.F('filmT', 'Wall temperature', 'number', 300.0, 'K', min=0)]
    return [] if role in ROLES else fields


def nusselt(ctx, flow, pull):
    """Thickness of a smooth laminar film: flow in kg/(s m), pull: the acceleration along the wall."""
    v = values(ctx)
    return (3 * float(v['mu']) * flow / (float(v['rho']) ** 2 * pull)) ** (1 / 3) if flow > 0 and pull > 0 else 0.0


def inlet(ctx, patch, b):
    """(thickness, speed) of the liquid at an edge."""
    flow, d = float(b['filmFlow']), float(b['filmThickness'])
    if d <= 0:
        g = [float(x) for x in values(ctx)['gravity']]
        n = S.inlet_normal(ctx.case, patch['name'])
        along = abs(sum(a * c for a, c in zip(g, n))) if n else 0.0
        d = nusselt(ctx, flow, along if along > 1e-3 * S.mag(g) else S.mag(g))
    return d, flow / (float(values(ctx)['rho']) * d) if d > 0 else 0.0


def start(ctx, init):
    init['delta'] = float(values(ctx)['start'])


def field_bc(ctx, field, patch, b, init):
    role, v = b['role'], values(ctx)
    if field == 'U':
        if role in ('filmWall', 'filmEdge', 'wall'):
            return {'type': 'noSlip'}
        if role == 'filmInlet':
            return {'type': 'surfaceNormalFixedValue', 'refValue': S.uniform(-inlet(ctx, patch, b)[1])}
    if field == 'p' and role == 'filmInlet':
        # OpenFOAM 13 lets gravity push liquid through this edge on top of the speed given (30 % more came in than asked; 14 has
        # constrainFixedFlux for it): a pressure that rises as gravity pulls takes that away, and changes nothing in 14
        n = S.inlet_normal(ctx.case, patch['name'])
        if n:
            return {'type': 'fixedGradient', 'gradient': S.uniform(-float(v['rho']) * sum(float(a) * c for a, c in zip(v['gravity'], n)))}
    if field == 'delta':
        if role == 'filmInlet':
            return {'type': 'fixedValue', 'value': S.uniform(inlet(ctx, patch, b)[0])}
        if role == 'filmWall' and float(v['angle']) > 0:
            return {'type': 'filmContactAngle', 'contactAngle': {'type': 'constant', 'theta0': float(v['angle'])}, 'value': S.uniform(init['delta'])}
    if field == 'T' and v['heat'] and role in ('filmInlet', 'filmWall'):
        return {'type': 'fixedValue', 'value': S.uniform(float(b['filmT']))}
    return {'type': 'zeroGradient'}


def change(ctx, name, body):
    v = values(ctx)
    if name == 'constant/physicalProperties':
        mu = float(v['mu']) * (1.5 if v['friction'] == 'laminar' else 1.0)
        body.clear()
        body.update({
            'thermoType': {'type': 'heRhoThermo', 'mixture': 'pureMixture', 'transport': 'const', 'thermo': 'hConst', 'equationOfState': 'rhoConst',
                           'specie': 'specie', 'energy': 'sensibleInternalEnergy'},
            'mixture': {'specie': {'molWeight': 18.0}, 'equationOfState': {'rho': float(v['rho'])}, 'thermodynamics': {'Cp': float(v['Cp']), 'hf': 0},
                        'transport': {'mu': mu, 'Pr': float(v['Cp']) * mu / max(float(v['kappa']), 1e-30)}},
            'sigma': {'type': 'constant', 'sigma': float(v['sigma'])}, 'deltaWet': 1e-8})
    elif name == 'system/fvSchemes':
        body.clear()
        body.update({'ddtSchemes': {'default': 'Euler'}, 'gradSchemes': {'default': 'filmGauss linear'},
                     'divSchemes': {'default': 'none', 'div(phid,alpha)': 'Gauss upwind', 'div(alphaRhoPhi,U)': 'Gauss upwind', 'div(alphaRhoPhi,e)': 'Gauss upwind'},
                     'laplacianSchemes': {'default': 'Gauss linear orthogonal'}, 'interpolationSchemes': {'default': 'linear'},
                     # (never 'corrected': on a curved wall it broke a smooth film on a rod up into dry strips)
                     'snGradSchemes': {'default': 'orthogonal'}})
    elif name == 'system/fvSolution':
        body.clear()
        one = {'solver': 'PBiCGStab', 'preconditioner': 'DILU', 'tolerance': 1e-10, 'relTol': 0}
        body.update({'solvers': {'"alpha.*"': dict(one), '"(U|e).*"': dict(one)},
                     'PIMPLE': {'momentumPredictor': True, 'nOuterCorrectors': 2, 'nCorrectors': 1, 'nNonOrthogonalCorrectors': 0},
                     'relaxationFactors': {'equations': {'".*"': 1}}})
    elif name == 'system/controlDict':
        body['libs'] = libs()                   # for every program that reads the mesh: it knows the types filmWall and filmSurface
        functions = body.get('functions') or {}
        for k in [k for k, f in functions.items() if isinstance(f, dict) and f.get('type') in ('forces', 'forceCoeffs', 'yPlus', 'wallShearStress')]:
            functions.pop(k)
        every = {'writeControl': 'timeStep', 'writeInterval': 1, 'log': False, 'writeFields': False}
        for op in ('volAverage', 'min', 'max'):
            functions['film_' + op] = dict({'type': 'volFieldValue', 'libs': S.Raw('libs            ("libfieldFunctionObjects.so");'), 'cellZone': 'all',
                                            'fields': ['delta'], 'operation': op}, **every)
        body['functions'] = functions


def files(ctx, files):
    files['constant/g'] = S.foam_file('uniformDimensionedVectorField', 'constant', 'g',
                                      {'dimensions': '[0 1 -2 0 0 0 0]', 'value': S.vec([float(x) for x in values(ctx)['gravity']])})
    files.pop('system/fvConstraints', None)


def sections(ctx, sections):
    v, f, p = values(ctx), S._field, 'px.film.'
    walls = [q['name'] for q in ctx.patches if q['type'] in ('wall', 'patch')]
    out = []
    if not film_mesh(ctx):
        wall = v['wall'] if v['wall'] in walls else ''
        out += [f(None, 'Film mesh', 'info', 'a film requires a single-layer mesh on its substrate wall', heading=True),
                f(p + 'wall', 'Substrate wall', 'choice', wall, options=([] if wall else [['', 'choose…']]) + [[n, n] for n in walls]),
                f(p + 'side', 'Film side', 'choice', v['side'], options=[['inside', 'Inside the mesh'], ['outside', 'Outside the mesh (opposite side of the wall)']],
                  help='Inside: the meshed volume is the gas and the film wets its wall. Outside: the mesh is a solid body (a rod, a blade) and the film flows on its outer surface.'),
                f(p + 'depth', 'Cell layer depth', 'number', v['depth'], unit='m', min=0,
                  help='Several times the film thickness, small compared with the wall radius. The film thickness itself is solved for.'),
                f(None, 'New case beside this one', 'info', '', action='px:film:make', actionLabel='Create film mesh')]
    out += [f(p + 'gravity', 'Gravity', 'vector', v['gravity'], unit='m/s2'),
            f(p + 'friction', 'Wall friction', 'choice', v['friction'], options=[['laminar', 'Laminar film (corrected)'], ['openfoam', 'OpenFOAM default']],
              help='The wall shear stress of a smooth laminar film is 3 mu U / thickness. OpenFOAM uses a factor of 2, which gives films 12.6 % too thin. Corrected: the viscosity is written 1.5 times as large.'),
            f(p + 'start', 'Initial film thickness', 'number', v['start'], unit='m', min=0, help='Uniform thin film: the wall is initially wet. 0: dry wall; the film front may then form rivulets and leave dry patches.'),
            f(p + 'angle', 'Contact angle', 'number', v['angle'], unit='deg', min=0, max=180, help='Contact angle at the edge of the wetted area. 0: not modelled (fully wetted wall).')]
    S.insert_section(sections, 'physics', {'id': 'film', 'title': 'Film', 'fields': out})
    # the liquid in the place of the standard form's fluid (the page needs that section)
    S.section(sections, 'fluid')['fields'] = [
        f(p + 'rho', 'Density', 'number', v['rho'], unit='kg/m3', min=0, help='Water at 20 C: 998.2.'),
        f(p + 'mu', 'Viscosity', 'number', v['mu'], unit='Pa s', min=0, help='Water at 20 C: 0.001002.'),
        f(p + 'sigma', 'Surface tension', 'number', v['sigma'], unit='N/m', min=0, help='Water in air: 0.0728.'),
        f(p + 'heat', 'Heat transfer', 'bool', bool(v['heat']), help='Solves the energy equation of the film with heat exchange at the wall.')] + ([
            f(p + 'Cp', 'Specific heat', 'number', v['Cp'], unit='J/(kg K)', min=0),
            f(p + 'kappa', 'Thermal conductivity', 'number', v['kappa'], unit='W/(m K)', min=0)] if v['heat'] else [])
    physics = S.section(sections, 'physics')
    for x in physics['fields']:
        if x['path'] == 'physics.turbulence':
            x['options'] = [o for o in x['options'] if o[0] == 'laminar']
    S.drop_fields(S.section(sections, 'initial'), 'initial.potentialFlow', 'initial.U')


def problems(ctx, roles, add):
    v, here = values(ctx), 'px.film.'
    if not film_mesh(ctx):
        add('error', here + 'wall', 'this is not a film mesh: select the wall and press "Create film mesh", then open the new case')
        return
    for k, what in (('rho', 'density'), ('mu', 'viscosity')):
        if float(v[k]) <= 0:
            add('error', here + k, 'the %s of the liquid must be above zero' % what)
    if ctx.m['physics']['turbulence'] != 'laminar':
        add('error', 'physics.turbulence', 'the film model is laminar')
    if not any(r == 'filmInlet' for r in roles.values()) and float(v['start']) <= 0:
        add('warning', here + 'start', 'no liquid: there is no film inlet and the wall is initially dry')
    if S.mag([float(x) for x in v['gravity']]) == 0:
        add('warning', here + 'gravity', 'gravity is zero: there is no driving force for the film')
    for p in ctx.patches:
        if roles.get(p['name']) != 'filmInlet' or float(v['rho']) <= 0:
            continue
        b = S.bvalues(ctx, p)
        re4 = 4 * float(b['filmFlow']) / max(float(v['mu']), 1e-30)
        if float(b['filmFlow']) <= 0:
            add('warning', 'boundaries.%s.filmFlow' % p['name'], '%s: the inlet flow rate is zero' % p['name'])
        elif re4 > 1600:
            add('warning', 'boundaries.%s.filmFlow' % p['name'], '%s: the film is turbulent (4 x flow / viscosity = %.0f, laminar below about 1600): the actual film will be thicker than predicted' % (p['name'], re4))


def results(ctx):
    return {'delta': ('Film thickness', 'm'), 'alpha': ('Liquid volume fraction of the layer', '-')}


def monitors(ctx, case, thin):
    out = []
    for op, name in (('volAverage', 'mean'), ('min', 'thinnest'), ('max', 'thickest')):
        rows = []
        for f in sorted((Path(case) / 'postProcessing' / ('film_' + op)).glob('*/volFieldValue*.dat'), key=lambda f: float(f.parent.name)):
            for line in f.read_text(errors='replace').splitlines():
                x = line.split()
                if len(x) >= 2 and not line.startswith('#'):
                    try:
                        rows.append((float(x[0]), float(x[1])))
                    except ValueError:
                        pass
        rows = thin(rows)
        if rows:
            out.append({'name': name, 'time': [r[0] for r in rows], 'y': [r[1] for r in rows]})
    return [{'id': 'film', 'name': 'Film thickness', 'kind': 'film', 'quantity': 'thickness', 'what': 'wall average', 'unit': 'm', 'series': out}] if out else []


# ----------------------------------------------------------- the film's mesh --
def action(case, model, action, body, bashrc):
    if action != 'make':
        raise S.SetupError('no action %s here' % action)
    ctx = S.Ctx(case, model)
    v = values(ctx)
    if v['wall'] not in {p['name'] for p in ctx.patches}:
        raise S.SetupError('select the substrate wall')
    if not float(v['depth']) > 0:
        raise S.SetupError('the layer depth must be above zero')
    new, text = make(Path(case), v, bashrc, (body or {}).get('build'))
    m = S.set_value(new, S.defaults(new), 'physics.flow', 'film')
    m.setdefault('px', {})['film'] = dict(v)
    kept = {'wall': 'filmEdge', 'symmetry': 'symmetry', 'velocityInlet': 'filmInlet', 'massFlowInlet': 'filmInlet', 'pressureOutlet': 'filmOutlet'}
    for p in S.read_patches(new):
        role = {'filmWall': 'filmWall', 'filmSurface': 'filmSurface'}.get(p['type']) or kept.get((model['boundaries'].get(p['name']) or {}).get('role'))
        if role:
            m['boundaries'].setdefault(p['name'], {})['role'] = role
    S.save(new, m)
    return None, 'Film case created: %s (%s). Open it at the top of the page and assign the film inlet and film outlet.' % (new, text)


def make(case, v, bashrc, build=None):
    """A new case beside the given one with the film's mesh in constant/polyMesh -> (folder, the mesh in words)."""
    new = next(p for p in (case.with_name('%s_film%s' % (case.name, i or '')) for i in range(100)) if not p.exists())
    work = new / '.filmMesh'
    plain = {'system/controlDict': S.foam_file('dictionary', 'system', 'controlDict', {
                 'solver': 'isothermalFilm', 'startFrom': 'startTime', 'startTime': 0, 'stopAt': 'endTime', 'endTime': 1, 'deltaT': 1, 'writeControl': 'timeStep',
                 'writeInterval': 1, 'writeFormat': 'binary', 'writePrecision': 12, 'libs': libs()}),
             'system/fvSchemes': S.foam_file('dictionary', 'system', 'fvSchemes', {
                 'ddtSchemes': {'default': 'Euler'}, 'gradSchemes': {'default': 'Gauss linear'}, 'divSchemes': {'default': 'none'},
                 'laplacianSchemes': {'default': 'Gauss linear corrected'}, 'interpolationSchemes': {'default': 'linear'}, 'snGradSchemes': {'default': 'corrected'}}),
             'system/fvSolution': S.foam_file('dictionary', 'system', 'fvSolution', {'solvers': {}})}
    near, far = (('filmSurface', TOP), ('filmWall', WALL)) if v['side'] == 'inside' else (('filmWall', WALL), ('filmSurface', TOP))
    extrude = S.foam_file('dictionary', 'system', 'extrudeToRegionMeshDict', {
        'region': 'film', 'patches': S.Raw('patches         (%s);' % v['wall']), 'adaptMesh': False,
        'patchTypes': S.Raw('patchTypes      (mappedWall);'), 'patchNames': S.Raw('patchNames      (filmBase);'),
        # (drawn outwards, away from the mesh: for a film on the mesh's side the far side is the wall, so that gravity
        # pushes it on or off the wall as it should)
        'regionPatchTypes': S.Raw('regionPatchTypes (%s);' % near[0]), 'regionPatchNames': S.Raw('regionPatchNames (%s);' % near[1]),
        'regionOppositePatchTypes': S.Raw('regionOppositePatchTypes (%s);' % far[0]), 'regionOppositePatchNames': S.Raw('regionOppositePatchNames (%s);' % far[1]),
        'extrudeModel': {'type': 'linearNormal', 'nLayers': 1, 'expansionRatio': 1, 'thickness': float(v['depth'])}})
    try:
        work.mkdir(parents=True)
        shutil.copytree(case / 'constant' / 'polyMesh', work / 'constant' / 'polyMesh')
        CF.put(work, dict(plain, **{'system/extrudeToRegionMeshDict': extrude}), why='Film mesh')
        r = subprocess.run(['bash', '-c', '. "$0" >/dev/null 2>&1; exec extrudeToRegionMesh -overwrite', str(bashrc)], cwd=work, capture_output=True, text=True, timeout=600)
        made = work / 'constant' / 'film' / 'polyMesh'
        if not (made / 'boundary').exists():
            log = (r.stdout + r.stderr).splitlines()
            raise S.SetupError('OpenFOAM could not extrude the film mesh: ' + ' '.join(x.strip() for x in log[-12:])[:600])
        text = (made / 'boundary').read_text()
        (made / 'boundary').write_text(re.sub(r'\n\s*(neighbourRegion|neighbourPatch)\s[^;]*;', '', text))
        (new / 'constant').mkdir()
        shutil.move(str(made), str(new / 'constant' / 'polyMesh'))
        # what the pages need to open the case, as for those put together by sliding.py and cht.py: a meshDict that says the mesh
        # is made from another one (which stops the mesher)
        CF.put(new, dict(plain, **{'system/meshDict':
                                   'FoamFile { version 2.0; format ascii; class dictionary; object meshDict; }\n'
                                   '// The mesh of a liquid film: one layer of cells drawn out of a wall of another case. It is not meshed\n'
                                   '// itself: to change it, mesh that case again and make the film\'s mesh anew.\n'
                                   'surfaceFile "none";\nmaxCellSize 1;\n'
                                   'assembledFrom\n{\n    tool    "tools/solver/physics/film.py";\n    case    "%s";\n    wall    "%s";\n}\n' % (case, v['wall'])}),
               why='Film mesh')
        shutil.rmtree(work, ignore_errors=True)
        if not build:
            return new, 'not checked'
        import meshsteps
        status = meshsteps.check_mesh(new, build)               # the mesher's own checks and verdict
        skew = re.search(r'maxSkew=([\d.eE+-]+)', status)
        words = '%s cells, skewness %.2f' % (format(int(re.search(r'cells=(\d+)', status)[1]), ','), float(skew[1]) if skew else float('nan'))
        return new, words + ('' if status.startswith('PASS') else ', verdict %s: a finer surface mesh of the wall is recommended' % status.split()[0])
    except BaseException:
        shutil.rmtree(new, ignore_errors=True)
        raise
    finally:
        shutil.rmtree(work, ignore_errors=True)
