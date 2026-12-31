# SPDX-License-Identifier: GPL-3.0-or-later
"""Particles in a flow: sand, spray, drops, a bed of beads (OpenFOAM's parcel clouds).

An addition to the flow of one fluid (incompressible, compressible, buoyant, species) and the whole of the dense flow
(dense.py). OpenFOAM 13 and 14 have two families of particle clouds: the older parcel clouds (src/lagrangian, the fvModel
"clouds") and the newer ones (src/Lagrangian, a model per kind). The newer family has no evaporation, no collisions, no
break-up of drops and no packing yet, in either version; the older one has all of it, takes the same files in 13 and 14
and goes with every solver offered here. So the older one is written, in both versions.

Files: constant/cloudProperties (all of it), constant/fvModels (the cloud in the flow), constant/g, a list of points per
injector that has one. What a parcel is: one computed particle that stands for a number of real ones.
"""
import math
import random
import re

from pathlib import Path

import setup as S

ADDITION = ('particles', 'Lagrangian particles (DPM: solids, droplets, sprays)',
            'Lagrangian tracking of solid particles or droplets injected from a boundary, a nozzle, points or a filled box.')
CLOUD = 'cloud'                             # the name of the cloud: its results are in <time>/lagrangian/cloud

KINDS = {                                   # what is modelled -> (OpenFOAM's cloud, label)
    # (OpenFOAM 13 and 14 list the momentumCloud under the name of its base class, cloud)
    'solid': ('cloud', 'Inert particles'),
    'colliding': ('collidingCloud', 'Colliding particles (soft-sphere DEM)'),
    'thermo': ('thermoCloud', 'Particles with heat transfer'),
    'droplets': ('reactingCloud', 'Evaporating droplets'),
    'spray': ('sprayCloud', 'Spray (breakup and evaporation)'),
    'dense': ('MPPICCloud', 'Dense particle flow (MPPIC)'),
}
DRAG = {'sphereDrag': 'Sphere (Putnam)', 'SchillerNaumannDrag': 'Sphere (Schiller-Naumann)', 'nonSphereDrag': 'Non-spherical (sphericity)',
        'WenYuDrag': 'Wen-Yu (dilute)', 'ErgunWenYuDrag': 'Ergun / Wen-Yu (dense beds)', 'PlessisMasliyahDrag': 'Du Plessis-Masliyah (dense beds)',
        'none': 'None'}
DENSE_DRAG = ('WenYuDrag', 'ErgunWenYuDrag', 'PlessisMasliyahDrag')
# Liquids of OpenFOAM's library (density, boiling, vapour pressure and heat of evaporation come from there), with what the
# gas needs of their vapour: molar mass, Cp near 350 K, viscosity near 350 K, name
LIQUIDS = {
    'H2O': ('Water', 18.0153, 1880.0, 1.16e-5), 'C2H5OH': ('Ethanol', 46.069, 1610.0, 1.01e-5),
    'CH3OH': ('Methanol', 32.042, 1480.0, 1.14e-5), 'C3H6O': ('Acetone', 58.08, 1420.0, 8.9e-6),
    'C7H16': ('n-Heptane', 100.204, 1860.0, 7.0e-6), 'C8H18': ('n-Octane', 114.231, 1850.0, 6.5e-6),
    'C10H22': ('n-Decane', 142.285, 1840.0, 5.9e-6), 'C12H26': ('n-Dodecane', 170.338, 1840.0, 5.4e-6),
}
LIQUID_START = {'H2O': (998.2, 4182.0), 'C2H5OH': (789.0, 2440.0), 'CH3OH': (791.0, 2530.0), 'C3H6O': (790.0, 2160.0),
                'C7H16': (684.0, 2240.0), 'C8H18': (703.0, 2220.0), 'C10H22': (730.0, 2210.0), 'C12H26': (749.0, 2210.0)}
BREAKUP = {'ReitzDiwakar': 'Reitz-Diwakar', 'ReitzKHRT': 'Reitz KH-RT (fast sprays)', 'PilchErdman': 'Pilch-Erdman',
           'TAB': 'TAB (slow sprays)', 'ETAB': 'ETAB', 'none': 'None'}
BREAKUP_COEFFS = {
    'ReitzDiwakar': {'solveOscillationEq': True, 'Cbag': 6, 'Cb': 0.785, 'Cstrip': 0.5, 'Cs': 10},
    'ReitzKHRT': {'solveOscillationEq': True, 'B0': 0.61, 'B1': 40, 'Ctau': 1, 'CRT': 0.1, 'msLimit': 0.2, 'WeberLimit': 6},
    'PilchErdman': {'solveOscillationEq': True, 'B1': 0.375, 'B2': 0.2274},
    'TAB': {'solveOscillationEq': True, 'y0': 0, 'yDot0': 0, 'Cmu': 10, 'Comega': 8, 'WeCrit': 12, 'SMDCalculationMethod': 'method2'},
    'ETAB': {'solveOscillationEq': True, 'k1': 0.2, 'k2': 0.2, 'WeTransition': 100, 'y0': 0, 'yDot0': 0, 'Cmu': 10, 'Comega': 8, 'WeCrit': 12},
}
OSCILLATION = {'y0': 0, 'yDot0': 0, 'Cmu': 10, 'Comega': 8, 'WeCrit': 12}       # (OpenFOAM reads them with solveOscillationEq)
INJECTORS = {'patch': 'Surface injection (boundary)', 'cone': 'Cone nozzle injection', 'points': 'Point injection', 'box': 'Fill a box',
             'zone': 'Fill a cell zone', 'table': 'Table injection (one line per injection)'}
SIZES = [['fixed', 'Uniform diameter'], ['rosin', 'Rosin-Rammler'], ['normal', 'Normal distribution'], ['table', 'Table']]
WORD = re.compile(r'^[A-Za-z][A-Za-z0-9_]*$')
MOST_POINTS = 2000000                       # points of a filled box that are written


# ------------------------------------------------------------------ values --
def defaults(model):
    return {'on': False, 'kind': 'solid', 'coupled': False, 'rho': 2500.0, 'youngs': 1e7, 'poisson': 0.3, 'Cp': 840.0, 'T0': 293.15,
            'liquid': 'H2O', 'boil': False, 'vapour': 0.0, 'breakup': 'ReitzDiwakar', 'coalescence': False,
            'drag': '', 'sphericity': 0.8, 'gravityOn': True, 'gravity': [0.0, 0.0, -9.81],
            'pressureGradient': False, 'virtualMass': False, 'Cvm': 0.5, 'lift': False, 'dispersion': 'none', 'heat': True,
            'restitution': 0.9, 'friction': 0.1, 'packed': 0.62, 'packing': 'explicit', 'pSolid': 10.0,
            'every': 10, 'trackTime': 0.0, 'maxCo': 0.3, 'integration': 'Euler',
            'volumeField': False, 'collisionField': False, 'erosion': False, 'erosionPatches': [], 'hardness': 1.0e9, 'tracks': True,
            'impacts': [], 'injectors': {}}


INJECTOR = {'kind': 'patch', 'name': 'injector', 'patch': '', 'cellZone': '',
            'position': [0.0, 0.0, 0.0], 'direction': [0.0, 0.0, -1.0], 'inner': 0.0, 'outer': 10.0, 'disc': False, 'dInner': 0.0,
            'dOuter': 1e-3, 'flowType': 'speed', 'speed': 1.0, 'pressure': 2.0e5, 'Cd': 0.9,
            'points': '0 0 0', 'rows': '', 'file': '', 'min': [0.0, 0.0, 0.0], 'max': [0.1, 0.1, 0.1], 'spacing': 0.01, 'jitter': 0.0,
            'density': 1e6, 'velocity': 'flow', 'U0': [0.0, 0.0, 0.0],
            'amount': 'rate', 'massRate': 1e-3, 'mass': 1e-3, 'number': 1000.0, 'perParcel': 1.0, 'parcels': 1000.0, 'start': 0.0,
            'duration': 0.0, 'size': 'fixed', 'd': 1e-4, 'dMin': 2e-5, 'dMax': 2e-4, 'spread': 3.0, 'sigma': 2e-5, 'sizeTable': '',
            'sharesOf': 'mass'}


def new_row(ctx, key, kind):
    kind = kind if kind in INJECTORS else 'patch'
    names = {v.get('name') for _, v in injectors(ctx)}
    n = 1
    while 'injector%d' % n in names:
        n += 1
    row = {'kind': kind, 'name': 'injector%d' % n}
    if kind == 'patch':
        opened = [p['name'] for p in ctx.patches if ctx.role(p) in ctx.open_roles]
        inlets = [p['name'] for p in ctx.patches if ctx.role(p) in ('velocityInlet', 'massFlowInlet', 'totalPressureInlet')]
        row['patch'] = (inlets or opened or [''])[0]
    bounds = ctx.quality.get('bounds')
    if bounds:
        # a place inside the mesh to start from: its middle, and a box of the middle half
        lo, hi = [[float(x) for x in b] for b in bounds]
        mid = [0.5 * (a + b) for a, b in zip(lo, hi)]
        size = [b - a for a, b in zip(lo, hi)]
        tidy = lambda v: [float('%.4g' % x) if abs(x) > 1e-9 * max(size) else 0.0 for x in v]            # noqa: E731
        row.update(position=tidy(mid), points=' '.join('%g' % x for x in tidy(mid)),
                   min=tidy([m - s / 4 for m, s in zip(mid, size)]), max=tidy([m + s / 4 for m, s in zip(mid, size)]),
                   spacing=float('%.2g' % (max(size) / 20)))
    if kind in ('points', 'box', 'zone'):
        row.update(amount='number', velocity='vector')
    if kind == 'zone':
        row['cellZone'] = ctx.zones[0] if ctx.zones else ''
    return row


def values(ctx):
    return ctx.px('particles')


def injectors(ctx):
    """[(row, values)]: each with what it lacks filled in."""
    return [(k, S.merge(INJECTOR, v)) for k, v in S.px.rows(ctx, 'particles', 'injectors')]


def is_dense(ctx):
    return ctx.m['physics'].get('flow') == 'dense'


def kind_of(ctx, v=None):
    v = v or values(ctx)
    if is_dense(ctx):
        return 'dense'
    k = v['kind'] if v['kind'] in kinds(ctx) else 'solid'
    return k


def kinds(ctx):
    """What can be modelled in this flow."""
    if is_dense(ctx):
        return ['dense']
    gas = ctx.compressible and not ctx.liquid and not getattr(ctx, 'boussinesq', False)
    # (heat needs a flow with a temperature; evaporation a gas that can hold the vapour; collisions a run in time)
    return ['solid'] + ([] if ctx.iterating else ['colliding']) + (['thermo'] if ctx.compressible else []) + (['droplets', 'spray'] if gas else [])


def evaporates(ctx):
    return kind_of(ctx) in ('droplets', 'spray')


def own_vapour(ctx):
    """The gas is one fluid: this module makes it a mixture of that gas and the vapour of the drops."""
    return evaporates(ctx) and (ctx.physics is None or ctx.m['physics']['flow'] == 'buoyant')


def gas_name(ctx):
    n = str(ctx.m['physics'].get('fluid', 'air'))
    return n if WORD.match(n) and n not in ('custom', liquid(ctx)) else 'gas'


def liquid(ctx):
    n = values(ctx)['liquid']
    return n if n in LIQUIDS else 'H2O'


def gravity(ctx):
    """The gravity on the particles: the flow's own where it has one."""
    if ctx.m['physics']['flow'] == 'buoyant':
        return [float(x) for x in ctx.px('buoyant')['gravity']]
    g = values(ctx)
    return [float(x) for x in g['gravity']] if g['gravityOn'] else [0.0, 0.0, 0.0]


def own_gravity(ctx):
    """constant/g is this module's to write (the flow writes none)."""
    return ctx.physics is None or is_dense(ctx)


def phase(ctx, name):
    """The name of a field of the fluid: with the phase's name in the dense flow (U.air)."""
    return '%s.%s' % (name, ctx.dense_phase) if is_dense(ctx) else name


def coupled(ctx):
    return True if is_dense(ctx) else bool(values(ctx)['coupled'])


# ------------------------------------------------------------ the interface --
def fits(ctx):
    flow = ctx.m['physics']['flow']
    return not ctx.density_based and not ctx.vof and (ctx.physics is None or flow in ('buoyant', 'species', 'dense'))


def switch(case, model, on):
    pass


def context(ctx):
    if own_vapour(ctx):
        ctx.solver = 'multicomponentFluid'
        for n in (gas_name(ctx), liquid(ctx)):
            if n not in ctx.fields:
                ctx.fields.append(n)
            ctx.dims[n] = '[0 0 0 0 0 0 0]'


def start(ctx, init):
    if own_vapour(ctx):
        y = float(values(ctx)['vapour'])
        init[liquid(ctx)], init[gas_name(ctx)] = y, 1.0 - y


def field_bc(ctx, field, patch, b, init):
    if own_vapour(ctx) and field in (gas_name(ctx), liquid(ctx)):
        role = b['role']
        if role in ('velocityInlet', 'massFlowInlet'):
            return {'type': 'fixedValue', 'value': S.uniform(init[field])}
        if role in ctx.open_roles:
            return {'type': 'inletOutlet', 'inletValue': S.uniform(init[field]), 'value': S.uniform(init[field])}
        return {'type': 'zeroGradient'}


def boundary_fields(ctx, role, fields):
    if role in ('symmetry', 'periodic', 'constraint', 'unassigned'):
        return fields
    wall = role not in ctx.open_roles and role != 'atmosphere'
    rebound = lambda b: b.get('particles') == 'rebound'                                                # noqa: E731
    return fields + [
        S.F('particles', 'Particle boundary condition', 'choice', 'rebound' if wall else 'escape',
            options=[['rebound', 'Reflect'], ['stick', 'Trap (stick)'], ['escape', 'Escape']],
            help='Behaviour of particles that reach this boundary. Escaped and trapped particles are counted per boundary (Monitor).'),
        S.F('particlesE', 'Normal restitution coefficient', 'number', 1.0, '-', when=rebound, min=0,
            help='Ratio of the wall-normal velocity after and before impact. 1: elastic; sand on steel: about 0.6 to 0.9.'),
        S.F('particlesMu', 'Tangential momentum loss (mu)', 'number', 0.0, '-', when=rebound, min=0,
            help='Fraction of the tangential velocity lost at each impact. 0: none; sand on steel: about 0.1.'),
    ]


def fv_models(ctx):
    if is_dense(ctx):
        return {}                           # the solver holds the cloud itself
    return {'clouds': {'type': 'clouds', 'libs': S.Raw('libs            ("liblagrangianParcel.so");')}}


def vapour_mixture(ctx, body):
    """The gas of one kind as a mixture of it and the vapour."""
    n, (_, W, Cp, mu) = liquid(ctx), LIQUIDS[liquid(ctx)]
    mix, thermo = body.pop('mixture'), body['thermoType']
    thermo['mixture'] = 'multicomponentMixture'
    # (OpenFOAM compiles mixtures of perfect gases on the density or on psi; the flow's own choice holds)
    transport = {'As': mu * (1 + 600.0 / 350.0) / math.sqrt(350.0), 'Ts': 600.0} if thermo['transport'] == 'sutherland' else {'mu': mu}
    body['species'] = [gas_name(ctx), n]
    body['defaultSpecie'] = gas_name(ctx)
    body[gas_name(ctx)] = mix
    body[n] = {'specie': {'molWeight': W}, 'thermodynamics': {'Cp': Cp, 'hf': 0}, 'transport': dict(transport, Pr=0.8)}


def change(ctx, name, body):
    if name == 'constant/physicalProperties' and evaporates(ctx):
        if own_vapour(ctx):
            vapour_mixture(ctx, body)
        body.setdefault('liquids', {})[liquid(ctx)] = S.Raw('%s;' % liquid(ctx))
        body.setdefault('solids', {})
    elif name == 'constant/physicalProperties' and kind_of(ctx) == 'thermo':
        v = values(ctx)
        body['liquids'] = {}
        body['solids'] = {'ash': {'rho': float(v['rho']), 'Cp': float(v['Cp']), 'kappa': 1, 'hf': 0, 'emissivity': 1}}       # (OpenFOAM's name for "a solid")
    elif name == 'constant/physicalProperties' and 'rho' not in body and not ctx.compressible and not is_dense(ctx):
        body['rho'] = '[1 -3 0 0 0 0 0] ' + S.num(ctx.rho)       # the drag needs the fluid's density
    elif name == 'system/fvSchemes' and own_vapour(ctx):
        div = body['divSchemes']
        div['div(phi,Yi_h)'] = ('bounded ' if ctx.steady else '') + 'Gauss upwind'
    elif name == 'system/fvSolution' and own_vapour(ctx):
        species = '"(Yi|%s|%s)"' % (gas_name(ctx), liquid(ctx))
        body['solvers'][species] = {'solver': 'PBiCGStab', 'preconditioner': 'DILU', 'tolerance': 1e-10, 'relTol': 0.1, 'minIter': 1}
        body['solvers'][species[:-1] + 'Final"'] = {'solver': 'PBiCGStab', 'preconditioner': 'DILU', 'tolerance': 1e-10, 'relTol': 0, 'minIter': 1}
        if ctx.steady:
            body['relaxationFactors']['equations'][species] = 0.7


def files(ctx, files):
    files['constant/cloudProperties'] = S.foam_file('dictionary', 'constant', 'cloudProperties', cloud_properties(ctx))
    if own_gravity(ctx):
        files['constant/g'] = S.foam_file('uniformDimensionedVectorField', 'constant', 'g',
                                          {'dimensions': '[0 1 -2 0 0 0 0]', 'value': S.vec(gravity(ctx))})
    for _, i in injectors(ctx):
        if i['kind'] in ('points', 'box'):
            pts = points_of(ctx, i)
            files['constant/%sPositions' % i['name']] = S.foam_file(
                'vectorField', 'constant', '%sPositions' % i['name'],
                '%d\n(\n%s\n)\n' % (len(pts), '\n'.join('(%.9g %.9g %.9g)' % tuple(p) for p in pts)))


# --------------------------------------------------------------- the points --
def numbers_of(text, what, width):
    """Rows of <width> numbers from text: one row per line or ;"""
    rows = []
    for line in re.split(r'[;\n]+', str(text)):
        line = line.split('#')[0].replace('(', ' ').replace(')', ' ').replace(',', ' ').strip()
        if not line:
            continue
        try:
            r = [float(x) for x in line.split()]
        except ValueError:
            if not rows:
                continue                    # (a heading)
            raise S.SetupError('%s: "%s" is not a valid row of numbers' % (what, line[:60]))
        if len(r) != width:
            raise S.SetupError('%s: %d numbers per row are required, "%s" has %d' % (what, width, line[:60], len(r)))
        rows.append(r)
    return rows


def text_or_file(ctx, i, text):
    name = str(i['file']).strip()
    if not name:
        return text
    f = Path(name).expanduser()
    f = f if f.is_absolute() else ctx.case / f
    if not f.is_file() or f.stat().st_size > 200e6:
        raise S.SetupError('%s: the file %s cannot be read' % (i['name'], f))
    return f.read_text(errors='replace')


def points_of(ctx, i):
    if i['kind'] == 'points':
        return numbers_of(text_or_file(ctx, i, i['points']), i['name'], 3)
    lo, hi, s = [float(x) for x in i['min']], [float(x) for x in i['max']], float(i['spacing'])
    n = box_counts(i)
    if n[0] * n[1] * n[2] > MOST_POINTS or min(n) < 1:
        return []
    # in the middle of cubes of the spacing, the rows in the middle of the box; moved by up to <jitter> of the spacing (the
    # same way every time the files are written)
    rnd = random.Random(1)
    off = [0.5 * (b - a - (m - 1) * s) for a, b, m in zip(lo, hi, n)]
    j = 0.5 * s * min(max(float(i['jitter']), 0.0), 1.0)
    return [[lo[0] + off[0] + a * s + (rnd.uniform(-j, j) if j else 0.0), lo[1] + off[1] + b * s + (rnd.uniform(-j, j) if j else 0.0),
             lo[2] + off[2] + c * s + (rnd.uniform(-j, j) if j else 0.0)] for c in range(n[2]) for b in range(n[1]) for a in range(n[0])]


def box_counts(i):
    s = float(i['spacing'])
    if s <= 0:
        return [0, 0, 0]
    return [int(math.floor((float(b) - float(a)) / s + 1e-6)) or (1 if b >= a else 0) for a, b in zip(i['min'], i['max'])]


def nozzles(ctx, i):
    """A table of sources as one nozzle (a point) per row: x y z  u v w  d  mass flow. Not OpenFOAM's own table models (13 and
    14): the one for particles without heat reads past the end of a list it never sized and crashes, and those with heat
    share the total mass equally over the rows, whatever flow each row gives."""
    out = {}
    for n, r in enumerate(numbers_of(text_or_file(ctx, i, i['rows']), i['name'], 8), 1):
        name = '%s_%d' % (i['name'], n)
        speed = S.mag(r[3:6])
        out[name] = dict(i, kind='cone', name=name, position=list(r[:3]), direction=list(r[3:6]) if speed > 0 else [0.0, 0.0, 1.0], speed=speed,
                         flowType='speed', disc=False, inner=0.0, outer=0.0, size='fixed', d=r[6], amount='rate', massRate=r[7])
    return out


# ------------------------------------------------------ constant/cloudProperties --
def coeffs(name):
    """OpenFOAM 13 names the dictionary of a model's numbers <model>Coeffs, 14 by the model."""
    return name if int(S.openfoam_version()) >= 14 else name + 'Coeffs'


def material(ctx):
    """(density, Cp) of the particles."""
    v = values(ctx)
    return LIQUID_START[liquid(ctx)] if evaporates(ctx) else (float(v['rho']), float(v['Cp']))


def size_distribution(i):
    # (Q: what the given shares count. 0: the number of particles; 3: their volume, so their mass)
    q = 3 if i['sharesOf'] == 'mass' else 0
    if i['size'] == 'rosin':
        return {'type': 'RosinRammler', 'Q': q, 'min': float(i['dMin']), 'max': float(i['dMax']), 'd': float(i['d']), 'n': float(i['spread'])}
    if i['size'] == 'normal':
        return {'type': 'normal', 'Q': q, 'min': float(i['dMin']), 'max': float(i['dMax']), 'mu': float(i['d']), 'sigma': float(i['sigma'])}
    if i['size'] == 'table':
        rows = numbers_of(i['sizeTable'], i['name'] + ', sizes', 2)
        return {'type': 'tabulatedDensity', 'Q': q, 'distribution': S.Raw('distribution    (%s);' % ' '.join('(%g %g)' % tuple(r) for r in rows))}
    return {'type': 'fixedValue', 'value': float(i['d'])}


def mean_diameter(i):
    if i['size'] == 'table':
        try:
            rows = numbers_of(i['sizeTable'], '', 2)
            return sum(a * b for a, b in rows) / sum(b for _, b in rows)
        except (S.SetupError, ZeroDivisionError):
            return float(i['d'])
    return float(i['d'])


def injector(ctx, i):
    k = i['kind']
    d = {'type': {'patch': 'patchInjection', 'cone': 'coneInjection', 'points': 'manualInjection', 'box': 'manualInjection',
                  'zone': 'cellZoneInjection'}[k]}
    in_time = not ctx.iterating
    if in_time:
        d['SOI'] = float(i['start'])
    amount = i['amount'] if not (ctx.iterating and i['amount'] == 'total') else 'rate'
    if k in ('points', 'box', 'zone'):
        if amount == 'number' or ctx.iterating:
            d['nParticle'] = float(i['perParcel'])
        else:
            d.update(massTotal=float(i['mass']), uniformParcelSize='nParticle')
    elif amount == 'number':
        d.update(nParticle=float(i['perParcel']), parcelsPerSecond=float(i['number']) / max(float(i['perParcel']), 1e-300))
    else:
        d.update(uniformParcelSize='volume', parcelsPerSecond=float(i['parcels']))
        if amount == 'total':
            d['massTotal'] = float(i['mass'])
        else:
            d['massFlowRate'] = float(i['massRate'])
    if k in ('patch', 'cone') and in_time:
        d['duration'] = float(i['duration']) if float(i['duration']) > 0 else (
            1e300 if amount != 'total' else max(float(ctx.m['run']['endTime']) - float(i['start']), 1e-9))
    U0 = S.vec(i['U0'])
    if k == 'patch':
        d['patchName'] = i['patch']
        d['U0'] = U0 if i['velocity'] != 'flow' else phase(ctx, 'U') if in_time else S.vec(inlet_velocity(ctx, i['patch']) or [0, 0, 0])
    elif k == 'cone':
        d.update(position=S.vec(i['position']), direction=S.vec(S.unit(i['direction'])), thetaInner=float(i['inner']), thetaOuter=float(i['outer']),
                 injectionMethod='disc' if i['disc'] else 'point')
        if i['disc'] or i['flowType'] == 'discharge':
            d.update(dInner=float(i['dInner']), dOuter=float(i['dOuter']))
        d.update({'speed': {'flowType': 'constantVelocity', 'Umag': float(i['speed'])},
                  'pressure': {'flowType': 'pressureDrivenVelocity', 'Pinj': float(i['pressure'])},
                  'discharge': {'flowType': 'flowRateAndDischarge', 'Cd': float(i['Cd'])}}[i['flowType']])
    elif k == 'zone':
        d.update(cellZone=i['cellZone'], numberDensity=float(i['density']), U0=U0)
    else:
        d.update(positionsFile='"%sPositions"' % i['name'], ignoreOutOfBounds=True, U0=U0)
    d['sizeDistribution'] = size_distribution(i)
    return d


def inlet_velocity(ctx, name):
    """The velocity set at an inlet, or None. For the steady run: there OpenFOAM (13 and 14) copies the injectors after the
    first release and forgets in the copy that they take the velocity of the flow, so that the next particles start with
    not-a-number (PatchInjection's copy constructor); a vector is kept."""
    p = next((q for q in ctx.patches if q['name'] == name), None)
    if p is None or ctx.role(p) != 'velocityInlet':
        return None
    b = S.bvalues(ctx, p)
    if b['specify'] != 'normal':
        return [float(x) for x in b['velocity']]
    n = S.inlet_normal(ctx.case, name)
    return [float(b['speed']) * x for x in n] if n else None


def largest(ctx):
    """The largest diameter that can be injected (the reach of a collision)."""
    out = 0.0
    for _, i in injectors(ctx):
        if i['kind'] == 'table':
            out = max([out] + [r[6] for r in numbers_of(text_or_file(ctx, i, i['rows']), i['name'], 8)])
        elif i['size'] == 'table':
            out = max([out] + [r[0] for r in numbers_of(i['sizeTable'], i['name'], 2)])
        else:
            out = max(out, float(i['d'] if i['size'] == 'fixed' else i['dMax']))
    return out


def walls_of_particles(ctx):
    """{patch: what happens there}, for every patch the mesh does not decide."""
    out = {}
    for p in ctx.patches:
        if ctx.role(p) in ('symmetry', 'periodic', 'constraint', 'unassigned'):
            continue
        b = S.bvalues(ctx, p)
        d = {'type': b.get('particles', 'rebound')}
        if d['type'] == 'stick' and ctx.iterating:
            d['type'] = 'escape'            # (OpenFOAM goes on computing a stuck particle until its time is up; monitors() counts it as stuck)
        if d['type'] == 'rebound':
            d.update(e=float(b.get('particlesE', 1.0)), mu=float(b.get('particlesMu', 0.0)))
        out[p['name']] = d
    return out


def cloud_properties(ctx):
    v, k = values(ctx), kind_of(ctx)
    heat = k in ('thermo', 'droplets', 'spray')
    wet = k in ('droplets', 'spray')
    rho, Cp = material(ctx)
    implicit = 'explicit' if wet and not ctx.iterating else 'semiImplicit'
    terms = ['U'] + (['h', 'radiation'] if heat else []) + (['rho', 'Yi'] if wet else [])
    # a steady run: the particles are followed from their source to their end every so many iterations, and what they do to
    # the flow is taken over gently
    solution = {'coupled': coupled(ctx), 'cellValueSourceCorrection': False, 'maxCo': float(v['maxCo'])}
    if ctx.iterating:
        solution.update(transient=False, calcFrequency=max(1, int(v['every'])), maxTrackTime=track_time(ctx))
    else:
        solution['transient'] = True
    inter = [phase(ctx, 'rho'), phase(ctx, 'mu')] + ([phase(ctx, 'alpha')] if k == 'dense' else []) \
        + (['T', 'Cp', 'kappa'] if heat else []) + (['p'] if heat else [])
    solution['interpolationSchemes'] = {phase(ctx, 'U'): 'cellPoint', **{n: 'cell' for n in inter}}
    if k == 'dense':
        solution['averagingMethod'] = 'dual'
    solution['integrationSchemes'] = {'U': v['integration'], **({'T': 'analytical'} if heat else {})}
    if coupled(ctx):
        solution['sourceTerms'] = {**({'resetOnStartup': False} if ctx.iterating else {}), 'schemes': {t: '%s %g' % (implicit, 0.5 if ctx.iterating else 1) for t in terms}}

    constants = {'rho0': rho}
    if k == 'colliding':
        constants.update(youngsModulus=float(v['youngs']), poissonsRatio=float(v['poisson']), alphaMax=0.99)
    if heat:
        constants.update(T0=float(v['T0']), Cp0=Cp)
    if wet:
        constants['constantVolume'] = False
    if k == 'thermo':
        constants.update(epsilon0=1, f0=0.5)
    body = {'type': KINDS[k][0], 'solution': solution, 'constantProperties': constants}

    forces = {}
    drag = drag_of(ctx, v)
    if drag != 'none':
        forces[drag] = {'alphac': phase(ctx, 'alpha')} if drag in DENSE_DRAG else {'phi': float(v['sphericity'])} if drag == 'nonSphereDrag' else S.Raw(drag + ';')
    if S.mag(gravity(ctx)) > 0:
        forces['gravity'] = S.Raw('gravity;')
    if v['pressureGradient']:
        forces['pressureGradient'] = {'U': phase(ctx, 'U')}
    if v['virtualMass']:
        forces['virtualMass'] = {'Cvm': float(v['Cvm']), 'U': phase(ctx, 'U')}
    if v['lift']:
        forces['SaffmanMeiLiftForce'] = {'U': phase(ctx, 'U')}
    sources = {}
    for _, i in injectors(ctx):
        sources.update({n: injector(ctx, one) for n, one in (nozzles(ctx, i) if i['kind'] == 'table' else {i['name']: i}).items()})
    sub = {'particleForces': forces, 'injectionModels': sources}
    dispersion = {'stochastic': 'stochasticDispersionRAS', 'gradient': 'gradientDispersionRAS'}.get(v['dispersion'], 'none') if can_disperse(ctx) else 'none'
    sub['dispersionModel'] = dispersion
    sub['patchInteractionModel'] = 'localInteraction'
    sub[coeffs('localInteraction')] = {'patches': walls_of_particles(ctx)}
    sub['surfaceFilmModel'] = 'none'
    sub['stochasticCollisionModel'] = 'none'
    sub['radiation'] = 'off'
    if k == 'colliding':
        reach = largest(ctx)
        dash = {'useEquivalentSize': False, 'alpha': damping(float(v['restitution'])), 'b': 1.5, 'mu': float(v['friction']),
                'cohesionEnergyDensity': 0, 'collisionResolutionSteps': 12}
        sub['collisionModel'] = 'pairCollision'
        sub[coeffs('pairCollision')] = {
            'maxInteractionDistance': reach, 'writeReferredParticleCloud': False, 'pairModel': 'pairSpringSliderDashpot',
            coeffs('pairSpringSliderDashpot'): dash, 'wallModel': 'wallSpringSliderDashpot',
            coeffs('wallSpringSliderDashpot'): dict(dash, youngsModulus=float(v['youngs']), poissonsRatio=float(v['poisson']))}
    if heat:
        sub['heatTransferModel'] = 'RanzMarshall' if v['heat'] or wet else 'none'
        sub[coeffs('RanzMarshall')] = {'BirdCorrection': wet}
    if k == 'thermo':
        # (OpenFOAM takes the specific heat from here at every step; without it the run crashes)
        sub.update({'compositionModel': 'singlePhaseMixture', coeffs('singlePhaseMixture'): {'phases': S.Raw('phases          ( solid { ash 1; } );')}})
    if wet:
        change_model = 'liquidEvaporationBoil' if v['boil'] else 'liquidEvaporation'
        sub.update({'compositionModel': 'singlePhaseMixture', coeffs('singlePhaseMixture'): {
            'phases': S.Raw('phases          ( liquid { %s 1; } );' % liquid(ctx))},
            'phaseChangeModel': change_model,
            # (the heat of evaporation itself: right whatever level the enthalpies of the gas are counted from)
            coeffs(change_model): {'enthalpyTransfer': 'latentHeat', 'activeLiquids': S.Raw('activeLiquids   ( %s );' % liquid(ctx))}})
    if k == 'spray':
        sub['atomisationModel'] = 'none'
        sub['breakupModel'] = v['breakup']
        if v['breakup'] != 'none':
            sub[coeffs(v['breakup'])] = BREAKUP_COEFFS[v['breakup']]
            sub.setdefault(coeffs('TAB'), OSCILLATION)
        if v['coalescence']:
            sub['stochasticCollisionModel'] = 'ORourke'
            sub[coeffs('ORourke')] = {'coalescence': True}
    if k == 'dense':
        sub.update(packing(ctx, v))
    body['subModels'] = sub
    body['cloudFunctions'] = cloud_functions(ctx, v)
    return body


def packing(ctx, v):
    packed = float(v['packed'])
    model = v['packing'] if v['packing'] in ('implicit', 'explicit') else 'explicit'
    stress = {'type': 'HarrisCrighton', 'alphaPacked': packed, 'pSolid': float(v['pSolid']), 'beta': 2.0}
    numbers = {'alphaMin': 0.0001, 'rhoMin': 1.0, 'applyLimiting': True, 'applyGravity': False, 'particleStressModel': dict(stress, eps=1e-2)} \
        if model == 'implicit' else {'particleStressModel': dict(stress, eps=1e-7), 'correctionLimitingMethod': {'type': 'absolute', 'e': 0.9}}
    return {'packingModel': model, coeffs(model): numbers, 'dampingModel': 'none', 'isotropyModel': 'stochastic',
            coeffs('stochastic'): {'timeScaleModel': {'type': 'isotropic', 'alphaPacked': packed, 'e': float(v['restitution'])}}}


def damping(e):
    """OpenFOAM's damping number alpha of a soft sphere (Tsuji, Tanaka, Ishida 1992) for a coefficient of restitution e: the
    closed form of their curve (Antypov, Elliott 2011). 0 keeps all the speed."""
    e = min(max(e, 0.05), 1.0)
    return round(-math.sqrt(5.0) * math.log(e) / math.sqrt(math.log(e) ** 2 + math.pi ** 2), 5)


def cloud_functions(ctx, v):
    out = {}
    if v['volumeField']:
        out['volumeFraction1'] = {'type': 'volumeFraction'}
    if v['collisionField']:
        out['patchCollisionDensity1'] = {'type': 'patchCollisionDensity', 'minSpeed': 1e-6}
    walls = [p for p in v['erosionPatches'] if p in {q['name'] for q in ctx.patches}]
    if v['erosion'] and walls:
        out['particleErosion1'] = {'type': 'particleErosion', 'patches': walls, 'p': float(v['hardness']), 'psi': 2.0, 'K': 2.0}
    listed = [p for p in v['impacts'] if p in {q['name'] for q in ctx.patches}]
    if listed:
        out['patchPostProcessing1'] = {'type': 'patchPostProcessing', 'maxStoredParcels': 1000000, 'patches': listed}
    if ctx.iterating and v['tracks']:
        out['particleTracks1'] = {'type': 'particleTracks', 'trackInterval': 1, 'maxSamples': 1000000, 'resetOnWrite': True}
    return out


def can_disperse(ctx):
    return ctx.turb['kind'] == 'RAS' and not is_dense(ctx)


def drags(ctx):
    """The drag laws offered: those of a bed only where the solver knows the share of the particles."""
    return list(DENSE_DRAG) + ['sphereDrag', 'SchillerNaumannDrag'] if is_dense(ctx) else [d for d in DRAG if d not in DENSE_DRAG]


def drag_of(ctx, v):
    """The drag law used: the chosen one, or (nothing chosen, or not offered here) the usual one of the kind."""
    return v['drag'] if v['drag'] in drags(ctx) else 'ErgunWenYuDrag' if is_dense(ctx) else 'sphereDrag'


def track_time(ctx):
    """How long a particle is followed in a steady run: given, or 10 times the time the flow takes through the domain."""
    t = float(values(ctx)['trackTime'])
    if t > 0:
        return t
    bounds, speed = ctx.quality.get('bounds'), ctx.reference_speed() or 0.0
    size = S.mag([float(b) - float(a) for a, b in zip(*bounds)]) if bounds else 1.0
    return float('%.3g' % (10 * size / speed)) if speed > 0 else 100.0


# -------------------------------------------------------------------- form --
def sections(ctx, sections):
    v, k, f = values(ctx), kind_of(ctx), S._field
    p = 'px.particles.'
    out = []
    if k != 'dense':
        out.append(f(p + 'kind', 'Particle type', 'choice', k, options=[[x, KINDS[x][1]] for x in kinds(ctx)],
                     help='Inert particles: transported by the flow, reflect or stick at walls. Colliding particles: every contact is resolved (up to about 100,000 particles). Heat transfer, droplets and spray require a flow with the energy equation.'
                          ''))
        out.append(f(p + 'coupled', 'Two-way coupling', 'bool', bool(v['coupled']),
                     help='Off: one-way coupling, valid below a mass loading of about 0.1. On: drag, heat and vapour source terms are applied to the flow.'))
    if k in ('droplets', 'spray'):
        out += [f(p + 'liquid', 'Droplet liquid', 'choice', liquid(ctx), options=[[n, x[0]] for n, x in LIQUIDS.items()],
                  help='Density, vapour pressure and latent heat are taken from the OpenFOAM liquid library as functions of temperature.'),
                f(p + 'boil', 'Droplet boiling', 'bool', bool(v['boil']), help='For droplets in gas above their boiling point: adds the boiling evaporation rate.')]
        if own_vapour(ctx):
            out.append(f(p + 'vapour', 'Vapour mass fraction in the gas', 'number', v['vapour'], unit='kg/kg', min=0, max=1,
                         help='Initial and inlet mass fraction of vapour in the gas. Dry gas: 0; room air at 20 C and 50 % humidity: 0.0073.'))
    else:
        out.append(f(p + 'rho', 'Particle density', 'number', v['rho'], unit='kg/m3', min=0, help='Glass: 2500, sand: 2650, steel: 7850, coal: 1300, pollen: 1000.'))
    if k == 'colliding':
        out += [f(p + 'youngs', 'Young\'s modulus', 'number', v['youngs'], unit='Pa', min=0,
                  help='The physical value (glass 6e10) requires very short time steps. 1e6 to 1e8 gives the same motion as long as the particle overlap stays below 1 %.'),
                f(p + 'poisson', 'Poisson\'s ratio', 'number', v['poisson'], unit='-', min=0, max=0.5)]
    if k in ('colliding', 'dense'):
        out.append(f(p + 'restitution', 'Particle-particle restitution coefficient', 'number', v['restitution'], unit='-', min=0, max=1, help='Ratio of the relative velocity after and before a collision. Glass beads: 0.9 to 0.97.'))
    if k == 'colliding':
        out.append(f(p + 'friction', 'Particle-particle friction coefficient', 'number', v['friction'], unit='-', min=0, help='Glass beads: 0.1; sand: 0.4 to 0.6.'))
    if k == 'dense':
        out += [f(p + 'packed', 'Close-packing volume fraction', 'number', v['packed'], unit='-', min=0, max=0.74, help='Random packing of spheres: 0.6 to 0.65.'),
                f(p + 'pSolid', 'Particle stress coefficient (Harris-Crighton)', 'number', v['pSolid'], unit='Pa', min=0, help='Constant of the Harris-Crighton particle stress model that limits packing. Typical: 5 to 10.'),
                f(p + 'packing', 'Packing model', 'choice', v['packing'], options=[['explicit', 'Explicit (per-particle velocity correction)'], ['implicit', 'Implicit (particle stress equation)']],
                             help='In our test bed (1 mm glass, 0.9 m/s air) explicit was stable at time steps of 0.5 ms, where implicit diverged; implicit required 0.2 ms.')]
    if k == 'thermo':
        out.append(f(p + 'Cp', 'Specific heat', 'number', v['Cp'], unit='J/(kg K)', min=0, help='Glass, sand: 840; steel: 470; coal: 1200.'))
    if k in ('thermo', 'droplets', 'spray'):
        out.append(f(p + 'T0', 'Injection temperature', 'number', v['T0'], unit='K', min=0))

    out.append(f(None, 'Forces', 'info', '', heading=True))
    drag = drag_of(ctx, v)
    out.append(f(p + 'drag', 'Drag', 'choice', drag, options=[[d, DRAG[d]] for d in drags(ctx)],
                 help='The two sphere drag laws differ by up to 5 % below a Reynolds number of 1000. In dense beds neighbouring particles matter: use Ergun / Wen-Yu.'))
    if drag == 'nonSphereDrag':
        out.append(f(p + 'sphericity', 'Sphericity', 'number', v['sphericity'], unit='-', min=0.05, max=1,
                     help='Surface area of a sphere of equal volume divided by the particle surface area. Sphere: 1; cube: 0.81; sand: 0.7 to 0.9; flakes: 0.3.'))
    if own_gravity(ctx):
        out.append(f(p + 'gravityOn', 'Gravity', 'bool', bool(v['gravityOn']), help='Net gravity force including buoyancy.'))
        if v['gravityOn']:
            out.append(f(p + 'gravity', 'Gravity vector', 'vector', v['gravity'], unit='m/s2', help='0 0 -9.81 when z points up.'))
    out += [f(p + 'lift', 'Shear lift (Saffman-Mei)', 'bool', bool(v['lift']), help='Lift force in shear flow: relevant near walls for particles of about 100 um or more.'),
            f(p + 'pressureGradient', 'Pressure gradient force', 'bool', bool(v['pressureGradient']), help='Force due to the pressure gradient in an accelerating fluid. Relevant when the particle density is comparable to the fluid density (in liquids).'),
            f(p + 'virtualMass', 'Virtual mass', 'bool', bool(v['virtualMass']), help='Inertia of the fluid accelerated with the particle. For particles in liquids and for bubbles.')]
    if v['virtualMass']:
        out.append(f(p + 'Cvm', 'Virtual mass coefficient', 'number', v['Cvm'], unit='-', min=0, help='Sphere: 0.5.'))
    if can_disperse(ctx):
        out.append(f(p + 'dispersion', 'Turbulent dispersion', 'choice', v['dispersion'],
                     options=[['none', 'None (mean flow only)'], ['stochastic', 'Stochastic (discrete random walk)'], ['gradient', 'Gradient dispersion (towards lower turbulence)']],
                     help='RANS models resolve only the mean flow: the dispersion of small particles by turbulent eddies is modelled stochastically.'))
    if k == 'thermo':
        out.append(f(p + 'heat', 'Heat transfer (Ranz-Marshall)', 'bool', bool(v['heat'])))
    if k == 'spray':
        out += [f(p + 'breakup', 'Droplet breakup model', 'choice', v['breakup'], options=[[n, x] for n, x in BREAKUP.items()],
                  help='Reitz-Diwakar is the standard choice for fuel sprays; TAB for low Weber numbers. OpenFOAM default constants are used.'),
                f(p + 'coalescence', 'Droplet collision and coalescence (O\'Rourke)', 'bool', bool(v['coalescence']))]

    out.append(f(None, 'Injections', 'info', '', heading=True))
    for row, i in injectors(ctx):
        out += injector_fields(ctx, row, i)
    out.append(S.px.list_fields(f, 'particles', 'injectors', 'Add injection', [[a, b] for a, b in INJECTORS.items() if a != 'zone' or ctx.zones],
                                help='Several injections can be active, each with its own size distribution and mass flow.'))

    out.append(f(None, 'Tracking and reporting', 'info', '', heading=True))
    if ctx.iterating:
        out += [f(p + 'every', 'Particle tracking interval', 'number', v['every'], unit='iterations', min=1, integer=True, help='In a steady run all particles are tracked from injection to termination once per interval, in iterations. Typical: 10.'),
                f(p + 'trackTime', 'Maximum tracking time', 'number', v['trackTime'], unit='s', min=0,
                  help='0: 10 times the flow-through time (%g s here). Particles still in the domain after this time are removed.' % track_time(ctx)),
                f(p + 'tracks', 'Record particle tracks', 'bool', bool(v['tracks']), help='The track of every particle at each saved result, displayed on the Results page.')]
    names = [q['name'] for q in ctx.patches if ctx.role(q) not in ('symmetry', 'periodic', 'constraint', 'unassigned')]
    walls = [q['name'] for q in ctx.patches if ctx.role(q) == 'wall']
    out += [f(p + 'maxCo', 'Maximum particle Courant number', 'number', v['maxCo'], unit='-', min=0.001, help='Particle sub-steps are limited so that no more than this fraction of a cell is crossed per sub-step. Typical: 0.3.'),
            f(p + 'integration', 'Time integration scheme', 'choice', v['integration'], options=[['Euler', 'Implicit (Euler)'], ['analytical', 'Exponential (exact for constant drag)']]),
            f(p + 'volumeField', 'Record particle volume fraction', 'bool', bool(v['volumeField'])) if k != 'dense' else None,
            f(p + 'collisionField', 'Record wall impact density', 'bool', bool(v['collisionField'])),
            f(p + 'erosion', 'Record wall erosion (Finnie)', 'bool', bool(v['erosion']), help='Volume removed from a ductile metal by hard particles (Finnie 1979), per wall face.') if walls else None]
    if v['erosion'] and walls:
        out += [f(p + 'erosionPatches', 'Eroding walls', 'patches', [n for n in v['erosionPatches'] if n in walls], options=walls),
                f(p + 'hardness', 'Wall hardness', 'number', v['hardness'], unit='Pa', min=0, help='Vickers hardness times 9.81e6. Mild steel: 1.3e9; aluminium: 0.4e9.')]
    out.append(f(p + 'impacts', 'Record particles arriving at', 'patches', [n for n in v['impacts'] if n in names], options=names,
                 help='One line per particle with time, diameter, velocity and position, in postProcessing/lagrangian/cloud/patchPostProcessing1.'))
    S.insert_section(sections, 'fluid', {'id': 'particles', 'title': 'Particles', 'fields': [x for x in out if x], 'note': '%d injection%s' % (len(injectors(ctx)), '' if len(injectors(ctx)) == 1 else 's')})


def injector_fields(ctx, row, i):
    f, p, k = S._field, 'px.particles.injectors.%s.' % row, i['kind']
    out = [S.px.row_head(f, 'particles', 'injectors', row, '%s: %s' % (i['name'], INJECTORS[k].lower())),
           f(p + 'name', 'Name', 'text', i['name'], help='A single word; the statistics of this injection are recorded under this name.')]
    if k == 'patch':
        names = [q['name'] for q in ctx.patches if ctx.role(q) not in ('symmetry', 'constraint')]
        out.append(f(p + 'patch', 'Boundary', 'choice', i['patch'], options=[[n, n] for n in names] + ([] if i['patch'] in names else [[i['patch'], 'choose…']]),
                     help='Particles are injected at random positions on this boundary.'))
    elif k == 'cone':
        out += [f(p + 'position', 'Position', 'vector', i['position'], unit='m'),
                f(p + 'direction', 'Direction', 'vector', i['direction']),
                f(p + 'inner', 'Inner cone angle', 'number', i['inner'], unit='deg', min=0, max=180, help='Half-angle, measured from the axis. 0: solid cone.'),
                f(p + 'outer', 'Outer cone angle', 'number', i['outer'], unit='deg', min=0, max=180, help='Half-angle, measured from the axis: 10 gives a 20 degree spray.'),
                f(p + 'disc', 'Disc injection (instead of point)', 'bool', bool(i['disc'])),
                f(p + 'flowType', 'Injection velocity', 'choice', i['flowType'], options=[['speed', 'Specified'], ['pressure', 'From injection pressure'], ['discharge', 'From mass flow rate and orifice area']])]
        if i['disc'] or i['flowType'] == 'discharge':
            out += [f(p + 'dInner', 'Orifice inner diameter', 'number', i['dInner'], unit='m', min=0), f(p + 'dOuter', 'Orifice outer diameter', 'number', i['dOuter'], unit='m', min=0)]
        out.append({'speed': lambda: f(p + 'speed', 'Nozzle exit velocity', 'number', i['speed'], unit='m/s', min=0),
                    'pressure': lambda: f(p + 'pressure', 'Injection pressure', 'number', i['pressure'], unit='Pa', min=0, help='Same reference as the flow pressure.'),
                    'discharge': lambda: f(p + 'Cd', 'Discharge coefficient', 'number', i['Cd'], unit='-', min=0, max=1, help='Sharp-edged orifice: 0.6 to 0.7; rounded: 0.9.')}[i['flowType']]())
    elif k == 'points':
        out += [f(p + 'points', 'Points', 'text', i['points'], help='x y z in metres; separate points with semicolons.'),
                f(p + 'file', 'Points file', 'text', i['file'], help='A text file with x y z on each line (a path, or a name inside the case).')]
    elif k == 'box':
        n = box_counts(i)
        out += [f(p + 'min', 'Minimum corner', 'vector', i['min'], unit='m'), f(p + 'max', 'Maximum corner', 'vector', i['max'], unit='m'),
                f(p + 'spacing', 'Particle spacing', 'number', i['spacing'], unit='m', min=0, help='Colliding particles must not overlap initially: use more than their largest diameter.'),
                f(p + 'jitter', 'Position perturbation', 'number', i['jitter'], unit='x spacing', min=0, max=1, help='0: regular lattice; 0.2 prevents crystalline packing of a settled bed.'),
                f(None, 'Resulting particle count', 'info', '%s particles (those outside the mesh are excluded)' % format(n[0] * n[1] * n[2], ','))]
    elif k == 'zone':
        out += [f(p + 'cellZone', 'Cell zone', 'choice', i['cellZone'], options=[[z, z] for z in ctx.zones] + ([] if i['cellZone'] in ctx.zones else [[i['cellZone'], 'choose…']])),
                f(p + 'density', 'Parcels per unit volume', 'number', i['density'], unit='1/m3', min=0)]
    elif k == 'table':
        out += [f(p + 'rows', 'Sources', 'text', i['rows'], help='One injection per line, or separated by semicolons: x y z, velocity u v w, diameter, mass flow rate in kg/s.'),
                f(p + 'file', 'Injection table file', 'text', i['file'], help='A text file with x y z u v w d kg/s on each line.')]

    if k == 'patch':
        out.append(f(p + 'velocity', 'Initial particle velocity', 'choice', i['velocity'], options=[['flow', 'Local flow velocity'], ['vector', 'Specified']]))
    if k in ('points', 'box', 'zone') or (k == 'patch' and i['velocity'] == 'vector'):
        out.append(f(p + 'U0', 'Velocity', 'vector', i['U0'], unit='m/s'))

    if k in ('points', 'box', 'zone'):
        if not ctx.iterating:
            out.append(f(p + 'amount', 'Quantity specified by', 'choice', 'total' if i['amount'] == 'total' else 'number', options=[['number', 'Particle count'], ['total', 'Total mass']]))
        if i['amount'] == 'total' and not ctx.iterating:
            out.append(f(p + 'mass', 'Total mass', 'number', i['mass'], unit='kg', min=0))
        else:
            out.append(f(p + 'perParcel', 'Particles per parcel', 'number', i['perParcel'], unit='-', min=0, help='1: every particle is tracked. Above 1: each parcel represents a group of identical particles.'))
    elif k in ('patch', 'cone'):
        kinds_ = [['rate', 'Mass flow rate']] + ([] if ctx.iterating else [['total', 'Total mass']]) + [['number', 'Particle rate']]
        amount = i['amount'] if i['amount'] in [x[0] for x in kinds_] else 'rate'
        out.append(f(p + 'amount', 'Quantity specified by', 'choice', amount, options=kinds_))
        if amount == 'number':
            out += [f(p + 'number', 'Particles', 'number', i['number'], unit='1/s', min=0),
                    f(p + 'perParcel', 'Particles per parcel', 'number', i['perParcel'], unit='-', min=0, help='1: every particle is tracked. Above 1: each parcel represents a group of identical particles.')]
        else:
            out.append(f(p + 'massRate', 'Mass flow rate', 'number', i['massRate'], unit='kg/s', min=0) if amount == 'rate' else f(p + 'mass', 'Total mass', 'number', i['mass'], unit='kg', min=0))
    if (k in ('patch', 'cone') and i['amount'] != 'number') or k == 'table':
        out.append(f(p + 'parcels', 'Number of parcels', 'number', i['parcels'], unit='total' if ctx.iterating else '1/s', min=0,
                     help='Number of tracked parcels; each represents as many physical particles as the mass requires. More parcels give smoother statistics but longer runs. Typical: 10,000 to 100,000 in the domain.'))
    if not ctx.iterating:
        out.append(f(p + 'start', 'Start time', 'number', i['start'], unit='s', min=0))
        if k in ('patch', 'cone', 'table'):
            out.append(f(p + 'duration', 'For', 'number', i['duration'], unit='s', min=0, help='0: until the end of the run.'))
    if k != 'table':
        out.append(f(p + 'size', 'Size distribution', 'choice', i['size'], options=SIZES))
        if i['size'] == 'table':
            out.append(f(p + 'sizeTable', 'Diameter distribution table', 'text', i['sizeTable'], help='Pairs of diameter (m) and probability density, separated by semicolons: 5e-5 1; 1e-4 3; 1.5e-4 1. Linear interpolation.'))
        else:
            out.append(f(p + 'd', {'fixed': 'Diameter', 'rosin': 'Rosin-Rammler diameter', 'normal': 'Mean diameter'}[i['size']], 'number', i['d'], unit='m', min=0,
                         help='63 % of the mass is in particles below this diameter.' if i['size'] == 'rosin' else 'Fine sand: 1e-4 to 2.5e-4; fog: 1e-5; rain: 1e-3.'))
        if i['size'] == 'rosin':
            out.append(f(p + 'spread', 'Rosin-Rammler exponent', 'number', i['spread'], unit='-', min=0, help='Spread parameter: larger values give a narrower distribution. Sprays: 2 to 4.'))
        if i['size'] == 'normal':
            out.append(f(p + 'sigma', 'Standard deviation', 'number', i['sigma'], unit='m', min=0))
        if i['size'] in ('rosin', 'normal'):
            out += [f(p + 'dMin', 'Minimum diameter', 'number', i['dMin'], unit='m', min=0), f(p + 'dMax', 'Maximum diameter', 'number', i['dMax'], unit='m', min=0)]
        if i['size'] != 'fixed':
            out.append(f(p + 'sharesOf', 'Distribution basis', 'choice', i['sharesOf'], options=[['mass', 'Mass'], ['number', 'Number']]))
    return out


# ---------------------------------------------------------------- findings --
def problems(ctx, roles, add):
    v, k = values(ctx), kind_of(ctx)
    here = 'px.particles.'
    rows = injectors(ctx)
    if not rows:
        add('warning', here + 'injectors', 'no injection defined: add one (Particles, Injections)')
    if v['kind'] != k and not is_dense(ctx):
        add('warning', here + 'kind', '%s: not available in this flow; inert particles are used' % KINDS.get(v['kind'], ('', v['kind']))[1].lower())
    if ctx.m['physics']['flow'] == 'species' and evaporates(ctx) and liquid(ctx) not in ctx.fields:
        add('error', here + 'liquid', 'the gas mixture has no species %s for the vapour: add it to the species' % liquid(ctx))
    if not evaporates(ctx) and float(v['rho']) <= 0:
        add('error', here + 'rho', 'the density of the particles must be above zero')
    if evaporates(ctx) and not v['coupled']:
        add('warning', here + 'coupled', 'two-way coupling is off: the gas does not receive the evaporated mass or the evaporative cooling')
    if is_dense(ctx) and drag_of(ctx, v) not in DENSE_DRAG:
        add('warning', here + 'drag', 'single-sphere drag in a dense bed: neighbouring particles are neglected and the drag is several times too low. Use Ergun / Wen-Yu')
    if ctx.rotating or ctx.sliding:
        add('warning', here + 'on', 'particles with a rotating zone: they are tracked in the stationary frame, where the walls of a rotating reference frame are at rest')
    if ctx.turb['kind'] == 'RAS' and v['dispersion'] == 'none' and not is_dense(ctx):
        small = [i for _, i in rows if mean_diameter(i) < 2e-5]
        if small:
            add('warning', here + 'dispersion', 'particles below 20 um follow the turbulent eddies, which a RANS model does not resolve: enable turbulent dispersion')
    names, patches = set(), {p['name'] for p in ctx.patches}
    bounds = ctx.quality.get('bounds')
    rho = material(ctx)[0]
    in_run = 0.0
    for row, i in rows:
        at = here + 'injectors.%s.' % row
        n = i['name']
        if not WORD.match(n):
            add('error', at + 'name', 'an injection name may contain only letters, digits and _: "%s"' % n)
        elif n in names:
            add('error', at + 'name', 'two injections are named %s' % n)
        names.add(n)
        if i['kind'] == 'patch' and i['patch'] not in patches:
            add('error', at + 'patch', '%s: select the injection boundary' % n)
        if i['kind'] == 'patch' and i['velocity'] == 'flow' and i['patch'] in patches and roles.get(i['patch']) == 'wall':
            add('warning', at + 'velocity', '%s: the flow velocity is zero at the wall %s: the particles are injected at rest' % (n, i['patch']))
        if i['kind'] == 'patch' and i['velocity'] == 'flow' and ctx.iterating and i['patch'] in patches and inlet_velocity(ctx, i['patch']) is None:
            add('warning', at + 'velocity', '%s: in a steady run OpenFOAM can use the local flow velocity at a velocity inlet only: the particles are injected at rest here. Specify their velocity, or use a transient run'
                                            '' % n)
        if i['kind'] == 'zone' and i['cellZone'] not in ctx.zones:
            add('error', at + 'cellZone', '%s: select a cell zone' % n)
        if i['kind'] == 'cone' and S.mag(i['direction']) == 0:
            add('error', at + 'direction', '%s: the direction has zero length' % n)
        if i['kind'] == 'cone' and float(i['outer']) < float(i['inner']):
            add('error', at + 'outer', '%s: the outer cone angle is below the inner one' % n)
        if i['kind'] == 'cone' and (i['disc'] or i['flowType'] == 'discharge') and not float(i['dOuter']) > float(i['dInner']):
            add('error', at + 'dOuter', '%s: the orifice outer diameter must exceed the inner diameter' % n)
        if i['kind'] == 'cone' and i['flowType'] == 'discharge' and i['amount'] == 'number':
            add('error', at + 'amount', '%s: a velocity from the mass flow rate requires the quantity to be specified by mass' % n)
        if i['kind'] != 'table':
            sizes = [float(i['d'])] + ([float(i['dMin']), float(i['dMax'])] if i['size'] in ('rosin', 'normal') else [])
            if i['size'] == 'table':
                try:
                    rows_ = numbers_of(i['sizeTable'], '%s, size distribution' % n, 2)
                    sizes = [r[0] for r in rows_]
                    if len(rows_) < 2 or sizes != sorted(set(sizes)) or min(r[1] for r in rows_) < 0 or sum(r[1] for r in rows_) <= 0:
                        add('error', at + 'sizeTable', '%s: the diameter distribution table needs two or more increasing diameters with probabilities' % n)
                except S.SetupError as e:
                    add('error', at + 'sizeTable', str(e))
            if sizes and min(sizes) <= 0:
                add('error', at + 'd', '%s: the diameters must be above zero' % n)
            if i['size'] in ('rosin', 'normal') and float(i['dMax']) <= float(i['dMin']):
                add('error', at + 'dMax', '%s: the maximum diameter must exceed the minimum' % n)
            if sizes and max(sizes) > 0.05:
                add('warning', at + 'd', '%s: diameters are in metres; %g m is a large particle' % (n, max(sizes)))
        try:
            if i['kind'] == 'box':
                c = box_counts(i)
                count = c[0] * c[1] * c[2]
                if count < 1:
                    add('error', at + 'spacing', '%s: no particle fits in the box: check the corners and the spacing' % n)
                elif count > MOST_POINTS:
                    add('error', at + 'spacing', '%s: %s particles exceed the limit of %s: increase the spacing' % (n, format(count, ','), format(MOST_POINTS, ',')))
                if k == 'colliding' and float(i['spacing']) * (1 - min(max(float(i['jitter']), 0), 1)) < max(sizes):
                    add('warning', at + 'spacing', '%s: the particles overlap initially and will be ejected: use a spacing above their diameter' % n)
                pts = [i['min'], i['max']]
            elif i['kind'] == 'points':
                pts = points_of(ctx, i)
                count = len(pts)
                if not pts:
                    add('error', at + 'points', '%s: at least one point is required' % n)
            elif i['kind'] == 'table':
                pts = [r[:3] for r in numbers_of(text_or_file(ctx, i, i['rows']), n, 8)]
                count = 0
                if not pts:
                    add('error', at + 'rows', '%s: the table has no rows' % n)
            else:
                pts, count = ([i['position']] if i['kind'] == 'cone' else []), 0
        except S.SetupError as e:
            add('error', at + ('points' if i['kind'] == 'points' else 'rows'), str(e))
            pts, count = [], 0
        if bounds and pts and i['kind'] != 'box':
            out = sum(1 for q in pts if any(x < float(lo) or x > float(hi) for x, lo, hi in zip(q, *bounds)))
            if out:
                add('warning', at + 'points', '%s: %s outside the mesh' % (n, 'the position is' if len(pts) == 1 else '%d of %d points are' % (out, len(pts))))
        if i['kind'] in ('patch', 'cone', 'table'):
            per_s = float(i['parcels'] if i['amount'] != 'number' or i['kind'] == 'table' else float(i['number']) / max(float(i['perParcel']), 1e-300))
            per_s *= max(len(pts), 1) if i['kind'] == 'table' else 1
            if per_s <= 0 or (i['amount'] == 'rate' and float(i['massRate']) <= 0) or (i['amount'] == 'total' and float(i['mass']) <= 0):
                add('warning', at + 'amount', '%s: the injected quantity is zero: no particles are injected' % n)
            if not ctx.iterating:
                run_ = max(float(ctx.m['run']['endTime']) - float(i['start']), 0.0)
                in_run += per_s * (min(float(i['duration']), run_) if float(i['duration']) > 0 else run_)
                if float(i['start']) >= float(ctx.m['run']['endTime']):
                    add('warning', at + 'start', '%s: the injection starts after the end of the run' % n)
                elif 0 < in_run < 1:
                    add('warning', at + 'parcels', '%s: less than one parcel is injected during the whole run' % n)
            else:
                in_run += per_s
        in_run += count
    if k == 'dense' and bounds and rows:
        # (an averaged bed needs cells that hold several particles)
        box = 1.0
        for lo, hi in zip(*bounds):
            box *= float(hi) - float(lo)
        cell = (box / max(int(ctx.quality.get('cells') or 0), 1)) ** (1 / 3)
        big = max([mean_diameter(i) for _, i in rows if i['kind'] != 'table'] or [0.0])
        if big > 0 and cell < 2 * big:
            add('warning', here + 'injectors', 'the cells (about %.2g m) are barely larger than the particles (%.2g m): dense particle flow requires cells of at least 3 particle diameters' % (cell, big))
    if in_run > 5e6:
        add('warning', here + 'injectors', 'about %s parcels in this run: expect long times and large files' % format(int(in_run), ','))
    if k == 'colliding' and rows and not ctx.iterating:
        # the time two particles touch, from Hertz's law at 1 m/s: 12 collision steps are taken in it, so the flow's step may be larger
        try:
            d = largest(ctx)
            star = float(v['youngs']) / (2 * (1 - float(v['poisson']) ** 2))
            contact = 2.87 * ((rho * math.pi / 12 * d ** 3) ** 2 / (d / 4 * star ** 2)) ** 0.2
            if contact > 0 and float(ctx.m['run']['deltaT']) > 200 * contact:
                add('warning', 'run.deltaT', 'the particle contact time is about %.1g s: each time step of %g s requires %d collision sub-steps'
                    % (contact, float(ctx.m['run']['deltaT']), int(12 * float(ctx.m['run']['deltaT']) / contact)))
        except (S.SetupError, ZeroDivisionError, OverflowError):
            pass
    if v['erosion'] and not v['erosionPatches']:
        add('warning', here + 'erosionPatches', 'wall erosion is enabled, but no wall is selected')
    if v['erosion'] and any(S.bvalues(ctx, p).get('particles') != 'rebound' for p in ctx.patches if p['name'] in v['erosionPatches']):
        add('warning', here + 'erosionPatches', 'the particle boundary condition of an eroding wall should be Reflect')


def clouds(ctx):
    return [CLOUD]


def results(ctx):
    return {'cloud:UTrans': ('Momentum transferred to the flow per time step', 'kg m/s'), 'cloud:UCoeff': ('Particle drag coefficient per time step', 'kg'),
            'cloud:alpha': ('Particle volume fraction', '-'), 'cloud:Q': ('Eroded wall volume', 'm3'),
            'cloud:numberCollisionDensity': ('Impacts per unit area', '1/m2'), 'cloud:massCollisionDensity': ('Impacting mass per unit area', 'kg/m2'),
            'cloud:numberCollisionDensityRate': ('Impact rate per unit area', '1/(m2 s)'), 'cloud:massCollisionDensityRate': ('Impacting mass flux', 'kg/(m2 s)'),
            **({liquid(ctx): ('%s vapour' % LIQUIDS[liquid(ctx)][0], 'kg/kg'), gas_name(ctx): ('Gas mass fraction', 'kg/kg')} if own_vapour(ctx) else {})}


# -------------------------------------------------------- numbers of the run --
_HISTORY = {}                               # log file -> what was read of it so far (a log only grows)
_NUM = r'([-+\d.eE]+|nan|inf)'
_LINES = {
    'time': re.compile(r'^Time = ([-+\d.eE]+)'),
    'in': re.compile(r'^    Current number of parcels\s+= ' + _NUM), 'massIn': re.compile(r'^    Current mass in system\s+= ' + _NUM),
    'injector': re.compile(r'^    ([A-Za-z]\w*):\s*$'), 'added': re.compile(r'^        number of parcels added\s+= ' + _NUM),
    'massAdded': re.compile(r'^        mass introduced\s+= ' + _NUM),
    'patch': re.compile(r'^    Parcel fate.*: patch (\S+)'), 'fate': re.compile(r'^      - (escape|stick)\s+= ' + _NUM + r', ' + _NUM),
    'T': re.compile(r'^    Temperature min/max\s+= ' + _NUM + r', ' + _NUM), 'evaporated': re.compile(r'^    Mass transfer phase change\s+= ' + _NUM)}


def history(log):
    """[{time, in, massIn, added{injector}, massAdded{}, escape{patch: (number, mass)}, stick{}, T, evaporated}] of a run, from
    what the cloud prints at every step. Only the new part of the log is read again."""
    log = Path(log)
    try:
        size = log.stat().st_size
    except OSError:
        return []
    s = _HISTORY.get(str(log))
    if not s or s['at'] > size or s['inode'] != log.stat().st_ino:
        s = _HISTORY[str(log)] = {'at': 0, 'inode': log.stat().st_ino, 'rows': [], 'row': None, 'time': None, 'name': None}
        if len(_HISTORY) > 8:
            _HISTORY.pop(next(iter(_HISTORY)))
    with open(log, 'rb') as f:
        f.seek(s['at'])
        data = f.read()
    end = data.rfind(b'\n') + 1
    s['at'] += end
    for line in data[:end].decode(errors='replace').splitlines():
        if line.startswith('Time = '):
            m = _LINES['time'].match(line)
            s['time'], s['row'] = float(m.group(1)) if m else None, None
        elif line.startswith('Cloud: ') and s['time'] is not None:
            rows = s['rows']
            while rows and rows[-1]['time'] >= s['time']:
                rows.pop()                  # a run continued from an earlier time
            s['row'] = {'time': s['time'], 'added': {}, 'massAdded': {}, 'escape': {}, 'stick': {}}
            rows.append(s['row'])
        elif s['row'] is not None and line.startswith('    '):
            row = s['row']
            for key in ('in', 'massIn', 'injector', 'added', 'massAdded', 'patch', 'fate', 'T', 'evaporated'):
                m = _LINES[key].match(line)
                if not m:
                    continue
                if key in ('injector', 'patch'):
                    s['name'] = m.group(1)
                elif key in ('added', 'massAdded'):
                    row[key][s['name']] = float(m.group(1))
                elif key == 'fate':
                    row[m.group(1)][s['name']] = (float(m.group(2)), float(m.group(3)))
                elif key == 'T':
                    row['T'] = (float(m.group(1)), float(m.group(2)))
                else:
                    row[key] = float(m.group(1))
                break
    return [r for r in s['rows'] if 'massIn' in r]


def monitors(ctx, case, thin):
    """Curves for the Monitor page: how many particles came in, are in, left and stuck, and their mass."""
    rows = history(Path(case) / 'log.foamRun')
    if not rows:
        return []
    rows = thin(rows)
    t = [r['time'] for r in rows]
    n, m = [], []
    line = lambda name, y: {'name': name, 'time': t, 'y': y}                                            # noqa: E731
    stuck = lambda r, i: sum(x[i] for x in r['stick'].values())                                         # noqa: E731
    n += [line('injected', [sum(r['added'].values()) for r in rows]), line('in domain', [r['in'] - stuck(r, 0) for r in rows])]
    m += [line('injected', [sum(r['massAdded'].values()) for r in rows]), line('in domain', [r['massIn'] - stuck(r, 1) for r in rows])]
    sticky = {p['name'] for p in ctx.patches if ctx.iterating and S.bvalues(ctx, p).get('particles') == 'stick'}    # (walls_of_particles)
    for key, word in (('escape', 'escaped at'), ('stick', 'trapped at')):
        for p in rows[-1][key]:
            word = 'trapped at' if p in sticky else word
            if any(r[key].get(p, (0, 0))[0] for r in rows):
                n.append(line('%s %s' % (word, p), [r[key].get(p, (0, 0))[0] for r in rows]))
                m.append(line('%s %s' % (word, p), [r[key].get(p, (0, 0))[1] for r in rows]))
    # (in a steady run all of them start anew at each release, and OpenFOAM counts from zero)
    since = 'per tracking pass' if ctx.iterating else 'since the start of the run'
    if any(r.get('evaporated') for r in rows):
        m.append(line('evaporated', [r.get('evaporated', 0.0) for r in rows]))
    out = [{'id': 'particles_n', 'name': 'Particles: parcel count', 'kind': 'particles', 'quantity': 'number', 'what': since, 'unit': '-', 'series': n},
           {'id': 'particles_m', 'name': 'Particles: mass', 'kind': 'particles', 'quantity': 'mass', 'what': since, 'unit': 'kg', 'series': m}]
    if any('T' in r and r['in'] for r in rows):
        out.append({'id': 'particles_T', 'name': 'Particles: temperature', 'kind': 'particles', 'quantity': 'temperature', 'what': 'minimum and maximum', 'unit': 'K',
                    'series': [line(w, [r['T'][i] if r.get('T') and r['in'] else None for r in rows]) for i, w in enumerate(('minimum', 'maximum'))]})
    return out
