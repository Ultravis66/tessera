# SPDX-License-Identifier: GPL-3.0-or-later
"""Several phases that go through each other: bubbles in a liquid, drops, a bed of particles in a gas or a liquid
(OpenFOAM's multiphaseEuler: every phase has its own velocity, and its share of each cell).

Follows multiphaseEuler/bubbleColumn, fluidisedBed, bubbleColumnIATE, wallBoilingIATE and the test cases of the
population balance in OpenFOAM 13 and 14. The two versions differ in how a diameter model, a population balance and the
coefficients of the particle stresses are written: all of that is in this file.

What is kept (model['px']['euler']): phases {row: values}, pairs {row_row: forces between the two}, regions {row: a
part of the vessel that starts filled}, and single values. A phase is named by its row (r1) in the setup and by its name
(air) in the files, so it can be renamed freely.
"""
import math
import re

import setup as S
from physics import _vessel as VESSEL

FLOW = ('euler', 'Eulerian multiphase (Euler-Euler): bubbles, drops, particles',
        'interpenetrating phases, each with its own velocity and volume fraction: bubble columns, fluidised beds, settling suspensions, boiling in pipes.'
        '')
LIKE = 'compressible'                       # each phase has a temperature and thermophysical properties
ABSOLUTE = True
TIMES = ('transient',)
ROLES = {
    'phaseInlet': {'label': 'Multiphase inlet', 'colour': '#2f7ed8'},
    'sparger': {'label': 'Sparger or gas distributor', 'colour': '#17a2b8'},
    'phaseOutlet': {'label': 'Outlet / open top', 'colour': '#e07b39'},
    'degassing': {'label': 'Degassing outlet (gas only)', 'colour': '#d8a02f'},
}
# the boundary types of one fluid and what they become when the flow is chosen (and back)
ROLE_IN = {'velocityInlet': 'phaseInlet', 'massFlowInlet': 'phaseInlet', 'totalPressureInlet': 'phaseInlet',
           'pressureOutlet': 'phaseOutlet', 'atmosphere': 'phaseOutlet', 'farField': 'phaseOutlet'}
ROLE_OUT = {'phaseInlet': 'velocityInlet', 'sparger': 'velocityInlet', 'phaseOutlet': 'pressureOutlet', 'degassing': 'pressureOutlet'}

KIND_NAME = {'gas': 'Gas', 'liquid': 'Liquid', 'solid': 'Solid particles'}
MATERIALS = {
    'gas': {
        'air': dict(label='Air', law='perfectGas', rho=1.2, W=28.96, Cp=1007.0, mu=1.84e-5, Pr=0.7),
        'steam': dict(label='Steam', law='perfectGas', rho=0.6, W=18.02, Cp=2080.0, mu=1.23e-5, Pr=1.0),
        'r12': dict(label='Refrigerant R12 vapour, 26 bar (tables)', law='r12', rho=170.0, W=120.914, Cp=1000.0, mu=1.4e-5, Pr=1.0),
        'co2': dict(label='Carbon dioxide', law='perfectGas', rho=1.84, W=44.01, Cp=846.0, mu=1.47e-5, Pr=0.77),
    },
    'liquid': {
        'water': dict(label='Water (20 C)', law='constant', rho=998.2, W=18.02, Cp=4182.0, mu=1.002e-3, Pr=7.0),
        'oil': dict(label='Light oil', law='constant', rho=850.0, W=200.0, Cp=2000.0, mu=2.0e-2, Pr=300.0),
        'r12': dict(label='Refrigerant R12, 26 bar (tables)', law='r12', rho=1020.0, W=120.914, Cp=1400.0, mu=9e-5, Pr=3.0),
        'glycerol': dict(label='Glycerol (20 C)', law='constant', rho=1261.0, W=92.09, Cp=2430.0, mu=1.41, Pr=12000.0),
    },
    'solid': {
        'glass': dict(label='Glass beads', law='constant', rho=2500.0, W=60.0, Cp=840.0, mu=0.0, Pr=1.0, kappa=1.0),
        'sand': dict(label='Sand', law='constant', rho=2650.0, W=60.0, Cp=830.0, mu=0.0, Pr=1.0, kappa=2.0),
        'catalyst': dict(label='Cracking catalyst (FCC)', law='constant', rho=1500.0, W=100.0, Cp=1000.0, mu=0.0, Pr=1.0, kappa=0.5),
        'plastic': dict(label='Polyethylene', law='constant', rho=920.0, W=100.0, Cp=2300.0, mu=0.0, Pr=1.0, kappa=0.4),
    },
}
MATERIAL_KEYS = ('law', 'rho', 'W', 'Cp', 'mu', 'Pr', 'kappa')

# turbulence of a phase: label, the fields it reads, for which kinds
RAS = {
    'laminar': ('None (laminar)', (), ('gas', 'liquid', 'solid')),
    'mixtureKEpsilon': ('Mixture k-epsilon', ('k', 'epsilon'), ('gas', 'liquid')),
    'kEpsilon': ('k-epsilon', ('k', 'epsilon'), ('gas', 'liquid')),
    'kOmegaSST': ('k-omega SST', ('k', 'omega'), ('gas', 'liquid')),
    'LaheyKEpsilon': ('k-epsilon with bubble-induced turbulence (Lahey)', ('k', 'epsilon'), ('liquid',)),
    'kOmegaSSTSato': ('k-omega SST with bubble-induced turbulence (Sato)', ('k', 'omega'), ('liquid',)),
    'continuousGasKEpsilon': ('k-epsilon coupled to the liquid phase', ('k', 'epsilon'), ('gas',)),
    'kineticTheory': ('Granular flow (kinetic theory)', ('Theta',), ('solid',)),
    'phasePressure': ('Solids (packing) pressure only', (), ('solid',)),
}

DRAG = {
    'none': 'None', 'SchillerNaumann': 'Schiller-Naumann (spheres)', 'IshiiZuber': 'Ishii-Zuber (deformable bubbles and drops)',
    'TomiyamaCorrelated': 'Tomiyama (bubbles)', 'TomiyamaKataokaZunSakaguchi': 'Tomiyama (clean or contaminated water)',
    'Lain': 'Lain (small bubbles)', 'WenYu': 'Wen-Yu (dilute particles)', 'Ergun': 'Ergun (packed bed)',
    'GidaspowErgunWenYu': 'Gidaspow (Ergun / Wen-Yu)', 'GidaspowSchillerNaumann': 'Gidaspow-Schiller-Naumann',
    'SyamlalOBrien': 'Syamlal-O\'Brien', 'Gibilaro': 'Gibilaro', 'Beetstra': 'Beetstra', 'Tenneti': 'Tenneti',
}
# (no choice without drag: OpenFOAM stops when a phase has none)
FLUID_DRAG = ('SchillerNaumann', 'IshiiZuber', 'TomiyamaCorrelated', 'TomiyamaKataokaZunSakaguchi', 'Lain')
# (Beetstra is left out: it raises the slip speed to a negative power, and a start at rest stops at once)
SOLID_DRAG = ('GidaspowErgunWenYu', 'Ergun', 'WenYu', 'GidaspowSchillerNaumann', 'SyamlalOBrien', 'Gibilaro',
              'Tenneti', 'SchillerNaumann')
LIFT = {'none': 'None', 'constantCoefficient': 'Constant coefficient', 'Tomiyama': 'Tomiyama (changes sign for large bubbles)',
        'LegendreMagnaudet': 'Legendre-Magnaudet', 'SaffmanMei': 'Saffman-Mei', 'Moraga': 'Moraga (particles)'}
SOLID_LIFT = ('none', 'constantCoefficient', 'LegendreMagnaudet', 'SaffmanMei', 'Moraga')       # (Tomiyama's needs a surface tension)
WALL_FORCE = {'none': 'None', 'Antal': 'Antal', 'Tomiyama': 'Tomiyama', 'Frank': 'Frank'}
DISPERSION = {'none': 'None', 'Burns': 'Burns', 'Gosman': 'Gosman', 'LopezDeBertodano': 'Lopez de Bertodano',
              'constantCoefficient': 'Constant coefficient'}
HEAT = {'RanzMarshall': 'Ranz-Marshall (spheres)', 'Gunn': 'Gunn (beds of particles)', 'spherical': 'Conduction in a sphere',
        'constantNu': 'Constant Nusselt number'}      # (no choice without: OpenFOAM stops where a phase has no share and no exchange)

GAS_CONSTANT = 8314.47


# ------------------------------------------------------------------ values --
def new_phase(kind, name, material=None, **more):
    material = material or {'gas': 'air', 'liquid': 'water', 'solid': 'glass'}[kind]
    p = {'name': name, 'kind': kind, 'material': material, 'size': 'constant',
         'd': {'gas': 3e-3, 'liquid': 1e-4, 'solid': 5e-4}[kind], 'p0': 1e5, 'dMin': 1e-4, 'dMax': 1e-2,
         'residualAlpha': 1e-6, 'alphaMax': 0.62 if kind == 'solid' else 1.0, 'still': False, 'kappa': 1.0,
         'alpha': 0.0, 'alphaAbove': 0.0, 'T': 300.0, 'k': 0.0,
         'turbulence': 'kineticTheory' if kind == 'solid' else 'laminar',
         # the size groups of a population balance
         'groups': 15, 'spread': 0.0, 'coalescence': 'PrinceBlanch', 'coalescenceRate': 1e-10, 'breakup': 'LehrMilliesMewes',
         'wakeC': 0.002, 'randomC': 0.04, 'breakupC': 0.085,
         # particle stresses
         'viscosity': 'Gidaspow', 'conductivity': 'Gidaspow', 'pressure': 'Lun', 'radial': 'SinclairJackson',
         'friction': 'JohnsonJacksonSchaeffer', 'e': 0.9, 'equilibrium': False, 'alphaFriction': 0.5, 'angle': 28.5,
         'Fr': 0.05, 'frictionEta': 2.0, 'frictionP': 5.0, 'L': 5e-4,
         'preAlphaExp': 500.0, 'expMax': 1000.0, 'g0': 1000.0}
    p.update({k: v for k, v in MATERIALS[kind][material].items() if k != 'label'})
    p.update(more)
    return p


def defaults(model):
    return {
        'phases': {'r1': new_phase('gas', 'air', size='isothermal', alphaAbove=1.0),
                   'r2': new_phase('liquid', 'water', alpha=1.0)},
        'pairs': {}, 'regions': {},
        'gravity': [0.0, 0.0, -9.81], 'carrier': 'auto', 'heat': False,
        'blendLow': 0.3, 'blendHigh': 0.7,
        'fill': 'level', 'level': 0.0,
        'accuracy': 'accurate', 'outer': 3, 'correctors': 1, 'nonOrth': -1, 'subCycles': 2, 'faceMomentum': False, 'maxDeltaT': 0.01,
        'intensity': 0.05, 'lengthScale': 0.01, 'average': False, 'averageFrom': 0.0,
        # boiling and condensation (the Antoine values are those of water)
        'change': 'none', 'saturation': 'constant', 'Tsat': 373.15, 'antoineA': 23.1963, 'antoineB': -3816.44, 'antoineC': -46.13, 'latent': 2.257e6,
        'partition': 'Lavieville', 'alphaCrit': 0.2, 'alphaLiquid0': 0.05, 'alphaLiquid1': 0.1, 'sites': 'LemmertChawla', 'sitesC': 1.0,
        'NRef': 9.922e5, 'deltaTRef': 10.0, 'departure': 'TolubinskiKostanchuk', 'dDeparture': 6e-4, 'contactAngle': 45.0,
        'frequency': 'KocamustafaogullariIshii',
    }


def values(ctx):
    return ctx.px('euler')


class Phase(dict):
    """The values of a phase; .id is its row, .name the name in the files."""

    @property
    def name(self):
        return self['name']

    @property
    def rans(self):
        return self['turbulence'] not in ('laminar', 'kineticTheory', 'phasePressure')

    @property
    def granular(self):
        return self['kind'] == 'solid' and self['turbulence'] == 'kineticTheory' and not self['still']


def phases(ctx):
    out = []
    for row, v in S.px.rows(ctx, 'euler', 'phases'):
        base = new_phase(v.get('kind', 'gas') if v.get('kind') in KIND_NAME else 'gas', 'phase')
        p = Phase(base, **v)
        p.id = row
        if RAS.get(p['turbulence'], (0, 0, ()))[2].count(p['kind']) == 0:
            p['turbulence'] = 'laminar'
        if p['still']:
            p['turbulence'] = 'laminar'
        out.append(p)
    return out


def carrier(ctx, ps=None):
    """The phase that is continuous everywhere, or None: each fluid is it where there is much of it."""
    ps = ps or phases(ctx)
    fluids = [p for p in ps if p['kind'] != 'solid']
    if len(fluids) == 1:
        return fluids[0]
    want = values(ctx)['carrier']
    for p in fluids:
        if p.id == want:
            return p
    return None


def reference(ctx, ps=None):
    """The phase whose share is what the others leave (OpenFOAM's referencePhase): the carrier of a bed of particles, as
    in its tutorials. Its share is not solved for, and there is no file of it."""
    ps = ps or phases(ctx)
    c = carrier(ctx, ps)
    return c if c is not None and any(p['kind'] == 'solid' for p in ps) else None


def dispersed_only(ctx, p, ps=None):
    c = carrier(ctx, ps)
    return p['kind'] == 'solid' or (c is not None and c.id != p.id)


def needs_size(ctx, p, ps=None):
    """A phase that is never dispersed has no size."""
    c = carrier(ctx, ps)
    return c is None or c.id != p.id


class Pair(dict):
    """Two phases that act on each other. a is the one that is dispersed (the gas of a gas and a liquid); both: the other
    can be dispersed in it as well, where there is little of that one."""


def pair_defaults(a, b):
    solid, gas = a['kind'] == 'solid', a['kind'] == 'gas'
    return {'drag': 'GidaspowErgunWenYu' if solid else 'IshiiZuber' if gas or b['kind'] == 'liquid' else 'SchillerNaumann',
            'swarm': 0.0, 'segregated': True, 'segM': 0.5, 'segN': 8.0,
            'virtualMass': b['kind'] == 'liquid', 'Cvm': 0.5,
            'lift': 'none', 'Cl': 0.5, 'liftDamping': 0.0,
            'wallForce': 'none', 'wallD': 0.1, 'Cw1': -0.01, 'Cw2': 0.05,
            'dispersion': 'none', 'Ctd': 1.0,
            'sigma': 0.07 if {a['kind'], b['kind']} == {'gas', 'liquid'} else 0.03,
            'heat': 'RanzMarshall', 'Nu': 2.0}


def pairs(ctx, ps=None):
    ps = ps or phases(ctx)
    kept = values(ctx).get('pairs') or {}
    c = carrier(ctx, ps)
    order = {'solid': 0, 'gas': 1, 'liquid': 2}
    out = []
    for i, p in enumerate(ps):
        for q in ps[i + 1:]:
            a, b = (q, p) if order[q['kind']] < order[p['kind']] else (p, q)
            if a['kind'] == b['kind'] == 'solid':
                continue                                # (no law between two kinds of particles is written)
            if c is not None and c.id not in (a.id, b.id):
                continue                                # (they meet only in the carrier)
            if c is not None and c.id == a.id:
                a, b = b, a
            key = '_'.join(sorted((a.id, b.id)))
            v = Pair(pair_defaults(a, b), **(kept.get(key) or {}))
            v.id, v.a, v.b = key, a, b
            v.both = c is None and a['kind'] != 'solid'
            v.fluid = a['kind'] != 'solid'
            allowed = FLUID_DRAG if v.fluid else SOLID_DRAG
            if v['drag'] not in allowed:
                v['drag'] = allowed[1]
            out.append(v)
    return out


def population(p):
    return p['size'] == 'population'


def group_sizes(p):
    """The diameters of the size groups, from the smallest to the largest, each a fixed factor above the last."""
    n, lo, hi = max(2, int(p['groups'])), float(p['dMin']), float(p['dMax'])
    if not 0 < lo < hi:
        lo, hi = 1e-4, 1e-2
    return [lo * (hi / lo) ** (i / (n - 1.0)) for i in range(n)]


def group_shares(p):
    """The share of the phase that starts, and comes in, in each group: by volume, round the diameter given. Without a
    spread everything is in the two groups next to it, so that the number of bubbles is right."""
    d, sizes = float(p['d']), group_sizes(p)
    spread = float(p['spread'])
    if spread > 0:
        w = [math.exp(-0.5 * (math.log(x / d) / spread) ** 2) for x in sizes]
        total = sum(w)
        return [x / total for x in w] if total > 0 else [1.0 / len(sizes)] * len(sizes)
    out = [0.0] * len(sizes)
    if d <= sizes[0]:
        out[0] = 1.0
    elif d >= sizes[-1]:
        out[-1] = 1.0
    else:
        i = max(k for k, x in enumerate(sizes) if x <= d)
        if abs(d / sizes[i] - 1) < 1e-6:
            out[i] = 1.0
        else:
            # (the number per volume of phase, 1/d3, is kept)
            u, a, b = d ** -3, sizes[i] ** -3, sizes[i + 1] ** -3
            out[i] = (u - b) / (a - b)
            out[i + 1] = 1 - out[i]
    return out


# ----------------------------------------------------------------- context --
def context(ctx):
    ps = phases(ctx)
    ctx.phases = ps
    ctx.solver = 'multiphaseEuler'
    ctx.driven = True
    ctx.ph = dict(ctx.ph, gravity=values(ctx)['gravity'])     # (levels and the reference point ask it which way is up)
    # (the turbulence is chosen for each phase: the case has no model of its own)
    ctx.turb, ctx.tfields, ctx.turbulent, ctx.transition, ctx.model_name = S.TURBULENCE['laminar'], (), False, False, 'laminar'
    ctx.pressure_roles = ('phaseOutlet', 'degassing')
    ctx.open_roles = ()                     # (the flow of each phase through a patch is recorded here: charts)
    ref = reference(ctx, ps)
    fields = ['p', 'p_rgh']
    dims = {'p': '[1 -1 -2 0 0 0 0]', 'p_rgh': '[1 -1 -2 0 0 0 0]', 'km': '[0 2 -2 0 0 0 0]', 'epsilonm': '[0 2 -3 0 0 0 0]'}
    kinds = {'alpha': '[0 0 0 0 0 0 0]', 'U': '[0 1 -1 0 0 0 0]', 'T': '[0 0 0 1 0 0 0]', 'k': '[0 2 -2 0 0 0 0]',
             'epsilon': '[0 2 -3 0 0 0 0]', 'omega': '[0 0 -1 0 0 0 0]', 'nut': '[0 2 -1 0 0 0 0]', 'alphat': '[1 -1 -1 0 0 0 0]',
             'Theta': '[0 2 -2 0 0 0 0]', 'kappai': '[0 -1 0 0 0 0 0]', 'fDefault': '[0 0 0 0 0 0 0]'}
    mixture = False
    for p in ps:
        names = ([] if ref is not None and ref.id == p.id else ['alpha']) + ([] if p['still'] else ['U']) + ['T']
        names += list(RAS[p['turbulence']][1])
        if p['turbulence'] != 'laminar':
            names += ['nut', 'alphat']
        mixture = mixture or p['turbulence'] == 'mixtureKEpsilon'
        if p['size'] == 'IATE' and needs_size(ctx, p, ps):
            names.append('kappai')
        for n in names:
            fields.append(n + '.' + p.name)
            dims[n + '.' + p.name] = kinds[n]
        if population(p) and needs_size(ctx, p, ps):
            fields.append('fDefault.' + p.name)
            dims['fDefault.' + p.name] = kinds['fDefault']
            for i, x in enumerate(group_shares(p)):
                if x > 0:
                    fields.append('f%d.%s' % (i, p.name))
                    dims['f%d.%s' % (i, p.name)] = kinds['fDefault']
    if mixture:
        fields += ['km', 'epsilonm']
    ctx.fields = fields
    ctx.dims.update(dims)
    # one density and viscosity where the rest of the setup asks for one: those of the carrier, else of the heaviest fluid
    c = carrier(ctx, ps) or max([p for p in ps if p['kind'] != 'solid'] or ps or [new_phase('liquid', 'x')], key=lambda p: float(p['rho']))
    ctx.rho, ctx.mu = float(c['rho']), max(float(c['mu']), 1e-12)
    ctx.nu = ctx.mu / ctx.rho if ctx.rho > 0 else 1e-5
    ctx.reference_speed = lambda fallback=1.0, **kw: fastest(ctx) or fallback


def fastest(ctx):
    """The fastest inflow of any phase [m/s]."""
    given = float(ctx.m['initial'].get('referenceSpeed') or 0)
    best = max(given, S.mag(ctx.m['initial']['U']))
    for q in ctx.patches:
        role = ctx.role(q)
        if role not in ('phaseInlet', 'sparger'):
            continue
        b = S.bvalues(ctx, q)
        for p in ctx.phases:
            u = inlet_speed(ctx, q, b, p)
            best = max(best, u or 0.0)
    return best


def inlet_speed(ctx, q, b, p):
    """The speed of a phase at an inlet, where the values say it (a flow rate needs the area: None then)."""
    share, how, x = inlet_phase(ctx, b, p)
    if x == 0 or share <= 0:
        return 0.0
    if how == 'real':
        return abs(x)
    if how == 'superficial':
        return abs(x) / share
    return None


def inlet_phase(ctx, b, p):
    """(share, how, amount) of a phase at an inlet or a sparger; how: real | superficial | volume | mass."""
    if b['role'] == 'sparger':
        gas = b.get('gas')
        if gas not in [q.id for q in ctx.phases if q['kind'] != 'solid']:
            gas = next((q.id for q in ctx.phases if q['kind'] == 'gas'), None) or next((q.id for q in ctx.phases if q['kind'] != 'solid'), None)
        return (1.0, b.get('by', 'superficial'), float(b.get(b.get('by', 'superficial'), 0.0) or 0.0)) if p.id == gas else (0.0, 'real', 0.0)
    how = b.get('by', 'real')
    return float(b.get('share_' + p.id, 0.0) or 0.0), how, float(b.get('amount_' + p.id, 0.0) or 0.0)


# ------------------------------------------------------------------ switch --
def switch(case, model, on):
    ini, run = model['initial'], model['run']
    turn = ROLE_IN if on else ROLE_OUT
    for b in model['boundaries'].values():
        if b.get('role') in turn:
            b['role'] = turn[b['role']]
    if on:
        ini['potentialFlow'] = False
        ini['U'] = [0.0, 0.0, 0.0]
        run.update(adjustTimeStep=True)
        run['maxCo'] = min(float(run.get('maxCo') or 0.5), 0.5)
        run['deltaT'] = min(float(run.get('deltaT') or 1e-3), 1e-3)
        model['physics'].update(rotation=False, bodyMotion=False)
        model['monitors']['forcePatches'] = []


def clean_name(text, taken=()):
    """A name OpenFOAM can use in a field name (alpha.<name>)."""
    n = re.sub(r'[^A-Za-z0-9]', '', str(text)) or 'phase'
    n = n if n[0].isalpha() else 'p' + n
    out, k = n, 2
    while out in taken:
        out, k = n + str(k), k + 1
    return out


def balance(have, row, key):
    """After one phase's share was given: the phase with the most of the rest takes what is left over, so that the shares
    make one."""
    others = [r for r in have if r != row]
    if not others:
        return
    take = max(others, key=lambda r: float(have[r].get(key, 0) or 0))
    left = 1.0 - sum(float(have[r].get(key, 0) or 0) for r in have if r != take)
    have[take][key] = round(max(0.0, left), 12)


def changed(case, model, path, value):
    m = re.match(r'^px\.euler\.phases\.(r\d+)\.(\w+)$', path)
    if not m:
        return
    row, key = m.groups()
    kept = model.setdefault('px', {}).setdefault('euler', {})
    have = {r: dict(v) for r, v in S.px.rows(S.Ctx(case, model), 'euler', 'phases')}
    p = have[row]
    if key == 'name':
        p['name'] = clean_name(value, [v['name'] for r, v in have.items() if r != row])
    elif key == 'kind':
        have[row] = p = new_phase(value, p['name'], alpha=p.get('alpha', 0.0), alphaAbove=p.get('alphaAbove', 0.0), T=p.get('T', 300.0))
    elif key == 'material' and value in MATERIALS[p['kind']]:
        p.update({k: v for k, v in MATERIALS[p['kind']][value].items() if k != 'label'})
    elif key in MATERIAL_KEYS:
        p['material'] = 'custom'
    elif key in ('alpha', 'alphaAbove'):
        balance(have, row, key)
    elif key == 'turbulence' and value == 'mixtureKEpsilon':
        # (one model for the mixture: every fluid has to say so)
        for v in have.values():
            if v['kind'] != 'solid':
                v['turbulence'] = value
    elif key == 'turbulence' and p['kind'] != 'solid':
        for v in have.values():
            if v is not p and v.get('turbulence') == 'mixtureKEpsilon':
                v['turbulence'] = 'laminar'
        if value == 'LaheyKEpsilon':
            # it asks the gas for its own k and epsilon (0 by 0 with none)
            for v in have.values():
                if v['kind'] == 'gas' and v.get('turbulence') == 'laminar':
                    v['turbulence'] = 'continuousGasKEpsilon'
    kept['phases'] = have


def new_row(ctx, key, kind):
    if key == 'phases':
        taken = [p.name for p in ctx.phases]
        kind = kind if kind in KIND_NAME else 'gas'
        name = {'gas': 'gas', 'liquid': 'liquid', 'solid': 'particles'}[kind]
        return new_phase(kind, clean_name(name, taken))
    kind = kind if kind in ('box', 'sphere', 'cylinder') else 'box'
    first = next((p.id for p in ctx.phases if p['kind'] == 'solid'), None) or ctx.phases[0].id
    return {'shape': kind, 'phase': first, 'share': 0.55 if any(p['kind'] == 'solid' for p in ctx.phases) else 1.0,
            'min': [0.0, 0.0, 0.0], 'max': [0.0, 0.0, 0.0], 'centre': [0.0, 0.0, 0.0], 'radius': 0.0,
            'point1': [0.0, 0.0, 0.0], 'point2': [0.0, 0.0, 0.0]}


def rows_changed(ctx, key, rows):
    """A phase came or went. The k-epsilon of the mixture is for two fluids and nothing else (OpenFOAM stops with a third
    phase): then each fluid gets its own."""
    ps = [p for p in rows.values() if p]
    if key == 'phases' and len(ps) != 2:
        for p in ps:
            if p.get('turbulence') == 'mixtureKEpsilon':
                p['turbulence'] = 'kEpsilon' if p.get('kind') == 'liquid' else 'laminar'


# ----------------------------------------------------------------- presets --
PRESETS = {
    'bubbles': ('Bubble column', 'air bubbles of 3 mm rising through water, with turbulence'),
    'bed': ('Fluidised bed', 'glass beads of 0.3 mm in an upward stream of air'),
    'settling': ('Settling suspension', 'fine particles sinking in water'),
    'boiling': ('Boiling pipe', 'flow boiling at a heated wall'),
}


def preset(model, name):
    """A start for one of the usual cases: the phases and the forces between them. The boundaries and the size of the
    vessel stay as they are."""
    old = (model.get('px') or {}).get('euler') or {}
    v = {k: old[k] for k in ('gravity', 'level') if k in old}
    ini, run = model['initial'], model['run']
    if name == 'bubbles':
        # multiphaseEuler/bubbleColumn
        v['phases'] = {'r1': new_phase('gas', 'air', size='isothermal', d=3e-3, alphaAbove=1.0, turbulence='mixtureKEpsilon', k=3.75e-5),
                       'r2': new_phase('liquid', 'water', d=1e-4, alpha=1.0, turbulence='mixtureKEpsilon', k=3.75e-5)}
        v['pairs'] = {'r1_r2': {'drag': 'SchillerNaumann', 'virtualMass': True, 'Cvm': 0.5, 'segregated': True}}
        v.update(fill='level', heat=True, carrier='auto', subCycles=2, maxDeltaT=0.01)
        run.update(maxCo=0.5, deltaT=1e-3, endTime=20.0, writeInterval=1.0)
    elif name == 'bed':
        # multiphaseEuler/fluidisedBed
        v['phases'] = {'r1': new_phase('solid', 'particles', 'glass', d=3e-4, alpha=0.55, e=0.8, friction='JohnsonJackson'),
                       'r2': new_phase('gas', 'air', alpha=0.45, alphaAbove=1.0, turbulence='kEpsilon')}
        v['pairs'] = {'r1_r2': {'drag': 'GidaspowErgunWenYu', 'virtualMass': False}}
        # Momentum on the faces, unlike the tutorial: with the momentum in the cells the pressure under a small bed (5 cm wide,
        # 15 cm high, 0.25 m/s) began at 1.8 times its weight and settled at three quarters of it; on the faces it is
        # 94 % of the weight from 0.25 s on, and 96 % with the friction of Johnson and Jackson without Schaeffer's viscosity
        # (cells of 5 mm; the ends of the bed are half a cell vague)
        v.update(fill='level', heat=False, carrier='auto', subCycles=3, correctors=2, maxDeltaT=0.01, faceMomentum=True)
        run.update(maxCo=0.5, deltaT=2e-4, endTime=5.0, writeInterval=0.1)
    elif name == 'settling':
        v['phases'] = {'r1': new_phase('solid', 'solids', 'glass', d=1e-4, alpha=0.1, alphaAbove=0.1, turbulence='phasePressure'),
                       'r2': new_phase('liquid', 'water', alpha=0.9, alphaAbove=0.9)}
        v['pairs'] = {'r1_r2': {'drag': 'GidaspowErgunWenYu', 'virtualMass': True}}
        v.update(fill='uniform', heat=False, carrier='auto', subCycles=2, correctors=2, maxDeltaT=0.01)
        run.update(maxCo=0.5, deltaT=1e-3, endTime=20.0, writeInterval=1.0)
    elif name == 'boiling':
        boiling_preset(model, v)
    else:
        raise S.SetupError('no such start: %s' % name)
    model.setdefault('px', {})['euler'] = v
    ini['U'] = [0.0, 0.0, 0.0]
    return PRESETS[name][0]


def action(case, model, action, body, bashrc):
    kind, _, name = action.partition('_')
    if kind == 'preset' and name in PRESETS:
        old = {b: dict(v) for b, v in model['boundaries'].items()}
        label = preset(model, name)
        for b, v in old.items():
            # (what an inlet said was about the phases before)
            model['boundaries'][b] = {k: x for k, x in v.items() if not k.startswith(('share_', 'amount_'))}
        return model, '%s: the phases, interphase forces and time step are set. Now specify the initial level or volume fractions (Initial conditions) and the inlets.' \
                      '' % label
    raise S.SetupError('no action %s here' % action)


# -------------------------------------------------------------- boundaries --
def roles(ctx):
    return ['wall', 'phaseInlet', 'sparger', 'phaseOutlet', 'degassing', 'symmetry']


AMOUNT = {'real': ('velocity', 'm/s'), 'superficial': ('superficial velocity', 'm/s'), 'volume': ('volume flow rate', 'm3/s'), 'mass': ('mass flow rate', 'kg/s')}
AMOUNT_HELP = 'Superficial velocity: volume flow rate of the phase divided by the full boundary area. Phase velocity: actual velocity of the phase (superficial velocity divided by its volume fraction).' \


def boundary_fields(ctx, role, fields):
    F, ps = S.F, ctx.phases
    heat, v = bool(values(ctx)['heat']), values(ctx)
    solids = [p for p in ps if p['kind'] == 'solid']
    fluids = [p for p in ps if p['kind'] != 'solid']
    turbulence = [F('intensity', 'Turbulence intensity', 'number', 0.05, '-', 'Velocity fluctuation over mean speed: 0.05 in a pipe.', min=0),
                  F('lengthScale', 'Turbulence length scale', 'number', 0.01, 'm', 'Size of the energy-containing eddies; about 7 percent of the hydraulic diameter.', min=0),
                  ] if any(p.rans for p in ps) else []
    plate = [F('plate', 'Distributor plate (retains particles)', 'bool', True,
               help='A gas distributor, grid or porous plate: the fluid passes through and the particles rest on it. Off: particles at the inlet are carried away by the particle-free inflow.'
                    '')] if solids else []
    if role == 'wall':
        out = [f for f in fields if heat or f['key'] not in ('thermal', 'T')]
        for f in out:
            if f['key'] == 'thermal':
                f['options'] = [['adiabatic', 'Adiabatic'], ['temperature', 'Fixed temperature'], ['flux', 'Specified heat flux']]
        if heat:
            out += [F('q', 'Heat flux into the vessel', 'number', 0.0, 'W/m2', when=lambda b: b.get('thermal') == 'flux'),
                    F('qFrom', 'Heating start time', 'number', 0.0, 's', 'Allows the flow to develop before the wall is heated.', when=lambda b: b.get('thermal') == 'flux', min=0)]
        c = carrier(ctx, ps)
        if c is not None and c['kind'] == 'liquid' and any(p['kind'] == 'gas' for p in ps):
            out.append(F('gasAtWall', 'Gas wall condition', 'choice', 'slip', options=[['slip', 'Free slip (the liquid wets the wall)'], ['noSlip', 'No slip']],
                         when=lambda b: b['motion'] != 'slip'))
        if [p for p in solids if not p['still']]:
            out += [
                F('particles', 'Particle wall condition', 'choice', 'partial',
                  options=[['partial', 'Partial slip (Johnson-Jackson)'], ['slip', 'Free slip'], ['noSlip', 'No slip']],
                  help='Wall friction of the particles is set by the specularity coefficient: 0 is free slip, 1 is a very rough wall.'),
                F('specularity', 'Specularity coefficient', 'number', 0.01, '-', '0.0001 to 0.01 for smooth walls, 0.05 to 0.5 for rough walls.',
                  when=lambda b: b.get('particles', 'partial') == 'partial', min=0),
                F('restitution', 'Wall restitution coefficient', 'number', 0.8, '-', 'Ratio of particle speed after and before the wall collision.',
                  when=lambda b: b.get('particles', 'partial') == 'partial', min=0)]
        return out
    if role == 'phaseInlet':
        c = carrier(ctx, ps) or (fluids[-1] if fluids else ps[0])
        out = [F('by', 'Specified quantity', 'choice', 'real',
                 options=[[k, 'Volume fraction and ' + ('phase ' if k == 'real' else '') + n] for k, (n, _) in AMOUNT.items()], help=AMOUNT_HELP)]
        for p in ps:
            out.append(F('share_' + p.id, '%s: volume fraction' % p.name, 'number', 1.0 if p.id == c.id else 0.0, '-',
                         'Inlet volume fraction of %s. The volume fractions of all phases must sum to 1.' % p.name, min=0))
            for how, (n, unit) in AMOUNT.items():
                f = F('amount_' + p.id, '%s: %s' % (p.name, n), 'number', 0.0, unit, AMOUNT_HELP,
                      when=lambda b, how=how, key='share_' + p.id: b.get('by', 'real') == how and float(b.get(key) or 0) > 0)
                out.append(f)
            if heat:
                out.append(F('T_' + p.id, '%s: temperature' % p.name, 'number', float(p['T']), 'K', min=0,
                             when=lambda b, key='share_' + p.id: float(b.get(key) or 0) > 0))
        out += [F('direction', 'Flow direction', 'choice', 'normal', options=[['normal', 'Normal to boundary'], ['vector', 'Specified direction']],
                  when=lambda b: b.get('by', 'real') in ('real', 'superficial')),
                F('vector', 'Direction vector (need not be normalised)', 'vector', [0.0, 0.0, 1.0], when=lambda b: b.get('by', 'real') in ('real', 'superficial') and b.get('direction') == 'vector')]
        for f in plate:
            f['when'] = lambda b: all(float(b.get('share_' + p.id) or 0) == 0 for p in solids)
        return out + plate + turbulence
    if role == 'sparger':
        gases = [p for p in fluids if p['kind'] == 'gas'] or fluids or ps
        out = [F('gas', 'Injected phase', 'choice', gases[0].id, options=[[p.id, p.name] for p in fluids or ps]),
               F('by', 'Specified quantity', 'choice', 'superficial', options=[['superficial', 'Superficial velocity'], ['volume', 'Volume flow rate'], ['mass', 'Mass flow rate']],
                 help=AMOUNT_HELP)]
        for how in ('superficial', 'volume', 'mass'):
            n, unit = AMOUNT[how]
            out.append(F(how, n[0].upper() + n[1:], 'number', 0.0, unit, AMOUNT_HELP, when=lambda b, how=how: b.get('by', 'superficial') == how, min=0))
        if heat:
            out.append(F('T', 'Temperature', 'number', float(gases[0]['T']), 'K', min=0))
        return out + plate + turbulence
    if role in ('phaseOutlet', 'degassing'):
        out = [F('p', 'Pressure', 'number', float(ctx.m['initial']['p']), 'Pa abs', 'Ambient pressure. Atmospheric: 101325.')]
        if role == 'phaseOutlet':
            back = next((p for p in fluids if p['kind'] == 'gas'), None) or carrier(ctx, ps) or ps[0]
            out.append(F('back', 'Backflow composition', 'choice', back.id, options=[[p.id, p.name] for p in fluids or ps],
                         help='Phase that enters if the flow reverses at this boundary: the gas above an open tank, or the liquid of the downstream pipe.'))
            if solids:
                c = carrier(ctx, ps)
                out.append(F('particlesLeave', 'Particles can leave', 'bool', bool(c is not None and c['kind'] == 'liquid'),
                             help='Off: particles are retained in the vessel (a filter, or recirculation by a cyclone) and only the fluid leaves.'))
        if heat:
            back = next((p for p in fluids if p['kind'] == 'gas'), None) or ps[0]
            out.append(F('T', 'Backflow temperature', 'number', float(back['T']), 'K', min=0))
        return out
    return []


def turbulence_level(speed, intensity, length):
    k = max(1.5 * (float(intensity) * max(speed, 1e-3)) ** 2, 1e-10)
    eps = 0.09 ** 0.75 * k ** 1.5 / max(float(length), 1e-6)
    return {'k': k, 'epsilon': eps, 'omega': eps / (0.09 * k), 'km': k, 'epsilonm': eps}


def start(ctx, init):
    ini, v = ctx.m['initial'], values(ctx)
    init['p_rgh'] = init['p']
    speed = fastest(ctx) or 0.1
    top = None
    for p in ctx.phases:
        tv = turbulence_level(speed, v['intensity'], v['lengthScale'])
        if float(p['k']) > 0:
            k = float(p['k'])
            tv = turbulence_level(math.sqrt(k / 1.5), 1.0, v['lengthScale'])
        top = tv if top is None or p['kind'] == 'liquid' else top
        n = '.' + p.name
        level = v['fill'] == 'level'
        init.update({'alpha' + n: float(p['alphaAbove' if level else 'alpha']), 'U' + n: [float(x) for x in ini['U']], 'T' + n: float(p['T']),
                     'k' + n: tv['k'], 'epsilon' + n: tv['epsilon'], 'omega' + n: tv['omega'], 'nut' + n: 0.0, 'alphat' + n: 0.0,
                     'Theta' + n: 1e-4, 'kappai' + n: 6.0 / max(float(p['d']), 1e-9), 'fDefault' + n: 0.0})
        if population(p):
            for i, x in enumerate(group_shares(p)):
                if x > 0:
                    init['f%d%s' % (i, n)] = float('%.10g' % x)
    if top:
        init['km'], init['epsilonm'] = top['k'], top['epsilon']


def wall_velocity(ctx, p, patch, b, init):
    if p['kind'] == 'solid':
        how = b.get('particles', 'partial')
        if how == 'slip' or b.get('motion') == 'slip':
            return {'type': 'slip'}
        if how == 'partial' and p.granular and b.get('motion', 'stationary') == 'stationary':
            return {'type': 'JohnsonJacksonParticleSlip', 'specularityCoefficient': float(b.get('specularity', 0.01)), 'value': S.uniform([0.0, 0.0, 0.0])}
        if how == 'partial':
            return {'type': 'slip'}         # (without a granular temperature there is no friction law for the wall)
    c = carrier(ctx, ctx.phases)
    if p['kind'] == 'gas' and c is not None and c['kind'] == 'liquid' and b.get('gasAtWall', 'slip') == 'slip':
        return {'type': 'slip'}
    return S.field_bc(ctx, 'U', patch, init)


def inlet_velocity(ctx, p, b, init):
    share, how, x = inlet_phase(ctx, b, p)
    still = {'type': 'fixedValue', 'value': S.uniform([0.0, 0.0, 0.0])}
    if x == 0 or share <= 0:
        return still
    alpha = 'alpha.' + p.name
    zero = S.uniform([0.0, 0.0, 0.0])
    if how in ('real', 'superficial'):
        if b.get('direction') == 'vector':
            u = [x * c for c in S.unit(b.get('vector') or [0, 0, 1], (0.0, 0.0, 1.0))]
            if how == 'real':
                return {'type': 'fixedValue', 'value': S.uniform(u)}
            return {'type': 'interstitialInletVelocity', 'inletVelocity': S.uniform(u), 'alpha': alpha, 'value': S.uniform(u)}
        body = {'type': 'flowRateInletVelocity', 'meanVelocity': x}
    else:
        body = {'type': 'flowRateInletVelocity', ('massFlowRate' if how == 'mass' else 'volumetricFlowRate'): x}
        if how == 'mass':
            body.update(rho='rho.' + p.name, rhoInlet=density(ctx, p))
    if how != 'real':
        body['alpha'] = alpha
    body['value'] = zero
    return body


def density(ctx, p):
    """The density of a phase at the starting pressure and temperature."""
    if p['law'] != 'perfectGas':
        return float(p['rho'])
    return max(float(ctx.m['initial']['p']), 1.0) * float(p['W']) / (GAS_CONSTANT * max(float(p['T']), 1.0))


def field_bc(ctx, field, patch, b, init):
    base, _, name = field.partition('.')
    role = b['role']
    if field == 'p':
        return {'type': 'calculated', 'value': S.uniform(init['p'])}
    if field == 'p_rgh':
        if role in ctx.pressure_roles:
            return {'type': 'prghPressure', 'p': S.uniform(float(b['p'])), 'value': S.uniform(float(b['p']))}
        return {'type': 'fixedFluxPressure', 'value': S.uniform(init['p_rgh'])}
    p = next((x for x in ctx.phases if x.name == name), None)
    if p is None and field not in ('km', 'epsilonm'):
        return None
    group = re.match(r'^f(\d+|Default)$', base)
    if role == 'wall':
        if base == 'U':
            return wall_velocity(ctx, p, patch, b, init)
        if base == 'T' and values(ctx)['heat'] and b.get('thermal') == 'temperature':
            return {'type': 'fixedValue', 'value': S.uniform(float(b['T']))}
        if base == 'T' and values(ctx)['heat'] and b.get('thermal') == 'flux':
            # (switched on over a hundredth of a second: a jump can end the run)
            return {'type': 'multiphaseExternalTemperature',
                    'q': {'type': 'scale', 'value': float(b['q']), 'scale': {'type': 'linearRamp', 'start': float(b.get('qFrom', 0.0)), 'duration': 0.01}},
                    'relaxation': 0.2, 'value': S.uniform(init[field])}
        if base == 'k':
            return {'type': 'kqRWallFunction', 'value': S.uniform(init[field])}
        if base in ('epsilon', 'omega', 'epsilonm'):
            return {'type': base + 'WallFunction', 'value': S.uniform(init[field])}
        if base == 'nut':
            return {'type': 'nutkWallFunction', 'value': S.uniform(0.0)} if p.rans else {'type': 'calculated', 'value': S.uniform(0.0)}
        if base == 'alphat':
            if boils(ctx) is not None and values(ctx)['change'] == 'wall' and b.get('thermal', 'adiabatic') != 'adiabatic' and p in boils(ctx):
                return {'type': 'alphatPhaseChangeWallFunction' if v14() else 'alphatBoilingWallFunction', 'libs': S.Raw(MODELS), 'value': S.uniform(0.0)}
            if p.rans and values(ctx)['heat'] and b.get('thermal', 'adiabatic') != 'adiabatic':
                return {'type': 'compressible::alphatWallFunction', 'Prt': 0.85, 'value': S.uniform(0.0)}
            return {'type': 'calculated', 'value': S.uniform(0.0)}
        if base == 'Theta' and b.get('particles', 'partial') == 'partial' and b.get('motion', 'stationary') == 'stationary':
            return {'type': 'JohnsonJacksonParticleTheta', 'restitutionCoefficient': float(b.get('restitution', 0.8)),
                    'specularityCoefficient': float(b.get('specularity', 0.01)), 'value': S.uniform(1e-4)}
        return {'type': 'zeroGradient'}
    if base in ('nut', 'alphat'):
        return {'type': 'calculated', 'value': S.uniform(0.0)}
    solids = [x for x in ctx.phases if x['kind'] == 'solid']
    if role in ('phaseInlet', 'sparger'):
        held = bool(solids) and b.get('plate', True) and all(inlet_phase(ctx, b, x)[0] == 0 for x in solids)
        if base == 'U':
            return inlet_velocity(ctx, p, b, init)
        if base == 'alpha':
            # (above a plate the one fluid finds the gaps the particles leave; two fluids have to be told apart)
            one = len([x for x in ctx.phases if x['kind'] != 'solid']) == 1
            return {'type': 'zeroGradient'} if held and one else {'type': 'fixedValue', 'value': S.uniform(inlet_phase(ctx, b, p)[0])}
        if base == 'T':
            t = b.get('T' if role == 'sparger' else 'T_' + p.id) if values(ctx)['heat'] else None
            return {'type': 'fixedValue', 'value': S.uniform(float(t if t is not None else p['T']))}
        if base in ('k', 'epsilon', 'omega', 'km', 'epsilonm'):
            speed = max([inlet_speed(ctx, patch, b, x) or 0.0 for x in ctx.phases] + [1e-3])
            return {'type': 'fixedValue', 'value': S.uniform(turbulence_level(speed, b.get('intensity', 0.05), b.get('lengthScale', 0.01))[base])}
        return {'type': 'fixedValue', 'value': S.uniform(init[field])}      # Theta, kappai and the size groups: as at the start
    if role in ('phaseOutlet', 'degassing'):
        flux = 'phi.' + name if name else 'phim'
        leaves = p is None or p['kind'] == 'gas' or (role == 'phaseOutlet' and (p['kind'] != 'solid' or b.get('particlesLeave')))
        if base == 'U':
            if not leaves:
                return {'type': 'slip'}         # (nothing through it, and it does not hold the liquid at the surface)
            return {'type': 'pressureInletOutletVelocity', 'phi': flux, 'value': S.uniform(init[field])}
        if base == 'alpha':
            if not leaves or role == 'degassing' or not (b.get('particlesLeave') or not solids):
                return {'type': 'zeroGradient'}
            back = 1.0 if p.id == b.get('back') else 0.0
            return {'type': 'inletOutlet', 'phi': flux, 'inletValue': S.uniform(back), 'value': S.uniform(back)}
        if not leaves or base == 'Theta':
            return {'type': 'zeroGradient'}
        value = init[field] if not (base == 'T' and values(ctx)['heat']) else float(b.get('T', p['T']))
        return {'type': 'inletOutlet', 'phi': flux, 'inletValue': S.uniform(value), 'value': S.uniform(value)}
    return None if not group else {'type': 'zeroGradient'}


# ------------------------------------------------------------------- files --
def v14():
    return int(S.openfoam_version()) >= 14


def coeffs(model, body, head):
    """A model with its coefficients: { type X; ... } since version 14, X; XCoeffs { ... } before."""
    if v14():
        return {head: dict({'type': model}, **body)} if body else {head: S.Raw('%s %s;' % (head, model))} if model == 'none' else {head: {'type': model}}
    return {head: model, **({model + 'Coeffs': body} if body else {})}


def diameter_model(ctx, p):
    if not needs_size(ctx, p, ctx.phases):
        return {'diameterModel': 'none'}
    d = float(p['d'])
    if p['size'] == 'isothermal':
        return coeffs('isothermal', {'d0': d, 'p0': float(p['p0'])}, 'diameterModel')
    if p['size'] == 'IATE':
        src = 'sources ( wakeEntrainmentCoalescence { Cwe %s; } randomCoalescence { Crc %s; C 3; alphaMax 0.75; } turbulentBreakUp { Cti %s; WeCr 6; } );' % (
            S.num(float(p['wakeC'])), S.num(float(p['randomC'])), S.num(float(p['breakupC'])))
        # (1e-4, as in the tutorial: with 1e-6 the merging of the few bubbles in nearly pure liquid overflowed at 0.8 s in the
        # boiling pipe)
        return coeffs('IATE', {'dMax': float(p['dMax']), 'dMin': float(p['dMin']), 'residualAlpha': 1e-4, 'sources': S.Raw(src)}, 'diameterModel')
    if population(p):
        name = 'sizes_' + p.name
        if v14():
            return coeffs('populationBalance', {'populationBalance': name, 'nGroups': len(group_sizes(p))}, 'diameterModel')
        rows = ' '.join('{ dSph %.8g; }' % x for x in group_sizes(p))
        return coeffs('velocityGroup', {'populationBalance': name, 'shapeModel': 'spherical', 'sizeGroups': S.Raw('sizeGroups ( %s );' % rows)}, 'diameterModel')
    return coeffs('constant', {'d': d}, 'diameterModel')


def population_balances(ctx):
    """The entries of phaseProperties for the phases with size groups."""
    ps = [p for p in ctx.phases if population(p) and needs_size(ctx, p, ctx.phases)]
    if not ps:
        return {}
    out, inner = {}, {}
    for p in ps:
        c = carrier(ctx, ctx.phases) or next(q for q in ctx.phases if q['kind'] == 'liquid' and q.id != p.id)
        sizes = group_sizes(p)
        co, br = p['coalescence'], p['breakup']
        rate = {'constant': {'rate': float(p['coalescenceRate'])}, 'PrinceBlanch': {'turbulence': True, 'buoyancy': True, 'laminarShear': False}}.get(co, {})
        name = 'sizes_' + p.name
        if v14():
            out[name] = {'continuousPhase': c.name, 'sphericalDiameters': {'type': 'exponential', 'min': sizes[0], 'max': sizes[-1]},
                         'shapeModel': 'spherical', 'coalescenceModel': dict({'type': co}, **rate) if co != 'none' else 'none',
                         'breakupModel': br if br == 'none' else {'type': br}}        # (none: no dictionary)
        else:
            binary = br in ('LehrMilliesMewes', 'LuoSvendsen')
            inner[name] = {'continuousPhase': c.name,
                           'coalescenceModels': S.Raw('coalescenceModels ( %s );' % ('' if co == 'none' else '%s { %s }' % (co, ' '.join('%s %s;' % (k, S.num(x)) for k, x in rate.items())))),
                           'binaryBreakupModels': S.Raw('binaryBreakupModels ( %s );' % (br + ' {}' if binary else '')),
                           'breakupModels': S.Raw('breakupModels ( %s );' % ('' if binary or br == 'none' else br + ' {}'))}
    if inner:
        out = {'populationBalances': list(inner), 'populationBalanceCoeffs': inner}
    return out


def phase_properties(ctx):
    v, ps = values(ctx), ctx.phases
    body = {'phases': [p.name for p in ps]}
    ref, c = reference(ctx, ps), carrier(ctx, ps)
    if ref is not None:
        body['referencePhase'] = ref.name
    body.update(population_balances(ctx) if v14() else {k: x for k, x in population_balances(ctx).items() if k == 'populationBalances'})
    for p in ps:
        kind = 'pureStationaryPhaseModel' if p['still'] else 'purePhaseModel' if v['heat'] else 'pureIsothermalPhaseModel'
        body[p.name] = dict({'type': kind}, **diameter_model(ctx, p))
        if p['kind'] == 'solid' and float(p['alphaMax']) < 1:
            body[p.name]['alphaMax'] = float(p['alphaMax'])
        body[p.name]['residualAlpha'] = float(p['residualAlpha'])
    if not v14():
        body.update({k: x for k, x in population_balances(ctx).items() if k == 'populationBalanceCoeffs'})

    def linear(low, high):
        out = {'type': 'linear'}
        for p in ps:
            # (particles are never what the others are dispersed in)
            solid = p['kind'] == 'solid'
            out['minPartlyContinuousAlpha.' + p.name] = 'none' if solid else low
            out['minFullyContinuousAlpha.' + p.name] = 'none' if solid else high
        return out
    if c is not None:
        body['blending'] = {'default': {'type': 'continuous', 'phase': c.name}}
    else:
        low, high = float(v['blendLow']), float(v['blendHigh'])
        body['blending'] = {'default': linear(low, high), 'segregated': linear(0.5 * (low + high), high), 'heatAndDiffusiveMassTransfer': linear(0.0, 1.0)}
    body['surfaceTension'] = {'%s_%s' % (q.a.name, q.b.name): {'type': 'constant', 'sigma': float(q['sigma'])} for q in pairs(ctx, ps) if q.fluid}
    return body


def both_ways(q, body):
    """The same model for a in b and, where each can be the dispersed one, for b in a."""
    out = {'%s_dispersedIn_%s' % (q.a.name, q.b.name): body}
    if q.both:
        out['%s_dispersedIn_%s' % (q.b.name, q.a.name)] = dict(body)
    return out


def momentum_transfer(ctx):
    drag, vm, lift, wall, disp = {}, {}, {}, {}, {}
    both = False
    for q in pairs(ctx, ctx.phases):
        one = '%s_dispersedIn_%s' % (q.a.name, q.b.name)
        if q['drag'] != 'none':
            body = {'type': q['drag']}
            if q['drag'] == 'TomiyamaCorrelated':
                body['A'] = 24.0
            if q['drag'] in ('TomiyamaKataokaZunSakaguchi',):
                pass
            if float(q['swarm']) > 0:
                body['swarmCorrection'] = {'type': 'Tomiyama', 'residualAlpha': 1e-3, 'l': float(q['swarm'])}
            drag.update(both_ways(q, body))
            if q.both and q['segregated']:
                both = True
                drag['%s_segregatedWith_%s' % (q.a.name, q.b.name)] = {'type': 'segregated', 'm': float(q['segM']), 'n': float(q['segN'])}
        if q['virtualMass'] and float(q['Cvm']) > 0:
            vm.update(both_ways(q, {'type': 'constantCoefficient', 'Cvm': float(q['Cvm'])}))
        elif q.a['turbulence'] == 'mixtureKEpsilon':
            vm.update(both_ways(q, {'type': 'constantCoefficient', 'Cvm': 0.0}))        # (the turbulence model asks for the coefficient)
        if q['lift'] != 'none':
            body = {'type': q['lift']}
            if q['lift'] == 'constantCoefficient':
                body['Cl'] = float(q['Cl'])
            elif q['lift'] == 'Tomiyama':
                body['aspectRatio'] = {'type': 'Wellek'}
            elif q['lift'] in ('LegendreMagnaudet', 'SaffmanMei'):
                body['residualRe'] = 1e-3
            if float(q['liftDamping']) > 0:
                # (no lift in the last bit at the wall, where it would push the bubbles into it)
                body = {'type': 'wallDamped', 'lift': body, 'wallDamping': {'type': 'cosine', 'Cd': 1.0, 'zeroWallDist': float(q['liftDamping'])}}
            lift[one] = body
        if q['wallForce'] != 'none':
            wall[one] = dict({'type': q['wallForce']}, **{'Antal': {'Cw1': float(q['Cw1']), 'Cw2': float(q['Cw2'])},
                                                          'Tomiyama': {'Cwd': 6.8, 'D': float(q['wallD'])}, 'Frank': {'Cwd': 6.8, 'Cwc': 10.0, 'p': 1.7}}[q['wallForce']])
        if q['dispersion'] != 'none':
            c = float(q['Ctd'])
            disp[one] = dict({'type': q['dispersion']}, **({'sigma': 0.9} if q['dispersion'] in ('Burns', 'Gosman') else {'Ctd': c}))
            if q['dispersion'] in ('Burns', 'LopezDeBertodano'):
                disp[one]['residualAlpha'] = 1e-3
    if both:
        drag = dict({'blending': 'segregated'}, **drag)
    return {'drag': drag, 'virtualMass': vm, 'lift': lift, 'wallLubrication': wall, 'turbulentDispersion': disp}


def heat_transfer(ctx):
    out = {}
    for q in pairs(ctx, ctx.phases):
        body = {'type': q['heat'], 'residualAlpha': 1e-4}
        if q['heat'] == 'constantNu':
            body['Nu'] = float(q['Nu'])
        change = boils(ctx)
        if change is not None and {q.a.id, q.b.id} == {x.id for x in change}:
            # the surface has the boiling temperature: a resistance on each side of it. Without a smallest share of its own,
            # as in OpenFOAM's boiling tutorials (then it is that of the phase; 0.2 % more vapour in the boiling pipe)
            body.pop('residualAlpha')
            for one in both_ways(q, body):
                inner, _, outer = one.partition('_dispersedIn_')
                out['%s_inThe_%s' % (one, inner)] = {'type': 'spherical'}
                out['%s_inThe_%s' % (one, outer)] = dict(body)
            continue
        out.update(both_ways(q, body))
    if out and carrier(ctx, ctx.phases) is None:
        out = dict({'blending': 'heatAndDiffusiveMassTransfer'}, **out)
    return out


def physical_properties(ctx, p):
    if p['still']:
        # (a phase that does not move is a solid to OpenFOAM, with a conductivity of its own)
        return {'thermoType': {'type': 'heSolidThermo', 'mixture': 'pureMixture', 'transport': 'constIsoSolid', 'thermo': 'eConst',
                               'equationOfState': 'rhoConst', 'specie': 'specie', 'energy': 'sensibleInternalEnergy'},
                'mixture': {'specie': {'molWeight': float(p['W'])}, 'equationOfState': {'rho': float(p['rho'])},
                            'thermodynamics': {'Cv': float(p['Cp']), 'hf': 0}, 'transport': {'kappa': float(p['kappa'])}}}
    gas = p['law'] == 'perfectGas'
    if p['law'] == 'r12':
        # OpenFOAM's tables of the refrigerant for the DEBORA boiling tests (R12_RANGE)
        return {'thermoType': {'type': 'heRhoThermo', 'mixture': 'pureMixture', 'transport': 'tabulated', 'thermo': 'hTabulated',
                               'equationOfState': 'rhoTabulated', 'specie': 'specie', 'energy': 'sensibleEnthalpy'},
                'mixture': {'specie': {'molWeight': float(p['W'])},
                            '#include': S.Raw('#include "%s%s"' % (R12, 'vapour' if p['kind'] == 'gas' else 'liquid'))}}
    change = boils(ctx) is not None and p in boils(ctx)
    state = {'perfectGas': ('perfectGas', None), 'constant': ('rhoConst', {'rho': float(p['rho'])}),
             # water between 0 and 100 C, as in the tutorials: it grows with the temperature and gives with the pressure
             'water': ('rPolynomial', {'C': S.Raw('C (0.001278 -2.1055e-06 3.9689e-09 4.3772e-13 -2.0225e-16);')})}.get(p['law'], ('rhoConst', {'rho': float(p['rho'])}))
    mix = {'specie': {'molWeight': float(p['W'])}}
    if state[1]:
        mix['equationOfState'] = state[1]
    mix['thermodynamics'] = {'Cp' if gas or p['kind'] == 'solid' else 'Cv': float(p['Cp']), 'hf': 0}
    mix['transport'] = {'mu': float(p['mu']), 'Pr': float(p['Pr'])}
    more = {}
    if change:
        # the heat of evaporation is the difference between the two enthalpies at the boiling temperature
        mix['thermodynamics'].update({'Tref': float(boiling_temperature(ctx) or p['T']),
                                      **({'hsRef' if 'Cp' in mix['thermodynamics'] else 'esRef': float(values(ctx)['latent']) if p['kind'] == 'gas' else 0.0})})
        more = {'pressureWorkAlphaLimit': 0.01}
    return {'thermoType': {'type': 'heRhoThermo', 'mixture': 'pureMixture', 'transport': 'const',
                           'thermo': 'hConst' if gas or p['kind'] == 'solid' else 'eConst', 'equationOfState': state[0], 'specie': 'specie',
                           'energy': 'sensibleEnthalpy' if change and p['kind'] == 'gas' else 'sensibleInternalEnergy'},
            **more, 'mixture': mix}


def momentum_transport(ctx, p):
    m = p['turbulence']
    if m == 'laminar':
        return {'simulationType': 'laminar'}
    tail = '' if v14() else 'Coeffs'
    ras = {'model': m, 'turbulence': 'on', **({} if v14() else {'printCoeffs': 'off'})}
    if m == 'phasePressure':
        ras[m + tail] = {'preAlphaExp': float(p['preAlphaExp']), 'expMax': float(p['expMax']), 'g0': float(p['g0'])}
    elif m == 'kineticTheory':
        body = {'equilibrium': bool(p['equilibrium']), 'e': float(p['e']), 'alphaMinFriction': float(p['alphaFriction']), 'residualAlpha': 1e-4,
                'granularViscosityModel': p['viscosity'], 'granularConductivityModel': p['conductivity'], 'granularPressureModel': p['pressure'],
                'frictionalStressModel': p['friction'], 'radialModel': p['radial']}
        moving = [q for q in ctx.phases if not q['still'] and q['kind'] != 'solid']
        if len([q for q in ctx.phases if not q['still']]) > 2:
            # (more than two that move: the model has to be told which one the grains are in)
            c = carrier(ctx, ctx.phases) or next((q for q in moving if q['kind'] == 'liquid'), None) or moving[0]
            body['continuousPhase'] = c.name
        if 'HrenyaSinclair' in (p['viscosity'], p['conductivity']):
            body['HrenyaSinclair' + tail] = {'L': float(p['L'])}
        f = {'Fr': float(p['Fr']), 'eta': float(p['frictionEta']), 'p': float(p['frictionP']), 'phi': float(p['angle']), 'alphaDeltaMin': 0.01}
        body[p['friction'] + tail] = {'phi': f['phi']} if p['friction'] == 'Schaeffer' else f
        ras[m + tail] = body
    return {'simulationType': 'RAS', 'RAS': ras}


def crooked(ctx):
    """The largest non-orthogonality of the mesh [degrees]."""
    q = ctx.quality.get('maxNonOrtho')
    return 40.0 if q is None else float(q)


def fv_schemes(ctx):
    acc = values(ctx)['accuracy']
    flow, other = ('Gauss upwind', 'Gauss upwind') if acc == 'robust' else ('Gauss limitedLinearV 1', 'Gauss limitedLinear 1')
    angle = crooked(ctx)
    corr = 'uncorrected' if angle < 1 else 'limited corrected %s' % ('0.33' if angle > 70 else '0.5')
    grad = {'default': 'Gauss linear'}
    if angle >= 1:
        grad['"grad\\(U.*\\)"'] = 'cellLimited Gauss linear 1'
    div = {
        # (of two patterns that fit, OpenFOAM takes the later one)
        'default': 'Gauss linear',
        '"div\\(alphaRhoPhi.*,.*\\)"': other,
        '"div\\(alphaPhi.*,f.*\\)"': 'Gauss limitedLinear 1',
        '"div\\(phim.*,.*\\)"': other,
        '"div\\(alphaRhoPhi.*,U.*\\)"': flow,
        '"div\\(phi.*,U.*\\)"': flow,
        '"div\\(phi.*,kappai.*\\)"': 'Gauss vanLeer',
        '"div\\(phi.*,alpha.*\\)"': 'Gauss vanLeer',
        '"div\\(phir.*,alpha.*\\)"': 'Gauss vanLeer',
    }
    body = {'ddtSchemes': {'default': 'Euler'}, 'gradSchemes': grad, 'divSchemes': div,
            'laplacianSchemes': {'default': 'Gauss linear ' + corr, 'bounded': 'Gauss linear uncorrected'}, 'interpolationSchemes': {'default': 'linear'},
            'snGradSchemes': {'default': corr, 'bounded': 'uncorrected'}}
    body['wallDist'] = {'method': 'meshWave', 'nRequired': any(q['wallForce'] != 'none' or float(q['liftDamping']) > 0 for q in pairs(ctx, ctx.phases))}
    return body


def fv_solution(ctx):
    v, ps = values(ctx), ctx.phases
    solids = any(p['kind'] == 'solid' for p in ps)
    alpha = {'nCorrectors': 1, 'nSubCycles': int(v['subCycles'])}
    if solids:
        # the packing pressure keeps the particles apart: taken into the equation of the share, or it would need tiny steps
        alpha.update(implicitPhasePressure=True, clip=False, solver='PBiCGStab', preconditioner='DIC', tolerance=1e-9, relTol=0, minIter=1)
    smooth = {'solver': 'smoothSolver', 'smoother': 'symGaussSeidel', 'tolerance': 1e-7, 'relTol': 0, 'minIter': 1, 'maxIter': 50}
    solvers = {
        '"alpha.*"': alpha,
        'p_rgh': {'solver': 'GAMG', 'smoother': 'DIC', 'tolerance': 1e-8, 'relTol': 0.01},
        'p_rghFinal': {'$p_rgh': S.Raw('$p_rgh;'), 'relTol': 0},
        '"(U|e|h|k|epsilon|omega|km|epsilonm|kappai|f|T).*"': smooth,
        '"Theta.*"': {'solver': 'PBiCGStab', 'preconditioner': 'DILU', 'tolerance': 1e-6, 'relTol': 0, 'minIter': 1},
    }
    for p in ps:
        if population(p) and needs_size(ctx, p, ps):
            solvers['sizes_' + p.name] = {'nCorrectors': 1, 'tolerance': 1e-4, 'scale': True, 'solveOnFinalIterOnly': True, 'sourceUpdateInterval': 1}
    n = int(v['nonOrth'])
    loop = {'nOuterCorrectors': max(1, int(v['outer'])), 'nCorrectors': max(1, int(v['correctors'])),
            'nNonOrthogonalCorrectors': n if n >= 0 else (0 if crooked(ctx) < 20 else 1),
            'faceMomentum': bool(v['faceMomentum']), 'VmDdtCorrection': any(q['virtualMass'] for q in pairs(ctx, ps)), 'dragCorrection': True}
    relax = {'equations': {'".*"': 1}}
    if boils(ctx) is not None:
        loop.update(momentumPredictor=False, nEnergyCorrectors=1)
        relax = dict({'fields': {'mDot': S.Raw('heatTransferLimitedPhaseChange:mDot 1;')}}, **relax)
    if not ctx.fixes_pressure():
        point = S.vof_reference_point(ctx)
        loop.update({'pRefPoint': S.vec(point)} if point else {'pRefCell': 0}, pRefValue=float(ctx.m['initial']['p']))
    return {'solvers': solvers, 'PIMPLE': loop, 'relaxationFactors': relax}


def zones(ctx):
    """Where the phases start: what is below the level, then each part of the vessel on top of it."""
    v, ps = values(ctx), ctx.phases
    names = [f[len('alpha.'):] for f in ctx.fields if f.startswith('alpha.')]
    below = {p.name: float(p['alpha']) for p in ps}
    out = {}
    if v['fill'] == 'level':
        out['belowLevel'] = dict(S.vof_below(ctx, v['level']), values={'alpha.' + n: below[n] for n in names})
    for row, r in S.px.rows(ctx, 'euler', 'regions'):
        p = next((x for x in ps if x.id == r.get('phase')), ps[0])
        share = min(max(float(r.get('share', 1.0)), 0.0), 1.0)
        # the rest of the region: the carrier, or the first other fluid (with two phases: the other one)
        rest = carrier(ctx, ps)
        if rest is None or rest.id == p.id:
            rest = next((x for x in ps if x.id != p.id and x['kind'] == 'gas'), None) or next((x for x in ps if x.id != p.id), p)
        if r.get('shape') == 'sphere':
            z = {'type': 'sphere', 'centre': S.vec(r['centre']), 'radius': S.num(float(r['radius']))}
        elif r.get('shape') == 'cylinder':
            z = {'type': 'cylinder', 'point1': S.vec(r['point1']), 'point2': S.vec(r['point2']), 'radius': S.num(float(r['radius']))}
        else:
            z = {'type': 'box', 'box': '%s %s' % (S.vec(r['min']), S.vec(r['max']))}
        got = {n: 0.0 for n in names}
        got[p.name] = share
        if rest.id != p.id:
            got[rest.name] = got.get(rest.name, 0.0) + 1 - share
        z['values'] = {'alpha.' + n: got[n] for n in names}
        out['region_' + row] = z
    return out


def change(ctx, name, body):
    if name.startswith('0/'):
        more = growth_sources(ctx, name[2:].partition('.')[0])
        if more:
            body['sources'] = more
    if name == 'system/controlDict':
        v = values(ctx)
        if body.get('adjustTimeStep'):
            new = dict(body)
            body.clear()
            for k, x in new.items():
                body[k] = x
                if k == 'maxCo':
                    body['maxDeltaT'] = float(v['maxDeltaT'])
        funcs = body.setdefault('functions', {})
        for k in [k for k, f in funcs.items() if f.get('type') in ('forces', 'yPlus') or k == 'magU' or f.get('fields') == ['magU']]:
            funcs.pop(k)                    # (made for one velocity and one turbulence model)
        funcs.update(watched(ctx))
    elif name == 'system/fvConstraints':
        # (the limits of one fluid name its temperature; here the pressure alone is kept positive)
        body.clear()
        body['limitPressure'] = {'type': 'limitPressure', 'min': round(0.1 * max(float(ctx.m['initial']['p']), 1.0), 6)}
        tables = [p for p in ctx.phases if p['law'] == 'r12' and not p['still']]
        if tables:
            # the run stops where a cell leaves the tables: a boiling pipe did after 0.93 s, in a cell with a vapour share
            # of 1e-9 whose temperature means nothing (OpenFOAM's own boiling examples have these limits too)
            (lo, hi), (cold, hot) = R12_RANGE
            body['limitPressure'] = {'type': 'limitPressure', 'min': lo * 1.0001, 'max': hi * 0.9999}
            for p in tables:
                body['limitTemperature_' + p.name] = {'type': 'limitTemperature', 'cellZone': 'all', 'phase': p.name, 'min': round(cold * 1.0001, 4), 'max': round(hot * 0.9999, 4)}


def watched(ctx):
    """What is recorded every step for each phase: its share of the vessel, its mean size and what flows through every
    inlet and outlet."""
    lib = S.Raw('libs            ("libfieldFunctionObjects.so");')
    every = {'writeFields': False, 'writeControl': 'timeStep', 'writeInterval': 1, 'log': False}
    out = {'holdUp': dict({'type': 'volFieldValue', 'libs': lib, 'cellZone': 'all', 'fields': ['alpha.' + p.name for p in ctx.phases],
                           'operation': 'volAverage'}, **every)}
    for p in ctx.phases:
        if needs_size(ctx, p, ctx.phases) and p['size'] in ('population', 'IATE'):
            out['meanSize_' + p.name] = dict({'type': 'volFieldValue', 'libs': lib, 'cellZone': 'all', 'fields': ['d.' + p.name],
                                              'weightField': 'alpha.' + p.name, 'operation': 'volAverage'}, **every)
    if values(ctx)['average']:
        names = [n + '.' + p.name for p in ctx.phases for n in ['alpha'] + ([] if p['still'] else ['U']) + (['T'] if values(ctx)['heat'] else [])]
        out['fieldAverage'] = {'type': 'fieldAverage', 'libs': lib, 'writeControl': 'writeTime', 'timeStart': float(values(ctx)['averageFrom']),
                               'mean': True, 'prime2Mean': False, 'fields': names + ['p']}
    if ctx.m['monitors']['flowRates']:
        moving = [p for p in ctx.phases if not p['still']]
        for q in ctx.patches:
            if ctx.role(q) in ('phaseInlet', 'sparger', 'phaseOutlet', 'degassing'):
                out['phaseFlow_' + q['name']] = dict({'type': 'surfaceFieldValue', 'libs': lib, 'select': 'patch', 'patch': q['name'],
                                                      'fields': ['alphaRhoPhi.' + p.name for p in moving], 'operation': 'sum'}, **every)
    return out


def charts(ctx):
    """The histories the page draws: [{id, name, what, unit, function, file, series}] (run.py monitors)."""
    out = [{'id': 'holdUp', 'name': 'Volume fraction of each phase in the vessel (hold-up)', 'quantity': 'share', 'what': 'volume average', 'unit': '-',
            'function': 'holdUp', 'file': 'volFieldValue.dat', 'series': [p.name for p in ctx.phases]}]
    for name in watched(ctx):
        kind, _, rest = name.partition('_')
        if kind == 'meanSize':
            out.append({'id': name, 'name': 'Mean diameter of ' + rest, 'quantity': 'diameter', 'what': 'phase average', 'unit': 'm', 'function': name,
                        'file': 'volFieldValue.dat', 'series': [rest]})
        elif kind == 'phaseFlow':
            out.append({'id': name, 'name': 'Mass flow rate through ' + rest, 'quantity': 'mass_flow', 'what': 'per phase, positive outwards', 'unit': 'kg/s', 'function': name,
                        'file': 'surfaceFieldValue.dat', 'series': [p.name for p in ctx.phases if not p['still']]})
    return out


def commands(ctx):
    return [('setFields', 'initialising the phase distribution')] if zones(ctx) else []


def files(ctx, files):
    def put(folder, name, body):
        files['%s/%s' % (folder, name)] = S.case_file(ctx, folder, name, body)

    for name in ('constant/momentumTransport', 'constant/physicalProperties'):
        files.pop(name, None)
    put('constant', 'phaseProperties', phase_properties(ctx))
    put('constant', 'momentumTransfer', momentum_transfer(ctx))
    put('constant', 'heatTransfer', heat_transfer(ctx))
    for p in ctx.phases:
        put('constant', 'physicalProperties.' + p.name, physical_properties(ctx, p))
        if not p['still']:
            put('constant', 'momentumTransport.' + p.name, momentum_transport(ctx, p))
            if p.rans and boils(ctx) is not None:
                # heat follows the gradient of the temperature, as in OpenFOAM's boiling tutorials. Without this file it
                # follows that of the enthalpy, and the boiling pipe made 11 % less vapour
                put('constant', 'thermophysicalTransport.' + p.name, {'RAS': {'model': 'eddyDiffusivity', 'Prt': 1.0}})
    files['constant/g'] = S.foam_file('uniformDimensionedVectorField', 'constant', 'g',
                                      {'dimensions': '[0 1 -2 0 0 0 0]', 'value': S.vec(values(ctx)['gravity'])})
    put('system', 'fvSchemes', fv_schemes(ctx))
    put('system', 'fvSolution', fv_solution(ctx))
    z = zones(ctx)
    if z:
        rest = {p.name: float(p['alphaAbove' if values(ctx)['fill'] == 'level' else 'alpha']) for p in ctx.phases}
        put('system', 'setFieldsDict', {'defaultValues': {f: rest[f[6:]] for f in ctx.fields if f.startswith('alpha.')}, 'zones': z})


# what this flow alone writes: taken out when another flow is chosen
LEFT = ('0/alpha.*', '0/U.*', '0/T.*', '0/k.*', '0/epsilon.*', '0/omega.*', '0/nut.*', '0/alphat.*', '0/Theta.*', '0/kappai.*', '0/f[0-9]*.*',
        '0/fDefault.*', '0/km', '0/epsilonm', '0/p_rgh', 'constant/phaseProperties', 'constant/momentumTransfer', 'constant/heatTransfer',
        'constant/physicalProperties.*', 'constant/momentumTransport.*', 'constant/thermophysicalTransport.*', 'constant/g', 'system/setFieldsDict')


# -------------------------------------------------------------------- form --
def _f(path, label, type_, value, **kw):
    return S._field('px.euler.' + path, label, type_, value, **kw)


def head(text):
    return S._field(None, text, 'info', '', heading=True)


def note(label, text):
    return S._field(None, label, 'info', text)


def options(table, keys=None):
    return [[k, table[k][0] if isinstance(table[k], tuple) else table[k]] for k in (keys or table)]


def phase_section(ctx, ps):
    v = values(ctx)
    heat, out = bool(v['heat']), []
    for p in ps:
        path = 'phases.%s.' % p.id
        out.append(S.px.row_head(S._field, 'euler', 'phases', p.id, p.name))
        out += [_f(path + 'name', 'Name', 'text', p.name, help='Letters and digits only. Used in the result names: "Volume fraction of air", "Velocity of air".'),
                _f(path + 'kind', 'Phase type', 'choice', p['kind'], options=options(KIND_NAME)),
                _f(path + 'material', 'Material', 'choice', p['material'],
                   options=[[k, m['label']] for k, m in MATERIALS[p['kind']].items()] + [['custom', 'User-defined']])]
        if p['kind'] != 'solid':
            laws = [['perfectGas', 'Perfect gas (pressure-dependent)'], ['constant', 'Constant']] if p['kind'] == 'gas' else \
                [['constant', 'Constant'], ['water', 'Water, temperature-dependent']]
            laws.append(['r12', 'R12 near 26 bar (tables)'])
            out.append(_f(path + 'law', 'Equation of state', 'choice', p['law'], options=laws))
        if p['law'] == 'constant':
            out.append(_f(path + 'rho', 'Density', 'number', p['rho'], unit='kg/m3', min=0))
        if p['law'] == 'perfectGas':
            out.append(_f(path + 'W', 'Molar mass', 'number', p['W'], unit='kg/kmol', min=0, help='Air 28.96, steam 18.02.'))
        if p['kind'] != 'solid' and p['law'] != 'r12':
            out.append(_f(path + 'mu', 'Viscosity', 'number', p['mu'], unit='Pa s', min=0))
        if heat and p['law'] != 'r12':
            out.append(_f(path + 'Cp', 'Specific heat', 'number', p['Cp'], unit='J/(kg K)', min=0))
            if p['kind'] != 'solid':
                out.append(_f(path + 'Pr', 'Prandtl number', 'number', p['Pr'], min=0))
            elif p['still']:
                out.append(_f(path + 'kappa', 'Thermal conductivity', 'number', p['kappa'], unit='W/(m K)', min=0))
        if needs_size(ctx, p, ps):
            what = {'gas': 'Bubble size model', 'liquid': 'Drop size model', 'solid': 'Particle size model'}[p['kind']]
            sizes = [['constant', 'Constant diameter']]
            if p['kind'] == 'gas':
                sizes += [['isothermal', 'Isothermal expansion (diameter increases as pressure falls)'], ['IATE', 'Interfacial area transport with coalescence and breakup (IATE)']]
            sizes += [['population', 'Size distribution (population balance)']]
            out.append(_f(path + 'size', what, 'choice', p['size'], options=sizes,
                          help='A constant diameter is sufficient for most initial runs. A population balance solves for the number of bubbles, drops or particles in a set of size classes, with coalescence and breakup models.'
                               ''))
            label = {'IATE': 'Initial and inlet diameter', 'population': 'Initial and inlet mean diameter',
                     'isothermal': 'Diameter at the reference pressure'}.get(p['size'], 'Diameter')
            out.append(_f(path + 'd', label, 'number', p['d'], unit='m', min=0,
                          help='Air bubbles in water: about 0.003 to 0.006. With the continuous phase determined locally, this is also the drop diameter of a liquid where gas is the continuous phase.'
                               ''))
            if p['size'] == 'isothermal':
                out.append(_f(path + 'p0', 'Reference pressure', 'number', p['p0'], unit='Pa abs', min=0))
        if p['kind'] == 'solid':
            out.append(_f(path + 'alphaMax', 'Maximum packing fraction', 'number', p['alphaMax'], min=0, max=1,
                          help='Volume fraction of particles at random packing: 0.6 to 0.64 for monodisperse spheres.'))
            out.append(_f(path + 'still', 'Stationary (fixed bed)', 'bool', p['still'], help='A packed bed or catalyst that does not move but exerts drag on the fluid. Also recommended for a bed at rest: if free to move it loosens and its pressure drop is underpredicted by 15 to 20 %.'))
    out.append(S.px.list_fields(S._field, 'euler', 'phases', 'Add phase', options(KIND_NAME)))
    return out


def start_fields(ctx, ps):
    v = values(ctx)
    level = v['fill'] == 'level'
    out = [_f('fill', 'Initial fill', 'choice', v['fill'], options=[['level', 'Filled to a level'], ['uniform', 'Uniform']])]
    if level:
        out.append(_f('level', 'Level', 'number', v['level'], unit='m', help='Height opposite to gravity: the z coordinate when gravity is 0 0 -9.81.'))
        out.append(head('Below the level'))
    for p in ps:
        out.append(_f('phases.%s.alpha' % p.id, 'Volume fraction of ' + p.name, 'number', p['alpha'], min=0, max=1,
                      help='Initial volume fraction. The phase with the largest remaining fraction is adjusted so that the sum is 1.'))
    if level:
        out.append(head('Above the level'))
        for p in ps:
            out.append(_f('phases.%s.alphaAbove' % p.id, 'Volume fraction of ' + p.name, 'number', p['alphaAbove'], min=0, max=1))
    for i, (row, r) in enumerate(S.px.rows(ctx, 'euler', 'regions'), 1):
        path = 'regions.%s.' % row
        out.append(S.px.row_head(S._field, 'euler', 'regions', row, 'Initial region %d (%s)' % (i, r['shape'])))
        out += [_f(path + 'phase', 'Phase', 'choice', r['phase'], options=[[p.id, p.name] for p in ps]),
                _f(path + 'share', 'Volume fraction in the region', 'number', r['share'], min=0, max=1, help='The remainder is the surrounding fluid.')]
        if r['shape'] == 'sphere':
            out += [_f(path + 'centre', 'Centre', 'vector', r['centre'], unit='m'), _f(path + 'radius', 'Radius', 'number', r['radius'], unit='m', min=0)]
        elif r['shape'] == 'cylinder':
            out += [_f(path + 'point1', 'Axis start point', 'vector', r['point1'], unit='m'), _f(path + 'point2', 'Axis end point', 'vector', r['point2'], unit='m'),
                    _f(path + 'radius', 'Radius', 'number', r['radius'], unit='m', min=0)]
        else:
            out += [_f(path + 'min', 'Minimum corner', 'vector', r['min'], unit='m'), _f(path + 'max', 'Maximum corner', 'vector', r['max'], unit='m')]
    out.append(S.px.list_fields(S._field, 'euler', 'regions', 'Add initial region', [['box', 'Box'], ['cylinder', 'Cylinder'], ['sphere', 'Sphere']],
                                help='A drop, a plug of particles or a layer, in addition to the level.'))
    out.append(head('Initial temperature') if v['heat'] else None)
    for p in ps:
        out.append(_f('phases.%s.T' % p.id, p.name if v['heat'] else 'Initial temperature of ' + p.name, 'number', p['T'], unit='K', min=0))
    if any(p.rans for p in ps):
        out += [_f('intensity', 'Turbulence intensity', 'number', v['intensity'], min=0, help='Relative to the highest inlet velocity.'),
                _f('lengthScale', 'Turbulence length scale', 'number', v['lengthScale'], unit='m', min=0, help='About 7 percent of the vessel width.')]
    return [f for f in out if f]


def pair_section(ctx, ps):
    v, c = values(ctx), carrier(ctx, ps)
    fluids = [p for p in ps if p['kind'] != 'solid']
    out = []
    if len(fluids) > 1:
        out.append(_f('carrier', 'Continuous phase', 'choice', v['carrier'] if v['carrier'] in [p.id for p in fluids] else 'auto',
                      options=[['auto', 'Determined locally by volume fraction (blended)']] + [[p.id, 'Always %s' % p.name] for p in fluids],
                      help='Blended: bubbles in liquid below the surface and drops in gas above it. A single continuous phase everywhere (bubbly pipe flow without a free surface) is simpler and more stable.'
                           ''))
        if c is None:
            out += [_f('blendLow', 'Fully dispersed below volume fraction', 'number', v['blendLow'], min=0, max=1,
                       help='Between the two volume fractions the interphase forces of both regimes are blended.'),
                    _f('blendHigh', 'Fully continuous above volume fraction', 'number', v['blendHigh'], min=0, max=1)]
    elif c is not None:
        out.append(note('Continuous phase', c.name))
    for q in pairs(ctx, ps):
        path = 'pairs.%s.' % q.id
        out.append(head('%s %s %s' % (q.a.name, 'and' if q.both else 'in', q.b.name)))
        out.append(_f(path + 'drag', 'Drag', 'choice', q['drag'], options=options(DRAG, FLUID_DRAG if q.fluid else SOLID_DRAG),
                      help='Drag model between the two phases. Bubbles: Schiller-Naumann for spherical bubbles (up to about 1 mm in water), Ishii-Zuber and Tomiyama for all shapes. Particle beds: Gidaspow, which uses Ergun in dense and Wen-Yu in dilute regions.'
                           ''))
        if q.fluid:
            out.append(_f(path + 'swarm', 'Swarm correction exponent', 'number', q['swarm'], min=0,
                          help='For bubble swarms the single-bubble drag is multiplied by the liquid volume fraction to the power 3 - 2 times this exponent (Tomiyama). 0: no correction.'))
        if q.both:
            out.append(_f(path + 'segregated', 'Segregated drag at the free surface', 'bool', q['segregated'],
                          help='Drag for segregated flow of the two fluids, as at the top of a column: keeps the free surface coherent.'))
        out.append(_f(path + 'virtualMass', 'Virtual mass', 'bool', q['virtualMass'],
                      help='Inertia of the liquid displaced by an accelerating bubble. Required for bubbles; negligible for particles in a gas.'))
        if q['virtualMass']:
            out.append(_f(path + 'Cvm', 'Virtual mass coefficient', 'number', q['Cvm'], min=0, help='0.5 for a sphere.'))
        out.append(_f(path + 'lift', 'Lift force', 'choice', q['lift'], options=options(LIFT, None if q.fluid else SOLID_LIFT),
                      help='Lateral force on bubbles in shear flow: small bubbles migrate to the pipe wall, large ones to the centre.'))
        if q['lift'] == 'constantCoefficient':
            out.append(_f(path + 'Cl', 'Lift coefficient', 'number', q['Cl']))
        if q['lift'] != 'none':
            out.append(_f(path + 'liftDamping', 'Wall damping distance of the lift force', 'number', q['liftDamping'], unit='m', min=0, help='0: no wall damping.'))
        out.append(_f(path + 'wallForce', 'Wall lubrication force', 'choice', q['wallForce'], options=options(WALL_FORCE, None if q.fluid else ('none', 'Antal')), help='Repels bubbles from the wall. Use together with a lift force.'))
        if q['wallForce'] == 'Tomiyama':
            out.append(_f(path + 'wallD', 'Pipe diameter', 'number', q['wallD'], unit='m', min=0))
        if q['wallForce'] == 'Antal':
            out += [_f(path + 'Cw1', 'Coefficient Cw1', 'number', q['Cw1']), _f(path + 'Cw2', 'Coefficient Cw2', 'number', q['Cw2'])]
        out.append(_f(path + 'dispersion', 'Turbulent dispersion', 'choice', q['dispersion'], options=options(DISPERSION),
                      help='Dispersion of the bubbles by turbulent eddies. Requires a turbulence model in the continuous phase.'))
        if q['dispersion'] in ('LopezDeBertodano', 'constantCoefficient'):
            out.append(_f(path + 'Ctd', 'Dispersion coefficient', 'number', q['Ctd'], min=0))
        if q.fluid:
            out.append(_f(path + 'sigma', 'Surface tension', 'number', q['sigma'], unit='N/m', min=0, help='Air and water: 0.07.'))
        if v['heat']:
            out.append(_f(path + 'heat', 'Interphase heat transfer', 'choice', q['heat'], options=options(HEAT)))
            if q['heat'] == 'constantNu':
                out.append(_f(path + 'Nu', 'Nusselt number', 'number', q['Nu'], min=0))
    return out


def turbulence_section(ctx, ps):
    out = []
    for p in ps:
        if p['still']:
            continue
        out.append(_f('phases.%s.turbulence' % p.id, p.name, 'choice', p['turbulence'], options=[[k, r[0]] for k, r in RAS.items() if p['kind'] in r[2]],
                      help='Bubbly flow: mixture k-epsilon for both fluids, or Lahey for the liquid with the gas coupled to it. Moving particles: granular flow; particles that only settle or rest: solids pressure.'
                           ''))
        if p.rans:
            out.append(_f('phases.%s.k' % p.id, '%s: initial k' % p.name, 'number', p['k'], unit='m2/s2', min=0,
                          help='Turbulent kinetic energy. 0: calculated from the turbulence intensity in Initial conditions.'))
    return out


VISCOSITY = {'Gidaspow': 'Gidaspow', 'Syamlal': 'Syamlal', 'HrenyaSinclair': 'Hrenya-Sinclair', 'none': 'None'}
CONDUCTIVITY = {'Gidaspow': 'Gidaspow', 'Syamlal': 'Syamlal', 'HrenyaSinclair': 'Hrenya-Sinclair'}
PRESSURE = {'Lun': 'Lun', 'SyamlalRogersOBrien': 'Syamlal-Rogers-O\'Brien'}
RADIAL = {'SinclairJackson': 'Sinclair-Jackson', 'LunSavage': 'Lun-Savage', 'CarnahanStarling': 'Carnahan-Starling'}
FRICTION = {'JohnsonJacksonSchaeffer': 'Johnson-Jackson-Schaeffer', 'JohnsonJackson': 'Johnson-Jackson', 'Schaeffer': 'Schaeffer'}


def granular_section(ctx, ps):
    out = []
    for p in ps:
        path = 'phases.%s.' % p.id
        if p.granular:
            out += [head(p.name),
                    _f(path + 'e', 'Restitution coefficient', 'number', p['e'], min=0, max=1,
                       help='Particle-particle restitution coefficient: glass 0.9 to 0.97, softer particles 0.8.'),
                    _f(path + 'alphaFriction', 'Friction packing limit (volume fraction)', 'number', p['alphaFriction'], min=0, max=1,
                       help='Above it sustained frictional contact between particles is modelled.'),
                    _f(path + 'angle', 'Angle of internal friction', 'number', p['angle'], unit='deg', min=0, help='Approximately the angle of repose: 25 to 35.'),
                    _f(path + 'friction', 'Friction model', 'choice', p['friction'], options=options(FRICTION)),
                    _f(path + 'viscosity', 'Granular viscosity', 'choice', p['viscosity'], options=options(VISCOSITY)),
                    _f(path + 'conductivity', 'Granular conductivity', 'choice', p['conductivity'], options=options(CONDUCTIVITY)),
                    _f(path + 'pressure', 'Granular pressure', 'choice', p['pressure'], options=options(PRESSURE)),
                    _f(path + 'radial', 'Radial distribution', 'choice', p['radial'], options=options(RADIAL)),
                    _f(path + 'equilibrium', 'Algebraic granular temperature (local equilibrium)', 'bool', p['equilibrium'],
                       help='On: granular temperature from the local balance of production and dissipation. Off: a transport equation is solved, which is more accurate in a bubbling bed.')]
            if 'HrenyaSinclair' in (p['viscosity'], p['conductivity']):
                out.append(_f(path + 'L', 'Characteristic vessel size (Hrenya-Sinclair)', 'number', p['L'], unit='m', min=0))
            if p['friction'] != 'Schaeffer':
                out += [_f(path + 'Fr', 'Frictional pressure coefficient', 'number', p['Fr'], unit='Pa', min=0),
                        _f(path + 'frictionEta', 'Frictional pressure exponent eta', 'number', p['frictionEta'], min=0),
                        _f(path + 'frictionP', 'Frictional pressure exponent p', 'number', p['frictionP'], min=0)]
        elif p['turbulence'] == 'phasePressure' and not p['still']:
            out += [head(p.name),
                    _f(path + 'g0', 'Solids pressure coefficient', 'number', p['g0'], unit='Pa', min=0, help='Repulsive pressure near maximum packing. Typical: 1000.'),
                    _f(path + 'preAlphaExp', 'Solids pressure exponent', 'number', p['preAlphaExp'], min=0),
                    _f(path + 'expMax', 'Maximum value of the exponential term', 'number', p['expMax'], min=0)]
    return out


COALESCENCE = {'none': 'None', 'PrinceBlanch': 'Prince-Blanch (bubbles)', 'LehrMilliesMewes': 'Lehr-Millies-Mewes (bubbles)', 'Luo': 'Luo (bubbles)',
               'CoulaloglouTavlarides': 'Coulaloglou-Tavlarides (drops)', 'constant': 'Constant rate'}
BREAKUP = {'none': 'None', 'LehrMilliesMewes': 'Lehr-Millies-Mewes', 'LuoSvendsen': 'Luo-Svendsen'}


def size_section(ctx, ps):
    out = []
    for p in ps:
        path = 'phases.%s.' % p.id
        if not needs_size(ctx, p, ps) or p['size'] not in ('IATE', 'population'):
            continue
        out += [head(p.name), _f(path + 'dMin', 'Minimum diameter', 'number', p['dMin'], unit='m', min=0),
                _f(path + 'dMax', 'Maximum diameter', 'number', p['dMax'], unit='m', min=0)]
        if p['size'] == 'IATE':
            out += [_f(path + 'wakeC', 'Wake entrainment coalescence', 'number', p['wakeC'], min=0), _f(path + 'randomC', 'Random collision coalescence', 'number', p['randomC'], min=0),
                    _f(path + 'breakupC', 'Turbulent breakup', 'number', p['breakupC'], min=0, help='Requires a turbulence model in the continuous phase.')]
            continue
        sizes = group_sizes(p)
        out += [_f(path + 'groups', 'Number of size classes', 'number', p['groups'], integer=True, min=2, max=60,
                   help='One transport equation per size class. Typical: 10 to 20.'),
                note('Size class ratio', 'diameter ratio %.3g, volume ratio %.3g between successive classes' % (sizes[1] / sizes[0], (sizes[1] / sizes[0]) ** 3)),
                _f(path + 'spread', 'Initial size distribution width', 'number', p['spread'], min=0,
                   help='0: monodisperse at the specified diameter. Otherwise the standard deviation of a log-normal distribution (typical: 0.3).'),
                _f(path + 'coalescence', 'Coalescence model', 'choice', p['coalescence'], options=options(COALESCENCE))]
        if p['coalescence'] == 'constant':
            out.append(_f(path + 'coalescenceRate', 'Coalescence rate', 'number', p['coalescenceRate'], unit='m3/s', min=0))
        out.append(_f(path + 'breakup', 'Breakup model', 'choice', p['breakup'], options=options(BREAKUP)))
    return out


def sections(ctx, sections):
    v, ps = values(ctx), ctx.phases
    sections[:] = [s for s in sections if s['id'] != 'rotation']        # (a turning frame has not been tried with this solver)
    physics, fluid, initial = S.section(sections, 'physics'), S.section(sections, 'fluid'), S.section(sections, 'initial')
    S.drop_fields(physics, 'physics.turbulence', 'physics.densityLaw', 'physics.transonic')
    physics['fields'] += [
        _f('gravity', 'Gravity', 'vector', v['gravity'], unit='m/s2', help='0 0 -9.81 when z points up.'),
        _f('heat', 'Heat transfer (energy equations)', 'bool', v['heat'],
           help='Off: isothermal phases (bubble columns, fluidised beds and settling without heat transfer); faster and more stable.'),
        head('Preset case')]
    for k, (label, text) in PRESETS.items():
        physics['fields'].append(S._field(None, label, 'info', text, action='px:euler:preset_' + k, actionLabel='Use'))
    fluid.update(title='Phases', fields=phase_section(ctx, ps), plain=True)
    more = [('eulerPairs', 'Interphase forces', pair_section(ctx, ps)), ('eulerTurbulence', 'Phase turbulence models', turbulence_section(ctx, ps)),
            ('eulerGranular', 'Granular stress models', granular_section(ctx, ps)), ('eulerSizes', 'Size distribution: coalescence and breakup', size_section(ctx, ps))]
    more += boiling_sections(ctx, ps)
    after = 'fluid'
    for sid, title, fields in more:
        if fields:
            S.insert_section(sections, after, {'id': sid, 'title': title, 'fields': fields})
            after = sid
    keep = [f for f in initial['fields'] if f.get('path') in ('initial.p', 'initial.U', 'initial.referenceSpeed')]
    for f in keep:
        if f.get('path') == 'initial.U':
            f['label'] = 'Initial velocity of all phases'
        elif f.get('path') == 'initial.p':
            f['label'] = 'Pressure at the outlet or top'
    initial['fields'] = start_fields(ctx, ps) + keep
    S.section(sections, 'numerics')['fields'] = [
        _f('accuracy', 'Accuracy', 'choice', v['accuracy'], options=[['accurate', 'Second order (limited)'], ['robust', 'Robust (first order)']],
           help='The volume fractions are always discretised with second-order schemes.'),
        _f('outer', 'Passes per time step (outer correctors)', 'number', v['outer'], integer=True, min=1,
           help='Outer iterations per time step. The phases are strongly coupled: 3 is typical, 1 often diverges.'),
        _f('correctors', 'Pressure correctors', 'number', v['correctors'], integer=True, min=1),
        _f('nonOrth', 'Non-orthogonal correctors', 'number', v['nonOrth'], integer=True, min=-1, help='-1: automatic, based on mesh non-orthogonality.'),
        _f('subCycles', 'Volume fraction sub-cycles', 'number', v['subCycles'], integer=True, min=1),
        _f('maxDeltaT', 'Maximum time step', 'number', v['maxDeltaT'], unit='s', min=0, help='Upper limit regardless of the Courant number.'),
        _f('faceMomentum', 'Face-based momentum formulation', 'bool', v['faceMomentum'],
           help='Alternative momentum formulation that avoids checkerboarding at steep volume fraction gradients. Recommended for particle beds, where the solids pressure supports their weight.')]
    monitors = S.section(sections, 'monitors')
    # (forces on walls are those of one fluid)
    monitors['fields'] = [f for f in monitors['fields'] if not str(f.get('path', '')).startswith('monitors.force')]
    for f in monitors['fields']:
        if f.get('path') == 'monitors.flowRates':
            f['label'] = 'Mass flow rate of each phase'
        if f.get('type') == 'add':
            f['options'] = [o for o in f['options'] if o[0] != 'force']
    monitors['fields'].append(_f('average', 'Time averaging', 'bool', v['average'],
                                 help='For inherently unsteady flows: the time-averaged volume fraction, velocity and temperature of each phase are saved in addition to the instantaneous results.'))
    if v['average']:
        monitors['fields'].append(_f('averageFrom', 'Averaging start time', 'number', v['averageFrom'], unit='s', min=0, help='Exclude the initial transient.'))
    monitors['fields'].append(note('Volume fraction of each phase', 'the volume average over the vessel (hold-up) is recorded every time step'))


def monitor_fields(ctx, kind, options):
    out = [['p', 'Pressure']] + [['alpha.' + p.name, 'Volume fraction of ' + p.name] for p in ctx.phases]
    for p in ctx.phases:
        if values(ctx)['heat']:
            out.append(['T.' + p.name, 'Temperature of ' + p.name])
        if kind == 'probe' and not p['still']:
            out.append(['U.' + p.name, 'Velocity of ' + p.name])
        if p.granular:
            out.append(['Theta.' + p.name, 'Granular temperature of ' + p.name])
    return out


def results(ctx):
    out = {'p_rgh': ('Pressure minus hydrostatic head (p_rgh)', 'Pa')}
    for p in ctx.phases:
        n = p.name
        out['alpha.' + n] = ('Volume fraction of ' + n, '-')
        if not p['still']:
            out['U.' + n] = ('Velocity of ' + n, 'm/s')
        out['T.' + n] = ('Temperature of ' + n, 'K')
        out['d.' + n] = ('Diameter of ' + n, 'm')
        if values(ctx)['average']:
            out['alphaMean.' + n], out['UMean.' + n] = ('Mean volume fraction of %s' % n, '-'), ('Mean velocity of %s' % n, 'm/s')
            out['pMean'] = ('Mean pressure', 'Pa')
            out['TMean.' + n] = ('Mean temperature of %s' % n, 'K')
        out['rho.' + n] = ('Density of ' + n, 'kg/m3')
        if p.rans:
            own = {'k.' + n: ('Turbulent kinetic energy of ' + n, 'm2/s2'), 'epsilon.' + n: ('Turbulent dissipation rate of ' + n, 'm2/s3'),
                   'omega.' + n: ('Specific dissipation rate of ' + n, '1/s')}
            out.update({f: name for f, name in own.items() if f in ctx.fields})
            out['nut.' + n] = ('Eddy viscosity of ' + n, 'm2/s')
        if p.granular:
            out['Theta.' + n] = ('Granular temperature of ' + n + '', 'm2/s2')
        if p['size'] == 'IATE':
            out['kappai.' + n] = ('Interfacial curvature (kappai) of ' + n, '1/m')
        if population(p):
            for i, d in enumerate(group_sizes(p)):
                out['f%d.%s' % (i, n)] = ('Size fraction of %.3g mm in %s' % (1000 * d, n), '-')
    if any(p['turbulence'] == 'mixtureKEpsilon' for p in ctx.phases):
        out.update({'km': ('Turbulent kinetic energy of the mixture', 'm2/s2'), 'epsilonm': ('Turbulent dissipation rate of the mixture', 'm2/s3')})
    return out


def snapshot(ctx):
    return VESSEL.upright_cut(ctx)


# ---------------------------------------------------------------- problems --
def problems(ctx, roles, add):
    v, ps = values(ctx), ctx.phases
    where = 'px.euler.phases.'
    if len(ps) < 2:
        add('error', 'px.euler.phases', 'at least two phases are required (Phases)')
        return
    if not any(p['kind'] != 'solid' for p in ps):
        add('error', 'px.euler.phases', 'particles require a surrounding gas or liquid phase')
        return
    if v['fill'] == 'level':
        VESSEL.level_warning(ctx, float(v['level']), 'px.euler.level', add)
    names = [p.name for p in ps]
    for p in ps:
        if not re.match(r'^[A-Za-z][A-Za-z0-9]*$', p.name) or names.count(p.name) > 1:
            add('error', where + p.id + '.name', 'phase %s: the name must be unique and contain only letters and digits' % p.name)
        if needs_size(ctx, p, ps) and float(p['d']) <= 0:
            add('error', where + p.id + '.d', '%s: the diameter must be above zero' % p.name)
        if float(p['rho'] if p['law'] != 'perfectGas' else p['W']) <= 0 or (p['kind'] != 'solid' and float(p['mu']) <= 0) or float(p['Cp']) <= 0:
            add('error', where + p.id + '.rho', '%s: density, viscosity and specific heat must be above zero' % p.name)
        if p['law'] == 'perfectGas' and float(p['W']) > 0 and float(p['Cp']) <= GAS_CONSTANT / float(p['W']):
            add('error', where + p.id + '.Cp', '%s: the specific heat must exceed the gas constant, %.0f J/(kg K)' % (p.name, GAS_CONSTANT / float(p['W'])))
        if p.granular and p['friction'] == 'Schaeffer' and float(p['alpha']) > float(p['alphaFriction']) + 0.005:
            add('risk', where + p.id + '.friction', '%s: the initial volume fraction (%g) exceeds the friction packing limit (%g): this friction model then produces pressures of up to 1e11 Pa and the run fails immediately. Raise the friction packing limit, or select Johnson-Jackson.'
                % (p.name, float(p['alpha']), float(p['alphaFriction'])))
        if p['size'] in ('IATE', 'population') and needs_size(ctx, p, ps):
            if not 0 < float(p['dMin']) < float(p['dMax']):
                add('error', where + p.id + '.dMin', '%s: the smallest diameter must be below the largest, and above zero' % p.name)
            elif not float(p['dMin']) <= float(p['d']) <= float(p['dMax']):
                add('warning', where + p.id + '.d', '%s: the initial diameter lies outside the range of size classes' % p.name)
        for key, w in (('alpha', 'below the level'), ('alphaAbove', 'above the level')):
            if (key == 'alpha' or v['fill'] == 'level') and p['kind'] == 'solid' and float(p[key]) > float(p['alphaMax']):
                add('error', where + '%s.%s' % (p.id, key), '%s: the volume fraction %s exceeds the maximum packing fraction (%g)' % (p.name, w if v['fill'] == 'level' else 'initially', float(p['alphaMax'])))
    for key, w in (('alpha', 'below the level' if v['fill'] == 'level' else 'initially'), ('alphaAbove', 'above the level')):
        if key == 'alphaAbove' and v['fill'] != 'level':
            continue
        total = sum(float(p[key]) for p in ps)
        if abs(total - 1) > 1e-6:
            add('error', where + ps[0].id + '.' + key, 'the initial volume fractions %s sum to %.4g, not 1' % (w, total))
    if S.mag(v['gravity']) == 0 and not any(population(p) for p in ps):
        add('warning', 'px.euler.gravity', 'gravity is zero: there is no buoyancy or settling')
    c = carrier(ctx, ps)
    for p in ps:
        if p['turbulence'] == 'LaheyKEpsilon' and (len(ps) != 2 or any(q['kind'] == 'gas' and not q.rans for q in ps)):
            add('error', where + p.id + '.turbulence', '%s: the Lahey model requires exactly one gas phase with its own turbulence model (k-epsilon coupled to the liquid phase)' % p.name)
        if p['turbulence'] == 'mixtureKEpsilon' and any(q['kind'] != 'solid' and q['turbulence'] != 'mixtureKEpsilon' for q in ps):
            add('error', where + p.id + '.turbulence', 'mixture k-epsilon applies to all fluids together: select it for each of them')
        if population(p) and needs_size(ctx, p, ps) and c is None and not any(q['kind'] == 'liquid' and q.id != p.id for q in ps):
            add('error', where + p.id + '.size', '%s: a population balance requires a single continuous phase' % p.name)
        if population(p) and p['breakup'] not in ('none',) and not any(q.rans for q in ps if q.id != p.id):
            add('warning', where + p.id + '.breakup', '%s: the breakup models require turbulence in the continuous phase; without a turbulence model there is no breakup' % p.name)
    for q in pairs(ctx, ps):
        if q['dispersion'] != 'none' and not q.b.rans:
            add('warning', 'px.euler.pairs.%s.dispersion' % q.id, 'turbulent dispersion of %s requires a turbulence model in %s' % (q.a.name, q.b.name))
        if q.fluid and float(q['sigma']) <= 0:
            add('error', 'px.euler.pairs.%s.sigma' % q.id, '%s and %s: the surface tension must be above zero' % (q.a.name, q.b.name))
    for q in ctx.patches:
        role = roles[q['name']]
        if role not in ('phaseInlet', 'sparger', 'phaseOutlet', 'degassing'):
            continue
        b = S.bvalues(ctx, q)
        if role == 'phaseInlet':
            total = sum(inlet_phase(ctx, b, p)[0] for p in ps)
            if abs(total - 1) > 1e-6:
                add('error', 'boundaries.%s.share_%s' % (q['name'], ps[0].id), '%s: the inlet volume fractions sum to %.4g, not 1' % (q['name'], total))
        if role in ('phaseInlet', 'sparger') and not any(inlet_phase(ctx, b, p)[2] for p in ps):
            add('warning', 'boundaries.' + q['name'], '%s: the inflow is zero (velocity or flow rate 0)' % q['name'])
        out = S.bvalues(ctx, q).get('p') if role in ('phaseOutlet', 'degassing') else None
        if out is not None and abs(float(out) - float(ctx.m['initial']['p'])) > 0.2 * float(ctx.m['initial']['p']):
            add('warning', 'boundaries.%s.p' % q['name'], '%s: the pressure here (%g Pa) differs strongly from the initial pressure (%g Pa): this causes a strong initial pressure transient' % (
                q['name'], float(out), float(ctx.m['initial']['p'])))
        if role == 'degassing' and not any(p['kind'] == 'gas' for p in ps):
            add('error', 'boundaries.' + q['name'], '%s: a degassing outlet requires a gas phase' % q['name'])
        elif role == 'degassing' and any(p['kind'] == 'liquid' for p in ps) and (
                VESSEL.full(ctx, float(v['level'])) if v['fill'] == 'level' else sum(float(p['alpha']) for p in ps if p['kind'] == 'gas') < 0.2):
            # (seen: 4 % bubbles, and 4 % of the water gone without having left through any boundary)
            add('risk', 'boundaries.%s.role' % q['name'], '%s: the vessel is initially full and a degassing outlet lets no liquid out: as gas accumulates, an equal volume of liquid is lost (mass conservation error). Leave a gas space above the level, or use "Outlet / open top"'
                '' % q['name'])
    if any(r in ('phaseInlet', 'sparger') for r in roles.values()) and not ctx.fixes_pressure():
        add('error', 'boundaries', 'there is an inlet but no outlet: set one boundary to outlet or open top')
    boiling_problems(ctx, roles, add)


# ---------------------------------------------- boiling, condensation, evaporation --
# Heat makes vapour in two places: at the surface of the bubbles that are there (heatTransferLimitedPhaseChange), and at a
# hot wall (wallBoiling: the wall's heat goes into liquid, into stirring by departing bubbles and into vapour).
CHANGE = {'none': 'None', 'bulk': 'Interfacial evaporation and condensation', 'wall': 'Interfacial phase change and wall boiling'}
SATURATION = {'constant': 'Constant', 'antoine': 'Antoine equation', 'r12': 'Refrigerant R12 (table)'}
PARTITION = {'Lavieville': 'Lavieville', 'phaseFraction': 'Liquid volume fraction', 'cosine': 'Cosine between two volume fractions', 'linear': 'Linear between two volume fractions'}
SITES = {'LemmertChawla': 'Lemmert-Chawla', 'KocamustafaogullariIshii': 'Kocamustafaogullari-Ishii'}
DEPARTURE = {'TolubinskiKostanchuk': 'Tolubinski-Kostanchuk', 'KocamustafaogullariIshii': 'Kocamustafaogullari-Ishii'}
FREQUENCY = {'KocamustafaogullariIshii': 'Kocamustafaogullari-Ishii', 'Cole': 'Cole'}
MODELS = 'libs            ("libmultiphaseEulerFvModels.so");'
R12 = '$FOAM_TUTORIALS/resources/thermoData/wallBoiling-'
R12_RANGE = ((2.2e6, 3.2e6), (325.0, 425.0))              # what the tables cover: pressure (Pa), temperature (K)


def boils(ctx):
    """(liquid, vapour) of a set-up with phase change, else None."""
    if values(ctx)['change'] == 'none':
        return None
    liquid = next((p for p in ctx.phases if p['kind'] == 'liquid'), None)
    vapour = next((p for p in ctx.phases if p['kind'] == 'gas'), None)
    return (liquid, vapour) if liquid is not None and vapour is not None else None


def saturation(ctx):
    v = values(ctx)
    if v['saturation'] == 'r12':
        table = {'type': 'table', 'format': 'csv', 'nHeaderLine': 1, 'units': S.Raw('units           ([MPa] [K]);'),
                 'columns': S.Raw('columns         (1 0);'), 'mergeSeparators': False, 'file': '"%ssaturation.csv"' % R12}
        if not v14():
            table.update(outOfBounds='clamp', interpolationScheme='linear')
        return {'type': 'function1', 'function': table}
    if v['saturation'] == 'antoine':
        return {'type': 'Antoine', 'A': float(v['antoineA']), 'B': float(v['antoineB']), 'C': float(v['antoineC'])}
    return {'type': 'constant', 'value': float(v['Tsat'])}


def boiling_temperature(ctx, p=None):
    v = values(ctx)
    p = float(ctx.m['initial']['p']) if p is None else p
    if v['saturation'] == 'constant':
        return float(v['Tsat'])
    if v['saturation'] == 'antoine' and p > 0:
        x = math.log(p) - float(v['antoineA'])
        return float(v['antoineB']) / x - float(v['antoineC']) if x else None
    return None


def fv_models(ctx):
    pair, v, out = boils(ctx), values(ctx), {}
    if pair is None:
        return out
    lib = S.Raw(MODELS)
    for p in ctx.phases:
        if p.rans and p['turbulence'] != 'mixtureKEpsilon':
            # (where a phase is nearly gone its turbulence is taken from the other: else it runs away)
            out['steadyTurbulence_' + p.name] = {'type': 'phaseTurbulenceStabilisation', 'libs': lib, 'phase': p.name, 'alphaInversion': 0.1}
    names = S.Raw('phases          (%s %s);' % (pair[0].name, pair[1].name))
    out['heatTransferLimitedPhaseChange'] = {'type': 'heatTransferLimitedPhaseChange', 'libs': lib, 'phases': names, 'energySemiImplicit': True,
                                             'pressureImplicit': True, 'saturationTemperature': saturation(ctx)}
    if v['change'] == 'wall':
        shares = {'alphaLiquid0': float(v['alphaLiquid0']), 'alphaLiquid1': float(v['alphaLiquid1'])}
        out['wallBoiling'] = {
            'type': 'wallBoiling', 'libs': lib, 'phases': names, 'energySemiImplicit': False, 'saturationTemperature': saturation(ctx),
            'partitioningModel': dict({'type': v['partition']}, **{'Lavieville': {'alphaCrit': float(v['alphaCrit'])}, 'phaseFraction': {}}.get(v['partition'], shares)),
            'nucleationSiteModel': dict({'type': v['sites'], 'Cn': float(v['sitesC'])}, **({'NRef': float(v['NRef']), 'deltaTRef': float(v['deltaTRef'])} if v['sites'] == 'LemmertChawla' else {})),
            'departureDiameterModel': dict({'type': v['departure']}, **({'dRef': float(v['dDeparture']), 'dMax': 0.0014, 'dMin': 1e-6} if v['departure'] == 'TolubinskiKostanchuk'
                                                                        else {'phi': float(v['contactAngle'])})),
            'departureFrequencyModel': dict({'type': v['frequency']}, **({'Cf': 1.18} if v['frequency'] == 'KocamustafaogullariIshii' else {}))}
    return out


def growth_sources(ctx, base):
    """What the vapour that is made does to the size of the bubbles (the sources of kappai and of the size groups)."""
    if boils(ctx) is None:
        return None
    if base == 'kappai':
        a, b = 'interfacialGrowthInterfacialCurvature', 'nucleationInterfacialCurvature'
    elif re.match(r'^f(\d+|Default)$', base):
        a, b = ('interfacialGrowthGroupFraction', 'nucleationGroupFraction') if v14() else ('interfacialGrowthSizeGroup', 'nucleationSizeGroup')
    else:
        return None
    out = {'heatTransferLimitedPhaseChange': {'type': a}}
    if values(ctx)['change'] == 'wall':
        out['wallBoiling'] = {'type': b, 'libs': S.Raw(MODELS)}
    return out


def boiling_sections(ctx, ps):
    v = values(ctx)
    if not any(p['kind'] == 'gas' for p in ps) or not any(p['kind'] == 'liquid' for p in ps):
        return []
    out = [_f('change', 'Phase change', 'choice', v['change'], options=options(CHANGE),
              help='Mass transfer between the first liquid and the first gas phase. Requires heat transfer (Physics). Wall boiling: specify a heat flux or temperature on a wall.'
                   '')]
    if v['change'] == 'none':
        return [('eulerChange', 'Boiling and condensation', out)]
    r12 = any(p['law'] == 'r12' for p in ps)
    out.append(_f('saturation', 'Saturation temperature model', 'choice', v['saturation'], options=options(SATURATION)))
    if v['saturation'] == 'constant':
        out.append(_f('Tsat', 'Saturation temperature', 'number', v['Tsat'], unit='K', min=0, help='At the operating pressure. Water at 101325 Pa: 373.15.'))
    elif v['saturation'] == 'antoine':
        out += [_f('antoineA', 'Antoine A', 'number', v['antoineA'], help='ln p = A + B / (C + T), p in Pa, T in K. The defaults are for water.'),
                _f('antoineB', 'Antoine B', 'number', v['antoineB']), _f('antoineC', 'Antoine C', 'number', v['antoineC'])]
        t = boiling_temperature(ctx)
        if t:
            out.append(note('At the initial pressure', '%.1f K' % t))
    if not r12:
        out.append(_f('latent', 'Latent heat of vaporisation', 'number', v['latent'], unit='J/kg', min=0, help='Water at 100 C: 2257000.'))
    if v['change'] == 'wall':
        out += [head('Wall boiling'),
                _f('partition', 'Wall partitioning model (wetted fraction)', 'choice', v['partition'], options=options(PARTITION))]
        if v['partition'] == 'Lavieville':
            out.append(_f('alphaCrit', 'Critical vapour volume fraction (dry-out)', 'number', v['alphaCrit'], min=0, max=1))
        elif v['partition'] in ('cosine', 'linear'):
            out += [_f('alphaLiquid0', 'Fully dry below liquid volume fraction', 'number', v['alphaLiquid0'], min=0, max=1),
                    _f('alphaLiquid1', 'Fully wetted above liquid volume fraction', 'number', v['alphaLiquid1'], min=0, max=1)]
        out += [_f('sites', 'Nucleation site density model', 'choice', v['sites'], options=options(SITES)),
                _f('sitesC', 'Model coefficient', 'number', v['sitesC'], min=0)]
        if v['sites'] == 'LemmertChawla':
            out += [_f('NRef', 'Reference nucleation site density', 'number', v['NRef'], unit='1/m2', min=0),
                    _f('deltaTRef', 'Reference wall superheat', 'number', v['deltaTRef'], unit='K', min=0)]
        out.append(_f('departure', 'Bubble departure diameter model', 'choice', v['departure'], options=options(DEPARTURE)))
        if v['departure'] == 'TolubinskiKostanchuk':
            out.append(_f('dDeparture', 'Reference departure diameter', 'number', v['dDeparture'], unit='m', min=0, help='Water: 0.0006.'))
        else:
            out.append(_f('contactAngle', 'Contact angle', 'number', v['contactAngle'], unit='deg', min=0))
        out.append(_f('frequency', 'Bubble departure frequency model', 'choice', v['frequency'], options=options(FREQUENCY)))
    return [('eulerChange', 'Boiling and condensation', out)]


def boiling_problems(ctx, roles, add):
    v = values(ctx)
    if v['change'] == 'none':
        return
    pair = boils(ctx)
    if pair is None:
        add('error', 'px.euler.change', 'boiling and condensation require a liquid and a gas phase')
        return
    if not v['heat']:
        add('error', 'px.euler.heat', 'boiling and condensation require heat transfer: enable "Heat transfer (energy equations)" (Physics)')
    if v['saturation'] == 'r12' and pair[0]['law'] != 'r12':
        add('warning', 'px.euler.saturation', 'the saturation temperature is set for R12 but the liquid is a different fluid')
    if v['change'] == 'wall':
        if not pair[0].rans:
            add('error', 'px.euler.phases.%s.turbulence' % pair[0].id, 'wall boiling requires a turbulence model in the liquid: select a turbulence model for ' + pair[0].name)
        hot = [q for q in ctx.patches if roles[q['name']] == 'wall' and S.bvalues(ctx, q).get('thermal', 'adiabatic') != 'adiabatic']
        if not hot:
            add('warning', 'boundaries', 'wall boiling is enabled but no wall is heated')
    if not pair[1]['alpha'] and carrier(ctx, ctx.phases) is None:
        add('warning', 'px.euler.carrier', 'pipe boiling is most robust with the liquid as the continuous phase everywhere (Interphase forces)')


def boiling_preset(model, v):
    """multiphaseEuler/wallBoilingIATE: refrigerant R12 at 26 bar in an upright pipe (the DEBORA tests)."""
    k = 0.01
    v['phases'] = {'r1': new_phase('gas', 'gas', 'r12', size='IATE', d=4.5e-4, dMin=1e-4, dMax=1e-2, alpha=0.0, alphaAbove=0.0, T=341.65,
                                   turbulence='kOmegaSST', k=k),
                   'r2': new_phase('liquid', 'liquid', 'r12', alpha=1.0, alphaAbove=1.0, T=341.67, turbulence='kOmegaSSTSato', k=k)}
    v['pairs'] = {'r1_r2': {'drag': 'IshiiZuber', 'virtualMass': True, 'lift': 'Tomiyama', 'liftDamping': 2e-4, 'wallForce': 'Antal',
                            'dispersion': 'LopezDeBertodano', 'Ctd': 1.0, 'sigma': 0.00176574}}
    v.update(fill='uniform', heat=True, carrier='r2', change='wall', saturation='r12', partition='Lavieville', alphaCrit=0.2, sites='LemmertChawla', sitesC=1.0,
             NRef=3e7, deltaTRef=10.0, departure='TolubinskiKostanchuk', dDeparture=2.4e-4, outer=1, correctors=1, subCycles=1, maxDeltaT=1e-3)
    model['initial']['p'] = 2.62e6
    model['run'].update(maxCo=0.5, deltaT=1e-4, endTime=4.0, writeInterval=0.5)
