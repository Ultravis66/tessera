# SPDX-License-Identifier: GPL-3.0-or-later
"""What a person adds to a case beyond the form: any model, condition, function object, scheme or setting of OpenFOAM.

The model of the case (system/solverSetup.json) keeps them in the list 'extras'. setup.generate() makes the files of the
form as always; merge() at its end puts the extras into them. An extra wins over the form (overrides() names the inputs of
the form it touches). Kinds of extra, each with an id and 'on':

    {"table": "fvModel", "name": "heatSource", "entry": "heater", "values": {"cellZone": "heater", "Q": "100"}}
        a model of the catalogue, by its keywords; or with "text" (the dictionary's inside) in place of "values"
    {"table": "fvPatchField", "name": "externalTemperature", "field": "T", "patch": "wall", "values": {...}}
        a condition for one field on one patch
    {"file": "system/fvSolution", "path": ["solvers", "p", "relTol"], "value": "0.05"}      one setting anywhere
    {"file": "constant/fvModels", "path": [], "text": "..."}                    entries as text, put into a dictionary
    {"vary": "boundaries.inlet.speed", "time": {...}, "space": {...}}  a value of the form that varies in time or space
    {"start": "shape", "shape": {...}, "set": {"T": "350"}} and {"start": "formula", "field": "T", "text": "300 + 10*x"}

The catalogue (catalogue/13.json.gz and 14.json.gz, made by make_catalogue.py and try_models.py) says what there is, what
each needs and which solver it fits; it is read here and needs no OpenFOAM sources.
"""
import copy
import difflib
import functools
import gzip
import json
import math
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'schema'))
import foamtext as FT  # noqa: E402


class ExtrasError(Exception):
    pass


# Where a model of each table goes: file, the dictionary in it (%s the entry's name), how the model is named there, and
# what it is called on the page. named: the person gives the entry a name.
PLACES = {
    'fvModel': dict(file='constant/fvModels', path='%s', key='type', named=True, label='Source term or physical model'),
    'fvConstraint': dict(file='system/fvConstraints', path='%s', key='type', named=True, label='Limit or constraint'),
    'functionObject': dict(file='system/controlDict', path='functions/%s', key='type', named=True, label='Function object (run-time post-processing)'),
    'fvPatchField': dict(file='0/<field>', path='boundaryField/<patch>', key='type', label='Boundary condition'),
    'fvFieldSource': dict(file='0/<field>', path='sources/%s', key='type', named=True, label='Field value of a source'),
    'RAS': dict(file='constant/momentumTransport', path='RAS', key='model', label='Turbulence model (RANS)'),
    'LES': dict(file='constant/momentumTransport', path='LES', key='model', label='Turbulence model (LES, DES)'),
    'laminar': dict(file='constant/momentumTransport', path='laminar', key='model', label='Laminar stress model'),
    'generalisedNewtonianViscosityModel': dict(file='constant/momentumTransport', path='laminar', key='viscosityModel', label='Shear-rate-dependent (non-Newtonian) viscosity'),
    'RASThermophysicalTransport': dict(file='constant/thermophysicalTransport', path='RAS', key='model', label='Turbulent heat transport (RANS)'),
    'LESThermophysicalTransport': dict(file='constant/thermophysicalTransport', path='LES', key='model', label='Turbulent heat transport (LES)'),
    'laminarThermophysicalTransport': dict(file='constant/thermophysicalTransport', path='laminar', key='model', label='Laminar heat transport'),
    'zoneGenerator': dict(file='constant/zonesGenerator', path='%s', key='type', named=True, label='Cell, face or point zone'),
    'fvMeshMover': dict(file='constant/dynamicMeshDict', path='mover', key='type', label='Mesh motion'),
    'fvMeshTopoChanger': dict(file='constant/dynamicMeshDict', path='topoChanger', key='type', label='Mesh topology change during the run'),
    'fvMeshDistributor': dict(file='constant/dynamicMeshDict', path='distributor', key='type', label='Dynamic load balancing'),
    'radiationModel': dict(file='constant/radiationProperties', path='', key='radiationModel', label='Radiation model', also={'constant/fvModels': 'radiation { type radiation; libs ("libradiationModels.so"); }'}),
    'decompositionMethod': dict(file='system/decomposeParDict', path='', key='method', label='Domain decomposition method'),
    'linearSolver': dict(file='system/fvSolution', path='solvers/%s', key='solver', named=True, entry='p', label='Linear solver'),
    'ddtScheme': dict(file='system/fvSchemes', path='ddtSchemes', key=None, scheme=True, entry='default', label='Time scheme'),
    'gradScheme': dict(file='system/fvSchemes', path='gradSchemes', key=None, scheme=True, entry='default', label='Gradient scheme'),
    'surfaceInterpolationScheme': dict(file='system/fvSchemes', path='divSchemes', key=None, scheme=True, entry='div(phi,U)', before='Gauss ', label='Convection scheme'),
    'laplacianScheme': dict(file='system/fvSchemes', path='laplacianSchemes', key=None, scheme=True, entry='default', label='Diffusion scheme'),
    'snGradScheme': dict(file='system/fvSchemes', path='snGradSchemes', key=None, scheme=True, entry='default', label='Face-normal gradient scheme'),
}
# words every entry of a table may have beside its own
GENERAL = {'fvModel': 'type libs', 'fvConstraint': 'type libs', 'fvPatchField': 'type libs patchType value', 'fvFieldSource': 'type libs',
           'functionObject': 'type libs enabled region writeControl writeInterval executeControl executeInterval timeStart timeEnd startTime endTime executeAtStart log useNamePrefix writeFrequency select',
           'RAS': 'model turbulence printCoeffs viscosityModel libs', 'LES': 'model turbulence printCoeffs viscosityModel delta libs', 'laminar': 'model printCoeffs viscosityModel libs',
           'zoneGenerator': 'type zoneType name moveUpdate', 'linearSolver': 'solver preconditioner smoother tolerance relTol maxIter minIter nSweeps log'}
WHEN = [  # when a function object works and writes: on every one, read by OpenFOAM's own frame around them
    dict(name='writeControl', type='word', options=['writeTime', 'timeStep', 'runTime', 'adjustableRunTime', 'onEnd', 'none'], default='timeStep', required='no',
         help='Write control: writeTime with the saved results, timeStep every so many steps, runTime every so many seconds'),
    dict(name='writeInterval', type='scalar', default='1', required='no', help='Write interval in steps (timeStep) or seconds (runTime)'),
    dict(name='executeControl', type='word', options=['timeStep', 'writeTime', 'runTime', 'adjustableRunTime', 'onEnd', 'none'], default='timeStep', required='no', help='Execution control, with the same options'),
    dict(name='executeInterval', type='scalar', default='1', required='no', help='Execution interval in steps or seconds'),
    dict(name='startTime', type='scalar', required='no', unit='s', help='Start time'), dict(name='endTime', type='scalar', required='no', unit='s', help='End time'),
    dict(name='region', type='word', required='no', help='Mesh region it applies to, in a case with solid regions'),
]
# those that write a line of numbers each step; the others write whole fields and do so with the results
HISTORY = re.compile(r'probes|residuals|^forces|forceCoeffs|FieldValue|[fF]lowRate|pressureDifference|cellM|patch(Average|Flow)|time|Time|sixDoF|rigidBody|interfaceHeight|stopAt|abort|log|Courant|specieReaction', re.I)
# tables whose New opens the libraries named in the model's own dictionary (src: fvMeshMoverNew.C, fvMeshTopoChangerNew.C, fvMeshDistributorNew.C,
# fvFieldSource.C, zoneGenerator.C, RASModel.C, LESModel.C, laminarModel.C): said there when no solver has the library
LOADS = {'fvMeshMover', 'fvMeshTopoChanger', 'fvMeshDistributor', 'fvFieldSource', 'zoneGenerator', 'RAS', 'LES', 'laminar'}
STANDARD_LIBS = {'libOpenFOAM.so', 'libfiniteVolume.so', 'libmeshTools.so', None, ''}
NEW_FIELDS = {  # a field a model needs that the form does not make: class, dimensions, start value, wall
    'R': ('volSymmTensorField', '[0 2 -2 0 0 0 0]', 'k', 'type            kqRWallFunction;'), 'sigma': ('volSymmTensorField', '[0 2 -2 0 0 0 0]', '(0 0 0 0 0 0)', None),
    'B': ('volSymmTensorField', '[0 2 -2 0 0 0 0]', 'k', None), 'A': ('volSymmTensorField', '[0 0 0 0 0 0 0]', '(1 0 0 1 0 1)', None),
    'v2': ('volScalarField', '[0 2 -2 0 0 0 0]', 'v2', 'type            v2WallFunction;'), 'f': ('volScalarField', '[0 0 -1 0 0 0 0]', '0.1', 'type            fWallFunction;'),
    'k': ('volScalarField', '[0 2 -2 0 0 0 0]', 'k', 'type            kqRWallFunction;'), 'epsilon': ('volScalarField', '[0 2 -3 0 0 0 0]', 'epsilon', 'type            epsilonWallFunction;'),
    'omega': ('volScalarField', '[0 0 -1 0 0 0 0]', 'omega', 'type            omegaWallFunction;'), 'nuTilda': ('volScalarField', '[0 2 -1 0 0 0 0]', 'nuTilda', 'type            fixedValue;'),
    'kt': ('volScalarField', '[0 2 -2 0 0 0 0]', 'k', 'type            fixedValue;'), 'kl': ('volScalarField', '[0 2 -2 0 0 0 0]', '0', 'type            fixedValue;'),
    'gammaInt': ('volScalarField', '[0 0 0 0 0 0 0]', '1', None), 'ReThetat': ('volScalarField', '[0 0 0 0 0 0 0]', '200', None),
    'flm': ('volScalarField', '[0 4 -4 0 0 0 0]', '1e-6', None), 'fmm': ('volScalarField', '[0 4 -4 0 0 0 0]', '1e-5', None),
    's': ('volScalarField', '[0 0 0 0 0 0 0]', '0', None), 'lambda': ('volScalarField', '[0 0 0 0 0 0 0]', '0', None),
}
# short names a person uses for things OpenFOAM calls otherwise: searched too
WORDS = {
    'porous porosity screen filter radiator': 'porosityForce', 'pump body force pressure gradient channel periodic drive': 'meanVelocityForce', 'heater heat power source': 'heatSource',
    'fan actuator disc disk propeller': 'actuationDisk radialActuationDisk rotorDisk fanPressure fanPressureJump', 'gravity buoyancy': 'buoyancyForce buoyancyEnergy',
    'mean average averaging statistics': 'fieldAverage', 'probe point monitor': 'probes', 'line profile sample': 'sets', 'plane slice surface cut': 'surfaces cutPlaneSurface',
    'dye tracer passive scalar concentration': 'scalarTransport', 'residence time': 'age', 'pmv ppd thermal comfort': 'comfort', 'drag lift coefficient': 'forceCoeffs forces',
    'wall shear stress skin friction': 'wallShearStress', 'heat flux nusselt': 'wallHeatFlux wallHeatTransferCoeff', 'vortex vorticity q criterion lambda2': 'Q Lambda2 vorticity',
    'convection heat loss ambient external wall': 'externalTemperature', 'limit temperature clip': 'limitTemperature', 'limit velocity': 'limitMag', 'fixed temperature zone': 'fixedTemperature',
    'wind atmospheric boundary layer': 'atmosphericBoundaryLayerVelocity', 'pulsating oscillating sinusoidal': 'uniformFixedValue', 'turbulent inlet fluctuations les': 'turbulentInlet turbulentDigitalFilterInlet',
    'non newtonian blood polymer': 'powerLaw CrossPowerLaw BirdCarreau HerschelBulkley Casson', 'sponge damping zone': 'verticalDamping isotropicDamping', 'coriolis rotating': 'rotorDisk',
    'crank nicolson second order time': 'CrankNicolson backward', 'refine adaptive mesh amr': 'refiner', 'phase change melting solidification': 'solidificationMelting solidification',
}


# --------------------------------------------------------------- catalogue --
@functools.lru_cache(maxsize=2)
def catalogue(version):
    f = HERE / 'catalogue' / ('%s.json.gz' % version)
    if not f.exists():
        raise ExtrasError('there is no catalogue for OpenFOAM %s' % version)
    with gzip.open(f, 'rt') as g:
        c = json.load(g)
    c['index'] = {(t, e['name']): e for t, T in c['tables'].items() for e in T['entries']}
    used = {}                                        # which models have a table's models inside them
    for (t, n), e in c['index'].items():
        for k in e['keywords']:
            if k.get('type') == 'model':
                used.setdefault(k.get('table'), []).append('%s %s' % (t, n))
    c['usedIn'] = used
    words = {}
    for w, names in WORDS.items():
        for n in names.split():
            words[n] = words.get(n, '') + ' ' + w
    c['words'] = words
    return c


def version():
    import setup
    return str(setup.openfoam_version()).split('.')[0]


def lookup(cat, table, name):
    e = cat['index'].get((table, name))
    if e is None:
        raise ExtrasError('OpenFOAM %s has no %s "%s"' % (cat['openfoam'], table, name))
    return e


def fits(e, solver):
    """Does a model fit the solver? Function objects and conditions are loaded by their own library: they fit all but those
    made for one solver."""
    s = e.get('solvers')
    if e['table'] in ('functionObject', 'fvPatchField') or not s or s == 'all':
        return True
    return solver in s


def ctx_solver(ctx):
    return getattr(ctx, 'solver', '')


def search(q, table='', ctx=None, fit=False, limit=60):
    """The models whose name, description or keywords hold every word asked for, the likeliest first."""
    cat = catalogue(version())
    words = [w for w in re.split(r'[\s,]+', q.lower()) if w]
    solver = ctx_solver(ctx) if ctx is not None else ''
    hits = []
    for (t, n), e in cat['index'].items():
        if table and t != table:
            continue
        if not table and t == 'Function1' and not words:
            continue
        low, desc = n.lower(), (e.get('description') or '').lower()
        kws = ' '.join(k['name'] for k in e['keywords']).lower()
        extra, label = cat['words'].get(n, '') if t in PLACES else '', (PLACES.get(t) or {}).get('label', '').lower() + ' ' + t.lower()
        score = 0
        for w in words:
            s = 100 if low == w else 60 if low.startswith(w) else 45 if w in low else 65 if re.search(r'\b%s' % re.escape(w), extra) else 12 if re.search(r'\b%s' % re.escape(w), desc) else \
                8 if w in label else 5 if re.search(r'\b%s' % re.escape(w), kws) else 0
            if not s:
                break
            score += s
        else:
            ok = fits(e, solver) if solver else True
            if fit and not ok:
                continue
            score += (25 if t in PLACES else 0) + min(e.get('tutorials') or 0, 50) / 5.0 + (0 if ok else -30)
            hits.append((-score, n.lower(), t, n, e, ok))
    hits.sort(key=lambda h: h[:3])
    out = [{'table': t, 'name': n, 'description': first_sentence(e.get('description')), 'tutorials': e.get('tutorials') or 0, 'fits': ok, 'place': (PLACES.get(t) or {}).get('label') or part_of(cat, t),
            'direct': t in PLACES, 'sure': sure(e)} for _, _, t, n, e, ok in hits[:limit]]
    return {'hits': out, 'count': len(hits), 'tables': tables(cat), 'version': cat['openfoam']}


def sure(e):
    """Are the settings of a model certain: seen to run in OpenFOAM with them, or read by hand in its source?"""
    return ((e.get('tried') or {}).get('state') == 'runs' or bool(e.get('checked'))) and not e.get('unsure') and not unclear(e)


def unclear(e):
    """Settings that OpenFOAM was seen to look for and of which neither the kind nor the meaning is known, and needed
    dictionaries of which nobody can say what has to be in them: a form with those would leave a person guessing."""
    needed = {k.get('within') for k in e['keywords'] if k.get('required') in ('yes', 'one of')}
    inside = {k.get('within') for k in e['keywords']}
    return [k['name'] for k in e['keywords'] if '<' not in k['name'] and (k.get('type') == 'entry' and not k.get('help') and k['name'] not in inside or k.get('required') == 'yes' and (k['name'] in inside - needed or k.get('type') == 'dictionary' and not k.get('help') and k['name'] not in inside))]


def proof(e, version):
    """How the catalogue knows the settings, in a line for the page."""
    t = e.get('tried') or {}
    if t.get('state') == 'runs' and unclear(e):
        return 'Tested in OpenFOAM %s, but it also reads undocumented settings: %s.' % (version, ', '.join(unclear(e)))
    if t.get('state') == 'runs':
        return 'Tested in OpenFOAM %s%s.' % (version, ', with the tutorial ' + t['in'] if t.get('in') else '')
    return 'Settings verified manually against the source code, without a test run.' if e.get('checked') else 'Settings read from the source code, not tested.'


def start_text(e):
    """What stands in the box of a model whose settings are not certain: the example of OpenFOAM, the inside of the dictionary
    of this model; without one its first lines and the settings that were read, as comments."""
    key, head = (PLACES.get(e['table']) or {}).get('key') or 'type', head_of(e)
    ex = e.get('example') or ''

    def look(path):
        for k, kind in FT.keys(ex, path):
            if kind == 'value' and k in (key, 'type', 'model', key + 'Model') and (FT.get(ex, path + [k]) or '').split()[:1] == [e['name']]:
                return path
        for k, kind in FT.keys(ex, path):
            if kind == 'dict':
                p = look(path + [k])
                if p is not None:
                    return p
    try:
        p = look([]) if ex else None
    except Exception:                                # noqa: BLE001  (an example that is not a dictionary)
        p = None
    if p is not None:
        body = (FT.get(ex, p) or '').strip()[1:-1] if p else ex
        lines = [x.rstrip() for x in body.strip('\n').splitlines()]
        n = min([len(x) - len(x.lstrip()) for x in lines if x.strip()] or [0])
        body = '\n'.join(x[n:] for x in lines).strip('\n')
        lib = [h for h in head if h.startswith('libs')]
        return ('\n'.join(lib) + '\n' if lib and not re.search(r'^\s*libs\b', body, re.M) else '') + body
    said = ['// %s%s%s' % ((k['within'] + '/' if k.get('within') else '') + k['name'], ' (needed)' if k.get('required') == 'yes' else '', ': ' + k['help'] if k.get('help') else '') for k in e['keywords'] if k['name'] not in ('type', 'libs')]
    return '\n'.join(head + (['// settings read from the source:'] + said if said else []))


def first_sentence(t):
    t = re.sub(r'\s+', ' ', t or '').strip()
    t = re.sub(r'^This (?:boundary condition|function object|functionObject|patch condition|class|model|fvModel|constraint) (?:provides|supplies|describes|sets|is|calculates) (?:an? |the )?(?=\w)', '', t)
    m = re.match(r'(.{25,}?[.])(?<!e\.g\.)(?<!i\.e\.)(?<! cf\.)(?<!etc\.)(?:\s|$)', t)
    t = re.sub(r'[,;:]?\s*(?:[ei]\.[eg]\.|for example)\s*$', '.', m.group(1) if m else t)
    t = t if len(t) < 230 else t[:220].rsplit(' ', 1)[0] + ' ...'
    return t[:1].upper() + t[1:] if not re.match(r'[a-z]+[A-Z]', t) else t


def part_of(cat, table):
    u = cat['usedIn'].get(table, [])
    return 'part of ' + ', '.join(sorted({x.split(' ')[1] for x in u})[:3]) + (' and others' if len(u) > 3 else '') if u else 'part of another model (%s)' % table


def tables(cat):
    return [{'table': t, 'label': p['label'], 'count': len(cat['tables'][t]['entries'])} for t, p in PLACES.items() if t in cat['tables']]


def kind_of(k):
    """What sort of input a keyword gets on the page."""
    t, n = str(k.get('type') or ''), k['name']
    if k.get('type') == 'model':
        return 'model'
    if k.get('options'):
        return 'choice'
    if t == 'bool':
        return 'bool'
    if t == 'cellZone':
        return 'zone'
    if t in ('patchList',) or n in ('patches',):
        return 'patches'
    if t == 'patch' or n in ('patch', 'neighbourPatch', 'patchName', 'outletPatch') and t in ('word', '', 'entry'):
        return 'patch'
    if t in ('scalar', 'label'):
        return 'number'
    if t in ('vector', 'point'):
        return 'vector'
    if t in ('word',):
        return 'word'
    if t in ('dictionary', 'verbatimString'):
        return 'block'
    return 'text'


def usual(k):
    """The value a new entry starts with: the default, or an honest placeholder of the right kind ('' where the person has
    to say)."""
    if k.get('default') not in (None, ''):
        return str(k['default'])
    return ''


def style_of(e, k):
    """A chosen model with settings of its own: within brackets under the keyword, or a word with <name>Coeffs beside it."""
    ex = e.get('example') or ''
    return 'word' if re.search(r'^\s*%s\s+[\w:]+\s*;' % re.escape(k['name']), ex, re.M) else 'dict' if re.search(r'^\s*%s\s*$' % re.escape(k['name']), ex, re.M) else ''


def describe(table, name, ctx=None):
    """One model for the page: its keywords with the kind of input each gets, the starting text, where it goes."""
    cat = catalogue(version())
    e = lookup(cat, table, name)
    place = PLACES.get(table)
    kws, seen = [], set()
    groups = [sorted({n for alt in g for n in alt}) for g in e.get('oneOf', [])]
    inside = {k['within'] for k in e['keywords'] if k.get('within')}
    for k in e['keywords'] + (WHEN if table == 'functionObject' else []):
        path = (k['within'] + '/' if k.get('within') else '') + k['name']
        if k['name'] in inside and not k.get('within'):      # (a dictionary whose members have inputs of their own)
            continue
        if path in seen or (not k.get('within') and k['name'] in ('type', 'libs', (place or {}).get('key'))):
            continue
        seen.add(path)
        if '<' in k['name']:                                  # (names the person gives: only as text)
            continue
        q = {'key': path, 'kind': kind_of(k), 'required': k.get('required') or 'no', 'type': k.get('type') or '', 'help': k.get('help') or '', 'unit': {'J/kg': 'm2/s2'}.get(k.get('unit'), k.get('unit') or ''), 'usual': usual(k),
             'note': k.get('defaultNote') or '', 'when': k.get('when') or ''}
        if k.get('type') == 'model':
            T = cat['tables'].get(k.get('table')) or {'entries': []}
            q['table'], q['options'], q['style'] = k.get('table'), [x['name'] for x in T['entries']], style_of(e, k)
        elif k.get('options'):
            q['options'] = k['options']
        q['varies'] = str(k.get('type') or '').startswith('Function1')
        kws.append(q)
    order = {'yes': 0, 'one of': 1, 'sometimes': 2}
    kws.sort(key=lambda q: order.get(q['required'], 3))
    out = {'table': table, 'name': name, 'description': re.sub(r'\s+', ' ', e.get('description') or ''), 'details': e.get('details') or '', 'keywords': kws, 'oneOf': [[' and '.join(a) for a in g] for g in e.get('oneOf', [])],
           'groups': groups, 'example': e.get('example') or '', 'exampleFrom': e.get('exampleFrom') or '', 'tutorials': e.get('tutorials') or 0, 'tutorialCases': e.get('tutorialCases') or [],
           'library': e.get('library') or '', 'place': dict({k: v for k, v in place.items()}, direct=True) if place else {'direct': False, 'label': part_of(cat, table)},
           'head': head_of(e), 'nothing': bool(e.get('noSettings')), 'unknownSettings': not e['keywords'] and not e.get('noSettings'), 'arguments': e.get('argumentsExample'), 'tried': e.get('tried') or {}, 'fields': (e.get('tried') or {}).get('needsFields', [])}
    scheme = bool((place or {}).get('scheme'))
    # a form that asks for the wrong thing is worse than plain text: only what is certain gets one
    out.update(sure=sure(e), proof=proof(e, cat['openfoam']), hint=e.get('hint') or '', argumentsHelp=e.get('argumentsHelp') or '', textOnly=not scheme and (not sure(e) or bool(e.get('asText')) or any('<' in k['name'] and k.get('required') == 'yes' for k in e['keywords'])))
    out['startText'] = start_text(e) if not scheme else ''
    if table == 'fvFieldSource':
        # (OpenFOAM finds the value of a source by the name of that source)
        models = [x['entry'] for x in listed(ctx.m) if x.get('table') == 'fvModel' and x.get('entry')] if ctx is not None else []
        out['place'].update(entry=models[0] if models else '', nameLabel='Source name', nameHelp='Name of the source (fvModel) the value belongs to: OpenFOAM looks it up by this name')
    out['asText'] = [k['help'] for k in e['keywords'] if '<' in k['name'] and k.get('help') and k.get('required') == 'yes']
    # an entry that is asked for often starts filled in
    out['start'] = with_patches(next((q[4] for q in QUICK if q[1:3] == (table, name)), {'writeControl': 'writeTime'} if table == 'functionObject' and not HISTORY.search(name) else {}), ctx)
    if ctx is not None:
        out['fits'] = fits(e, ctx_solver(ctx))
        out['solver'] = ctx_solver(ctx)
        out['patches'] = [p['name'] for p in ctx.patches]
        out['zones'] = zones(ctx)
        out['caseFields'] = fields_of(ctx)
        if table == 'fvPatchField':
            out['forFields'] = sorted({'scalar' if 'Scalar' in x else 'vector' if 'Vector' in x else 'tensor' for x in e.get('for', [])})
    return out


def zones(ctx):
    import setup
    out = ['all'] + [z for z in setup.read_cell_zones(ctx.case) if z != 'all']
    for x in listed(ctx.m):
        if x.get('table') == 'zoneGenerator' and x.get('on', True) and x.get('entry') not in out:
            out.append(x['entry'])
    return out


def fields_of(ctx):
    out = list(ctx.fields)
    for x in listed(ctx.m):
        for f in new_fields(ctx, x, out):
            if f not in out:
                out.append(f)
    return out


# ------------------------------------------------------------------- text --
def listed(model):
    return model.get('extras') or []


def active(model):
    return [x for x in listed(model) if x.get('on', True)]


def body_of(values):
    """{'a': '1', 'b/c': '2'} -> the text of a dictionary's inside; empty values are left out."""
    tree = {}
    for k, v in values.items():
        v = str(v).strip() if v is not None else ''
        if v == '':
            continue
        d, parts = tree, k.split('/')
        for p in parts[:-1]:
            d = d.setdefault(p, {}) if isinstance(d.get(p, {}), dict) else d
        d[parts[-1]] = v

    def show(d):
        return '\n'.join(FT.entry_text(k, ('{\n%s\n}' % FT.indented(show(v), 4)) if isinstance(v, dict) else v) for k, v in d.items())
    return show(tree)


def head_of(e, values=None):
    """The first lines of a model's dictionary: its name, its library where OpenFOAM does not load it itself."""
    p = PLACES.get(e['table'], {'key': 'type'})
    head = [FT.entry_text(p['key'], e['name'])] if p['key'] else []
    if e.get('library') not in STANDARD_LIBS and (e['table'] in ('fvModel', 'fvConstraint', 'functionObject', 'fvPatchField') or e['table'] in LOADS and not e.get('solvers')):
        head.append(FT.entry_text('libs', '("%s")' % e['library']))
    if e['table'] in ('RAS', 'LES') and 'turbulence' not in (values or {}):
        head.append(FT.entry_text('turbulence', 'on'))
    return head


def item_body(cat, x):
    """The inside of the dictionary of a catalogue model: its first lines and its settings."""
    if x.get('text') is not None:
        return x['text'].strip('\n')
    e = lookup(cat, x['table'], x['name'])
    kinds = {(k['within'] + '/' if k.get('within') else '') + k['name']: str(k.get('type') or '') for k in e['keywords']}
    rest = body_of({k: per_face(v) if kinds.get(k, '').startswith('field<') else v for k, v in (x.get('values') or {}).items()})
    return '\n'.join(head_of(e, x.get('values')) + ([rest] if rest else []))


def per_face(v):
    """A value OpenFOAM reads for every face: a plain number or vector needs the word uniform before it (without it the run
    ends with "attempt to read beyond EOF")."""
    v = str(v).strip() if v is not None else ''
    return 'uniform ' + v if re.fullmatch(r'[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?|\(\s*([-+.\deE]+\s+)*[-+.\deE]+\s*\)', v) else v


def place_of(x):
    """(file, path) an extra goes to."""
    if x.get('table') == 'fvPatchField':
        return '0/' + x['field'], ['boundaryField', x['patch']]
    if x.get('table') and not x.get('file'):
        p = PLACES.get(x['table'])
        if not p:
            raise ExtrasError('say which file %s "%s" goes into' % (x['table'], x['name']))
        file = p['file'].replace('<field>', x.get('field', 'U'))
        path = p['path'] % x.get('entry', x['name']) if '%s' in p['path'] else p['path']
        return file, FT.path_of(path)
    if x.get('patch'):
        return x['file'], ['boundaryField', x['patch']]
    return x.get('file'), FT.path_of(x.get('path') or [])


def label_of(x):
    if x.get('vary'):
        p = str(x['vary']).split('.')
        return '%s, %s' % ('.'.join(p[1:-1]), {'p0': 'total pressure', 'p': 'pressure', 'T': 'temperature', 'massFlow': 'mass flow', 'rpm': 'rotational speed'}.get(p[-1], p[-1])) if len(p) > 2 else x['vary']
    if x.get('start'):
        return 'start: ' + (x.get('field') or ', '.join(x.get('set') or {}))
    return x.get('entry') or x.get('name') or '/'.join(FT.path_of(x.get('path') or [])) or x.get('file', '')


def headed(ctx, file, body=''):
    """An empty dictionary file with the header the form writes."""
    d, _, name = file.rpartition('/')
    if name == 'g' and not body:                     # (downwards along z until a setting says otherwise)
        body = 'dimensions      [0 1 -2 0 0 0 0];\nvalue           (0 0 -9.81);\n'
    return ('FoamFile\n{\n    format      ascii;\n    class       dictionary;\n    location    "%s";\n    object      %s;\n}\n\n%s' % (d, name, body)).replace(
        'class       dictionary', 'class       ' + ('uniformDimensionedVectorField' if name == 'g' else 'dictionary'))


def region_file(ctx, file):
    """The fluid's files lie in its region's folders when it is a named region."""
    fr = getattr(ctx, 'fluid_region', None)
    if not fr or file in ('system/controlDict', 'system/decomposeParDict'):
        return file
    top, _, rest = file.partition('/')
    return file if rest.startswith(fr + '/') or rest.split('/')[0] in (ctx.regions or []) else '%s/%s/%s' % (top, fr, rest)


def merge(ctx, files):
    """The extras put into the files the form made (a new dict; the texts the extras do not touch stay as they are)."""
    items = active(ctx.m)
    if not items:
        return files
    files = dict(files)
    cat = None
    # first what makes new fields, then conditions on them, then single settings (the most particular last)
    for x in sorted(items, key=lambda x: 0 if x.get('table') and x['table'] != 'fvPatchField' else 1 if x.get('vary') else 2 if x.get('table') or x.get('text') is not None else 3):
        if x.get('start') == 'formula':
            continue                                  # (put into the fields when the run starts: formulas.py)
        if x.get('start') == 'shape':
            _shape(ctx, files, x)
            continue
        if x.get('vary'):
            for field, patch, body in vary_conditions(ctx, x):
                f = region_file(ctx, '0/' + field)
                if f in files:
                    files[f] = FT.set_value(files[f], ['boundaryField', patch], '{\n%s\n}' % FT.indented(body, 4))
            continue
        file, path = place_of(x)
        file = region_file(ctx, file)
        old = files.get(file)
        text = headed(ctx, file) if old is None else old
        if x.get('table'):
            cat = cat or catalogue(version())
            for f in new_fields(ctx, x, [n.rpartition('/')[2] for n in files if n.startswith('0/')]):
                files[region_file(ctx, '0/' + f)] = new_field(ctx, f, x)
                _solve_new(ctx, files, f)
            for f in solved_for(x):
                _solve_new(ctx, files, f)
            g = region_file(ctx, 'constant/g')
            if needs_gravity(x) and g not in files:
                files[g] = headed(ctx, 'constant/g')
            place = PLACES.get(x['table'], {})
            if place.get('scheme'):
                v = (x.get('text') or '%s%s %s' % (place.get('before', ''), x['name'], (x.get('values') or {}).get('arguments', ''))).strip()
                files[file] = FT.set_value(text, path + [x.get('entry') or place['entry']], v)
                continue
            body = item_body(cat, x)
            if x['table'] == 'zoneGenerator' or path and x['table'] not in ('RAS', 'LES', 'laminar', 'generalisedNewtonianViscosityModel', 'linearSolver'):
                text = FT.set_value(text, path, '{\n%s\n}' % FT.indented(body, 4))
            elif path and x['table'] == 'linearSolver':
                text = FT.set_value(text, path, '{\n%s\n}' % FT.indented(body, 4))
            else:
                text = FT.merge(text, path, body)
            if x['table'] in ('RAS', 'LES', 'laminar'):
                text = FT.set_value(text, ['simulationType'], x['table'])
            elif x['table'] == 'generalisedNewtonianViscosityModel':
                # (a part of this laminar model, which has to be named as well)
                text = FT.set_value(FT.set_value(text, ['laminar', 'model'], 'generalisedNewtonian'), ['simulationType'], 'laminar')
            files[file] = text
            for f, piece in (place.get('also') or {}).items():
                f = region_file(ctx, f)
                files[f] = FT.merge(files.get(f) or headed(ctx, f), [], piece)
        elif x.get('text') is not None:
            files[file] = FT.set_value(text, path, '{\n%s\n}' % FT.indented(x['text'].strip('\n'), 4)) if x.get('patch') else FT.merge(text, path, x['text'])
        elif path:
            files[file] = FT.set_value(text, path, str(x.get('value', '')))
    return files


def turbulence_fields(e):
    """The fields a turbulence model solves for: as OpenFOAM asked for them in the try, else by the family its name says."""
    got = (e.get('tried') or {}).get('needsFields')
    if got or e.get('table') != 'RAS':
        return list(got or [])
    n = e.get('name', '')
    return ['k', 'omega'] if re.search('omega', n, re.I) else ['nuTilda'] if 'Spalart' in n else ['k', 'epsilon'] if re.search(r'KE|epsilon|LRR|SSG|Lien', n) else []


def carried(model):
    """The names of the scalars that function objects of the list carry with the flow."""
    out = []
    for x in active(model):
        if x.get('table') == 'functionObject' and x.get('name') in ('scalarTransport', 'phaseScalarTransport'):
            f = (x.get('values') or {}).get('field') or (FT.get(x['text'], ['field']) if x.get('text') else None) or 's'
            if re.fullmatch(r'\w+', f):
                out.append(f)
    return out


def new_fields(ctx, x, have):
    """The fields a model needs that the case does not have (by the try in OpenFOAM), and the field of a transported scalar."""
    if not x.get('table'):
        return []
    try:
        e = catalogue(version())['index'].get((x['table'], x['name'])) or {}
    except ExtrasError:
        return []
    out = [f for f in turbulence_fields(e) if f in NEW_FIELDS] if x['table'] in ('RAS', 'LES', 'laminar') else []
    if x['table'] == 'functionObject' and x['name'] in ('scalarTransport', 'phaseScalarTransport'):
        f = (x.get('values') or {}).get('field') or (FT.get(x['text'], ['field']) if x.get('text') else None) or 's'
        if re.fullmatch(r'\w+', f):
            out.append(f)
    return [f for f in out if f not in have]


def solved_for(x):
    """The names under which an added function object that solves an equation of its own looks for a linear solver and a
    convection scheme, when it needs no start field."""
    if x.get('table') != 'functionObject' or x.get('name') != 'age':
        return []
    given = (x.get('values') or {}) if x.get('text') is None else {k: FT.get(x['text'], [k]) for k in ('schemesField', 'solverField')}
    return list(dict.fromkeys([given.get('solverField') or given.get('schemesField') or 'age', given.get('schemesField') or 'age']))


def new_field(ctx, f, x=None):
    """The file 0/<f> of a field the form does not know: its start value inside and at the inflow, and at the walls the
    usual condition. A transported scalar starts at 0 and comes in with 1 (dye at every inlet): a condition changes that."""
    import setup
    tracer = bool(x) and x.get('table') == 'functionObject'
    cls, dim, val, wall = NEW_FIELDS.get(f, ('volScalarField', '[0 0 0 0 0 0 0]', '0', None)) if not tracer else ('volScalarField', '[0 0 0 0 0 0 0]', '0', None)
    try:
        t = ctx.turbulence_values()
    except Exception:                                # noqa: BLE001
        t = {}
    k = float(t.get('k') or 1e-3)
    if val in ('k', 'v2', 'epsilon', 'omega', 'nuTilda'):
        if cls.startswith('volSymm'):
            val = '(%s 0 0 %s 0 %s)' % ((setup.num(2 * k / 3),) * 3)
        else:
            val = setup.num({'k': k, 'v2': 2 * k / 3, 'epsilon': t.get('epsilon') or 0.09 ** 0.75 * k ** 1.5 / 0.01, 'omega': t.get('omega') or k ** 0.5 / (0.09 ** 0.25 * 0.01),
                             'nuTilda': t.get('nuTilda') or 3 * ctx.nu}[val])
    rows = []
    for p in ctx.patches:
        role = ctx.role(p)
        if role in ('constraint', 'periodic', 'symmetry') or p['type'] in setup.CONSTRAINT_TYPES:
            b = 'type            %s;' % setup.field_bc(ctx, 'U', p, setup.initial_values(ctx))['type']
        elif role == 'wall':
            w = wall if not tracer else None
            b = 'type            zeroGradient;' if not w else w + '\nvalue           uniform %s;' % ('0' if 'fixedValue' in w else val)
        elif role in ('pressureOutlet', 'supersonicOutlet', 'farField', 'atmosphere'):
            b = 'type            inletOutlet;\ninletValue      uniform %s;\nvalue           uniform %s;' % (val, val)
        else:
            b = 'type            fixedValue;\nvalue           uniform %s;' % ('1' if tracer else val)
        rows.append('    %s\n    {\n%s\n    }' % (p['name'], FT.indented(b, 8)))
    return ('FoamFile\n{\n    format      ascii;\n    class       %s;\n    location    "0";\n    object      %s;\n}\n\ndimensions      %s;\n\ninternalField   uniform %s;\n\nboundaryField\n{\n%s\n}\n'
            % (cls, f, dim, val, '\n'.join(rows)))


def _solve_new(ctx, files, f):
    """A linear solver and a convection scheme for a new field, where the files of the form have none that fits."""
    s, c = region_file(ctx, 'system/fvSolution'), region_file(ctx, 'system/fvSchemes')
    if s in files:
        for name in (f, f + 'Final'):
            if FT.get(files[s], ['solvers', name]) is None:
                files[s] = FT.set_value(files[s], ['solvers', name], '{\n    solver          PBiCGStab;\n    preconditioner  DILU;\n    tolerance       1e-08;\n    relTol          %s;\n}' % ('0' if name != f else '0.01'))
    if c in files:
        term = 'div(phi,%s)' % f
        if FT.get(files[c], ['divSchemes', term]) is None:
            files[c] = FT.set_value(files[c], ['divSchemes', term], ('bounded ' if ctx.steady else '') + 'Gauss limitedLinear 1')


# ------------------------------------------------- values that vary in time --
VARY = {  # role: {input of the form: (field, what it is called)}
    'velocityInlet': {'speed': ('U', 'Normal velocity'), 'velocity': ('U', 'Velocity'), 'T': ('T', 'Temperature')},
    'massFlowInlet': {'massFlow': ('U', 'Mass flow rate'), 'T': ('T', 'Temperature')},
    'totalPressureInlet': {'p0': ('p', 'Total pressure')},
    'pressureOutlet': {'p': ('p', 'Static pressure')},
    'supersonicInlet': {'velocity': ('U', 'Velocity'), 'p': ('p', 'Static pressure'), 'T': ('T', 'Static temperature')},
    'wall': {'velocity': ('U', 'Wall velocity'), 'T': ('T', 'Wall temperature'), 'rpm': ('U', 'Rotational speed')},
}
TIME_ONLY = {'massFlow', 'rpm'}


def field_of(ctx, role, key):
    """The field a value of the form that varies goes to: with gravity the pressure of an opening is given to p_rgh."""
    f = VARY[role][key][0]
    return 'p_rgh' if f == 'p' and getattr(ctx, 'weighs', False) else f


def pressure_file(ctx, pascal):
    """A pressure as it stands in the files (with gravity: less the level kept in constant/pRef)."""
    if getattr(ctx, 'weighs', False):
        from physics import buoyant
        return float(pascal) - buoyant.level(ctx)
    return ctx.p_file(pascal)


def varying(ctx):
    """{path of an input of the form: {'space': bool, 'vector': bool, 'value'}} for each value that may vary here."""
    import setup
    out = {}
    if ctx.vof or ctx.density_based:
        return out
    for p in ctx.patches:
        role = ctx.role(p)
        if role not in VARY:
            continue
        b = setup.bvalues(ctx, p)
        for key, (field, label) in VARY[role].items():
            if key not in b or field not in ctx.fields or field == 'p' and 'p_rgh' in ctx.fields and not getattr(ctx, 'weighs', False):
                continue
            if role == 'velocityInlet' and key in ('speed', 'velocity') and (key == 'speed') != (b.get('specify', 'normal') == 'normal'):
                continue
            if role == 'wall' and {'velocity': b.get('motion') != 'moving', 'rpm': b.get('motion') != 'rotating', 'T': b.get('thermal') != 'temperature'}[key]:
                continue
            out['boundaries.%s.%s' % (p['name'], key)] = {'space': key not in TIME_ONLY, 'vector': isinstance(b[key], (list, tuple)), 'value': b[key], 'label': '%s, %s' % (p['name'], label),
                                                             'unit': {'speed': 'm/s', 'velocity': 'm/s', 'T': 'K', 'T0': 'K', 'rpm': 'rpm'}.get(key, 'kg/s' if 'mass' in key.lower() else 'Pa' if key[:1] == 'p' else '')}
    return out


def _num(v, what):
    try:
        x = float(v)
    except (TypeError, ValueError):
        raise ExtrasError('%s: "%s" is not a number' % (what, v))
    if not math.isfinite(x):
        raise ExtrasError('%s: "%s" is not a number' % (what, v))
    return x


def rows_of(ctx, t):
    """The pairs (time, value) of a table given as text or by a file of the case (two columns)."""
    raw = t.get('rows')
    if t.get('kind') == 'file':
        f = Path(str(t.get('file') or ''))
        f = f if f.is_absolute() else Path(ctx.case) / f
        if not f.is_file():
            raise ExtrasError('the file %s does not exist' % (t.get('file') or '(none named)'))
        raw = f.read_text(errors='replace')
    if isinstance(raw, str):
        raw = [re.findall(r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?', l) for l in raw.splitlines() if l.strip() and not re.match(r'\s*(#|//|[A-Za-z"])', l)]
    out = [(_num(r[0], 'table'), _num(r[1], 'table')) for r in raw or [] if len(r) >= 2]
    if not out:
        raise ExtrasError('the table has no rows "time value"')
    if any(b[0] <= a[0] for a, b in zip(out, out[1:])):
        raise ExtrasError('the times in the table must increase from row to row')
    return out


def function1(ctx, t, conv, say):
    """The OpenFOAM function (its text) of a value over time. conv(v): a number of the form in the file's terms; say(number)
    its text (a vector for a velocity)."""
    kind = t.get('kind')
    g = lambda k, d=None: _num(t.get(k, d), k)
    zero = conv(0.0)
    if kind in ('table', 'file'):
        rows = rows_of(ctx, t)
        return '{\n    type            table;\n    values\n    (\n%s\n    );\n    outOfBounds     %s;\n}' % ('\n'.join('        (%s %s)' % (_n(a), say(conv(b))) for a, b in rows), 'repeat' if t.get('repeat') else 'clamp')
    if kind == 'ramp':
        a, d = g('start', 0), max(g('duration', 1), 1e-12)
        return '{\n    type            table;\n    values          ((%s %s) (%s %s));\n    outOfBounds     clamp;\n}' % (_n(a), say(conv(g('from', 0))), _n(a + d), say(conv(g('to', 1))))
    if kind in ('sine', 'square'):
        return '{\n    type            %s;\n    amplitude       %s;\n    frequency       %s;\n    start           %s;\n    level           %s;%s\n}' % (
            kind, say(conv(g('amplitude', 1)) - zero), _n(g('frequency', 1)), _n(g('start', 0)), say(conv(g('mean', 0))), '\n    markSpace       %s;' % _n(g('markSpace', 1)) if kind == 'square' else '')
    if kind == 'text':
        return str(t.get('text') or '').strip()
    raise ExtrasError('unknown time dependence: %s' % kind)


def time_value(ctx, t, when):
    """The value of a course in time at a time, in the form's own terms (for a profile that varies in time as well)."""
    kind, g = t.get('kind'), lambda k, d=None: _num(t.get(k, d), k)
    if kind in ('table', 'file'):
        rows = rows_of(ctx, t)
        if t.get('repeat') and len(rows) > 1:
            when = rows[0][0] + (when - rows[0][0]) % (rows[-1][0] - rows[0][0])
        if when <= rows[0][0]:
            return rows[0][1]
        for (a, u), (b, v) in zip(rows, rows[1:]):
            if when <= b:
                return u + (v - u) * (when - a) / (b - a)
        return rows[-1][1]
    if kind == 'ramp':
        x = min(max((when - g('start', 0)) / max(g('duration', 1), 1e-12), 0), 1)
        return g('from', 0) + x * (g('to', 1) - g('from', 0))
    if kind == 'sine':
        return g('mean', 0) + g('amplitude', 1) * math.sin(2 * math.pi * g('frequency', 1) * (when - g('start', 0)))
    if kind == 'square':
        x = (g('frequency', 1) * (when - g('start', 0))) % 1.0
        m = g('markSpace', 1)
        return g('mean', 0) + g('amplitude', 1) * (1 if x < m / (1 + m) else -1)
    raise ExtrasError('a function entered as OpenFOAM text cannot be combined with a spatial profile: use a table or a sine')


def _n(x):
    return '%.10g' % x


def _v(v):
    return '(%s)' % ' '.join(_n(q) for q in v)


def vary_target(ctx, x):
    """(patch, role, key, values of the boundary) of an extra that varies a value, or an error in words."""
    import setup
    m = re.fullmatch(r'boundaries\.(.+)\.(\w+)', x.get('vary') or '')
    p = next((q for q in ctx.patches if m and q['name'] == m.group(1)), None)
    if not p:
        raise ExtrasError('the patch of "%s" is not in the mesh' % x.get('vary'))
    role, key = ctx.role(p), m.group(2)
    if x['vary'] not in varying(ctx):
        raise ExtrasError('%s: the value "%s" no longer applies (the boundary type has changed)' % (p['name'], key))
    return p, role, key, setup.bvalues(ctx, p)


def inward(ctx, p):
    """The one direction of a flat inlet, as the form uses it, else None (face by face)."""
    import setup
    g = setup.patch_plane(ctx, p['name'])
    return g['normal'] if g and 0.5 <= g['planar'] < 0.9999 else None


def vary_conditions(ctx, x):
    """[(field, patch, text of the condition)] of a value that varies in time, in space, or in both."""
    import setup
    p, role, key, b = vary_target(ctx, x)
    field, t, s = VARY[role][key][0], x.get('time'), x.get('space')
    name = p['name']
    if field_of(ctx, role, key) == 'p_rgh':
        # OpenFOAM has these two for a pressure with the weight in it: values per face, and a total pressure over time
        note = '// the pressure of each face is put in when the run starts (tools/solver/formulas.py)'
        v = setup.uniform(mean_value(ctx, x))
        if s and not t and not uses_time(s):
            return [('p_rgh', name, note + '\n' + _fmt({'type': 'prghTotalPressure' if key == 'p0' else 'prghPressure', key: v, 'value': v}))]
        if t and not s and key == 'p0':
            f = function1(ctx, t, lambda q: pressure_file(ctx, q), _n)
            return [('p_rgh', name, 'type            prghUniformTotalPressure;\n%s\nvalue           %s;' % (_entry('p0', f), v))]
        raise ExtrasError('%s: with gravity OpenFOAM has no boundary condition for %s' % (name, 'a pressure that varies in time and space at once' if s else 'a static pressure that varies in time: use "Total-pressure inlet"'))
    base = {k: v for k, v in setup.field_bc(ctx, field, p, setup.initial_values(ctx)).items()}
    start = _fmt({'value': base['value']}) if 'value' in base else ''
    if s:
        note = '// the profile of this value is put in when the run starts (tools/solver/formulas.py)'
        if t or uses_time(s):
            return [(field, name, 'type            timeVaryingMappedFixedValue;\nmapMethod       nearest;\noffset          %s;\n%s' % ('(0 0 0)' if field == 'U' else '0', note)
                     + '\nvalue           uniform %s;' % (_v(mean_value(ctx, x)) if field == 'U' else _n(mean_value(ctx, x))))]
        if role == 'totalPressureInlet':
            return [(field, name, note + '\n' + _fmt(base))]
        return [(field, name, 'type            fixedValue;\n%s\nvalue           uniform %s;' % (note, _v(mean_value(ctx, x)) if field == 'U' else _n(mean_value(ctx, x))))]
    if not t:
        return []
    pz = ctx.p_file(0.0)
    if field == 'p':
        f = function1(ctx, t, lambda v: ctx.p_file(v), _n)
        if role == 'totalPressureInlet':
            more = '\npsi             psi;\ngamma           %s;' % _n(round(ctx.gamma, 6)) if ctx.compressible else ''
            return [(field, name, 'type            uniformTotalPressure;\np0\n%s%s\n%s' % (f, more, start))] if f.startswith('{') else [(field, name, 'type            uniformTotalPressure;\np0              %s;%s\n%s' % (f, more, start))]
        return [(field, name, 'type            uniformFixedValue;\n%s\n%s' % (_entry('uniformValue', f), start or 'value uniform %s;' % _n(pz)))]
    if field == 'T':
        return [(field, name, 'type            uniformFixedValue;\n%s\n%s' % (_entry('uniformValue', function1(ctx, t, float, _n)), start))]
    if key == 'speed':
        n = inward(ctx, p)
        if n and t.get('kind') != 'text':
            return [(field, name, 'type            uniformFixedValue;\n%s\n%s' % (_entry('uniformValue', function1(ctx, t, float, lambda v: _v([v * q for q in n]))), start))]
        f = function1(ctx, t, lambda v: -v, _n) if t.get('kind') != 'text' else '{\n    type            scale;\n    scale           -1;\n%s\n}' % FT.indented(_entry('value', function1(ctx, t, float, _n)), 4)
        return [(field, name, 'type            surfaceNormalUniformFixedValue;\n%s\nvalue           uniform (0 0 0);' % _entry('uniformValue', f))]
    if key == 'velocity':
        # the course is a factor on the vector of the form
        vec = [float(q) for q in b['velocity']]
        return [(field, name, 'type            uniformFixedValue;\n%s\nvalue           uniform %s;' % (_entry('uniformValue', function1(ctx, t, float, lambda v: _v([v * q for q in vec]))), _v(vec)))]
    if key == 'massFlow':
        f = function1(ctx, t, lambda v: v if ctx.compressible else v / ctx.rho, _n)
        return [(field, name, 'type            flowRateInletVelocity;\n%s\nvalue           uniform (0 0 0);' % _entry('massFlowRate' if ctx.compressible else 'volumetricFlowRate', f))]
    if key == 'rpm':
        f = function1(ctx, t, lambda v: v * math.pi / 30, _n)
        keep = {k: v for k, v in base.items() if k not in ('omega', 'value', 'rpm')}
        return [(field, name, '%s\n%s\nvalue           uniform (0 0 0);' % (_fmt(keep), _entry('omega', f)))]
    return []


def _fmt(d):
    import setup
    return '\n'.join(setup.fmt(d)).strip('\n')


def _entry(key, f):
    return FT.entry_text(key, f)


# ------------------------------------------------ values that vary in space --
FUNCTIONS = 'sin cos tan arcsin arccos arctan arctan2 sinh cosh tanh exp log log10 sqrt abs minimum maximum where sign floor heaviside'.split()
ALSO = {'pow': 'power', 'asin': 'arcsin', 'acos': 'arccos', 'atan': 'arctan', 'atan2': 'arctan2', 'min': 'minimum', 'max': 'maximum', 'mag': 'abs', 'ln': 'log', 'pos': 'heaviside'}


def formula(text, names, n):
    """The value of a formula at n points: numbers, the names given, + - * / ^ and the usual functions. Nothing else is
    carried out (the text is read into its parts, never run)."""
    import ast
    import operator as op
    import numpy as np
    ops = {ast.Add: op.add, ast.Sub: op.sub, ast.Mult: op.mul, ast.Div: op.truediv, ast.Pow: op.pow, ast.Mod: op.mod, ast.USub: op.neg, ast.UAdd: op.pos,
           ast.Lt: op.lt, ast.Gt: op.gt, ast.LtE: op.le, ast.GtE: op.ge, ast.Eq: op.eq, ast.NotEq: op.ne}

    def ev(q):
        if isinstance(q, ast.Expression):
            return ev(q.body)
        if isinstance(q, ast.Constant) and isinstance(q.value, (int, float)) and not isinstance(q.value, bool):
            return float(q.value)
        if isinstance(q, ast.Name):
            if q.id in names:
                return names[q.id]
            if q.id == 'pi':
                return math.pi
            raise ExtrasError('"%s" is not known here; use %s' % (q.id, ', '.join(sorted(names))))
        if isinstance(q, ast.BinOp) and type(q.op) in ops:
            return ops[type(q.op)](ev(q.left), ev(q.right))
        if isinstance(q, ast.UnaryOp) and type(q.op) in ops:
            return ops[type(q.op)](ev(q.operand))
        if isinstance(q, ast.Compare) and len(q.ops) == 1 and type(q.ops[0]) in ops:
            return ops[type(q.ops[0])](ev(q.left), ev(q.comparators[0]))
        if isinstance(q, ast.IfExp):
            return np.where(ev(q.test), ev(q.body), ev(q.orelse))
        if isinstance(q, ast.Call) and isinstance(q.func, ast.Name) and not q.keywords:
            f = ALSO.get(q.func.id, q.func.id)
            if f in FUNCTIONS or f == 'power':
                a = [ev(z) for z in q.args]
                if f == 'heaviside':
                    return np.heaviside(a[0], a[1] if len(a) > 1 else 1.0)
                try:
                    return getattr(np, f)(*a)
                except (TypeError, ValueError):
                    raise ExtrasError('%s needs a different number of arguments' % q.func.id)
            raise ExtrasError('the function "%s" is not known; there are %s' % (q.func.id, ', '.join(sorted(set(FUNCTIONS) | set(ALSO)))))
        raise ExtrasError('this part of the formula cannot be used: %s' % ast.dump(q)[:60])
    text = str(text or '').strip()
    if not text or len(text) > 2000:
        raise ExtrasError('the formula is empty' if not text else 'the formula is too long')
    try:
        tree = ast.parse(text.replace('^', '**'), mode='eval')
    except (SyntaxError, ValueError, RecursionError, MemoryError):
        raise ExtrasError('the formula "%s" cannot be read (write 2*x, not 2x; brackets must match)' % text)
    with np.errstate(all='ignore'):
        try:
            out = np.broadcast_to(np.asarray(ev(tree), float), (n,)).copy()
        except (OverflowError, ZeroDivisionError, TypeError, ValueError) as e:
            raise ExtrasError('the formula "%s" cannot be evaluated: %s' % (text, e))
    bad = int((~np.isfinite(out)).sum())
    if bad:
        raise ExtrasError('the formula "%s" has no finite value at %d of %d points (a division by 0, or the root of a negative number)' % (text, bad, n))
    return out


def parts_of(text):
    """The formulas of a vector: three with commas between them (commas in brackets belong to a function)."""
    text = str(text or '').strip()
    if text.startswith('(') and text.endswith(')') and _splits(text[1:-1]) == 3:
        text = text[1:-1]
    out, depth, cur = [], 0, ''
    for c in text:
        depth += (c == '(') - (c == ')')
        if c == ',' and depth == 0:
            out.append(cur)
            cur = ''
        else:
            cur += c
    return [q.strip() for q in out + [cur]]


def _splits(text):
    depth, n = 0, 1
    for c in text:
        depth += (c == '(') - (c == ')')
        if depth < 0:
            return 0
        n += c == ',' and depth == 0
    return n


def uses_time(s):
    return s.get('kind') == 'formula' and re.search(r'\bt\b', str(s.get('text') or '')) is not None


def base_value(ctx, x):
    p, role, key, b = vary_target(ctx, x)
    return b[key]


def mean_value(ctx, x):
    """What stands in the file until the profile is put in: the value of the form in the file's terms."""
    p, role, key, b = vary_target(ctx, x)
    if key == 'speed':
        n = inward(ctx, p) or (__import__('setup').patch_plane(ctx, p['name']) or {}).get('normal') or [0, 0, 0]
        return [float(b['speed']) * q for q in n]
    if key == 'velocity':
        return [float(q) for q in b['velocity']]
    return pressure_file(ctx, b[key]) if VARY[role][key][0] == 'p' else float(b[key])


def space_values(ctx, x, C, A, when=None):
    """The value at the face centres C (area vectors A, out of the domain) of a patch, in the file's own terms, at a time."""
    import numpy as np
    import setup
    p, role, key, b = vary_target(ctx, x)
    s, t, field = x['space'], x.get('time'), VARY[role][key][0]
    area = np.linalg.norm(A, axis=1)
    centre = (C * area[:, None]).sum(0) / area.sum()
    out = A.sum(0) / max(np.linalg.norm(A.sum(0)), 1e-300)
    d = C - centre
    d -= np.outer(d @ out, out)
    r = np.linalg.norm(d, axis=1)
    v0 = b[key]
    now = 1.0
    if t:
        now = time_value(ctx, t, when or 0.0)
        if not isinstance(v0, (list, tuple)):
            v0, now = now, 1.0
    vec = isinstance(v0, (list, tuple))
    kind = s.get('kind')
    if kind in ('parabolic', 'power'):
        if s.get('shape', 'round') == 'flat':
            # between two walls: across is the direction from one to the other
            a = np.array([float(q) for q in (s.get('across') or [0, 1, 0])])
            a = a / max(np.linalg.norm(a), 1e-300)
            h = C @ a
            lo, hi = float(s['low']) if s.get('low') not in (None, '') else None, float(s['high']) if s.get('high') not in (None, '') else None
            half_face = 0.5 * np.sqrt(area.max()) if lo is None or hi is None else 0
            lo, hi = h.min() - half_face * 0 if lo is None else lo, h.max() if hi is None else hi
            if s.get('low') in (None, '') or s.get('high') in (None, ''):
                e = edges(ctx, p['name'])
                if e is not None:
                    q = e @ a
                    lo, hi = (float(q.min()) if s.get('low') in (None, '') else lo), (float(q.max()) if s.get('high') in (None, '') else hi)
            xi = np.abs(2 * (h - lo) / max(hi - lo, 1e-300) - 1)
        else:
            R = s.get('radius')
            if R in (None, '', 0):
                e = edges(ctx, p['name'])
                R = float(np.linalg.norm((e - centre) - np.outer((e - centre) @ out, out), axis=1).max()) if e is not None else float(r.max())
            xi = r / float(R)
        xi = np.clip(xi, 0, 1)
        n = float(s.get('n') or 7)
        shape = 1 - xi ** 2 if kind == 'parabolic' else (1 - xi) ** (1 / n)
        if s.get('given', 'mean') == 'mean':
            shape = shape * area.sum() / max((shape * area).sum(), 1e-300)          # the mean over the patch is the value of the form
        val = shape if vec else shape * float(v0)
    elif kind == 'line':
        a = np.array([float(q) for q in (s.get('across') or [0, 1, 0])])
        a = a / max(np.linalg.norm(a), 1e-300)
        rows = rows_of(ctx, {'kind': 'table', 'rows': s.get('rows')} if not s.get('file') else {'kind': 'file', 'file': s['file']})
        val = np.interp(C @ a - float(s.get('origin') or 0), [q[0] for q in rows], [q[1] for q in rows])
        if t and not vec:
            val = val * v0                            # (the course in time is then a factor on the table)
    elif kind == 'formula':
        names = {'x': C[:, 0], 'y': C[:, 1], 'z': C[:, 2], 'r': r, 'R': float(r.max()), 't': float(when or 0.0)}
        if not vec:
            names['v'] = float(v0)
        f = parts_of(s.get('text'))
        if vec and len(f) == 3:
            return np.stack([formula(q, names, len(C)) for q in f], axis=1) * now
        if len(f) != 1:
            raise ExtrasError('enter one formula%s' % (', or three separated by commas for the x, y and z components' if vec else ''))
        val = formula(f[0], names, len(C))
    else:
        raise ExtrasError('unknown spatial profile: %s' % kind)
    if key == 'speed':
        n = inward(ctx, p)
        way = np.tile(n, (len(C), 1)) if n else -A / area[:, None]
        return val[:, None] * way
    if vec:
        return np.outer(val * now, [float(q) for q in v0])
    return np.array([pressure_file(ctx, q) for q in val]) if field == 'p' else val


def edges(ctx, patch):
    """The points of a patch's own rim and faces (to measure its radius or height), or None without the mesh."""
    import formulas
    try:
        return formulas.patch_points(ctx.case, patch)
    except (OSError, ValueError, KeyError):
        return None


# ------------------------------------------------------------ start values --
def _shape(ctx, files, x):
    """Values inside a box, sphere, cylinder or cell zone at the start: system/setFieldsDict, as OpenFOAM's setFields reads it."""
    s, vals = x.get('shape') or {}, {k: v for k, v in (x.get('set') or {}).items() if str(v).strip() != ''}
    if not vals:
        return
    f = region_file(ctx, 'system/setFieldsDict')
    name = re.sub(r'\W', '_', x.get('entry') or 'start_' + x['id'])
    kind = s.get('type', 'box')
    P = lambda k, d: _v([_num(q, k) for q in (s.get(k) or d)])
    if kind == 'zone':
        zone = 'type            lookup;\nzone            %s;' % s.get('zone', 'all')
    elif kind == 'sphere':
        zone = 'type            sphere;\ncentre          %s;\nradius          %s;' % (P('centre', [0, 0, 0]), _n(_num(s.get('radius', 0.1), 'radius')))
    elif kind == 'cylinder':
        zone = 'type            cylinder;\npoint1          %s;\npoint2          %s;\nradius          %s;' % (P('point1', [0, 0, 0]), P('point2', [1, 0, 0]), _n(_num(s.get('radius', 0.1), 'radius')))
    else:
        a, b = [_num(q, 'corner') for q in (s.get('min') or [0, 0, 0])], [_num(q, 'corner') for q in (s.get('max') or [1, 1, 1])]
        zone = 'type            box;\nbox             %s %s;' % (_v([min(q) for q in zip(a, b)]), _v([max(q) for q in zip(a, b)]))
    set_ = '\n'.join(FT.entry_text(k, _start_value(ctx, k, v)) for k, v in vals.items())
    body = '{\n%s\n%s\n}' % (FT.indented(zone + '\nzoneType        cell;' if kind != 'zone' else zone + '\nzoneType        cell;', 4), FT.indented('values\n{\n%s\n}' % FT.indented(set_, 4), 4))
    files[f] = FT.set_value(files.get(f) or headed(ctx, f), ['zones', name], body)


def _start_value(ctx, field, v):
    """A start value as the file has it: a pressure of the form is in Pa, the file of an incompressible flow in Pa over rho."""
    if isinstance(v, (list, tuple)):
        return _v([_num(q, field) for q in v])
    v = str(v).strip()
    if field == 'p':
        return _n(ctx.p_file(_num(v, 'p')))
    if re.fullmatch(r'[-\d.eE+]+([\s,]+[-\d.eE+]+){2}', v):
        return '(%s)' % ' '.join(re.split(r'[\s,]+', v))
    return v


def prerun(case, model, continuing=False, started=False):
    """The commands that put start values and profiles in before a run (for run.start), '' when there are none. started: the
    fields are those of another result on this mesh, so only the boundaries get their values."""
    if continuing:
        return ''
    here, items = [], active(model)
    if any(x.get('start') == 'shape' for x in items) and model['physics'].get('flow') != 'vof' and not started:
        here.append('setFields > log.setFields 2>&1 || fail "placing the start values (log.setFields)"')
    if any(x.get('start') == 'formula' and not started or x.get('vary') and x.get('space') for x in items) or still_outside(case, model):
        here.append('"%s" -B "%s" "%s"%s > log.formulas 2>&1 || fail "putting in the values that vary in space ($(tail -n 1 log.formulas))"' % (
            sys.executable, HERE / 'formulas.py', case, ' boundaries' if started else ''))
    return '\n'.join(here)


def still_outside(case, model):
    """Is there an opening whose pressure falls with height, worked out face by face when the run starts?"""
    import setup
    from physics import buoyant, regions
    ctx = setup.Ctx(case, model)
    return any(buoyant.still_openings(c) for c in [ctx] + ([regions.fluid_ctx(ctx, r) for r in regions.fluids(ctx)] if ctx.cht else []))


# ------------------------------------------------------------------ checks --
def _kind_fault(k, v):
    """What is wrong with a value for a keyword of a plain kind, or ''."""
    kind = kind_of(k)
    if v.startswith(('$', '#')):
        return ''
    if kind == 'number' and str(k.get('type')) == 'label' and not re.fullmatch(r'[-+]?\d+(e\d+)?', v):
        return 'an integer is needed'
    if kind == 'number' and not re.fullmatch(r'(\[[^\]]*\]\s*)?[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?(\s*\[[^\]]*\])?', v):
        return 'a number is needed'
    if kind == 'vector' and not re.fullmatch(r'\(\s*([-+.\deE]+\s+){2}[-+.\deE]+\s*\)', v):
        return 'three numbers in brackets are needed, such as (1 0 0)'
    if kind == 'bool' and v not in ('yes', 'no', 'on', 'off', 'true', 'false', 'y', 'n', 't', 'f'):
        return 'yes or no is needed'
    if kind == 'choice' and v not in k['options']:
        return 'one of %s is needed' % ', '.join(k['options'][:8])
    return ''


def check_item(ctx, x, cat):
    """[what is wrong with an extra], in plain words."""
    out = []
    if x.get('vary'):
        try:
            vary_conditions(ctx, x)
            if x.get('space') and x['space'].get('kind') == 'formula':
                import numpy as np
                space_values(ctx, x, np.array([[0.1, 0.2, 0.3], [0.3, 0.1, 0.2]]), np.array([[1.0, 0, 0], [1.0, 0, 0]]), 0.1)
        except ExtrasError as e:
            out.append(str(e))
        if (x.get('time') or uses_time(x.get('space') or {})) and ctx.iterating:
            out.append('the run is steady: its "time" is the number of the iteration, so a time-dependent value is meaningful only in a transient run')
        return out
    if x.get('start') == 'formula':
        import numpy as np
        try:
            f = x.get('field', '')
            q = parts_of(x.get('text'))
            if f not in fields_of(ctx):
                out.append('there is no field %s in this case (there are %s)' % (f, ', '.join(fields_of(ctx))))
            if len(q) != (3 if f == 'U' else 1):
                out.append('the initial condition of %s needs %s' % (f, 'three formulas separated by commas' if f == 'U' else 'one formula'))
            names = {k: np.array([0.1, 0.3]) for k in 'xyz'}
            for part in q:
                formula(part, names, 2)
        except ExtrasError as e:
            out.append(str(e))
        return out
    if x.get('start') == 'shape':
        return ['no field %s in this case' % f for f in (x.get('set') or {}) if f not in fields_of(ctx)] + ([] if x.get('set') else ['no value has been entered yet'])
    if x.get('table'):
        e = cat['index'].get((x['table'], x['name']))
        if e is None:
            return ['OpenFOAM %s has no %s "%s"%s' % (cat['openfoam'], x['table'], x['name'], near(x['name'], [n for t, n in cat['index'] if t == x['table']]))]
        if not fits(e, ctx_solver(ctx)):
            out.append('it is made for other solvers (%s), not for %s' % (', '.join(e['solvers'][:4]), ctx_solver(ctx)))
        if (PLACES.get(x['table']) or {}).get('scheme'):
            return out
        if not sure(e):
            # (what it needs is not certain: only the text itself is looked at)
            return out + (['line %d: %s' % q for q in FT.problems(x['text'])] if x.get('text') is not None else [])
        given = {'/'.join(k): v for k, v in FT.flat(x['text']).items()} if x.get('text') is not None else {k: str(v).strip() for k, v in (x.get('values') or {}).items() if str(v if v is not None else '').strip() != ''}
        if x.get('text') is not None:
            out += ['line %d: %s' % q for q in FT.problems(x['text'])]
        if (x['table'], x['name']) in NEEDS_HEAT and 'T' not in fields_of(ctx):
            out.append('it needs the temperature, which this flow type does not solve (under Physics, choose a flow type with energy)')
        macro = any(k.rpartition('/')[2].startswith(('$', '#')) for k in given)
        tops = {k.split('/')[0] for k in given}
        known = {(k['within'] + '/' if k.get('within') else '') + k['name']: k for k in e['keywords']}
        for g in e.get('oneOf', []):
            if not macro and not any(all(n in tops or n in given for n in alt) for alt in g):
                out.append('needed: ' + ' or '.join(' and '.join(alt) for alt in g))
        free = [k for k in e['keywords'] if '<' in k['name']]            # (dictionaries with names of the person's own)
        if any(k.get('required') == 'yes' for k in free) and not macro and not tops - {k['name'] for k in e['keywords']} - {'type', 'libs'}:
            out.append('required but missing: ' + free[0]['help'])
        for path, k in known.items():
            if '<' in path:
                continue
            if k.get('required') == 'yes' and not macro and path not in given and path not in ('type', 'model', 'libs') and path.split('/')[0] not in tops and not k.get('aliases') \
                    and not (k.get('within') and k['within'].split('/')[0] not in tops):
                out.append('required but missing: %s%s' % (path, ' (%s)' % k['help'].rstrip('.') if k.get('help') else ''))
            if k.get('when') and k.get('required') == 'sometimes' and not macro and path not in given and holds(k, given, known):
                out.append('required but missing: %s, as %s' % (path, k['when']))
            if path in given and given[path] is not None:
                f = _kind_fault(k, given[path])
                if f:
                    out.append('%s: %s, not "%s"' % (path, f, given[path][:40]))
                elif kind_of(k) == 'zone' and x['name'] == 'porosityForce' and given[path] == 'all':
                    out.append('a porous zone must be a named cell zone: "all" is not accepted here')
                elif kind_of(k) == 'zone' and re.fullmatch(r'[\w.+-]+', given[path]) and given[path] not in zones(ctx):
                    out.append('the mesh has no cell zone "%s"%s' % (given[path], near(given[path], zones(ctx))))
                elif kind_of(k) == 'patch' and x['table'] != 'zoneGenerator' and re.fullmatch(r'\w+', given[path]) and given[path] not in [p['name'] for p in ctx.patches]:
                    out.append('the mesh has no patch "%s"%s' % (given[path], near(given[path], [p['name'] for p in ctx.patches])))
        if e['keywords'] and complete(e) and not free:
            also = set(GENERAL.get(x['table'], 'type libs').split()) | {k['name'] for k in e['keywords']} | {k['within'].split('/')[0] for k in e['keywords'] if k.get('within')} \
                | {a for k in e['keywords'] for a in k.get('aliases') or []}
            subs = {k['name'] for k in e['keywords'] if k.get('type') == 'model'}
            for t in sorted(tops):
                if t not in also and not t.startswith(('$', '#', '"')) and not t.endswith('Coeffs') and not subs & {t}:
                    out.append('"%s" is not known here%s' % (t, near(t, also)))
        if x['table'] == 'fvPatchField':
            if x.get('field') not in fields_of(ctx):
                out.append('there is no field %s in this case' % x.get('field'))
            if x.get('patch') not in [p['name'] for p in ctx.patches]:
                out.append('the mesh has no patch %s' % x.get('patch'))
            want = 'Vector' if x.get('field') == 'U' else 'SymmTensor' if x.get('field') in ('R', 'sigma', 'B', 'A') else 'Scalar'
            if e.get('for') and not any(want in q for q in e['for']):
                out.append('this condition is not available for %s (%s)' % (x.get('field'), 'a vector' if want == 'Vector' else 'a number'))
        if x['table'] == 'functionObject' and x.get('entry') and re.search(r'\W', x['entry']) or x.get('entry') == '':
            out.append('give the entry a name of letters, digits and _')
        return out
    if x.get('text') is not None:
        return ['line %d: %s' % q for q in FT.problems(x['text'])]
    return ['no value has been entered yet'] if str(x.get('value', '')).strip() == '' else []


def holds(k, given, known):
    """Is the condition of a setting ("mode is uniform and phase is given") met by what is given? A choice left out has its
    default; what cannot be told counts as no."""
    pre = k['within'] + '/' if k.get('within') else ''

    def one(c):
        m = re.fullmatch(r'(\S+) is (not )?(\S+)', c.strip())
        if not m:
            return False
        n = pre + m.group(1) if pre + m.group(1) in known else m.group(1)
        if m.group(3) == 'given':
            return (n in given) != bool(m.group(2))
        v = given.get(n) or (known.get(n) or {}).get('default')
        if v is None:
            return False
        same = {'on': 'yes', 'true': 'yes', 'off': 'no', 'false': 'no'}
        return (same.get(str(v), str(v)) == m.group(3)) != bool(m.group(2))
    return any(all(one(c) for c in part.split(' and ')) for part in k['when'].split(' or '))


def complete(e):
    """Are all keywords of a model known, so that another one is likely a slip?"""
    return not any(str(k.get('type')) in ('ITstream',) for k in e['keywords']) and e.get('settingsComplete', True)


def near(word, words):
    m = difflib.get_close_matches(word, [w for w in words if w], 1, 0.6)
    return ', perhaps "%s"?' % m[0] if m else ''


def problems(ctx, add):
    """The faults of the extras as warnings of the setup (they never stop a run)."""
    items = active(ctx.m)
    if not items:
        return
    try:
        cat = catalogue(version())
    except ExtrasError as e:
        add('warning', 'extras', str(e))
        return
    for x in items:
        try:
            faults = check_item(ctx, x, cat)
        except Exception as e:                       # noqa: BLE001  (a check that fails is no reason to stop)
            faults = ['could not be checked: %s' % e]
        for f in faults:
            add('risk', 'extras.' + x['id'], '%s: %s' % (label_of(x), f))
    for x in items:
        if x.get('table') == 'functionObject' and x.get('name') == 'age' and x.get('text') is None and str((x.get('values') or {}).get('diffusion', '')).lower() not in ('true', 'yes', 'on'):
            # (a pipe of cut cells: values to 1e17, a mean of 66 s where 400 s is right)
            add('warning', 'extras.' + x['id'], '%s: without "diffusion" its values can diverge on cut cells. Set diffusion to true' % label_of(x))
    if any(x.get('table') == 'RAS' and x.get('name') == 'buoyantKEpsilon' for x in items) and not ctx.vof \
            and not any(x.get('table') == 'fvModel' and x.get('name') == 'buoyancyForce' for x in items) and 'p_rgh' not in ctx.fields:
        add('risk', 'extras', 'buoyantKEpsilon needs gravity to be active in the run: also add the source "buoyancyForce", otherwise the run stops')
    seen = {}
    for x in items:
        if x.get('vary') or x.get('start'):
            continue
        try:
            k = (place_of(x)[0], tuple(place_of(x)[1]))
        except ExtrasError as e:
            add('risk', 'extras.' + x['id'], str(e))
            continue
        if {x.get('table'), (seen.get(k) or {}).get('table')} == {'laminar', 'generalisedNewtonianViscosityModel'} and 'generalisedNewtonian' in (x['name'], seen[k]['name']):
            continue                                                                            # (the two belong together)
        if k in seen and k[1] and x.get('table') != 'surfaceInterpolationScheme' and not (PLACES.get(x.get('table')) or {}).get('scheme'):
            add('risk', 'extras.' + x['id'], '%s: "%s" is set at the same location; the last one applies' % (label_of(x), label_of(seen[k])))
        seen[k] = x


# ------------------------------------------------------------ the page's part --
def touches(ctx):
    """{input of the form: what replaces it}: where an extra decides in place of the form."""
    out = {}
    for x in active(ctx.m):
        if x.get('vary'):
            out[x['vary']] = 'varies: ' + course(x)
            continue
        if x.get('start') == 'formula' and x.get('field') in ('U', 'p', 'T'):
            out['initial.' + x['field']] = 'the initial-condition formula'
        if x.get('start'):
            continue
        try:
            file, path = place_of(x)
        except ExtrasError:
            continue
        what = label_of(x)
        if len(path) == 2 and path[0] == 'boundaryField':
            out['boundaries.%s.%s' % (path[1], file[2:])] = what
            out.setdefault('boundaries.%s.role' % path[1], '%s of %s: %s' % ('the condition', file[2:], x.get('name') or 'as text'))
        if file == 'constant/momentumTransport' and x.get('table') in ('RAS', 'LES', 'laminar'):
            out['physics.turbulence'] = '%s %s' % (x['table'], what)
        if file == 'system/fvSchemes' and path[:1] == ['ddtSchemes'] or x.get('table') == 'ddtScheme':
            out['numerics.timeScheme'] = what if x.get('table') else x.get('value')
        if (file == 'system/fvSchemes' and path[:1] == ['divSchemes']) or x.get('table') == 'surfaceInterpolationScheme':
            out['numerics.accuracy'] = '%s for %s' % (x.get('name') or x.get('value'), (path[1:] or [x.get('entry') or 'div(phi,U)'])[0])
        if file == 'system/fvSchemes' and path[:1] == ['gradSchemes']:
            out['numerics.gradient'] = x.get('value') or what
        if file == 'system/controlDict' and len(path) == 1:
            for form in {'endTime': ('run.endTime', 'run.iterations'), 'deltaT': ('run.deltaT',), 'writeInterval': ('run.writeInterval', 'run.writeEvery'), 'writeFormat': ('run.writeFormat',), 'purgeWrite': ('run.keepLast',),
                         'maxCo': ('run.maxCo',), 'adjustTimeStep': ('run.adjustTimeStep',)}.get(path[0], ()):
                out[form] = x.get('value')
        if file == 'system/fvSolution' and path[:1] == ['relaxationFactors']:
            out['numerics.relaxation'] = '%s %s' % (path[-1], x.get('value'))
    return out


def course(x):
    t, s = x.get('time'), x.get('space')
    return ' and '.join(q for q in (
        {'table': 'a time table', 'file': 'a time table from a file', 'sine': 'a sinusoidal variation in time', 'ramp': 'a ramp', 'square': 'a square wave in time', 'text': 'an OpenFOAM function'}.get((t or {}).get('kind'), '') if t else '',
        {'parabolic': 'a parabolic profile', 'power': 'a power-law profile', 'line': 'a tabulated profile along a line', 'formula': 'a formula'}.get((s or {}).get('kind'), '') if s else '') if q)


CONVECTION = ['upwind', 'linearUpwind grad(%s)', 'limitedLinear 1', 'linear', 'LUST grad(%s)', 'vanLeer', 'vanAlbada', 'MUSCL', 'QUICK', 'SuperBee', 'Minmod', 'Gamma 0.5', 'SFCD', 'cubic', 'midPoint', 'filteredLinear2 0.2 0']


def direct(ctx, files):
    """The direct choices beside the form: schemes per term, solver of each field, relaxation, splitting, writing. Each with
    the text of now and the usual ones; set as a single setting (file and path)."""
    F = lambda n: files.get(region_file(ctx, n)) or files.get(n) or ''
    sch, sol, con, dec = F('system/fvSchemes'), F('system/fvSolution'), F('system/controlDict'), F('system/decomposeParDict')
    own = {(place_of(x)[0], tuple(place_of(x)[1])): x['id'] for x in active(ctx.m) if x.get('file') and not x.get('table') and 'value' in x}
    out = []

    def one(group, file, path, label, options=(), help='', text=None):
        v = FT.get(text if text is not None else F(file), path)
        out.append({'group': group, 'file': file, 'path': path, 'label': label, 'value': v if v is not None else '', 'options': [o for o in dict.fromkeys(options)], 'help': help, 'own': own.get((file, tuple(path)))})
    b = 'bounded ' if ctx.steady else ''
    one('Schemes', 'system/fvSchemes', ['ddtSchemes', 'default'], 'Time (ddt)', ['steadyState'] if ctx.steady else ['Euler', 'backward', 'CrankNicolson 0.9', 'CrankNicolson 1', 'localEuler', 'bounded Euler'],
        'Euler is first order and robust, backward and CrankNicolson are second order. CrankNicolson 0.9 is the recommended stable blend (1 is pure Crank-Nicolson).')
    terms = [k for k, kind in FT.keys(sch, ['divSchemes']) if kind == 'value' and (k.startswith('div(phi') or k == 'default')]
    for k in terms:
        m = re.match(r'div\(phi\w*,(\w+)', k)
        f = m.group(1) if m else 'U'
        one('Schemes', 'system/fvSchemes', ['divSchemes', k], 'Convection of ' + f if m else 'Convection, all others', [(b if m else '') + 'Gauss ' + (c % f if '%s' in c else c) for c in CONVECTION] if m else ['none', 'Gauss linear'],
            'upwind is first order and robust; linearUpwind and limitedLinear are second order; linear (central) suits LES.' + (' "bounded" helps a steady run converge.' if b else ''))
    one('Schemes', 'system/fvSchemes', ['gradSchemes', 'default'], 'Gradients (grad)', ['Gauss linear', 'leastSquares', 'cellLimited Gauss linear 1', 'cellLimited leastSquares 1', 'cellMDLimited Gauss linear 0.5', 'faceLimited Gauss linear 1', 'fourth'], 'The number after a limiter: 1 limits fully (robust), 0 not at all.')
    one('Schemes', 'system/fvSchemes', ['laplacianSchemes', 'default'], 'Diffusion (laplacian)', ['Gauss linear corrected', 'Gauss linear limited corrected 0.5', 'Gauss linear limited corrected 0.33', 'Gauss linear orthogonal', 'Gauss linear uncorrected'],
        'corrected is second order on any mesh; limited corrected 0.33 to 0.5 is more stable on highly non-orthogonal cells.')
    one('Schemes', 'system/fvSchemes', ['snGradSchemes', 'default'], 'Face-normal gradient (snGrad)', ['corrected', 'limited corrected 0.5', 'limited corrected 0.33', 'orthogonal', 'uncorrected'], 'Normally the same as for diffusion.')
    one('Schemes', 'system/fvSchemes', ['interpolationSchemes', 'default'], 'Interpolation to faces', ['linear', 'midPoint', 'cubic', 'pointLinear'], 'linear is the standard choice.')
    one('Schemes', 'system/fvSchemes', ['wallDist', 'method'], 'Wall distance', ['meshWave', 'Poisson', 'advectionDiffusion'], 'meshWave is accurate and fast.')
    fields = [f for f in ('p', 'p_rgh', 'U') if f in ctx.fields] + ([ctx.energy] if getattr(ctx, 'energy', None) and ctx.compressible else []) + list(ctx.tfields)
    for f in dict.fromkeys(fields):
        if FT.get(sol, ['solvers', f]) is None:
            continue
        p = f.startswith('p')
        now = FT.get(sol, ['solvers', f, 'solver']) or ''
        one('Linear solvers', 'system/fvSolution', ['solvers', f, 'solver'], 'Solver of ' + f, ['GAMG', 'PCG', 'smoothSolver', 'PBiCGStab'] if p and not ctx.compressible else ['GAMG', 'PBiCGStab', 'smoothSolver'] if p else ['smoothSolver', 'PBiCGStab', 'GAMG'],
            'GAMG (multigrid) is the fastest for pressure on most meshes; it needs a smoother. PCG and PBiCGStab need a preconditioner.')
        if now in ('PCG', 'PBiCGStab', 'PBiCG', 'PBiCGStab', 'PPCG'):
            one('Linear solvers', 'system/fvSolution', ['solvers', f, 'preconditioner'], 'Preconditioner of ' + f, ['DIC', 'FDIC', 'diagonal', 'none'] if p and not ctx.compressible else ['DILU', 'diagonal', 'none'], 'DIC for pressure, DILU for the others.')
        else:
            one('Linear solvers', 'system/fvSolution', ['solvers', f, 'smoother'], 'Smoother of ' + f, ['GaussSeidel', 'symGaussSeidel', 'DICGaussSeidel', 'DIC'] if p and not ctx.compressible else ['symGaussSeidel', 'GaussSeidel', 'DILU', 'DILUGaussSeidel'], 'GaussSeidel is the standard choice.')
        one('Linear solvers', 'system/fvSolution', ['solvers', f, 'tolerance'], 'Tolerance of ' + f, [], 'The residual at which the solver of this equation stops; 1e-6 to 1e-8 is typical.')
        one('Linear solvers', 'system/fvSolution', ['solvers', f, 'relTol'], 'Relative tolerance of ' + f, [], 'The solver stops when the residual has been reduced by this factor: 0.1 or 0.01 for a steady run, 0 in the last corrector of a transient one.')
        if FT.get(sol, ['solvers', f + 'Final']) is not None:
            one('Linear solvers', 'system/fvSolution', ['solvers', f + 'Final', 'relTol'], 'Relative tolerance of %s, last corrector' % f, [], '0 (solve to the tolerance) preserves the temporal accuracy of a transient run.')
    for sec, label in (('fields', 'field'), ('equations', 'equation')):
        for k, kind in FT.keys(sol, ['relaxationFactors', sec]):
            if kind == 'value':
                one('Relaxation', 'system/fvSolution', ['relaxationFactors', sec, k], 'Relaxation, %s %s' % (label, k.strip('"').replace('.*', 'all others') or k), [], 'Under-relaxation factor: the fraction of the new value that is applied; smaller is more stable but slower. SIMPLE: 0.3 for p, 0.7 for the others; SIMPLEC: 1 for p, 0.9.')
    alg = next((a for a in ('PIMPLE', 'SIMPLE', 'PISO') if FT.get(sol, [a]) is not None), 'PIMPLE')
    for k, h in (('nOuterCorrectors', 'Outer correctors per time step; more than 1 allows larger time steps.'), ('nCorrectors', 'Pressure correctors per outer corrector; 1 for steady, 2 or 3 for transient runs.'), ('nNonOrthogonalCorrectors', 'Additional pressure solves that correct for mesh non-orthogonality; 0 to 2.'), ('momentumPredictor', 'Solve the momentum equation before the pressure; "no" is recommended for very low Reynolds numbers or multiphase flow.')):
        one('Algorithm', 'system/fvSolution', [alg, k], k, ['yes', 'no'] if k == 'momentumPredictor' else [], h)
    one('Files and cores', 'system/decomposeParDict', ['method'], 'Domain decomposition method', ['scotch', 'hierarchical', 'simple', 'random'], 'scotch minimises the number of processor faces automatically. hierarchical and simple split by coordinate direction and need the number of subdomains below.')
    if (FT.get(dec, ['method']) or '') in ('hierarchical', 'simple'):
        one('Files and cores', 'system/decomposeParDict', [FT.get(dec, ['method']) + 'Coeffs', 'n'], 'Subdomains in x, y and z', [], 'Their product must be the number of cores, such as (4 2 1) for 8.')
    one('Files and cores', 'system/controlDict', ['writeFormat'], 'Result file format', ['binary', 'ascii'], 'binary is smaller, faster and exact; ascii is human-readable.')
    one('Files and cores', 'system/controlDict', ['writePrecision'], 'Write precision', [], 'Significant digits in ascii files; 8 is typical, 12 or more for an exact restart.')
    one('Files and cores', 'system/controlDict', ['writeCompression'], 'Compress result files', ['off', 'on'], 'Only useful for ascii files; the page reads both.')
    one('Files and cores', 'system/controlDict', ['timePrecision'], 'Time name precision', [], 'Significant digits in the names of the time folders; increase it if two times would get the same name.')
    one('Files and cores', 'system/controlDict', ['runTimeModifiable'], 'Run-time modifiable', ['yes', 'no'], 'With yes, OpenFOAM applies changes to controlDict, fvSolution and fvSchemes while it runs.')
    return out


def page(ctx, files):
    """What the page needs of the extras: the list with each one's place, text and faults, the direct choices, the values
    that can vary, the inputs of the form that are replaced."""
    try:
        cat = catalogue(version())
    except ExtrasError as e:
        return {'error': str(e), 'items': []}
    items = []
    for x in listed(ctx.m):
        q = dict(x)
        try:
            q['faults'] = check_item(ctx, x, cat)
        except Exception as e:                       # noqa: BLE001
            q['faults'] = ['could not be checked: %s' % e]
        q['label'] = label_of(x)
        try:
            if x.get('vary'):
                q['place'] = x['vary']
                q['what'] = 'varies: ' + course(x)
                q['shown'] = '\n'.join('0/%s, %s\n%s' % (f, p, body) for f, p, body in vary_conditions(ctx, x))
            elif x.get('start'):
                q['place'], q['what'] = 'initial condition', 'formula' if x['start'] == 'formula' else 'values in a ' + (x.get('shape') or {}).get('type', 'box')
                q['shown'] = x.get('text') or ', '.join('%s = %s' % z for z in (x.get('set') or {}).items())
            else:
                file, path = place_of(x)
                q['place'] = file + (' > ' + ' > '.join(path) if path else '')
                q['what'] = '%s, %s' % (x['name'], ((PLACES.get(x['table']) or {}).get('label') or part_of(cat, x['table'])).lower()) if x.get('table') else 'setting' if x.get('text') is None else 'text'
                q['shown'] = item_body(cat, x) if x.get('table') and not (PLACES.get(x['table']) or {}).get('scheme') else x.get('text') if x.get('text') is not None else str(x.get('value', '') or x.get('name', ''))
        except (ExtrasError, KeyError) as e:
            q.setdefault('faults', []).append(str(e))
            q.setdefault('place', '')
        items.append(q)
    return {'items': items, 'touches': touches(ctx), 'direct': direct(ctx, files) if files else [], 'varying': varying(ctx), 'fields': fields_of(ctx), 'patches': [p['name'] for p in ctx.patches],
            'zones': zones(ctx), 'solver': ctx_solver(ctx), 'version': cat['openfoam'], 'steady': bool(ctx.iterating), 'tables': tables(cat), 'files': sorted(files or {})}


QUICK = [  # (name on the page, table, model, entry, starting values): the function objects and models asked for most
    ('Mean and fluctuations', 'functionObject', 'fieldAverage', 'fieldAverage1', {'writeControl': 'writeTime', 'fields': '\n(\n    U { mean on; prime2Mean on; base time; }\n    p { mean on; prime2Mean on; base time; }\n)'}),
    ('Point probes', 'functionObject', 'probes', 'probes1', {'fields': '(p U)', 'probeLocations': '(@mid)', 'writeControl': 'timeStep', 'writeInterval': '1'}),
    ('Line probe', 'functionObject', 'sets', 'line1', {'writeControl': 'writeTime', 'interpolationScheme': 'cellPoint', 'setFormat': 'raw', 'fields': '(p U)', 'sets': '\n(\n    line { type lineUniform; axis distance; start @from; end @to; nPoints 100; }\n)'}),
    ('Plane section', 'functionObject', 'surfaces', 'plane1', {'writeControl': 'writeTime', 'interpolationScheme': 'cellPoint', 'surfaceFormat': 'vtk', 'fields': '(p U)', 'surfaces': '\n(\n    plane { type cuttingPlane; planeType pointAndNormal; point @mid; normal @along; interpolate yes; }\n)'}),
    ('Flow rate through a patch', 'functionObject', 'surfaceFieldValue', 'flow1', {'patch': '@out', 'operation': 'sum', 'fields': '(phi)', 'writeFields': 'no', 'writeControl': 'timeStep', 'writeInterval': '1'}),
    ('Pressure difference between two patches', 'functionObject', 'fieldValueDelta', 'dp1', {'writeControl': 'timeStep', 'writeInterval': '1', 'operation': 'subtract',
        'region1': '{ type surfaceFieldValue; patch @in; operation areaAverage; fields (p); writeFields no; log no; }', 'region2': '{ type surfaceFieldValue; patch @out; operation areaAverage; fields (p); writeFields no; log no; }'}),
    ('Residuals', 'functionObject', 'residuals', 'residuals1', {'fields': '(p U)', 'writeControl': 'timeStep', 'writeInterval': '1'}),
    ('Passive scalar (dye)', 'functionObject', 'scalarTransport', 'dye', {'field': 's', 'diffusivity': 'constant', 'D': '1e-09', 'schemesField': 's', 'writeControl': 'writeTime'}),
    ('Mean age of the fluid', 'functionObject', 'age', 'age1', {'writeControl': 'writeTime'}),
    ('Thermal comfort (PMV, PPD)', 'functionObject', 'comfort', 'comfort1', {'writeControl': 'writeTime'}),
    ('y+', 'functionObject', 'yPlus', 'yPlus1', {'writeControl': 'writeTime'}),
    ('Wall shear stress', 'functionObject', 'wallShearStress', 'wallShearStress1', {'writeControl': 'writeTime'}),
    ('Heat flux through walls', 'functionObject', 'wallHeatFlux', 'wallHeatFlux1', {'writeControl': 'writeTime'}),
    ('Q criterion', 'functionObject', 'Q', 'Q1', {'writeControl': 'writeTime'}),
    ('Vorticity', 'functionObject', 'vorticity', 'vorticity1', {'writeControl': 'writeTime'}),
    ('Heat source in a zone', 'fvModel', 'heatSource', 'heater', {'cellZone': 'all', 'Q': '100'}),
    ('Porous zone', 'fvModel', 'porosityForce', 'porous', {'porosityForceCoeffs/type': 'DarcyForchheimer', 'porosityForceCoeffs/cellZone': '@zone', 'porosityForceCoeffs/d': '(1e7 1e7 1e7)', 'porosityForceCoeffs/f': '(0 0 0)',
        'porosityForceCoeffs/coordinateSystem': '{\n    type            cartesian;\n    origin          (0 0 0);\n    coordinateRotation { type axesRotation; e1 (1 0 0); e2 (0 1 0); }\n}'}),
    ('Prescribed mean velocity (periodic flow)', 'fvConstraint', 'meanVelocityForce', 'momentumSource', {'cellZone': 'all', 'Ubar': '(1 0 0)', 'relaxation': '0.2'}),
    ('Temperature limits', 'fvConstraint', 'limitTemperature', 'limitT', {'cellZone': 'all', 'min': '200', 'max': '500'}),
    ('Cell zone (box)', 'zoneGenerator', 'box', 'zone1', {'zoneType': 'cell', 'box': '@box'}),
]


NEEDS_HEAT = {('functionObject', 'comfort'), ('functionObject', 'wallHeatFlux'), ('functionObject', 'wallHeatTransferCoeff'), ('fvModel', 'heatSource'), ('fvModel', 'heatTransfer'),
              ('fvModel', 'heatTransferLimitedPhaseChange'), ('fvConstraint', 'limitTemperature'), ('fvConstraint', 'fixedTemperature')}


def with_patches(values, ctx):
    """Starting values with the names of this mesh: @in the patch the flow comes in by, @out the one it leaves by."""
    names = [p['name'] for p in ctx.patches] if ctx is not None else []
    roles = {p: str((ctx.m['boundaries'].get(p) or {}).get('role', '')) for p in names} if names else {}
    a = next((p for p in names if re.search('inlet', roles[p], re.I)), names[0] if names else 'inlet')
    b = next((p for p in names if re.search('outlet', roles[p], re.I)), next((p for p in names if p != a), a))
    # the middle of the mesh, and its ends along x: a line and a plane that begin where the flow is
    lo, hi = (ctx.quality.get('bounds') if ctx is not None else None) or [[0, 0, 0], [1, 1, 1]]
    mid = [(p + q) / 2 for p, q in zip(lo, hi)]
    long = max(range(3), key=lambda i: hi[i] - lo[i])
    ends = [[(e[i] if i == long else mid[i]) for i in range(3)] for e in (lo, hi)]
    zone = next((z for z in zones(ctx) if z != 'all'), '') if ctx is not None else ''
    say = lambda v: '(%s)' % ' '.join('%.6g' % q for q in v)
    swap = {'@in': a, '@out': b, '@mid': say(mid), '@from': say(ends[0]), '@to': say(ends[1]), '@along': say([float(i == long) for i in range(3)]), '@box': say(lo) + ' ' + say(mid), '@zone': zone}
    return {k: re.sub(r'@\w+', lambda m: swap.get(m.group(0), m.group(0)), v) for k, v in values.items()}


def quick(ctx=None):
    cat = catalogue(version())
    return [{'label': a, 'table': t, 'name': n, 'entry': e, 'values': with_patches(v, ctx)} for a, t, n, e, v in QUICK if (t, n) in cat['index'] and (ctx is None or 'T' in ctx.fields or (t, n) not in NEEDS_HEAT)]


FIELDS_OF_ITEM = ('table', 'name', 'entry', 'values', 'text', 'field', 'patch', 'file', 'path', 'value', 'vary', 'time', 'space', 'start', 'shape', 'set', 'on')


def edit(model, action, item=None, xid=None):
    """The list changed: add, set (what is given), remove, on, off. A single setting replaces the one at its place, an empty
    value takes it away; a value varies one way at a time. Returns (model, id)."""
    model = copy.deepcopy(model)
    xs = [dict(x) for x in listed(model)]
    if action in ('add', 'set'):
        new = {k: v for k, v in (item or {}).items() if k in FIELDS_OF_ITEM}
        if new.get('file') is not None and (not re.fullmatch(r'(0|constant|system)/[\w.\-/]+', str(new['file'])) or '..' in new['file']):
            raise ExtrasError('a case file is needed: 0/..., constant/... or system/...')
        for k in ('text', 'value', 'entry', 'patch', 'field'):
            if new.get(k) is not None and not isinstance(new[k], str):
                new[k] = str(new[k])
        if new.get('entry') and re.search(r'[\s;{}"]', new['entry']) and not re.fullmatch(r'"[^"]*"', new['entry']):
            raise ExtrasError('the name "%s" cannot be used: letters, digits, _ and brackets, no spaces' % new['entry'])
        if 'values' in new:
            new['values'] = {str(k): '' if v is None else str(v) for k, v in dict(new['values']).items()}
    if action == 'add':
        same = None
        if new.get('vary'):
            same = next((x for x in xs if x.get('vary') == new['vary']), None)
        elif new.get('file') and 'value' in new:
            k = (new['file'], FT.path_of(new.get('path') or []))
            same = next((x for x in xs if x.get('file') and 'value' in x and (x['file'], FT.path_of(x.get('path') or [])) == k), None)
        elif new.get('table') == 'fvPatchField':
            same = next((x for x in xs if x.get('table') == 'fvPatchField' and (x.get('field'), x.get('patch')) == (new.get('field'), new.get('patch'))), None)
        if same:
            xid = same['id']
            xs = [x for x in xs if x is not same]
        if new.get('file') and 'value' in new and new['value'].strip() == '':
            model['extras'] = xs
            return model, None
        taken = {x['id'] for x in xs}
        xid = xid or next('x%d' % i for i in range(1, 100000) if 'x%d' % i not in taken)
        if new.get('table') and (PLACES.get(new['table']) or {}).get('named') and not new.get('entry'):
            new['entry'] = PLACES[new['table']].get('entry') or re.sub(r'\W', '_', new.get('name', 'entry'))
        if new.get('table') and new.get('entry') and new['table'] != 'linearSolver' and (PLACES.get(new['table']) or {}).get('named'):
            names = {x.get('entry') for x in xs if x.get('table') == new['table']}
            base, i = re.sub(r'\d+$', '', new['entry']) or 'entry', 2
            while new['entry'] in names:
                new['entry'], i = '%s%d' % (base, i), i + 1
        xs.append(dict({'id': xid, 'on': True}, **new))
    else:
        x = next((q for q in xs if q['id'] == xid), None)
        if x is None:
            raise ExtrasError('this entry no longer exists')
        if action == 'set':
            if new.get('text') is not None:
                x.pop('values', None)
            if new.get('values') is not None:
                x.pop('text', None)
            x.update({k: v for k, v in new.items() if v is not None})
            for k in [k for k, v in new.items() if v is None]:
                x.pop(k, None)
        elif action == 'remove':
            xs.remove(x)
        elif action in ('on', 'off'):
            x['on'] = action == 'on'
        else:
            raise ExtrasError('unknown action %s' % action)
    model['extras'] = xs
    if not xs:
        model.pop('extras')
    return model, xid


BASE_MODELS = (({'gammaInt', 'ReThetat'}, 'kOmegaSSTLM'), ({'kl', 'kt'}, 'kkLOmega'), ({'omega'}, 'kOmegaSST'), ({'epsilon'}, 'kEpsilon'), ({'nuTilda'}, 'SpalartAllmaras'))


def base_turbulence(options, item):
    """The turbulence model of the form whose fields an added RANS or LES model uses (its fields, wall conditions and
    schemes are then there), or None."""
    if not item or item.get('table') not in ('RAS', 'LES'):
        return None
    if item['table'] == 'LES':
        return 'WALE' if 'WALE' in options else None
    e = lookup(catalogue(version()), 'RAS', item.get('name'))
    need = set(turbulence_fields(e))
    for fields, name in BASE_MODELS:
        if fields <= need and name in options:
            return name
    return None


# --------------------------------------------- files only the extras need --
def own_files(ctx):
    """The files of the case the extras write into or bring along."""
    out = set()
    for x in active(ctx.m):
        if x.get('vary') or x.get('start') == 'formula':
            continue
        if x.get('start') == 'shape':
            out.add(region_file(ctx, 'system/setFieldsDict'))
            continue
        try:
            out.add(region_file(ctx, place_of(x)[0]))
        except ExtrasError:
            continue
        out |= {region_file(ctx, f) for f in (PLACES.get(x.get('table')) or {}).get('also') or {}}
        out |= {region_file(ctx, '0/' + f) for f in new_fields(ctx, x, ctx.fields)}
        if needs_gravity(x):
            out.add(region_file(ctx, 'constant/g'))
    return out


def stale(ctx, names):
    """The files an earlier write left: not those the extras use now, but those they brought along and use no more."""
    own = own_files(ctx)
    left = [n for n in ctx.m.get('extraFiles') or [] if n not in own and n not in names and (Path(ctx.case) / n).is_file()]
    return [n for n in names if n not in own] + left


def recorded(case, model, files):
    """The model with the list of files that only the extras brought (to take them away when the extras go)."""
    import setup
    model = copy.deepcopy(model)
    plain = {k: v for k, v in model.items() if k not in ('extras', 'extraFiles')}
    form = set(setup.generate(case, plain))
    out = sorted(n for n in files if n not in form)
    model.pop('extraFiles', None)
    if out:
        model['extraFiles'] = out
    return model


def needs_gravity(x):
    if (x.get('table'), x.get('name')) == ('fvModel', 'buoyancyForce'):
        return True
    try:
        return bool(x.get('table')) and bool((catalogue(version())['index'].get((x['table'], x['name'])) or {}).get('tried', {}).get('gravity'))
    except ExtrasError:
        return False


# ---------------------------------------------------- curves of the run --
def answered(ctx, out):
    """The warnings of the form that something added has dealt with: a flow driven by a force, by its start values or by
    a condition of its own is driven, although the form has no inlet for it."""
    drives = any((x.get('table') in ('fvModel', 'fvConstraint') and re.search(r'velocityforce|momentum|actuation|propeller|rotor|acceleration|buoyancy', x.get('name', ''), re.I))
                 or (x.get('start') and (x.get('field') == 'U' or 'U' in (x.get('set') or {})))
                 or (x.get('table') == 'fvPatchField' and x.get('field') in ('U', 'p', 'p_rgh')) for x in active(ctx.m))
    return [q for q in out if not (drives and q['message'].startswith('nothing drives the flow'))]


def curves(case, ctx, thin=lambda rows: rows):
    """The histories the added function objects wrote (postProcessing/<entry>/<time>/*.dat), as the page plots them."""
    out = []
    pp = Path(case) / 'postProcessing' / ctx.fluid_region if getattr(ctx, 'fluid_region', None) else Path(case) / 'postProcessing'
    for x in active(ctx.m):
        if x.get('table') != 'functionObject':
            continue
        d = pp / x.get('entry', '')
        if not d.is_dir() or x['name'] in ('sets', 'surfaces', 'forces'):
            continue
        times = sorted((q for q in d.iterdir() if q.is_dir() and re.fullmatch(r'[-\d.e+]+', q.name)), key=lambda q: float(q.name))
        names = sorted({f.name for t in times for f in t.iterdir() if f.is_file() and f.suffix in ('.dat', '')})
        for name in names[:6]:
            rows, head = {}, []
            for t in times:
                f = t / name
                if not f.is_file() or f.stat().st_size > 80_000_000:
                    continue
                for line in f.read_text(errors='replace').splitlines():
                    if line.startswith('#'):
                        if re.match(r'#\s*Time\b', line):
                            head = re.split(r'\t+|\s{2,}', line[1:].strip())
                        continue
                    q = line.replace('(', ' ').replace(')', ' ').split()
                    try:
                        rows[float(q[0])] = [float(v) for v in q[1:]]
                    except (ValueError, IndexError):
                        continue
            rows = thin([(k, v) for k, v in sorted(rows.items())])
            if not rows:
                continue
            width = min(len(rows[-1][1]), 12)
            points = x['name'] == 'probes'
            heads = head[1:] if len(head) - 1 == len(rows[-1][1]) else []
            vector = points and width % 3 == 0 and name in ('U', 'UMean')
            series = []
            for i in range(width):
                label = ('point ' if points and heads[i].isdigit() else '') + heads[i] if heads else ('point %d %s' % (i // 3, 'xyz'[i % 3]) if vector else 'point %d' % i if points else name.split('.')[0] + (' %d' % (i + 1) if width > 1 else ''))
                pairs = [(a, v[i]) for a, v in rows if len(v) > i and math.isfinite(v[i])]
                if pairs:
                    series.append({'name': label, 'time': [a for a, _ in pairs], 'y': [b for _, b in pairs]})
            if series:
                out.append({'id': 'extra_%s_%s' % (x['id'], re.sub(r'\W', '_', name)), 'name': '%s: %s' % (x['entry'], name.replace('.dat', '')), 'kind': 'extra', 'quantity': name.replace('.dat', ''),
                            'unit': {'U': 'm/s', 'UMean': 'm/s', 'T': 'K', 'k': 'm2/s2', 'p': 'Pa' if ctx.compressible or ctx.vof else 'pressure / density, m2/s2'}.get(name, '') if points else '', 'what': '%s (%s)' % (x['name'], name), 'series': series})
    return out
