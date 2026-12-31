#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Models, settings, courses and start values beyond the form ("More models and settings" of the Simulation tab).

Works on a made-up case (a boundary file and, for the formulas, a mesh of two cells), without OpenFOAM: what is written
into the case files, that the files of the form keep their text, what is checked, and that taking an entry away brings the
form's own text back."""
import math
import os
import re
import sys
import tempfile
import unittest
from pathlib import Path

os.environ.setdefault('MESHER_OPENFOAM_VERSION', '14')
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tools' / 'solver'))
import extras    # noqa: E402
import formulas  # noqa: E402
import setup     # noqa: E402
FT = extras.FT

# two cells of 1 m in a row along x: inlet at x = 0, outlet at x = 2, walls around
POINTS = [(x, y, z) for x in (0, 1, 2) for y in (0, 1) for z in (0, 1)]
FACES = [(4, 6, 7, 5), (0, 1, 3, 2), (8, 10, 11, 9), (0, 4, 5, 1), (4, 8, 9, 5), (2, 3, 7, 6), (6, 7, 11, 10), (0, 2, 6, 4), (4, 6, 10, 8), (1, 5, 7, 3), (5, 9, 11, 7)]
OWNER, NEIGHBOUR = [0, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1], [1]

# models asked for most, with what they need, read by hand in the sources of OpenFOAM 14 (src/): table, name, needed,
# one of these, {needed only sometimes: when}, some that can be left out: {name: usual value}
KNOWN = [
    ('fvModel', 'heatSource', 'cellZone', 'q Q', {}, {}),                                                      # fvModels/general/heatSource
    ('fvModel', 'semiImplicitSource', 'cellZone volumeMode sources', '', {}, {}),
    ('fvModel', 'massSource', 'cellZone massFlowRate', '', {}, {'phase': '', 'rho': 'rho'}),
    ('fvModel', 'actuationDisk', 'cellZone diskDir Cp Ct diskArea upstreamPoint', '', {}, {'U': 'U'}),
    ('fvModel', 'effectivenessHeatExchanger', 'cellZone secondaryMassFlowRate secondaryInletT primaryInletT effectiveness faceZone', '', {}, {'U': 'U', 'T': 'T', 'phi': 'phi'}),
    ('fvConstraint', 'meanVelocityForce', 'cellZone Ubar', '', {}, {'U': 'U', 'relaxation': '1'}),               # fvConstraints
    ('fvConstraint', 'limitTemperature', 'cellZone min max', '', {}, {'phase': ''}),
    ('fvConstraint', 'limitMag', 'cellZone field max', '', {}, {}),
    ('fvConstraint', 'fixedTemperature', 'cellZone mode', '', {'temperature': 'mode is uniform'}, {'phase': '', 'T': 'T'}),
    ('functionObject', 'forces', 'CofR', 'patches patch', {'rhoInf': 'rho is rhoInf'}, {'p': 'p', 'U': 'U', 'pRef': '0'}),       # functionObjects/forces
    ('functionObject', 'forceCoeffs', 'CofR liftDir dragDir pitchAxis magUInf rhoInf lRef Aref', 'patches patch', {}, {'p': 'p', 'U': 'U'}),
    ('functionObject', 'probes', 'fields probeLocations', '', {}, {'fixedLocations': 'yes', 'interpolationScheme': 'cell'}),         # sampling/probes
    ('functionObject', 'surfaceFieldValue', 'fields operation writeFields', 'patch patches faceZone sampledSurface', {'surfaceFormat': 'writeFields is yes'}, {'weightField': ''}),
    ('functionObject', 'volFieldValue', 'cellZone fields operation writeFields', '', {}, {'scaleFactor': '1'}),
    ('functionObject', 'fieldAverage', 'fields', '', {}, {'mean': 'yes', 'prime2Mean': 'no', 'base': 'time'}),
    ('functionObject', 'yPlus', '', '', {}, {'phase': ''}),
    ('functionObject', 'wallShearStress', '', '', {}, {'patches': '', 'phase': ''}),
    ('functionObject', 'Q', '', '', {}, {}),
    ('functionObject', 'scalarTransport', 'diffusivity', '', {'D': 'diffusivity is constant', 'alphal': 'diffusivity is viscosity', 'alphat': 'diffusivity is viscosity'}, {'field': 's'}),
    ('functionObject', 'age', '', '', {}, {'diffusion': 'no'}),
    ('fvPatchField', 'fixedValue', 'value', '', {}, {}),                                                       # finiteVolume/fields/fvPatchFields
    ('fvPatchField', 'inletOutlet', 'inletValue', '', {}, {'phi': 'phi'}),
    ('fvPatchField', 'totalPressure', 'p0', '', {}, {'psi': 'none', 'U': 'U'}),
    ('fvPatchField', 'uniformTotalPressure', 'p0', '', {}, {'psi': 'none', 'U': 'U'}),
    ('fvPatchField', 'fixedMean', 'meanValue', '', {}, {}),
    ('fvPatchField', 'pressureInletOutletVelocity', '', '', {}, {'phi': 'phi', 'tangentialVelocity': ''}),
    ('fvPatchField', 'flowRateInletVelocity', '', 'meanVelocity volumetricFlowRate massFlowRate', {}, {'rhoInlet': '', 'profile': ''}),
    ('fvPatchField', 'turbulentIntensityKineticEnergyInlet', 'intensity value', '', {}, {'U': 'U', 'phi': 'phi'}),
    ('fvPatchField', 'externalTemperature', 'value', '', {'Ta': 'h is given or emissivity is given'}, {'Q': '', 'q': '', 'h': '', 'emissivity': ''}),
    ('fvPatchField', 'waveTransmissive', 'gamma', '', {'fieldInf': 'lInf is given'}, {'psi': 'psi', 'lInf': ''}),
    ('fvPatchField', 'partialSlip', 'valueFraction', '', {}, {}),
    ('fvPatchField', 'porousBafflePressure', 'patchType D I length jump', '', {}, {'phi': 'phi', 'rho': 'rho'}),       # MomentumTransportModels
    ('LES', 'WALE', 'delta', '', {}, {'Ck': '0.094', 'Cw': '0.325'}),
    ('RAS', 'kOmegaSST', '', '', {}, {'betaStar': '0.09', 'a1': '0.31', 'F3': 'no'}),
    ('linearSolver', 'GAMG', 'smoother', '', {}, {'nPreSweeps': ''}),                                            # OpenFOAM/matrices/lduMatrix/solvers
    ('linearSolver', 'PBiCGStab', 'preconditioner', '', {}, {}),
    ('zoneGenerator', 'cylinder', 'point1 point2 radius', '', {}, {}),                                         # meshTools/zoneGenerators
]


def foam(cls, name, body):
    return 'FoamFile { format ascii; class %s; object %s; }\n%s\n' % (cls, name, body)


class ExtrasTest(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.case = Path(scratch.name)
        m = self.case / 'constant/polyMesh'
        m.mkdir(parents=True)
        lst = lambda q: '%d\n(\n%s\n)' % (len(q), '\n'.join(str(x) for x in q))
        (m / 'boundary').write_text('3\n(\ninlet { type patch; nFaces 1; startFace 1; }\noutlet { type patch; nFaces 1; startFace 2; }\nwalls { type wall; nFaces 8; startFace 3; }\n)\n')
        (m / 'points').write_text(foam('vectorField', 'points', lst(['(%g %g %g)' % p for p in POINTS])))
        (m / 'faces').write_text(foam('faceList', 'faces', lst(['4(%d %d %d %d)' % f for f in FACES])))
        (m / 'owner').write_text(foam('labelList', 'owner', lst(OWNER)))
        (m / 'neighbour').write_text(foam('labelList', 'neighbour', lst(NEIGHBOUR)))
        self.model = setup.defaults(self.case)
        for path, value in [('physics.time', 'transient'), ('boundaries.inlet.role', 'velocityInlet'), ('boundaries.inlet.speed', 2.0), ('boundaries.outlet.role', 'pressureOutlet'),
                            ('boundaries.walls.role', 'wall')]:
            self.set(path, value)
        self.plain = setup.generate(self.case, self.model)

    def set(self, path, value):
        self.model = setup.set_value(self.case, self.model, path, value)

    def add(self, **item):
        self.model, xid = extras.edit(self.model, 'add', item)
        return xid

    def files(self):
        return setup.generate(self.case, self.model)

    def said(self):
        return ' '.join(p['message'] for p in setup.problems(self.case, self.model))

    def changed(self):
        f = self.files()
        return sorted(n for n in set(f) | set(self.plain) if f.get(n) != self.plain.get(n))

    # ------------------------------------------------------------- merging --
    def test_nothing_added_changes_nothing(self):
        self.model['extras'] = []
        self.assertEqual(self.files(), self.plain)
        xid = self.add(table='functionObject', name='yPlus', entry='yPlus1', values={})
        self.model, _ = extras.edit(self.model, 'off', xid=xid)
        self.assertEqual(self.files(), self.plain)
        self.model, _ = extras.edit(self.model, 'remove', xid=xid)
        self.assertEqual(self.files(), self.plain)

    def test_a_setting_wins_and_the_rest_keeps_its_text(self):
        self.add(file='system/fvSolution', path=['solvers', 'p', 'relTol'], value='0.003')
        now, was = self.files()['system/fvSolution'], self.plain['system/fvSolution']
        self.assertEqual(self.changed(), ['system/fvSolution'])
        a, b = was.splitlines(), now.splitlines()
        self.assertEqual(len(a), len(b))
        self.assertEqual(sum(x != y for x, y in zip(a, b)), 1)
        self.assertEqual(FT.get(now, ['solvers', 'p', 'relTol']), '0.003')
        # a field that shares its settings with others gets its own, the others keep theirs
        self.add(file='system/fvSolution', path=['solvers', 'U', 'relTol'], value='0.02')
        t = self.files()['system/fvSolution']
        self.assertEqual((FT.get(t, ['solvers', 'U', 'relTol']), FT.get(t, ['solvers', 'k', 'relTol'])), ('0.02', FT.get(was, ['solvers', 'k', 'relTol'])))

    def test_the_page_names_the_input_that_is_replaced(self):
        self.add(file='system/controlDict', path=['deltaT'], value='1e-5')
        page = extras.page(setup.Ctx(self.case, self.model), self.files())
        self.assertIn('run.deltaT', page['touches'])
        self.assertEqual([x['place'] for x in page['items']], ['system/controlDict > deltaT'])

    def test_a_scheme_and_a_time_scheme(self):
        self.add(file='system/fvSchemes', path=['ddtSchemes', 'default'], value='CrankNicolson 0.9')
        self.add(table='surfaceInterpolationScheme', name='limitedLinear', entry='div(phi,U)', values={'arguments': '1'})
        f = self.files()['system/fvSchemes']
        self.assertEqual(FT.get(f, ['ddtSchemes', 'default']), 'CrankNicolson 0.9')
        self.assertEqual(FT.get(f, ['divSchemes', 'div(phi,U)']), 'Gauss limitedLinear 1')

    def test_a_source_in_a_zone_of_its_own(self):
        self.add(table='zoneGenerator', name='box', entry='heater', values={'zoneType': 'cell', 'box': '(0 0 0) (1 1 1)'})
        self.add(table='fvConstraint', name='meanVelocityForce', entry='push', values={'cellZone': 'heater', 'Ubar': '(1 0 0)'})
        f = self.files()
        self.assertEqual(self.changed(), ['constant/zonesGenerator', 'system/fvConstraints'])
        self.assertEqual(FT.get(f['system/fvConstraints'], ['push', 'type']), 'meanVelocityForce')
        self.assertIn('heater', extras.zones(setup.Ctx(self.case, self.model)))
        self.assertNotIn('push', self.said())

    def test_function_objects_come_after_those_of_the_form(self):
        self.add(table='functionObject', name='fieldAverage', entry='mean', values={'writeControl': 'writeTime', 'fields': '( U { mean on; prime2Mean off; base time; } )'})
        f = self.files()['system/controlDict']
        self.assertEqual(FT.get(f, ['functions', 'mean', 'type']), 'fieldAverage')
        for name, _ in FT.keys(self.plain['system/controlDict'], ['functions']):
            self.assertEqual(FT.get(f, ['functions', name]), FT.get(self.plain['system/controlDict'], ['functions', name]))

    def test_any_condition_replaces_the_one_of_the_form(self):
        self.add(table='fvPatchField', name='fixedShearStress', patch='walls', field='U', values={'tau': '(0.1 0 0)'})
        f = self.files()['0/U']
        self.assertEqual(FT.get(f, ['boundaryField', 'walls', 'type']), 'fixedShearStress')
        self.assertEqual(FT.get(f, ['boundaryField', 'inlet']), FT.get(self.plain['0/U'], ['boundaryField', 'inlet']))

    def test_a_field_the_case_lacks_is_made(self):
        self.add(table='functionObject', name='scalarTransport', entry='dye', values={'field': 'dye', 'diffusivity': 'constant', 'D': '1e-5', 'schemesField': 'dye'})
        f = self.files()
        self.assertIn('0/dye', f)
        self.assertEqual({k for k, _ in FT.keys(f['0/dye'], ['boundaryField'])}, {'inlet', 'outlet', 'walls'})

    def test_text_with_macros_and_directives_is_kept(self):
        self.add(file='system/fvSolution', path=['solvers'], text='"(A|B).*"\n{\n    $U;\n    tolerance       1e-7;   // tight\n}')
        t = self.files()['system/fvSolution']
        self.assertIn('$U;', t)
        self.assertIn('// tight', t)
        self.assertEqual(FT.problems(t), [])

    # -------------------------------------------------------------- checks --
    def test_what_is_wrong_is_said_but_blocks_nothing(self):
        self.add(table='fvConstraint', name='meanVelocityForce', entry='push', values={'cellZone': 'all', 'relaxatoin': '0.2'})
        said = self.said()
        self.assertIn('Ubar', said)                       # needed and missing
        self.assertIn('relaxation', said)                 # "perhaps relaxation?"
        ours = [p for p in setup.problems(self.case, self.model) if 'push' in p['message']]
        self.assertTrue(ours and all(p.get('risk') or p.get('level') != 'error' for p in ours))
        self.assertIn('system/fvConstraints', self.files())

    def test_the_first_choices_fit_this_case(self):
        ctx = setup.Ctx(self.case, self.model)
        q = {x['label']: x for x in extras.quick(ctx)}
        self.assertEqual(q['Flow rate through a patch']['values']['patch'], 'outlet')
        self.assertFalse([k for x in q.values() for k in x['values'].values() if k.startswith('@') or '(@' in k])
        self.assertNotIn('Heat source in a zone', q)                        # (no temperature in this flow)
        self.set('physics.flow', 'compressible')
        self.assertIn('Heat source in a zone', {x['label'] for x in extras.quick(setup.Ctx(self.case, self.model))})

    def test_what_needs_a_temperature_or_a_named_zone_is_said(self):
        self.add(table='fvModel', name='heatSource', entry='heater', values={'cellZone': 'all', 'Q': '100'})
        self.assertIn('needs the temperature', self.said())
        self.add(table='fvModel', name='porosityForce', entry='bed', values={'porosityForceCoeffs/cellZone': 'all'})
        self.assertIn('a named cell zone', self.said())

    def test_the_age_of_the_fluid_gets_its_solver(self):
        self.add(table='functionObject', name='age', entry='age1', values={})
        f = self.files()
        self.assertIsNotNone(FT.get(f['system/fvSolution'], ['solvers', 'age']))
        self.assertIsNotNone(FT.get(f['system/fvSchemes'], ['divSchemes', 'div(phi,age)']))

    def test_a_wrong_number_is_said(self):
        self.add(table='fvConstraint', name='limitTemperature', entry='cap', values={'cellZone': 'all', 'min': '200', 'max': 'hot'})
        self.assertIn('hot', self.said())

    # -------------------------------------------------------------- courses --
    def test_an_inlet_over_time(self):
        self.add(vary='boundaries.inlet.speed', time={'kind': 'table', 'rows': '0 1\n1 3'})
        t = self.files()['0/U']
        self.assertEqual(self.changed(), ['0/U'])
        self.assertIn('table', FT.get(t, ['boundaryField', 'inlet']))
        self.add(vary='boundaries.inlet.speed', time={'kind': 'sine', 'mean': 2, 'amplitude': 0.5, 'frequency': 4})
        self.assertEqual(len(self.model['extras']), 1)              # a value varies one way at a time
        self.assertEqual(extras.time_value(setup.Ctx(self.case, self.model), self.model['extras'][0]['time'], 1 / 16.0), 2.5)

    def test_a_table_must_rise_in_time(self):
        self.add(vary='boundaries.inlet.speed', time={'kind': 'table', 'rows': '0 1\n0 3'})
        self.assertIn('increase', self.said())

    # ------------------------------------------------------------- formulas --
    def test_formulas_know_their_words_and_nothing_else(self):
        import numpy as np
        x = np.array([0.0, 0.5])
        f = extras.formula('sin(pi*x)^2 + 1', {'x': x}, 2)
        self.assertTrue(np.allclose(f, [1, 2]))
        for bad in ('__import__("os")', 'x.real', 'open("a")', 'x[0]', 'lambda: 1', 'q + 1'):
            with self.assertRaises(extras.ExtrasError):
                extras.formula(bad, {'x': x}, 2)

    def test_start_values_by_formula_at_the_cells(self):
        self.add(start='formula', field='U', text='x, 2*y, 0')
        setup.write(self.case, self.model)
        self.assertIn('formulas.py', extras.prerun(self.case, self.model))
        self.assertEqual(extras.prerun(self.case, self.model, continuing=True), '')
        formulas.apply(self.case)
        t = (self.case / '0/U').read_text()
        num = [float(q) for q in __import__('re').findall(r'[-\d.eE+]+', FT.get(t, ['internalField']).split('(', 1)[1])]
        self.assertTrue(all(math.isclose(a, b, abs_tol=1e-9) for a, b in zip(num[-6:], [0.5, 1, 0, 1.5, 1, 0])))

    # ------------------------------------------------------------ catalogue --
    def test_the_catalogue_is_whole(self):
        for v in ('13', '14'):
            cat = extras.catalogue(v)
            n = sum(len(t['entries']) for t in cat['tables'].values())
            self.assertGreater(n, 1400)
            for t in extras.PLACES:
                for e in (cat['tables'].get(t) or {'entries': []})['entries']:
                    self.assertTrue(e['name'] and isinstance(e['keywords'], list))
        for _, t, name, _, values in extras.QUICK:
            e = extras.lookup(extras.catalogue('14'), t, name)
            known = {(k['within'] + '/' if k.get('within') else '') + k['name'] for k in e['keywords']} | {k['name'] for k in extras.WHEN}
            loose = [k for k in values if k not in known and '/' not in k]
            self.assertEqual(loose, [], name)

    def test_the_models_asked_for_most_ask_for_the_right_settings(self):
        ctx = setup.Ctx(self.case, self.model)
        general = {q['name'] for q in extras.WHEN} | {'type', 'libs', 'model', 'turbulence', 'zoneType'}
        same = {'true': 'yes', 'false': 'no', 'on': 'yes', 'off': 'no', 'none': '', '1.0': '1', '0.0': '0'}
        for table, name, needed, one_of, sometimes, optional in KNOWN:
            with self.subTest(name):
                d = extras.describe(table, name, ctx)
                form = {k['key']: k for k in d['keywords'] if k['key'] not in general}
                self.assertEqual({k for k, q in form.items() if q['required'] == 'yes'}, set(needed.split()))
                self.assertEqual({k for k, q in form.items() if q['required'] == 'one of'}, set(one_of.split()))
                for k, when in sometimes.items():
                    self.assertEqual((form[k]['required'], form[k]['when']), ('sometimes', when), k)
                for k, usual in optional.items():
                    self.assertEqual(form[k]['required'], 'no', k)
                    if usual:
                        self.assertEqual(same.get(form[k]['usual'], form[k]['usual']), same.get(usual, usual), k)
                self.assertTrue(d['sure'] and not d['textOnly'], 'it opens as a form')
                self.assertNotIn('not tested', d['proof'])
        times = {e['name'] for e in extras.catalogue('14')['tables']['ddtScheme']['entries']}
        self.assertLessEqual({'steadyState', 'Euler', 'backward', 'CrankNicolson', 'localEuler'}, times)

    def test_a_model_that_is_not_certain_opens_as_text(self):
        ctx = setup.Ctx(self.case, self.model)
        for v in ('13', '14'):
            cat, seen = extras.catalogue(v), 0
            for t, place in extras.PLACES.items():
                for e in (cat['tables'].get(t) or {'entries': []})['entries']:
                    if not place.get('scheme') and not extras.sure(e):
                        seen += 1
                        text = extras.start_text(e)
                        self.assertIn(e['name'], text, '%s %s' % (t, e['name']))
            self.assertGreater(seen, 20)
        d = extras.describe('functionObject', 'particles', ctx)
        self.assertEqual((d['textOnly'], d['proof']), (True, 'Settings read from the source code, not tested.'))
        d = extras.describe('functionObject', 'yPlus', ctx)
        self.assertTrue(d['proof'].startswith('Tested in OpenFOAM 14'))

    def test_a_setting_that_nobody_can_explain_makes_it_text(self):
        # needs the zones it works with, a library that is not there, models inside that are not described
        for t, n in (('zoneGenerator', 'point'), ('decompositionMethod', 'metis'), ('fvModel', 'wallBoiling')):
            self.assertTrue(extras.describe(t, n)['textOnly'], '%s %s' % (t, n))
        self.assertIn('partitioningModel', extras.describe('fvModel', 'wallBoiling')['proof'])
        # the same for a model inside another one: an example to change, or fields when it was tried
        d = extras.describe('dragModel', 'aerosolDrag')
        self.assertTrue(d['textOnly'] and d['startText'].startswith('type'), d['startText'])
        self.assertFalse(extras.describe('XiGModel', 'KTS')['textOnly'])
        for v in ('13', '14'):
            cat = extras.catalogue(v)
            # its own setting has the name of a time control of the page
            self.assertIn('writeInterval', [k['name'] for k in extras.lookup(cat, 'functionObject', 'setWriteInterval')['keywords'] if k['required'] == 'yes'])
            # (OpenFOAM 13 runs without the field and does nothing)
            self.assertIn('field', [k['name'] for k in extras.lookup(cat, 'functionObject', 'mag')['keywords'] if k['required'] == 'yes'])
            # a fraction of C++ is no number in a file
            self.assertFalse([k for T in cat['tables'].values() for e in T['entries'] for k in e['keywords'] if re.fullmatch(r'[\d.]+/[\d.]+', str(k.get('default') or ''))])

    def test_a_setting_that_is_needed_only_sometimes_is_said(self):
        self.add(table='fvConstraint', name='fixedTemperature', entry='hold', values={'cellZone': 'all', 'mode': 'uniform'})
        said = [w for q in extras.listed(self.model) for w in extras.check_item(setup.Ctx(self.case, self.model), q, extras.catalogue('14'))]
        self.assertTrue(any('temperature, as mode is uniform' in w for w in said), said)
        self.model = extras.edit(self.model, 'remove', xid=extras.listed(self.model)[-1]['id'])[0]
        self.add(table='fvConstraint', name='fixedTemperature', entry='hold', values={'cellZone': 'all', 'mode': 'lookup'})
        said = [w for q in extras.listed(self.model) for w in extras.check_item(setup.Ctx(self.case, self.model), q, extras.catalogue('14'))]
        self.assertFalse(any('required but missing' in w for w in said), said)

    def test_search_finds_by_words_a_person_would_use(self):
        ctx = setup.Ctx(self.case, self.model)
        for words, name in (('porous', 'porosityForce'), ('mean velocity', 'meanVelocityForce'), ('yplus', 'yPlus'), ('heat source', 'heatSource'), ('fieldAverage', 'fieldAverage'),
                            ('scalar transport', 'scalarTransport')):
            self.assertEqual(extras.search(words, ctx=ctx)['hits'][0]['name'], name, words)

    # ------------------------------------------------------- files left over --
    def test_a_file_only_an_entry_made_goes_with_it(self):
        xid = self.add(table='zoneGenerator', name='box', entry='heater', values={'zoneType': 'cell', 'box': '(0 0 0) (1 1 1)'})
        setup.save(self.case, self.model)
        setup.write(self.case, self.model)
        self.assertTrue((self.case / 'constant/zonesGenerator').is_file())
        self.model, _ = extras.edit(setup.load(self.case), 'remove', xid=xid)
        setup.save(self.case, self.model)
        setup.write(self.case, self.model)
        self.assertFalse((self.case / 'constant/zonesGenerator').exists())


if __name__ == '__main__':
    unittest.main()
