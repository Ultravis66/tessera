#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Faults of the solver set-up that the physics validation of 2026-12-29 found, on a small box and without OpenFOAM:

    python3 tests/tools/test_setup_values.py

  - a liquid with energy shows its density, and the density is written
  - a body given by its walls: no wall is left "turning with the frame" after the method was changed
  - the relaxation of a body's acceleration: automatic from the added mass, and given
  - two fluids: the time step is held to what surface tension allows, or as given, or free, with a warning
  - the form says which cells of the mesh set that step
  - a closed box in pseudo-time: no cell is emptied in one step
  - wind over land: the limit of the turbulent viscosity is said, and can be set
  - two fluids start at rest once no velocity inlet is left, unless a velocity was typed
  - the steady test: its span grows with the mesh in supersonic flow, and stays 300 iterations and 0.05 % elsewhere
  - relaxation inside the time step: only with more than one outer corrector, nothing written at 1"""
import math
import os
import re
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(REPO / 'tools' / 'solver'), str(REPO / 'tests' / 'solver' / 'physics')]
os.environ.setdefault('MESHER_OPENFOAM_VERSION', '14')
# (the add-ons are only looked for here: empty files stand in for them, as in same_files.py)
os.environ['MESHER_OF_MODELS'] = MODELS = tempfile.mkdtemp(prefix='setup_values_')
import automatic as A  # noqa: E402
import same_files as SF  # noqa: E402
import setup as S  # noqa: E402

S.addon_dir().mkdir(parents=True, exist_ok=True)
for lib in ('placedBodyMotion', 'prescribedBodyMotion', 'bodyFixedMotion'):
    (S.addon_dir() / ('lib%s.so' % lib)).touch()


def tearDownModule():
    shutil.rmtree(MODELS, ignore_errors=True)


class Values(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.case = Path(self.tmp.name) / 'case'
        SF.box(self.case)
        self.m = S.defaults(self.case)

    def tearDown(self):
        self.tmp.cleanup()

    def set(self, *pairs):
        for path, value in pairs:
            self.m = S.set_value(self.case, self.m, path, value)

    def fields(self):
        return {f['path']: f for s in S.form(self.case, self.m)['sections'] for f in s['fields'] if f.get('path')}

    def warned(self, where):
        return [p for p in S.problems(self.case, self.m) if p['where'] == where]

    def text(self, name):
        return S.generate(self.case, self.m)[name]

    def test_liquid_density(self):
        self.set(('physics.flow', 'compressible'))
        self.assertNotIn('physics.rho', self.fields())
        self.set(('physics.viscosityLaw', 'sutherland'), ('physics.densityLaw', 'constant'))
        f = self.fields()
        self.assertIn('physics.rho', f)
        self.assertIn('physics.mu', f)                          # (what is written, whatever the law says)
        self.assertNotIn('physics.viscosityLaw', f)
        self.set(('physics.rho', 870.0), ('boundaries.inlet.role', 'velocityInlet'), ('boundaries.outlet.role', 'pressureOutlet'),
                 ('boundaries.orificeRegion.role', 'wall'))
        self.assertRegex(self.text('constant/physicalProperties'), r'rho\s+870')

    def test_no_frame_left(self):
        self.set(('physics.time', 'transient'), ('physics.rotation', True))
        self.assertEqual(self.m['boundaries']['fixedWalls']['motion'], 'frame')
        self.set(('physics.rotationMethod', 'walls'), ('physics.rotationPatches', ['orificeRegion']), ('physics.rotationRpm', 60.0))
        for name in ('fixedWalls', 'orificeRegion'):
            self.assertNotEqual(self.m['boundaries'][name].get('motion'), 'frame')
            f = self.fields().get('boundaries.%s.motion' % name)
            self.assertTrue(f is None or 'frame' not in [o[0] for o in f['options']])
        U = self.text('0/U')
        self.assertNotIn('MRFnoSlip', U)
        self.assertIn('movingWallVelocity', U)
        # a set-up saved before this was mended
        self.m['boundaries']['fixedWalls']['motion'] = 'frame'
        self.assertNotIn('MRFnoSlip', self.text('0/U'))
        # and back: the walls turn with the frame again
        self.m['boundaries']['fixedWalls'].pop('motion')
        self.set(('physics.rotationMethod', 'frame'))
        self.assertEqual(self.m['boundaries']['fixedWalls']['motion'], 'frame')

    def test_added_mass(self):
        one = 1000.0
        # a slab of a round cylinder across: the fluid it displaces; a long plate: pi/4 b^2; along its own axis: none
        cylinder = {'size': [0.1, 0.1, 0.01], 'shadow': [0.001, 0.001, 0.0], 'through': 2}
        self.assertAlmostEqual(A.added_mass(cylinder, one, 0), one * math.pi / 4 * 0.01 * 0.01, 9)
        self.assertEqual(A.added_mass(cylinder, one, 2), 0.0)
        # in a round vessel of twice its radius: 5/3 of that
        self.assertAlmostEqual(A.added_mass(cylinder, one, 0, 0.05) / A.added_mass(cylinder, one, 0), 5 / 3, 9)
        sphere = {'size': [1, 1, 1], 'shadow': [math.pi / 4] * 3, 'through': None}
        true = one * math.pi / 12
        self.assertTrue(true < A.added_mass(sphere, one, 0) < 2 * true)

    def test_body_relaxation(self):
        self.set(('physics.time', 'transient'), ('physics.bodyMotion', True), ('physics.bodyPatches', ['fixedWalls']), ('physics.bodyInner', 0.1), ('physics.bodyOuter', 0.2),
                 ('physics.rho', 1000.0), ('physics.bodyMass', 1e6), ('numerics.outerCorrectors', 3), ('boundaries.inlet.role', 'velocityInlet'), ('boundaries.outlet.role', 'pressureOutlet'))
        heavy = A.body_relaxation(S.Ctx(self.case, self.m))
        self.assertEqual(heavy['value'], 0.9)
        self.set(('physics.bodyMass', 100.0))
        light = A.body_relaxation(S.Ctx(self.case, self.m))
        self.assertAlmostEqual(light['value'] * (1 + A.FELT * light['ratio']), 1.0, 1)
        self.assertRegex(self.text('constant/dynamicMeshDict'), r'accelerationRelaxation\s+%s;' % S.num(light['value']))
        self.assertFalse(self.warned('physics.bodyRelax'))
        self.set(('physics.bodyRelax', 0.9))
        self.assertRegex(self.text('constant/dynamicMeshDict'), r'accelerationRelaxation\s+0.9;')
        self.assertTrue(self.warned('physics.bodyRelax'))

    def test_surface_tension_step(self):
        self.set(('physics.flow', 'vof'), ('boundaries.inlet.role', 'velocityInlet'), ('boundaries.outlet.role', 'pressureOutlet'), ('boundaries.orificeRegion.role', 'wall'))
        ctx = S.Ctx(self.case, self.m)
        t = math.sqrt((ctx.rho1 + ctx.rho2) * 0.25 ** 3 / (4 * math.pi * 0.07))
        self.assertAlmostEqual(A.capillary_step(ctx) / t, 1.0, 9)
        limit = lambda: [float(x.split()[1].rstrip(';')) for x in self.text('system/controlDict').split('\n') if x.startswith('maxDeltaT')]      # noqa: E731
        self.assertAlmostEqual(limit()[0] / (0.5 * t), 1.0, 1)
        self.assertFalse(self.warned('run.surfaceStep'))
        self.set(('run.surfaceStep', 'given'), ('run.maxDeltaT', 2 * t))
        self.assertAlmostEqual(limit()[0] / (2 * t), 1.0, 5)
        self.assertTrue(self.warned('run.surfaceStep'))
        self.set(('run.surfaceStep', 'free'))
        self.assertEqual(limit(), [])
        self.assertTrue(self.warned('run.surfaceStep'))
        self.set(('run.adjustTimeStep', False))
        self.assertFalse(self.warned('run.deltaT'))
        self.set(('run.deltaT', 2 * t))
        self.assertTrue(self.warned('run.deltaT'))
        self.set(('physics.sigma', 0.0))
        self.assertFalse(self.warned('run.deltaT'))

    def test_which_cells_set_the_step(self):
        # (the box: 192 cells of 0.25 m; a grid size is one that the meshDict leads to and that enough cells have)
        for size, whole in ((1, 0.25), (0.25, 0.25), (0.3, None)):
            (self.case / 'system' / 'meshDict').write_text('maxCellSize %g;\n' % size)
            A._CACHE.clear()
            small, got = A.cell_sizes(self.case)
            self.assertAlmostEqual(small, 0.25, 6)
            self.assertEqual(got, whole)
        self.set(('physics.flow', 'vof'))
        say = lambda: next(f['value'] for s in S.form(self.case, self.m)['sections'] for f in s['fields'] if f['label'] == 'Capillary time-step limit')       # noqa: E731
        self.assertNotIn('regular cells', say())
        real, A.cell_sizes = A.cell_sizes, lambda case: (0.25, 0.5)
        try:
            self.assertIn('the finest regular cells (500 mm) allow', say())
        finally:
            A.cell_sizes = real

    def test_two_fluids_start_at_rest(self):
        self.set(('physics.flow', 'vof'), ('boundaries.inlet.role', 'velocityInlet'), ('boundaries.outlet.role', 'pressureOutlet'), ('boundaries.inlet.speed', 2.0))
        self.assertGreater(max(map(abs, self.m['initial']['U'])), 0)            # (follows the inlet)
        self.set(('boundaries.inlet.role', 'pressureOutlet'))
        self.assertEqual(self.m['initial']['U'], [0, 0, 0])
        self.set(('initial.U', [0.5, 0, 0]), ('boundaries.inlet.role', 'velocityInlet'), ('boundaries.inlet.role', 'pressureOutlet'))
        self.assertEqual(self.m['initial']['U'], [0.5, 0, 0])                   # (typed: kept)

    def test_steady_test(self):
        self.assertEqual(A.steady_test(self.case, self.m), (300, 0.05))
        self.set(('physics.flow', 'supersonic'))
        kept, A.cells_across = A.cells_across, lambda case: 144.0
        try:
            co = float(self.m['numerics']['pseudoCo'])
            window, band = A.steady_test(self.case, self.m)
            self.assertEqual((window, band), (100 * math.ceil(1.5 * 144 / co / 100), 0.03))
            self.set(('numerics.pseudoCo', 0.2))
            self.assertEqual(A.steady_test(self.case, self.m)[0], 1100)
        finally:
            A.cells_across = kept
        self.set(('run.steadyWindow', 700), ('run.steadyBand', 0.01))
        self.assertEqual(A.steady_test(self.case, self.m), (700, 0.01))

    def test_supersonic_step_on_a_slice(self):
        self.set(('physics.flow', 'supersonic'), ('physics.time', 'transient'), ('run.adjustTimeStep', True))
        self.assertEqual(self.warned('run.adjustTimeStep'), [])
        f = self.case / 'constant/polyMesh/boundary'
        f.write_text(re.sub(r'(orificeRegion\s*\{\s*type\s+)\w+;', r'\1wedge;', f.read_text()))
        self.assertIn('axisymmetric wedge', self.warned('run.adjustTimeStep')[0]['message'])
        self.set(('run.adjustTimeStep', False))
        self.assertEqual(self.warned('run.adjustTimeStep'), [])

    def test_gravity_across_a_flat_mesh(self):
        flat = {'kind': 'flat', 'normal': [0, 0, 1], 'along': [1, 0, 0], 'across': [0, 1, 0], 'thickness': 1e-3}
        slice_ = {'kind': 'round', 'axis': [0, 1, 0], 'normal': [0, 0, 1], 'along': [0, 1, 0], 'across': [1, 0, 0], 'point': [0, 0, 0], 'angle': 5.0, 'circle': 72.0}
        kept = S.slices.info
        try:
            for flow, where in (('vof', 'physics.gravity'), ('buoyant', 'px.buoyant.gravity'), ('euler', 'px.euler.gravity'), ('driftflux', 'px.driftflux.gravity')):
                self.set(('physics.flow', flow), (where, [0, 0, -9.81]))          # (a flow takes over the gravity of the one before)
                for shape, words in ((None, None), (flat, 'set 0 -9.81 0'), (slice_, 'aligned with the axis')):
                    S.slices.info = lambda case, shape=shape: shape
                    said = [p['message'] for p in self.warned(where)]
                    self.assertEqual(len(said), 1 if words else 0, (flow, said))
                    self.assertTrue(not words or words in said[0], said)
                self.set((where, [0, -9.81, 0]))
                for shape in (flat, slice_):
                    S.slices.info = lambda case, shape=shape: shape
                    self.assertEqual(self.warned(where), [])
        finally:
            S.slices.info = kept

    def test_pressure_level_in_a_large_cell(self):
        self.set(('physics.flow', 'buoyant'), *[('boundaries.%s.role' % q['name'], 'wall') for q in S.read_patches(self.case)])
        t = self.text('system/fvSolution')
        self.assertIn('pRefPoint', t)
        self.assertNotIn('pRefCell', t)

    def test_no_cell_is_emptied(self):
        # (validation case annulus_convection: density 0 in the cell that holds the level, in step 2)
        self.set(('physics.flow', 'buoyant'))
        self.assertEqual((self.m['physics']['time'], self.m['numerics']['pseudoCo']), ('pseudo', 0.3))
        for name in self.m['boundaries']:
            self.set(('boundaries.%s.role' % name, 'wall'))
        self.assertFalse(self.warned('numerics.pseudoCo'))
        self.set(('numerics.pseudoCo', 0.5))
        self.assertIn('Use 0.3', self.warned('numerics.pseudoCo')[0]['message'])
        self.set(('numerics.pseudoCo', 0.3), ('numerics.pseudoCoMax', 1.0))
        self.assertTrue(self.warned('numerics.pseudoCo'))
        self.set(('numerics.pseudoCoMax', 0.0), ('physics.flow', 'incompressible'))
        self.assertEqual(self.m['numerics']['pseudoCo'], 0.5)

    def test_wind_over_land(self):
        def written():
            return S.momentum_transport(S.Ctx(self.case, self.m))
        size = S.domain_size
        self.set(('physics.turbulence', 'kEpsilon'), ('boundaries.inlet.role', 'velocityInlet'), ('boundaries.inlet.speed', 10.0), ('boundaries.outlet.role', 'pressureOutlet'))
        self.assertNotIn('nutMaxCoeff', written())
        self.assertFalse(self.warned('numerics.nutMaxCoeff'))
        S.domain_size = lambda ctx: [1000.0, 100.0, 500.0]
        try:
            self.assertIn('1e8', self.warned('numerics.nutMaxCoeff')[0]['message'])
            self.set(('numerics.nutMaxCoeff', 1e8))
            self.assertFalse(self.warned('numerics.nutMaxCoeff'))
        finally:
            S.domain_size = size
        self.assertRegex(written(), r'nutMaxCoeff\s+(1e\+?0?8|100000000)')
        self.assertIn('numerics.nutMaxCoeff', self.fields())
        self.set(('physics.turbulence', 'laminar'))
        self.assertNotIn('numerics.nutMaxCoeff', self.fields())

    def test_what_drives_the_flow(self):
        said = lambda: any('no driving condition' in p['message'] for p in S.problems(self.case, self.m))         # noqa: E731
        self.set(('boundaries.inlet.role', 'pressureOutlet'), ('boundaries.outlet.role', 'pressureOutlet'), ('boundaries.orificeRegion.role', 'wall'), ('initial.U', [0, 0, 0]))
        self.assertTrue(said())
        self.set(('boundaries.inlet.p', 5.0))
        self.assertFalse(said())
        self.set(('boundaries.inlet.p', 0.0))
        self.m['extras'] = [{'id': 'x1', 'on': True, 'vary': 'boundaries.inlet.p', 'time': {'kind': 'sine', 'mean': 0, 'amplitude': 1, 'frequency': 1}}]
        self.assertFalse(said())

    def test_shear_viscosity_and_scalar(self):
        self.set(('physics.turbulence', 'laminar'))
        self.m['extras'] = [{'id': 'x1', 'on': True, 'table': 'generalisedNewtonianViscosityModel', 'name': 'powerLaw', 'values': {'k': '0.001', 'n': '0.5', 'nuMin': '1e-8', 'nuMax': '1'}},
                            {'id': 'x2', 'on': True, 'table': 'functionObject', 'name': 'scalarTransport', 'entry': 'dye', 'values': {'field': 'dye'}}]
        self.assertRegex(self.text('constant/momentumTransport'), r'model\s+generalisedNewtonian;')
        self.assertIn('dye', [f for f, _ in S.monitor_field_options(S.Ctx(self.case, self.m), 'volume')])

    def test_in_and_nothing_out(self):
        said = lambda: [p for p in S.problems(self.case, self.m) if 'but no outlet' in p['message']]         # noqa: E731
        self.set(('boundaries.inlet.role', 'velocityInlet'), ('boundaries.outlet.role', 'pressureOutlet'), ('boundaries.orificeRegion.role', 'wall'))
        self.assertFalse(said())
        self.set(('boundaries.outlet.role', 'wall'))
        self.assertTrue(said()[0]['risk'])
        self.set(('boundaries.outlet.role', 'velocityInlet'))
        self.assertTrue(said())
        self.set(('boundaries.outlet.speed', -1.0))
        self.assertFalse(said())

    def test_direction_into_the_domain(self):
        self.set(('boundaries.inlet.role', 'totalPressureInlet'), ('boundaries.outlet.role', 'pressureOutlet'), ('boundaries.orificeRegion.role', 'wall'))
        self.set(('boundaries.inlet.direction', 'vector'))
        n, b = S.inlet_normal(self.case, 'inlet'), self.m['boundaries']['inlet']
        self.assertGreater(sum(x * y for x, y in zip(n, b['vector'])), 0.999)
        said = lambda: any('divides by zero' in p['message'] for p in S.problems(self.case, self.m))               # noqa: E731
        self.assertFalse(said())
        k = min(range(3), key=lambda i: abs(n[i]))
        self.set(('boundaries.inlet.vector', [1.0 if i == k else 0.0 for i in range(3)]))
        self.assertTrue(said())
        self.set(('boundaries.inlet.role', 'velocityInlet'), ('boundaries.inlet.speed', 3.0), ('boundaries.inlet.specify', 'components'))
        self.assertAlmostEqual(sum(x * y for x, y in zip(n, self.m['boundaries']['inlet']['velocity'])), 3.0, places=4)
        self.assertEqual(self.m['initial']['U'], self.m['boundaries']['inlet']['velocity'])
        self.set(('boundaries.inlet.velocity', [1.5, 2.5, 0.5]))                   # (a typed one is taken for the start, too)
        self.assertEqual(self.m['initial']['U'], [1.5, 2.5, 0.5])

    def test_disk_in_a_part_of_the_mesh(self):
        import math
        from types import SimpleNamespace as N
        from physics import _zones as Z
        disk = {'shape': 'cylinder', 'point1': [0, 0, 0], 'point2': [0.1, 0, 0], 'radius': 0.5}
        ctx = lambda lo, hi, *types: N(quality={'bounds': [lo, hi]}, patches=[{'type': t} for t in types])         # noqa: E731
        self.assertEqual(Z.share(ctx([-1, -1, -1], [1, 1, 1], 'wall'), disk), 1.0)
        self.assertAlmostEqual(Z.share(ctx([-1, -1, 0], [1, 1, 1], 'symmetry'), disk), 0.5, places=4)
        self.assertAlmostEqual(Z.share(ctx([-1, 0, 0], [1, 1, 1], 'symmetry'), disk), 0.25, places=4)
        self.assertAlmostEqual(Z.share(ctx([-1, -1, -0.001], [1, 1, 0.001], 'empty'), disk), 0.002 / (math.pi * 0.25), places=5)
        t = math.radians(1)
        self.assertAlmostEqual(Z.share(ctx([-1, 0, -2 * math.sin(t)], [1, 2 * math.cos(t), 2 * math.sin(t)], 'wedge'), disk), 2 / 360, places=6)
        self.assertEqual(Z.share(ctx([5, 5, 5], [6, 6, 6], 'wall'), disk), 0.0)

    def test_step_relaxation(self):
        self.set(('physics.time', 'transient'), ('boundaries.inlet.role', 'velocityInlet'), ('boundaries.outlet.role', 'pressureOutlet'), ('boundaries.orificeRegion.role', 'wall'))
        before = self.text('system/fvSolution')
        self.assertNotIn('numerics.stepRelaxU', self.fields())
        self.set(('numerics.outerCorrectors', 5))
        self.assertEqual(re.sub(r'(nOuterCorrectors\s+)5;', r'\g<1>1;', self.text('system/fvSolution')), before)
        self.set(('numerics.stepRelaxU', 0.7), ('numerics.stepRelaxP', 0.5), ('numerics.stepRelaxTurbulence', 0.8))
        t = ' '.join(self.text('system/fvSolution').split('relaxationFactors')[1].split())
        self.assertIn('"p(Final)?" 0.5;', t)
        self.assertLess(t.index('".*" 1;'), t.index('"U(Final)?" 0.7;'))          # (the last pattern that fits is taken)
        self.assertIn('"(k|omega)(Final)?" 0.8;', t)
        self.set(('numerics.outerCorrectors', 1))
        self.assertEqual(self.text('system/fvSolution'), before)


if __name__ == '__main__':
    unittest.main()
