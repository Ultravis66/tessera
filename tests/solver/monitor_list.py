#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""The list of monitors of the Solver tab: forces on parts, values on patches, in regions and at points.

Works on a made-up case (a boundary file and hand-written monitor files), without OpenFOAM: what the setup writes
into controlDict for each kind, what the run monitor reads back, and the CSV export."""
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tools' / 'solver'))
import run      # noqa: E402
import setup    # noqa: E402


class MonitorListTest(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.case = Path(scratch.name)
        boundary = self.case / 'constant/polyMesh/boundary'
        boundary.parent.mkdir(parents=True)
        boundary.write_text('4\n(\ninlet { type patch; nFaces 1; startFace 0; }\nbody { type wall; nFaces 1; startFace 1; }\n'
                            'fin { type wall; nFaces 1; startFace 2; }\noutlet { type patch; nFaces 1; startFace 3; }\n)\n')
        self.model = setup.defaults(self.case)
        for path, value in [('physics.turbulence', 'laminar'), ('boundaries.inlet.role', 'velocityInlet'),
                            ('boundaries.body.role', 'wall'), ('boundaries.fin.role', 'wall'),
                            ('boundaries.outlet.role', 'pressureOutlet'), ('monitors.forcePatches', ['body', 'fin'])]:
            self.edit(path, value)

    def edit(self, path, value):
        self.model = setup.set_value(self.case, self.model, path, value)

    def add(self, kind):
        self.model = setup.monitor_edit(self.case, self.model, 'add', kind)
        return sorted(self.model['monitors']['items'], key=lambda x: (len(x), x))[-1]

    def functions(self):
        return setup.monitor_functions(setup.Ctx(self.case, self.model))

    def put(self, func, name, text):
        f = self.case / 'postProcessing' / func / '0' / name
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text(text)

    def test_forces_are_recorded_without_coefficients(self):
        self.assertFalse(self.model['monitors']['coefficients'])
        paths = [f.get('path') for s in setup.form(self.case, self.model)['sections'] if s['id'] == 'monitors' for f in s['fields']]
        self.assertIn('monitors.forceOrigin', paths)
        self.assertNotIn('monitors.referenceArea', paths)
        self.assertEqual(self.functions()['forces']['patches'], ['body', 'fin'])
        # a reference value given by a script switches the coefficients on (earlier setups and tests do this)
        self.edit('monitors.referenceArea', 2.0)
        self.assertTrue(self.model['monitors']['coefficients'])

    def test_each_kind_writes_its_function(self):
        part, surface, volume, point = self.add('force'), self.add('surface'), self.add('volume'), self.add('probe')
        self.assertIn('records nothing', ' '.join(q['message'] for q in setup.problems(self.case, self.model)))
        for path, value in [('monitors.items.%s.name' % part, 'fin only'), ('monitors.items.%s.patches' % part, ['fin']),
                            ('monitors.items.%s.origin' % part, [1, 2, 3]),
                            ('monitors.items.%s.patches' % surface, ['inlet', 'outlet']), ('monitors.items.%s.operation' % surface, 'max'),
                            ('monitors.items.%s.field' % volume, 'magU'), ('monitors.items.%s.operation' % volume, 'min'),
                            ('monitors.items.%s.point' % point, [0.1, 0.2, 0.3]), ('monitors.items.%s.field' % point, 'U')]:
            self.edit(path, value)
        self.assertNotIn('records nothing', ' '.join(q['message'] for q in setup.problems(self.case, self.model)))
        f = self.functions()
        self.assertEqual((f['mon_' + part]['type'], f['mon_' + part]['patches'], f['mon_' + part]['CofR']), ('forces', ['fin'], setup.vec([1, 2, 3])))
        self.assertEqual((f['mon_' + surface]['select'], f['mon_' + surface]['patches'], f['mon_' + surface]['operation']),
                         ('patches', ['inlet', 'outlet'], 'max'))
        self.assertEqual((f['magU']['type'], f['magU']['result'], f['mon_' + volume]['fields'], f['mon_' + volume]['operation']),
                         ('mag', 'magU', ['magU'], 'min'))
        self.assertLess(list(f).index('magU'), list(f).index('mon_' + volume))        # worked out before it is used
        self.assertEqual(f['mon_' + point]['type'], 'probes')
        self.assertIn('((0.1 0.2 0.3))', f['mon_' + point]['probeLocations'])
        # a patch that is not a wall cannot carry a force monitor; an unknown field falls back to the first one
        self.edit('monitors.items.%s.patches' % part, ['inlet', 'fin'])
        self.assertEqual(self.functions()['mon_' + part]['patches'], ['fin'])
        self.model = setup.monitor_edit(self.case, self.model, 'remove', mid=surface)
        self.assertNotIn('mon_' + surface, self.functions())

    def test_histories_and_export(self):
        part, surface, point = self.add('force'), self.add('surface'), self.add('probe')
        for path, value in [('monitors.items.%s.name' % part, 'fin only'), ('monitors.items.%s.patches' % part, ['fin']),
                            ('monitors.items.%s.patches' % surface, ['inlet']), ('monitors.items.%s.field' % point, 'U'),
                            ('physics.rho', 2.0)]:
            self.edit(path, value)
        self.put('forces', 'forces.dat', '1 ((4 3 0) (2 -1 0)) ((0 0 5) (0 0 6))\n2 ((4 3 0) (2 -1 0)) ((0 0 5) (0 0 6))\n')
        self.put('mon_' + part, 'forces.dat', '1 ((1 0 0) (0.5 0 0)) ((0 0 1) (0 0 2))\n2 ((2 0 0) (0.5 0 0)) ((0 0 1) (0 0 2))\n')
        self.put('mon_' + surface, 'surfaceFieldValue.dat', '# Time areaAverage(p)\n1 10\n2 20\n')
        self.put('mon_' + point, 'U', '# Probe 0 (0 0 0)\n# Time\n1 (1 2 3)\n2 (4 5 6)\n')
        self.put('yPlus', 'yPlus.dat', '# Time patch min max average\n0 body 1 9 4\n0 fin 2 8 5\n100 body 1.5 9.5 4.5\n')
        mon = run.monitors(self.case, self.model)
        self.assertEqual((mon['forces']['Fx'], mon['forces']['Mz']), ([6, 6], [11, 11]))
        self.assertEqual(mon['forces']['parts']['friction']['Fy'], [-1, -1])
        group = mon['forceGroups'][0]
        self.assertEqual((group['name'], group['Fx'], group['Mz'], group['parts']['pressure']['Fx']), ('fin only', [1.5, 2.5], [3, 3], [1, 2]))
        values = {c['id']: c for c in mon['custom']}
        self.assertEqual(values[surface]['series'][0]['y'], [20, 40])               # kinematic pressure times the density
        self.assertEqual([q['y'] for q in values[point]['series']], [[1, 4], [2, 5], [3, 6]])
        self.assertEqual(mon['yPlus']['body'], {'time': [0, 100], 'min': [1, 1.5], 'max': [9, 9.5], 'average': [4, 4.5]})
        files = run.monitor_csv(self.case, self.model)
        self.assertEqual(files['forces_total.csv'].splitlines()[0].split(',')[:7], ['iteration', 'Fx_N', 'Fy_N', 'Fz_N', 'Mx_Nm', 'My_Nm', 'Mz_Nm'])
        self.assertNotIn('Cd', files['forces_total.csv'])                             # coefficients only when asked for
        self.assertEqual(files['forces_fin_only.csv'].splitlines()[1].split(',')[:2], ['1', '1.5'])
        self.assertEqual(sorted(files), ['forces_fin_only.csv', 'forces_total.csv', 'point_1.csv', 'surface_1.csv', 'yPlus_body.csv', 'yPlus_fin.csv'])
        # a part's force counts for the steady stop like the total
        steady = run.steady_state(mon, 300, 0.05)
        self.assertTrue(steady['physical'])


if __name__ == '__main__':
    unittest.main()
