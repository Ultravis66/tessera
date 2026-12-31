#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the GUI's force projections and reference handling using native-style forces.dat rows."""
import os
import tempfile
import unittest
from unittest import mock
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tools' / 'solver'))
import run
import setup


class ForceMonitorTest(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.case = Path(scratch.name)
        target = self.case / 'postProcessing/forces/0/forces.dat'
        target.parent.mkdir(parents=True)
        target.write_text(
            '# Time forces(pressure viscous) moments(pressure viscous)\n'
            '1 ((4 3 0) (2 -1 0)) ((0 0 5) (0 0 6))\n'
            '2 ((4 3 0) (2 -1 0) (1 2 0)) ((0 0 5) (0 0 6) (0 0 7))\n'
            '3 (8 9 0) (0 0 12)\n'
        )
        self.model = setup.defaults(self.case)
        self.model['physics']['rho'] = 2
        self.model['initial']['referenceSpeed'] = 2
        self.model['monitors'].update(referenceArea=0.5, dragDirection=[2, 0, 0], liftDirection=[0, 3, 0])

    def forces(self):
        return run.monitors(self.case, self.model)['forces']

    def set_inlet(self, role):
        boundary = self.case / 'constant/polyMesh/boundary'
        boundary.parent.mkdir(parents=True, exist_ok=True)
        boundary.write_text('3\n(\ninlet { type patch; nFaces 1; startFace 0; }\n'
                            'wall { type wall; nFaces 1; startFace 1; }\n'
                            'outlet { type patch; nFaces 1; startFace 2; }\n)\n')
        self.edit('physics.turbulence', 'laminar')
        self.edit('boundaries.inlet.role', role)
        self.edit('boundaries.wall.role', 'wall')
        self.edit('boundaries.outlet.role', 'pressureOutlet')
        self.edit('initial.referenceSpeed', 0)
        self.edit('monitors.forcePatches', ['wall'])
        self.edit('monitors.coefficients', True)      # the coefficients are optional: their warnings come with them

    def edit(self, path, value):
        self.model = setup.set_value(self.case, self.model, path, value)

    def test_laminar_mass_flow_can_set_its_reference_speed(self):
        self.set_inlet('massFlowInlet')
        self.edit('boundaries.inlet.massFlow', 3)
        before = self.forces()
        self.assertEqual(before['drag'], [6, 7, 8])
        self.assertIsNone(before['referenceSpeed'])
        self.assertTrue(before['referenceIssue'])
        self.assertEqual(before['Cd'], [None] * 3)

        self.edit('initial.referenceSpeed', 4)
        after = self.forces()
        self.assertEqual(after['referenceSpeed'], 4)
        self.assertIsNone(after['referenceIssue'])
        self.assertEqual(after['Cd'], [0.75, 0.875, 1])

    def test_supersonic_inlet_supplies_its_speed_automatically(self):
        self.set_inlet('supersonicInlet')
        self.edit('physics.flow', 'supersonic')
        self.edit('boundaries.inlet.velocity', [400, 300, 0])
        automatic = self.forces()
        self.assertEqual(automatic['referenceSpeed'], 500)
        self.assertIsNone(automatic['referenceIssue'])
        self.assertAlmostEqual(automatic['Cd'][0], 6 / 125000)

        self.edit('initial.referenceSpeed', 600)
        explicit = self.forces()
        self.assertEqual(explicit['referenceSpeed'], 600)
        self.assertAlmostEqual(explicit['Cd'][0], 6 / 180000)

    def test_compressible_reference_density_changes_only_coefficients(self):
        for flow, inlet in (('compressible', 'farField'), ('supersonic', 'supersonicInlet')):
            with self.subTest(flow=flow):
                self.set_inlet(inlet)
                self.edit('physics.flow', flow)
                self.edit('initial.referenceSpeed', 2)
                self.model['monitors'].pop('referenceDensity')
                before = self.forces()
                self.assertEqual(before['density'], 2)
                self.assertEqual(before['Cd'], [3, 3.5, 4])
                original_files = setup.generate(self.case, self.model)

                self.edit('monitors.referenceDensity', 4)
                after = self.forces()
                self.assertEqual(after['density'], 4)
                self.assertEqual(after['drag'], before['drag'])
                self.assertEqual(after['Cd'], [1.5, 1.75, 2])
                self.assertEqual(setup.generate(self.case, self.model), original_files)

    def test_vof_density_fallback_targets_fluid_one(self):
        self.set_inlet('velocityInlet')
        self.edit('physics.flow', 'vof')
        self.edit('initial.referenceSpeed', 2)
        self.edit('physics.rho1', 2)
        self.assertEqual(self.forces()['Cd'], [3, 3.5, 4])
        self.edit('physics.rho1', 0)
        self.assertEqual(self.forces()['Cd'], [None] * 3)
        warnings = [q for q in setup.problems(self.case, self.model)
                    if q['level'] == 'warning' and 'Force coefficients require a positive reference density' in q['message']]
        self.assertEqual([q['where'] for q in warnings], ['physics.rho1'])
        self.edit('monitors.referenceDensity', 4)
        self.assertEqual(self.forces()['Cd'], [1.5, 1.75, 2])

    def test_native_contributions_and_total_only_records(self):
        f = self.forces()
        self.assertEqual(f['drag'], [6, 7, 8])
        self.assertEqual(f['lift'], [2, 4, 9])
        self.assertEqual(f['Mz'], [11, 18, 12])
        self.assertEqual(f['Cd'], [3, 3.5, 4])
        self.assertEqual(f['Cl'], [1, 2, 4.5])
        self.assertEqual(f['dragComponents'], {'pressure': [2, 2, None], 'viscous': [1, 1, None], 'porous': [None, 0.5, None]})

    def test_invalid_references_leave_dimensional_forces_intact(self):
        for group, field, value in (('monitors', 'referenceArea', 0), ('physics', 'rho', 0),
                                    ('initial', 'referenceSpeed', -1), ('initial', 'referenceSpeed', 0)):
            with self.subTest(field=field, value=value):
                original = self.model[group][field]
                self.model[group][field] = value
                f = self.forces()
                self.assertTrue(f['referenceIssue'])
                self.assertEqual(f['drag'], [6, 7, 8])
                self.assertEqual(f['Cd'], [None] * 3)
                self.assertEqual(f['Cl'], [None] * 3)
                self.assertEqual(f['dragComponents'], {})
                self.model[group][field] = original

    def test_chart_preserves_recent_native_samples_and_validation_keeps_every_row(self):
        path = self.case / 'postProcessing/forces/0/forces.dat'
        path.write_text(''.join(f'{t} ({2 + t % 2} 0 0) (0 0 0)\n' for t in range(3000)))
        chart = self.forces()
        self.assertLessEqual(len(chart['time']), 1500)
        self.assertEqual(chart['time'][0], 0)
        self.assertEqual(chart['time'][-100:], list(range(2900, 3000)))
        self.assertEqual(chart['Cd'][-4:], [1, 1.5, 1, 1.5])
        full = run.monitors(self.case, self.model, max_points=None)['forces']
        self.assertEqual(full['time'], list(range(3000)))
        self.assertAlmostEqual(sum(full['Cd']) / len(full['Cd']), 1.25)

    def test_restart_supersedes_later_records_including_after_the_new_endpoint(self):
        path = self.case / 'postProcessing/forces'
        (path / '2').mkdir()
        (path / '2/forces.dat').write_text('# Time forces moments\n2.5 (9 0')
        self.assertEqual(self.forces()['time'], [1, 2, 3])
        (path / '2/forces.dat').write_text('2.5 (9 0 0) (0 0 0)\n2.6 (10 0 0) (0 0 0)\n')
        self.assertEqual(self.forces()['time'], [1, 2, 2.5, 2.6])
        (path / '2/forces.dat').write_text('2 (12 0 0) (0 0 0)\n2.5 (9 0 0) (0 0 0)\n')
        self.assertEqual(self.forces()['drag'], [6, 12, 9])

    def test_newer_restart_can_precede_an_older_restart_directory(self):
        folder = self.case / 'postProcessing/forces'
        for start, times, base_force, written in [(0, range(8), 0, 10), (5, range(6, 10), 10, 20),
                                                 (2, range(3, 8), 20, 30)]:
            file = folder / str(start) / 'forces.dat'
            file.parent.mkdir(exist_ok=True)
            file.write_text(''.join(f'{t} ({base_force + t} 0 0) (0 0 0)\n' for t in times))
            os.utime(file, (written, written))
        self.assertEqual(self.forces()['time'], list(range(8)))
        self.assertEqual(self.forces()['drag'], [0, 1, 2, 23, 24, 25, 26, 27])

    def test_restart_steady_watcher_and_balance_use_current_flow(self):
        self.set_inlet('totalPressureInlet')
        setup.save(self.case, self.model)
        (self.case / '5').mkdir()
        control = self.case / 'system/controlDict'
        control.write_text('stopAt endTime;\n')
        root = self.case / 'postProcessing'
        for folder, times, written in [('0', range(1, 12), 10), ('8', range(9, 21), 20), ('5', range(6, 16), 30)]:
            force = ''.join(f'{t} (1 0 0) (0 0 0)\n' for t in times)
            inlet = ''.join(f'{t} {-1 - (t % 2 if folder == "5" else 0)} 0\n' for t in times)
            outlet = ''.join(f'{t} 1\n' for t in times)
            pressure = ''.join(f'{t} {10 if folder == "8" else 2}\n' for t in times)
            heat = ''.join(f'{t} inlet 0 0 1 0\n{t} wall 0 0 2 0\n' for t in times)
            for name, filename, records in (
                ('forces', 'forces.dat', force),
                ('flow_inlet', 'surfaceFieldValue.dat', inlet),
                ('flow_outlet', 'surfaceFieldValue.dat', outlet),
                ('pressure_inlet', 'surfaceFieldValue.dat', pressure),
                ('wallHeatFlux', 'wallHeatFlux.dat', heat),
            ):
                path = root / name / folder / filename
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text(records)
                os.utime(path, (written, written))

        result = run.monitors(self.case, self.model, max_points=None)
        times = list(range(1, 16))
        self.assertEqual(result['forces']['time'], times)
        self.assertEqual(result['flows']['inlet']['time'], times)
        self.assertEqual(result['flows']['outlet']['time'], times)
        self.assertEqual(result['pressures']['inlet'], {'time': times, 'p': [4] * len(times)})
        self.assertEqual(result['heat'], {'inlet': {'time': times, 'Q': [1] * len(times)},
                                          'wall': {'time': times, 'Q': [2] * len(times)}})
        self.assertEqual(result['balance'], {'in': 4, 'out': 2, 'net': -2, 'percent': -50})
        settled = run.steady_state(result, 3, 0.05, flow_is_result=True, since=5)
        self.assertFalse(settled['steady'])
        self.assertEqual(settled['worst'], ('mass flow rate through inlet', 50.0))

        with mock.patch.object(run, 'pid_alive', side_effect=[True, False]):
            run.watch_steady(self.case, '', 3, 0.05, 123, every=0)
        self.assertFalse((self.case / '.solver/steady').exists())
        self.assertEqual(control.read_text(), 'stopAt endTime;\n')

        inlet = root / 'flow_inlet/5/surfaceFieldValue.dat'
        inlet.write_text(''.join(f'{t} -1\n' for t in range(6, 16)))
        with mock.patch.object(run, 'pid_alive', side_effect=[True, False]):
            run.watch_steady(self.case, '', 3, 0.05, 123, every=0)
        self.assertIn('iteration 15', (self.case / '.solver/steady').read_text())
        self.assertEqual(control.read_text(), 'stopAt writeNow;\n')

    def test_derived_reference_speed(self):
        self.model['initial'].update(referenceSpeed=0, U=[0, 3, 4])
        f = self.forces()
        self.assertEqual(f['referenceSpeed'], 5)
        self.assertIsNone(f['referenceIssue'])
        self.assertAlmostEqual(f['Cd'][0], 6 / 12.5)


if __name__ == '__main__':
    unittest.main()
