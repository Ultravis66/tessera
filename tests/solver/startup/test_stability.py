#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Test piece-only solver guards, matching starts, and history integrity."""
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from test_startup import channel
import stability
from stability import setup


class Piece(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.case = Path(tmp.name)
        self.pm = self.case / 'constant/polyMesh'
        channel(self.case)
        with patch.object(setup, 'suggested_cores', return_value=1):
            self.m = setup.defaults(self.case)
        self.m['physics'].update(turbulence='kOmegaSST', rotation=True, rotationZone='all',
                                 rotationMethod='frame', rotationRpm=900)
        self.m['boundaries'] = dict(side=dict(role='wall', motion='frame'),
                                    inlet=dict(role='velocityInlet', speed=2),
                                    outlet=dict(role='pressureOutlet'))
        self.m['initial'].update(U=[2, 0, 0])

    def test_ladder(self):
        m = self.m
        m['run'].update(staged=True, stages={'s1': dict(iterations=24, speed=30, steady=False, value='')})
        original = json.dumps(m)
        cases = list(stability.scenarios(self.case, m))
        self.assertEqual([s[0] for s in cases], ['Potential flow', 'Laminar', 'Laminar',
                                                 'SST', 'SST', 'MRF SST', 'MRF SST'])
        self.assertEqual(cases[0][-1], 0)
        self.assertEqual(cases[-1][1]['physics']['rotationRpm'], 270)
        self.assertEqual(cases[-1][1]['boundaries']['side']['motion'], 'frame')
        for start in (1, 3, 5):
            a, b = cases[start:start+2]
            self.assertEqual((a[2], b[2], a[3], b[3]), (False, True, 24, 24))
            self.assertEqual(a[1]['physics']['rotation'], start == 5)
            self.assertEqual(a[1]['physics']['turbulence'], 'laminar' if start == 1 else 'kOmegaSST')
            self.assertEqual(a[1]['numerics']['accuracy'], 'robust')
            a[1]['initial']['potentialFlow'] = True
            self.assertEqual(a[1], b[1])
        self.assertEqual(json.dumps(m), original)

    def test_no_solver_on_a_large_mesh(self):
        self.assertEqual(stability.piece_cells(self.case), 4)
        with patch.object(stability, 'execute') as launch:
            with patch.object(stability, 'MAX_CELLS', 3):
                with self.assertRaisesRegex(stability.TestError, 'piece'):
                    stability.test_piece(self.case, self.m, '/unused')
            launch.assert_not_called()
        self.assertFalse((self.case / '.solver').exists())

    def test_a_mesh_that_did_not_pass_is_tested_all_the_same(self):
        (self.case / 'STATUS').write_text('REVIEW(layers) cells=4')
        with patch.object(stability, 'check_piece', side_effect=stability.TestError('reached')) as check:
            with self.assertRaisesRegex(stability.TestError, 'reached'):
                stability.test_piece(self.case, self.m, '/unused')
        check.assert_called_once()

    def test_boundary_padding(self):
        for binary in (False, True):
            channel(self.case, binary=binary, padded=True)
            self.assertEqual(stability.piece_cells(self.case), 4)
            with patch.object(stability, 'MAX_CELLS', 3):
                with self.assertRaisesRegex(stability.TestError, 'piece'):
                    stability.piece_cells(self.case)
        channel(self.case, padded=True)
        path = self.pm / 'neighbour'
        original = path.read_text()
        for corrupted in (original.replace('1 2 3', '1 -1 3'),
                          original.replace('3 -1', '3 99')):
            path.write_text(corrupted)
            with self.assertRaisesRegex(stability.TestError, 'Cannot measure'):
                stability.piece_cells(self.case)

    def test_invalid_physics(self):
        self.m['physics']['rotationZone'] = 'rotor'
        with self.assertRaises(stability.TestError):
            list(stability.scenarios(self.case, self.m))
        self.m['physics'].update(rotation=False, flow='vof')
        with self.assertRaises(stability.TestError):
            list(stability.scenarios(self.case, self.m))
        self.m['physics'].update(flow='incompressible')
        self.m['manualFiles'] = ['system/fvSolution']
        with self.assertRaises(stability.TestError):
            list(stability.scenarios(self.case, self.m))

    def test_stale(self):
        path = self.case / stability.REPORT
        path.parent.mkdir()
        path.write_text(json.dumps(dict(fingerprint=stability.fingerprint(self.case, self.m), runs=[])))
        self.assertEqual(stability.stored(self.case, self.m)['runs'], [])
        self.m['initial']['potentialFlow'] = True
        self.assertEqual(stability.stored(self.case, self.m), dict(stale=True))
        self.m['initial']['potentialFlow'] = False
        log = self.case / 'log.checkMesh'
        log.write_text('Mesh non-orthogonality Max: 79.5')
        self.assertTrue(stability.stored(self.case, self.m)['stale'])
        log.unlink()
        with (self.pm / 'points').open('a') as f:
            f.write(' ')
        self.assertTrue(stability.stored(self.case, self.m)['stale'])

    def test_aborted_history(self):
        for name in ('speed', 'high', 'low'):
            f = self.case / 'postProcessing' / name / '0/volFieldValue.dat'
            f.parent.mkdir(parents=True)
            f.write_text('# time value\n1 1\n2 270\n3 nan\n4 0\n')
        line = 'time step continuity errors : sum local = 1.1, global = -0.001, cumulative = 0\n'
        rows = stability.history(self.case, line*4, 4)
        self.assertEqual([r['maxU'] for r in rows], [1, 270])
        self.assertEqual(rows[0]['globalContinuity'], -.001)
        json.dumps(rows, allow_nan=False)

    def test_disposable_case(self):
        (self.case / '1').mkdir()
        (self.case / '1/U').write_text('saved')
        (self.case / '0').mkdir()
        (self.case / '0/phi').write_text('saved flux')
        (self.case / 'system').mkdir(exist_ok=True)
        (self.case / 'system/controlDict').write_text('saved control')
        def check(folder, *args):
            self.assertTrue((folder / 'constant/polyMesh/points').is_symlink())
            self.assertFalse((folder / '0/phi').exists())
            self.assertFalse((folder / '1').exists())
            self.assertTrue((folder / 'system/controlDict').exists())
            raise stability.TestError('intentional')
        with patch.object(stability, 'check_piece', side_effect=check), patch.object(
                setup, 'generate', return_value={'0/U': 'fresh field'}):
            with self.assertRaisesRegex(stability.TestError, 'intentional'):
                stability.test_piece(self.case, self.m, '/unused')
        self.assertFalse(list((self.case / '.solver').iterdir()))
        self.assertEqual((self.case / '1/U').read_text(), 'saved')
        self.assertEqual((self.case / '0/phi').read_text(), 'saved flux')
        self.assertEqual((self.case / 'system/controlDict').read_text(), 'saved control')


if __name__ == '__main__':
    unittest.main()
