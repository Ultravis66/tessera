#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Small checks of the drag audit's signs, force split and flow-aligned normalization."""
import tempfile
import unittest
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tools/validation'))
from naca0012_balance import coefficients_from_budget, last_values


class AirfoilBalanceTests(unittest.TestCase):
    def test_closed_budget_and_rotated_directions(self):
        loads = {'bodyLoads': np.array([[4, 2, 0], [2, 2, 0]]),
                 'outerLoads': np.array([[-2, -1, 0], [0, -1, 0]])}
        # For rho=1, U=2, A=1 the coefficient reference force is 2 N.
        r = coefficients_from_budget(loads, {'exit': np.array([-4, -2, 0])}, {'exit': 0},
                                     np.array([2, 1, 0]), 1, 2, 1, 90)
        self.assertAlmostEqual(r['wall']['Cd'], 2)
        self.assertAlmostEqual(r['wallPressure']['Cd'], 1)
        self.assertAlmostEqual(r['wallViscous']['Cd'], 1)
        self.assertAlmostEqual(r['wall']['Cl'], -3)
        self.assertAlmostEqual(r['outerInferred']['Cl'], -3)
        self.assertAlmostEqual(r['outerMinusWall']['Cd'], 0)
        self.assertAlmostEqual(r['gradientVolumeMinusSurface']['Cd'], 0)

    def test_pressure_gradient_explains_a_known_drag_defect(self):
        loads = {'bodyLoads': np.array([[5, 0, 0], [1, 0, 0]]),
                 'outerLoads': np.array([[-4, 0, 0], [0, 0, 0]])}
        r = coefficients_from_budget(loads, {'out': np.array([-1, 0, 0])}, {'out': 0},
                                     np.zeros(3), 1, 2, 1, 0)
        self.assertAlmostEqual(r['wall']['Cd'], 3)
        self.assertAlmostEqual(r['outerInferred']['Cd'], 2.5)
        self.assertAlmostEqual(r['gradientVolumeMinusSurface']['Cd'], -0.5)
        self.assertAlmostEqual(r['residualAfterGradient']['Cd'], 0)

    def test_native_parenthesized_vectors_and_last_time(self):
        with tempfile.TemporaryDirectory() as temp:
            data = Path(temp) / '100'
            data.mkdir()
            (data / 'forces.dat').write_text('# forces\n100 ((0 0 0) (0 0 0))\n101 ((1e-3 2 3) (4 5 -6))\n')
            np.testing.assert_allclose(last_values(data.parent), [0.001, 2, 3, 4, 5, -6])


if __name__ == '__main__':
    unittest.main()
