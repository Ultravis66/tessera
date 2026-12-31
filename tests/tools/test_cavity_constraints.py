# SPDX-License-Identifier: GPL-3.0-or-later
"""Analytic examples for the optional cavity diagnostic."""
import unittest

import numpy as np

from diagnose_cavity import classify_bases, clearance


class CavityConstraints(unittest.TestCase):
    def test_opposing_planes(self):
        # A centre must be left of x = a and right of x = -a.
        for a, expected in [(1., 'clearance'), (0., 'uncertain'), (-1., 'incompatible')]:
            with self.subTest(a=a):
                faces = np.array([[1, 0, 0, 1, a], [-1, 0, 0, 1, a]])
                self.assertEqual(clearance(faces), expected)

    def test_wall_band(self):
        # A triangle needs a displacement larger than the wall permits.
        face = np.array([[1, 0, 0, 1, -.3]])
        self.assertEqual(clearance(face), 'clearance')
        band = [[1, 0, 0, 0, .2], [-1, 0, 0, 0, .2]]
        self.assertEqual(clearance(np.vstack((face, band))), 'incompatible')

    def test_common_base(self):
        # Opposite corners are high. The pinned centres each see one
        # diagonal but cannot use the same one until farther apart.
        saddle = np.array([[-1, -1, .2], [1, -1, -.2], [1, 1, .2], [-1, 1, -.2]])
        pin = np.column_stack((np.vstack((np.eye(3), -np.eye(3))), np.zeros((6, 2))))

        def sides(distance):
            return [(sg, np.array([0, 0, -sg * distance]), 1., pin) for sg in (1, -1)]

        pair = sides(.1)
        for side in pair:
            self.assertEqual(classify_bases(saddle, [side]), 'clearance')
        self.assertEqual(classify_bases(saddle, pair), 'incompatible')
        self.assertEqual(classify_bases(saddle, sides(.3)), 'clearance')

    def test_collapsed_triangle(self):
        ring = np.array([[0., 0., 0.], [1., 0., 0.], [2., 0., 0.]])
        side = (1, np.array([0, 0, -1]), 1., np.empty((0, 5)))
        self.assertEqual(classify_bases(ring, [side]), 'uncertain')


if __name__ == '__main__':
    unittest.main()
