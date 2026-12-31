# SPDX-License-Identifier: GPL-3.0-or-later
"""Analytic examples for the optional read-only join screen."""

import unittest
from types import SimpleNamespace

import numpy as np

from screen_cell_joins import closed, measure, signs, skew


class JoinScreen(unittest.TestCase):
    def test_orientation(self):
        ring = np.array([[0., 0, 0], [1., 0, 0], [1., 1, 0], [0., 1, 0]])
        mid = ring.mean(axis=0)
        for lo, hi in [(-1., 1.), (-1., -1.), (0., 1.)]:
            centres = np.array([[.5, .5, lo], [.5, .5, hi]])
            ok = lo < 0 < hi
            self.assertEqual(signs(ring, mid, centres, np.array([1, -1])), (ok, ok))
            self.assertEqual(signs(ring[::-1], mid, centres, np.array([-1, 1])), (ok, ok))

    def test_open_or_reversed_side(self):
        shell = [(0, 1, 2), (1, 0, 3), (2, 1, 3), (0, 2, 3)]
        self.assertTrue(closed(shell))
        self.assertFalse(closed(shell[:-1]))
        self.assertFalse(closed(shell[:-1]+[shell[-1][::-1]]))

    def test_skew(self):
        normal = np.array([0., 0., 1.])
        origin = np.zeros(3)
        ring = np.array([[-1., -1, 0], [1., -1, 0], [1., 1, 0], [-1., 1, 0]])
        below = np.array([4., 0., -1.])
        self.assertAlmostEqual(skew(below, None, normal, origin, ring), 4.)
        self.assertAlmostEqual(skew(below, -below, normal, origin, ring), 0.)
        self.assertAlmostEqual(skew(below, below+2*normal, normal, origin, ring), 4.)

    def test_double_cube(self):
        # Joining two unit cubes makes the two end walls twice as far
        # from their owner centre. All face triangles should stay valid.
        mesh = SimpleNamespace(shell={0: [], 1: []}, volumes=[1, 1], geometry={})
        cc = np.array([[.5, .5, .5], [1.5, .5, .5]])
        mesh.shell[0].append((0, 1, 1))
        mesh.shell[1].append((0, 0, -1))
        for c in (0, 1):
            for i in range(3):
                for direction in (-1, 1):
                    if i == 0 and direction == 1-2*c:
                        continue
                    f = len(mesh.geometry)+1
                    normal = direction*np.eye(3)[i]
                    u = .5*np.eye(3)[(i+1) % 3]
                    v = np.cross(normal, u)
                    p = cc[c]+.5*normal
                    mesh.geometry[f] = (p, normal, p+np.array([-u-v, u-v, u+v, v-u]))
                    mesh.shell[c].append((f, -1, 1))
        result = measure(mesh, (0, 1), {0}, cc)
        self.assertEqual(result['wall'], 10)
        self.assertEqual(result['spacing'], 2)
        self.assertEqual(result['bad'], 0)
        self.assertEqual(result['new_bad'], 0)


if __name__ == '__main__':
    unittest.main()
