#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Footprint, rim, validity and planarity checks on equivalent and damaged openings."""
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tools/summary'))
from opening_fidelity import measure  # noqa: E402


class Opening(unittest.TestCase):
    def setUp(self):
        self.points = np.array([(x, y, 0.) for x, y in [(0, 0), (3, 0), (3, 3), (0, 3),
                                                         (1, 1), (2, 1), (2, 2), (1, 2)]])
        self.quads = [[i, (i + 1) % 4, (i + 1) % 4 + 4, i + 4] for i in range(4)]
        self.tris = np.array([t for a, b, c, d in self.quads for t in ((a, b, c), (a, c, d))])

    def inspect(self, polys, xyz=None):
        offsets = np.r_[0, np.cumsum([len(p) for p in polys])]
        return measure(self.points, self.tris, self.points if xyz is None else xyz,
                       offsets, np.concatenate(polys), 0, len(polys), 1e-5, 1e-4)

    def test_independent_faces_and_hole(self):
        self.assertTrue(self.inspect(self.quads)['passed'])
        filled = self.inspect(self.quads + [[4, 5, 6, 7]])
        self.assertAlmostEqual(filled['excessPct'], 12.5)
        self.assertFalse(filled['rimsWithinTolerance'])

    def test_equal_net_area(self):
        row = self.inspect(self.quads, self.points + [.01, 0, 0])
        self.assertGreater(row['missingPct'], 0)
        self.assertAlmostEqual(row['missingPct'], row['excessPct'])
        self.assertIn('rim displacement', row['failures'])

    def test_slivers_overlap_and_displacement(self):
        self.assertIn('inconsistent mesh face winding',
                      self.inspect([self.quads[0][::-1], *self.quads[1:]])['failures'])
        self.assertIn('overlapping faces', self.inspect(self.quads + [self.quads[0]])['failures'])
        self.assertIn('plane displacement', self.inspect(self.quads, self.points + [0, 0, .001])['failures'])
        self.assertIn('invalid projected face', self.inspect(self.quads + [[4, 6, 5, 7]])['failures'])


if __name__ == '__main__':
    unittest.main()
