#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""The two straight sides must be opposite, and reports must agree."""
from pathlib import Path
import tempfile
import unittest

import numpy as np

from profile_failure_polygons import profile, shape


class FailedPolygons(unittest.TestCase):
    def test_opposite(self):
        xy = [(i, 0) for i in range(15)] + [(i, 1) for i in reversed(range(15))]
        pts = np.array(xy, dtype=float)
        for g in (pts, pts[::-1], np.roll(pts, 5, axis=0)):
            self.assertEqual(shape(g), 'two opposite runs of 14')
        pts[1, 1] += .01
        self.assertEqual(shape(pts), 'other')
        pts[1] = pts[0]
        self.assertEqual(shape(pts), 'coincident endpoints')

    def test_adjacent(self):
        pts = np.array([(0, 0), (1, 0), (2, 0), (2, 1), (2, 2), (0, 2)])
        self.assertEqual(shape(pts), 'other')

    def test_saved_diagnostic(self):
        with tempfile.TemporaryDirectory() as temp:
            case = Path(temp)
            report = case/'faceTetFailures.csv'
            header = 'face,owner,neighbour,patch,x,y,z,area,centreFailure,baseFailure\n'
            report.write_text(header)
            self.assertFalse(profile(case))
            row = '15,2,-1,blade,0.5,0.5,0,1,0,1\n'
            report.write_text(header + row)
            vtk = case/'postProcessing/checkMesh/constant/tesseraFaceTets.vtk'
            vtk.parent.mkdir(parents=True)
            vtk.write_text('# vtk DataFile Version 3.0\nTessera face tetrahedra\nASCII\n'
                           'DATASET POLYDATA\nPOINTS 4 double\n0 0 0\n1 0 0\n1 1 0\n0 1 0\n'
                           'POLYGONS 1 5\n4 0 1 2 3\n')
            self.assertEqual(profile(case), {('blade', 4, 'other', 'base only'): 1})
            report.write_text(header + row.replace('0.5', '0.6'))
            with self.assertRaises(ValueError):
                profile(case)
            report.write_text(header + row + row)
            with self.assertRaises(ValueError):
                profile(case)


if __name__ == '__main__':
    unittest.main()
