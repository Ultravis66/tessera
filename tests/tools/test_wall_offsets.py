# SPDX-License-Identifier: GPL-3.0-or-later
"""Two cells with a known source location on either side of their interface."""
import csv
import io
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from trace_wall_offsets import RING_FIELDS, trace


class WallOffsets(unittest.TestCase):
    def measure(self, z, owner=0, x=0, limit=24, rings=None):
        with tempfile.TemporaryDirectory() as folder:
            case = Path(folder)
            fixture = Path(__file__).resolve().parent/'refill/fixture.py'
            subprocess.run([sys.executable, str(fixture), 'saddle', '1', '0.2', '0'],
                           cwd=case, check=True)
            (case/'system/meshDict').write_text('surfaceFile "wall.stl";\n')
            (case/'wall.stl').write_text(
                'solid walls\nfacet normal 0 0 -1\nouter loop\n'
                f'vertex -3 -2 {z}\nvertex 0 3 {z}\nvertex 3 -2 {z}\n'
                'endloop\nendfacet\nendsolid walls\n')
            (case/'faceTetFailures.csv').write_text(
                'face,owner,neighbour,patch,x,y,z\n'
                f'1,{owner},-1,walls,{x},0,-0.3\n')
            return list(trace(case, limit, rings=rings))[0]

    def insets(self, z):
        data = io.StringIO()
        writer = csv.DictWriter(data, fieldnames=RING_FIELDS)
        writer.writeheader()
        self.measure(z, rings=writer)
        data.seek(0)
        return list(csv.DictReader(data))

    def test_insets_on_flat_source(self):
        rows = self.insets(-0.3)
        self.assertEqual([float(r['scale']) for r in rows], [0.5, 0.3, 0.7])
        for r in rows:
            self.assertEqual(r['passes_wall_geometry'], 'True')
            # The STL reader stores -0.3 in single precision.
            self.assertLess(float(r['worst_distance_m']), 2e-8)
            self.assertEqual(r['fixed_edges_over_limit'], '0')

    def test_unchanged_perimeter_exceeds_individual_limits(self):
        # A 0.05 offset is within the original square's 0.10 limit.
        # Each smaller outer panel has its own stricter distance bound.
        rows = self.insets(-0.25)
        self.assertEqual(len(rows), 3)
        for r in rows:
            self.assertAlmostEqual(float(r['projection_ratio']), 0.5)
            self.assertGreater(float(r['worst_ratio']), 1.)
            self.assertEqual(r['fixed_edges_over_limit'], '4')
            self.assertEqual(r['sample'], 'original edge')
            self.assertEqual(r['passes_wall_geometry'], 'False')

    def test_inside_second_cell(self):
        result = self.measure(0.1)
        self.assertEqual(result['status'], 'reached source')
        self.assertAlmostEqual(result['depth_m'], 0.3)
        self.assertAlmostEqual(result['projected_m'], 0.4)
        self.assertAlmostEqual(result['ray_m'], 0.4)
        self.assertEqual(result['crossings'], 1)
        self.assertEqual(result['last_cell'], 1)
        self.assertEqual(result['internal_faces'], '0')

    def test_intervening_boundary_is_inconclusive(self):
        result = self.measure(0.5)
        self.assertEqual(result['status'], 'intervening boundary')
        self.assertIsNone(result['crossings'])

    def test_outward_offset(self):
        result = self.measure(-0.7)
        self.assertAlmostEqual(result['projected_m'], -0.4)
        self.assertFalse(result['over_depth'])
        self.assertIsNone(result['crossings'])

    def test_missing_local_hit_is_inconclusive(self):
        result = self.measure(12)
        self.assertTrue(result['over_depth'])
        self.assertEqual(result['status'], 'no local intersection')
        self.assertIsNone(result['crossings'])
        self.assertIsNone(result['ray_m'])

    def test_truncated_walk_never_reports_success(self):
        result = self.measure(0.1, limit=0)
        self.assertEqual(result['status'], 'limit reached')
        self.assertIsNone(result['last_cell'])
        self.assertIsNone(result['crossings'])

    def test_reject_stale_centre_with_matching_labels(self):
        with self.assertRaisesRegex(ValueError, 'Failure data disagree'):
            self.measure(0.1, x=0.1)

    def test_reject_stale_face_list(self):
        with self.assertRaises(ValueError):
            self.measure(0.1, owner=1)


if __name__ == '__main__':
    unittest.main()
