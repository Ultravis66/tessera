#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Cross-check cross-patch searches against a global triangle locator."""
from pathlib import Path
import sys
import unittest

import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tools/summary'))
from boundary_audit import Locator, PatchLocator, indexed_polydata, probe_worst_samples  # noqa: E402


class PatchSearch(unittest.TestCase):
    def test_named_outlier_keeps_its_original_distance(self):
        xyz = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]])
        def plane(z):
            return Locator(indexed_polydata(xyz + [0., 0., z], np.array([[0, 1, 2]])))

        def sample(z):
            return {'referenceToMesh': {'interiorDistance': {'max': z, 'worstLocation': [.2, .2, z]}}}

        patches = {'tip': sample(.99), 'tied': sample(.5), 'missing': {}}
        probe_worst_samples(patches, {'tip': plane(0), 'tied': plane(0), 'other': plane(1)}, 1e-9)
        row = patches['tip']['referenceToMesh']
        self.assertEqual(row['interiorDistance']['max'], .99)
        self.assertEqual(row['atWorstInteriorSample']['nearestMeshPatch'], 'other')
        self.assertAlmostEqual(row['atWorstInteriorSample']['distance'], .01)
        tied = patches['tied']['referenceToMesh']['atWorstInteriorSample']
        self.assertEqual(tied['nearestMeshPatch'], 'tied')
        self.assertEqual(patches['missing'], {})

    def test_closest(self):
        # Noncontiguous triangle IDs, a tiny gap and a far wall. Include
        # vertices on each patch, exact ties at a seam and unrelated points.
        xyz = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0],
                        [0, 0, 1e-4], [1, 0, 1e-4], [0, 1, 1e-4],
                        [-50, -40, 12], [50, -40, 12], [0, 60, 12],
                        [0, 0, 1]], dtype=float)
        faces = np.array([[0, 1, 2], [4, 5, 6], [7, 8, 9], [1, 3, 2], [0, 1, 10]])
        patches = np.array(['floor', 'tip', 'domain', 'floor', 'side'])
        base = Locator(indexed_polydata(xyz, faces))
        parts = PatchLocator(xyz, faces, patches)
        query = np.vstack([xyz, np.random.default_rng(52).random((256, 3)),
                           [[.5, 0, 0], [.15, .1, .00008]]])
        for name, _, _, _, loc in parts.parts:
            own, _, _ = loc.closest(query)
            a, ia = base.closer_than(query, own - 1e-9)
            b, ib = parts.closer_than(query, own - 1e-9, name)
            np.testing.assert_allclose(a, b, rtol=0, atol=1e-12)
            np.testing.assert_array_equal(ia >= 0, ib >= 0)
            self.assertTrue(np.all(patches[ib[ib >= 0]] != name))
            # The last point is nearest to the elevated tip.
            if name == 'floor':
                self.assertEqual(ib[-1], 1)
            self.assertTrue(np.all(ib[own <= 1e-9] == -1))


if __name__ == '__main__':
    unittest.main()
