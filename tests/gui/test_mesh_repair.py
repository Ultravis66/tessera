#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Regression tests for the wall-to-interior refinement suggestion."""
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tools/summary'))
from mesh_repair import failure_profile, refinement_plans  # noqa: E402
from mesh_verdict import signature  # noqa: E402


class Refinement(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.case = Path(tmp.name)
        mesh = self.case / 'constant/polyMesh'
        mesh.mkdir(parents=True)
        for key in ('owner', 'neighbour', 'points', 'faces', 'boundary'):
            (mesh / key).touch()
        self.data = self.case / 'faceTetFailures.csv'
        self.data.write_text(
            'face,owner,neighbour,patch,x,y,z,area,centreFailure,baseFailure\n'
            '0,5,3,internal,0.01,0,0,1,1,1\n'
            '1,4,2,internal,0.03,0,0,1,1,1\n'
            '2,99,97,internal,0,0,0,1,1,1\n'
            '3,3,4,internal,0.02,0,0,1,1,1\n'
            '4,5,-1,blade,0,0,0,1,1,0\n')
        self.summary = dict(status='REVIEW(face-tets)', acceptance=dict(
            faceTets=5, verdict='REVIEW(face-tets)', meshFiles=signature(self.case)))
        self.settings = dict(maxCellSize=4, localRefinement={'blade': {'cellSize': 1}})

    def sites(self):
        return refinement_plans(self.case, self.summary, self.settings)

    def test_archived_failure_groups(self):
        with self.data.open('a') as stream:
            stream.write('5,88,-1,blade,1,1,1,1,0,1\n')
        self.assertEqual(failure_profile(self.case, 6), dict(
            failed=6, internal=4, boundary=2, bothTests=4, groups=3, singletons=2,
            largest=4, internalOnly=1, boundaryOnly=1, mixed=4, mixedInternal=3))
        with self.assertRaises(ValueError):
            failure_profile(self.case, 5)

    def test_disjoint_and_shared_cells(self):
        site, = self.sites()
        self.assertEqual((site['face'], site['patch'], site['faces']), (4, 'blade', 4))
        self.assertEqual(site['cellSize'], 0.25)
        self.assertEqual(site['radius'], 2.5)
        self.assertEqual(site['adjacentCentre'], (.01, 0, 0))
        self.settings['meshQuality'] = {'minRefinementCellSize': .4}
        self.assertEqual(self.sites()[0]['cellSize'], .5)
        self.settings['meshQuality']['minRefinementCellSize'] = .6
        self.assertEqual(self.sites(), [])

    def test_optional_finer_step_respects_both_limits(self):
        self.assertNotIn('finerCellSize', self.sites()[0])  # already at h/4
        self.data.write_text(self.data.read_text().replace('0,0,1,1,1', '0,0,1,1,0', 2))
        site, = self.sites()
        self.assertEqual((site['cellSize'], site['finerCellSize']), (.5, .25))
        self.settings['meshQuality'] = {'minRefinementCellSize': .3}
        self.assertNotIn('finerCellSize', self.sites()[0])
        self.settings.pop('meshQuality')
        self.settings['boundaryLayers'] = {'targetLayerThickness': 2}
        self.assertNotIn('finerCellSize', self.sites()[0])  # over twelve cells in radius

    def test_incomplete_or_changed(self):
        self.summary['acceptance']['faceTets'] = 6
        self.assertEqual(self.sites(), [])
        self.summary['acceptance']['faceTets'] = 5
        self.settings['objectRefinements'] = {'repairFace4': {'type': 'box'}}
        self.assertEqual(self.sites(), [])
        self.settings.pop('objectRefinements')
        (self.case / 'constant/polyMesh/points').write_text('new')
        self.assertEqual(self.sites(), [])


if __name__ == '__main__':
    unittest.main()
