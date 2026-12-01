#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
import sys
import unittest
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tools/summary'))
from layer_plan import plan


class TargetPlan(unittest.TestCase):
    def settings(self, **options):
        base = dict(nLayers=5, thicknessRatio=1.25, boundaryLayerArchitecture='constraintPlanner')
        return {'boundaryLayers': dict(base, **options)}

    def wall(self, md, mesher='cartesianMesh', name='wing'):
        return plan(md, {name: {'size': .01, 'type': 'wall'}}, mesher=mesher)['patches'][name]

    def test_physical_height_and_first_cap(self):
        q = self.wall(self.settings(targetLayerThickness=.004, maxFirstLayerThickness=.0005))
        self.assertAlmostEqual(q['first'], .0005)
        self.assertAlmostEqual(sum(q['heights']), .004)
        self.assertGreater(q['ratio'], 1)
        self.assertFalse(q['exact'])

    def test_absent_row_count_selects_automatic_physical_reach(self):
        self.assertTrue(self.wall(self.settings(targetLayerThickness=.004))['automaticTargetReach'])
        explicit = self.wall(self.settings(targetLayerThickness=.004, layerCellRows=1))
        self.assertFalse(explicit['automaticTargetReach'])
        self.assertNotIn('automaticTargetReach', self.wall(self.settings()))
        self.assertNotIn('automaticTargetReach', self.wall(self.settings(targetLayerThickness=.004), 'cartesian2DMesh'))

    def test_short_stack_and_uncapped_growth(self):
        q = self.wall(self.settings(targetLayerThickness=.001, maxFirstLayerThickness=.001))
        self.assertEqual(q['ratio'], 1)
        self.assertEqual(q['first'], .0002)
        q = self.wall(self.settings(targetLayerThickness=.004))
        self.assertEqual(q['ratio'], 1.25)
        self.assertAlmostEqual(sum(q['heights']), .004)

    def test_exclusion_precedes_explicit_count_on_3d_sheet(self):
        md = self.settings(targetLayerThickness=.003, excludedPatches=['"wing.*"'],
                           patchBoundaryLayers={'wingTip': {'nLayers': 4}, 'wingRoot': {'targetLayerThickness': .002}})
        walls = {name: {'size': .01, 'type': 'wall'} for name in ('wingTip', 'wingRoot', 'hub')}
        patches = plan(md, walls)['patches']
        self.assertEqual(set(patches), {'wingTip', 'hub'})
        self.assertEqual(patches['wingTip']['nLayers'], 4)
        self.assertEqual(patches['wingTip']['stack'], .003)

    def test_zero_patch_and_unsupported_routes(self):
        md = self.settings(targetLayerThickness=.004, patchBoundaryLayers={'wing.*': {'targetLayerThickness': 0}})
        self.assertNotIn('nominalTarget', self.wall(md, name='wingtip'))
        self.assertTrue(self.wall(md, name='hub')['nominalTarget'])
        self.assertNotIn('nominalTarget', self.wall(md, 'cartesian2DMesh', name='hub'))
        for arch in ('legacy', 'offsetLayers'):
            md['boundaryLayers']['boundaryLayerArchitecture'] = arch
            self.assertNotIn('nominalTarget', self.wall(md, name='hub'))
        md = self.settings(targetLayerThickness=.004, nLayers=1)
        self.assertNotIn('nominalTarget', self.wall(md))


if __name__ == '__main__':
    unittest.main()
