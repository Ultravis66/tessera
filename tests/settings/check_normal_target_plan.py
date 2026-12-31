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

    def test_offset_layers_total_thickness(self):
        offset = dict(boundaryLayerArchitecture='offsetLayers', nLayers=14)
        # a first cell height and a total: the ratio is found, the first cell is the one given
        q = self.wall(self.settings(targetLayerThickness=.001, maxFirstLayerThickness=5e-5, **offset))
        self.assertTrue(q['offsetTarget'] and q['exact'])
        self.assertAlmostEqual(q['first'], 5e-5)
        self.assertAlmostEqual(sum(q['heights']), .001)
        self.assertAlmostEqual(q['ratio'], 1.0529165, places=6)
        # no first cell height: thicknessRatio stays and gives the first cell
        q = self.wall(self.settings(targetLayerThickness=.001, **offset))
        self.assertEqual(q['ratio'], 1.25)
        self.assertAlmostEqual(sum(q['heights']), .001)
        # equal layers already fit under the first cell height
        q = self.wall(self.settings(targetLayerThickness=.001, maxFirstLayerThickness=.001, **offset))
        self.assertEqual(q['ratio'], 1)
        self.assertAlmostEqual(q['first'], .001 / 14)
        # the 2D mesher has no offset layers; zero turns the target off
        self.assertNotIn('offsetTarget', self.wall(self.settings(targetLayerThickness=0, maxFirstLayerThickness=5e-5, **offset)))

    def test_offset_layers_share_the_largest_ratio(self):
        md = self.settings(boundaryLayerArchitecture='offsetLayers', nLayers=14, maxFirstLayerThickness=5e-5,
                           patchBoundaryLayers={'blade': {'targetLayerThickness': .001},
                                                'hub': {'targetLayerThickness': .002}})
        walls = {name: {'size': .0005, 'type': 'wall'} for name in ('blade', 'hub', 'shroud')}
        patches = plan(md, walls)['patches']
        ratios = {round(patches[name]['ratio'], 9) for name in walls}
        self.assertEqual(len(ratios), 1)
        self.assertAlmostEqual(sum(patches['hub']['heights']), .002)
        self.assertAlmostEqual(patches['hub']['first'], 5e-5)
        self.assertAlmostEqual(sum(patches['blade']['heights']), .001)
        self.assertLess(patches['blade']['first'], 5e-5)
        # no target on the shroud: it keeps its first cell and takes the shared ratio
        self.assertNotIn('offsetTarget', patches['shroud'])
        self.assertAlmostEqual(patches['shroud']['first'], 5e-5)

    def test_offset_layers_warn_about_unequal_counts_and_ratios(self):
        # the mesher stops when layered patches differ in count (or in ratio, without a total thickness)
        walls = {name: {'size': .0005, 'type': 'wall'} for name in ('blade_1', 'blade_tip', 'hub')}
        md = self.settings(boundaryLayerArchitecture='offsetLayers', nLayers=0, maxFirstLayerThickness=5e-5,
                           patchBoundaryLayers={'blade_.*': {'nLayers': 5}, 'hub': {'nLayers': 14}, 'blade_1': {'nLayers': 14}})
        general = [w['message'] for w in plan(md, walls)['warnings'] if w['patch'] is None]
        self.assertTrue(any('same number of layers' in m and '5 layers on blade_tip' in m for m in general), general)
        md = self.settings(boundaryLayerArchitecture='offsetLayers', nLayers=5, maxFirstLayerThickness=5e-5,
                           patchBoundaryLayers={'hub': {'thicknessRatio': 1.1}})
        general = [w['message'] for w in plan(md, walls)['warnings'] if w['patch'] is None]
        self.assertTrue(any('same growth ratio' in m and 'ratio 1.1 on hub' in m for m in general), general)
        md['boundaryLayers']['targetLayerThickness'] = .001          # one ratio is found for all
        general = [w['message'] for w in plan(md, walls)['warnings'] if w['patch'] is None]
        self.assertFalse(any('same' in m for m in general), general)
        md['boundaryLayers']['boundaryLayerArchitecture'] = 'constraintPlanner'
        md['boundaryLayers']['patchBoundaryLayers'] = {'hub': {'nLayers': 3}}
        self.assertFalse(any('same' in w['message'] for w in plan(md, walls)['warnings']))

    def test_sheet_layers_on_a_periodic_passage_are_warned_about(self):
        # Legacy enhanced and the Constraint planner fail on a passage with periodic sides without the patch roles
        patches = {name: {'size': .0005, 'type': 'wall'} for name in ('blade_1', 'hub')}
        patches.update({name: {'size': .002, 'type': 'patch'} for name in ('periodic_1', 'periodic_2', 'inlet')})
        md = self.settings(boundaryLayerArchitecture='constraintPlanner', nLayers=0, patchBoundaryLayers={'hub': {'nLayers': 5}, 'blade_1': {'nLayers': 5}})
        general = lambda: [w['message'] for w in plan(md, patches)['warnings'] if w['patch'] is None]
        self.assertTrue(any('periodic sides (periodic_1, periodic_2)' in m and 'Offset layers' in m and 'fail where' in m for m in general()), general())
        md['cutCell'] = {'enabled': True}
        self.assertTrue(any('periodic sides' in m and 'With cut cells' in m for m in general()), general())
        md['boundaryLayers']['patchRoles'] = {'periodic': ['periodic_1', 'periodic_2']}     # the roles are given
        self.assertFalse(any('periodic sides' in m for m in general()), general())
        del md['boundaryLayers']['patchRoles']
        md['boundaryLayers']['boundaryLayerArchitecture'] = 'offsetLayers'                   # not a sheet method
        md['boundaryLayers']['maxFirstLayerThickness'] = 5e-5
        self.assertFalse(any('periodic sides' in m for m in general()), general())
        md['boundaryLayers']['boundaryLayerArchitecture'] = 'legacyEnhanced'
        del patches['periodic_2']                                                            # one such patch is no pair
        self.assertFalse(any('periodic sides' in m for m in general()), general())

    def test_few_cells_across_a_gap_on_a_snapped_mesh_are_warned_about(self):
        # Rotor 37: 3 and 4 cells asked across the tip gap lost the blade tip on the snapped mesh, 5 and 6 kept it
        patches = {name: {'size': .0005, 'type': 'wall'} for name in ('blade_tip', 'shroud')}
        md = self.settings(boundaryLayerArchitecture='constraintPlanner', nLayers=0, patchBoundaryLayers={'shroud': {'nLayers': 5}})
        md['gapFill'] = {'tipGap': {'patches': ['blade_tip', 'shroud'], 'cellsAcrossGap': 3}}
        general = lambda: [w['message'] for w in plan(md, patches)['warnings'] if w['patch'] is None]
        self.assertTrue(any('under 5 cells across a gap: tipGap (3)' in m for m in general()), general())
        md['gapFill']['tipGap']['cellsAcrossGap'] = 5
        self.assertFalse(any('cells across a gap' in m for m in general()), general())
        del md['gapFill']['tipGap']['cellsAcrossGap']                     # the default is 6
        self.assertFalse(any('cells across a gap' in m for m in general()), general())
        md['gapFill']['tipGap']['cellsAcrossGap'] = 3
        md['cutCell'] = {'enabled': True}                                 # cut cells follow a gap with 3
        self.assertFalse(any('cells across a gap' in m for m in general()), general())
        md = self.settings(boundaryLayerArchitecture='offsetLayers', nLayers=5, maxFirstLayerThickness=5e-5, gapFill=None)
        md['gapFill'] = {'tipGap': {'patches': ['blade_tip', 'shroud'], 'cellsAcrossGap': 3}}
        self.assertFalse(any('cells across a gap' in m for m in general()), general())
        md['cutCell'] = {'enabled': False}                                # offset layers on a snapped mesh
        self.assertTrue(any('cells across a gap' in m for m in general()), general())

    def test_thin_domain_on_a_snapped_mesh_is_warned_about(self):
        # NACA 0012 between two planes 0.1 apart, cells of 0.4: half the volume was lost with offset layers on a snapped mesh
        def thin(md):
            md.update(maxCellSize=.4, localRefinement={'upper': {'cellSize': .01}})
            r = plan(md, {'upper': {'size': .01, 'type': 'wall'}}, bounds=[[-.5, 0, -1], [1.5, .1, 1]])
            return any('geometry is only' in w['message'] for w in r['warnings'] if w['patch'] is None)
        offset = self.settings(boundaryLayerArchitecture='offsetLayers', nLayers=5, maxFirstLayerThickness=5e-5)
        self.assertFalse(thin(offset))
        self.assertFalse(thin(dict(offset, cutCell={'enabled': True})))
        self.assertTrue(thin(dict(offset, cutCell={'enabled': False})))
        sheet = self.settings(nLayers=5)
        self.assertTrue(thin(sheet))
        self.assertFalse(thin(dict(sheet, cutCell={'enabled': True})))

    def test_first_cell_merged_by_the_final_repair_is_warned_about(self):
        # the NACA 0012 section (Guide): wall cell 7.8 mm over a 5 um first layer, 30 offset layers at 1.2: the final
        # repair merged the first two layers (first cell 11 um); at 3.9 mm (aspect ratio 775) every layer stayed
        md = self.settings(boundaryLayerArchitecture='offsetLayers', nLayers=30, thicknessRatio=1.2, maxFirstLayerThickness=5e-6)

        def merge(size, md=md, mesher='cartesianMesh'):
            r = plan(md, {'upper': {'size': size, 'type': 'wall'}}, mesher=mesher)
            return [w['message'] for w in r['warnings'] if w['patch'] == 'upper' and 'final repair' in w['message']]
        w = merge(1 / 128)
        self.assertEqual(len(w), 1, w)
        self.assertIn('cannot bridge that jump', w[0])
        self.assertIn('about twice as thick (about 1.1e-05)', w[0])
        self.assertIn('cell size of 0.005 or less', w[0])
        self.assertIn('maxFirstLayerThickness) of 7.81e-06 or more', w[0])
        self.assertEqual(merge(1 / 256), [])
        # snapped: the layers stay as asked for, and checkMesh fails the first cells (measured on the same section)
        snapped = dict(md, cutCell={'enabled': False})
        self.assertEqual(merge(1 / 128, snapped), [])
        told = [w['message'] for w in plan(snapped, {'upper': {'size': 1 / 128, 'type': 'wall'}})['warnings'] if 'checkMesh reports' in w['message']]
        self.assertEqual(len(told), 1, told)
        self.assertIn('cell size of 0.005 or less', told[0])
        self.assertIn('maxFirstLayerThickness) of 7.81e-06 or more', told[0])
        # the sheet methods only with cut cells (the final repair runs on cut-cell meshes)
        sheet = self.settings(nLayers=8, maxFirstLayerThickness=5e-6, cappedFirstLayerGrowth='stretch')
        self.assertEqual(merge(1 / 128, sheet), [])
        sheet['cutCell'] = {'enabled': True}
        self.assertEqual(len(merge(1 / 128, sheet)), 1)
        self.assertEqual(merge(1 / 128, sheet, 'cartesian2DMesh'), [])


if __name__ == '__main__':
    unittest.main()
