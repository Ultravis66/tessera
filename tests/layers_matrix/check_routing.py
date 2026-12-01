#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the layer-matrix log classifier without running the mesher."""

import unittest

from routing import classify_route

CUT = 'Cut cells: surface in 2 consistently oriented pieces (0 open)\n'
CUT_DONE = 'Cut cells: 106 faces clipped, 22 cells cut, 0 cells gone\n'
SNAPPED = 'Checking for irregular surface connections\n'
PLANNER = 'CFMITCH V2.8 NEUTRAL PROJECTION CONFIG: floor=0\n'
ENHANCED = 'CFMITCH V2.3 HEIGHT CONFIG: enabled=0 maxEdgeRatio=1.5 maxMoveFraction=0.05 iterations=1\n'
OFFSET_SPEC = 'Offset layers: patch blade: 5 layers, first cell 0.001, ratio 1.3, total thickness 0.0090431\n'
OFFSET_FRONT = "Offset layers: 84 grid points lie nearer a layered wall's outer layer edge than any other boundary\n"


class RoutingTest(unittest.TestCase):
    def test_hybrid_methods_on_both_cores(self):
        for core_log, core in ((CUT + CUT_DONE, 'cut'), (SNAPPED, 'snapped')):
            for layer_log, method in ((PLANNER + ENHANCED, 'constraintPlanner'), (ENHANCED, 'legacyEnhanced')):
                with self.subTest(core=core, method=method):
                    route = classify_route(core_log + layer_log)
                    self.assertEqual((route['coreRoute'], route['layerRoute']), (core, method))

    def test_original_legacy(self):
        route = classify_route(SNAPPED + 'Adding layer subset 0 with 6 patches\n')
        self.assertEqual((route['coreRoute'], route['layerRoute']), ('snapped', 'legacy'))

    def test_completed_offset_extrusion(self):
        route = classify_route(
            OFFSET_SPEC + CUT + OFFSET_FRONT
            + 'Offset layers: 21 columns of 5 layer cells (105 cells) between the cut and the wall\n'
            + CUT_DONE
        )
        self.assertEqual((route['coreRoute'], route['layerRoute']), ('cut', 'offsetLayers'))
        self.assertTrue(route['cutCompleted'])
        self.assertEqual(route['offsetLayerSpecs'], 'present')
        self.assertEqual((route['offsetColumns'], route['offsetLayersPerColumn'], route['offsetLayerCells']), (21, 5, 105))

    def test_offset_with_no_layer_specs(self):
        route = classify_route('Offset layers: no patch asks for layers\n' + CUT + CUT_DONE)
        self.assertEqual((route['coreRoute'], route['layerRoute']), ('cut', None))
        self.assertEqual(route['offsetLayerSpecs'], 'none')
        self.assertIsNone(route['offsetColumns'])

    def test_failure_before_offset_front(self):
        route = classify_route(OFFSET_SPEC + CUT + 'FOAM FATAL ERROR:\n')
        self.assertEqual((route['coreRoute'], route['layerRoute']), ('cut', None))
        self.assertEqual(route['offsetLayerSpecs'], 'present')
        self.assertFalse(route['cutCompleted'])

    def test_failure_after_offset_front(self):
        route = classify_route(OFFSET_SPEC + CUT + OFFSET_FRONT + 'FOAM FATAL ERROR:\n')
        self.assertEqual((route['coreRoute'], route['layerRoute']), ('cut', 'offsetLayers'))
        self.assertFalse(route['cutCompleted'])
        self.assertIsNone(route['offsetColumns'])

    def test_zero_columns_is_an_observed_extrusion(self):
        route = classify_route(CUT + 'Offset layers: 0 columns of 5 layer cells (0 cells)\n')
        self.assertEqual(route['layerRoute'], 'offsetLayers')
        self.assertEqual(route['offsetColumns'], 0)

    def test_configuration_or_refusal_cannot_prove_a_route(self):
        log = OFFSET_SPEC + 'boundaryLayerArchitecture legacy cannot be combined with cut cells\n'
        route = classify_route(log)
        self.assertEqual((route['coreRoute'], route['layerRoute']), (None, None))
        self.assertFalse(route['cutCompleted'])

    def test_legacy_fallback_does_not_erase_entered_method(self):
        route = classify_route(SNAPPED + PLANNER + ENHANCED + '    The mesh is completed WITHOUT boundary layers.\n')
        self.assertEqual(route['layerRoute'], 'constraintPlanner')
        self.assertTrue(route['layerFallbackObserved'])


if __name__ == '__main__':
    unittest.main()
