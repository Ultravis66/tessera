#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Patch-matched fidelity and normal layer heights on the geometry the GUI renders."""
import base64
import importlib.util
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'tests/tools'))
from check_layer_stack_audit import fixture, write_list_file

# Import the actual GUI encoder, including its VTK polygon-to-triangle filter.
spec = importlib.util.spec_from_file_location('tessera_test_gui', ROOT / 'gui/server.py')
gui = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gui)

import wall_views
from surface_fidelity import read_list


def scalars(response, name):
    return np.frombuffer(base64.b64decode(response['geometry']['triScalars'][name]), '<f4')


def write_reference(root):
    """A CAD deck 0.04 from the wall, plus an intentionally closer foreign region."""
    normal = np.array([.6, 0, .8])
    u = np.array([.8, 0, -.6])
    lateral = np.array([0., 1., 0.])
    origin = .04 * normal
    design = np.array([origin, origin + 5 * u, origin + 5 * u + lateral, origin + lateral])
    foreign = design - origin
    path = root / 'constant/design.fms'
    with path.open('w') as stream:
        stream.write('2\n(\ndesign wall\nforeign wall\n)\n8\n(\n')
        np.savetxt(stream, np.vstack((design, foreign)), fmt='(%.12g %.12g %.12g)')
        stream.write(')\n4\n(\n((0 1 2) 0)\n((0 2 3) 0)\n((4 5 6) 1)\n((4 6 7) 1)\n)\n'
                     '1\n(\n(0 2)\n)\n0()\n0()\n0()\n')
    with (root / 'system/meshDict').open('a') as stream:
        stream.write('surfaceFile "constant/design.fms";\n'
                     'renameBoundary { newPatchNames { design { newName base; } } }\n')
    return normal


class PatchViewTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.pm = fixture(self.root, [.1, .1, .2, .2], [1, 1, 2],
                          [lambda h: 0, lambda h: .4*h, lambda h: h, lambda h: h+1])

    def test_same_patch_fidelity_with_signed_area_and_declared_feature(self):
        write_reference(self.root)
        result = wall_views.fidelity(self.root, 'base', gui.polydata_payload)
        json.dumps(result, allow_nan=False)
        summary = result['summary']
        self.assertEqual(summary['status'], 'ready')
        self.assertEqual(summary['sourceRegions'], ['design'])
        self.assertAlmostEqual(summary['meshArea'], 4)
        self.assertAlmostEqual(summary['referenceArea'], 5)
        self.assertAlmostEqual(summary['areaDifference'], -1)
        self.assertAlmostEqual(summary['areaErrorPct'], -20)
        self.assertAlmostEqual(summary['vertexDistance']['max'], .04)
        self.assertAlmostEqual(summary['distance']['max'], .04)
        self.assertEqual(result['referenceWire']['nEdges'], 5)
        np.testing.assert_allclose(scalars(result, 'cadDistance'), [.04] * 6)

    def test_input_to_mesh_exposes_omitted_strip(self):
        write_reference(self.root)
        result = wall_views.fidelity(self.root, 'base', gui.polydata_payload, from_input=True)
        json.dumps(result, allow_nan=False)
        self.assertEqual(result['geometry']['nFaces'], 2)
        self.assertEqual(result['summary']['areaErrorPct'], -20)
        self.assertAlmostEqual(result['summary']['maxDistance'], np.hypot(1, .04))
        np.testing.assert_allclose(scalars(result, 'cadDistance'), [np.hypot(1, .04)] * 2)

    def test_vertex_spike_is_included_in_its_wall_polygon(self):
        normal = write_reference(self.root)
        path = self.pm / 'points'
        points = read_list(path, 'points')
        points[0] -= .08 * normal
        write_list_file(path, 'vectorField', ['(%s)' % ' '.join(map(str, p)) for p in points])
        result = wall_views.fidelity(self.root, 'base', gui.polydata_payload)
        summary = result['summary']
        self.assertAlmostEqual(summary['maxDistance'], .12)
        self.assertLess(summary['distance']['max'], .12)
        np.testing.assert_allclose(scalars(result, 'cadDistance'), [.12, .12, .04, .04, .04, .04])
        self.assertEqual(result['geometry']['nFaces'], 3)

    def test_unmapped_patches_keep_geometry_and_missing_values(self):
        write_reference(self.root)
        result = wall_views.fidelity(self.root, 'other', gui.polydata_payload)
        self.assertEqual(result['summary']['status'], 'unmapped')
        self.assertIsNone(result['summary']['maxDistance'])
        self.assertIsNone(result['summary']['referenceArea'])
        self.assertTrue(np.all(scalars(result, 'cadDistance') == -1))
        self.assertNotIn('cadDistance', result['geometry']['scalarRange'])

    def test_layer_scalars_follow_polygon_winding_and_actual_gui_geometry(self):
        result = wall_views.layers(self.root, 'base', gui.polydata_payload)
        json.dumps(result, allow_nan=False)
        summary = result['summary']
        self.assertEqual(summary['status'], 'ready')
        self.assertEqual(summary['requestedLayers'], 2)
        self.assertEqual(summary['statuses']['geometric']['faces'], 3)
        self.assertAlmostEqual(summary['targets']['stack'], .15)
        self.assertAlmostEqual(summary['firstNormalHeight']['areaWeightedMetres']['p95'], .08)
        np.testing.assert_allclose(scalars(result, 'layerCount'), [2] * 6)
        np.testing.assert_allclose(scalars(result, 'firstNormalHeight'), [.04]*2 + [.06]*2 + [.08]*2)
        np.testing.assert_allclose(scalars(result, 'stackNormalHeight'), [.1]*2 + [.15]*2 + [.2]*2)
        np.testing.assert_allclose(scalars(result, 'stackErrorPct'), [-100/3]*2 + [0]*2 + [100/3]*2, atol=1e-10)
        viewer_patch = next(p for p in gui.api_patches(self.root)['patches'] if p['name'] == 'base')

        def triangles(payload):
            points = np.frombuffer(base64.b64decode(payload['positions']), '<f4').reshape(-1, 3)
            ids = np.frombuffer(base64.b64decode(payload['triangles']), '<u4').reshape(-1, 3)
            return sorted(tuple(sorted(map(tuple, tri))) for tri in points[ids])

        self.assertEqual(triangles(result['geometry']), triangles(viewer_patch))

    def test_measurement_without_a_physical_target(self):
        dictionary = self.root / 'system/meshDict'
        dictionary.write_text(dictionary.read_text().replace('targetLayerThickness 0.15;', ''))
        result = wall_views.layers(self.root, 'base', gui.polydata_payload)
        self.assertIsNone(result['summary']['targets']['stack'])
        self.assertAlmostEqual(result['summary']['stackNormalHeight']['areaWeightedMetres']['max'], .2)
        missing = result['geometry']['missingScalars']['stackErrorPct']
        self.assertTrue(np.all(scalars(result, 'stackErrorPct') == missing))

    def test_missing_log_rollback_and_confirmed_absence(self):
        log = self.root / 'log.cartesianMesh'
        log.unlink()
        for text, name, expected in [
            (None, 'unconfirmed-generation', -1),
            ('Starting refining boundary layers\nINITIAL REFBL ROLLBACK: restored\n', 'rolled-back', -1),
            ('Mesh completed WITHOUT boundary layers\n', 'no-layers', 0),
        ]:
            if text:
                log.write_text(text)
            result = wall_views.layers(self.root, 'base', gui.polydata_payload)
            self.assertEqual(result['summary']['statuses'][name]['faces'], 3)
            self.assertTrue(np.all(scalars(result, 'layerCount') == expected))
            self.assertIsNone(result['summary']['stackNormalHeight']['areaWeightedMetres'])

    def test_changed_request_is_comparison_only_and_identifies_its_provenance(self):
        dictionary = self.root / 'system/meshDict'
        dictionary.write_text(dictionary.read_text().replace('targetLayerThickness 0.15',
                                                           'targetLayerThickness 0.5'))
        timestamp = (self.pm / 'owner').stat().st_mtime_ns + 1000000000
        os.utime(dictionary, ns=(timestamp, timestamp))
        result = wall_views.layers(self.root, 'base', gui.polydata_payload)
        summary = result['summary']
        self.assertEqual(summary['settingsSource'], 'current-saved-meshDict')
        self.assertTrue(summary['settingsModifiedAfterMesh'])
        self.assertAlmostEqual(summary['targets']['stack'], .5)
        np.testing.assert_allclose(scalars(result, 'stackNormalHeight'), [.1]*2 + [.15]*2 + [.2]*2)

    def test_stale_log_cannot_confirm_written_layer_generation(self):
        log = self.root / 'log.cartesianMesh'
        timestamp = (self.pm / 'owner').stat().st_mtime_ns - 1000000000
        os.utime(log, ns=(timestamp, timestamp))
        result = wall_views.layers(self.root, 'base', gui.polydata_payload)
        summary = result['summary']
        self.assertEqual(summary['generation'], {'scope': 'older-than-written-mesh', 'state': 'unknown'})
        self.assertEqual(summary['statuses']['unconfirmed-generation']['faces'], 3)
        self.assertTrue(np.all(scalars(result, 'layerCount') == -1))

    def test_layer_requests_follow_original_names_and_censor_mixed_merges(self):
        write_reference(self.root)
        dictionary = self.root / 'system/meshDict'
        original = dictionary.read_text().replace('base { nLayers 2;', 'design { nLayers 2;')
        dictionary.write_text(original)
        result = wall_views.layers(self.root, 'base', gui.polydata_payload)
        self.assertEqual(result['summary']['sourceRegions'], ['design'])
        self.assertEqual(result['summary']['requestedLayers'], 2)
        self.assertEqual(result['summary']['statuses']['geometric']['faces'], 3)
        dictionary.write_text(original.replace('design { newName base; }',
                                               'design { newName base; } foreign { newName base; }'))
        result = wall_views.layers(self.root, 'base', gui.polydata_payload)
        self.assertEqual(result['summary']['status'], 'mixed-request')
        self.assertEqual(result['summary']['sourceRegions'], ['design', 'foreign'])
        self.assertIsNone(result['summary']['requestedLayers'])
        self.assertTrue(np.all(scalars(result, 'stackNormalHeight') == -1))

    def test_empty_mesh_patch_is_not_a_layer_stack(self):
        boundary = self.pm / 'boundary'
        boundary.write_text(boundary.read_text().replace('base { type wall', 'base { type empty'))
        result = wall_views.layers(self.root, 'base', gui.polydata_payload)
        self.assertEqual(result['summary']['status'], 'unsupported-patch')
        self.assertTrue(np.all(scalars(result, 'layerCount') == -1))


class BoundaryPolicyTests(unittest.TestCase):
    def test_connectivity_edits_preserve_gaps_and_reject_stale_modes(self):
        with tempfile.TemporaryDirectory() as work:
            case = Path(work)
            (case / 'system').mkdir()
            policy = case / 'system/boundaryAcceptance.json'
            gap = {'gaps': [{'source': 'tip', 'opposing': 'shroud'}]}
            policy.write_text(json.dumps(gap))
            with patch.object(gui.mcp, 'case_dir', return_value=case), \
                 patch.object(gui.mcp, 'is_running', return_value=False), \
                 patch.object(gui, 'mesher_alive_in', return_value=False):
                def save(previous, mode):
                    return gui.save_boundary_mode({'case': str(case), 'previous': previous, 'mode': mode})
                save('off', 'whole')
                self.assertEqual(gui.boundary_policy_info(case)['mode'], 'whole')
                with self.assertRaises(gui.mcp.ToolError):
                    save('off', 'patches')
                save('whole', 'off')
                self.assertEqual(json.loads(policy.read_text()), gap)
                policy.unlink()
                save('off', 'patches')
                save('patches', 'off')
                self.assertFalse(policy.exists())
                policy.write_text('{')
                self.assertTrue(gui.boundary_policy_info(case)['readOnly'])
                with self.assertRaises(ValueError):
                    save('off', 'whole')
                self.assertEqual(policy.read_text(), '{')


if __name__ == '__main__':
    unittest.main()
