#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Test layer reporting on real polyMesh columns with reversed and zero cell volumes."""
import contextlib
import io
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tools' / 'summary'))
from layer_report import Mesh, layer_report, measure_patch


def column_mesh(case, columns):
    """Write disconnected hexahedral columns. Reversing two slice heights folds a layer."""
    pm = Path(case) / 'constant' / 'polyMesh'
    pm.mkdir(parents=True)
    points, internal, wall, other = [], [], [], []
    cell = 0
    for index, (width, heights) in enumerate(columns):
        rings = []
        for z in heights:
            start = len(points)
            for x, y in ((0, 0), (width, 0), (width, 1), (0, 1)):
                points.append((3 * index + x, y, z))
            rings.append(tuple(range(start, start + 4)))
        wall.append((rings[0][::-1], cell, None))
        for lower, upper in zip(rings, rings[1:]):
            for j in range(4):
                k = (j + 1) % 4
                other.append(((lower[j], lower[k], upper[k], upper[j]), cell, None))
            if upper == rings[-1]:
                other.append((upper, cell, None))
            else:
                internal.append((upper, cell, cell + 1))
            cell += 1

    def write(name, contents):
        kind = dict(points='vectorField', faces='faceList', boundary='polyBoundaryMesh').get(name, 'labelList')
        header = ('FoamFile\n{\n version 2.0;\n format ascii;\n'
                  f' class {kind};\n object {name};\n}}\n')
        (pm / name).write_text(header + contents)

    def as_list(items):
        return f'{len(items)}\n(\n' + '\n'.join(items) + '\n)\n'

    faces = internal + wall + other
    write('points', as_list([f'({x} {y} {z})' for x, y, z in points]))
    write('faces', as_list(['4(' + ' '.join(map(str, face)) + ')' for face, own, nei in faces]))
    write('owner', as_list([str(own) for face, own, nei in faces]))
    write('neighbour', as_list([str(nei) for face, own, nei in internal]))
    write('boundary', f'2\n(\nwall {{ type wall; nFaces {len(wall)}; startFace {len(internal)}; }}\n'
          f'other {{ type patch; nFaces {len(other)}; startFace {len(internal) + len(wall)}; }}\n)\n')
    return Mesh(case)


class SignedLayerVolumes(unittest.TestCase):
    def report(self, columns, layers):
        with tempfile.TemporaryDirectory() as case:
            mesh = column_mesh(case, columns)
            return measure_patch(mesh, mesh.patch('wall'), layers)

    def fixture(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        case = Path(tmp.name)
        column_mesh(case, [(1, [0, .02, .04, .06, .56]), (1, [0, .02, .01, .04, .50]),
                           (1, [0, .02, .02, .04, .50]), (2, [0, .02, .04, .54, .53])])
        (case / 'system').mkdir()
        (case / 'system/meshDict').write_text(
            'boundaryLayers { nLayers 0; patchBoundaryLayers { wall { nLayers 3; } } }')
        (case / 'system/controlDict').write_text(
            'FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }\n'
            'application cartesianMesh; startFrom startTime; startTime 0; stopAt endTime; '
            'endTime 1; deltaT 1; writeControl timeStep; writeInterval 1;')
        (case / 'log.cartesianMesh').write_text('Exec : cartesianMesh\n')
        return case

    def test_incomplete_reader_falls_back_to_declared_sample(self):
        case = self.fixture()
        def truncated(command, **kwargs):
            Path(command[-1]).write_bytes(b'incomplete')
        with patch('layer_report.subprocess.run', truncated), contextlib.redirect_stderr(io.StringIO()) as error:
            result = layer_report(case, sample=2, native='meshLayerWalk')
        self.assertIn('Full layer walk unavailable', error.getvalue())
        self.assertEqual(result, layer_report(case, sample=2))
        self.assertEqual(result['wall']['sampled'], 2)
        self.assertEqual(result['wall']['faces'], 4)

    @unittest.skipUnless(os.getenv('MESH_LAYER_WALK'), 'Set MESH_LAYER_WALK to test the OpenFOAM reader')
    def test_native_matches_all_columns_including_folds(self):
        case = self.fixture()
        full = layer_report(case)['wall']
        native = layer_report(case, sample=1, native=os.environ['MESH_LAYER_WALK'])['wall']
        self.assertEqual(native['sampled'], 4)
        self.assertEqual(native['nonPositiveVolumeColumns'], 2)
        self.assertEqual(native.keys(), full.keys())
        for key, value in full.items():
            if isinstance(value, float):
                self.assertAlmostEqual(native[key], value, msg=key)
            else:
                self.assertEqual(native[key], value, key)

    def test_report_uses_native_mesher_and_saved_patch_request(self):
        with tempfile.TemporaryDirectory() as folder:
            case = Path(folder)
            mesh = column_mesh(case, [(1, [0, .02, .04, .06, .56])])
            (case / 'system').mkdir()
            settings = case / 'system/meshDict'
            settings.write_text('boundaryLayers { boundaryLayerArchitecture constraintPlanner; '
                                'nLayers 0; targetLayerThickness 0.1; excludedPatches (wall); '
                                'patchBoundaryLayers { wall { nLayers 3; targetLayerThickness 0.06; } } }')
            log = case / 'log.cartesianMesh'
            log.write_text('Exec : cartesianMesh\n')
            recorded = layer_report(case, mesh=mesh)['wall']['requested']
            self.assertEqual(recorded['targetLayerThickness'], .06)
            self.assertEqual(recorded['nLayers'], 3)
            settings.write_text(settings.read_text().replace('excludedPatches (wall);', ''))
            log.write_text('Exec : cartesian2DMesh\n')
            self.assertNotIn('targetLayerThickness', layer_report(case, mesh=mesh)['wall']['requested'])
            settings.write_text(settings.read_text().replace('targetLayerThickness 0.06', 'targetLayerThickness 0'))
            log.write_text('Exec : cartesianMesh\n')
            self.assertNotIn('targetLayerThickness', layer_report(case, mesh=mesh)['wall']['requested'])

    def test_inverted_interior_layer_excludes_its_column_by_area(self):
        good = (1, [0, .02, .04, .06, .56])
        folded = (2, [0, .02, .01, .03, .53])
        report = self.report([good, folded], 3)
        self.assertEqual(report['nonPositiveVolumeColumns'], 1)
        self.assertEqual(report['sampled'], 2)
        self.assertAlmostEqual(report['areaWithLayersPct'], 100 / 3)
        self.assertAlmostEqual(report['areaWithAllLayersPct'], 100 / 3)
        self.assertEqual(report['layersMedian'], 3)
        self.assertAlmostEqual(report['stack'], .06)
        self.assertAlmostEqual(report['jumpToNextCell'], 25)

    def test_zero_and_inverted_wall_cells_have_no_layer_statistics(self):
        for first in (0, -.02):
            with self.subTest(first=first):
                report = self.report([(1, [0, first, .04, .06, .56])], 3)
                self.assertEqual(report['nonPositiveVolumeColumns'], 1)
                self.assertEqual(report['areaWithLayersPct'], 0)
                self.assertIsNone(report['firstLayer'])
                self.assertIsNone(report['jumpToNextCell'])

    def test_inversion_above_requested_stack_does_not_erase_valid_layers(self):
        report = self.report([(1, [0, .02, .04, .03])], 2)
        self.assertNotIn('nonPositiveVolumeColumns', report)
        self.assertEqual(report['areaWithAllLayersPct'], 100)
        self.assertAlmostEqual(report['stack'], .04)
        self.assertIsNone(report['jumpToNextCell'])

    def test_fold_beyond_growth_cutoff_does_not_erase_partial_stack(self):
        report = self.report([(1, [0, .02, .04, .54, .53])], 4)
        self.assertNotIn('nonPositiveVolumeColumns', report)
        self.assertEqual(report['areaWithLayersPct'], 100)
        self.assertEqual(report['areaWithAllLayersPct'], 0)
        self.assertEqual(report['layersMedian'], 2)
        self.assertAlmostEqual(report['jumpToNextCell'], 25)


if __name__ == '__main__':
    unittest.main()
