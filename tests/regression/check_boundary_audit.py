#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Analytic boundary audit checks on small in-memory surfaces and a written case."""
import json
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np
import vtk

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tools/summary'))
from boundary_audit import (Locator, Triangles, add_block, audit, components, existing_layers,  # noqa: E402
                            boundary_components, indexed_polydata, interface_reports, measure_patch, patch_mapping, write_surfaces)


class BoundaryAuditTest(unittest.TestCase):
    def test_parallel_patches_and_sign(self):
        inputs = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]])
        points = np.vstack([inputs, inputs + [0., 0., .2]])
        tri = np.array([[0, 1, 2], [3, 4, 5]])
        mesh = Triangles(points, tri[1:], np.array([7]))
        source = Triangles(points, tri[:1], np.array([5]))
        union = Locator(indexed_polydata(points, tri))
        result = measure_patch(mesh, source, union, np.array(['upper', 'lower']), 'upper', 1e-9, .1, 5)
        for direction in ('meshToReference', 'referenceToMesh'):
            row = result[direction]
            self.assertAlmostEqual(row['interiorDistance']['max'], .2)
            self.assertAlmostEqual(row['signedOffset']['mean'], .2)
            self.assertAlmostEqual(row['components']['positiveOffsetAbsolute']['sampledArea'], .5)
            self.assertEqual(row['components']['offSurfaceAbsolute']['count'], 1)
        self.assertAlmostEqual(result['meshToReference']['foreignPatchSampleArea']['lower'], .5)
        self.assertAlmostEqual(result['meshToReference']['interiorDistanceToAnyPatch']['max'], 0.)
        self.assertAlmostEqual(result['meshToReference']['vertexDistanceToAnyPatch']['max'], 0.)
        self.assertAlmostEqual(result['meshToReference']['sampleAreaPctOffAnyPatch'], 0.)

    def test_warped_quad_interiors_and_edge_connectivity(self):
        # Opposite triangulations agree at all four vertices and enclose a gap inside.
        points = np.array([[0., 0., 0.], [1., 0., 0.], [1., 1., .5], [0., 1., 0.]])
        mesh = Triangles(points, np.array([[0, 1, 2], [0, 2, 3]]), np.array([7, 7]))
        source = Triangles(points, np.array([[0, 1, 3], [1, 2, 3]]), np.array([0, 1]))
        result = measure_patch(mesh, source, source.locator, np.array(['wall', 'wall']), 'wall', 1e-9, .05, 5)
        for direction in ('meshToReference', 'referenceToMesh'):
            self.assertAlmostEqual(result[direction]['vertexDistance']['max'], 0.)
            self.assertGreater(result[direction]['interiorDistance']['max'], .1)
        self.assertEqual(result['meshToReference']['components']['offSurfaceAbsolute']['count'], 1)
        points = np.vstack([points, [[0., 0., .5], [0., 1., .5]]])
        mesh = Triangles(points, np.array([[0, 1, 2], [0, 2, 3], [1, 4, 5]]), np.arange(3))
        active = np.ones(3, bool)
        self.assertEqual(components(mesh, active, mesh.area, np.zeros(3), mesh.coords.mean(1), 5)['count'], 2)

    def test_component_count_uses_original_edges_across_patch_names(self):
        # A quad and triangle meet across a patch seam. Another triangle only
        # touches a vertex. A third coincides with a potential quad diagonal.
        # Neither is connected to the quad through a physical polygon edge.
        refs = np.array([[0, 1, 2], [0, 2, 3], [3, 2, 4]])
        sizes = [4, 3, 3, 3]
        vertices = np.array([0, 1, 2, 3, 3, 2, 4, 0, 5, 6, 0, 2, 7])
        result = boundary_components(refs, np.r_[0, np.cumsum(sizes)], vertices,
                                     [('side', 0, 1), ('tip', 1, 3)])
        self.assertEqual(result['reference']['count'], 1)
        self.assertEqual(result['mesh']['count'], 3)
        self.assertEqual(result['difference'], 2)
        self.assertEqual(result['mesh']['nonManifoldEdges'], 0)

    def test_named_rim_distance_and_unmatched(self):
        points = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., -1., 0.]])
        tri = np.array([[0, 1, 2], [1, 0, 3]])
        names = np.array(['upper', 'lower'])
        mesh, source = vtk.vtkMultiBlockDataSet(), vtk.vtkMultiBlockDataSet()
        reports = interface_reports(points, tri, names, points + [0., 0., .3], tri, names, mesh, source)
        rim, *_ = reports['edges']
        self.assertEqual(rim['patches'], ('lower', 'upper'))
        self.assertAlmostEqual(rim['referenceToMesh']['distance']['max'], .3)
        self.assertAlmostEqual(rim['meshToReference']['distance']['max'], .3)
        names = np.array(['upper', 'wrong'])
        reports = interface_reports(points, tri, names, points, tri, np.array(['lower', 'upper']), mesh, source)
        ref_only = next(row for row in reports['edges'] if row['patches'] == ('upper', 'wrong'))
        self.assertIn('referenceToMesh', ref_only)
        self.assertNotIn('meshToReference', ref_only)
        self.assertNotIn('distance', ref_only['referenceToMesh'])

    def test_declared_map_and_missing_geometry(self):
        mapping = {'renameBoundary': {'newPatchNames': {'"b[0-9]"': {'newName': 'blades'}}}}
        patches = [('blades', 0, 2), ('empty', 2, 0), ('different', 2, 1)]
        expected = ({'b1': 'blades', 'b2': 'blades', 'empty': 'empty'}, ['empty'], ['different'])
        self.assertEqual(patch_mapping(['b1', 'b2', 'empty'], patches, mapping, {}), expected)
        mapping['renameBoundary']['newPatchNames'] = ['b[0-9]', {'newName': 'blades'}]
        self.assertEqual(patch_mapping(['b1', 'b2', 'empty'], patches, mapping, {}), expected)

    def test_layer_report_excludes_zero_area_faces(self):
        points = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]])
        offsets = np.array([0, 3, 6])
        labels = np.array([0, 1, 2, 0, 1, 0])
        patch = [('wall', 0, 2)]
        with tempfile.TemporaryDirectory() as temp:
            case = Path(temp)
            summary = case / 'run_summary.json'
            summary.write_text('{"layerReport": {"wall": {"faces": 1}}}')
            provenance = existing_layers(case, patch, (points, offsets, labels))
            self.assertEqual(provenance['patches']['wall']['faces'], 1)
            self.assertEqual(provenance['zeroAreaFacesExcluded'], {'wall': 1})
            summary.write_text('{"layerReport": {"wall": {"faces": 0}}}')
            provenance = existing_layers(case, patch, (points, offsets, labels))
            self.assertEqual(provenance['faceCountMismatch'], ['wall'])

    def test_multiblock_large_compressed_surface_round_trip(self):
        # Appended mode in VTK 9.1 could appear to work on one-cell fixtures.
        rng = np.random.default_rng(13)
        points = rng.random((30000, 3))
        tris = np.arange(len(points)).reshape(-1, 3)
        scene = vtk.vtkMultiBlockDataSet()
        add_block(scene, 'surface', indexed_polydata(points, tris))
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / 'boundary.vtm'
            write_surfaces(scene, path)
            reader = vtk.vtkXMLMultiBlockDataReader()
            reader.SetFileName(str(path))
            reader.Update()
            self.assertEqual(reader.GetOutput().GetBlock(0).GetNumberOfCells(), len(tris))

    def test_written_case_and_paraview_round_trip(self):
        with tempfile.TemporaryDirectory() as temp:
            case, out = Path(temp) / 'case', Path(temp) / 'out'
            poly = case / 'constant/polyMesh'
            poly.mkdir(parents=True)
            (case / 'system').mkdir()
            (case / 'system/meshDict').write_text('surfaceFile "constant/reference.fms";\n')
            (case / 'constant/reference.fms').write_text(
                '1\n( source wall )\n3\n((0 0 0)(1 0 0)(0 1 0))\n1\n(((0 1 2) 0))\n0\n()\n')
            header = 'FoamFile\n{\nversion 2.0;\nformat ascii;\n}\n'
            (poly / 'points').write_text(header + '3\n((0 0 0.1)(1 0 0.1)(0 1 0.1))\n')
            (poly / 'faces').write_text(header + '1\n(3(0 1 2))\n')
            (poly / 'boundary').write_text(header + '1\n( wall {type wall; nFaces 1; startFace 0;} )\n')
            audit(case, out, overrides={'source': 'wall'})
            report = json.loads((out / 'report.json').read_text())
            self.assertAlmostEqual(report['patches']['wall']['meshToReference']['vertexDistance']['max'], .1)
            view = vtk.vtkXMLMultiBlockDataReader()
            view.SetFileName(str(out / 'boundary.vtm'))
            view.Update()
            mesh_block = view.GetOutput().GetBlock(0).GetBlock(0)
            self.assertEqual(mesh_block.GetNumberOfCells(), 1)
            self.assertAlmostEqual(mesh_block.GetCellData().GetArray('distance').GetTuple1(0), .1)


if __name__ == '__main__':
    unittest.main()
