#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check that per-patch compaction keeps the former VTK preview geometry."""
from pathlib import Path
import runpy
import unittest

import numpy as np
import vtk
from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray, vtk_to_numpy

gui = runpy.run_path(str(Path(__file__).resolve().parents[2] / 'gui/server.py'))


def original(points, triangles):
    pd = vtk.vtkPolyData()
    p = vtk.vtkPoints()
    p.SetData(numpy_to_vtk(points, deep=True))
    pd.SetPoints(p)
    cells = np.hstack([np.full((len(triangles), 1), 3), triangles]).ravel()
    ca = vtk.vtkCellArray()
    ca.SetCells(len(triangles), numpy_to_vtkIdTypeArray(cells.astype(np.int64), deep=True))
    pd.SetPolys(ca)
    clean = vtk.vtkCleanPolyData()
    clean.SetInputData(pd)
    clean.Update()
    return clean.GetOutput()


class Preview(unittest.TestCase):
    def test_patch(self):
        pts = np.array([[1, 0, 0], [0, 0, 0], [0, 1, 0], [1, 0, 0],
                        [1, 1, 1], [900, 900, 900], [1+1e-10, 0, 0]], float)
        for triangles in ([[1, 3, 2], [2, 0, 4], [6, 4, 2]],
                          [[1, 3, 2], [3, 0, 2], [4, 4, 4]]):
            tris = np.array(triangles)
            reference = original(pts, tris)
            current = gui['patch_polydata'](pts, tris)
            self.assertEqual(reference.GetBounds(), current.GetBounds())
            np.testing.assert_array_equal(vtk_to_numpy(reference.GetPoints().GetData()),
                                          vtk_to_numpy(current.GetPoints().GetData()))
            for method in ('GetPolys', 'GetLines', 'GetVerts'):
                np.testing.assert_array_equal(vtk_to_numpy(getattr(reference, method)().GetData()),
                                              vtk_to_numpy(getattr(current, method)().GetData()))
            self.assertEqual(gui['polydata_payload'](reference), gui['polydata_payload'](current))

    def test_invalid_index(self):
        for i in (-1, 3):
            with self.assertRaises(gui['mcp'].ToolError):
                gui['patch_polydata'](np.zeros((3, 3)), np.array([[0, i, 2]]))


if __name__ == '__main__':
    unittest.main()
