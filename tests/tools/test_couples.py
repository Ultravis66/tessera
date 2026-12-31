#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Point values on a sliding interface (tools/post/couples.py): two blocks of cells that meet at x = 1 with cells of
different height, a field linear in x, and wrong values on the points of the interface as the stored patch gives them.

    python3 tests/tools/test_couples.py"""
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(REPO / 'tools' / 'post'), str(REPO / 'tools' / 'summary')]
try:
    import vtk
    from vtk.util.numpy_support import numpy_to_vtk, vtk_to_numpy
except ImportError:
    vtk = None
import couples  # noqa: E402

HEAD = 'FoamFile\n{\n    format ascii;\n    class %s;\n    object %s;\n}\n'
BOUNDARY = '''6
(
    wall { type wall; nFaces %d; startFace 0; }
    left { type patch; nFaces %d; startFace %d; }
    right { type patch; nFaces %d; startFace %d; }
    nonConformalCyclic_on_left { type nonConformalCyclic; nFaces 0; startFace %d; neighbourPatch nonConformalCyclic_on_right; originalPatch left; }
    nonConformalCyclic_on_right { type nonConformalCyclic; nFaces 0; startFace %d; neighbourPatch nonConformalCyclic_on_left; originalPatch right; }
    nonConformalError_on_left { type nonConformalError; nFaces 0; startFace %d; originalPatch left; }
)
'''


@unittest.skipIf(vtk is None, 'needs vtk')
class Couples(unittest.TestCase):
    def blocks(self, gap=0.0):
        """Two blocks of 4 cells along x, the left one 6 cells high, the right one 5; 2 cells deep, 1 x 1 x 0.4 m each."""
        points, cells, sides, floor = [], [], {'left': [], 'right': []}, []
        for name, x0, ny in (('left', 0.0, 6), ('right', 1.0 + gap, 5)):
            base, nx, nz = len(points), 4, 2
            at = lambda i, j, k: base + i + (nx + 1) * (j + (ny + 1) * k)      # noqa: B023,E731
            points += [(x0 + i / nx, j / ny, 0.4 * k / nz) for k in range(nz + 1) for j in range(ny + 1) for i in range(nx + 1)]
            for k in range(nz):
                for j in range(ny):
                    for i in range(nx):
                        cells.append([at(i, j, k), at(i + 1, j, k), at(i + 1, j + 1, k), at(i, j + 1, k),
                                      at(i, j, k + 1), at(i + 1, j, k + 1), at(i + 1, j + 1, k + 1), at(i, j + 1, k + 1)])
                    i = nx if name == 'left' else 0
                    sides[name].append([at(i, j, k), at(i, j + 1, k), at(i, j + 1, k + 1), at(i, j, k + 1)])
                for i in range(nx):
                    floor.append([at(i, 0, k), at(i + 1, 0, k), at(i + 1, 0, k + 1), at(i, 0, k + 1)])
        P = np.array(points)
        grid = vtk.vtkUnstructuredGrid()
        pts = vtk.vtkPoints()
        pts.SetData(numpy_to_vtk(P, deep=1))
        grid.SetPoints(pts)
        for c in cells:
            ids = vtk.vtkIdList()
            for p in c:
                ids.InsertNextId(p)
            grid.InsertNextCell(vtk.VTK_HEXAHEDRON, ids)
        field = lambda x: np.stack([1 + 2 * x[:, 0], 3 * x[:, 0], 0 * x[:, 0]], 1)      # noqa: E731
        middle = np.array([P[c].mean(0) for c in cells])
        U, V = field(middle), field(P)
        ends = {n: np.unique(np.array(f)) for n, f in sides.items()}
        for e in ends.values():
            V[e] = 0.0                               # what the patch holds there
        for data, v in ((grid.GetCellData(), U), (grid.GetPointData(), V)):
            a = numpy_to_vtk(v, deep=1)
            a.SetName('U')
            data.AddArray(a)
        folder = Path(self.tmp.name) / 'c'
        mesh = folder / 'constant' / 'polyMesh'
        mesh.mkdir(parents=True, exist_ok=True)
        faces = floor + sides['left'] + sides['right']
        (mesh / 'faces').write_text(HEAD % ('faceList', 'faces') + '%d\n(\n%s\n)\n' % (len(faces), '\n'.join('4(%s)' % ' '.join(map(str, f)) for f in faces)))
        a, b, n = len(floor), len(floor) + len(sides['left']), len(faces)
        (mesh / 'boundary').write_text(HEAD % ('polyBoundaryMesh', 'boundary') + BOUNDARY % (a, b - a, a, n - b, b, n, n, n))
        return grid, folder, P, ends, field, np.unique(np.array(floor))

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()

    def tearDown(self):
        self.tmp.cleanup()

    def test_between_the_cells(self):
        grid, folder, P, ends, field, floor = self.blocks()
        self.assertEqual(couples.sides((folder / 'constant/polyMesh/boundary').read_text()), [('left', 'right')])
        self.assertGreater(couples.mend(grid, {}, folder), 0)
        V = vtk_to_numpy(grid.GetPointData().GetArray('U'))
        for e in ends.values():
            free = np.setdiff1d(e, floor)
            self.assertLess(np.abs(V[free] - field(P[free])).max(), 0.05)       # (a value of 3, a step of 0.5 from cell to cell)
            on_wall = np.intersect1d(e, floor)
            self.assertEqual(np.abs(V[on_wall]).max(), 0.0)                     # the wall keeps its own value

    def test_sides_apart(self):
        # the periodic sides of a sector lie apart: the own cells alone, half a cell away
        grid, folder, P, ends, field, floor = self.blocks(gap=5.0)
        couples.mend(grid, {}, folder)
        V = vtk_to_numpy(grid.GetPointData().GetArray('U'))
        for name, shift in (('left', -0.125), ('right', 0.125)):
            free = np.setdiff1d(ends[name], floor)
            self.assertLess(np.abs(V[free] - field(P[free] + [shift, 0, 0])).max(), 1e-6)

    def test_no_couple(self):
        grid, folder, P, ends, field, floor = self.blocks()
        f = folder / 'constant/polyMesh/boundary'
        f.write_text(f.read_text().replace('nonConformalCyclic;', 'patch;'))
        self.assertEqual(couples.mend(grid, {}, folder), 0)


if __name__ == '__main__':
    unittest.main()
