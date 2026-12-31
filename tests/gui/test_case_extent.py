#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Each patch's box and type with the patch sizes (gui/server.py patch_sizes): the Setup takes the
domain (all patches: the outer box) for its cell estimate and the body (the walls) for the
refinement box it proposes. A cylinder x -0.1 to 1.25, r 0.45, inside an outer box with inlet,
outlet and sides; no mesher run."""
import importlib.util
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'tools' / 'preprocess'))
import surface  # noqa: E402

spec = importlib.util.spec_from_file_location('tessera_test_gui_extent', ROOT / 'gui/server.py')
gui = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gui)


class CaseExtent(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.case = Path(temporary.name) / 'cylinder'
        m = surface.Model(np.zeros((0, 3)), np.zeros((0, 3), np.int64), np.zeros(0, np.int64), [])
        # the four sides of the outer box are one patch: one name repeated
        m.apply('add_box', min=(-1, -1.5, -1.5), max=(4, 1.5, 1.5), faces=['inlet', 'outlet'] + ['sides'] * 4, type='patch')
        m.apply('add_cylinder', p0=(-0.1, 0, 0), p1=(1.25, 0, 0), radius=0.45, name='cylinder', segments=48, type='wall')
        m.write(self.case / 'constant' / 'triSurface' / 'body.fms')
        (self.case / 'system').mkdir(parents=True)
        (self.case / 'system' / 'meshDict').write_text('surfaceFile "constant/triSurface/body.fms";\nmaxCellSize 0.2;\n')

    def test_every_patch_has_its_box_and_type(self):
        sizes = gui.patch_sizes(self.case)
        self.assertEqual(set(sizes), {'inlet', 'outlet', 'sides', 'cylinder'})
        self.assertEqual({n: v['type'] for n, v in sizes.items()},
                         {'inlet': 'patch', 'outlet': 'patch', 'sides': 'patch', 'cylinder': 'wall'})
        lo, hi = np.array(sizes['cylinder']['bounds'])
        self.assertTrue(np.allclose(lo, (-0.1, -0.45, -0.45), atol=1e-6) and np.allclose(hi, (1.25, 0.45, 0.45), atol=1e-6),
                        sizes['cylinder']['bounds'])
        self.assertTrue(np.allclose(sizes['inlet']['bounds'], [[-1, -1.5, -1.5], [-1, 1.5, 1.5]]), sizes['inlet']['bounds'])
        # the domain the cell estimate uses: all patches, the outer box (not the cylinder's 1.35 x 0.9 x 0.9)
        allb = np.array([v['bounds'] for v in sizes.values()])
        self.assertTrue(np.allclose(allb[:, 0].min(0), (-1, -1.5, -1.5)) and np.allclose(allb[:, 1].max(0), (4, 1.5, 1.5)))


if __name__ == '__main__':
    unittest.main()
