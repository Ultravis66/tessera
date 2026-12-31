#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Small GUI-side pieces of the Results pictures, without OpenFOAM:

    python3 tests/gui/test_results_views.py

  - the cache case's boundary without empty non-conformal patches (meshes whose periodic sides are joined by
    createNonConformalCouples: otherwise meshQualityFields stops and slices lose their colours)
  - the assistant's viewer actions 'layers' and 'picture': what is refused before anything is queued, and what is
    queued for the browser"""
import importlib.util
import os
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
TMP = Path(tempfile.mkdtemp(prefix='results_views_'))
(TMP / 'home').mkdir()
os.environ.update(MESHER_WORK_ROOT=str(TMP), HOME=str(TMP / 'home'))

spec = importlib.util.spec_from_file_location('tessera_test_gui_results', ROOT / 'gui/server.py')
gui = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gui)
mcp, geometry = gui.mcp, gui.geometry

BOUNDARY = '''FoamFile
{
    format      ascii;
    class       polyBoundaryMesh;
    object      boundary;
}

4
(
    hub
    {
        type            wall;
        nFaces          10;
        startFace       100;
    }
    periodic_1
    {
        type            patch;
        nFaces          5;
        startFace       110;
    }
    nonConformalCyclic_on_periodic_1
    {
        type            nonConformalCyclic;
        inGroups        List<word> 1(nonConformalCyclic);
        nFaces          0;
        startFace       115;
        neighbourPatch  nonConformalCyclic_on_periodic_2;
    }
    nonConformalError_on_periodic_1
    {
        type            nonConformalError;
        nFaces          0;
        startFace       115;
    }
)
'''


class ResultsViews(unittest.TestCase):
    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(TMP, ignore_errors=True)

    def test_strip_empty_non_conformal(self):
        out = gui.strip_empty_non_conformal(BOUNDARY)
        self.assertIsNotNone(out)
        self.assertNotIn('nonConformal', out)
        self.assertIn('\n2\n(', out)
        self.assertIn('periodic_1', out)
        self.assertIn('hub', out)
        # nothing to take away: None (the cache keeps its link to the case's file)
        self.assertIsNone(gui.strip_empty_non_conformal(out))
        # a non-conformal patch that holds faces stays
        kept = BOUNDARY.replace('nFaces          0;\n        startFace       115;\n        neighbourPatch',
                                'nFaces          3;\n        startFace       115;\n        neighbourPatch')
        out2 = gui.strip_empty_non_conformal(kept)
        self.assertIn('nonConformalCyclic_on_periodic_1', out2)
        self.assertNotIn('nonConformalError_on_periodic_1', out2)
        self.assertIn('\n3\n(', out2)

    def test_plain_boundary_in_cache(self):
        case, cache = TMP / 'case', TMP / 'cache'
        (case / 'constant' / 'polyMesh').mkdir(parents=True)
        (cache / 'constant' / 'polyMesh').mkdir(parents=True)
        (case / 'constant' / 'polyMesh' / 'boundary').write_text(BOUNDARY)
        link = cache / 'constant' / 'polyMesh' / 'boundary'
        link.symlink_to(case / 'constant' / 'polyMesh' / 'boundary')
        gui.plain_boundary(case, cache)
        self.assertFalse(link.is_symlink())
        self.assertNotIn('nonConformal', link.read_text())
        self.assertIn('nonConformal', (case / 'constant' / 'polyMesh' / 'boundary').read_text())   # the case's own file untouched

    def test_viewer_layers_and_picture(self):
        viewer = mcp.TOOLS['viewer'][0]
        geometry.pop_viewer_actions(mcp.WORK_ROOT)
        for bad in ({'action': 'layers'}, {'action': 'layers', 'layers': []}, {'action': 'layers', 'layers': [{'kind': 'cloud'}]},
                    {'action': 'picture', 'look': 'sideways'}, {'action': 'picture', 'repeat': 'many'},
                    {'action': 'picture', 'hide': 'shroud'}):
            with self.assertRaises(mcp.ToolError, msg=str(bad)):
                viewer(bad)
        self.assertEqual(geometry.pop_viewer_actions(mcp.WORK_ROOT), [])
        viewer({'action': 'layers', 'layers': [{'kind': 'slice', 'field': 'turbo:loss', 'at': [0, 0, 0.05]},
                                               {'kind': 'streamlines', 'seed': 'tipgap'}], 'replace': True, 'cmap': 'magma'})
        viewer({'action': 'picture', 'view': 'wheel', 'repeat': 'wheel', 'width': 1800, 'height': 1350, 'fill': True,
                'save': 'wheel3d', 'nonsense': 1, 'tab': 'mesher', 'hide': ['shroud', 'inlet']})
        acts = geometry.pop_viewer_actions(mcp.WORK_ROOT)
        self.assertEqual([a['action'] for a in acts], ['layers', 'picture'])
        self.assertEqual(acts[0]['cmap'], 'magma')
        self.assertTrue(acts[0]['replace'])
        self.assertEqual(acts[1]['save'], 'wheel3d')
        self.assertNotIn('nonsense', acts[1])
        self.assertEqual(acts[1]['hide'], ['shroud', 'inlet'])

    def test_viewer_layer_colours_flat_and_time(self):
        """a layer's own colour map goes through to the browser; flat colours and the time on the picture too"""
        viewer = mcp.TOOLS['viewer'][0]
        geometry.pop_viewer_actions(mcp.WORK_ROOT)
        viewer({'action': 'layers', 'layers': [{'kind': 'patches', 'field': 'p', 'patches': ['blade_1'], 'cmap': 'coolwarm'},
                                               {'kind': 'streamlines', 'seed': 'tipgap', 'cmap': 'plasma_r'}]})
        viewer({'action': 'picture', 'flat': True, 'time': False, 'save': 'tip_paths3d'})
        layers, picture = geometry.pop_viewer_actions(mcp.WORK_ROOT)
        self.assertEqual([q['cmap'] for q in layers['layers']], ['coolwarm', 'plasma_r'])
        self.assertIs(picture['flat'], True)
        self.assertIs(picture['time'], False)

    def test_viewer_slice(self):
        """the Mesh tab's slice by tool: checked before anything is queued, mode names mapped to the panel's two"""
        viewer = mcp.TOOLS['viewer'][0]
        geometry.pop_viewer_actions(mcp.WORK_ROOT)
        for bad in ({'action': 'slice', 'position': 0.1},                                   # no axis or normal
                    {'action': 'slice', 'axis': 'w', 'position': 0.1},
                    {'action': 'slice', 'normal': [0, 0, 0], 'position': 0.1},
                    {'action': 'slice', 'normal': [0, 1], 'position': 0.1},
                    {'action': 'slice', 'axis': 'x'},                                       # no position or point
                    {'action': 'slice', 'axis': 'x', 'at': [0, 0]},
                    {'action': 'slice', 'axis': 'x', 'position': 0.1, 'mode': 'slab'},
                    {'action': 'slice', 'axis': 'x', 'position': 0.1, 'colour': 'pink'}):
            with self.assertRaises(mcp.ToolError, msg=str(bad)):
                viewer(bad)
        self.assertEqual(geometry.pop_viewer_actions(mcp.WORK_ROOT), [])
        viewer({'action': 'slice', 'axis': 'x', 'position': 0.235, 'mode': 'section', 'clip': 0})
        viewer({'action': 'slice', 'normal': [-0.08, -0.797, 0.598], 'at': [0.246, 0.024, 0.02], 'colour': 'plain', 'clip': True})
        viewer({'action': 'slice', 'hide': True})
        a, b, c = geometry.pop_viewer_actions(mcp.WORK_ROOT)
        self.assertEqual(a, {'action': 'slice', 'axis': 'x', 'position': 0.235, 'mode': 'section', 'clip': False})
        self.assertEqual(b['mode'], 'crinkle')                       # whole cells unless asked for a section
        self.assertEqual(b['normal'], [-0.08, -0.797, 0.598])
        self.assertEqual(b['at'], [0.246, 0.024, 0.02])
        self.assertEqual(b['colour'], 'plain')
        self.assertIs(b['clip'], True)
        self.assertEqual(c, {'action': 'slice', 'hide': True})


if __name__ == '__main__':
    unittest.main(verbosity=2)
