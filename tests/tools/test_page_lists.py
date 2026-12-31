#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""What the page offers fits the case: boundaries to average over, the words for a solid's surfaces, a form without one of its
sections, a case without an input surface. No OpenFOAM is needed."""
import atexit
import contextlib
import importlib.util
import io
import os
import re
import shutil
import sys
import tempfile
import types
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TMP = Path(tempfile.mkdtemp(prefix='page_lists_'))
atexit.register(shutil.rmtree, TMP, ignore_errors=True)
(TMP / 'home').mkdir()
os.environ.update(MESHER_WORK_ROOT=str(TMP), HOME=str(TMP / 'home'))
for d in ('tests/solver/physics', 'tools/post', 'tools/solver'):
    sys.path.insert(0, str(REPO / d))
import fields  # noqa: E402
import setup  # noqa: E402
from same_files import box  # noqa: E402

spec = importlib.util.spec_from_file_location('tessera_test_page_lists', REPO / 'gui/server.py')
gui = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gui)


def flat(case, kind='empty'):
    """The box of same_files.py with its fixedWalls made the front and back."""
    box(case)
    f = case / 'constant' / 'polyMesh' / 'boundary'
    f.write_text(re.sub(r'(fixedWalls\s*\{\s*type\s+)wall;', r'\1%s;' % kind, f.read_text()))
    return case


def field(form, path):
    return next(f for s in form['sections'] for f in s['fields'] if f.get('path') == path)


class PageLists(unittest.TestCase):
    def test_boundaries_to_average_over(self):
        for kind in ('empty', 'wedge'):
            case = flat(TMP / kind, kind)
            m = setup.load(case)
            m['monitors']['pressurePatches'] = ['fixedWalls', 'inlet']          # (as an older setup may hold)
            m = setup.monitor_edit(case, m, 'add', kind='surface')
            mid = next(iter(m['monitors']['items']))
            form = setup.form(case, m)
            for path in ('monitors.pressurePatches', 'monitors.items.%s.patches' % mid):
                self.assertEqual(sorted(field(form, path)['options']), ['inlet', 'orificeRegion', 'outlet'], path)
            control = setup.control_dict(setup.Ctx(case, m))
            self.assertIn('pressure_inlet', control)
            self.assertNotIn('pressure_fixedWalls', control)
            self.assertEqual(fields.flat_sides(case), {'fixedWalls'})
        box(TMP / 'thick')
        self.assertIn('fixedWalls', field(setup.form(TMP / 'thick', setup.load(TMP / 'thick')), 'monitors.pressurePatches')['options'])
        self.assertEqual(fields.flat_sides(TMP / 'thick'), set())

    def test_a_solid_has_surfaces_not_walls(self):
        case = TMP / 'solid'
        box(case)
        for flow, word in (('incompressible', 'Wall'), ('solid', 'Solid surface'), ('solidstress', 'Solid surface')):
            form = setup.form(case, setup.set_value(case, setup.load(case), 'physics.flow', flow))
            self.assertEqual(dict(form['roles'])['wall'], word)
            self.assertEqual(next(b['roleLabel'] for b in form['boundaries'] if b['patch'] == 'fixedWalls'), word)

    def test_a_section_taken_out_is_logged_once(self):
        taker = types.ModuleType('taker')
        taker.ADDITION = ('taker', 'Taker', '')
        taker.sections = lambda ctx, form: form.__delitem__(slice(1, 2))
        ctx, form = types.SimpleNamespace(active=[taker]), [{'id': 'physics'}, {'id': 'fluid'}, {'id': 'run'}]
        err = io.StringIO()
        with contextlib.redirect_stderr(err):
            setup.px.sections(ctx, form)
            setup.px.sections(ctx, [{'id': 'physics'}, {'id': 'fluid'}, {'id': 'run'}])
        self.assertEqual([s['id'] for s in form], ['physics', 'run'])
        self.assertEqual(err.getvalue().count('removes the section "fluid"'), 1)

    def test_walls_left_without_layers(self):
        sys.path.insert(0, str(REPO / 'tools/summary'))
        import layer_report
        log = TMP / 'log.cartesianMesh'
        log.write_text('--> FOAM Warning: \n    From function readLayers\n    offsetLayers: patch floor asks for 3 layers but has no'
                       ' maxFirstLayerThickness (the first cell height); no layers there\nOffset layers: patch roof: 3 layers, first cell 0.004\n')
        self.assertEqual(list(layer_report.not_made(log)), ['floor'])
        self.assertEqual(layer_report.not_made(TMP / 'no_log'), {})

    def test_input_surface(self):
        case = TMP / 'made'
        (case / 'system').mkdir(parents=True)
        self.assertFalse(gui.has_surface(case))                                 # no meshDict
        for name, there in (('none', False), ('constant/part.stl', False), ('', False)):
            (case / 'system' / 'meshDict').write_text('surfaceFile "%s";\nmaxCellSize 1;\n' % name)
            self.assertEqual(gui.has_surface(case), there, name)
        (case / 'constant').mkdir()
        (case / 'constant' / 'part.stl').write_text('solid\nendsolid\n')
        (case / 'system' / 'meshDict').write_text('surfaceFile "constant/part.stl";\nmaxCellSize 1;\n')
        self.assertTrue(gui.has_surface(case))
        self.assertTrue(gui.api_case(case)['hasSurface'])


if __name__ == '__main__':
    unittest.main(warnings='ignore')
