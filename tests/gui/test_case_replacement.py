#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Case creation and replacement without running the mesher or solver."""
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / 'tools' / 'mesher_mcp'))
import server as mcp  # noqa: E402


SURFACE = """solid wall
  facet normal 0 0 1
    outer loop
      vertex 0 0 0
      vertex 1 0 0
      vertex 0 1 0
    endloop
  endfacet
endsolid wall
"""


class CaseReplacement(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name).resolve() / 'work'
        work_roots = patch.multiple(mcp, WORK_ROOT=self.root, WORK_ROOTS=[self.root], ROOTS_FROM_CONFIG=False)
        work_roots.start()
        self.addCleanup(work_roots.stop)
        environment = patch.dict(os.environ, MESHER_AI='0')
        environment.start()
        self.addCleanup(environment.stop)

        self.case = self.root / 'example'
        self.previous = self.root / 'example_previous'
        for path, value in ((self.case, 'current'), (self.previous, 'earlier')):
            mesh_dict = path / 'system' / 'meshDict'
            mesh_dict.parent.mkdir(parents=True)
            mesh_dict.write_text('surfaceFile "old.stl";\nmaxCellSize 0.42;\n')
            (path / 'result').write_text(value)
        self.surface = self.case / 'input geometry.stl'
        self.surface.write_text(SURFACE)
        self.request = {'name': self.case.name, 'path': str(self.surface),
                        'replace': True, 'template': self.case.name}

    def test_replacement_can_read_its_predecessor(self):
        mcp.new_case(self.request)
        self.assertEqual((self.case / 'constant' / 'triSurface' / self.surface.name.replace(' ', '_')).read_text(), SURFACE)
        mesh_dict = (self.case / 'system' / 'meshDict').read_text()
        self.assertIn('surfaceFile     "constant/triSurface/input_geometry.stl";', mesh_dict)
        self.assertIn('maxCellSize 0.42;', mesh_dict)
        self.assertEqual((self.previous / 'result').read_text(), 'current')
        self.assertFalse((self.case / 'result').exists())

    def test_active_solver_prevents_replacement(self):
        pid = self.case / '.solver' / 'pid'
        pid.parent.mkdir()
        pid.write_text(str(os.getpid()))
        with self.assertRaisesRegex(mcp.ToolError, 'being solved'):
            mcp.new_case(self.request)
        self.assert_original_cases()

    def test_install_failure_restores_current_and_backup(self):
        original_inodes = (self.case.stat().st_ino, self.previous.stat().st_ino)
        real_rename = Path.rename

        def fail_install(source, destination):
            if source.parent.name.startswith('.new-case-') and destination == self.case:
                raise OSError('simulated install failure')
            return real_rename(source, destination)

        with patch.object(Path, 'rename', fail_install):
            with self.assertRaisesRegex(mcp.ToolError, 'simulated install failure'):
                mcp.new_case(self.request)
        self.assert_original_cases()
        self.assertEqual((self.case.stat().st_ino, self.previous.stat().st_ino), original_inodes)

    def test_template_in_new_project_root(self):
        project = self.root.parent / 'project'
        template = project / 'template' / 'system' / 'meshDict'
        template.parent.mkdir(parents=True)
        template.write_text('surfaceFile "original.stl";\nmaxCellSize 0.5;\n')
        created = mcp.new_case(dict(self.request, name='other', folder=str(project), template='project/template'))
        self.assertEqual(Path(created['case']), project / 'other')
        self.assertIn('maxCellSize 0.5;', (project / 'other' / 'system' / 'meshDict').read_text())
        self.assertIn(project, mcp.WORK_ROOTS)

    def assert_original_cases(self):
        self.assertEqual((self.case / 'result').read_text(), 'current')
        self.assertEqual((self.previous / 'result').read_text(), 'earlier')
        self.assertEqual(self.surface.read_text(), SURFACE)
        self.assertFalse(list(self.root.glob('.new-case-*')))
        self.assertFalse(list(self.root.glob('.previous-case-*')))


if __name__ == '__main__':
    unittest.main()
