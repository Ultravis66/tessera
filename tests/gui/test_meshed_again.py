#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""A case that is meshed again in its folder keeps its solver setup; no run goes on from what the old mesh left, and no
mesh is made under a running solver (tools/mesher_mcp/server.py run_mesh, gui/solve.py run, tools/solver/run.py).

    tests/gui/test_meshed_again.py

Mesher and solver are replaced by stand-ins."""
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parents[2]
for p in ('gui', 'tools/solver', 'tools/summary', 'tools/mesher_mcp'):
    sys.path.insert(0, str(ROOT / p))
import run  # noqa: E402
import server as mcp  # noqa: E402
import solve  # noqa: E402

SETUP = '{"version": 2, "fluid": {"nu": 1e-05}}'


class MeshedAgain(unittest.TestCase):
    def setUp(self):
        t = tempfile.TemporaryDirectory()
        self.addCleanup(t.cleanup)
        self.case = Path(t.name) / 'case'
        for d in ('constant/polyMesh', 'system', '0', '10', '20', 'processor0/20', 'processor1/20', '.solver'):
            (self.case / d).mkdir(parents=True)
        (self.case / 'system/solverSetup.json').write_text(SETUP)
        (self.case / 'system/meshDict').write_text('surfaceFile "a.stl";\nmaxCellSize 1;\n')
        build = Path(t.name) / 'build'
        (build / 'bin').mkdir(parents=True)
        (build / 'bin/cartesianMesh').touch()
        self.started = []
        m = mock.patch.object(mcp, 'BUILD', build)
        m.start()
        self.addCleanup(m.stop)
        for target, stand_in in (('solve.setup.load', lambda case: {}), ('solve.setup.write', lambda case, model: None), ('solve.state', lambda case: {}),
                                 ('solve.run.start', lambda case, model, bashrc, fresh=False, mesh=None: self.started.append(sorted(p.name for p in case.iterdir())))):
            m = mock.patch(target, stand_in)
            m.start()
            self.addCleanup(m.stop)

    def mesh(self, **more):
        """Run mesher, as the page asks for it; the mesher itself is not started."""
        with mock.patch.object(mcp.subprocess, 'Popen', return_value=mock.Mock(pid=0)) as started:
            mcp._run_mesh(self.case, dict({'case': str(self.case), 'overwrite': True}, **more))
        self.assertTrue(started.called)

    def test_the_setup_stays_and_only_a_fresh_start_runs(self):
        self.assertIsNone(run.results_of_old_mesh(self.case))
        self.mesh()
        self.assertEqual((self.case / 'system/solverSetup.json').read_text(), SETUP)
        self.assertEqual(run.results_of_old_mesh(self.case), ['10', '20'])
        with self.assertRaisesRegex(solve.SolveError, 'up to time 20.*Start fresh'):
            solve.post('run', {'fresh': False}, self.case, self.case)
        self.assertEqual(self.started, [])
        solve.post('run', {'fresh': True}, self.case, self.case)
        self.assertEqual(self.started, [['.solver', '0', 'constant', 'log.run_mesher', 'run.pid', 'system']])
        solve.post('run', {'fresh': False}, self.case, self.case)       # what is saved from now on is of the new mesh
        self.assertEqual(len(self.started), 2)

    def test_only_the_split_mesh_is_left(self):
        for d in ('10', '20', 'processor0/20', 'processor1/20'):
            (self.case / d).rmdir()
        self.mesh()
        solve.post('run', {'fresh': False}, self.case, self.case)       # nothing to lose: no question, but not the old split mesh
        self.assertNotIn('processor0', self.started[0])

    def test_a_first_mesh_leaves_no_note(self):
        for d in ('10', '20', 'processor0/20', 'processor1/20', 'processor0', 'processor1'):
            (self.case / d).rmdir()
        self.mesh()
        self.assertIsNone(run.results_of_old_mesh(self.case))

    def test_no_mesh_under_a_running_solver(self):
        (self.case / '.solver/pid').write_text(str(os.getpid()))
        with mock.patch.object(mcp.subprocess, 'Popen') as started, self.assertRaisesRegex(mcp.ToolError, 'solver is running'):
            mcp._run_mesh(self.case, {'case': str(self.case), 'overwrite': True})
        self.assertFalse(started.called)
        self.assertIsNone(run.results_of_old_mesh(self.case))


if __name__ == '__main__':
    unittest.main(verbosity=1)
