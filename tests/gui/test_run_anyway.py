#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""A mesh that did not pass its checks is a warning before a run, never a refusal (gui/solve.py, routes review and run).

    tests/gui/test_run_anyway.py

The solver itself is replaced by a stand-in that records how it was started."""
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parents[2]
for p in ('gui', 'tools/solver', 'tools/summary'):
    sys.path.insert(0, str(ROOT / p))
import solve  # noqa: E402


class RunAnyway(unittest.TestCase):
    def setUp(self):
        t = tempfile.TemporaryDirectory()
        self.addCleanup(t.cleanup)
        self.case = Path(t.name)
        (self.case / 'constant/polyMesh').mkdir(parents=True)
        self.started = []
        for target, stand_in in (('solve.setup.load', lambda case: {}), ('solve.setup.write', lambda case, model: None),
                                 ('solve.run.running', lambda case: False), ('solve.state', lambda case: {}),
                                 ('solve.run.start', lambda case, model, bashrc, fresh=False, mesh=None: self.started.append(mesh))):
            m = mock.patch(target, stand_in)
            m.start()
            self.addCleanup(m.stop)

    def mesh(self, status, **summary):
        (self.case / 'run_summary.json').write_text(json.dumps(summary))
        (self.case / 'STATUS').write_text(status)

    def test_every_verdict_runs(self):
        for status in ('FAIL(skewness) cells=9 maxSkew=5.2', 'FAIL(3) cells=9', 'FAIL(wall-damage) cells=9', 'REVIEW(snapped-wall) cells=9',
                       'REVIEW(layers) cells=9', 'REVIEW(shape) cells=9', 'STOPPED by the user', 'PASS cells=9'):
            with self.subTest(status=status):
                self.mesh(status)
                self.started.clear()
                solve.post('run', {}, self.case, self.case)
                self.assertEqual(len(self.started), 1)
                self.assertTrue(self.started[0]['text'])       # what is wrong goes into the log of the run

    def test_an_imported_mesh_runs_without_a_word(self):
        solve.post('run', {}, self.case, self.case)
        self.assertEqual(self.started, [None])

    def test_only_a_mesher_at_work_holds_the_run(self):
        (self.case / 'run.pid').write_text(str(os.getpid()))
        with self.assertRaisesRegex(solve.SolveError, 'mesher is still working'):
            solve.post('run', {}, self.case, self.case)
        self.assertEqual(self.started, [])
        self.mesh('FAIL(1) cells=9')                           # finished: the process of an earlier run does not matter
        solve.post('run', {}, self.case, self.case)
        self.assertEqual(len(self.started), 1)


if __name__ == '__main__':
    unittest.main()
