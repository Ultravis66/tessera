#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""run.py must not report a pass for cases that it did not run. Nothing is built or meshed here."""
import contextlib, io, json, sys, tempfile, unittest
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run


class Count(unittest.TestCase):
    def call(self, *names, differ=()):
        """(exit code, output, cases that were run) of run.py with these arguments"""
        golden = json.loads(run.GOLDEN.read_text())
        ran, out = [], io.StringIO()

        def run_case(name):
            ran.append(name)
            result = dict(golden.get(name) or {'exit': 0, 'hash': 'new'}, seconds=0.0)
            return name, dict(result, hash='other') if name in differ else result

        with tempfile.TemporaryDirectory() as work, mock.patch.multiple(
                run, WORK=Path(work), TUTORIALS=Path(work) / 'none', build=lambda: None, run_case=run_case), \
                mock.patch.object(sys, 'argv', ['run.py', *names]), contextlib.redirect_stdout(out):
            try:
                run.main()
                code = 0
            except SystemExit as e:
                code = e.code
                out.write(str(code))
        return code, out.getvalue(), ran

    def test_only_missing_cases(self):
        code, text, ran = self.call('no_such_case', 'nor_this_one')
        self.assertNotIn(code, (0, None))
        self.assertEqual(ran, [])
        self.assertIn('2 of 2 not found', text)
        self.assertNotIn('identical', text)

    def test_one_missing_case(self):
        there = sorted(json.loads(run.GOLDEN.read_text()))[0]
        code, text, ran = self.call(there, 'no_such_case')
        self.assertNotIn(code, (0, None))
        self.assertEqual(ran, [])
        self.assertIn('no_such_case', text)

    def test_all_cases(self):
        n = len(json.loads(run.GOLDEN.read_text()))
        code, text, ran = self.call()
        self.assertEqual((code, len(ran)), (0, n))
        self.assertIn('%d of %d cases run, all identical' % (n, n), text)

    def test_a_difference(self):
        names = sorted(json.loads(run.GOLDEN.read_text()))[:3]
        code, text, ran = self.call(*names, differ=names[1:2])
        self.assertEqual((code, sorted(ran)), (1, names))
        self.assertIn('1 of 3 case(s) differ', text)

    def test_every_reference_case_is_there(self):
        for name in ('golden.json', 'golden-of14.json'):
            for case in json.loads((run.HERE / name).read_text()):
                self.assertTrue((run.HERE / 'cases' / case / 'system/meshDict').exists(), '%s: %s' % (name, case))


if __name__ == '__main__':
    unittest.main()
