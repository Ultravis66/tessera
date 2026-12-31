#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""OpenFOAM does not compile code in a case for root: every place that shows its errors says it in the same sentence,
with the way out. No OpenFOAM is needed: the words are those of versions 13 and 14 (dynamicCode.C)."""
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tools/solver'))
import casefiles  # noqa: E402
import crash_hints  # noqa: E402
import meshsteps  # noqa: E402
import programs  # noqa: E402
import run  # noqa: E402

LOG = """Reading field U

--> FOAM FATAL IO ERROR: 
This code should not be executed by someone with administrator rights due to security reasons.
(it writes a shared library which then gets loaded using dlopen)

file: /some/case/0/U from line 17 to line 20.

    From function Foam::dynamicCode::dynamicCode(const Foam::dictionary&, const Foam::word&)
    in file db/dynamicLibrary/dynamicCode/dynamicCode.C at line 311.

FOAM exiting
"""


class CodeAsRoot(unittest.TestCase):
    def test_every_place_says_it(self):
        said = crash_hints.CODE_AS_ROOT
        self.assertIn('start the GUI as an ordinary Linux user', said)
        self.assertEqual(meshsteps.fatal(LOG), said)
        self.assertEqual(programs.crashed(LOG), said)
        with tempfile.TemporaryDirectory() as tmp:
            case = Path(tmp)
            self.assertEqual(casefiles.messages_of(LOG, case)[0]['message'], said)
            (case / run.LOG).write_text(LOG)
            self.assertEqual(crash_hints.crash_hint(case / run.LOG), said)
            # a step before the solver stopped: its log is named in brackets, the solver's log is not there
            (case / run.LOG).unlink()
            (case / 'log.decomposePar').write_text(LOG)
            run.rundir(case).mkdir(parents=True, exist_ok=True)
            (run.rundir(case) / 'STATUS').write_text('FAILED: splitting the mesh for parallel (log.decomposePar)\n')
            self.assertEqual(run.status(case)['hint'], said)

    def test_other_errors_keep_their_words(self):
        log = LOG.replace('This code should not be executed by someone with administrator rights due to security reasons.', 'keyword nu is undefined')
        self.assertIn('keyword nu is undefined', meshsteps.fatal(log))
        self.assertIn('keyword nu is undefined', programs.crashed(log))


if __name__ == '__main__':
    unittest.main()
