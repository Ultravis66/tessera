#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tools' / 'summary'))
from mesh_repair import compare_refinement, repair_sphere  # noqa: E402
from mesh_verdict import signature  # noqa: E402


class Comparison(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.source = Path(tmp.name) / 'source'
        self.result = Path(tmp.name) / 'result'
        for folder, xs in ((self.source, [0, 1, 4]), (self.result, [1, 1.1, 2, 3])):
            mesh = folder / 'constant/polyMesh'
            mesh.mkdir(parents=True)
            for key in ('points', 'faces', 'owner', 'neighbour', 'boundary'):
                (mesh / key).write_text(key)
            (folder / 'faceTetFailures.csv').write_text('face,x,y,z\n' + ''.join(
                '%s,%s,0,0\n' % (i, x) for i, x in enumerate(xs)))
            status = 'REVIEW(face-tets)'
            (folder / 'STATUS').write_text(status + ' cells=18\n')
            gate = dict(verdict=status, faceTets=len(xs), meshFiles=signature(folder))
            (folder / 'run_summary.json').write_text(json.dumps(dict(status=status, acceptance=gate)))
        base = 'objectRefinements/repairFace15/'
        self.edits = {base + 'type': 'sphere', base + 'centre': [0, 0, 0],
                      base + 'radius': 1, base + 'cellSize': 0.25}
        self.sphere = repair_sphere(dict(edits=self.edits))

    def test_local_improvement_global_regression(self):
        pair = compare_refinement(self.source, self.result, self.sphere)
        self.assertEqual(pair['source'], dict(inside=2, nearby=2, total=3))
        self.assertEqual(pair['result'], dict(inside=1, nearby=3, total=4))

    def test_missing_stale_or_truncated(self):
        (self.source / 'faceTetFailures.csv').write_text('face,x,y,z\n')
        self.assertIsNone(compare_refinement(self.source, self.result, self.sphere))
        (self.result / 'constant/polyMesh/faces').write_text('moved faces')
        self.assertIsNone(compare_refinement(self.result, self.result, self.sphere))
        self.assertIsNone(compare_refinement(self.source / 'missing', self.result, self.sphere))

    def test_unrelated_or_invalid_changes(self):
        self.assertIsNone(repair_sphere(dict(edits=dict(self.edits, unrelated=True))))
        self.edits['objectRefinements/repairFace15/radius'] = 'nan'
        self.assertIsNone(repair_sphere(dict(edits=self.edits)))
        self.assertIsNone(repair_sphere(None))


if __name__ == '__main__':
    unittest.main()
