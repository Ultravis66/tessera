#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""A mesh that passed stays usable after the GUI writes the solver files, copies the case or adds a solid,
and a mesh that changed does not. No mesher and no OpenFOAM needed: a box of one cell."""
import json
import os
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
for d in ('gui', 'tools/solver', 'tools/summary', 'tools/schema', 'tools/mesher_mcp', 'tools/post', 'tools/preprocess'):
    sys.path.insert(0, str(ROOT / d))
import cht  # noqa: E402
import setup  # noqa: E402
import solve  # noqa: E402
from mesh_verdict import carry_checks, contents, launch_problem, mesh_status, signature  # noqa: E402

HEAD = 'FoamFile\n{\n    format ascii;\n    class %s;\n    object %s;\n}\n// * * //\n'
POINTS = ['(%d %d %d)' % p for p in ((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1))]
FACES = ['4(0 4 7 3)', '4(1 2 6 5)', '4(0 1 5 4)', '4(3 7 6 2)', '4(0 3 2 1)', '4(4 5 6 7)']


def listing(kind, name, rows):
    return HEAD % (kind, name) + '%d\n(\n%s\n)\n' % (len(rows), '\n'.join(rows))


def later(f, step=[0]):
    """Two writes in one test can fall within one tick of the file system's clock."""
    step[0] += 1
    t = f.stat().st_mtime_ns + step[0] * 10**9
    os.utime(f, ns=(t, t))


class Identity(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        self.case = self.work / 'box'
        self.mesh = self.case / 'constant/polyMesh'
        self.mesh.mkdir(parents=True)
        (self.case / 'system').mkdir()
        (self.mesh / 'points').write_text(listing('vectorField', 'points', POINTS))
        (self.mesh / 'faces').write_text(listing('faceList', 'faces', FACES))
        (self.mesh / 'owner').write_text(listing('labelList', 'owner', ['0'] * 6))
        (self.mesh / 'neighbour').write_text(listing('labelList', 'neighbour', ['-1'] * 6))
        self.boundary('patch')
        self.accept()

    def boundary(self, wall):
        rows = ['%s\n{\n    type %s;\n    nFaces %d;\n    startFace %d;\n}' % r for r in
                (('inlet', 'patch', 1, 0), ('outlet', 'patch', 1, 1), ('body', wall, 4, 2))]
        (self.mesh / 'boundary').write_text(listing('polyBoundaryMesh', 'boundary', rows))

    def accept(self, tets=0, edges=0):
        self.summary = dict(status='PASS', wallDamagedFaces=0, checkMesh=dict(regular=dict(ok=True)), acceptance=dict(
            verdict='PASS', faceTets=tets, boundaryEdges=dict(defects=edges), boundaryPoints=dict(defects=0, atBadEdges=0),
            meshFiles=signature(self.case), meshContents=contents(self.case)))
        self.write_summary()
        (self.case / 'STATUS').write_text('PASS cells=1')

    def write_summary(self):
        (self.case / 'run_summary.json').write_text(json.dumps(self.summary))

    def ready(self, case):
        self.assertIsNone(launch_problem(case))
        self.assertEqual(mesh_status(case), 'PASS cells=1')

    def test_writing_the_solver_files_twice(self):
        model = setup.load(self.case)
        model['boundaries'] = {'inlet': dict(role='velocityInlet'), 'outlet': dict(role='pressureOutlet'), 'body': dict(role='wall')}
        self.assertEqual(setup.patch_type_changes(self.case, model), {'body': ('patch', 'wall')})
        before = signature(self.case)
        for _ in range(2):
            setup.write(self.case, model)
            self.assertNotEqual(signature(self.case), before)      # the file was rewritten: the old test failed here
            self.ready(self.case)

    def test_the_empty_patch_of_load_balancing(self):
        """Adaptive refinement adds an empty patch of the type internal: the mesh is the same. A new one of another type is not."""
        b = self.mesh / 'boundary'
        text = b.read_text()
        for kind, same in (('internal', True), ('patch', False)):
            end = text.rindex(')')
            b.write_text(text[:end] + 'internal\n{\n    type %s;\n    nFaces 0;\n    startFace 6;\n}\n' % kind + text[end:])
            later(b)
            self.assertEqual(launch_problem(self.case) is None, same, kind)

    def test_copies(self):
        solve.copy_case(self.case, {'name': 'second'})
        self.ready(self.work / 'second')
        shutil.copytree(self.case, self.work / 'third')
        self.ready(self.work / 'third')
        self.assertNotEqual(signature(self.case), signature(self.work / 'third'))

    def test_a_copy_of_a_rejected_mesh_stays_rejected(self):
        (self.case / 'STATUS').write_text('FAIL(wall-damage) cells=1')
        solve.copy_case(self.case, {'name': 'second'})
        self.assertIn('FAIL(wall-damage)', launch_problem(self.work / 'second'))

    def test_another_mesh_is_noticed(self):
        for name, old, new in (('points', '(1 1 1)', '(1 1 2)'), ('faces', '4(0 4 7 3)', '4(0 4 7 2)'), ('owner', '\n0\n', '\n1\n'),
                               ('boundary', 'nFaces 4', 'nFaces 3'), ('boundary', 'body', 'boat')):
            f = self.mesh / name
            text = f.read_text()
            f.write_text(text.replace(old, new, 1))
            later(f)
            self.assertNotEqual(f.read_text(), text)
            self.assertEqual(f.stat().st_size, len(text))
            self.assertIsNotNone(launch_problem(self.case), name)
            self.assertEqual(mesh_status(self.case), 'REVIEW(stale)')
            f.write_text(text)
            later(f)
            self.ready(self.case)       # the same contents again
        (self.mesh / 'faces').unlink()
        self.assertIsNotNone(launch_problem(self.case))

    def test_records_without_contents_go_by_the_files(self):
        del self.summary['acceptance']['meshContents']
        self.write_summary()
        self.ready(self.case)
        os.utime(self.mesh / 'points', (1, 1))
        self.assertIsNotNone(launch_problem(self.case))

    def test_face_tets_are_a_note_and_open_edges_are_not(self):
        self.accept(tets=2145)
        self.ready(self.case)
        self.accept(tets=2145, edges=1)
        self.assertIsNotNone(launch_problem(self.case))

    def solid(self, change=lambda mesh: None):
        """extrudeToRegionMesh as OpenFOAM 14 leaves the fluid: the wall renamed, a note in owner, no -1 in neighbour."""
        self.boundary('wall')
        self.accept()

        def foam(out, bashrc, app, log):
            mesh = out / 'constant/polyMesh'
            shutil.copytree(mesh, out / 'constant/solid/polyMesh')
            b = mesh / 'boundary'
            b.write_text(b.read_text().replace('body', 'region0_to_solid_body').replace('type wall', 'type mappedWall'))
            o = mesh / 'owner'
            o.write_text(o.read_text().replace('format ascii;', 'format ascii;\n    note "nCells:1 (new)";'))
            (mesh / 'neighbour').write_text(listing('labelList', 'neighbour', []))
            change(mesh)
        real, cht.foam = cht.foam, foam
        try:
            cht.add_solid(self.case, self.work / 'solid', ['body'], 0.1, bashrc='/dev/null')
        except (cht.ChtError, OSError, KeyError, setup.SetupError):
            pass            # the solid's own check needs OpenFOAM; the fluid was dealt with before it
        finally:
            cht.foam = real
        return self.work / 'solid'

    def test_solid_behind_a_wall(self):
        self.ready(self.solid())

    def test_solid_that_moved_the_fluid(self):
        def moved(mesh):
            (mesh / 'points').write_text((mesh / 'points').read_text().replace('(1 1 1)', '(1 1 2)'))
        self.assertIsNotNone(launch_problem(self.solid(moved)))

    def test_checks_are_not_carried_from_a_rejected_mesh(self):
        shutil.copytree(self.case, self.work / 'other')
        self.assertTrue(carry_checks(self.case, self.work / 'other'))
        (self.case / 'STATUS').write_text('REVIEW(boundary-edges) cells=1')
        self.assertFalse(carry_checks(self.case, self.work / 'other'))


if __name__ == '__main__':
    unittest.main()
