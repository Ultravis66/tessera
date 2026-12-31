#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Run meshFaceTets against tiny, exact point and edge contacts across two patches."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tools/summary'))
from mesh_verdict import decide


def tetra_pair(case, contact):
    """Share a vertex, edge or full face. Each tetrahedron has positive volume."""
    pm = case / 'constant/polyMesh'
    pm.mkdir(parents=True)
    (case / 'system').mkdir()
    (case / 'system/controlDict').write_text(
        'FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }\n'
        'application meshFaceTets; startFrom startTime; startTime 0; stopAt endTime; '
        'endTime 1; deltaT 1; writeControl timeStep; writeInterval 1;\n')
    points = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 0, -1)]
    if contact == 'point':
        points += [(-1, 0, 0), (0, -1, 0)]
        other = (0, 6, 5, 4)
    elif contact == 'edge':
        points += [(0, -1, 0)]
        other = (0, 1, 5, 4)
    else:
        other = (0, 2, 1, 4)

    def faces(a, b, c, d):
        return [(a, c, b), (a, b, d), (b, c, d), (c, a, d)]

    first, second = faces(0, 1, 2, 3), faces(*other)
    internal = int(contact == 'face')
    panels = first + second[internal:]

    def write(name, kind, rows):
        header = (f'FoamFile\n{{\n version 2.0;\n format ascii;\n'
                  f' class {kind};\n object {name};\n}}\n')
        (pm / name).write_text(header + f'{len(rows)}\n(\n' + '\n'.join(rows) + '\n)\n')

    write('points', 'vectorField', [f'({a} {b} {c})' for a, b, c in points])
    write('faces', 'faceList', [f'3({a} {b} {c})' for a, b, c in panels])
    write('owner', 'labelList', ['0'] * 4 + ['1'] * (4 - internal))
    write('neighbour', 'labelList', ['1'] * internal)
    write('boundary', 'polyBoundaryMesh', [
        f'upper {{ type wall; nFaces {4 - internal}; startFace {internal}; }}',
        f'lower {{ type patch; nFaces {4 - internal}; startFace 4; }}'])
    (case / 'run_summary.json').write_text(json.dumps(dict(status='meshWritten', wallDamagedFaces=0)))


@unittest.skipUnless(os.environ.get('MESH_FACE_TETS'), 'Set MESH_FACE_TETS to the native checker')
class BoundaryLinks(unittest.TestCase):
    def evaluate(self, contact):
        with tempfile.TemporaryDirectory() as folder:
            case = Path(folder)
            tetra_pair(case, contact)
            checker = Path(os.environ['MESH_FACE_TETS']).resolve()
            run = subprocess.run([str(checker)], cwd=case, text=True, stdout=subprocess.PIPE,
                                 stderr=subprocess.STDOUT, timeout=30)
            self.assertEqual(run.returncode, 0, run.stdout)
            (case / 'log.meshFaceTets').write_text(run.stdout)
            verdict, report = decide(case, 'PASS', 2, 0.1, True, False)
            self.assertEqual(report['faceTets'], 0)
            return verdict, report['boundaryEdges'], report['boundaryPoints']

    def test_separate_surface_loops_on_one_point(self):
        verdict, edges, points = self.evaluate('point')
        self.assertEqual(verdict, 'REVIEW(boundary-points)')
        self.assertEqual(edges['defects'], 0)
        self.assertEqual(points, dict(total=7, defects=1, atBadEdges=0, first=[0., 0., 0.]))

    def test_shared_edge_excludes_its_two_endpoints(self):
        verdict, edges, points = self.evaluate('edge')
        self.assertEqual(verdict, 'REVIEW(boundary-edges)')
        self.assertEqual(edges['shared'], 1)
        self.assertEqual(points, dict(total=6, defects=0, atBadEdges=2))

    def test_two_patches_can_close_one_volume(self):
        verdict, edges, points = self.evaluate('face')
        self.assertEqual(verdict, 'PASS')
        self.assertEqual(edges['defects'], 0)
        self.assertEqual(points, dict(total=5, defects=0, atBadEdges=0))

    def test_face_squashed_to_a_line_is_counted(self):
        for middle, flat in (((0.5, 0, 0), 1), ((0.5, -1e-9, 0), 1), ((0.5, -1e-3, 0), 0)):
            with tempfile.TemporaryDirectory() as folder:
                case = Path(folder)
                tetra_pair(case, 'face')
                # the front side of the first tetrahedron ends on a point of its edge 0-1; the piece between the
                # two is a face of its own, in one line with the edge
                pm = case / 'constant/polyMesh'
                for name, old, new in (
                        ('points', '\n5\n(', '\n6\n('), ('points', '(0 0 -1)\n', '(0 0 -1)\n(%s %s %s)\n' % middle),
                        ('faces', '\n7\n(', '\n8\n('), ('faces', '3(0 1 3)\n', '4(0 5 1 3)\n3(0 1 5)\n'),
                        ('owner', '\n7\n(\n', '\n8\n(\n0\n'),
                        ('boundary', 'nFaces 3; startFace 1;', 'nFaces 4; startFace 1;'),
                        ('boundary', 'startFace 4;', 'startFace 5;')):
                    text = (pm / name).read_text()
                    self.assertEqual(text.count(old), 1, (name, old))
                    (pm / name).write_text(text.replace(old, new))
                run = subprocess.run([str(Path(os.environ['MESH_FACE_TETS']).resolve())], cwd=case, text=True,
                                     stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30)
                self.assertEqual(run.returncode, 0, run.stdout)
                (case / 'log.meshFaceTets').write_text(run.stdout)
                verdict, report = decide(case, 'PASS', 2, 0.1, True, False)
                self.assertEqual(verdict, 'PASS')
                found = report['squashedFaces']
                self.assertEqual((found['faces'], found['boundary'], found['total']), (flat, flat, 8))
                if flat:
                    self.assertEqual((found['patches'], found['first'][0]), (dict(upper=1), 0.5))


if __name__ == '__main__':
    unittest.main()
