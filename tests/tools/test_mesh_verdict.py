#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""A basic Mesh OK never overrides damage or an incomplete final check."""
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tools/summary'))
from mesh_verdict import (decide, launch_problem, launch_warning, mesh_status, shape_warning,  # noqa: E402
                          skew_only_failure, squashed_warning)


class Acceptance(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.case = Path(tmp.name)
        mesh = self.case / 'constant/polyMesh'
        mesh.mkdir(parents=True)
        for f in ('owner', 'neighbour', 'points', 'faces', 'boundary'):
            (mesh / f).touch()
        self.summary = dict(status='meshWritten', wallDamagedFaces=0, maxAcceptableSkewness=3.8,
                            passes=[dict(kept=True, quality=dict(complete=True))])
        self.header = 'face,owner,neighbour,patch,x,y,z,area,centreFailure,baseFailure\n'
        self.edges = 'pointA,pointB,x,y,z,faces,balance,firstFace,lastFace,firstPatch,lastPatch\n'
        (self.case / 'boundaryEdgeFailures.csv').write_text(self.edges)
        self.points = 'point,x,y,z,rings\n'
        (self.case / 'boundaryPointFailures.csv').write_text(self.points)
        self.report(0, 0, '')

    def report(self, n, cells, rows):
        (self.case / 'log.meshFaceTets').write_text(
            'Final boundary points: 0 pinched of 8, 0 at defective edges\n'
            'Final boundary edges: 0 defects of 8\n'
            'Final face tets: %s faces, %s affected cells of 4\n' % (n, cells))
        (self.case / 'faceTetFailures.csv').write_text(self.header + rows)

    def check(self, skew=3.4, native=True, extended=False, status='PASS'):
        (self.case / 'run_summary.json').write_text(json.dumps(self.summary))
        return decide(self.case, status, 4, skew, native, extended)

    def test_only_complete_skew_failure_is_inspectable(self):
        log = """    cells:            4
    Boundary definition OK.
    Cell to face addressing OK.
    Point usage OK.
    Upper triangular ordering OK.
    Face vertices OK.
    Minimum face area = 0.1. Maximum face area = 1.  Face area magnitudes OK.
    Min volume = 0.1. Max volume = 1.  Total volume = 3.  Cell volumes OK.
    Non-orthogonality check OK.
    Face pyramids OK.
 ***Max skewness = 4.7928199, 1 highly skew faces detected which may impair the quality of the results

Failed 1 mesh checks.

End
"""
        self.assertTrue(skew_only_failure(log))
        for bad in (log + log, log.replace('End', ''), log.replace('End', 'FOAM FATAL ERROR'),
                    log.replace('1 mesh checks', '2 mesh checks'), log.replace('Face vertices OK.', ''),
                    log.replace('Cell volumes OK.', ''), log.replace('Face pyramids OK.', ''),
                    log.replace('1 highly', '0 highly'), log.replace('4.7928199', 'nan')):
            self.assertFalse(skew_only_failure(bad))

    def test_skew_failure_keeps_native_counts_without_releasing_mesh(self):
        self.report(1, 2, '3,0,1,internal,0,0,0,1,0,1\n')
        verdict, stats = self.check(skew=4.79, status='FAIL(1)')
        self.assertEqual(verdict, 'FAIL(1)')
        self.assertEqual((stats['faceTets'], stats['affectedCells']), (1, 2))
        self.assertNotIn('meshFiles', stats)
        self.assertEqual(self.check(native=False, status='FAIL(1)'), ('FAIL(1)', {}))
        self.assertEqual(self.check(status='FAIL(2)'), ('FAIL(2)', {}))
        (self.case / 'log.meshFaceTets').unlink()
        self.assertEqual(self.check(status='FAIL(1)'), ('FAIL(1)', {}))

    def test_final_mesh_wins(self):
        self.summary['passes'][0]['quality']['faceTets'] = 500
        self.assertEqual(self.check()[0], 'PASS')
        self.summary['passes'][0]['quality']['faceTets'] = 0
        self.report(2, 3, '1,0,1,internal,0,0,0,1,0,1\n2,2,-1,blade,0,0,0,3,1,1\n')
        verdict, stats = self.check()
        self.assertEqual(verdict, 'PASS')
        self.assertEqual((stats['baseFailures'], stats['centreFailures'], stats['affectedCells']), (2, 1, 3))
        self.assertEqual(stats['patches']['blade']['area'], 3)

    def test_small_offset_never_relaxes_native_checks(self):
        self.summary.update(wallOffsetWarnings=1)
        self.assertEqual(self.check()[0], 'REVIEW(wall-distance)')
        log = self.case / 'log.cartesianMesh'
        line = 'Wall allowance: patch=panel at=(0 0.03 1) metres=0.00025 cells=0.75\n'
        for bad in (line.replace('0.75', '0.76'), line.replace('0.03', 'nan'), line+line):
            log.write_text(bad)
            self.assertEqual(self.check()[0], 'REVIEW(wall-distance)')
        log.write_text(line)
        self.assertEqual(self.check()[0], 'PASS')
        self.report(1, 1, '2,2,-1,panel,0,0,0,3,1,1\n')
        self.assertEqual(self.check()[0], 'PASS')
        self.summary.update(wallPredictedInvalid=1)
        self.assertEqual(self.check()[0], 'FAIL(invalid-cells)')
        self.summary.update(wallHoles=3)
        self.assertEqual(self.check()[0], 'FAIL(wall-holes)')
        self.summary.update(wallMissingPatch='tip')
        self.assertEqual(self.check()[0], 'FAIL(wall-missing)')

    def test_boundary_pairs(self):
        path = self.case / 'boundaryEdgeFailures.csv'
        log = self.case / 'log.meshFaceTets'
        log.write_text(log.read_text().replace('0 defects', '3 defects').replace('0 at defective', '5 at defective'))
        with self.assertRaises(ValueError):
            self.check()
        path.write_text(self.edges + '1,2,1,2,3,4,0,6,13,tip,blade\n'
                        '1,3,4,5,6,1,1,6,6,tip,tip\n'
                        '7,9,0,7,7,2,-2,8,9,blade,blade\n')
        verdict, stats = self.check()
        self.assertEqual(verdict, 'REVIEW(boundary-edges)')
        self.assertEqual(stats['boundaryEdges'], dict(total=8, defects=3, shared=1,
                         open=1, misoriented=1, first=[1., 2., 3.]))
        self.report(1, 1, '1,0,-1,blade,0,0,0,1,0,1\n')
        log.write_text(log.read_text().replace('0 defects', '3 defects').replace('0 at defective', '5 at defective'))
        verdict, stats = self.check()
        self.assertEqual(verdict, 'REVIEW(boundary-edges)')
        self.assertEqual(stats['boundaryEdges']['defects'], 3)
        path.write_text(path.read_text().replace('2,-2,8,9', '2,0,8,9'))
        with self.assertRaises(ValueError):
            self.check()

    def test_squashed_faces_warn_and_do_not_decide(self):
        verdict, stats = self.check()               # a report from before they were looked for
        self.assertEqual(verdict, 'PASS')
        self.assertNotIn('squashedFaces', stats)
        self.assertIsNone(squashed_warning(stats.get('squashedFaces')))
        log, report = self.case / 'log.meshFaceTets', self.case / 'squashedFaces.csv'
        header = 'face,owner,neighbour,patch,x,y,z,area,length\n'
        before = log.read_text()
        log.write_text(before + 'Final face shapes: 0 squashed to a line of 9, 0 on the boundary\n')
        report.write_text(header)
        verdict, stats = self.check()
        self.assertEqual((verdict, stats['squashedFaces']), ('PASS', dict(total=9, faces=0, boundary=0, patches={})))
        self.assertIsNone(squashed_warning(stats['squashedFaces']))
        log.write_text(before + 'Final face shapes: 3 squashed to a line of 9, 2 on the boundary\n')
        with self.assertRaises(ValueError):
            self.check()                            # the faces are not in the report
        report.write_text(header + '1,0,1,internal,0,0,0,0,1\n6,0,-1,blades,0.01,0.02,0.03,5e-23,3e-05\n'
                                   '7,1,-1,hub,1,2,3,0,0\n')
        verdict, stats = self.check()
        self.assertEqual(verdict, 'PASS')
        self.assertEqual(stats['squashedFaces'], dict(total=9, faces=3, boundary=2, patches=dict(internal=1, blades=1, hub=1),
                                                      first=[0.01, 0.02, 0.03], firstPatch='blades'))
        text = squashed_warning(stats['squashedFaces'])['text']
        self.assertIn('3 faces of the mesh are squashed to a line', text)
        self.assertIn('on blades (1), hub (1), the first at (0.01 0.02 0.03) m', text)
        for row in ('0,0,1,internal,0,0,0,0,1', '9,0,-1,hub,0,0,0,0,1', '8,0,-1,hub,nan,0,0,0,1', '8,0,1,internal,0,0,0,0,1'):
            report.write_text(header + '1,0,1,internal,0,0,0,0,1\n6,0,-1,blades,0.01,0.02,0.03,5e-23,3e-05\n' + row + '\n')
            with self.assertRaises(ValueError):
                self.check()

    def test_pinched_point(self):
        log = self.case / 'log.meshFaceTets'
        pts = self.case / 'boundaryPointFailures.csv'
        log.write_text(log.read_text().replace('0 pinched', '1 pinched'))
        with self.assertRaises(ValueError):
            self.check()
        pts.write_text(self.points + '25,1,2,-3,2\n')
        verdict, stats = self.check()
        self.assertEqual(verdict, 'REVIEW(boundary-points)')
        self.assertEqual(stats['boundaryPoints'], dict(total=8, atBadEdges=0, defects=1, first=[1., 2., -3.]))
        for row in ('-1,1,2,3,2', '25,1,2,3,1', '25,1,nan,3,2', '25,1,2,3,2\n25,4,5,6,2'):
            pts.write_text(self.points + row + '\n')
            with self.assertRaises(ValueError):
                self.check()
        pts.write_text(self.points)
        log.write_text(log.read_text().replace('1 pinched of 8, 0 at', '0 pinched of 8, 1 at'))
        with self.assertRaises(ValueError):
            self.check()
        log.write_text('\n'.join(log.read_text().splitlines()[1:]) + '\n')
        with self.assertRaises(ValueError):
            self.check()

    def test_snapped_patch_loss(self):
        self.summary.update(snappedMeasuredFaces=5, snappedPatchCount=2,
                            snappedPatchReviews=1, snappedWallUnmeasured=0,
                            snappedWallDamagedFaces=0)
        self.assertEqual(self.check()[0], 'REVIEW(snapped-patches)')
        self.summary.update(snappedPatchReviews=0, snappedWallDamagedFaces=1)
        self.assertEqual(self.check()[0], 'REVIEW(snapped-wall)')
        self.summary.update(snappedWallDamagedFaces=0, snappedWallUnmeasured=1)
        self.assertEqual(self.check()[0], 'REVIEW(snapped-wall)')
        self.summary.update(snappedWallUnmeasured=0, snappedMissingPlaces=3)
        self.assertEqual(self.check()[0], 'REVIEW(snapped-wall)')
        self.summary.update(snappedMissingPlaces=0)
        verdict, stats = self.check()
        self.assertEqual(verdict, 'PASS')
        self.summary.update(status='PASS', acceptance=dict(stats, verdict='PASS'),
                            checkMesh=dict(regular=dict(ok=True)))
        (self.case/'STATUS').write_text('PASS')
        dest = self.case/'run_summary.json'
        dest.write_text(json.dumps(self.summary))
        self.assertIsNone(launch_problem(self.case))
        self.summary['snappedPatchReviews'] = 1
        dest.write_text(json.dumps(self.summary))
        self.assertIsNotNone(launch_problem(self.case))
        self.summary.update(status='meshWritten', snappedMeasuredFaces=0)
        self.assertEqual(self.check()[0], 'REVIEW(incomplete)')

    def finished(self, verdict, **change):
        """A finished run of the mesher with this verdict."""
        stats = self.check()[1]
        self.summary.update(status=verdict, acceptance=dict(stats, verdict=verdict), checkMesh=dict(regular=dict(ok=True)))
        self.summary.update(change)
        (self.case / 'run_summary.json').write_text(json.dumps(self.summary))
        (self.case / 'STATUS').write_text(verdict + ' cells=4 maxSkew=3.91')

    def test_a_bad_mesh_is_a_warning(self):
        """Every verdict but PASS gives the user one plain sentence; none is a refusal."""
        self.assertIsNone(launch_warning(self.case))                            # imported
        self.finished('PASS')
        self.assertIsNone(launch_warning(self.case))
        wall = dict(snappedMeasuredFaces=752493, snappedPatchCount=2, snappedPatchReviews=0, snappedWallUnmeasured=0,
                    snappedWallDamagedFaces=56, snappedMissingPlaces=0, snappedWallWorstCells=1.28,
                    snappedWallWorstDistance=7.98e-05, snappedWallWorstPatch='blades')
        for verdict, change, words in (
                ('REVIEW(snapped-wall)', wall, ('56 of 752,493 wall faces', '0.08 mm', 'blades')),
                ('REVIEW(snapped-wall)', dict(wall, snappedMissingPlaces=2, snappedWallDamagedFaces=0), ('missing',)),
                ('REVIEW(sealed-gaps)', dict(sealedPassages=1), ('closed 1 gap that',)),
                ('REVIEW(shape)', dict(wallShape=dict(measured=True, limit=1, places=1, list=[dict(
                    kind='extra', cells=0.84, metres=0.0021, at=[1, 2, 3], patches=['blk0'], missing=0, faces=1)])),
                 ('0.8 cells (0.0021 m)', 'blk0', '(1 2 3)', 'finer cells')),
                ('REVIEW(layers)', {}, ('layers',)),
                ('REVIEW(incomplete)', {}, ('incomplete',)),
                ('FAIL(skewness)', dict(maxAcceptableSkewness=3.8), ('3.91', '3.8')),
                ('FAIL(wall-damage)', dict(wallDamagedFaces=1), ('1 face of the wall is off',)),
                ('FAIL(wall-damage)', dict(wallDamagedFaces=1200), ('1,200 faces of the wall are off',)),
                ('FAIL(wall-missing)', dict(wallMissingPatch='hub'), ('hub',)),
                ('FAIL(wall-holes)', {}, ('holes',)),
                ('FAIL(invalid-cells)', dict(wallPredictedInvalid=3), ('3 cells',)),
                ('FAIL(2)', {}, ('failed 2 of its tests',)),
                ('FAIL(?)', {}, ('check failed.',)),
                ('REVIEW(something-new)', {}, ('checks of this mesh',)),
                ('STOPPED by the user', {}, ('did not finish',)),
                ('CRASH signal 11', {}, ('did not finish',))):
            with self.subTest(verdict=verdict, change=change):
                self.finished(verdict, **change)
                self.assertIsNotNone(launch_problem(self.case))                 # it still does not count as a good mesh
                said = launch_warning(self.case)
                self.assertEqual(said['verdict'], verdict.split()[0])
                for w in words:
                    self.assertIn(w, said['text'])
                self.assertNotIn('None', said['text'])
        # numbers that are missing or not numbers do not break it
        self.finished('REVIEW(snapped-wall)', **dict(wall, snappedWallWorstDistance='x'))
        self.assertTrue(launch_warning(self.case)['text'])
        # checks still going, no record, a mesh changed after its checks: said as such, also behind a PASS
        self.summary.update(snappedWallWorstDistance=0)
        self.finished('PASS')
        (self.case / '.checking').write_text('')
        self.assertEqual(launch_warning(self.case)['verdict'], 'not checked')
        (self.case / '.checking').unlink()
        (self.case / 'constant/polyMesh/points').write_text('changed')
        self.assertEqual(launch_warning(self.case)['verdict'], 'not checked')
        (self.case / 'STATUS').unlink()
        self.assertEqual(launch_warning(self.case)['verdict'], 'not checked')

    def test_sealed_gaps(self):
        self.summary.update(sealedGaps=4, sealedPassages=0, sealAskedFor=0)
        self.assertEqual(self.check()[0], 'PASS')
        self.summary.update(sealedPassages=1)
        verdict, stats = self.check()
        self.assertEqual(verdict, 'REVIEW(sealed-gaps)')
        self.assertIn('meshFiles', stats)
        self.summary.pop('sealAskedFor')
        self.assertEqual(self.check()[0], 'REVIEW(sealed-gaps)')
        # any other finding comes first
        self.assertEqual(self.check(status='PASS-NO-LAYERS')[0], 'REVIEW(layers)')
        self.assertEqual(self.check(3.8)[0], 'FAIL(skewness)')
        self.assertEqual(self.check(status='FAIL(1)')[0], 'FAIL(1)')
        self.summary.update(snappedMeasuredFaces=5, snappedPatchCount=2, snappedPatchReviews=0,
                            snappedWallUnmeasured=0, snappedWallDamagedFaces=0, snappedMissingPlaces=1)
        self.assertEqual(self.check()[0], 'REVIEW(snapped-wall)')
        self.summary.update(snappedMissingPlaces=0)
        self.assertEqual(self.check()[0], 'REVIEW(sealed-gaps)')
        # the user wrote narrowGaps/seal: meant to be closed
        self.summary.update(sealAskedFor=1)
        self.assertEqual(self.check()[0], 'PASS')

    def test_sealed_gaps_are_said_before_a_run(self):
        self.summary.update(sealedGaps=1, sealedPassages=1, sealAskedFor=0)
        verdict, stats = self.check()
        dest = self.case / 'run_summary.json'
        self.summary.update(status=verdict, acceptance=dict(stats, verdict=verdict),
                            checkMesh=dict(regular=dict(ok=True)))
        dest.write_text(json.dumps(self.summary))
        (self.case / 'STATUS').write_text(verdict + ' cells=4')
        self.assertEqual(mesh_status(self.case), 'REVIEW(sealed-gaps) cells=4')
        self.assertIn('REVIEW(sealed-gaps)', launch_problem(self.case))
        # a PASS on such a summary is not believed
        self.summary.update(status='PASS', acceptance=dict(stats, verdict='PASS'))
        dest.write_text(json.dumps(self.summary))
        (self.case / 'STATUS').write_text('PASS cells=4')
        self.assertIsNotNone(launch_problem(self.case))
        self.summary.update(sealAskedFor=1)
        dest.write_text(json.dumps(self.summary))
        self.assertIsNone(launch_problem(self.case))

    def test_shape(self):
        place = dict(kind='missing', cells=2.6, metres=0.0644, at=[-6.04, -2.35, 6.18], patches=['blk1', 'floor'], missing=155, faces=24)
        good = dict(measured=True, limit=1, limitExtra=0.8, places=0, list=[])
        found = dict(good, places=1, list=[place])
        # nothing found, not measured, or a summary from before it was looked for
        for shape in (good, dict(measured=False, why='the surface is not closed'), None):
            self.summary['wallShape'] = shape
            self.assertEqual(self.check()[0], 'PASS')
            self.assertIsNone(shape_warning(self.summary))
        self.summary['wallShape'] = found
        verdict, stats = self.check()
        self.assertEqual(verdict, 'REVIEW(shape)')
        self.assertIn('meshFiles', stats)
        said = shape_warning(self.summary)['text']
        for w in ('1 place.', '2.6 cells (0.0644 m)', 'blk1 and floor', '(-6.04 -2.35 6.18)', '4 to 5 cells'):
            self.assertIn(w, said)
        self.summary['wallShape'] = dict(found, places=1234, list=[dict(place, kind='extra')] * 12)
        said = shape_warning(self.summary)['text']
        for w in ('1,234 places', 'a face of the mesh stands'):
            self.assertIn(w, said)
        # any other finding comes first
        self.assertEqual(self.check(status='PASS-NO-LAYERS')[0], 'REVIEW(layers)')
        self.assertEqual(self.check(3.8)[0], 'FAIL(skewness)')
        self.summary.update(sealedGaps=1, sealedPassages=1, sealAskedFor=0)
        self.assertEqual(self.check()[0], 'REVIEW(sealed-gaps)')

    def test_shape_is_said_before_a_run(self):
        place = dict(kind='missing', cells=2.6, metres=0.0644, at=[-6.04, -2.35, 6.18], patches=['blk1'], missing=155, faces=24)
        self.summary['wallShape'] = dict(measured=True, limit=1, limitExtra=0.8, places=1, list=[place])
        verdict, stats = self.check()
        dest = self.case / 'run_summary.json'
        self.summary.update(status=verdict, acceptance=dict(stats, verdict=verdict),
                            checkMesh=dict(regular=dict(ok=True)))
        dest.write_text(json.dumps(self.summary))
        (self.case / 'STATUS').write_text(verdict + ' cells=4')
        self.assertEqual(mesh_status(self.case), 'REVIEW(shape) cells=4')
        self.assertIn('REVIEW(shape)', launch_problem(self.case))
        # a PASS on such a summary is not believed
        self.summary.update(status='PASS', acceptance=dict(stats, verdict='PASS'))
        dest.write_text(json.dumps(self.summary))
        (self.case / 'STATUS').write_text('PASS cells=4')
        self.assertIsNotNone(launch_problem(self.case))

    def test_thresholds_and_walls(self):
        self.assertEqual(self.check(3.799)[0], 'PASS')
        for s in (3.8, 3.909, float('nan')):
            self.assertEqual(self.check(s)[0], 'FAIL(skewness)')
        self.summary.update(wallUnmeasuredPoints=1)
        self.assertEqual(self.check()[0], 'REVIEW(wall-distance)')
        self.summary.update(wallDamagedFaces=1)
        self.assertEqual(self.check()[0], 'FAIL(wall-damage)')
        self.summary.update(wallMissingPatch='hub')
        self.assertEqual(self.check()[0], 'FAIL(wall-missing)')
        self.assertEqual(self.check(status='FAIL(1)')[0], 'FAIL(1)')

    def test_incomplete(self):
        self.assertEqual(self.check(native=False)[0], 'REVIEW(incomplete)')
        self.assertEqual(self.check(status='PASS-NO-LAYERS')[0], 'REVIEW(layers)')
        (self.case / 'log.checkMesh.all').write_text('Mesh OK.\nEnd\ncheckMesh exited with code 1\n')
        self.assertEqual(self.check(extended=True)[0], 'REVIEW(incomplete)')
        self.report(1, 1, '')
        with self.assertRaises(ValueError):
            self.check()
        self.summary['passes'][0]['quality']['complete'] = False
        self.assertEqual(self.check()[0], 'REVIEW(incomplete)')

    def test_missing_layers_and_hard_verdict(self):
        self.summary['passes'][0]['quality']['layers'] = False
        self.assertEqual(self.check()[0], 'REVIEW(layers)')
        self.summary['wallDamagedFaces'] = 2
        self.report(1, 1, '2,2,-1,blade,0,0,0,3,1,1\n')
        verdict, stats = self.check()
        self.assertEqual(verdict, 'FAIL(wall-damage)')
        self.assertEqual(stats['faceTets'], 1)
        self.report(1, 1, '2,2,-1,blade,nan,0,0,3,1,1\n')
        self.assertEqual(self.check(), ('FAIL(wall-damage)', {}))
        self.summary['wallDamagedFaces'] = 0
        with self.assertRaises(ValueError):
            self.check()

    def test_what_counts_as_a_passed_mesh(self):
        self.assertIsNone(launch_problem(self.case))  # imported
        self.assertIsNone(mesh_status(self.case))
        _, stats = self.check()
        self.assertEqual(mesh_status(self.case), 'REVIEW(stale)')
        self.assertTrue(launch_problem(self.case))
        (self.case / 'STATUS').write_text('PASS cells=4')
        self.assertTrue(launch_problem(self.case))
        stats['verdict'] = 'PASS'
        self.summary.update(status='PASS', acceptance=stats, checkMesh=dict(regular=dict(ok=True)))
        (self.case / 'run_summary.json').write_text(json.dumps(self.summary))
        self.assertIsNone(launch_problem(self.case))
        self.assertEqual(mesh_status(self.case), 'PASS cells=4')
        self.summary['wallOffsetWarnings'] = 1
        (self.case / 'run_summary.json').write_text(json.dumps(self.summary))
        self.assertTrue(launch_problem(self.case))
        stats['wallOffsets'] = [dict(patch='panel', at=[1, 2, 3], cells=.6, metres=.0002)]
        (self.case / 'run_summary.json').write_text(json.dumps(self.summary))
        self.assertIsNone(launch_problem(self.case))
        self.summary['wallPredictedInvalid'] = 1
        (self.case / 'run_summary.json').write_text(json.dumps(self.summary))
        self.assertTrue(launch_problem(self.case))
        self.summary.pop('wallPredictedInvalid')
        points = stats.pop('boundaryPoints')
        (self.case / 'run_summary.json').write_text(json.dumps(self.summary))
        self.assertTrue(launch_problem(self.case))
        stats['boundaryPoints'] = points
        edges = stats.pop('boundaryEdges')
        (self.case / 'run_summary.json').write_text(json.dumps(self.summary))
        self.assertTrue(launch_problem(self.case))
        stats['boundaryEdges'] = edges
        (self.case / 'run_summary.json').write_text(json.dumps(self.summary))
        (self.case / 'constant/polyMesh/points').write_text('changed')
        self.assertEqual(mesh_status(self.case), 'REVIEW(stale)')
        self.assertTrue(launch_problem(self.case))


class StackRejections(unittest.TestCase):
    def test_reasons_match_retained_pass_and_total(self):
        from add_checkmesh import stack_rejections
        kept = {'pass': 0, 'kept': True, 'quality': dict(reconstruction=dict(stacks=1, stackTrials=4))}
        summary = dict(passes=[kept], keptPass=0)
        log = ('Layer stack repair: 1 of 4 candidates rebuilt, 0 segmented\n'
               'Layer stack rejections: shell 0, volume 0, validity 0, decomposition 0, weight 0, '
               'angle 1, skew 0, thickness 0, surface 2\n'
               'Quality pass 0 repair times: 1 s\nQuality pass 0: 0 validity errors\n')
        other = log.replace('pass 0', 'pass 1').replace('angle 1', 'angle 0').replace('surface 2', 'surface 3')
        self.assertEqual(stack_rejections(log + other, summary)['surface'], 2)
        self.assertIsNone(stack_rejections(other, summary))
        self.assertIsNone(stack_rejections(log.replace('surface 2', 'surface 1'), summary))
        self.assertIsNone(stack_rejections(log.replace('1 of 4', '2 of 5'), summary))
        self.assertIsNone(stack_rejections(log, {}))


class WallDetail(unittest.TestCase):
    def test_kept_pass(self):
        from add_checkmesh import wall_detail
        text = ('Wall check: of 40 boundary faces 3 have a point farther from the input surface\n'
                'Wall check: 9 more faces lie on the surface with every point\n'
                'Quality pass 0: 0 validity errors\n'
                'Quality loop: pass 0 is the best so far; written\n'
                'Wall check: of 50 boundary faces 0 have a point farther from the input surface\n'
                'Quality pass 1: 2 validity errors\n')
        self.assertIsNone(wall_detail(text))
        self.assertIsNone(wall_detail(text + 'Quality loop: kept pass 1 with 2 errors\n'))
        self.assertEqual(wall_detail(text + 'Quality loop: kept pass 0 with 0 errors\n'),
                         dict(passIndex=0, measured=40, offset=3, across=9))
        text += ('Quality loop: pass 1 is the best so far; written\n'
                 'Quality loop: kept pass 1 with 2 errors\n')
        self.assertEqual(wall_detail(text), dict(passIndex=1, measured=50, offset=0, across=0))


if __name__ == '__main__':
    unittest.main()
