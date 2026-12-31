#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Exercise the refinement outcome from actual cartesianMesh log markers."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tools/summary'))
from layer_refinement_status import classify_refinement  # noqa: E402


START = 'Starting refining boundary layers'
FINISH = 'Finished refining boundary layers'
REJECT = ('CFMITCH V3.6 INITIAL REFBL REJECTED: refinementValid=no '
          'refinementCompleted=no -- restoring clean Q0 before validation')
ROLLBACK = ('CFMITCH V3.6 INITIAL REFBL ROLLBACK: restoredPoints=367 '
            '-- continuing from clean unrefined base-layer state')
SELECT = 'Local layer repair: selected 7 of 10 requested wall faces for conforming prism splits'
SPLIT = (START, FINISH)
UNSPLIT = (START, REJECT, START, REJECT, ROLLBACK)
KEPT_WITHOUT = 'Quality loop: the kept mesh has NO boundary layers'


def pass_log(number, events):
    return (*events, f'Quality pass {number} repair times: smoothing and skew split 1 s',
            f'Quality pass {number}: 0 validity errors, 76 face-tet failures')


def classify(*lines):
    return classify_refinement('\n'.join(lines))


class LayerRefinementStatusTest(unittest.TestCase):
    def assert_outcome(self, result, scope, kept, state, suffix=''):
        self.assertEqual(result, {'scope': scope, 'keptPass': kept, 'state': state, 'statusSuffix': suffix})

    def test_kept_split_and_last_unsplit(self):
        result = classify(*pass_log(0, SPLIT), *pass_log(1, UNSPLIT), 'Quality loop: kept pass 0 with 0 errors')
        self.assert_outcome(result, 'kept-pass', 0, 'completed')

    def test_kept_unsplit_and_last_split(self):
        result = classify(*pass_log(0, UNSPLIT), *pass_log(1, SPLIT), 'Quality loop: kept pass 0 with 0 errors')
        self.assert_outcome(result, 'kept-pass', 0, 'unsplit', '-LAYERS-UNSPLIT')

    def test_only_the_first_pass_was_attempted(self):
        result = classify(*pass_log(0, UNSPLIT), *pass_log(1, ()), 'Quality loop: kept pass 1 with 0 errors')
        self.assert_outcome(result, 'kept-pass', 1, 'not-attempted')

    def test_split_skipped_after_a_rejected_untangling(self):
        skipped = 'refBoundaryLayers: skipped -- final untangle was rejected, mesh state unsafe'
        result = classify(*pass_log(0, (skipped,)), *pass_log(1, SPLIT), 'Quality loop: kept pass 0 with 0 errors')
        self.assert_outcome(result, 'kept-pass', 0, 'unsplit', '-LAYERS-UNSPLIT')

    def test_retry_final_rollback_wins_over_earlier_finish(self):
        result = classify(*pass_log(0, (*SPLIT, *UNSPLIT)), 'Quality loop: kept pass 0 with 0 errors')
        self.assert_outcome(result, 'kept-pass', 0, 'unsplit', '-LAYERS-UNSPLIT')

    def test_final_quality_gate_regenerates_same_pass(self):
        gate = 'Local layer repair rejected at final quality gate: rebuilding'
        for events, expected in [((), 'not-attempted'), (UNSPLIT, 'unsplit'), (SPLIT, 'completed')]:
            result = classify(*pass_log(0, (*SPLIT, gate, *events)), 'Quality loop: kept pass 0')
            self.assertEqual(result['state'], expected)
            self.assertEqual(result['keptPass'], 0)

    def test_local_selection_belongs_to_written_pass(self):
        local = (START, SELECT, FINISH)
        gate = 'Local layer repair rejected at final quality gate: rebuilding'
        result = classify(*pass_log(0, local), *pass_log(1, UNSPLIT), 'Quality loop: kept pass 0')
        self.assertEqual(result['localRepair'], {'selectedWallFaces': 7, 'requestedWallFaces': 10})
        for events in [(*local, ROLLBACK), (*local, gate, *SPLIT)]:
            result = classify(*pass_log(0, events), 'Quality loop: kept pass 0')
            self.assertNotIn('localRepair', result)
        result = classify(*pass_log(0, local), *pass_log(1, SPLIT), 'Quality loop: kept pass 1')
        self.assertNotIn('localRepair', result)

    def test_failed_attempt_followed_by_completion(self):
        self.assert_outcome(classify(START, REJECT, *SPLIT), 'single-generation', None, 'completed')

    def test_failed_exploration_keeps_an_existing_split(self):
        events = (*SPLIT, 'Two-pass BL repair: trying a second split', START,
                  'Two-pass BL repair: using pass1 BL point set')
        result = classify(*pass_log(0, events), 'Quality loop: kept pass 0 with 0 errors')
        self.assert_outcome(result, 'kept-pass', 0, 'completed')

    def test_no_layers_overrides_unsplit_for_written_mesh(self):
        result = classify(*pass_log(0, UNSPLIT), 'Quality loop: kept pass 0 with 0 errors', KEPT_WITHOUT)
        self.assert_outcome(result, 'kept-pass', 0, 'no-layers', '-NO-LAYERS')
        result = classify(*UNSPLIT, '    The mesh is completed WITHOUT boundary layers.')
        self.assert_outcome(result, 'single-generation', None, 'no-layers', '-NO-LAYERS')

    def test_discarded_pass_does_not_propagate_no_layers(self):
        bad = '    The mesh is completed WITHOUT boundary layers.'
        result = classify(*pass_log(0, SPLIT), *pass_log(1, (bad,)), 'Quality loop: kept pass 0 with 0 errors')
        self.assert_outcome(result, 'kept-pass', 0, 'completed')

    def test_single_generation_unsplit(self):
        self.assert_outcome(classify(*UNSPLIT), 'single-generation', None, 'unsplit', '-LAYERS-UNSPLIT')
        self.assert_outcome(classify(START), 'single-generation', None, 'unsplit', '-LAYERS-UNSPLIT')

    def test_offset_route_skips_separate_split(self):
        offset = 'Offset layers: cut and extrude 14 layers'
        result = classify(*pass_log(0, (offset,)), 'Quality loop: kept pass 0 with 0 errors')
        self.assert_outcome(result, 'kept-pass', 0, 'not-attempted')

    def test_unfinished_quality_loop_has_no_confirmed_outcome(self):
        self.assert_outcome(classify(*pass_log(0, UNSPLIT)), 'unconfirmed', None, 'unknown')
        result = classify(*pass_log(0, UNSPLIT), 'Quality loop: kept pass 1 with 0 errors')
        self.assert_outcome(result, 'kept-pass', 1, 'unknown')


if __name__ == '__main__':
    unittest.main()
