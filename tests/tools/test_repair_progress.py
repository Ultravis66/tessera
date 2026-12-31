# SPDX-License-Identifier: GPL-3.0-or-later
"""Repair accounting using small excerpts of the mesher's actual log formats."""
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"tools"/"summary"))
from repair_progress import analyse, repair_progress


def marker(wall, predicted, cost, fingerprint=0, *, kind="window", stage=0, p=0, elapsed=1):
    return (f"Repair progress: pass={p} kind={kind} cells=419 seconds={elapsed} "
            f"costMeshes={cost} wallFaces={wall} predictedInvalid={predicted} stage={stage} "
            f"places={wall+predicted} siteHash={fingerprint}\n")


def build(wall, invalid=0, *, window=0, patch="nacelle"):
    header = "Step start took 2e-1 s\nStep templateGeneration took 1.5 s\n"
    if window:
        header += f"Remesh window: {window} grid cells, round 3 places\n"
    if wall:
        header += (f"Wall check: DAMAGED WALL: {wall} wall faces stand off the input surface by more "
                   "than half a grid cell, the worst by 0.57 cells (0.00114 m), "
                   f"at (1.595 -0.53 1e-2) on {patch}\n")
    header += "Wall check: of 354 boundary faces 11 have a point farther from the input surface\n"
    if invalid:
        header += (f"Wall check: {invalid} faces or cells that checkMesh would reject "
                   "count as damaged places too\n")
    return header + "Step boundaryLayerRefinement took 0.3 s\n"


class Progress(unittest.TestCase):
    def test_legacy_rounds_and_rechecks(self):
        log = (build(31, 9) + build(4, window=2410, patch="wing")
               + build(4, window=109, patch="wing") + build(0, window=92)
               + "Remesh window: the whole mesh put together, 12462 cells\n"
                 "Wall check: of 3400 boundary faces 23 have a point farther from the input surface\n"
                 "Remesh window: the whole mesh has 0 damaged wall faces\n"
                 "Wall check: of 3401 boundary faces 24 have a point farther from the input surface\n"
                 "Quality pass 0: 0 validity errors, 23 face-tet failures\nClockTime = 14 s\n")
        d = analyse(io.StringIO(log))
        self.assertEqual(d["source"], "legacy")
        self.assertEqual([r["total"] for r in d["rounds"]], [40, 4, 4, 0, 0])
        self.assertEqual([r["wallFaces"] for r in d["rounds"]], [31, 4, 4, 0, 0])
        self.assertEqual(d["repeatedPlaces"], [
            dict(patch="wing", at=[1.595, -0.53, .01], hits=2, rounds=[2, 3])])
        self.assertEqual(d["windowRounds"], 3)
        self.assertEqual(d["timedRounds"], 4)
        self.assertEqual(d["steps_s"]["start"], .8)
        self.assertEqual(d["elapsed_s"], 8)
        self.assertEqual(d["repairTime_s"], 6)
        self.assertEqual(d["clockTime_s"], 14)
        self.assertIsNone(d["costMeshes"])
        self.assertIsNone(d["rounds"][-1]["seconds"])

    def test_cumulative_charge_pass_reset_and_recurrence(self):
        log = (build(4, 1) + marker(4, 1, 0, 81, kind="whole", elapsed=10)
               + marker(4, 1, .2, 92) + marker(2, 1, .4, 73)
               + marker(4, 1, .6, 81, stage=2) + marker(3, 0, .8, 73)
               + marker(0, 0, 1, kind="splice") + marker(7, 1, 2, kind="whole", p=1))
        d = analyse(io.StringIO(log))
        self.assertEqual(d["source"], "markers")
        self.assertEqual(d["roundCount"], 7)
        self.assertEqual(d["wholeRounds"], 2)
        self.assertEqual(d["costMeshes"], 2)
        self.assertAlmostEqual(d["rounds"][4]["costMeshes"], .2)
        self.assertEqual(d["repairTime_s"], 6)
        self.assertEqual(d["repeatedRounds"], 2)
        self.assertEqual(d["repeatedSiteSets"][0]["rounds"], [1, 4])
        self.assertEqual(d["stalledRounds"], 3)
        self.assertAlmostEqual(d["stalledCostMeshes"], .6)
        self.assertEqual(d["unchangedRounds"], 1)
        self.assertFalse(d["rounds"][1]["repeated"])
        self.assertEqual(d["rounds"][-1]["trend"], "start")
        self.assertFalse(d["rounds"][-1]["stalled"])

    def test_final_allowances_only_and_finite_coordinates(self):
        allowance = "Wall allowance: patch=tip at=(1.2 0 -4e-2) metres=0.02 cells=0.6\n"
        log = (allowance + marker(0, 3, 0) + allowance
               + allowance.replace("1.2", "nan") + allowance.replace("0.02", "-1"))
        d = analyse(io.StringIO(log))
        self.assertEqual(d["allowances"], [
            dict(patch="tip", at=[1.2, 0, -.04], metres=.02, cells=.6)])
        self.assertEqual(d["rounds"][0]["predictedInvalid"], 3)
        self.assertEqual(d["rounds"][0]["wallFaces"], 0)
        json.dumps(d, allow_nan=False)

    def test_unmeasured_and_incomplete_records(self):
        raw = marker(0, 0, 0).strip() + " measured=0\n"
        d = analyse(io.StringIO(raw + marker(1, 3, 1, elapsed="nan")
                                + "Repair progress: pass=2 kind=whole cells=7"))
        self.assertEqual(d["roundCount"], 1)
        self.assertIsNone(d["rounds"][0]["wallFaces"])
        self.assertEqual(d["rounds"][0]["trend"], "unknown")
        self.assertFalse(d["stalledRounds"])

    def test_old_budget_and_only_predicted_invalid(self):
        for suffix, expected in [("1.79 whole meshes of 1.5", 1.79),
                                  ("1.6 whole meshes since the count halved, 3.9 in all, of 1.5", 3.9)]:
            d = analyse(io.StringIO(build(0, 7) + build(0, 2)
                        + f"Quality loop: the repair budget of this mesh is used up ({suffix})\n"))
            self.assertEqual(d["costMeshes"], expected)
            self.assertEqual(d["rounds"][0]["total"], 7)
            self.assertEqual(d["rounds"][1]["wallFaces"], 0)
            self.assertFalse(d["repeatedPlaces"])

    def test_octree_reuse_reported_once_for_its_build(self):
        log = (build(4) + marker(4, 0, 0, kind="whole")
               + "Remesh window: reused the unchanged surface and octree\n"
               + build(1, window=500) + marker(1, 0, .2)
               + build(0, window=50) + marker(0, 0, .3))
        d = analyse(io.StringIO(log))
        self.assertEqual(d["octreeReuses"], 1)
        self.assertTrue(d["rounds"][1]["octreeReused"])
        self.assertNotIn("octreeReused", d["rounds"][2])

    def test_no_stale_run(self):
        with tempfile.TemporaryDirectory() as directory:
            case = Path(directory)
            self.assertEqual(repair_progress(case), {})
            log = case/"log.cartesianMesh"
            log.write_text(build(127) + "Create time\nStep start took 1 s\n")
            self.assertEqual(repair_progress(log), {})
            log.write_text(build(1) + "Create time\n" + build(0))
            self.assertEqual(repair_progress(case)["roundCount"], 1)
            self.assertEqual(repair_progress(case)["rounds"][0]["total"], 0)


if __name__ == "__main__":
    unittest.main()
