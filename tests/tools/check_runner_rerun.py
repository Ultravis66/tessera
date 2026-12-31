#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Run the real watchdog on one reused case with controlled executable results."""
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile

RUNNER = Path(__file__).resolve().with_name("run_mesher.sh")


def executable(path, body):
    path.write_text("#!/bin/sh\n" + body + "\n")
    path.chmod(0o755)


def main():
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        case, prefix = root / "case", root / "build"
        (case / "constant/polyMesh").mkdir(parents=True)
        (case / "system").mkdir()
        (case / "system/meshDict").write_text("maxCellSize 1;\n")
        bin_dir = prefix / "bin"
        bin_dir.mkdir(parents=True)
        bashrc = prefix / "bashrc"
        bashrc.write_text(f"export PATH={shlex.quote(str(bin_dir))}:$PATH\n")
        (prefix / "openfoam_bashrc").write_text(str(bashrc) + "\n")
        for name in ("faces", "owner", "neighbour", "boundary", "points"):
            (case / "constant/polyMesh" / name).touch()
        executable(bin_dir / "cartesianMesh",
                   """echo '{"status":"meshWritten","wallDamagedFaces":0}' > run_summary.json
exit "$MESH_EXIT" """)
        executable(bin_dir / "checkMesh",
                   'printf "cells: 1\\nMax skewness = 1.1\\nMesh OK.\\nEnd\\n"; exit "$CHECK_EXIT"')
        executable(bin_dir / "meshFaceTets",
                   'echo face,owner,neighbour,patch,x,y,z,area,centreFailure,baseFailure > faceTetFailures.csv\n'
                   'echo pointA,pointB,x,y,z,faces,balance,firstFace,lastFace,firstPatch,lastPatch > boundaryEdgeFailures.csv\n'
                   'echo point,x,y,z,rings > boundaryPointFailures.csv\n'
                   'echo "Final boundary points: 0 pinched of 8, 0 at defective edges"\n'
                   'echo "Final boundary edges: 0 defects of 12"\n'
                   'echo "Final face tets: 0 faces, 0 affected cells of 1"')

        def run(mesh_exit, check_exit, extended, expected):
            env = os.environ | dict(MESH_EXIT=str(mesh_exit), CHECK_EXIT=str(check_exit),
                                    EXTENDED=str(extended), LAYER_REPORT="0", CHECKS_SIDE_BY_SIDE="0")
            result = subprocess.run([RUNNER, case, prefix], env=env, timeout=25)
            assert result.returncode == expected, (case / "STATUS").read_text()
            return json.loads((case / "run_summary.json").read_text())

        first = run(0, 0, 1, 0)
        assert first["checkMesh"]["extended"]["ok"]
        acceptance = case / "boundary_acceptance.json"
        assert "boundaryAcceptance" not in first and not acceptance.exists()
        second = run(0, 0, 0, 0)
        assert set(second["checkMesh"]) == {"regular"}

        assert second["acceptance"]["verdict"] == "PASS"
        sys.path.insert(0, str(RUNNER.parents[2] / "tools/summary"))
        from mesh_verdict import launch_problem
        assert launch_problem(case) is None
        (case / "constant/polyMesh/points").write_text("changed")
        assert launch_problem(case)
        executable(bin_dir / "meshFaceTets", 'exit 2')
        assert run(0, 0, 0, 1)["status"] == "REVIEW(incomplete)"
        assert launch_problem(case)
        policy = case / "system/boundaryAcceptance.json"
        policy.write_text('{"connectivity":')
        rejected = run(0, 0, 0, 1)
        assert rejected["checkMesh"]["regular"]["ok"]
        assert rejected["status"] == "FAIL(boundary-acceptance)"
        report = json.loads(acceptance.read_text())
        assert rejected["boundaryAcceptance"] == report
        assert not report["passed"] and report["failures"]
        assert report["error"] == "JSONDecodeError"

        failed = run(1, 0, 0, 2)
        assert failed["status"] == "ERROR" and "checkMesh" not in failed
        assert "boundaryAcceptance" not in failed and not acceptance.exists()
        assert not (case / "log.boundaryAcceptance").exists()
        assert not (case / "log.gapFill").exists()
        policy.unlink()
        interrupted = run(0, 1, 0, 1)
        assert interrupted["status"] == "FAIL(checkMesh-exit-1)"
        assert interrupted["checkMesh"]["regular"]["exitCode"] == 1
        assert not interrupted["checkMesh"]["regular"]["ok"]

        (case / "log.cartesianMesh").write_text(
            'Cut repair: replacement wall distance limit 0.0005 m\n'
            'Cut cells: after repair: 2 cells inverted; 2 would fail checkMesh; max skewness 3.4\n')
        (case / "STATUS").write_text('TIMEOUT after 4 minutes\n')
        report = RUNNER.parents[2] / 'tools/summary/add_checkmesh.py'
        for _ in range(2):
            subprocess.run([sys.executable, report, case], check=True)
            warnings = json.loads((case / 'run_summary.json').read_text())['warnings']
            assert len(warnings) == 1 and '2 predicted' in warnings[0]['text'], warnings
    print("Passed repeated-case reporting, boundary acceptance, and checkMesh exit checks")


if __name__ == "__main__":
    main()
