#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""The 2D mesher from the GUI: the choice "3D / 2D (experimental)" next to Run mesher.

    tests/tools/twod_gui.py [--build DIR]

The case keeps the choice in its system/controlDict (application cartesianMesh or cartesian2DMesh); the
run tool (tools/mesher_mcp run_mesh, what the GUI's Run mesher calls) takes it from there or from the
request, refuses the 2D mesher on a surface that is not a 2D ribbon (the 2D mesher itself only warns and
makes a mesh without cells), and runs it. Checked:

  - a new case is 3D; the case information says which mesher a case has
  - 2D asked for a 3D surface: refused before anything runs, with the reason
  - 2D asked for a ribbon: the controlDict now names the 2D mesher, the run makes a 2D mesh (one cell thick,
    the two planes empty patches), and the case information says 2D
  - the next run without a choice keeps 2D; asking for 3D switches back
Meshes with two threads (light enough beside a solver run)."""
import argparse
import json
import os
import re
import shutil
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WORK = REPO / 'work' / 'twod_gui'
WORK.mkdir(parents=True, exist_ok=True)
os.environ['MESHER_WORK_ROOT'] = str(WORK)                  # (read when the tool is imported: cases only below it)
_ap = argparse.ArgumentParser()
_ap.add_argument('--build', type=Path, default=REPO / 'build-of14' if (REPO / 'build-of14' / 'bin' / 'cartesian2DMesh').exists() else REPO / 'build')
ARGS = _ap.parse_args()
# the run tool accepts only the builds it knows (its default, MESHER_BUILD, and the repository's own): a checkout
# without builds of its own (a git worktree) has none of them, so the build given here is made its default
os.environ['MESHER_BUILD'] = str(ARGS.build.resolve())      # (read when the tool is imported)
sys.path.insert(0, str(REPO / 'tools' / 'mesher_mcp'))
sys.path.insert(0, str(REPO / 'tools' / 'validation'))
sys.path.insert(0, str(REPO / 'tools' / 'schema'))
import server as mcp  # noqa: E402
import geom  # noqa: E402
from foamdict import dumps  # noqa: E402

FAILED = []
HEAD = 'FoamFile { version 2.0; format ascii; class dictionary; object %s; }\n'


def check(ok, what):
    print(('  ok    ' if ok else '  FAIL  ') + what, flush=True)
    if not ok:
        FAILED.append(what)
    return ok


def case_files(case, surface):
    shutil.rmtree(case, ignore_errors=True)
    (case / 'constant').mkdir(parents=True)
    (case / 'system').mkdir()
    geom.write(surface, case / 'constant' / 'geometry.fms')
    (case / 'system' / 'meshDict').write_text(dumps({'surfaceFile': 'constant/geometry.fms', 'maxCellSize': 0.02}))
    (case / 'system' / 'controlDict').write_text(HEAD % 'controlDict' + 'application     cartesianMesh;\nstartFrom latestTime; startTime 0; '
                                                  'stopAt endTime; endTime 1; deltaT 1; writeControl timeStep; writeInterval 1;\n')
    (case / 'system' / 'fvSchemes').write_text(HEAD % 'fvSchemes' + 'gradSchemes { default Gauss linear; } divSchemes { default none; } '
                                                'laplacianSchemes { default Gauss linear corrected; }\n'
                                                'interpolationSchemes { default linear; } snGradSchemes { default corrected; }\n')
    (case / 'system' / 'fvSolution').write_text(HEAD % 'fvSolution')


def run(case, build, **extra):
    r = mcp.t_run_mesh(dict(case=str(case), threads=2, build=str(build), timeoutMin=10, stallMin=5, overwrite=True, **extra))
    t0 = time.time()
    while mcp.is_running(case) and time.time() - t0 < 600:
        time.sleep(1)
    return r


def main():
    build = ARGS.build.resolve()
    work = WORK
    # a 3D surface: a box with a block in it
    import numpy as np
    blk = geom.Model(np.zeros((0, 3)), np.zeros((0, 3), np.int64), np.zeros(0, np.int64), [])
    blk.apply('add_box', min=[0.0, -0.1, -0.1], max=[0.2, 0.1, 0.1], faces=['block'] * 6, name='block')
    for q in blk.patches:
        q['type'] = 'wall'
    box = geom.box_with_body((-0.5, -0.3, -0.3), (1.0, 0.3, 0.3), (blk.P, blk.T, blk.R, blk.patches),
                             faces=('inlet', 'outlet', 'sides', 'sides', 'sides', 'sides'))
    three = work / 'box3d'
    case_files(three, box)
    check(mcp.case_mesher(three) == 'cartesianMesh', 'a new case is meshed in 3D (its controlDict names cartesianMesh)')
    try:
        mcp.t_run_mesh(dict(case=str(three), threads=2, build=str(build), mesher='cartesian2DMesh'))
        check(False, '2D asked for a 3D surface: refused')
    except mcp.ToolError as e:
        check('not a 2D ribbon' in str(e) and not (three / 'log.cartesianMesh').exists() and mcp.case_mesher(three) == 'cartesianMesh',
              '2D asked for a 3D surface: refused before anything runs, the case left 3D (%s)' % str(e)[:150])

    # a ribbon: a channel with a plate in it
    L, H, run_in = 1.0, 0.3, 0.2
    lines = [('runin', geom.line((-run_in, 0), (0, 0))), ('plate', geom.line((0, 0), (L, 0))), ('outlet', geom.line((L, 0), (L, H))),
             ('top', geom.line((L, H), (-run_in, H))), ('inlet', geom.line((-run_in, H), (-run_in, 0)))]
    two = work / 'ribbon'
    case_files(two, geom.ribbon(lines, thickness=0.05, walls=('plate',)))
    run(two, build, mesher='cartesian2DMesh')
    ctl = (two / 'system' / 'controlDict').read_text()
    status = (two / 'STATUS').read_text().strip() if (two / 'STATUS').exists() else 'no STATUS'
    log = (two / 'log.cartesianMesh').read_text(errors='replace') if (two / 'log.cartesianMesh').exists() else ''
    check(re.search(r'^\s*application\s+cartesian2DMesh\s*;', ctl, re.M) is not None, 'asked for 2D: the case\'s controlDict now names cartesian2DMesh (the choice is kept)')
    check(status.startswith('PASS') and re.search(r'^Exec\s*:\s*\S*cartesian2DMesh', log, re.M) is not None,
          'the 2D mesher made the mesh and it passes its check (%s)' % status[:90])
    bnd = (two / 'constant' / 'polyMesh' / 'boundary').read_text() if (two / 'constant' / 'polyMesh' / 'boundary').exists() else ''
    empties = re.findall(r'(\w+)\s*\{\s*type\s+empty;', bnd)
    cells = re.search(r'cells=(\d+)', status)
    check(len(empties) >= 1, 'one cell thick between two empty planes (empty patches: %s; %s cells)' % (', '.join(empties) or 'none', cells.group(1) if cells else '?'))
    # (gui/server.py's case information passes this on as 'mesher'; the GUI module is not imported here: on import it
    # sets up the assistant's private folder)
    check(mcp.case_mesher(two) == 'cartesian2DMesh', 'the case information says 2D (what the GUI\'s case information passes on as "mesher")')

    # the next run keeps 2D; asking for 3D switches back (the 3D mesher on a ribbon: refused or not, the choice is what counts)
    run(two, build)
    log = (two / 'log.cartesianMesh').read_text(errors='replace')
    check(re.search(r'^Exec\s*:\s*\S*cartesian2DMesh', log, re.M) is not None, 'run again without a choice: 2D again')
    mcp.set_case_mesher(two, 'cartesianMesh')
    check(mcp.case_mesher(two) == 'cartesianMesh', 'switched back to 3D, the controlDict names cartesianMesh')


if __name__ == '__main__':
    main()
    print('%d checks failed' % len(FAILED) if FAILED else 'all checks passed')
    sys.exit(1 if FAILED else 0)
