#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""The 2D mesher where layers end at a patch in the same plane, and far from the origin.

    tests/tools/twod_layer_end.py [--build DIR] [--work DIR]

A wall with a run-in patch ahead of it in the same plane, meshed with cartesian2DMesh (mesher
only, about five thousand cells each):
  layers on the wall only     the mesher continues the layers onto the run-in patch by itself
                              and says so (run_summary.json carries its warning with both
                              names); the mesh passes and is the one of the next case
  the same layers on both     (in the settings) passes, no warning
  layers on the wall only,    as before the mesher did this: the layers are bent into the
  continuing switched off     run-in boundary, the mesh check fails with highly skewed faces,
                              and the summary carries the warning of tools/summary/twod_checks.py
  300 m from the origin       in a case that asks for 6 digits: the mesh is written with all of
                              them, or the points of the layers would be in one place"""
import argparse
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
for d in ('tools/validation', 'tools/schema', 'tools/summary'):
    sys.path.insert(0, str(REPO / d))
import geom  # noqa: E402
from foamdict import dumps  # noqa: E402
from twod_checks import layer_end_warnings  # noqa: E402

FAILED = []
HEAD = 'FoamFile { version 2.0; format ascii; class dictionary; object %s; }\n'
LAYERS = {'nLayers': 8, 'thicknessRatio': 1.2}


def check(ok, what):
    print(('  ok    ' if ok else '  FAIL  ') + what, flush=True)
    if not ok:
        FAILED.append(what)
    return ok


def make(case, build, both, refine_both=None, switch_off=False, at=0.0):
    shutil.rmtree(case, ignore_errors=True)
    (case / 'constant').mkdir(parents=True)
    (case / 'system').mkdir()
    L, H, run = 1.0, 0.3, 0.2
    corner = [(at + x, at + y) for x, y in ((-run, 0), (0, 0), (L, 0), (L, H), (-run, H))]
    lines = [(name, geom.line(corner[i], corner[(i + 1) % 5])) for i, name in enumerate(('runin', 'plate', 'outlet', 'top', 'inlet'))]
    geom.write(geom.ribbon(lines, thickness=0.05, walls=('plate',)), case / 'constant' / 'geometry.fms')
    size = 0.01
    refine = {'plate': {'cellSize': size / 2}}
    layers = {'plate': dict(LAYERS)}
    if both:
        layers['runin'] = dict(LAYERS)
    if both if refine_both is None else refine_both:
        refine['runin'] = {'cellSize': size / 2}
    bl = {'patchBoundaryLayers': layers}
    if switch_off:
        bl['continueOntoCoplanarPatches'] = False
    (case / 'system' / 'meshDict').write_text(dumps({'surfaceFile': 'constant/geometry.fms', 'maxCellSize': size, 'localRefinement': refine,
                                                     'boundaryLayers': bl}))
    (case / 'system' / 'controlDict').write_text(HEAD % 'controlDict' + 'application cartesian2DMesh; startFrom latestTime; startTime 0; '
                                                  'stopAt endTime; endTime 1; deltaT 1; writeControl timeStep; writeInterval 1;\n')
    (case / 'system' / 'fvSchemes').write_text(HEAD % 'fvSchemes' + 'gradSchemes { default Gauss linear; } divSchemes { default none; } '
                                                'laplacianSchemes { default Gauss linear corrected; }\n'
                                                'interpolationSchemes { default linear; } snGradSchemes { default corrected; }\n')
    (case / 'system' / 'fvSolution').write_text(HEAD % 'fvSolution')
    before = layer_end_warnings(case)                # from the settings and the surface alone, before any mesh
    subprocess.run([str(REPO / 'tests' / 'tools' / 'run_mesher.sh'), str(case), str(build), '2', '10', '6'],
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, env=dict(os.environ, EXTENDED='0', MESHER_EXE='cartesian2DMesh'))
    status = (case / 'STATUS').read_text().strip() if (case / 'STATUS').exists() else 'no STATUS'
    f = case / 'run_summary.json'
    warned = [w for w in (json.loads(f.read_text()).get('warnings', []) if f.exists() else []) if w.get('stage') == 'Layers' and 'plane' in w.get('text', '')]
    return status, before, warned


def main():
    ap = argparse.ArgumentParser()
    default = REPO / 'build-of14' if (REPO / 'build-of14' / 'bin' / 'cartesian2DMesh').exists() else REPO / 'build'
    ap.add_argument('--build', type=Path, default=default)
    ap.add_argument('--work', type=Path, default=REPO / 'work' / 'twod_layer_end')
    a = ap.parse_args()
    if not (a.build / 'bin' / 'cartesian2DMesh').exists():
        sys.exit('no cartesian2DMesh in %s' % a.build)

    cells = lambda st: int(re.search(r'cells=(\d+)', st).group(1)) if re.search(r'cells=(\d+)', st) else -1   # noqa: E731

    print('layers on the wall only')
    status, before, warned = make(a.work / 'wall_only', a.build, both=False)
    check(status.startswith('PASS'), 'the mesh passes (%s)' % status[:90])
    check(len(warned) == 1 and 'are continued onto runin' in warned[0]['text'] and 'plate' in warned[0]['text'],
          'the mesher continued the layers onto the run-in patch and says so in the run\'s summary, once, by the names given')
    if warned:
        print('        "%s"' % warned[0]['text'][:160])
    n_auto = cells(status)

    print('the same layers on both, in the settings')
    status, before, warned = make(a.work / 'both', a.build, both=True, refine_both=False)
    check(status.startswith('PASS') and not before and not warned, 'the mesh passes and there is no warning (%s)' % status[:90])
    check(cells(status) == n_auto, 'it is the mesh the mesher made by itself above (%d cells both)' % n_auto)

    print('layers on the wall only, continuing switched off')
    status, before, warned = make(a.work / 'wall_only_off', a.build, both=False, switch_off=True)
    skew = re.search(r'skewFaces=(\d+)', status)
    check(status.startswith('FAIL') and skew is not None and int(skew.group(1)) > 0, 'as before: highly skewed faces and a failed mesh check (%s)' % status[:90])
    check(len(before) == 1 and len(warned) == 1 and 'Give runin the same layers' in warned[0]['text'], 'and the summary warns with the remedy (the check of tools/summary/twod_checks.py)')

    print('300 m from the origin, in a case that asks for 6 digits')
    status, before, warned = make(a.work / 'far', a.build, both=True, at=300.0)
    flat = a.work / 'far' / 'squashedFaces.csv'
    check(status.startswith('PASS') and flat.exists() and len(flat.read_text().splitlines()) == 1,
          'the mesh passes, and none of its faces is squashed to a line (%s)' % status[:90])


if __name__ == '__main__':
    main()
    print('%d checks failed' % len(FAILED) if FAILED else 'all checks passed')
    sys.exit(1 if FAILED else 0)
