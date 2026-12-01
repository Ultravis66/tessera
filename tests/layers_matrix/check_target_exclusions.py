#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Exercise global counts, regex exclusions and explicit patch-count overrides on a small plate.

Run on each supported Foundation build. Supply a fresh --out directory.
"""
import argparse
import filecmp
import fcntl
import json
import os
from pathlib import Path
import subprocess

from production import REPO, dumps, load, stage


def settings(mode, path):
    mesh = load(path)
    mesh['localRefinement']['plate']['cellSize'] = 0.01
    first = 0.004 / sum(1.25**k for k in range(5))
    plate = {'maxFirstLayerThickness': first, 'thicknessRatio': 1.25}
    # The core names internal feature patches plate_3, runin_2, etc.
    # foamdict.dumps quotes regex list elements itself; quoted dictionary keys are explicit.
    patches = {f'"{name}.*"': {'nLayers': 0} for name in ('runin', 'outlet', 'top', 'inlet', 'front')}
    patches['"plat.*"'] = plate
    bl = {'boundaryLayerArchitecture': 'constraintPlanner', 'layerCellRows': 4,
          'nLayers': 5, 'excludedPatches': ['pla.*'], 'patchBoundaryLayers': patches}
    if mode != 'control':
        bl['targetLayerThickness'] = 0.003
        plate['targetLayerThickness'] = 0.004
    if mode == 'explicit-count':
        plate['nLayers'] = 5
    mesh['boundaryLayers'] = bl
    path.write_text(dumps(mesh))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for key in ('build', 'out', 'lock'):
        ap.add_argument('--' + key, type=Path, required=True)
    ap.add_argument('--cpus', default='0-30:2')
    ap.add_argument('--threads', type=int, default=16)
    args = ap.parse_args()
    args.out.mkdir(exist_ok=False, parents=True)
    template = REPO / 'tests/regression/cases/flat_plate_offset_layers'
    env = dict(os.environ, OMP_PLACES='cores', OMP_PROC_BIND='spread',
               OPENBLAS_NUM_THREADS='1', EXTENDED='1', LAYER_REPORT='1')
    results = {}
    for mode in ('control', 'excluded-target', 'explicit-count'):
        case = args.out / mode
        stage(case, template, 'plate', 'constraintPlanner', 'off')
        settings(mode, case / 'system/meshDict')
        with args.lock.open('a') as lock, (case / 'driver.log').open('w') as out:
            fcntl.flock(lock, fcntl.LOCK_EX)
            subprocess.run(['taskset', '-c', args.cpus, str(REPO / 'tests/tools/run_mesher.sh'),
                            str(case.resolve()), str(args.build.resolve()), str(args.threads), '10', '2'],
                           env=env, stdout=out, stderr=subprocess.STDOUT)
        log = (case / 'log.cartesianMesh').read_text(errors='replace')
        native = case / 'log.checkMesh'
        results[mode] = {'meshOK': native.is_file() and 'Mesh OK' in native.read_text(),
                         'physicalTargetApplied': 'target hairs within' in log,
                         'status': (case / 'STATUS').read_text().strip()}
    control = args.out / 'control/constant/polyMesh'
    excluded = args.out / 'excluded-target/constant/polyMesh'
    identical = all((control / field).is_file() and (excluded / field).is_file() and
                    filecmp.cmp(control / field, excluded / field, shallow=False)
                    for field in ('points', 'faces', 'owner', 'neighbour', 'boundary'))
    # A pre-existing, unsplit sheet on the excluded wall is permitted.
    # A positive target must have no effect there until nLayers is set explicitly.
    passed = (all(r['meshOK'] for r in results.values()) and identical and
              not results['control']['physicalTargetApplied'] and
              not results['excluded-target']['physicalTargetApplied'] and
              results['explicit-count']['physicalTargetApplied'] and
              results['explicit-count']['status'].startswith('PASS '))
    report = dict(cases=results, excludedMeshIdentical=identical, passed=passed)
    (args.out / 'result.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2))
    return 0 if passed else 1


if __name__ == '__main__':
    raise SystemExit(main())
