#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Run three supplied production geometries through every requested layer/cut combination.

Use the same case inputs for both OpenFOAM versions. Supply each geometry as a
case directory. This driver changes the method and cut switch, keeps dimensions,
refinement and layer requests, and declares the seven physical Rotor 37 walls.
Use a fresh output directory for every build and input set.
"""
import argparse
import fcntl
import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / 'tools/schema'))
from foamdict import load, dumps
from routing import classify_route

METHODS = ('offsetLayers', 'constraintPlanner', 'legacyEnhanced')
ROTOR_WALLS = ('hub', 'shroud', 'blade_1', 'blade_2', 'blade_3', 'blade_4', 'blade_tip')


LAYERED_WALLS = {
    'wing': ('upper', 'lower', 'tip'),
    'rotor': ('hub', 'shroud', 'blade_1', 'blade_2', 'blade_3', 'blade_4'),
    'propeller': ('rotor',),
}


def stage(case, source, shape, method, cut):
    if case.exists():
        raise RuntimeError(f'Incomplete run at {case}. Preserve its logs before retrying in a fresh output directory.')
    case.mkdir(parents=True)
    shutil.copytree(source / 'system', case / 'system')
    shutil.copytree(source / 'constant', case / 'constant', ignore=shutil.ignore_patterns('polyMesh', 'fvMesh'))
    for file in source.iterdir():
        if file.is_file() and file.suffix.lower() in ('.fms', '.stl', '.obj', '.vtk'):
            shutil.copy2(file, case / file.name)
    path = case / 'system/meshDict'
    settings = load(path)
    settings.setdefault('cutCell', {})['enabled'] = cut == 'on'
    settings['boundaryLayers']['boundaryLayerArchitecture'] = method
    if shape == 'rotor':
        names = settings['renameBoundary']['newPatchNames']
        for name in ROTOR_WALLS:
            names.setdefault(name, {'newName': name})['type'] = 'wall'
    path.write_text(dumps(settings))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ('rotor', 'wing', 'propeller', 'build', 'out', 'lock'):
        ap.add_argument('--' + name, type=Path, required=True)
    ap.add_argument('--cpus', default='0-30:2', help='Linux CPU list, one logical CPU per physical core')
    ap.add_argument('--threads', type=int, default=16)
    ap.add_argument('--timeout', type=int, default=15, help='Per-mesh wall limit in minutes')
    ap.add_argument('--stall', type=int, default=3, help='Log inactivity limit in minutes')
    opts = ap.parse_args()
    if min(opts.threads, opts.timeout, opts.stall) < 1:
        ap.error('Thread count and time limits must be positive')
    opts.out.mkdir(parents=True, exist_ok=False)
    failures = 0
    with (opts.build / 'lib/libmeshLibrary.so').open('rb') as library:
        library_hash = hashlib.sha256(library.read()).hexdigest()
    env = dict(os.environ, OMP_PLACES='cores', OMP_PROC_BIND='spread', OPENBLAS_NUM_THREADS='1')
    for method in METHODS:
        for shape in ('wing', 'propeller', 'rotor'):
            for cut in ('on', 'off'):
                case = opts.out / shape / f'{method}-{cut}'
                with opts.lock.open('a') as lock:
                    fcntl.flock(lock, fcntl.LOCK_EX)
                    stage(case, getattr(opts, shape), shape, method, cut)
                    print('START', case, flush=True)
                    cmd = ['taskset', '-c', opts.cpus, str(REPO / 'tests/tools/run_mesher.sh'),
                           str(case.resolve()), str(opts.build.resolve()), str(opts.threads), str(opts.timeout), str(opts.stall)]
                    with (case / 'matrix-runner.log').open('w') as log:
                        run = subprocess.run(cmd, env=env, stdout=log, stderr=subprocess.STDOUT)
                    status_file = case / 'STATUS'
                    status = status_file.read_text().strip() if status_file.is_file() else 'RUNNER ERROR'
                    mesh_log = case / 'log.cartesianMesh'
                    route = classify_route(mesh_log.read_text(errors='replace') if mesh_log.exists() else '')
                    expected_core = 'cut' if cut == 'on' or method == 'offsetLayers' else 'snapped'
                    verified = route['coreRoute'] == expected_core and route['layerRoute'] == method
                    summary_file = case / 'run_summary.json'
                    summary = json.loads(summary_file.read_text()) if summary_file.exists() else {}
                    reports = summary.get('layerReport', {})
                    missing_layers = [name for name in LAYERED_WALLS[shape]
                                      if reports.get(name, {}).get('areaWithLayersPct', 0) <= 0]
                    failures += bool(run.returncode or not verified or missing_layers)
                    result = dict(shape=shape, method=method, cutRequested=cut, threads=opts.threads,
                                  source=str(getattr(opts, shape).resolve()), build=str(opts.build.resolve()),
                                  returncode=run.returncode, status=status, librarySha256=library_hash,
                                  route=route, routeVerified=verified,
                                  missingMeasuredLayers=missing_layers,
                                  cutForced=(cut == 'off' and route['coreRoute'] == 'cut'))
                    (case / 'matrix-result.json').write_text(json.dumps(result, indent=2)+'\n')
                    print('END', case, status, flush=True)
    return bool(failures)


if __name__ == '__main__':
    sys.exit(main())
