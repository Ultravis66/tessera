#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Stage the 3D flat-plate transition or check its written four-row, snapped target mesh."""
import argparse
from pathlib import Path
import shutil
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / 'tools/schema'), str(ROOT / 'tools/summary')]
from foamdict import dumps, load
from layer_plan import geometric
from layer_stack_audit import audit

HEIGHT = 0.004
COUNT = 5
GROWTH = 1.25
FIRST = HEIGHT / sum(geometric(1.0, GROWTH, COUNT))


def stage(case, method, cut, rows, target):
    source = ROOT / 'tests/regression/cases/flat_plate_offset_layers'
    case.mkdir(parents=True, exist_ok=False)
    for name in ('constant', 'system'):
        shutil.copytree(source / name, case / name)
    path = case / 'system/meshDict'
    settings = load(path)
    settings['maxCellSize'] = 0.02
    settings['objectRefinements'] = {
        'fine': dict(type='box', centre=[0.35, 0.005, 0.04], lengthX=0.45,
                     lengthY=0.05, lengthZ=0.12, cellSize=0.0025)}
    settings['localRefinement'] = {'plate': dict(cellSize=0.01, refinementThickness=0.025)}
    settings['cutCell'] = {'enabled': cut}
    layers = dict(boundaryLayerArchitecture=method, layerCellRows=rows,
                  patchBoundaryLayers={'plate': dict(nLayers=COUNT, thicknessRatio=GROWTH,
                                                       maxFirstLayerThickness=FIRST)})
    if target:
        layers['targetLayerThickness'] = HEIGHT
    settings['boundaryLayers'] = layers
    path.write_text(dumps(settings))


def check(case):
    md = load(case / 'system/meshDict')
    layers = md['boundaryLayers']
    cut = str(md.get('cutCell', {}).get('enabled', '')).lower() in ('true', 'on', '1', 'yes')
    if cut or layers.get('layerCellRows') != 4 or layers.get('targetLayerThickness') != HEIGHT:
        raise ValueError('This acceptance check requires the four-row snapped 4 mm target case.')
    if (case / 'STATUS').read_text().split()[0] != 'PASS':
        raise ValueError('The written mesh failed ordinary checkMesh or lost the requested subdivision.')
    result = audit(case, ['plate'], {}, {}, None, None, None)
    # A correct geometric depth on a column with missing layers cannot satisfy the request.
    wall = result['patches']['plate']['usableRequestedStack']
    if wall['countCoverage']['lowerPctOfWholePatch'] < 90:
        raise ValueError('Less than 90% of the wall has all five verified layers')
    for key in ('firstNormalHeight', 'stackNormalHeight'):
        share = wall[key]['within10Pct']['lowerPctOfWholePatch']
        print(f'{key} within 10% on at least {share:.2f}% of the entire wall')
        if share < 90:
            raise ValueError('Less than 90% of the wall has a verified in-tolerance height')
    print('The written four-row plate meets its first-cell and total-height goals.')


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    actions = ap.add_subparsers(dest='action', required=True)
    setup = actions.add_parser('stage', help='create a new scratch case')
    setup.add_argument('case', type=Path)
    setup.add_argument('--method', choices=['constraintPlanner', 'legacyEnhanced'], default='constraintPlanner')
    setup.add_argument('--cut', action='store_true')
    setup.add_argument('--rows', type=int, choices=(1, 4), default=4)
    setup.add_argument('--baseline', action='store_true', help='omit the physical thickness target')
    verify = actions.add_parser('check', help='verify a finished four-row snapped target mesh')
    verify.add_argument('case', type=Path)
    args = ap.parse_args()
    if args.action == 'stage':
        stage(args.case, args.method, args.cut, args.rows, not args.baseline)
    else:
        check(args.case)


if __name__ == '__main__':
    main()

