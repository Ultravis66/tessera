#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Stage the five-layer cut Rotor 37 case or verify recovery on its written mesh."""
import argparse
from copy import deepcopy
import lzma
from pathlib import Path
import shutil
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / 'tests/validation/cases'), str(ROOT / 'tools/summary')]
import rotor37
from layer_report import foamdict
from layer_stack_audit import audit
from production import LAYERED_WALLS, ROTOR_WALLS

HEIGHT = sum(5e-5 * 1.3**i for i in range(5))


def stage(case, method):
    case.mkdir(parents=True, exist_ok=False)
    shutil.copytree(ROOT / 'tests/regression/cases/rotor37_coarse/system', case / 'system')
    surfaces = case / 'constant/triSurface'
    surfaces.mkdir(parents=True)
    stl = surfaces / rotor37.STL.stem
    with lzma.open(rotor37.STL, 'rb') as source, stl.open('wb') as dest:
        shutil.copyfileobj(source, dest)
    rotor37.before_mesh(case, {})
    mesh = {'surfaceFile': str(stl.relative_to(case)), **deepcopy(rotor37.BASE_MESH),
            **rotor37.mesh(0.008, layers=True)}
    for name in ROTOR_WALLS:
        mesh['renameBoundary']['newPatchNames'][name] = {'newName': name, 'type': 'wall'}
    layers = mesh['boundaryLayers']
    layers.update(boundaryLayerArchitecture=method, localLayerRepair=True)
    for request in layers['patchBoundaryLayers'].values():
        request['targetLayerThickness'] = HEIGHT
    (case / 'system/meshDict').write_text(foamdict.dumps(mesh))


def check(case):
    if (case / 'STATUS').read_text().split()[0] != 'PASS':
        raise ValueError('The written Rotor mesh must pass ordinary checkMesh with subdivision retained.')
    result = audit(case, LAYERED_WALLS['rotor'])
    selection = result['generation'].get('localRepair')
    if result['generation']['scope'] != 'kept-pass' or not selection:
        raise ValueError('The selected quality pass must have retained the local repair.')
    print(f"Kept pass {result['generation']['keptPass']} selected "
          f"{selection['selectedWallFaces']} of {selection['requestedWallFaces']} requested faces.")
    for patch, report in result['patches'].items():
        wall = report['usableRequestedStack']
        depth = wall['stackNormalHeight']
        if wall['requestedLayerCount'] != 5 or abs(depth['targetMetres'] - HEIGHT) > 1e-12:
            raise ValueError(f'{patch} does not request the five-layer Rotor target.')
        share = depth['within10Pct']['lowerPctOfWholePatch']
        print(f'{patch}: five layers within 10% of target on at least {share:.2f}% of the whole wall')
        if share < 5:
            raise ValueError(f'{patch} verified coverage is below the 5% regression floor.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest='action', required=True)
    setup = actions.add_parser('stage', help='create a new scratch case using the validation geometry')
    setup.add_argument('case', type=Path)
    setup.add_argument('--method', choices=['constraintPlanner', 'legacyEnhanced'], default='constraintPlanner')
    verify = actions.add_parser('check', help='verify the final mesh produced by run_mesher.sh')
    verify.add_argument('case', type=Path)
    args = parser.parse_args()
    if args.action == 'stage':
        stage(args.case, args.method)
    else:
        check(args.case)
