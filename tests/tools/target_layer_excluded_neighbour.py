#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check that an excluded coplanar wall cannot change the height or grading on its targeted neighbour.

Prepare two cases, run each with CFMESH_ROWS_DEBUG=<case>/macro-hairs.tsv, then check.
"""
import argparse
import json
from pathlib import Path
import shutil

import numpy as np

from target_layer_seam import dumps, surface, wall_columns, write

HEIGHT = 0.001
FIRST = 0.00012


def prepare(root, architecture):
    template = Path(__file__).resolve().parents[2] / 'tests/regression/cases/flat_plate_offset_layers/system'
    for name, cap, ratio in [('control', 0.001, 1.5), ('tight-excluded', 0.000005, 1.01)]:
        case = root / name
        (case / 'constant').mkdir(parents=True)
        shutil.copytree(template, case / 'system')
        assert not write(surface(False), case / 'constant/geometry.fms')['openEdges']
        # wallA inherits N=4 but is excluded. Both inputs describe identical
        # split layers on wallB. One row keeps ordinary, excluded-only hairs
        # on their original sheet so this tests the specific seam contract.
        settings = {'surfaceFile': 'constant/geometry.fms', 'maxCellSize': 0.004,
                    'cutCell': {'enabled': False},
                    'boundaryLayers': {'boundaryLayerArchitecture': architecture,
                        'nLayers': 4, 'layerCellRows': 1, 'excludedPatches': ['wallA'],
                        'patchBoundaryLayers': {
                            **{patch: {'nLayers': 0} for patch in ('top', 'left', 'right', 'front', 'back')},
                            'wallA': {'maxFirstLayerThickness': cap, 'thicknessRatio': ratio},
                            'wallB': {'nLayers': 4, 'targetLayerThickness': HEIGHT,
                                      'maxFirstLayerThickness': FIRST}}}}
        (case / 'system/meshDict').write_text(dumps(settings))


def check(root):
    columns = []
    report = {}
    for name in ('control', 'tight-excluded'):
        case = root / name
        assert 'Mesh OK' in (case / 'log.checkMesh').read_text(), case
        data = np.genfromtxt(case / 'macro-hairs.tsv', names=True)
        on_seam = (np.abs(data['x']) < 1e-7) & (np.abs(data['y']) < 1e-7)
        interior = (data['z'] > 0.008) & (data['z'] < 0.032) & (data['usable'] == 1)
        # At a seam vertex the macro topology can also have a distinct hair
        # belonging exclusively to the excluded sheet. Match the requested
        # physical-height hair independently at each interior seam station.
        selected = data[on_seam & interior]
        stations = np.unique(np.round(selected['z'], 7))
        assert len(stations) >= 2, (case, stations)
        for z in stations:
            group = selected[np.isclose(selected['z'], z, atol=1e-7, rtol=0)]
            assert np.any(np.isclose(group['asked'], HEIGHT, rtol=1e-5)), (case, z, group['asked'])
        cols = wall_columns(case, 'wallA', 'wallB', 4)
        assert len(cols) >= 2 and all(len(c['stepLengths']) >= 1 for c in cols), (case, cols)
        columns.append(cols)
        report[name] = {'macroSeamStations': len(stations), 'columns': cols}
    control, tight = columns
    assert len(control) == len(tight)
    for a, b in zip(control, tight):
        assert abs(a['z'] - b['z']) < 1e-7, (a, b)
        u, v = np.asarray(a['normalDepths']), np.asarray(b['normalDepths'])
        assert u.shape == v.shape and np.allclose(u, v, rtol=1e-4, atol=2e-8), (a, b)
        # Reject an accidentally identical but unlayered/background column.
        assert 0.1 * FIRST < a['stepLengths'][0] < 1.05 * FIRST, a
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('operation', choices=('prepare', 'check'))
    ap.add_argument('root', type=Path)
    ap.add_argument('--architecture', choices=('legacyEnhanced', 'constraintPlanner'), default='constraintPlanner')
    args = ap.parse_args()
    if args.operation == 'prepare':
        prepare(args.root, args.architecture)
    else:
        check(args.root)
