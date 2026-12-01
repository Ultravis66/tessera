#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Record a temperature cut and a solid patch in a tiny conjugate heat transfer run."""

import argparse
import os
import sys
import time
from pathlib import Path

import numpy as np
from vtk.util.numpy_support import vtk_to_numpy

REPO = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(REPO / 'tools' / 'solver'), str(REPO / 'tools' / 'post')]
import run as R  # noqa: E402
import scenes as SC  # noqa: E402
import setup as S  # noqa: E402

FACES = [(0, 4, 7, 3), (1, 2, 6, 5), (0, 1, 5, 4), (3, 7, 6, 2), (0, 3, 2, 1), (4, 5, 6, 7)]


def column(case, region, endpoints, nx):
    """Write a structured polyMesh with matching faces on the fluid/solid interface."""
    location = 'constant/' + (region + '/' if region else '') + 'polyMesh'
    folder = case / location
    folder.mkdir(parents=True)
    coord = np.linspace(0, 0.004, 5)
    points = ['(%g %g %g)' % (x, y, z) for x in np.linspace(*endpoints, nx + 1) for y in coord for z in coord]
    shared = 'solid_to_region0_interface' if region else 'region0_to_solid_interface'
    pairs = 'neighbourRegion region0; neighbourPatch region0_to_solid_interface;' if region else \
        'neighbourRegion solid; neighbourPatch solid_to_region0_interface;'
    side_names = (['far', shared] if region else [shared, 'far']) + ['sides'] * 4
    outer = {k: [] for k in side_names}
    pending, internal = {}, []
    for i, j, k in np.ndindex(nx, 4, 4):
        cell = (i * 4 + j) * 4 + k
        vertices = [((i + a) * 5 + j + b) * 5 + k + c
                    for a, b, c in [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]]
        outside = [i == 0, i == nx - 1, j == 0, j == 3, k == 0, k == 3]
        for face, edge, side in zip(FACES, outside, side_names):
            polygon = tuple(vertices[q] for q in face)
            if edge:
                outer[side].append((cell, polygon))
                continue
            key = tuple(sorted(polygon))
            if key in pending:
                owner, ordered = pending.pop(key)
                internal.append((owner, cell, ordered))
            else:
                pending[key] = (cell, polygon)
    assert not pending
    internal.sort()
    owners, neighbours, faces = [list(seq) for seq in zip(*internal)]
    boundary = []
    for name, group in outer.items():
        kind = 'type mappedWall; ' + pairs if name == shared else 'type wall;'
        boundary.append(f'{name} {{ {kind} nFaces {len(group)}; startFace {len(faces)}; }}')
        owners.extend(i for i, _ in group)
        faces.extend(f for _, f in group)

    def write(name, cls, rows):
        header = 'FoamFile { version 2.0; format ascii; class %s; location "%s"; object %s; }\n' % (cls, location, name)
        (folder / name).write_text(header + str(len(rows)) + '\n(\n' + '\n'.join(map(str, rows)) + '\n)\n')

    write('points', 'vectorField', points)
    write('faces', 'faceList', ['4(%d %d %d %d)' % f for f in faces])
    write('owner', 'labelList', owners)
    write('neighbour', 'labelList', neighbours)
    write('boundary', 'polyBoundaryMesh', boundary)


def run(case, version):
    os.environ['MESHER_OPENFOAM_VERSION'] = version
    column(case, None, (0, 0.020), 24)
    column(case, 'solid', (-0.060, 0), 32)
    (case / 'system').mkdir()
    (case / 'system' / 'meshDict').write_text('FoamFile { format ascii; class dictionary; object meshDict; }\nmaxCellSize 0.001;\n')
    m = S.load(case)
    settings = {'physics.flow': 'compressible', 'physics.fluid': 'water', 'physics.densityLaw': 'constant',
                'physics.time': 'transient', 'physics.turbulence': 'laminar', 'initial.T': 300, 'solids.solid.T': 350,
                'boundaries.far.motion': 'slip', 'boundaries.sides.motion': 'slip',
                'run.cores': 1, 'run.endTime': 0.6, 'run.deltaT': 0.01, 'run.writeInterval': 0.3,
                'run.adjustTimeStep': False, 'run.keepLast': 0}
    for key, value in settings.items():
        m = S.set_value(case, m, key, value)
    cut = {'kind': 'slice', 'field': 'T', 'origin': [0, 0.002, 0.002], 'normal': [0, 0, 1]}
    patch = {'kind': 'patches', 'field': 'T', 'patches': ['solid:far']}
    m = S.set_scene(case, m, 'temperature', {'every': 'steps', 'steps': 10, 'layers': [cut, patch]})
    funcs = S.scene_functions(S.Ctx(case, m))
    assert set(funcs) == {'scene_temperature_1', 'scene_temperature_1_solid', 'scene_temperature_2_solid'}
    assert funcs['scene_temperature_1_solid']['region'] == funcs['scene_temperature_2_solid']['region'] == 'solid'
    S.write(case, m)
    assert SC.estimate(case, m, m['scenes']['temperature'], '0') > 0
    R.start(case, m, '/opt/openfoam%s/etc/bashrc' % version, fresh=True)
    deadline = time.monotonic() + 120
    while R.running(case) and time.monotonic() < deadline:
        time.sleep(0.5)
    status = R.status(case)
    assert status['state'] == 'FINISHED', status
    times = SC.scene_times(case, m, 'temperature')
    assert [float(t) for t in times] == [0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6], times
    assert SC.scene_times(case, m, 'temperature', settled=True) == times[:-1]
    assert len(SC.scene_times(case, m, 'temperature')) > len(status['times'])
    for t in times:
        surface = SC.layer_surface(case, m, 'temperature', 1, t)
        x = vtk_to_numpy(surface.GetPoints().GetData())[:, 0]
        values = vtk_to_numpy(surface.GetPointData().GetArray('T'))
        wall = SC.layer_surface(case, m, 'temperature', 2, t)
        wall_values = vtk_to_numpy(wall.GetPointData().GetArray('T'))
        assert min(x) < -0.05 and max(x) > 0.019 and np.all(np.isfinite(values))
        assert min(values[x > 0]) < 301 and max(values[x < 0]) > 349
        assert wall.GetNumberOfCells() == 16 and min(wall_values) > 349
        assert all(p['parts'] and 'error' not in p for p in SC.frame(case, m, 'temperature', t)['layers'])
    print('OpenFOAM %s: %d samples across water and steel, a solid patch at 350 K, and the last sample reserved during the run'
          % (version, len(times)))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--version', choices=['13', '14', 'both'], default='both')
    parser.add_argument('--work', type=Path, required=True)
    args = parser.parse_args()
    for version in ('13', '14') if args.version == 'both' else (args.version,):
        run(args.work.resolve() / ('cht_of' + version), version)
