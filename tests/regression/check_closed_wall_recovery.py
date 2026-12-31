#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Exercise closed-body recovery through the executable and independently inspect the written wall."""
import argparse
import hashlib
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'tools/summary'))
from boundary_audit import load_surface, polygon_components, read_mesh  # noqa: E402

RUNNER = HERE.parent / 'tools/run_mesher.sh'
HEADER = 'FoamFile { version 2.0; format ascii; class dictionary; object meshDict; }'


def check_oblique_passage(case, points, offsets, labels, first, count):
    from gap_cell_walk import measure_cells
    from gap_clearance import locator

    names, xyz, triangles, regions = load_surface(case / 'fins.fms')
    fins = triangles[regions == names.index('body')]
    vertices = xyz[np.unique(fins)]
    corners = xyz[fins]
    normals = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
    broadest = np.argmax(np.linalg.norm(normals, axis=1))
    normal = normals[broadest] / np.linalg.norm(normals[broadest])
    levels = np.unique(np.round(vertices @ normal, 9))
    if len(levels) != 4 or not np.isclose(levels[2] - levels[1], .035):
        raise RuntimeError('Oblique fixture must enclose a 0.035-wide passage')
    # Offset from symmetry lines to avoid intersecting mesh edges or vertices.
    centre = vertices.mean(axis=0) + .117*(corners[broadest, 1] - corners[broadest, 0])
    endpoints = [centre + (level - centre @ normal)*normal for level in levels[1:3]]
    wall = range(first, first + count)
    trace = measure_cells(case / 'constant/polyMesh', points, offsets, labels,
                          [endpoints[0]], [endpoints[1]], [1.], (wall, wall), 1., locator)
    if trace['connectedLines'] != 1:
        raise RuntimeError(f'No fluid path across the recovered oblique gap: {trace}')


def exercise(root, build, name, *, region='body', tolerance=.035, extra='', refusal=None,
             fixture='recoverable_fins.fms', log_reason=None, size=.1):
    case = root / name
    shutil.copytree(HERE / 'cases/box_sharp_edges/system', case / 'system')
    shutil.copyfile(HERE / 'fixtures' / fixture, case / 'fins.fms')
    (case / 'system/meshDict').write_text(
        f'{HEADER}\nsurfaceFile "fins.fms";\nmaxCellSize {size};\n'
        'cutCell { enabled true; thinPartLevels 0; cutThinParts true; recoverSharpEdges true; '
        f'recoverClosedWall {region}; recoveryMaxDistance {tolerance}; }}\n'
        # (the gap between the fins is not closed first)
        f'narrowGaps {{ maxLevels 0; seal no; }}\n{extra}\n')
    result = subprocess.run([RUNNER, case, build, '16', '5', '2'], capture_output=True, text=True)
    status = (case / 'STATUS').read_text().strip()
    log = (case / 'log.cartesianMesh').read_text()
    if log_reason and log_reason not in log:
        raise RuntimeError(f'{name}: expected diagnostic {log_reason}')
    if refusal:
        if result.returncode != 2 or refusal not in status or (case / 'constant/polyMesh/faces').exists():
            raise RuntimeError(f'{name}: expected clean refusal ({refusal}), got {status}')
    else:
        if result.returncode or 'Retrying closed wall' not in log:
            raise RuntimeError(f'{name}: expected recovery and checkMesh pass, got {status}')
        points, offsets, labels, patches = read_mesh(case)
        wall = 'fins' if name == 'renamed' else 'body'
        _, first, count = next(p for p in patches if p[0] == wall)
        sizes = np.diff(offsets[first:first + count + 1])
        vertices = labels[offsets[first]:offsets[first + count]]
        topo = polygon_components(sizes, vertices)
        if topo != dict(count=2, openEdges=0, nonManifoldEdges=0):
            raise RuntimeError(f'{name}: wrong written wall topology {topo}')
        if name == 'oblique':
            check_oblique_passage(case, points, offsets, labels, first, count)
        else:
            # At this grid phase both recovered planar fins coincide with the source.
            z = points[np.unique(vertices), 2]
            for height in (-.054, -.034, .001, .021):
                if np.min(np.abs(z - height)) > 1e-6:
                    raise RuntimeError(f'{name}: missing wall plane at z={height}')
    print(name, status, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('build', type=Path)
    build = parser.parse_args().build.resolve()
    with tempfile.TemporaryDirectory(prefix='closed-wall-') as tmp:
        root = Path(tmp)
        exercise(root, build, 'recover')
        case = root / 'recover'
        mesh = case / 'constant/polyMesh'
        files = [mesh / f for f in ('points', 'faces', 'owner', 'neighbour', 'boundary')]
        before = [hashlib.sha256(f.read_bytes()).digest() for f in files]
        config = case / 'system/meshDict'
        config.write_text(config.read_text() + 'meshQuality { minRefinementCellSize 0.09; }\n')
        rejected = subprocess.run([RUNNER, case, build, '16', '5', '2'], capture_output=True)
        after = [hashlib.sha256(f.read_bytes()).digest() for f in files]
        if rejected.returncode != 2 or after != before:
            raise RuntimeError('A refused rerun overwrote the previously generated mesh')
        print('refused rerun preserved all five existing mesh files', flush=True)
        exercise(root, build, 'oblique', fixture='oblique_fins.fms')
        exercise(root, build, 'renamed',
                 extra='renameBoundary { newPatchNames { body { newName fins; type wall; } } }')
        exercise(root, build, 'neighbour-wall', fixture='fins_near_wall.fms',
                 refusal='unresolved within the local refinement limits',
                 log_reason='changed the polygons of an unrelated boundary: guard')
        exercise(root, build, 'unknown', region='absent', refusal='Unknown closed wall region')
        exercise(root, build, 'bad-quality', size=.05,
                 extra='meshQuality { maxAcceptableSkewness 0.001; maxRefinementPasses 0; }',
                 refusal='failed layer or mesh quality checks')
        exercise(root, build, 'zero-distance', tolerance=0, refusal='positive recoveryMaxDistance')
        exercise(root, build, 'minimum', extra='meshQuality { minRefinementCellSize 0.09; }',
                 refusal='unresolved within the local refinement limits')
        exercise(root, build, 'merged', extra='renameBoundary { defaultName casing; defaultType wall; }',
                 refusal='separate from unrelated regions')


if __name__ == '__main__':
    main()
