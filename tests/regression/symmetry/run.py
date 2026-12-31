#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check renamed intersecting symmetry planes, and two planes merged into one patch, on a tilted duct."""
import argparse
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / 'tools/summary'))
from boundary_audit import load_surface, read_mesh  # noqa: E402


def verify_planes(case):
    names, vertices, triangles, regions = load_surface(case / 'shape.fms')
    points, offsets, ids, patches = read_mesh(case)
    patch_range = {name: (start, count) for name, start, count in patches}
    rim = []
    for src, dst in [('obliqueA', 'first'), ('obliqueB', 'second')]:
        a, b, c = vertices[triangles[regions == names.index(src)][0]]
        normal = np.cross(b - a, c - a)
        start, count = patch_range[dst]
        vertices_on_patch = np.unique(ids[offsets[start]:offsets[start + count]])
        error = np.max(np.abs((points[vertices_on_patch] - a) @ normal)) / np.linalg.norm(normal)
        if error > 1e-12:
            raise RuntimeError(f'{dst} is {error:g} m from its input plane')
        rim.append(vertices_on_patch)
    if len(np.intersect1d(*rim)) < 2:
        raise RuntimeError('the two named planes lost their common edge')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--build', required=True, type=Path)
    parser.add_argument('--work', required=True, type=Path)
    args = parser.parse_args()
    args.work.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix='symmetry-', dir=args.work)).resolve()
    for mode in ('regular', 'quality-disabled', 'two-planes-in-one-patch'):
        case = work / mode
        shutil.copytree(HERE.parent / 'cases/sBendOctree/system', case / 'system')
        shutil.copyfile(HERE / 'oblique.fms', case / 'shape.fms')
        second = 'first' if mode == 'two-planes-in-one-patch' else 'second'
        enabled = 'false' if mode == 'quality-disabled' else 'true'
        (case / 'system/meshDict').write_text(f'''FoamFile
{{
    version 2.0;
    format ascii;
    class dictionary;
    object meshDict;
}}
surfaceFile "shape.fms";
maxCellSize 0.12;
cutCell {{ enabled true; }}
meshQuality {{ enabled {enabled}; }}
renameBoundary
{{
    newPatchNames
    {{
        obliqueA {{ newName first; type symmetryPlane; }}
        obliqueB {{ newName {second}; type symmetryPlane; }}
    }}
}}
''')
        with (case / 'runner.log').open('w') as log:
            result = subprocess.run([ROOT / 'tests/tools/run_mesher.sh', case, args.build.resolve(),
                                     '16', '5', '2'], stdout=log, stderr=subprocess.STDOUT)
        if mode == 'two-planes-in-one-patch':
            # two planes in one patch: not a symmetryPlane, so written with the general type
            boundary = (case / 'constant/polyMesh/boundary').read_text() if not result.returncode else ''
            kind = boundary.split('first', 1)[-1].split('type', 1)[-1].split(';')[0].strip()
            if kind != 'symmetry' or 'lies in more than one plane' not in (case / 'log.cartesianMesh').read_text():
                raise RuntimeError(f'the patch of two planes did not come out as symmetry in {case}')
        else:
            if result.returncode:
                raise RuntimeError(f'{case}: {(case / "STATUS").read_text().strip()}')
            verify_planes(case)
        print(mode, 'OK', case, flush=True)


if __name__ == '__main__':
    main()
