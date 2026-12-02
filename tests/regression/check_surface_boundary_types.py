#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check boundary types from STL and FMS through snapped and cut-cell meshing."""
import argparse
from pathlib import Path
import re
import shutil
import subprocess
import tempfile


HERE = Path(__file__).resolve().parent
SYSTEM = HERE / 'cases/box_sharp_edges/system'
RUNNER = HERE.parent / 'tools/run_mesher.sh'

POINTS = ((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0),
          (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1))
PATCHES = (
    ('bottom', (0, 0, -1), (0, 3, 2, 1)),
    ('top', (0, 0, 1), (4, 5, 6, 7)),
    ('empty', (0, -1, 0), (0, 1, 5, 4)),
    ('east', (1, 0, 0), (1, 2, 6, 5)),
    ('north', (0, 1, 0), (2, 3, 7, 6)),
    ('west', (-1, 0, 0), (3, 0, 4, 7)),
)


def numbers(values):
    return ' '.join(map(str, values))


def triangles(quad):
    a, b, c, d = quad
    return ((a, b, c), (a, c, d))


def write_stl(path):
    lines = []
    for name, normal, quad in PATCHES:
        lines.append(f'solid {name}')
        for triangle in triangles(quad):
            lines.extend((f'facet normal {numbers(normal)}', 'outer loop'))
            lines.extend(f'vertex {numbers(POINTS[vertex])}' for vertex in triangle)
            lines.extend(('endloop', 'endfacet'))
        lines.append(f'endsolid {name}')
    path.write_text('\n'.join(lines) + '\n')


def write_fms(path):
    lines = [f'{len(PATCHES)}(']
    for name, _, _ in PATCHES:
        lines.extend((name, 'empty' if name == 'bottom' else 'patch'))
    lines.extend((')', f'{len(POINTS)}('))
    lines.extend(f'({numbers(point)})' for point in POINTS)
    lines.extend((')', f'{2 * len(PATCHES)}('))
    for region, (_, _, quad) in enumerate(PATCHES):
        lines.extend(f'(({numbers(triangle)}) {region})' for triangle in triangles(quad))
    # FMS adds feature edges and point, face, and feature-edge subsets.
    lines.extend((')', '0()', '0()', '0()', '0()'))
    path.write_text('\n'.join(lines) + '\n')


def patch_types(path):
    patches = {}
    for patch in re.finditer(r'(\w+)\s*\{([^{}]*)\}', path.read_text()):
        name, body = patch.groups()
        faces = re.search(r'\bnFaces\s+(\d+);', body)
        if faces:
            kind = re.search(r'\btype\s+(\w+);', body)
            if not kind or int(faces[1]) == 0:
                raise RuntimeError(f'{path}: patch {name} has no type or faces')
            patches[name] = kind[1]
    return patches


def run_case(case, build, fmt, cut):
    shutil.copytree(SYSTEM, case / 'system')
    surface = f'cube.{fmt}'
    if fmt == 'fms':
        write_fms(case / surface)
    else:
        write_stl(case / surface)
    (case / 'system/meshDict').write_text(
        'FoamFile { version 2.0; format ascii; class dictionary; object meshDict; }\n'
        f'surfaceFile "{surface}";\nmaxCellSize 0.25;\n'
        f'cutCell {{ enabled {str(cut).lower()}; }}\n'
    )
    with (case / 'runner.log').open('w') as log:
        result = subprocess.run([RUNNER, case, build, '16', '2', '1'],
                                stdout=log, stderr=subprocess.STDOUT)
    if result.returncode not in (0, 1):
        raise RuntimeError(f'{case}: mesher failed, see runner.log and log.cartesianMesh')

    mesher = (case / 'log.cartesianMesh').read_text()
    if cut != (' cells cut, ' in mesher):
        raise RuntimeError(f'{case}: requested meshing route did not run')

    expected = dict.fromkeys((name for name, _, _ in PATCHES), 'patch')
    if fmt == 'fms':
        expected['bottom'] = 'empty'
    actual = patch_types(case / 'constant/polyMesh/boundary')
    if actual != expected:
        raise RuntimeError(f'{case}: expected {expected}, found {actual}')
    check = (case / 'log.checkMesh').read_text()
    if fmt == 'stl' and result.returncode != 0:
        raise RuntimeError(f'{case}: ordinary checkMesh failed for the STL cube')
    # Multiple cell layers make the explicit empty face invalid for this cube.
    if fmt == 'fms' and 'number of faces on empty patches' not in check:
        raise RuntimeError(f'{case}: checkMesh missed the deliberately invalid empty face')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--build', required=True, type=Path)
    parser.add_argument('--work', required=True, type=Path)
    args = parser.parse_args()
    args.work.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix='surface-boundary-types-', dir=args.work)).resolve()
    for fmt in ('stl', 'fms'):
        for cut in (False, True):
            case = work / f'{fmt}-{"cut" if cut else "snapped"}'
            run_case(case, args.build.resolve(), fmt, cut)
            print(f'{case.name} OK ({case})', flush=True)


if __name__ == '__main__':
    main()
