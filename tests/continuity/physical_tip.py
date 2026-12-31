# SPDX-License-Identifier: GPL-3.0-or-later
"""Generate or check a short, sharp NACA 0012 wing with layered end walls."""
import argparse
from collections import Counter
from pathlib import Path
import shutil
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
HALF_SPAN = 0.025
TOL = 1.e-11


def geometry():
    sys.path[:0] = [str(ROOT / 'tests/robustness'), str(ROOT / 'tools/validation')]
    from cases import closed_box, extrude
    from geom import naca4

    xy, nose = naca4(n=96, blunt=False)
    xy[0, 1] = 0.
    panels = extrude(xy, -HALF_SPAN, HALF_SPAN, centre=(.3, 0))
    walls = {'upper': [], 'lower': [], 'tip': []}
    for i in range(len(xy)):
        skin = 'upper' if i < nose else 'lower'
        for j, tri in enumerate(panels[4*i:4*i+4]):
            walls[skin if j < 2 else 'tip'].append(np.array(tri)[::-1])
    walls['farfield'] = closed_box((-.5, -.5, -.5), (1.5, .5, .5))

    vertices, rows, edges = {}, [], Counter()
    for region, panels in enumerate(walls.values()):
        for tri in panels:
            a, b, c = tri
            area = np.linalg.norm(np.cross(b-a, c-a))
            if not np.isfinite(area) or area <= 0:
                raise ValueError('degenerate reference triangle')
            v = [vertices.setdefault(tuple(p), len(vertices)) for p in tri]
            rows.append('((%d %d %d) %d)' % (*v, region))
            for i in range(3):
                edges[tuple(sorted((v[i-1], v[i])))] += 1
    if set(edges.values()) != {2}:
        raise ValueError('open or non-manifold reference')
    header = [str(len(walls)), '(']
    for name in walls:
        header += [name, 'patch' if name == 'farfield' else 'wall']
    points = ['(%.17g %.17g %.17g)' % p for p in vertices]
    return '\n'.join(header + [')', str(len(points)), '('] + points
                     + [')', str(len(rows)), '('] + rows + [')'] + ['0()']*4) + '\n'


def generate(case, off):
    surface = geometry()
    src = ROOT / 'tests/regression/cases/naca0012_wing_tip_offset_layers/system'
    case.mkdir(parents=True)
    (case / 'constant').mkdir()
    (case / 'constant/geometry.fms').write_text(surface)
    system = case / 'system'
    system.mkdir()
    for name in ('controlDict', 'fvSchemes', 'fvSolution'):
        shutil.copyfile(src / name, system / name)
    config = (HERE / 'physical_tip.dict').read_text()
    if off:
        config = config.replace('knifeEdgePartFraction 1;', 'knifeEdgePartFraction 0;')
    (system / 'meshDict').write_text(config)


def check(case):
    sys.path.insert(0, str(ROOT / 'tools/summary'))
    from layer_report import Mesh

    mesh = Mesh(case)
    # Both skins must use the same vertex labels, including the two
    # endpoints on the end walls. Coincident vertices alone can hide an
    # open cell or two incompatible subdivisions of the edge.
    line = np.linalg.norm(mesh.P[:, :2] - [1., 0.], axis=1) <= TOL
    stations = np.flatnonzero(line & (np.abs(mesh.P[:, 2]) <= HALF_SPAN + TOL))
    stations = stations[np.argsort(mesh.P[stations, 2])]
    if len(stations) < 2:
        raise SystemExit('no trailing edge')
    z = mesh.P[stations, 2]
    repeated = np.count_nonzero(np.diff(z) <= TOL)
    expected = Counter(tuple(sorted(pair)) for pair in zip(stations, stations[1:]))
    ends = {stations[0], stations[-1]}
    failed = abs(z[0]+HALF_SPAN) > TOL or abs(z[-1]-HALF_SPAN) > TOL or repeated
    print(f'{len(z)} edge points from {z[0]*1000:.9g} to {z[-1]*1000:.9g} mm, '
          f'{repeated} duplicates')
    for name in ('upper', 'lower', 'tip'):
        patch = mesh.patch(name)
        start = patch['start']
        stop = start + patch['n']
        ids = mesh.fIdx[mesh.fOff[start]:mesh.fOff[stop]]
        if not len(ids):
            raise SystemExit(f'empty patch {name}')
        excess = np.max(np.abs(mesh.P[ids, 2])) - HALF_SPAN
        touch = ends.issubset(ids)
        failed |= excess > TOL or not touch
        print(f'{name} extension {max(excess, 0.)*1000:.9g} mm, both ends {touch}')
        if name == 'tip':
            continue
        edges = Counter()
        for face in range(start, stop):
            vertices = mesh.face_points(face)
            for i, v in enumerate(vertices):
                w = vertices[i-1]
                if line[v] and line[w]:
                    edges[tuple(sorted((v, w)))] += 1
        print(f'{name} edge segments {len(edges)}, missing {len(expected-edges)}, '
              f'extra {len(edges-expected)}')
        failed |= edges != expected
    if failed:
        raise SystemExit('physical tip or trailing edge failed')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=('generate', 'check'))
    parser.add_argument('case', type=Path)
    parser.add_argument('--off', action='store_true', help='generate a disabled control')
    args = parser.parse_args()
    if args.action == 'check':
        check(args.case)
    else:
        generate(args.case, args.off)
