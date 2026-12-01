#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Prepare a split-wall box or compare the measured split-edge coordinates after two native runs."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

TOOLS = Path(__file__).resolve().parents[2] / 'tools'
sys.path[:0] = [str(TOOLS / 'validation'), str(TOOLS / 'summary'), str(TOOLS / 'schema')]
from foamdict import dumps
from geom import write
from layer_report import Mesh


def surface(reverse):
    # The two parallel rows of bottom triangles meet on the physical x=0 line.
    # Relabel the physical walls and write their triangles in reverse enumeration.
    names = (['wallB', 'wallA'] if reverse else ['wallA', 'wallB'])
    patches = [{'name': n, 'type': 'wall'} for n in ('wallA', 'wallB')]
    patches += [{'name': n, 'type': 'patch'} for n in ('top', 'left', 'right', 'front', 'back')]
    pid = {p['name']: i for i, p in enumerate(patches)}
    points = [(x, y, z) for x in (-.04, 0, .04) for y in (0, .04) for z in (0, .04)]
    tris = []

    def quad(name, a, b, c, d):
        tris.extend([(pid[name], [a, b, c]), (pid[name], [a, c, d])])

    for j in range(2):
        p = 4 * j
        quad(names[j], p, p + 4, p + 5, p + 1)        # bottom, -y
        quad('top', p + 2, p + 3, p + 7, p + 6)     # +y
        quad('front', p, p + 2, p + 6, p + 4)       # -z
        quad('back', p + 1, p + 5, p + 7, p + 3)    # +z
    quad('left', 0, 1, 3, 2)
    quad('right', 8, 10, 11, 9)
    if reverse:
        tris.reverse()
    return (np.asarray(points), np.array([v for _, v in tris]),
            np.array([r for r, _ in tris]), patches)


def prepare(root, case_type, cut, architecture):
    # 4 layers at H=1 mm and h=0.25 mm use equal spacings. The right-hand
    # layer request has a larger target and growth ratio, yielding different
    # first spacings under the old last-incident-face-wins rule.
    for reverse in (False, True):
        case = root / ('reverse' if reverse else 'forward')
        (case / 'constant').mkdir(parents=True)
        (case / 'system').mkdir()
        checks = write(surface(reverse), case / 'constant/geometry.fms')
        assert not any(checks[k] for k in ('openEdges', 'nonManifoldEdges', 'degenerateTriangles', 'duplicateTriangles')), checks
        left = {'nLayers': 4, 'targetLayerThickness': .001}
        right = {'nLayers': 4, 'targetLayerThickness': .004}
        if case_type == 'uncapped':
            left['thicknessRatio'] = 1.1
            right['thicknessRatio'] = 1.7
        else:
            left['maxFirstLayerThickness'] = .00025
            right['maxFirstLayerThickness'] = .00025
        if case_type == 'conventional':
            # The explicit opt-out retains an inferred 4 mm conventional stack.
            right.update(targetLayerThickness=0, thicknessRatio=2.0574531923158754)
        if case_type == 'different-count':
            right['nLayers'] = 6
            right['maxFirstLayerThickness'] = .0001
        # Wall names AND dictionary enumeration change, while the physical
        # left/right requests and all external dimensions stay fixed.
        configs = {'wallA': right if reverse else left, 'wallB': left if reverse else right}
        if reverse:
            configs = dict(reversed(configs.items()))
        md = {'surfaceFile': 'constant/geometry.fms', 'maxCellSize': .004,
              'boundaryLayers': {'boundaryLayerArchitecture': architecture, 'nLayers': 0,
                                 'layerCellRows': 4, 'patchBoundaryLayers': configs},
              'cutCell': {'enabled': cut == 'on'}}
        (case / 'system/meshDict').write_text(dumps(md))
        (case / 'system/controlDict').write_text(
            'FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }\n'
            'application cartesianMesh; startFrom startTime; startTime 0; stopAt endTime; endTime 1;\n'
            'deltaT 1; writeControl timeStep; writeInterval 1; writeFormat binary; writePrecision 15;\n')
    (root / 'experiment.json').write_text(json.dumps({'kind': case_type, 'cutCell': cut, 'architecture': architecture}))


def wall_columns(case, left_name, right_name, count):
    mesh = Mesh(case)
    wall_faces = []
    for name in (left_name, right_name):
        p = mesh.patch(name)
        wall_faces.append(np.arange(p['start'], p['start'] + p['n']))

    def vertices(faces):
        return {int(vertex) for face in faces for vertex in mesh.face_points(face)}

    seam = vertices(wall_faces[0]) & vertices(wall_faces[1])
    # End walls allow morphing in their planes and are not part of this test.
    seam = {v for v in seam if .008 < mesh.P[v, 2] < .032}
    def follow(vertex, f):
        c, inc, pt = mesh.own[f], f, vertex
        chain = [pt]
        # Follow the side requesting the larger count on the mixed-count case.
        for _ in range(count):
            lower = set(mesh.face_points(inc))
            cfaces = mesh.cell_faces(c)
            roofs = [g for g in cfaces if g != inc and lower.isdisjoint(mesh.face_points(g))]
            if len(roofs) != 1:
                break
            roof = roofs[0]
            roof_pts = set(mesh.face_points(roof))
            neighbours = set()
            for side in cfaces:
                loop = list(mesh.face_points(side))
                if pt in loop:
                    j = loop.index(pt)
                    neighbours.update((loop[j - 1], loop[(j + 1) % len(loop)]))
            candidates = neighbours & roof_pts
            if len(candidates) != 1:
                break
            nxt = candidates.pop()
            chain.append(nxt)
            if roof >= mesh.nInt:
                break
            c = mesh.nei[roof] if mesh.own[roof] == c else mesh.own[roof]
            inc, pt = roof, nxt
        return chain

    # A seam hair borders two wall faces on the larger-count side. A
    # transition cell can hide the roof on one path while its neighbour
    # still exposes the exact same connected split edge. Require agreement
    # on every point that can be followed from both incident faces.
    incident = {}
    for face in wall_faces[1]:
        for vertex in set(mesh.face_points(face)) & seam:
            incident.setdefault(vertex, []).append(int(face))
    out = []
    for vertex, faces in incident.items():
        paths = [follow(vertex, face) for face in faces]
        longest = max(paths, key=len)
        if any(path != longest[:len(path)] for path in paths):
            raise AssertionError(f'{case}: conflicting paths for seam vertex {vertex}: {paths}')
        q = mesh.P[longest]
        out.append({'z': float(q[0, 2]), 'positions': q.tolist(),
                    'normalDepths': (q[:, 1] - q[0, 1]).tolist(),
                    'stepLengths': np.linalg.norm(np.diff(q, axis=0), axis=1).tolist()})
    if len(out) < 2:
        raise AssertionError(f'{case}: found only {len(out)} interior seam columns')
    return sorted(out, key=lambda r: r['z'])


def check(root):
    settings = json.loads((root / 'experiment.json').read_text())
    sets = []
    for variant in ('forward', 'reverse'):
        case = root / variant
        status = (case / 'STATUS').read_text().strip()
        if not status.startswith('PASS'):
            raise AssertionError(f'{case}: {status}')
        names = ('wallA', 'wallB') if variant == 'forward' else ('wallB', 'wallA')
        count = 6 if settings['kind'] == 'different-count' else 4
        sets.append(wall_columns(case, *names, count))
    a, b = sets
    assert len(a) == len(b), (len(a), len(b))
    errors = []
    lengths = set()
    for x, y in zip(a, b):
        dx, dy = np.asarray(x['normalDepths']), np.asarray(y['normalDepths'])
        assert abs(x['z'] - y['z']) < 2e-8 and dx.shape == dy.shape, (x, y)
        errors.append(float(np.max(np.abs(dx - dy))))
        lengths.add(len(dx) - 1)
        assert len(dx) == count + 1 and .0005 < dx[-1] < .0045, (x, y)
        for col in (x, y):
            steps = np.asarray(col['stepLengths'])
            assert np.all(steps > 0), col
            if settings['kind'] == 'uncapped':
                assert np.allclose(steps[1:] / steps[:-1], 1.7, rtol=.025), col
            else:
                cap = .0001 if settings['kind'] == 'different-count' else .00025
                assert np.isclose(steps[0], min(cap, sum(steps) / len(steps)), rtol=.025), col
                ratios = steps[1:] / steps[:-1]
                assert np.allclose(ratios, ratios[0], rtol=.025), col
    result = {'settings': settings, 'seamColumns': len(a), 'achievedLayerCounts': sorted(lengths),
              'maxDifferenceAtReversedOrderM': max(errors), 'columns': {'forward': a, 'reverse': b}}
    print(json.dumps(result, indent=2))
    assert max(errors) < 2e-6, result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('operation', choices=['prepare', 'check'])
    parser.add_argument('root', type=Path)
    parser.add_argument('--kind', choices=['two-targets', 'conventional', 'uncapped', 'different-count'], default='two-targets')
    parser.add_argument('--cut', choices=['on', 'off'], default='off')
    parser.add_argument('--architecture', choices=['legacyEnhanced', 'constraintPlanner'], default='legacyEnhanced')
    args = parser.parse_args()
    if args.operation == 'prepare':
        prepare(args.root, args.kind, args.cut, args.architecture)
    else:
        check(args.root)
