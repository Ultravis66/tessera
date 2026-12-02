#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Exercise the acceptance policy on analytic surfaces and written polyMesh fixtures."""
import math
from pathlib import Path
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tools/summary'))
from boundary_acceptance import evaluate


HEADER = 'FoamFile\n{\n    format ascii;\n}\n'


def point_line(point):
    return '(' + ' '.join(map(str, point)) + ')'


def write_surface(case, names, points, faces):
    regions = ' '.join(f'{name} wall' for name in names)
    vertices = ''.join(map(point_line, points))
    triangles = ''.join(f'({point_line(ids)} {region})' for ids, region in faces)
    (case / 'walls.fms').write_text(
        f'{len(names)}({regions})\n{len(points)}({vertices})\n{len(faces)}({triangles})\n')


def write_mesh(case, points, internal, patches):
    mesh = case / 'constant/polyMesh'
    mesh.mkdir(parents=True, exist_ok=True)
    faces = [(ids, owner) for ids, owner, _ in internal]
    boundary = []
    for name, patch_faces in patches.items():
        boundary.append(f'{name} {{ type wall; nFaces {len(patch_faces)}; startFace {len(faces)}; }}')
        faces.extend(patch_faces)
    lists = {
        'points': list(map(point_line, points)),
        'faces': [f'{len(ids)}{point_line(ids)}' for ids, _ in faces],
        'owner': [str(owner) for _, owner in faces],
        'neighbour': [str(neighbour) for _, _, neighbour in internal],
        'boundary': boundary,
    }
    for name, entries in lists.items():
        body = '\n'.join(entries)
        (mesh / name).write_text(HEADER + f'{len(entries)}\n(\n{body}\n)\n')


def tetrahedron(ids):
    a, b, c, d = ids
    return [(a, c, b), (a, b, d), (a, d, c), (b, c, d)]


def check_topology(case):
    first = tetrahedron((0, 1, 2, 3))
    second = tetrahedron((4, 5, 6, 7))
    points = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1),
              (3, 0, 0), (4, 0, 0), (3, -1, 0), (3, 0, -1)]
    (case / 'system/meshDict').write_text('surfaceFile "walls.fms";\n')

    # Each intended shell spans both patches. The point-only contact leaves
    # two edge-connected shells, while the shared edge joins the shells.
    write_surface(case, ('side', 'cap'), points,
                  [(face, min(i, 1)) for shell in (first, second) for i, face in enumerate(shell)])
    for ids, count, nonmanifold in (((4, 5, 6, 7), 2, 0), ((0, 5, 6, 7), 2, 0),
                                   ((0, 1, 6, 7), 1, 1)):
        other = tetrahedron(ids)
        patches = {'side': [(first[0], 0), (other[0], 1)],
                   'cap': [(face, 0) for face in first[1:]] + [(face, 1) for face in other[1:]]}
        write_mesh(case, points, [], patches)
        report = evaluate(case, {'connectivity': True})
        topology = report['topology']['wholeBoundary']
        assert topology['reference']['count'] == 2, report
        assert topology['mesh']['count'] == count, report
        assert topology['mesh']['nonManifoldEdges'] == nonmanifold, report
        assert report['passed'] == (count == 2), report

    # Reassign one face across a named seam while keeping both shells closed.
    write_mesh(case, points, [], {'side': [(first[0], 0)],
                                  'cap': [(f, 0) for f in first[1:]] + [(f, 1) for f in second]})
    assert not evaluate(case, {'connectivity': True})['passed']
    assert evaluate(case, {'connectivity': True, 'includePatchConnectivity': False})['passed']

    write_surface(case, ('wall',), points[:4], [(face, 0) for face in first])
    for other_faces, count, open_edges in ((second, 2, 0), ([], 1, 3)):
        kept = first if other_faces else first[:-1]
        write_mesh(case, points, [],
                   {'wall': [(face, 0) for face in kept] + [(face, 1) for face in other_faces]})
        report = evaluate(case, {'connectivity': True})
        topology = report['topology']['wholeBoundary']
        assert topology['mesh']['count'] == count, report
        assert topology['mesh']['openEdges'] == open_edges, report
        assert not report['passed'] and report['failures'], report


LANES = ([(0, 0), (3, 0), (0, 1)], [(8, 0), (9, 0), (8, 1)])


def write_lanes(case, intervals):
    points = []
    internal = []
    patches = {'blade': [], 'shroud': [], 'sides': []}
    next_cell = 0
    for lane, levels in zip(LANES, intervals):
        caps = {}
        for span in levels:
            for height in span:
                if height not in caps:
                    start = len(points)
                    caps[height] = tuple(range(start, start + 3))
                    points.extend((x, y, height) for x, y in lane)
        for i, (low, high) in enumerate(levels):
            cell = next_cell
            next_cell += 1
            base, cap = caps[low], caps[high]
            if i == 0:
                patches['blade'].append((base[::-1], cell))
            elif low != levels[i-1][1]:
                patches['sides'].append((base[::-1], cell))
            if i == len(levels) - 1:
                patches['shroud'].append((cap, cell))
            elif high == levels[i+1][0]:
                internal.append((cap, cell, next_cell))
            else:
                patches['sides'].append((cap, cell))
            for a, b in ((0, 1), (1, 2), (2, 0)):
                patches['sides'].append(((base[a], base[b], cap[b], cap[a]), cell))
    write_mesh(case, points, internal, patches)


def check_gaps(case):
    (case / 'system/meshDict').write_text(
        'surfaceFile "walls.fms";\n'
        'renameBoundary { defaultName shroud; newPatchNames { "ti[p]" { newName blade; } } }\n')
    points = [(x, y, z) for lane in LANES for z in (0, 1) for x, y in lane]
    write_surface(case, ('tip', 'casing'), points,
                  [(tuple(range(i, i + 3)), i // 3 % 2) for i in range(0, len(points), 3)])

    def check(passed, area, **thresholds):
        report = evaluate(case, {'gaps': [{'source': 'tip', 'opposing': 'casing', **thresholds}]})
        gap, = report['gaps']
        assert gap['meshPatches'] == ['blade', 'shroud'], report
        assert math.isclose(gap['passingAreaPct'], area, abs_tol=1e-9), report
        assert report['passed'] == passed and bool(report['failures']) != passed, report
        return gap

    open_gap = [(0., .5), (.5, 1.)]
    blocked_gap = [(0., .4), (.6, 1.)]
    narrow_gap = [(.375, .5), (.5, .625)]
    write_lanes(case, [open_gap, open_gap])
    check(True, 100., minCells=2)
    check(False, 0., minCells=3)
    write_lanes(case, [blocked_gap, blocked_gap])
    gap = check(False, 0.)
    assert gap['matchedAreaPct'] == 100., gap
    assert gap['fluidCells']['indeterminateAreaPct'] == {'interveningBoundary': 100.}, gap

    # The fully wide lane represents three quarters of the input surface.
    write_lanes(case, [open_gap, narrow_gap])
    check(False, 75.)
    check(True, 75., minCells=2, minAreaPct=75.)
    check(False, 75., minCells=2, minAreaPct=76.)
    check(True, 100., minCells=2, minWidthRatio=.2)

    # Width and cell count must pass on the same lines.
    write_lanes(case, [[(0., 1.)], narrow_gap])
    check(False, 0., minCells=2, minAreaPct=25.)


def main():
    with tempfile.TemporaryDirectory() as tmp:
        case = Path(tmp)
        (case / 'system').mkdir()
        check_topology(case)
        check_gaps(case)
    print('Passed boundary acceptance topology, gap width, connected cells and patch renames')


if __name__ == '__main__':
    main()
