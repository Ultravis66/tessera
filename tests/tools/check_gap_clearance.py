#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify measured, reversed and missing clearance on two parallel patches."""
import math
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tools/summary'))
from gap_clearance import measure

HEADER = 'FoamFile\n{\n    format ascii;\n}\n'
TRIANGLE = [(0, 0), (1, 0), (0, 1)]


def write_points(mesh, lower, upper, shift=0):
    points = [(x, y, lower) for x, y in TRIANGLE]
    points += [(x+shift, y, upper) for x, y in TRIANGLE]
    body = '\n'.join(f'({x} {y} {z})' for x, y, z in points)
    (mesh/'points').write_text(HEADER + f'6\n(\n{body}\n)\n')


def main():
    with tempfile.TemporaryDirectory() as tmp:
        case = Path(tmp)
        (case/'system').mkdir()
        mesh = case/'constant/polyMesh'
        mesh.mkdir(parents=True)
        (case/'system/meshDict').write_text('surfaceFile "walls.fms";\n')
        (case/'walls.fms').write_text(
            '2(tip wall casing wall)\n6((0 0 0)(1 0 0)(0 1 0)(0 0 1)(1 0 1)(0 1 1))\n'
            '2(((0 1 2) 0)((3 4 5) 1))\n')
        (mesh/'faces').write_text(HEADER + '2\n(\n3(0 1 2)\n3(3 4 5)\n)\n')
        (mesh/'boundary').write_text(HEADER +
            '2\n(\nblade { nFaces 1; startFace 0; }\nshroud { nFaces 1; startFace 1; }\n)\n')

        def check():
            return measure(case, 'tip', 'casing', mesh_source='blade', mesh_opposing='shroud')

        write_points(mesh, .2, .8)
        report = check()
        assert math.isclose(report['meshedToReferenceWidth']['p50'], .6, abs_tol=1e-10)
        assert report['matchedAreaPct'] == 100.
        write_points(mesh, .8, .2)
        report = check()
        assert report['invertedOrClosedAreaPct'] == 100.
        assert math.isclose(report['worst']['ratio'], -.6, abs_tol=1e-10)
        write_points(mesh, .2, .8, shift=3)
        report = check()
        assert report['missingAreaPct']['opposing'] == 100.
        assert report['matchedAreaPct'] == 0.
        assert 'meshedToReferenceWidth' not in report
        def prism_mesh(blocked):
            # Two complete triangular prisms either share one internal face or end
            # at separate walls with an intervening solid slab.
            heights = (0., .4, .6, 1.) if blocked else (0., .5, 1.)
            points = [(x, y, z) for z in heights for x,y in TRIANGLE]
            last = len(points) - 3
            lower = (0, 1, 2)
            middle = (3, 4, 5)
            upper = (last, last+1, last+2)
            second_base = (6, 7, 8) if blocked else middle
            internal = [] if blocked else [(middle, 0)]
            sides = []
            for cell, base, cap in [(0, lower, middle), (1, second_base, upper)]:
                for i in range(3):
                    j = (i+1) % 3
                    sides.append(((base[i], base[j], cap[j], cap[i]), cell))
            if blocked:
                sides.extend([(middle, 0), (second_base[::-1], 1)])
            faces = internal + [(lower[::-1], 0), (upper, 1)] + sides
            def foam_list(name, entries):
                body = '\n'.join(entries)
                (mesh/name).write_text(HEADER + f'{len(entries)}\n(\n{body}\n)\n')
            foam_list('points', [f'({x} {y} {z})' for x,y,z in points])
            foam_list('owner', [str(owner) for _,owner in faces])
            foam_list('neighbour', [] if blocked else ['1'])
            foam_list('faces', [f"{len(ids)}({' '.join(map(str,ids))})" for ids,_ in faces])
            first = len(internal)
            foam_list('boundary', [
                f'blade {{ nFaces 1; startFace {first}; }}',
                f'shroud {{ nFaces 1; startFace {first+1}; }}',
                f'sides {{ nFaces {len(sides)}; startFace {first+2}; }}'])
            return measure(case, 'tip', 'casing', mesh_source='blade', mesh_opposing='shroud',
                           cells=True)['fluidCells']
        assert prism_mesh(False)['cellsAcrossByAreaPct'] == {2:100.}
        assert prism_mesh(True)['indeterminateAreaPct'] == {'interveningBoundary':100.}
    print('Physical gap widths, connected cells, a blocked gap, renamed patches and missing probes passed.')


if __name__ == '__main__':
    main()
