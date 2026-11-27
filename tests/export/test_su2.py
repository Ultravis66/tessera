#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Tests of the SU2 export (tools/export/export_mesh.py) and of its checker (tests/export/check_su2.py).

    tests/export/test_su2.py                       synthetic mesh only (a few seconds, no mesher)
    tests/export/test_su2.py --build PREFIX [--case NAME] [--threads N]
                                                   also mesh tests/regression/cases/NAME (default
                                                   cylinder_rim_cut_cells) with the installed mesher at PREFIX
                                                   and check its SU2 export

The synthetic mesh has four cells:
  0, 1  two U-shaped prisms stacked on each other: not star-shaped (no point inside sees all of the
        cell), with concave eight-cornered faces, one of them shared by the two cells;
  2     a hexahedron beside cell 0 (written as a hexahedron; its quadrilateral is shared with a divided cell);
  3     an L-shaped prism whose six-cornered faces are so concave that their centre lies outside them
        (and the cell's centroid outside the cell);
Checks: no inverted element, conforming faces, each cell's elements add up to its volume, the hexahedron
is written unchanged, and the checker catches an inverted element, a face divided differently on its two
sides, a missing element and a missing marker face.
"""
import argparse
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / 'tools' / 'export'))
sys.path.insert(0, str(HERE))
import export_mesh as E  # noqa: E402
import check_su2 as K  # noqa: E402

FAILED = []


def expect(cond, what):
    print('%-4s %s' % ('ok' if cond else 'FAIL', what))
    if not cond:
        FAILED.append(what)


def prism(poly, z0, z1, base):
    """Points and outward faces of a prism over a counter-clockwise polygon (point ids from base)."""
    n = len(poly)
    pts = [(x, y, z0) for x, y in poly] + [(x, y, z1) for x, y in poly]
    faces = [tuple(base + i for i in range(n))[::-1], tuple(base + n + i for i in range(n))]
    faces += [(base + i, base + (i + 1) % n, base + n + (i + 1) % n, base + n + i) for i in range(n)]
    return pts, faces


def hexahedron(c):
    """Outward faces of a hexahedron, corners in VTK order (0-3 counter-clockwise seen from above, 4-7 above them)."""
    return [tuple(c[i] for i in f) for f in K.FACES[12]]


def write_polymesh(case, P, cells):
    """A polyMesh from points and cells given as lists of outward faces (shared faces found by their corners)."""
    seen = {}
    for c, fs in enumerate(cells):
        for f in fs:
            seen.setdefault(tuple(sorted(f)), []).append((c, f))
    internal, boundary = [], []
    for key, uses in seen.items():
        if len(uses) == 2:
            (c0, f0), (c1, f1) = sorted(uses)
            internal.append((c0, c1, f0))            # outward from the owner, the lower cell
        else:
            boundary.append((uses[0][0], uses[0][1]))
    internal.sort(key=lambda t: (t[0], t[1]))
    boundary.sort()
    faces = [f for _, _, f in internal] + [f for _, f in boundary]
    owner = [o for o, _, _ in internal] + [c for c, _ in boundary]
    neigh = [n for _, n, _ in internal]
    pm = Path(case) / 'constant' / 'polyMesh'
    pm.mkdir(parents=True, exist_ok=True)

    def head(cls, obj):
        return 'FoamFile\n{\n    version 2.0;\n    format ascii;\n    class %s;\n    object %s;\n}\n' % (cls, obj)
    (pm / 'points').write_text(head('vectorField', 'points') + '%d\n(\n%s\n)\n' % (len(P), '\n'.join('(%.17g %.17g %.17g)' % tuple(p) for p in P)))
    (pm / 'faces').write_text(head('faceList', 'faces') + '%d\n(\n%s\n)\n' % (len(faces), '\n'.join('%d(%s)' % (len(f), ' '.join(map(str, f))) for f in faces)))
    (pm / 'owner').write_text(head('labelList', 'owner') + '%d\n(\n%s\n)\n' % (len(owner), '\n'.join(map(str, owner))))
    (pm / 'neighbour').write_text(head('labelList', 'neighbour') + '%d\n(\n%s\n)\n' % (len(neigh), '\n'.join(map(str, neigh))))
    (pm / 'boundary').write_text(head('polyBoundaryMesh', 'boundary') + '1\n(\n    walls\n    {\n        type wall;\n        nFaces %d;\n        startFace %d;\n    }\n)\n'
                                 % (len(boundary), len(internal)))


def synthetic(case):
    P, cells = [], []

    def add(poly, z0, z1):
        pts, faces = prism(poly, z0, z1, len(P))
        P.extend(pts); cells.append(faces)
        return faces
    U = [(0, 0), (3, 0), (3, 5), (2, 5), (2, 1), (1, 1), (1, 5), (0, 5)]
    add(U, 0, 1)
    f1 = add(U, 1, 2)
    # cell 1 must use the corners of cell 0's top face: renumber its bottom ring onto them
    n = len(U)
    ren = {8 * 2 + i: 8 + i for i in range(n)}
    cells[1] = [tuple(ren.get(v, v) for v in f) for f in f1]
    # cell 2: hexahedron below the U's bottom side (y from -1 to 0), on cell 0's corners 0, 1, 8, 9
    b = len(P)
    P.extend([(0, -1, 0), (3, -1, 0), (3, -1, 1), (0, -1, 1)])
    cells.append(hexahedron([b, b + 1, 1, 0, b + 3, b + 2, 9, 8]))
    # cell 3: an L-shaped prism with thin arms, away from the others
    L = [(10, 0), (13, 0), (13, 0.5), (10.5, 0.5), (10.5, 3), (10, 3)]
    add(L, 0, 1)
    used = sorted({v for fs in cells for f in fs for v in f})
    idx = {v: i for i, v in enumerate(used)}
    P = [P[v] for v in used]
    cells = [[tuple(idx[v] for v in f) for f in fs] for fs in cells]
    write_polymesh(case, np.array(P, float), cells)


def corrupt(src, dst, how):
    """A copy of an SU2 file with one thing broken."""
    lines = Path(src).read_text().split('\n')
    i0 = next(i for i, l in enumerate(lines) if l.startswith('NELEM='))
    n = int(lines[i0].split('=')[1])
    rows = lines[i0 + 1:i0 + 1 + n]
    if how == 'inverted':                            # two corners of a tetrahedron swapped
        k = next(k for k, r in enumerate(rows) if r.startswith('10 '))
        x = rows[k].split(); x[1], x[2] = x[2], x[1]; rows[k] = ' '.join(x)
    elif how == 'divided differently':               # the hexahedron's neighbour: a pyramid on the shared face as two tetrahedra
        hexes = [r.split() for r in rows if r.startswith('12 ')]
        hexfaces = {frozenset(np.array(h[1:], int)[list(f)].tolist()) for h in hexes for f in K.FACES[12]}
        k = next(k for k, r in enumerate(rows) if r.startswith('14 ') and frozenset(map(int, r.split()[1:5])) in hexfaces)
        a, b, c, d, e = rows[k].split()[1:]
        rows[k] = '10 %s %s %s %s' % (a, b, c, e)
        rows.insert(k + 1, '10 %s %s %s %s' % (a, c, d, e))
        lines[i0] = 'NELEM= %d' % (n + 1)
    elif how == 'element missing':
        k = next(k for k, r in enumerate(rows) if r.startswith('10 '))
        rows.pop(k); lines[i0] = 'NELEM= %d' % (n - 1)
    lines[i0 + 1:i0 + 1 + n] = rows
    if how == 'marker face missing':
        j = next(i for i, l in enumerate(lines) if l.startswith('MARKER_ELEMS='))
        m = int(lines[j].split('=')[1])
        lines[j] = 'MARKER_ELEMS= %d' % (m - 1); lines.pop(j + 1)
    Path(dst).write_text('\n'.join(lines))


def test_synthetic(tmp):
    case = tmp / 'synthetic'
    synthetic(case)
    from layer_report import Mesh
    m = Mesh(case)
    expect(m.nCells == 4 and (m.cVol > 0).all(), 'synthetic mesh: 4 cells of positive volume')
    out = tmp / 'su2'
    out.mkdir()
    r = E.su2_export(case, out, element_cells=True)
    res = K.check(case, r['file'])
    print('     export: %d elements (%d hexahedra, %d pyramids, %d tetrahedra), %d cells divided, %d in parts (%d parts)'
          % (r['elements'], r['hexahedra'], r['pyramids'], r['tetrahedra'], r['cellsSplit'], r['cellsInParts'], r['parts']))
    expect(res['inverted'] == 0, 'no inverted element (%d)' % res['inverted'])
    expect(res['elementsWithNegativeTetrahedron'] == 0, 'no element with a negative tetrahedron in SU2\'s split')
    expect(res['conforming'], 'conforming: shared faces divided the same way, boundary faces all in markers')
    expect(res['ok'], 'checker passes')
    if not res['ok']:
        print('     ', res)
    expect(r['cellsNotStarShaped'] == 0, 'a division was found for every cell')
    expect(r['cellsInParts'] >= 2, 'the two U-shaped cells are divided in parts (%d cells in parts)' % r['cellsInParts'])
    expect(r['cellsSplit'] == 3, 'three cells divided: the U-shaped cells and the L-shaped cell (%d)' % r['cellsSplit'])
    # each cell's elements add up to its volume (all faces are flat, so exactly)
    elems, P, _ = K.read(r['file'])
    vol = np.concatenate([K.element_volumes(t, elems[t], P)[0] for t in (12, 13, 14, 10) if t in elems])
    cv = np.bincount(r['elementCells'], vol, m.nCells)
    err = np.abs(cv - m.cVol) / m.cVol
    expect(err.max() < 1e-12, 'each cell\'s elements add up to its volume (largest difference %.1e)' % err.max())
    # the hexahedron as it was (the same eight corners in the same order as before the change)
    hexes = elems.get(12, np.zeros((0, 8), int))
    hexCells = r['elementCells'][:len(hexes)]                 # hexahedra come first in the file
    want = set(int(v) for f in m.cell_faces(2) for v in m.face_points(f))
    mine = hexes[hexCells == 2]
    expect(len(mine) == 1 and set(mine[0].tolist()) == want and (r['elementCells'] == 2).sum() == 1, 'cell 2 written as one hexahedron')
    # the checker catches what it should
    for how in ('inverted', 'divided differently', 'element missing', 'marker face missing'):
        bad = out / ('bad_%s.su2' % how.replace(' ', '_'))
        corrupt(r['file'], bad, how)
        rb = K.check(case, bad)
        if how == 'inverted':
            caught = rb['inverted'] > 0
        elif how == 'divided differently':
            caught = not rb['conforming'] and rb['boundaryFacesWithoutMarker'] > 0
        elif how == 'element missing':
            caught = not rb['conforming']
        else:
            caught = not rb['conforming'] and rb['boundaryFacesWithoutMarker'] > 0
        expect(caught and not rb['ok'], 'checker fails a file with: %s' % how)


def test_mesher(tmp, build, name, threads):
    src = REPO / 'tests' / 'regression' / 'cases' / name
    case = tmp / name
    shutil.copytree(src, case)
    r = subprocess.run([str(REPO / 'tests' / 'tools' / 'run_mesher.sh'), str(case), build, str(threads), '30', '10'],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=dict(os.environ, EXTENDED='0', LAYER_REPORT='0'))
    status = (case / 'STATUS').read_text().strip() if (case / 'STATUS').exists() else 'no STATUS'
    expect(r.returncode == 0, '%s meshed (%s)' % (name, status[:80]))
    if r.returncode != 0:
        return
    out = tmp / (name + '_su2')
    out.mkdir()
    info = E.su2_export(case, out)
    res = K.check(case, info['file'])
    print('     %s: %d cells, %d divided, %d elements, %d inverted, volume difference %.1e, conforming %s'
          % (name, info['cells'], info['cellsSplit'], res['elements'], res['inverted'], res['volumeDifference'], res['conforming']))
    expect(res['ok'], '%s: SU2 export passes the checker' % name)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--build', help='mesher prefix (e.g. an installed build) to also mesh and check a real case')
    ap.add_argument('--case', default='cylinder_rim_cut_cells')
    ap.add_argument('--threads', type=int, default=4)
    ap.add_argument('--keep', action='store_true', help='keep the scratch folder')
    a = ap.parse_args()
    tmp = Path(tempfile.mkdtemp(prefix='su2test-'))
    try:
        test_synthetic(tmp)
        if a.build:
            test_mesher(tmp, a.build, a.case, a.threads)
    finally:
        if a.keep:
            print('scratch kept in', tmp)
        else:
            shutil.rmtree(tmp, ignore_errors=True)
    print('PASS' if not FAILED else 'FAIL: %d check(s)' % len(FAILED))
    return 0 if not FAILED else 1


if __name__ == '__main__':
    sys.exit(main())
