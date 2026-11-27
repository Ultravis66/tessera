#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check an SU2 file written by tools/export/export_mesh.py against the OpenFOAM mesh it came from.

Checks (all must hold for PASS):
  - every element has positive volume in SU2's node order (the sum of the tetrahedra it splits into the
    way a correctly ordered element is positive; the elements with one tetrahedron of zero or negative
    volume are counted too, for information: on a warped hexahedron that can happen with the element
    itself the right way round);
  - the element volumes add up to the mesh volume;
  - each marker's area equals its patch area;
  - the elements are conforming: every element face (its set of corners) appears exactly twice inside
    the mesh, seen the opposite way round by its two elements, or exactly once on the boundary, and then
    it is a face of a marker; every marker face is such a boundary face of an element. A face divided
    one way in one element and another way in its neighbour shows up as element faces without a partner
    and without a marker.

    tests/export/check_su2.py <case> <file.su2> [--json]      exit 0 when all checks hold
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tools' / 'summary'))
from layer_report import Mesh  # noqa: E402

NODES = {10: 4, 14: 5, 13: 6, 12: 8, 5: 3, 9: 4}
# tetrahedra each element splits into, in an order that is positive for a correctly ordered element
TETS = {10: [(0, 1, 2, 3)],
        14: [(0, 1, 2, 4), (0, 2, 3, 4)],
        13: [(0, 2, 1, 3), (1, 2, 4, 3), (2, 5, 4, 3)],
        12: [(0, 1, 3, 4), (1, 2, 3, 6), (1, 3, 4, 6), (3, 4, 6, 7), (1, 4, 5, 6)]}
# faces of each element, numbered so that the normal (right-hand rule) points out of the element
FACES = {10: [(0, 2, 1), (0, 1, 3), (1, 2, 3), (2, 0, 3)],
         14: [(0, 3, 2, 1), (0, 1, 4), (1, 2, 4), (2, 3, 4), (3, 0, 4)],
         13: [(0, 1, 2), (3, 5, 4), (0, 3, 4, 1), (1, 4, 5, 2), (2, 5, 3, 0)],
         12: [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)]}


def read(path):
    """Elements {type: (n, nodes) array}, points, markers {tag: {type: array}}."""
    lines = Path(path).read_text().split('\n')

    def block(rows):
        by = {}
        for r in rows:
            x = r.split()
            t = int(x[0])
            by.setdefault(t, []).append(x[1:1 + NODES[t]])
        return {t: np.array(v, np.int64) for t, v in by.items()}
    i = 0
    elems, pts, markers = {}, None, {}
    while i < len(lines):
        l = lines[i].strip()
        if l.startswith('NELEM='):
            n = int(l.split('=')[1]); elems = block(lines[i + 1:i + 1 + n]); i += n
        elif l.startswith('NPOIN='):
            n = int(l.split('=')[1].split()[0])
            pts = np.array([x.split()[:3] for x in lines[i + 1:i + 1 + n]], float); i += n
        elif l.startswith('MARKER_TAG='):
            tag = l.split('=')[1].strip(); n = int(lines[i + 1].split('=')[1])
            markers[tag] = block(lines[i + 2:i + 2 + n]); i += n + 1
        i += 1
    return elems, pts, markers


def element_volumes(t, v, P):
    """Volume of each element and the smallest of its tetrahedra (SU2 order)."""
    vol = np.zeros(len(v)); low = np.full(len(v), np.inf)
    for a, b, c, d in TETS[t]:
        A = P[v[:, a]]
        tv = np.einsum('ij,ij->i', np.cross(P[v[:, b]] - A, P[v[:, c]] - A), P[v[:, d]] - A) / 6.0
        vol += tv; low = np.minimum(low, tv)
    return vol, low


def face_keys(loops):
    """Rows of face corners (n, 3 or 4) -> sorted corners (n, 4; -1 padded) and the way round: +1 when the
    loop, started at its smallest corner, goes on to the smaller of that corner's two neighbours."""
    n, k = loops.shape
    key = np.full((n, 4), -1, np.int64)
    key[:, :k] = np.sort(loops, axis=1)
    j = np.argmin(loops, axis=1)
    r = np.arange(n)
    return key, np.where(loops[r, (j + 1) % k] < loops[r, (j - 1) % k], 1, -1)


def rows_in(a, b):
    """Which rows of a are rows of b."""
    if not len(a) or not len(b):
        return np.zeros(len(a), bool)
    _, inv = np.unique(np.vstack([b, a]), axis=0, return_inverse=True)
    inv = inv.ravel()
    return np.isin(inv[len(b):], inv[:len(b)])


def check(case, path):
    m = Mesh(case)
    elems, P, markers = read(path)
    res = {}
    vol = 0.0; neg = 0; negTet = 0; nE = 0
    keys, signs = [], []
    for t, v in elems.items():
        ev, low = element_volumes(t, v, P)
        vol += ev.sum(); neg += int((ev <= 0).sum()); negTet += int((low <= 0).sum()); nE += len(v)
        for f in FACES[t]:
            k, s = face_keys(v[:, list(f)])
            keys.append(k); signs.append(s)
    vref = float(np.abs(m.cVol).sum())
    res.update(elements=nE, points=len(P), volume=float(vol), meshVolume=vref, volumeDifference=abs(vol - vref) / vref, inverted=neg,
               elementsWithNegativeTetrahedron=negTet)
    ok = neg == 0 and abs(vol - vref) < 1e-4 * vref    # warped faces: the volume depends a little on how they are split

    # markers: area against the patch
    bkeys = []
    res['markers'] = {}
    for tag, by in markers.items():
        p = [q for q in m.patches if q['name'] == tag]
        if not p:
            res['markers'][tag] = 'no such patch'; ok = False
            continue
        p = p[0]
        area = 0.0
        for t, v in by.items():
            for j in range(1, v.shape[1] - 1):
                area += 0.5 * np.linalg.norm(np.cross(P[v[:, j]] - P[v[:, 0]], P[v[:, j + 1]] - P[v[:, 0]]), axis=1).sum()
            bkeys.append(face_keys(v)[0])
        aref = float(m.fMag[p['start']:p['start'] + p['n']].sum())
        good = abs(area - aref) < 5e-3 * aref         # warped and many-sided faces: two ways of taking the area
        ok &= good
        res['markers'][tag] = dict(elements=int(sum(len(v) for v in by.values())), area=float(area), patchArea=aref, ok=bool(good))

    # conformity: every element face twice (the other way round) or once and in a marker
    K = np.vstack(keys); S = np.concatenate(signs)
    order = np.lexsort(K.T[::-1])
    K, S = K[order], S[order]
    first = np.ones(len(K), bool); first[1:] = (K[1:] != K[:-1]).any(1)
    start = np.flatnonzero(first)
    cnt = np.diff(np.append(start, len(K)))
    twice = start[cnt == 2]
    sameWay = int((S[twice] == S[twice + 1]).sum())
    once = K[start[cnt == 1]]
    B = np.vstack(bkeys) if bkeys else np.zeros((0, 4), np.int64)
    Bu, Bc = np.unique(B, axis=0, return_counts=True) if len(B) else (B, np.zeros(0, int))
    res.update(sharedFaces=int(len(twice)), boundaryFaces=int(len(once)), facesInMoreThanTwo=int((cnt > 2).sum()),
               sharedSameWay=sameWay, boundaryFacesWithoutMarker=int((~rows_in(once, Bu)).sum()),
               markerFacesWithoutElement=int((~rows_in(Bu, once)).sum()), markerFacesRepeated=int((Bc > 1).sum()))
    res['conforming'] = bool(res['facesInMoreThanTwo'] == 0 and sameWay == 0 and res['boundaryFacesWithoutMarker'] == 0
                             and res['markerFacesWithoutElement'] == 0 and res['markerFacesRepeated'] == 0)
    ok &= res['conforming']
    res['ok'] = bool(ok)
    return res


def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    res = check(args[0], args[1])
    if '--json' in sys.argv:
        print(json.dumps(res))
    else:
        print('elements %d, points %d; volume %.9g against %.9g (difference %.2e); elements of zero or negative volume %d'
              % (res['elements'], res['points'], res['volume'], res['meshVolume'], res['volumeDifference'], res['inverted']))
        print('  (for information: elements of positive volume with a tetrahedron of zero or negative volume in SU2\'s split %d;'
              ' warped hexahedra and prisms as the mesher made them)' % res['elementsWithNegativeTetrahedron'])
        for tag, r in res['markers'].items():
            if isinstance(r, str):
                print('  marker %-28s %s' % (tag, r))
            else:
                print('  marker %-28s %6d elements, area %.6g against %.6g %s' % (tag, r['elements'], r['area'], r['patchArea'], '' if r['ok'] else '  <-- differs'))
        print('element faces: %d shared by two elements (%d of them seen the same way round by both), %d on the boundary, %d in more than two'
              % (res['sharedFaces'], res['sharedSameWay'], res['boundaryFaces'], res['facesInMoreThanTwo']))
        print('boundary: element faces without a marker %d, marker faces without an element %d, marker faces given twice %d'
              % (res['boundaryFacesWithoutMarker'], res['markerFacesWithoutElement'], res['markerFacesRepeated']))
        print('conforming' if res['conforming'] else 'NOT conforming')
        print('PASS' if res['ok'] else 'FAIL')
    return 0 if res['ok'] else 1


if __name__ == '__main__':
    sys.exit(main())
