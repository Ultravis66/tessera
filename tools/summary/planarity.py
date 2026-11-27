#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Are the flat boundaries of a mesh flat?

For every patch that is nominally a plane (at least 90 % of its area faces one way within 2 degrees)
the plane is taken from the bulk of its points, and the points and faces off it are counted.
A symmetry plane, an inlet or an outlet that is dented changes the flow next to it.

    tools/summary/planarity.py <case> [--json]

Exit code 1 if any flat patch has points off its plane by more than 1e-6 of the mesh size.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from layer_report import Mesh  # noqa: E402


def planarity(case, rel_tol=1e-6):
    m = Mesh(case)
    size = float(np.linalg.norm(m.P.max(0) - m.P.min(0)))
    tol = rel_tol * size
    out = []
    for q in m.patches:
        if q['n'] == 0:
            continue
        f = np.arange(q['start'], q['start'] + q['n'])
        A = m.fArea[f]
        mag = m.fMag[f]
        mean = A.sum(0)
        if np.linalg.norm(mean) < 0.5 * mag.sum():
            # not one-sided as a whole; a slab's two side planes may share a patch: split by the dominant axis sign
            axis = int(np.argmax(np.abs(A).sum(0)))
            groups = [f[A[:, axis] >= 0], f[A[:, axis] < 0]]
        else:
            groups = [f]
        for gi, g in enumerate(groups):
            if len(g) == 0:
                continue
            A, mag = m.fArea[g], m.fMag[g]
            nrm = A.sum(0)
            nrm /= max(np.linalg.norm(nrm), 1e-300)
            aligned = (A @ nrm) / np.maximum(mag, 1e-300) > np.cos(np.radians(2.0))
            if mag[aligned].sum() < 0.9 * mag.sum():
                continue                                    # a curved patch
            # the plane: the direction most faces share exactly (the summed normal is bent by the tilted
            # faces, and a bend of 1e-5 is centimetres across a large patch)
            unit = A[aligned] / mag[aligned][:, None]
            nrm = np.median(unit, axis=0)
            nrm /= max(np.linalg.norm(nrm), 1e-300)
            k = int(np.argmax(np.abs(nrm)))
            if abs(nrm[k]) > 1 - 1e-9:
                nrm = np.eye(3)[k] * np.sign(nrm[k])
            pts = np.unique(np.concatenate([m.fIdx[m.fOff[i]:m.fOff[i + 1]] for i in g]))
            d = m.P[pts] @ nrm
            d0 = float(np.median(d))
            off = np.abs(d - d0)
            tilted = int((~aligned).sum())
            out.append({'patch': q['name'] + ('' if len(groups) == 1 else '[%d]' % gi), 'type': q.get('type', ''),
                        'normal': [round(float(x), 4) for x in nrm], 'faces': int(len(g)), 'points': int(len(pts)),
                        'pointsOff': int((off > tol).sum()), 'maxOff': float(off.max()), 'tiltedFaces': tilted,
                        'maxOffOverSize': float(off.max() / size)})
    return {'size': size, 'tolerance': tol, 'flatPatches': out}


def main():
    case = sys.argv[1]
    r = planarity(case)
    if '--json' in sys.argv:
        print(json.dumps(r, indent=1))
    else:
        print('%-22s %8s %8s %10s %11s %8s' % ('flat patch', 'faces', 'points', 'points off', 'max off [m]', 'tilted'))
        for p in r['flatPatches']:
            print('%-22s %8d %8d %10d %11.2e %8d' % (p['patch'], p['faces'], p['points'], p['pointsOff'], p['maxOff'], p['tiltedFaces']))
    sys.exit(1 if any(p['pointsOff'] for p in r['flatPatches']) else 0)


if __name__ == '__main__':
    main()
