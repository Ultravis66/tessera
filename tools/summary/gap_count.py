#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Count the cells across a gap: from the faces of one patch, walk cell by cell towards another patch.

    tools/summary/gap_count.py <case> <from patch> <to patch> [--json]

From every boundary face of the first patch the walk goes through the face of the current cell that
lies farthest along the direction to the second patch, until it reaches a boundary face (the face seen from the cell's centre most nearly in that direction). Reported:
how many walks ended on the second patch, and the spread of the cell counts.
"""
import sys, json
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from layer_report import Mesh  # noqa: E402


def count(case, a, b, limit=2000):
    m = Mesh(case)
    own, nei, nI = m.own, m.nei, m.nInt
    pa = [p for p in m.patches if p['name'] == a]; pb = [p for p in m.patches if p['name'] == b]
    if not pa or not pb or not pa[0]['n'] or not pb[0]['n']:
        return dict(error='patch %s or %s has no faces' % (a, b))
    pa, pb = pa[0], pb[0]
    order = np.argsort(np.concatenate([own, nei]), kind='stable')
    cells_f = np.concatenate([own, nei])[order]; faces_f = np.concatenate([np.arange(m.nFaces), np.arange(nI)])[order]
    off = np.concatenate([[0], np.cumsum(np.bincount(cells_f, minlength=m.nCells))])
    from scipy.spatial import cKDTree
    fb = np.arange(pb['start'], pb['start'] + pb['n'])
    tree = cKDTree(m.fCentre[fb])
    fa = np.arange(pa['start'], pa['start'] + pa['n'])
    if len(fa) > limit:
        fa = fa[np.linspace(0, len(fa) - 1, limit).astype(int)]
    counts, gaps, other = [], [], 0
    for f in fa:
        d, k = tree.query(m.fCentre[f])
        direction = (m.fCentre[fb[k]] - m.fCentre[f]) / max(d, 1e-300)
        c, prev, n = own[f], f, 0
        while n < 400:
            n += 1
            fs = faces_f[off[c]:off[c + 1]]
            fs = fs[fs != prev]
            v = m.fCentre[fs] - m.cCentre[c]
            along = (v @ direction) / np.maximum(np.linalg.norm(v, axis=1), 1e-300)
            g = fs[int(np.argmax(along))]
            if g >= nI:
                if pb['start'] <= g < pb['start'] + pb['n']:
                    counts.append(n); gaps.append(d)
                else:
                    other += 1
                break
            c, prev = (nei[g] if own[g] == c else own[g]), g
    counts = np.array(counts)
    if not len(counts):
        return dict(error='no walk from %s reached %s' % (a, b), walks=int(len(fa)))
    q = np.percentile(counts, [0, 10, 50, 90, 100])
    return dict(walks=int(len(fa)), reached=int(len(counts)), endedElsewhere=int(other),
                min=int(q[0]), p10=float(q[1]), median=float(q[2]), p90=float(q[3]), max=int(q[4]),
                gapMin=float(np.min(gaps)), gapMax=float(np.max(gaps)))


if __name__ == '__main__':
    r = count(sys.argv[1], sys.argv[2], sys.argv[3])
    if '--json' in sys.argv:
        print(json.dumps(r))
    elif 'error' in r:
        print('error:', r['error'])
    else:
        print('%s -> %s: %d of %d walks arrived (%d ended on another patch); cells across: min %d, 10 %% %.0f, median %.0f, 90 %% %.0f, max %d; gap %.3g .. %.3g'
              % (sys.argv[2], sys.argv[3], r['reached'], r['walks'], r['endedElsewhere'], r['min'], r['p10'], r['median'], r['p90'], r['max'], r['gapMin'], r['gapMax']))
