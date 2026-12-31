#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare two small GUI runs differing only in collapsed-column restoration.

Use a pair of runs of propeller_offset_layers or bar_leaning_thick_layers.
Read the native files, allowing internal faces to change owner and order.
The two meshes must share the original point labels and patch order.
"""
import argparse
from pathlib import Path
import json
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tools/summary'))
from layer_report import read_faces_flat, read_labels, read_list, read_patches


def topology(case):
    summary = json.loads((case / 'run_summary.json').read_text())
    passes = [p for p in summary['passes'] if p['kept']]
    assert len(passes) == 1 and summary['checkMesh']['regular']['ok']
    return passes[0]['quality']['reconstruction'], summary['acceptance']


def internal_faces(offsets, labels, n_internal, size):
    """Identify a polygon by its cyclic ring, including every hanging vertex."""
    take = np.flatnonzero(np.diff(offsets[:n_internal + 1]) == size)
    assert size >= 3
    steps = np.arange(size)
    points = labels[offsets[take, None] + steps]
    start = points.argmin(axis=1)
    which = np.arange(len(take))
    forward = points[which, (start + 1) % size] < points[which, (start - 1) % size]
    order = (start[:, None] + np.where(forward, 1, -1)[:, None] * steps) % size
    rings = np.ascontiguousarray(points[which[:, None], order])
    keys = rings.view(np.dtype((np.void, size * labels.itemsize))).ravel()
    return keys, take


def compare(before, after):
    _, old = topology(before)
    t, new = topology(after)
    restored = t['restoredColumns']
    extra = t['restoredLayers'] - restored
    assert 0 < restored <= extra
    assert old['faceTets'] - new['faceTets'] == t['restoredFaces'] >= restored
    assert old['boundaryPoints'] == new['boundaryPoints']
    assert old['boundaryEdges'] == new['boundaryEdges']
    a, b = (d / 'constant/polyMesh' for d in (before, after))
    assert np.array_equal(read_list(a / 'points', 'points'), read_list(b / 'points', 'points'))
    pa, pb = (read_patches(d / 'boundary') for d in (a, b))
    assert pa and pb == [dict(p, start=p['start'] + extra) for p in pa]
    (o0, l0), (o1, l1) = (read_faces_flat(d / 'faces') for d in (a, b))
    i0, i1 = pa[0]['start'], pb[0]['start']
    # Enforce identical boundary order and winding, including patch seams.
    assert np.array_equal(o0[i0:] - o0[i0], o1[i1:] - o1[i1])
    assert np.array_equal(l0[o0[i0]:], l1[o1[i1]:])
    added = []
    for size in np.union1d(np.diff(o0[:i0 + 1]), np.diff(o1[:i1 + 1])):
        x, _ = internal_faces(o0, l0, i0, size)
        y, ids = internal_faces(o1, l1, i1, size)
        # Identical rings with a different owner are still the same face.
        order = np.argsort(y)
        sorted_y = y[order]
        assert not np.any(sorted_y[1:] == sorted_y[:-1])
        keep = np.searchsorted(sorted_y, x)
        assert np.all(keep < len(y)) and np.array_equal(sorted_y[keep], x)
        mask = np.ones(len(y), bool)
        mask[order[keep]] = False
        added.extend(ids[mask])
    assert len(added) == extra
    owner, neighbour = (read_labels(b / f) for f in ('owner', 'neighbour'))
    # Restored interfaces have to connect disjoint paths anchored at a wall.
    links = {}
    for f in added:
        p, q = owner[f], neighbour[f]
        assert p != q and min(p, q) >= 0
        links.setdefault(p, set()).add(q)
        links.setdefault(q, set()).add(p)
    assert len(links) == t['restoredLayers']
    assert max(map(len, links.values())) <= 2
    walls = set(owner[i1:]).intersection(links)
    assert len(walls) == restored
    reached = set()
    for start in walls:
        assert len(links[start]) == 1
        cell = start
        while True:
            assert cell not in reached
            reached.add(cell)
            following = links[cell] - reached
            if not following:
                break
            cell, = following
    assert reached == set(links)
    print(f'{restored} restored columns, {extra} new internal faces, '
          f'{len(o0) - 1 - i0} unchanged boundary faces')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('before', type=Path)
    parser.add_argument('after', type=Path)
    args = parser.parse_args()
    compare(args.before, args.after)
