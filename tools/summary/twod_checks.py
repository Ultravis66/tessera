#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Checks of a 2D case's settings against its surface, for what the 2D mesher (cartesian2DMesh)
does not notice itself.

    tools/summary/twod_checks.py <case>

layer_end_warnings(case): a patch with layers that runs on, in the same plane, into a patch
without layers. The 2D mesher turns the layer stack round the end of the layered patch onto the
neighbour and leaves the stack's end cells there as slivers one layer wide (highly skewed faces:
the mesh check fails). In 3D the quality pass repairs such cells; the 2D mesher has none. The
remedy is in the settings: the same layers (and cell size) on the neighbour, so that the stack
runs on to where the wall turns a corner.
-> [{'stage': 'Layers', 'text': ...}], the form of the mesher's own warnings in run_summary.json"""
import re
import sys
from pathlib import Path

import numpy as np

TOOLS = Path(__file__).resolve().parents[1]
SAME_PLANE_DEG = 20.0          # patches meeting at less than this run on into each other


def _layers_of(md, names):
    """Number of layers asked for on each patch (0: none)."""
    bl = md.get('boundaryLayers') or {}
    if not isinstance(bl, dict):
        return {n: 0 for n in names}
    everywhere = int(float(bl.get('nLayers', 0) or 0))
    excluded = bl.get('excludedPatches') or []
    out = {}
    for n in names:
        k = 0 if n in excluded else everywhere
        for pattern, entry in (bl.get('patchBoundaryLayers') or {}).items():
            pattern = str(pattern).strip('"')
            try:
                hit = pattern == n or re.fullmatch(pattern, n) is not None
            except re.error:
                hit = False
            if hit:
                k = int(float(entry.get('nLayers', everywhere or 1))) if isinstance(entry, dict) else (everywhere or 1)
        out[n] = k
    return out


def layer_end_warnings(case):
    case = Path(case)
    for d in (TOOLS / 'schema', TOOLS / 'preprocess'):
        if str(d) not in sys.path:
            sys.path.insert(0, str(d))
    import foamdict
    import surface as G
    md = foamdict.load(case / 'system' / 'meshDict')
    name = str(md.get('surfaceFile', '')).strip('"')
    if not name or not (case / name).exists():
        return []
    g = G.Model.load(case / name)
    names = [q['name'] for q in g.patches]
    layers = _layers_of(md, names)
    if not any(layers.values()) or all(layers.values()):
        return []
    P, T, R = np.asarray(g.P, float), np.asarray(g.T, int), np.asarray(g.R, int)
    if not len(T):
        return []
    # points that coincide count as one, whichever patch they were written with
    size = float(np.linalg.norm(P.max(0) - P.min(0))) or 1.0
    _, same = np.unique(np.round(P / (1e-9 * size)).astype(np.int64), axis=0, return_inverse=True)
    T = same.reshape(-1)[T]
    n = np.cross(P[g.T[:, 1]] - P[g.T[:, 0]], P[g.T[:, 2]] - P[g.T[:, 0]])
    n /= np.maximum(np.linalg.norm(n, axis=1), 1e-300)[:, None]
    edges = {}
    for t in range(len(T)):
        for i in range(3):
            a, b = int(T[t, i]), int(T[t, (i + 1) % 3])
            edges.setdefault((min(a, b), max(a, b)), []).append(t)
    cos_same = np.cos(np.radians(SAME_PLANE_DEG))
    found = {}
    for tris in edges.values():
        for i in range(len(tris)):
            for j in range(i + 1, len(tris)):
                s, t = tris[i], tris[j]
                if R[s] == R[t] or float(np.dot(n[s], n[t])) < cos_same:
                    continue
                a, b = names[R[s]], names[R[t]]
                if bool(layers[a]) == bool(layers[b]):
                    continue
                if not layers[a]:
                    a, b = b, a
                found[(a, b)] = found.get((a, b), 0) + 1
    return [{'stage': 'Layers',
             'text': 'patch %s has %d layers and runs on in the same plane into patch %s, which has none. The 2D mesher turns '
                     'the layers round the end of %s onto %s and leaves sliver cells one layer wide there (highly skewed faces: '
                     'the mesh check fails; the 2D mesher has no quality pass to repair them). Give %s the same layers and '
                     'cell size, so that the layers run on to the next corner.' % (a, layers[a], b, a, b, b)}
            for (a, b) in sorted(found)]


if __name__ == '__main__':
    for w in layer_end_warnings(sys.argv[1]):
        print('%s: WARNING: %s' % (w['stage'], w['text']))
