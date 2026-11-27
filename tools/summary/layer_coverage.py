#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Boundary-layer coverage by wall AREA (not by points): for every face of a
wall patch, the stack of layer cells above it is followed from the wall:
a layer cell is one whose face opposite the incoming face shares no point
with it and lies closer than --thin x the face size. Reports per patch the
area fraction with at least 1 layer and with the requested count, the mean
layer count, first-layer height and total stack thickness (median / min).

    tools/summary/layer_coverage.py <case> [--layers 15] [--thin 0.7] [--json]
                                    [--layers-for patch=n,patch=n]

--layers is the requested layer count; --layers-for overrides it for single
patches (patchBoundaryLayers with their own nLayers).

Wall patches are those of type wall in constant/polyMesh/boundary (or
--patches a,b,c). Reads ascii or binary polyMesh.
"""
import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from surface_fidelity import read_list, _header_end  # noqa: E402


def read_labels(path):
    t = Path(path).read_bytes()
    binary = b'binary' in t[:800]
    lt = np.int64 if b'label=64' in t[:800] else np.int32
    body = t[_header_end(t):]
    m = re.search(rb'(\d+)\s*\(', body)
    n, s = int(m.group(1)), m.end()
    if binary:
        return np.frombuffer(body[s:s + n * lt().itemsize], lt).astype(np.int64)
    return np.array(body[s:body.index(b')', s)].split(), np.int64)


def read_boundary_types(path):
    t = Path(path).read_text()
    t = t[t.find('}', t.find('FoamFile')) + 1:]
    out = []
    for name, body in re.findall(r'(\S+)\s*\{([^}]*)\}', t):
        sf = re.search(r'startFace\s+(\d+)', body)
        nf = re.search(r'nFaces\s+(\d+)', body)
        ty = re.search(r'\btype\s+(\w+)', body)
        if sf and nf:
            out.append((name, ty.group(1) if ty else 'patch', int(sf.group(1)), int(nf.group(1))))
    return out


def face_geom(P, f):
    p = P[f]
    c0 = p.mean(axis=0)
    a = 0.5 * np.cross(p - c0, np.roll(p, -1, axis=0) - c0).sum(axis=0)
    return a, c0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('case')
    ap.add_argument('--layers', type=int, default=15)
    ap.add_argument('--thin', type=float, default=0.7)
    ap.add_argument('--patches', default='')
    ap.add_argument('--layers-for', default='', help='patch=n,patch=n')
    ap.add_argument('--json', action='store_true')
    a = ap.parse_args()
    pm = Path(a.case) / 'constant' / 'polyMesh'
    P = read_list(pm / 'points', 'points')
    F = read_list(pm / 'faces', 'faces')
    own = read_labels(pm / 'owner')
    nei = read_labels(pm / 'neighbour')
    bnd = read_boundary_types(pm / 'boundary')
    nInt = len(nei)
    nCells = int(max(own.max(), nei.max() if len(nei) else 0)) + 1
    # cell -> faces
    fc = np.concatenate([own, nei])
    ff = np.concatenate([np.arange(len(own)), np.arange(nInt)])
    order = np.argsort(fc, kind='stable')
    fc, ff = fc[order], ff[order]
    start = np.searchsorted(fc, np.arange(nCells + 1))

    def cell_faces(c):
        return ff[start[c]:start[c + 1]]

    want = set(x for x in a.patches.split(',') if x)
    layers_for = {k: int(v) for k, v in (x.split('=') for x in a.layers_for.split(',') if x)}
    res = {}
    for name, ty, s0, n in bnd:
        if (want and name not in want) or (not want and ty != 'wall'):
            continue
        layers = layers_for.get(name, a.layers)
        area_tot = a1 = aN = 0.0
        counts, first, total = [], [], []
        for f in range(s0, s0 + n):
            af, cf0 = face_geom(P, F[f])
            A = np.linalg.norm(af)
            if A <= 0:
                continue
            nrm = -af / A                       # into the domain
            area_tot += A
            c, inc, k, h1, H = own[f], f, 0, 0.0, 0.0
            incPts = set(F[f].tolist())
            incC = cf0
            size = np.sqrt(A)
            for _ in range(layers + 5):
                opp = None
                for g in cell_faces(c):
                    if g == inc:
                        continue
                    if incPts.isdisjoint(F[g].tolist()):
                        opp = g
                        break
                if opp is None:
                    break
                ag, cg = face_geom(P, F[opp])
                h = float(np.dot(cg - incC, nrm))
                if h <= 0 or h > a.thin * size:
                    break
                k += 1
                H += h
                if k == 1:
                    h1 = h
                if opp >= nInt:
                    break
                c = nei[opp] if own[opp] == c else own[opp]
                inc, incPts, incC = opp, set(F[opp].tolist()), cg
            counts.append(k)
            if k >= 1:
                a1 += A
                first.append(h1)
                total.append(H)
            if k >= layers:
                aN += A
        counts = np.array(counts)
        res[name] = {
            'faces': int(len(counts)), 'area': area_tot, 'layers': layers,
            'areaWith1': a1 / area_tot if area_tot else 0,
            'areaWithAll': aN / area_tot if area_tot else 0,
            'meanLayers': float(counts.mean()) if len(counts) else 0,
            'firstLayerMedian': float(np.median(first)) if first else 0,
            'firstLayerMin': float(np.min(first)) if first else 0,
            'stackMedian': float(np.median(total)) if total else 0,
        }
    if a.json:
        print(json.dumps(res, indent=1))
        return
    print(f"{'patch':12s} {'faces':>7s} {'>=1 layer':>10s} {'all layers':>10s} {'mean':>6s} "
          f"{'h1 median':>10s} {'h1 min':>9s} {'stack median':>12s}")
    for k, v in res.items():
        print(f"{k:12s} {v['faces']:7d} {100 * v['areaWith1']:9.1f}% {100 * v['areaWithAll']:9.1f}% "
              f"{v['meanLayers']:6.2f} {v['firstLayerMedian']:10.3e} {v['firstLayerMin']:9.2e} {v['stackMedian']:12.3e}")


if __name__ == '__main__':
    main()
