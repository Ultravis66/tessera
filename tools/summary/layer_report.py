#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Measured boundary layers of a mesh, per patch, next to what was asked for.

For every (sampled) face of a layered patch the stack of cells above it is followed from
the wall through opposite faces; a cell's height is its volume over the area of the face it
was entered through. Reported per patch: the share of the wall with layers, the number of
layers, the first layer's height, the growth ratio, the stack thickness, and the jump from
the last layer to the cell above it.

    tools/summary/layer_report.py <case> [--json] [--into run_summary.json] [--sample 4000]

The request is read from system/meshDict (boundaryLayers: global values and
patchBoundaryLayers). Reads ascii or binary polyMesh. Also importable: Mesh, layer_report.
"""
import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / 'schema'))
from surface_fidelity import read_list, read_faces_flat, _header_end  # noqa: E402
import foamdict  # noqa: E402


def read_labels(path):
    t = Path(path).read_bytes()
    binary = b'binary' in t[:800]
    lt = np.int64 if b'label=64' in t[:800] else np.int32
    body = t[_header_end(t):]
    m = re.search(rb'(\d+)\s*\(', body)
    n, s = int(m.group(1)), m.end()
    if binary:
        return np.frombuffer(body[s:s + n * lt().itemsize], lt).astype(np.int64)
    text = body[s:body.index(b')', s)]
    out = np.fromstring(text, dtype=np.int64, sep=' ')
    return out if len(out) == n else np.array(text.split(), np.int64)


def read_patches(path):
    t = Path(path).read_text()
    t = t[t.find('}', t.find('FoamFile')) + 1:]
    out = []
    for name, body in re.findall(r'(\S+)\s*\{([^}]*)\}', t):
        sf = re.search(r'startFace\s+(\d+)', body)
        nf = re.search(r'nFaces\s+(\d+)', body)
        ty = re.search(r'\btype\s+(\w+)', body)
        if sf and nf:
            out.append({'name': name, 'type': ty.group(1) if ty else 'patch', 'start': int(sf.group(1)), 'n': int(nf.group(1))})
    return out


class Mesh:
    """A polyMesh with face and cell geometry (numpy, no OpenFOAM needed)."""

    def __init__(self, case):
        pm = Path(case) / 'constant' / 'polyMesh'
        self.P = np.asarray(read_list(pm / 'points', 'points'), float)
        self.fOff, self.fIdx = read_faces_flat(pm / 'faces')
        self.own = read_labels(pm / 'owner')
        self.nei = read_labels(pm / 'neighbour')
        if len(self.nei) and self.nei.min() < 0:        # written for every face, -1 on the boundary
            self.nei = self.nei[:int(np.argmax(self.nei < 0))]
        self.patches = read_patches(pm / 'boundary')
        self.nInt = len(self.nei)
        self.nFaces = len(self.fOff) - 1
        self.nCells = int(max(self.own.max(), self.nei.max() if self.nInt else 0)) + 1
        size = np.diff(self.fOff)
        self.fSize = size
        # face centres and area vectors (fan about the vertex average), a block of faces at a time:
        # the arrays per face point are several times the mesh in size
        c0 = np.empty((self.nFaces, 3))
        self.fArea = np.empty((self.nFaces, 3))
        for a in range(0, self.nFaces, 400000):
            e = min(a + 400000, self.nFaces)
            o = self.fOff[a:e + 1] - self.fOff[a]
            p = self.P[self.fIdx[self.fOff[a]:self.fOff[e]]]
            c = np.add.reduceat(p, o[:-1]) / size[a:e, None]
            nxt = np.arange(len(p)) + 1
            nxt[o[1:] - 1] = o[:-1]
            cf = np.repeat(c, size[a:e], axis=0)
            self.fArea[a:e] = 0.5 * np.add.reduceat(np.cross(p - cf, p[nxt] - cf), o[:-1])
            c0[a:e] = c
        self.fMag = np.linalg.norm(self.fArea, axis=1)
        self.fCentre = c0
        # cell volumes (divergence theorem) and centres (average of face centres)
        flux = np.einsum('ij,ij->i', c0, self.fArea) / 3.0
        self.cVol = np.bincount(self.own, flux, self.nCells)
        self.cVol -= np.bincount(self.nei, flux[:self.nInt], self.nCells)
        cnt = np.bincount(self.own, minlength=self.nCells) + np.bincount(self.nei, minlength=self.nCells)
        cc = np.zeros((self.nCells, 3))
        for k in range(3):
            cc[:, k] = np.bincount(self.own, c0[:, k], self.nCells) + np.bincount(self.nei, c0[:self.nInt, k], self.nCells)
        self.cCentre = cc / np.maximum(cnt, 1)[:, None]
        # cell -> faces
        fc = np.concatenate([self.own, self.nei])
        ff = np.concatenate([np.arange(self.nFaces), np.arange(self.nInt)])
        order = np.argsort(fc, kind='stable')
        self._cf = ff[order]
        self._cs = np.searchsorted(fc[order], np.arange(self.nCells + 1))

    def cell_faces(self, c):
        return self._cf[self._cs[c]:self._cs[c + 1]]

    def face_points(self, f):
        return self.fIdx[self.fOff[f]:self.fOff[f + 1]]

    def patch(self, name):
        for p in self.patches:
            if p['name'] == name:
                return p
        return None

    def cell_size(self):
        return np.cbrt(np.abs(self.cVol))

    def stack(self, f, steps):
        """Heights of the cells above boundary face f, from the wall outwards, while each
        cell has a face opposite the one it was entered through."""
        c, inc = self.own[f], f
        inc_pts = set(self.face_points(f).tolist())
        out = []
        for _ in range(steps):
            a = self.fMag[inc]
            if a <= 0:
                break
            opp = None
            for g in self.cell_faces(c):
                if g != inc and inc_pts.isdisjoint(self.face_points(g).tolist()):
                    opp = g
                    break
            if opp is None:
                break
            out.append(abs(self.cVol[c]) / a)
            if opp >= self.nInt:
                break
            c = self.nei[opp] if self.own[opp] == c else self.own[opp]
            inc, inc_pts = opp, set(self.face_points(opp).tolist())
        return out


def requested(case):
    """{patch: {'nLayers', 'thicknessRatio', 'maxFirstLayerThickness', 'method'}} from the meshDict."""
    try:
        md = foamdict.load(Path(case) / 'system' / 'meshDict')
    except Exception:
        return {}, {}
    bl = md.get('boundaryLayers') or {}
    if not isinstance(bl, dict):
        return {}, {}
    glob = {'nLayers': int(bl.get('nLayers', 0) or 0), 'thicknessRatio': float(bl.get('thicknessRatio', 1.0) or 1.0),
            'maxFirstLayerThickness': bl.get('maxFirstLayerThickness'), 'method': bl.get('boundaryLayerArchitecture', 'legacyEnhanced'),
            'cappedFirstLayerGrowth': bl.get('cappedFirstLayerGrowth', 'remainder')}
    per = {}
    for name, v in (bl.get('patchBoundaryLayers') or {}).items():
        if isinstance(v, dict):
            per[name] = v
    for name in bl.get('excludedPatches') or []:
        per.setdefault(str(name), {})['nLayers'] = 0
    return glob, per


def request_for(name, glob, per):
    r = dict(glob)
    for key, v in per.items():
        # a regular-expression key is quoted in the meshDict ("blade_[1-4]"); the quotes are not part of it
        pat = key.strip('"')
        try:
            hit = pat == name or re.fullmatch(pat, name)
        except re.error:
            hit = False
        if hit:
            for k in ('nLayers', 'thicknessRatio', 'maxFirstLayerThickness'):
                if k in v:
                    r[k] = v[k]
    r['nLayers'] = int(r.get('nLayers') or 0)
    r['thicknessRatio'] = float(r.get('thicknessRatio') or 1.0)
    r['maxFirstLayerThickness'] = float(r['maxFirstLayerThickness']) if r.get('maxFirstLayerThickness') not in (None, '') else None
    return r


def measure_patch(mesh, patch, n_req=None, sample=4000, seed=1):
    """Layer statistics of one patch. n_req: the requested layer count (None: unknown)."""
    faces = np.arange(patch['start'], patch['start'] + patch['n'])
    faces = faces[mesh.fMag[faces] > 0]
    total = len(faces)
    if total > sample:
        faces = np.random.default_rng(seed).choice(faces, sample, replace=False)
    steps = (n_req or 40) + 2
    area = with_layers = 0.0
    counts, h1, ratios, totals, jumps, sizes, last = [], [], [], [], [], [], []
    for f in faces:
        a = mesh.fMag[f]
        s = np.sqrt(a)
        hs = mesh.stack(f, steps)
        area += a
        k = 0
        # a first layer is thin: an ordinary cell cut by the boundary is 0.5 to 1 of its width
        if hs and hs[0] < (0.5 if (n_req or 2) > 1 else 0.7) * s:
            k = 1
            while k < len(hs) and (n_req is None or k < n_req) and hs[k] <= 2.2 * hs[k - 1]:
                k += 1
        counts.append(k)
        if k == 0:
            continue
        with_layers += a
        sizes.append(s)
        h1.append(hs[0])
        last.append(hs[k - 1])
        totals.append(sum(hs[:k]))
        if k > 1:
            ratios.append((hs[k - 1] / hs[0]) ** (1.0 / (k - 1)))
        if len(hs) > k:
            jumps.append(hs[k] / hs[k - 1])
    counts = np.array(counts) if counts else np.zeros(0, int)
    med = lambda v: float(np.median(v)) if len(v) else None
    pct = lambda v, q: float(np.percentile(v, q)) if len(v) else None
    out = {
        'faces': int(total), 'sampled': int(len(faces)),
        'areaWithLayersPct': 100.0 * with_layers / area if area else 0.0,
        'layersMedian': int(np.median(counts[counts > 0])) if (counts > 0).any() else 0,
        'layersMin': int(counts[counts > 0].min()) if (counts > 0).any() else 0,
        'layersMax': int(counts.max()) if len(counts) else 0,
        'firstLayer': med(h1), 'firstLayerP5': pct(h1, 5), 'firstLayerP95': pct(h1, 95),
        'ratio': med(ratios), 'stack': med(totals), 'lastLayer': med(last),
        'jumpToNextCell': med(jumps), 'jumpToNextCellP95': pct(jumps, 95),
        'wallFaceSize': med(sizes),
        'firstLayerAspect': med(np.array(sizes) / np.array(h1)) if h1 else None,
    }
    if n_req:
        out['areaWithAllLayersPct'] = 100.0 * float(np.sum(mesh.fMag[faces][counts >= n_req])) / area if area else 0.0
    return out


def layer_report(case, sample=4000, mesh=None):
    glob, per = requested(case)
    if not glob:
        return {}
    mesh = mesh or Mesh(case)
    res = {}
    for p in mesh.patches:
        if p['n'] == 0 or p['type'] in ('empty', 'processor'):
            continue
        r = request_for(p['name'], glob, per)
        if r['nLayers'] <= 0:
            continue
        m = measure_patch(mesh, p, r['nLayers'], sample)
        m['requested'] = {'nLayers': r['nLayers'], 'thicknessRatio': r['thicknessRatio'],
                          'maxFirstLayerThickness': r['maxFirstLayerThickness'], 'method': r['method']}
        m['patchType'] = p['type']
        res[p['name']] = m
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('case')
    ap.add_argument('--json', action='store_true')
    ap.add_argument('--into', help='add the report to this summary file as "layerReport"')
    ap.add_argument('--sample', type=int, default=4000)
    a = ap.parse_args()
    res = layer_report(a.case, a.sample)
    if a.into:
        p = Path(a.into)
        try:
            s = json.loads(p.read_text()) if p.exists() else {}
        except ValueError:
            s = {}
        s['layerReport'] = res
        p.write_text(json.dumps(s, indent=1))
    if a.json:
        print(json.dumps(res, indent=1))
        return
    if not res:
        print('no boundary layers requested')
        return
    g = lambda v, f='%.3g': '-' if v is None else f % v
    print('%-14s %-22s %9s %7s %10s %7s %10s %9s' % ('patch', 'asked', 'wall with', 'layers', 'first [m]', 'ratio', 'stack [m]', 'jump out'))
    for name, v in res.items():
        r = v['requested']
        asked = '%d x %.3g%s' % (r['nLayers'], r['thicknessRatio'], '' if r['maxFirstLayerThickness'] is None else ', h1<=%.3g' % r['maxFirstLayerThickness'])
        print('%-14s %-22s %8.1f%% %7d %10s %7s %10s %9s' % (name[:14], asked, v['areaWithLayersPct'], v['layersMedian'], g(v['firstLayer']),
                                                         g(v['ratio']), g(v['stack']), g(v['jumpToNextCell'])))


if __name__ == '__main__':
    main()
