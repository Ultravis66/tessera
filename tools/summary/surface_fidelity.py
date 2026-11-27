#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""How closely a mesh's boundary follows the input surface: distance from every
boundary point to the surface (surfaceFile in system/meshDict), per patch.

    tools/summary/surface_fidelity.py <case> [--json]

Reads constant/polyMesh (ascii or binary) and the surface (ASCII STL with
solids or binary, .fms, .obj, .vtk). Reports max / mean / 99th percentile distance
and the number of points farther than 1% and 10% of the local cell size, and the
boundary faces tilted more than 30 degrees against the surface under their centre
(their number and their share of the patch area). Tilted faces are what checkMesh
does not see: the pit left where a wall cell was removed, the face across a corner
that the cut did not recover, the blunt end of a blade thinner than a cell.

The reverse direction ('geometry to mesh') samples the surface's sharp edges
(and their end points) and measures the distance to the mesh boundary faces:
this is where cut faces chamfer edges and snapped meshes round them off.
"""
import json
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'schema'))
from foamdict import load  # noqa: E402


def _header_end(t):
    return t.find(b'\n', t.find(b'}', t.find(b'FoamFile'))) + 1


def read_list(path, kind):
    """points (n,3) float, labels (n,) int, or faces (list of arrays)."""
    t = Path(path).read_bytes()
    binary = b'binary' in t[:800]
    label64 = b'label=64' in t[:800]
    body = t[_header_end(t):]
    m = re.search(rb'(\d+)\s*\(', body)
    if kind == 'faces' and b'faceCompactList' in t[:800]:
        n = int(m.group(1))
        s = m.end()
        lt = np.int64 if label64 else np.int32
        if binary:
            off = np.frombuffer(body[s:s + n * lt().itemsize], lt)
            rest = body[s + n * lt().itemsize:]
            m2 = re.search(rb'(\d+)\s*\(', rest)
            k = int(m2.group(1))
            lab = np.frombuffer(rest[m2.end():m2.end() + k * lt().itemsize], lt)
        else:
            e = body.index(b')', s)
            off = np.array(body[s:e].split(), int)
            rest = body[e + 1:]
            m2 = re.search(rb'(\d+)\s*\(', rest)
            e2 = rest.index(b')', m2.end())
            lab = np.array(rest[m2.end():e2].split(), int)
        return [lab[off[i]:off[i + 1]] for i in range(n - 1)]
    n = int(m.group(1))
    s = m.end()
    if kind == 'points':
        if binary:
            return np.frombuffer(body[s:s + 24 * n], np.float64).reshape(n, 3)
        # text: all numbers at once (the brackets blanked); a file that does not give 3 n numbers
        # that way is read point by point
        e = body.rfind(b')')
        flat = np.fromstring(body[s:e].translate(bytes.maketrans(b'()', b'  ')), dtype=np.float64, sep=' ') if e > s else np.zeros(0)
        if len(flat) == 3 * n:
            return flat.reshape(n, 3)
        vals = re.findall(rb'\(([^()]*)\)', body[s:])[:n]
        return np.array([[float(x) for x in v.split()] for v in vals])
    if kind == 'faces':
        lt = np.int64 if label64 else np.int32
        out, pos = [], s
        for _ in range(n):
            # each face: count '(' labels ')' -- labels raw in binary files
            while body[pos:pos + 1].isspace():
                pos += 1
            q = body.index(b'(', pos)
            k = int(body[pos:q])
            if binary:
                out.append(np.frombuffer(body[q + 1:q + 1 + k * lt().itemsize], lt).astype(int))
                pos = q + 1 + k * lt().itemsize + 1
            else:
                e = body.index(b')', q)
                out.append(np.array(body[q + 1:e].split(), int))
                pos = e + 1
        return out
    raise ValueError(kind)


_COUNT = re.compile(rb'(\d+)\s*\(')


def _counts_before(b, opens):
    """The number written just before each '(' at positions `opens` (up to three digits)."""
    d1 = b[opens - 1].astype(np.int64) - 48
    ok = (d1 >= 0) & (d1 <= 9)
    d2 = b[opens - 2].astype(np.int64) - 48
    has2 = ok & (d2 >= 0) & (d2 <= 9)
    d3 = b[opens - 3].astype(np.int64) - 48
    has3 = has2 & (d3 >= 0) & (d3 <= 9)
    return d1 + 10 * np.where(has2, d2, 0) + 100 * np.where(has3, d3, 0), ok, 1 + has2.astype(np.int64) + has3.astype(np.int64)


def read_faces_flat(path):
    """The faces as two arrays: face i has the points labels[offsets[i]:offsets[i + 1]].

    Reads every form OpenFOAM and the mesher write (compact or one face after the other, text
    or binary) without a Python loop over the faces; a file it cannot make sense of that way is
    read face by face as before."""
    t = Path(path).read_bytes()
    head = t[:800]
    binary = b'binary' in head
    lt = np.dtype(np.int64 if b'label=64' in head else np.int32)
    m = _COUNT.search(t, _header_end(t))
    n, s = int(m.group(1)), m.end()
    if b'faceCompactList' in head:
        if binary:
            off = np.frombuffer(t, lt, n, s).astype(np.int64)
            m2 = _COUNT.search(t, s + n * lt.itemsize)
            lab = np.frombuffer(t, lt, int(m2.group(1)), m2.end()).astype(np.int64)
        else:
            e = t.index(b')', s)
            off = np.fromstring(t[s:e], dtype=np.int64, sep=' ')
            m2 = _COUNT.search(t, e + 1)
            lab = np.fromstring(t[m2.end():t.index(b')', m2.end())], dtype=np.int64, sep=' ')
        return off, lab
    b = np.frombuffer(t, np.uint8)
    if binary:
        # each face: its count, '(', the labels as raw numbers, ')'
        # '(' after a line end after a digit after a line end or another digit: raw labels below
        # 167 million cannot hold these four bytes in a row, and a file where they do fails the
        # checks below and is read face by face
        digit = (b >= 48) & (b <= 57)
        opens = np.flatnonzero((b[s + 3:] == 40) & (b[s + 2:-1] == 10) & digit[s + 1:-2]
                               & ((b[s:-3] == 10) | digit[s:-3])) + s + 3
        del digit
        if len(opens) == n:
            k, ok, digits = _counts_before(b, opens - 1)          # the count sits before the line end
            end = opens + 1 + k * lt.itemsize                      # where each face's ')' must be
            gap = opens[1:] - end[:-1]                             # ')' ... next '(': a few bytes of count and line ends
            if ok.all() and end[-1] < len(b) and (b[end] == 41).all() and (gap >= 3).all() and (gap <= 9).all() \
                    and opens[0] - s <= 8:
                off = np.concatenate([[0], np.cumsum(k)])
                lab = np.empty(int(off[-1]), np.int64)
                start = opens + 1
                for phase in range(lt.itemsize):
                    sel = np.flatnonzero(start % lt.itemsize == phase)
                    if not len(sel):
                        continue
                    view = np.frombuffer(t, lt, (len(t) - phase) // lt.itemsize, phase)
                    ks = k[sel]
                    for kk in np.unique(ks):
                        ss = sel[ks == kk]
                        cols = np.arange(kk)
                        for a in range(0, len(ss), 2000000):       # in pieces: the index arrays are large
                            part = ss[a:a + 2000000]
                            lab[off[part][:, None] + cols] = view[((start[part] - phase) // lt.itemsize)[:, None] + cols]
                return off, lab
    else:
        # each face: its count, '(', the labels as text, ')'
        e = t.rindex(b')')
        opens = np.flatnonzero(b[s:e] == 40) + s
        if len(opens) == n:
            # (a long face is written with a line end between its count and the '(')
            k, ok, _ = _counts_before(b, opens - (b[opens - 1] == 10))
            if ok.all():
                vals = np.fromstring(t[s:e].translate(bytes.maketrans(b'()', b'  ')), dtype=np.int64, sep=' ')
                where = np.concatenate([[0], np.cumsum(k + 1)])
                if len(vals) == where[-1] and (vals[where[:-1]] == k).all():
                    keep = np.ones(len(vals), bool)
                    keep[where[:-1]] = False
                    return np.concatenate([[0], np.cumsum(k)]), vals[keep]
    faces = read_list(path, 'faces')
    size = np.fromiter((len(f) for f in faces), np.int64, len(faces))
    return np.concatenate([[0], np.cumsum(size)]), (np.concatenate(faces).astype(np.int64) if len(faces) else np.zeros(0, np.int64))


def read_boundary(path):
    t = Path(path).read_text()
    t = t[t.find('}', t.find('FoamFile')) + 1:]
    out = []
    for name, body in re.findall(r'(\S+)\s*\{([^}]*)\}', t):
        sf = re.search(r'startFace\s+(\d+)', body)
        nf = re.search(r'nFaces\s+(\d+)', body)
        if sf and nf:
            out.append((name, int(sf.group(1)), int(nf.group(1))))
    return out


def surface_locator(stl):
    import vtk
    from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray
    txt = Path(stl).read_text(errors='replace') if Path(stl).suffix.lower() == '.stl' else ''
    verts = np.array(re.findall(r'vertex\s+(\S+)\s+(\S+)\s+(\S+)', txt), float)
    tris = np.arange(len(verts)).reshape(-1, 3)
    if not len(verts) and Path(stl).suffix.lower() != '.stl':
        # .fms, .obj, .vtk: the reader the GUI and the assistant tools use
        sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'mesher_mcp'))
        from geometry import read_any
        _, verts, t = read_any(stl)
        verts, tris = np.asarray(verts, float), np.asarray(t)[:, :3]
    if not len(verts):
        r = vtk.vtkSTLReader()
        r.SetFileName(str(stl))
        r.Update()
        pd = r.GetOutput()
    else:
        pd = vtk.vtkPolyData()
        p = vtk.vtkPoints()
        p.SetData(numpy_to_vtk(verts, deep=True))
        pd.SetPoints(p)
        ca = vtk.vtkCellArray()
        ca.SetCells(len(tris), numpy_to_vtkIdTypeArray(np.c_[np.full(len(tris), 3), tris].ravel().astype(np.int64), deep=True))
        pd.SetPolys(ca)
    loc = vtk.vtkStaticCellLocator()
    loc.SetDataSet(pd)
    loc.BuildLocator()
    return loc, pd


def surface_patch_areas(stl):
    """{patch name: area} of the input surface, or {} when its patches cannot be read."""
    try:
        sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'mesher_mcp'))
        from geometry import read_any
        names, verts, t = read_any(stl)
        verts, t = np.asarray(verts, float), np.asarray(t)
        a = 0.5 * np.linalg.norm(np.cross(verts[t[:, 1]] - verts[t[:, 0]], verts[t[:, 2]] - verts[t[:, 0]]), axis=1)
        return {str(n): float(a[t[:, 3] == i].sum()) for i, n in enumerate(names)}
    except Exception:
        return {}


def sharp_edge_samples(stl, angle=30.0, per_edge=6):
    """Points along surface edges whose two triangles meet at more than angle."""
    txt = Path(stl).read_text(errors='replace')
    v = np.array(re.findall(r'vertex\s+(\S+)\s+(\S+)\s+(\S+)', txt), float).reshape(-1, 3, 3)
    if not len(v):          # not an ASCII STL (.fms, binary): no sharp-edge samples
        return np.zeros((0, 3))
    key = np.round(v.reshape(-1, 3) / 1e-9).astype(np.int64)
    _, inv = np.unique(key, axis=0, return_inverse=True)
    pts = np.zeros((inv.max() + 1, 3)); pts[inv] = v.reshape(-1, 3)
    tri = inv.reshape(-1, 3)
    n = np.cross(v[:, 1] - v[:, 0], v[:, 2] - v[:, 0]); n /= np.linalg.norm(n, axis=1)[:, None] + 1e-300
    edges = {}
    for t, (a, b, c) in enumerate(tri):
        for x, y in ((a, b), (b, c), (c, a)):
            edges.setdefault((min(x, y), max(x, y)), []).append(t)
    cosmax = np.cos(np.radians(angle))
    out = []
    for (a, b), ts in edges.items():
        if len(ts) == 2 and abs(np.dot(n[ts[0]], n[ts[1]])) < cosmax:
            for s in np.linspace(0, 1, per_edge + 1):
                out.append(pts[a] + s * (pts[b] - pts[a]))
    return np.array(out)


def mesh_boundary_locator(P, F, start, n):
    import vtk
    from vtk.util.numpy_support import numpy_to_vtk
    pd = vtk.vtkPolyData()
    p = vtk.vtkPoints(); p.SetData(numpy_to_vtk(np.ascontiguousarray(P), deep=True)); pd.SetPoints(p)
    ca = vtk.vtkCellArray()
    for f in F[start:start + n]:
        ca.InsertNextCell(len(f))
        for x in f:
            ca.InsertCellPoint(int(x))
    pd.SetPolys(ca)
    tf = vtk.vtkTriangleFilter(); tf.SetInputData(pd); tf.Update()
    loc = vtk.vtkStaticCellLocator(); loc.SetDataSet(tf.GetOutput()); loc.BuildLocator()
    return loc, tf.GetOutput()


def main():
    case = Path(sys.argv[1]).resolve()
    md = load(case / 'system' / 'meshDict')
    stl = case / str(md['surfaceFile']).strip('"')
    pm = case / 'constant' / 'polyMesh'
    P = read_list(pm / 'points', 'points')
    F = read_list(pm / 'faces', 'faces')
    loc, spd = surface_locator(stl)
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy
    # unit normals of the surface triangles
    sp = vtk_to_numpy(spd.GetPoints().GetData())
    st = vtk_to_numpy(spd.GetPolys().GetData()).reshape(-1, 4)[:, 1:]
    tn = np.cross(sp[st[:, 1]] - sp[st[:, 0]], sp[st[:, 2]] - sp[st[:, 0]])
    tn /= np.maximum(np.linalg.norm(tn, axis=1), 1e-300)[:, None]
    cp = [0.0, 0.0, 0.0]
    cid, sid, d2 = vtk.reference(0), vtk.reference(0), vtk.reference(0.0)
    report = {}
    surf_area = surface_patch_areas(stl)
    for name, start, nf in read_boundary(pm / 'boundary'):
        if nf == 0:
            continue
        faces = F[start:start + nf]
        ids = np.unique(np.concatenate(faces))
        # local size: mean edge length of the patch faces at each point
        h = {}
        for f in faces:
            e = np.linalg.norm(P[f] - P[np.roll(f, -1)], axis=1)
            for v, l in zip(f, e):
                h.setdefault(v, []).append(l)
        d = np.empty(len(ids))
        hs = np.empty(len(ids))
        for k, v in enumerate(ids):
            loc.FindClosestPoint(P[v].tolist(), cp, cid, sid, d2)
            d[k] = float(d2) ** 0.5
            hs[k] = np.mean(h[v])
        rel = d / np.maximum(hs, 1e-30)
        # faces tilted against the surface under their centre
        nTilt, aTilt, aAll = 0, 0.0, 0.0
        for f in faces:
            v = P[f]
            c0 = v.mean(0)
            A = (np.cross(v - c0, np.roll(v, -1, 0) - c0) * 0.5).sum(0)
            mA = float(np.linalg.norm(A))
            aAll += mA
            if mA <= 0:
                continue
            loc.FindClosestPoint(c0.tolist(), cp, cid, sid, d2)
            if abs(float((A / mA) @ tn[int(cid)])) < 0.8660254:
                nTilt += 1
                aTilt += mA
        report[name] = {'points': int(len(ids)), 'max': float(d.max()), 'mean': float(d.mean()),
                        'p99': float(np.percentile(d, 99)), 'over1pct': int((rel > 0.01).sum()),
                        'over10pct': int((rel > 0.1).sum()), 'maxRelative': float(rel.max()),
                        'faces': int(nf), 'tiltedFaces': nTilt, 'tiltedAreaPercent': 100.0 * aTilt / max(aAll, 1e-300),
                        'area': aAll}
        # the patch's area against the input surface's (a patch that lost faces to a neighbour, a closed-off
        # corner of an inlet, a layered wall's faces left elsewhere all show here and nowhere in checkMesh)
        sa = surf_area.get(name)
        if sa is None:
            sa = next((v for k, v in surf_area.items() if re.sub(r'_\d+$', '', k) == name), None)
        if sa:
            report[name]['surfaceArea'] = sa
            report[name]['areaErrorPercent'] = 100.0 * (aAll / sa - 1)
    # a patch of the surface with no faces left in the mesh
    have = {n for n, _, k in read_boundary(pm / 'boundary') if k}
    report['_emptyPatches'] = sorted(n for n, _, k in read_boundary(pm / 'boundary') if not k and surf_area.get(n, 0) > 0)
    # geometry -> mesh at the sharp edges
    nb = sum(nf for _, _, nf in read_boundary(pm / 'boundary'))
    bstart = min(sf for _, sf, nf in read_boundary(pm / 'boundary') if nf)
    samples = sharp_edge_samples(stl)
    if len(samples):
        bl, bpd = mesh_boundary_locator(P, F, bstart, nb)
        dd = np.empty(len(samples))
        for k, x in enumerate(samples):
            bl.FindClosestPoint(x.tolist(), cp, cid, sid, d2)
            dd[k] = float(d2) ** 0.5
        report['_sharpEdges'] = {'samples': int(len(samples)), 'max': float(dd.max()), 'mean': float(dd.mean()),
                                 'p99': float(np.percentile(dd, 99))}
    if '--json' in sys.argv:
        print(json.dumps(report, indent=1))
    else:
        print('%-14s %8s %11s %11s %11s %9s %9s %8s %8s %9s' % ('patch', 'points', 'max', 'mean', 'p99', '>1% h', '>10% h', 'tilted', '% area', 'area err'))
        for n, r in report.items():
            if n.startswith('_'):
                continue
            print('%-14s %8d %11.3e %11.3e %11.3e %9d %9d %8d %8.3f %9s' % (n, r['points'], r['max'], r['mean'], r['p99'], r['over1pct'], r['over10pct'], r['tiltedFaces'], r['tiltedAreaPercent'],
                                                                             ('%+.2f%%' % r['areaErrorPercent']) if 'areaErrorPercent' in r else '-'))
        for n in report.get('_emptyPatches', []):
            print('%-14s has NO faces in the mesh' % n)
        if '_sharpEdges' in report:
            r = report['_sharpEdges']
            print('sharp edges -> mesh boundary: %d samples, max %.3e, mean %.3e, p99 %.3e'
                  % (r['samples'], r['max'], r['mean'], r['p99']))


if __name__ == '__main__':
    main()
