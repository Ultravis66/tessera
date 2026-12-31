# SPDX-License-Identifier: GPL-3.0-or-later
"""Geometry tools for the assistant: facts about a case's input surface
(surfaceFile in system/meshDict), computed locally. The assistant gets
numbers (areas, sizes, gaps, distances), never the triangles themselves.

Also holds the surface readers shared with the GUI (ASCII STL with named
solids, cfMesh .fms, anything VTK reads).
"""
import fcntl
import json
import math
import re
from contextlib import contextmanager
from pathlib import Path

import numpy as np

_CACHE = {}


# ------------------------------------------------------------- readers ----

def read_fms(path):
    """cfMesh .fms: patch list, points, triangles ((a b c) region)."""
    text = Path(path).read_text(errors='replace')
    pos = 0

    def next_list():
        nonlocal pos
        m = re.compile(r'(\d+)\s*\(').search(text, pos)
        n = int(m.group(1))
        start = m.end()
        depth, i = 1, start
        while depth:
            c = text[i]
            depth += (c == '(') - (c == ')')
            i += 1
        pos = i
        return n, text[start:i - 1]
    _, plist = next_list()
    words = plist.split()
    names = words[0::2]
    _, ptxt = next_list()
    pts = np.array(re.findall(r'\(([-\deE.+]+)\s+([-\deE.+]+)\s+([-\deE.+]+)\)', ptxt), float)
    _, ttxt = next_list()
    tris = np.array(re.findall(r'\(\((\d+)\s+(\d+)\s+(\d+)\)\s+(\d+)\)', ttxt), int)
    return names, pts, tris


def read_stl_solids(path):
    """ASCII STL with named solids -> (names, points, tris with region column);
    None for binary STL or a single unnamed solid (vtkSTLReader handles those)."""
    path = Path(path)
    with open(path, 'rb') as f:
        if not f.read(5).lower().startswith(b'solid'):
            return None
    text = path.read_text(errors='replace')
    blocks = re.findall(r'solid[ \t]*(\S*)(.*?)endsolid', text, re.S)
    if len(blocks) < 2:
        return None
    names, verts, region = [], [], []
    for k, (name, body) in enumerate(blocks):
        v = np.array(re.findall(r'vertex\s+(\S+)\s+(\S+)\s+(\S+)', body), float)
        names.append(name or 'solid%d' % k)
        verts.append(v)
        region.append(np.full(len(v) // 3, k))
    allv = np.vstack(verts)
    span = float(np.ptp(allv, axis=0).max()) or 1.0
    _, first, inv = np.unique(np.round(allv / (span * 1e-9)).astype(np.int64), axis=0,
                              return_index=True, return_inverse=True)
    tris = np.c_[inv.reshape(-1, 3), np.concatenate(region)]
    return names, allv[first], tris


def read_any(path):
    """(names, points, tris with region column) for any supported surface."""
    path = Path(path)
    split = None
    if path.suffix.lower() == '.fms':
        split = read_fms(path)
    elif path.suffix.lower() == '.stl':
        split = read_stl_solids(path)
    if split is not None:
        return split
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy
    reader = {'.stl': vtk.vtkSTLReader, '.obj': vtk.vtkOBJReader,
              '.vtk': vtk.vtkPolyDataReader}.get(path.suffix.lower())
    if reader is None:
        raise ValueError('cannot read %s files' % path.suffix)
    r = reader()
    r.SetFileName(str(path))
    r.Update()
    tri = vtk.vtkTriangleFilter()
    tri.SetInputData(r.GetOutput())
    tri.Update()
    pd = tri.GetOutput()
    pts = vtk_to_numpy(pd.GetPoints().GetData()).astype(float)
    cells = vtk_to_numpy(pd.GetPolys().GetData()).reshape(-1, 4)[:, 1:]
    return [path.stem], pts, np.c_[cells, np.zeros(len(cells), int)]


# ------------------------------------------------------------ surface -----

class Surface:
    """A case's input surface with per-patch locators and target cell sizes."""

    def __init__(self, case):
        from foamdict import load
        self.case = Path(case)
        md = load(self.case / 'system' / 'meshDict')
        self.file = self.case / str(md.get('surfaceFile', '')).strip('"')
        if not self.file.exists():
            raise ValueError('surface file %s not found' % self.file)
        self.names, self.pts, t = read_any(self.file)
        self.tris = t[:, :3].astype(np.int64)
        self.region = t[:, 3].astype(np.int64)
        p0, p1, p2 = (self.pts[self.tris[:, k]] for k in range(3))
        n = np.cross(p1 - p0, p2 - p0)
        self.area = 0.5 * np.linalg.norm(n, axis=1)
        self.normal = n / np.maximum(np.linalg.norm(n, axis=1), 1e-300)[:, None]
        self.centroid = (p0 + p1 + p2) / 3.0
        self.md = md
        self._loc = {}
        self._edges = None

    # target wall cell size per patch, as the mesher makes it (octree level)
    def cell_size(self, name):
        num = lambda v: float(v) if v not in (None, '') else None
        maxc = num(self.md.get('maxCellSize'))
        if not maxc:
            return None
        want = maxc
        bnd = num(self.md.get('boundaryCellSize'))
        if bnd and bnd < want:
            want = bnd
        local = self.md.get('localRefinement') or {}
        e = local.get(name) if isinstance(local, dict) else None
        if isinstance(e, dict) and e.get('cellSize') not in (None, ''):
            want = min(want, float(e['cellSize']))
        k = max(0, math.ceil(math.log2(maxc / want) - 1e-9))
        return maxc / 2 ** k

    def patch_index(self, name):
        if name not in self.names:
            raise ValueError('no patch %s (patches: %s)' % (name, ', '.join(self.names)))
        return self.names.index(name)

    def locator(self, r):
        """vtkCellLocator over patch r (or all patches for r = None)."""
        if r in self._loc:
            return self._loc[r]
        import vtk
        from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray
        sel = self.tris if r is None else self.tris[self.region == r]
        ids = np.arange(len(self.tris)) if r is None else np.nonzero(self.region == r)[0]
        pd = vtk.vtkPolyData()
        p = vtk.vtkPoints()
        p.SetData(numpy_to_vtk(self.pts, deep=True))
        pd.SetPoints(p)
        cells = np.hstack([np.full((len(sel), 1), 3), sel]).ravel().astype(np.int64)
        ca = vtk.vtkCellArray()
        ca.SetCells(len(sel), numpy_to_vtkIdTypeArray(cells, deep=True))
        pd.SetPolys(ca)
        loc = vtk.vtkCellLocator()
        loc.SetDataSet(pd)
        loc.BuildLocator()
        self._loc[r] = (loc, ids, pd)
        return self._loc[r]

    def closest(self, r, x):
        """(distance, closest point, global triangle id) on patch r (None: any)."""
        import vtk
        loc, ids, _ = self.locator(r)
        cp = [0.0, 0.0, 0.0]
        cid, sid, d2 = vtk.reference(0), vtk.reference(0), vtk.reference(0.0)
        loc.FindClosestPoint(list(map(float, x)), cp, cid, sid, d2)
        return math.sqrt(d2.get()), np.array(cp), int(ids[cid.get()])

    def edges(self):
        """edge -> list of triangles (computed once)."""
        if self._edges is None:
            e = np.sort(np.vstack([self.tris[:, [0, 1]], self.tris[:, [1, 2]], self.tris[:, [2, 0]]]), axis=1)
            t = np.tile(np.arange(len(self.tris)), 3)
            order = np.lexsort((e[:, 1], e[:, 0]))
            e, t = e[order], t[order]
            key = e[:, 0] * (len(self.pts) + 1) + e[:, 1]
            starts = np.r_[0, np.nonzero(np.diff(key))[0] + 1, len(key)]
            self._edges = (e[starts[:-1]], [t[starts[i]:starts[i + 1]] for i in range(len(starts) - 1)])
        return self._edges


def surface(case):
    case = Path(case)
    from foamdict import load
    md = load(case / 'system' / 'meshDict')
    sf = case / str(md.get('surfaceFile', '')).strip('"')
    key = (str(case), str(sf), sf.stat().st_mtime_ns if sf.exists() else 0,
           (case / 'system' / 'meshDict').stat().st_mtime_ns)
    if key not in _CACHE:
        _CACHE.clear()
        _CACHE[key] = Surface(case)
    return _CACHE[key]


def _r(x, n=6):
    return float('%.*g' % (n, x))


def _pt(x):
    return [_r(v) for v in x]


# --------------------------------------------------------------- tools ----

def summary(case, feature_angle=30.0):
    """Patches (triangles, area, bounding box, edge lengths, target wall cell
    size), surface health (open and non-manifold edges), sharp edges per
    patch and patch junctions with their angles."""
    s = surface(case)
    out = {'file': str(s.file), 'boundingBox': [_pt(s.pts.min(0)), _pt(s.pts.max(0))],
           'triangles': int(len(s.tris)), 'patches': []}
    e, tl = s.edges()
    cosf = math.cos(math.radians(feature_angle))
    n_open = n_nonman = 0
    sharp = {}
    junction = {}
    for (a, b), ts in zip(e, tl):
        if len(ts) == 1:
            n_open += 1
            continue
        if len(ts) > 2:
            n_nonman += 1
            continue
        t0, t1 = ts
        ang = math.degrees(math.acos(max(-1.0, min(1.0, float(abs(np.dot(s.normal[t0], s.normal[t1])))))))
        r0, r1 = int(s.region[t0]), int(s.region[t1])
        if r0 == r1:
            if np.dot(s.normal[t0], s.normal[t1]) < cosf:
                sharp[r0] = sharp.get(r0, 0) + 1
        else:
            k = tuple(sorted((r0, r1)))
            j = junction.setdefault(k, [0, 180.0, 0.0])
            j[0] += 1
            turn = math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(s.normal[t0], s.normal[t1]))))))
            j[1] = min(j[1], turn)
            j[2] = max(j[2], turn)
    for r, name in enumerate(s.names):
        m = s.region == r
        if not m.any():
            continue
        tp = s.tris[m]
        L = np.linalg.norm(s.pts[tp[:, [1, 2, 0]]] - s.pts[tp], axis=2).ravel()
        cs = s.cell_size(name)
        out['patches'].append({
            'name': name, 'triangles': int(m.sum()), 'area': _r(s.area[m].sum()),
            'boundingBox': [_pt(s.pts[tp.ravel()].min(0)), _pt(s.pts[tp.ravel()].max(0))],
            'edgeLength': {'min': _r(L.min()), 'median': _r(np.median(L)), 'max': _r(L.max())},
            'targetWallCellSize': cs and _r(cs),
            'sharpEdges': sharp.get(r, 0)})
    out['openEdges'] = n_open
    out['nonManifoldEdges'] = n_nonman
    out['junctions'] = [{'patches': [s.names[a], s.names[b]], 'edges': v[0],
                         'turnAngleDeg': {'min': _r(v[1], 3), 'max': _r(v[2], 3)}}
                        for (a, b), v in sorted(junction.items(), key=lambda kv: -kv[1][0])]
    out['note'] = ('turnAngleDeg: angle between the two patches\' normals across their common '
                   'edges (0 = flush, 90 = right-angle corner, near 180 = knife edge); '
                   'open edges = seams with only one triangle (holes)')
    return out


def gaps(case, a=None, b=None, top=5, samples=3000):
    """Narrow gaps between two patches (or every pair): the distance from
    points of one patch across to the other, only where the two face each
    other (not along a shared edge). Reports the narrowest places and how many
    target-size cells fit across."""
    s = surface(case)
    names = [n for i, n in enumerate(s.names) if (s.region == i).any()]
    if a and b:
        pairs = [(a, b)]
    elif a:
        pairs = [(a, n) for n in names if n != a]
    else:
        pairs = [(x, y) for i, x in enumerate(names) for y in names[i + 1:]]
    out = []
    rng = np.random.default_rng(0)
    for pa, pb in pairs:
        ra, rb = s.patch_index(pa), s.patch_index(pb)
        ida = np.nonzero(s.region == ra)[0]
        if len(ida) > samples:
            ida = rng.choice(ida, samples, replace=False)
        hits = []
        for t in ida:
            x = s.centroid[t]
            d, cp, tb = s.closest(rb, x)
            if d <= 0:
                continue
            v = (cp - x) / d
            # facing each other: the gap runs along both normals
            if abs(np.dot(v, s.normal[t])) < 0.8 or abs(np.dot(v, s.normal[tb])) < 0.8:
                continue
            hits.append((d, x, cp))
        if not hits:
            continue
        hits.sort(key=lambda h: h[0])
        cs = [c for c in (s.cell_size(pa), s.cell_size(pb)) if c]
        cell = min(cs) if cs else None
        dists = np.array([h[0] for h in hits])
        rec = {'patches': [pa, pb], 'narrowest': _r(dists[0]), 'p5': _r(np.percentile(dists, 5)),
               'median': _r(np.median(dists)), 'samplesFacing': len(hits),
               'targetCellSize': cell and _r(cell),
               'cellsAcrossNarrowest': cell and _r(dists[0] / cell, 3),
               'places': [{'gap': _r(d), 'on': _pt(x), 'across': _pt(cp)} for d, x, cp in hits[:top]]}
        out.append(rec)
    out.sort(key=lambda r: r['narrowest'])
    if not a:
        out = out[:max(top, 10)]
    return {'gaps': out, 'note': 'gaps sampled at up to %d triangle centres per patch; only where the '
            'patches face each other' % samples}


def measure(case, a, b):
    """Distance between two things: a point [x, y, z] or a patch name each."""
    s = surface(case)
    isp = lambda v: isinstance(v, (list, tuple)) and len(v) == 3
    if isp(a) and isp(b):
        return {'distance': _r(float(np.linalg.norm(np.array(a, float) - np.array(b, float))))}
    if isp(b) and not isp(a):
        a, b = b, a
    if isp(a):
        d, cp, t = s.closest(s.patch_index(b), a)
        return {'distance': _r(d), 'closestPoint': _pt(cp), 'normal': _pt(s.normal[t])}
    rb = s.patch_index(b)
    ida = np.nonzero(s.region == s.patch_index(a))[0]
    if len(ida) > 5000:
        ida = np.random.default_rng(0).choice(ida, 5000, replace=False)
    best = (np.inf, None, None)
    for t in ida:
        d, cp, _ = s.closest(rb, s.centroid[t])
        if d < best[0]:
            best = (d, s.centroid[t], cp)
    return {'distance': _r(best[0]), 'from': _pt(best[1]), 'to': _pt(best[2]),
            'note': 'sampled from triangle centres of %s' % a}


def at(case, point, radius=None):
    """What is near a point: each patch within radius (default 3 target cell
    sizes) with the distance, closest point and surface normal there, and the
    distance to the nearest sharp edge."""
    s = surface(case)
    x = np.array(point, float)
    cs = [c for c in (s.cell_size(n) for n in s.names) if c]
    rad = float(radius) if radius else 3 * (min(cs) if cs else 1.0)
    near = []
    for r, name in enumerate(s.names):
        if not (s.region == r).any():
            continue
        d, cp, t = s.closest(r, x)
        if d <= rad:
            near.append({'patch': name, 'distance': _r(d), 'closestPoint': _pt(cp),
                         'normal': _pt(s.normal[t]), 'targetWallCellSize': s.cell_size(name) and _r(s.cell_size(name))})
    near.sort(key=lambda z: z['distance'])
    # nearest sharp edge (30 deg) or patch junction
    e, tl = s.edges()
    best = None
    for (p, q), ts in zip(e, tl):
        if len(ts) != 2:
            continue
        sharp = np.dot(s.normal[ts[0]], s.normal[ts[1]]) < math.cos(math.radians(30))
        junc = s.region[ts[0]] != s.region[ts[1]]
        if not (sharp or junc):
            continue
        a_, b_ = s.pts[p], s.pts[q]
        ab = b_ - a_
        tt = min(1.0, max(0.0, float(np.dot(x - a_, ab) / max(np.dot(ab, ab), 1e-300))))
        d = float(np.linalg.norm(x - (a_ + tt * ab)))
        if best is None or d < best[0]:
            best = (d, 'patch junction %s/%s' % (s.names[s.region[ts[0]]], s.names[s.region[ts[1]]])
                    if junc else 'sharp edge on %s' % s.names[s.region[ts[0]]])
    return {'point': _pt(x), 'radius': _r(rad), 'patches': near,
            'nearestEdge': best and {'distance': _r(best[0]), 'kind': best[1]}}


# ----------------------------------------------------------- viewer -------

def queue_file(work_root):
    """The GUI passes a per-session file (removed when the GUI closes)."""
    import os
    q = os.environ.get('MESHER_VIEWER_QUEUE')
    return Path(q) if q else Path(work_root) / '.mesher_gui_cache' / 'viewer_actions.json'


@contextmanager
def _queue(work_root):
    """The queue, held by one process at a time (the tools write it while the GUI reads it)."""
    f = queue_file(work_root)
    f.parent.mkdir(parents=True, exist_ok=True)
    with open(str(f) + '.lock', 'w') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        try:
            q = json.loads(f.read_text()) if f.exists() else []
        except ValueError:
            q = []
        yield f, q


def push_viewer_action(work_root, action):
    """Queue an action for the GUI's 3D viewer (the page picks it up while the assistant works)."""
    with _queue(work_root) as (f, q):
        q.append(action)
        f.write_text(json.dumps(q[-50:]))


def pop_viewer_actions(work_root):
    if not queue_file(work_root).exists():
        return []
    with _queue(work_root) as (f, q):
        if q:
            f.write_text('[]')
    return q


def save_viewer_camera(work_root, camera):
    """The camera of the GUI's 3D viewer when the user last wrote to the chat (viewer action getCamera)."""
    if not isinstance(camera, dict):
        return
    f = Path(str(queue_file(work_root)) + '.camera')
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(json.dumps(camera))


def viewer_camera(work_root):
    f = Path(str(queue_file(work_root)) + '.camera')
    try:
        return json.loads(f.read_text()) if f.exists() else None
    except ValueError:
        return None
