#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Mesher GUI server: a local web app for viewing meshes, editing settings,
running the mesher and talking to an AI assistant.

Dependencies: Python 3 standard library + the system VTK (python3-vtk9);
the browser loads three.js from a CDN. Nothing to install.

    python3 gui/server.py [--port 8765] [--work-root <repo>/cases]
    # then open http://localhost:8765

Private by default: listens on 127.0.0.1 only. --remote listens on all
interfaces and requires the printed access token (use it only behind an SSH
tunnel or a private network).

Settings, runs and reports go through the same functions as the MCP server
(tools/mesher_mcp/server.py), so the GUI and AI assistants share one code path.
"""
import argparse
import atexit
import shutil
import signal
import tempfile
import base64
import json
import os
import re
import secrets
import sys
import threading
import time
import traceback
import urllib.parse
import urllib.error
import urllib.request
from collections import OrderedDict
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
sys.path.insert(0, str(REPO / 'tools' / 'mesher_mcp'))
sys.path.insert(0, str(REPO / 'tools' / 'summary'))
sys.path.insert(0, str(REPO / 'tools' / 'schema'))

sys.path.append(str(REPO / 'tools'))
from cpu_allocation import physical_cpus  # noqa: E402
import server as mcp  # noqa: E402  (the MCP tool functions)
import geometry  # noqa: E402  (geometry tools and the 3D-view action queue)
sys.path.insert(0, str(HERE))
import prep  # noqa: E402  (the pre-processor tab)
import solve  # noqa: E402  (the solver and results tabs)

STATIC = HERE / 'static'
# Browser self-tests (tests/gui): a server started with MESHER_SELFTEST_DIR also serves that
# folder's scripts at /selftest/, which the page loads on ?selftest=<name>. Not set in normal use.
SELFTEST_DIR = Path(os.environ['MESHER_SELFTEST_DIR']).resolve() if os.environ.get('MESHER_SELFTEST_DIR') else None
# What the running self-tests have reported so far, by run id (test mode only): the page sends its checks as it
# makes them, the runner reads them here. So the runner knows the moment a test ends, and where one that hangs
# had got to.
SELFTEST_REPORTS = {}
TOKEN = None


# ------------------------------------------------------------ geometry ----

def b64(a, dtype):
    return base64.b64encode(np.ascontiguousarray(a, dtype=dtype).tobytes()).decode()


def polydata_payload(pd, cell_scalars=None):
    """Triangles for shading plus the original polygon edges for grid lines."""
    import vtk
    from vtk.util.numpy_support import numpy_to_vtk, vtk_to_numpy
    if cell_scalars:
        # carried to the triangles as cell data by the triangle filter
        src = pd
        pd = vtk.vtkPolyData()
        pd.ShallowCopy(src)
        for k, v in cell_scalars.items():
            arr = numpy_to_vtk(np.ascontiguousarray(v, dtype=np.float32), deep=True)
            arr.SetName('s_' + k)
            pd.GetCellData().AddArray(arr)
    tri = vtk.vtkTriangleFilter()
    tri.SetInputData(pd)
    tri.PassVertsOff()
    tri.PassLinesOff()
    tri.Update()
    t = tri.GetOutput()
    pts = vtk_to_numpy(t.GetPoints().GetData()) if t.GetNumberOfPoints() else np.zeros((0, 3))
    conn = vtk_to_numpy(t.GetPolys().GetData()).reshape(-1, 4)[:, 1:] if t.GetNumberOfCells() else np.zeros((0, 3), int)
    edges = vtk.vtkExtractEdges()
    edges.SetInputData(pd)
    edges.Update()
    e = edges.GetOutput()
    epts = vtk_to_numpy(e.GetPoints().GetData()) if e.GetNumberOfPoints() else np.zeros((0, 3))
    econn = vtk_to_numpy(e.GetLines().GetData()).reshape(-1, 3)[:, 1:] if e.GetNumberOfCells() else np.zeros((0, 2), int)
    out = {
        'positions': b64(pts, np.float32), 'triangles': b64(conn, np.uint32),
        'edgePositions': b64(epts, np.float32), 'edges': b64(econn, np.uint32),
        'nTriangles': int(len(conn)), 'nFaces': int(pd.GetNumberOfCells()),
    }
    if cell_scalars:
        out['triScalars'] = {}
        for k in cell_scalars:
            arr = t.GetCellData().GetArray('s_' + k)
            if arr is not None:
                v = vtk_to_numpy(arr)
                out['triScalars'][k] = b64(v, np.float32)
                out.setdefault('scalarRange', {})[k] = [float(v.min()), float(v.max())] if len(v) else [0, 1]
    return out


def bounds_of(arrays):
    if not arrays:
        return None
    a = np.concatenate([x for x in arrays if len(x)])
    return [a.min(0).tolist(), a.max(0).tolist()]


QUALITY_FIELDS = ('cellSkewness', 'cellNonOrtho', 'cellFaceTets')
_quality_lock = threading.Lock()


def quality_case(case):
    """The case's cache case (mcp.cache_case: mesh files and checkMesh sets
    linked one by one, so nothing a tool writes lands in the real case) with
    OpenFOAM's per-cell quality fields (meshQualityFields) in its 0/."""
    with _quality_lock:
        cache, _ = mcp.cache_case(case)
        if not all((cache / '0' / f).exists() for f in QUALITY_FIELDS):
            mcp.run_tool(cache, ['meshQualityFields'], cache / 'log.quality')
            if not all((cache / '0' / f).exists() for f in QUALITY_FIELDS):
                raise mcp.ToolError('meshQualityFields wrote no fields; see %s/log.quality' % cache)
    return cache


class MeshCache:
    """vtkOpenFOAMReader outputs per case, least recently used first out.
    The volume mesh is read from the quality cache case, with its fields."""

    def __init__(self, keep=2):
        self.keep = keep
        self.items = OrderedDict()
        self.lock = threading.Lock()

    def get(self, case, internal):
        import vtk
        key = (str(case), internal, os.path.getmtime(case / 'constant' / 'polyMesh' / 'owner'))
        with self.lock:
            if key in self.items:
                self.items.move_to_end(key)
                return self.items[key]
        source = quality_case(case) if internal else case
        foam = self.foam_file(source)
        r = vtk.vtkOpenFOAMReader()
        r.SetFileName(str(foam))
        r.UpdateInformation()
        r.SetDecomposePolyhedra(0)
        r.CreateCellToPointOff()
        for i in range(r.GetNumberOfPatchArrays()):
            n = r.GetPatchArrayName(i)
            r.SetPatchArrayStatus(n, int((n == 'internalMesh') == internal))
        for i in range(r.GetNumberOfCellArrays()):
            n = r.GetCellArrayName(i)
            r.SetCellArrayStatus(n, int(internal and n in QUALITY_FIELDS))
        r.Update()
        out = r.GetOutput()
        with self.lock:
            self.items[key] = out
            while len(self.items) > self.keep:
                self.items.popitem(last=False)
        return out

    @staticmethod
    def foam_file(case):
        foams = sorted(case.glob('*.foam'))
        if foams:
            return foams[0]
        f = case / (case.name + '.foam')
        f.touch()
        return f


MESHES = MeshCache()


def patch_blocks(mb):
    import vtk
    it = mb.NewIterator()
    it.InitTraversal()
    while not it.IsDoneWithTraversal():
        name = it.GetCurrentMetaData().Get(vtk.vtkCompositeDataSet.NAME())
        yield name, it.GetCurrentDataObject()
        it.GoToNextItem()


def patch_types(case):
    """OpenFOAM patch types from constant/polyMesh/boundary (wall, patch, ...)."""
    f = case / 'constant' / 'polyMesh' / 'boundary'
    text = re.sub(r'/\*.*?\*/|//[^\n]*', '', f.read_text(errors='replace'), flags=re.S) if f.exists() else ''
    return dict(re.findall(r'(\w+)\s*\{[^{}]*?\btype\s+(\w+)\s*;', text))


def api_patches(case):
    mb = MESHES.get(case, internal=False)
    types = patch_types(case)
    patches, all_pts = [], []
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy
    for name, ds in patch_blocks(mb):
        if ds is None or ds.GetNumberOfCells() == 0 or name == 'internalMesh':
            continue
        if not isinstance(ds, vtk.vtkPolyData):
            g = vtk.vtkGeometryFilter()
            g.SetInputData(ds)
            g.Update()
            ds = g.GetOutput()
        p = polydata_payload(ds)
        p['name'] = name
        p['type'] = types.get(name, 'patch')
        patches.append(p)
        all_pts.append(vtk_to_numpy(ds.GetPoints().GetData()))
    return {'patches': patches, 'bounds': bounds_of(all_pts)}


def internal_grid(case):
    mb = MESHES.get(case, internal=True)
    for name, ds in patch_blocks(mb):
        if name == 'internalMesh':
            return ds
    return mb.GetBlock(0)


def api_slice(case, origin, normal, mode):
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy
    grid = internal_grid(case)
    plane = vtk.vtkPlane()
    plane.SetOrigin(*origin)
    plane.SetNormal(*normal)
    if mode == 'cut':
        # One polygon per cut cell (a hex gives a quad). The cutter would
        # otherwise triangulate them, and those triangles would be drawn as
        # grid lines that are not in the mesh.
        cut = vtk.vtkCutter()
        cut.SetInputData(grid)
        cut.SetCutFunction(plane)
        cut.GenerateTrianglesOff()
        cut.Update()
        return polydata_payload(cut.GetOutput())
    # crinkle: whole cells cut by the plane
    ex = vtk.vtkExtractGeometry()
    ex.SetInputData(grid)
    ex.SetImplicitFunction(plane)
    ex.ExtractInsideOff()
    ex.ExtractBoundaryCellsOn()
    ex.ExtractOnlyBoundaryCellsOn()
    ex.Update()
    cells = ex.GetOutput()
    n = cells.GetNumberOfCells()
    # per-cell scalars: number of faces (hex 6, prism 5, polyhedra more), volume
    nfaces = np.zeros(n)
    for i in range(n):
        c = cells.GetCell(i)
        nfaces[i] = c.GetNumberOfFaces()
    vol = vtk.vtkCellSizeFilter()
    vol.SetInputData(cells)
    vol.ComputeVolumeOn()
    vol.ComputeAreaOff()
    vol.ComputeLengthOff()
    vol.ComputeVertexCountOff()
    vol.Update()
    volume = vtk_to_numpy(vol.GetOutput().GetCellData().GetArray('Volume'))
    geo = vtk.vtkGeometryFilter()
    geo.SetInputData(cells)
    geo.PassThroughCellIdsOn()
    geo.Update()
    surf = geo.GetOutput()
    src = vtk_to_numpy(surf.GetCellData().GetArray('vtkOriginalCellIds'))
    scal = {'faces': nfaces[src], 'logVolume': np.log10(np.maximum(np.abs(volume[src]), 1e-30))}
    for f, key in (('cellSkewness', 'skewness'), ('cellNonOrtho', 'nonOrtho'), ('cellFaceTets', 'faceTets')):
        arr = surf.GetCellData().GetArray(f)
        if arr is not None:
            scal[key] = vtk_to_numpy(arr).copy()
    surf.GetCellData().RemoveArray('vtkOriginalCellIds')
    payload = polydata_payload(surf, scal)
    payload['nCells'] = int(n)
    return payload


BAD_METRICS = {'skewness': 'cellSkewness', 'nonOrtho': 'cellNonOrtho', 'faceTets': 'cellFaceTets'}


def api_badcells(case, metric, threshold):
    """All cells whose metric is above the threshold (e.g. skewness > 3.5,
    face-tet failures > 0), as a surface to overlay in 3D."""
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy
    field = BAD_METRICS.get(metric)
    if field is None:
        raise mcp.ToolError('unknown metric %s' % metric)
    grid = internal_grid(case)
    th = vtk.vtkThreshold()
    th.SetInputData(grid)
    th.SetInputArrayToProcess(0, 0, 0, vtk.vtkDataObject.FIELD_ASSOCIATION_CELLS, field)
    if hasattr(th, 'SetUpperThreshold'):
        th.SetLowerThreshold(float(threshold) + 1e-12)
        th.SetUpperThreshold(1e30)
        th.SetThresholdFunction(vtk.vtkThreshold.THRESHOLD_BETWEEN)
    else:
        th.ThresholdBetween(float(threshold) + 1e-12, 1e30)
    th.Update()
    cells = th.GetOutput()
    n = cells.GetNumberOfCells()
    out = {'nCells': int(n), 'metric': metric, 'threshold': threshold}
    if n == 0:
        return out
    geo = vtk.vtkGeometryFilter()
    geo.SetInputData(cells)
    geo.Update()
    surf = geo.GetOutput()
    vals = vtk_to_numpy(surf.GetCellData().GetArray(field)).copy()
    out.update(polydata_payload(surf, {metric: vals}))
    # the worst cells' centres, for "fly to"
    cvals = vtk_to_numpy(cells.GetCellData().GetArray(field))
    order = np.argsort(-cvals)[:20]
    centres = []
    for i in order:
        b = cells.GetCell(int(i)).GetBounds()
        centres.append({'value': float(cvals[i]),
                        'at': [(b[0] + b[1]) / 2, (b[2] + b[3]) / 2, (b[4] + b[5]) / 2]})
    out['worst'] = centres
    return out


# surface readers shared with the assistant's geometry tools
from geometry import read_fms, read_stl_solids  # noqa: E402


_GEOM_CACHE = {}


def geometry_polydata(case):
    """(surface file, [(patch name, vtkPolyData)], all points) of the case's
    surfaceFile, cached by file and modification time."""
    import vtk
    from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray, vtk_to_numpy
    from foamdict import load
    md = load(case / 'system' / 'meshDict')
    sf = case / str(md.get('surfaceFile', '')).strip('"')
    if not sf.exists():
        raise mcp.ToolError('surface file %s not found' % sf)
    key = (str(sf.resolve()), sf.stat().st_mtime_ns)
    if key in _GEOM_CACHE:
        return _GEOM_CACHE[key]
    items = []
    split = None
    if sf.suffix.lower() == '.fms':
        split = read_fms(sf)
    elif sf.suffix.lower() == '.stl':
        split = read_stl_solids(sf)
    if split is not None:
        names, pts, tris = split
        for r, name in enumerate(names):
            sel = tris[tris[:, 3] == r][:, :3]
            if not len(sel):
                continue
            pd = vtk.vtkPolyData()
            p = vtk.vtkPoints()
            p.SetData(numpy_to_vtk(pts, deep=True))
            pd.SetPoints(p)
            cells = np.hstack([np.full((len(sel), 1), 3), sel]).ravel()
            ca = vtk.vtkCellArray()
            ca.SetCells(len(sel), numpy_to_vtkIdTypeArray(cells.astype(np.int64), deep=True))
            pd.SetPolys(ca)
            clean = vtk.vtkCleanPolyData()
            clean.SetInputData(pd)
            clean.Update()
            items.append((name, clean.GetOutput()))
        allpts = [pts]
    else:
        reader = {'.stl': vtk.vtkSTLReader, '.obj': vtk.vtkOBJReader,
                  '.vtk': vtk.vtkPolyDataReader}.get(sf.suffix.lower())
        if reader is None:
            raise mcp.ToolError('cannot display %s files yet' % sf.suffix)
        r = reader()
        r.SetFileName(str(sf))
        r.Update()
        items.append((sf.stem, r.GetOutput()))
        allpts = [vtk_to_numpy(r.GetOutput().GetPoints().GetData())]
    _GEOM_CACHE.clear()
    _GEOM_CACHE[key] = (sf, items, allpts)
    return _GEOM_CACHE[key]


def api_geometry(case):
    """The input surface named by surfaceFile, split by patch/region."""
    sf, items, allpts = geometry_polydata(case)
    out = []
    for name, pd in items:
        item = polydata_payload(pd)
        item['name'] = name
        out.append(item)
    return {'patches': out, 'bounds': bounds_of(allpts), 'file': str(sf)}


def patch_sizes(case, overrides=None, md=None):
    """Wall cell size per surface patch as the mesher will make it: the
    smallest of maxCellSize, boundaryCellSize and the patch's localRefinement
    cellSize (overrides: pending edits, patch -> size), rounded down to the
    octree size maxCellSize / 2^k. md: the settings to use in place of the
    saved meshDict (pending edits already applied)."""
    from foamdict import load
    if md is None:
        md = load(case / 'system' / 'meshDict')
    num = lambda v: float(v) if v not in (None, '') else None
    maxc = num(md.get('maxCellSize'))
    if not maxc:
        raise mcp.ToolError('meshDict has no maxCellSize')
    bnd = num(md.get('boundaryCellSize'))
    local = md.get('localRefinement') or {}
    _, items, _ = geometry_polydata(case)
    out = {}
    import vtk
    for name, _pd in items:
        target = None
        src = 'maxCellSize'
        entry = local.get(name) if isinstance(local, dict) else None
        pattern = None
        if entry is None and isinstance(local, dict):
            # an entry whose name is a pattern ("blade.*") covers the patches it matches
            for key, val in local.items():
                k = str(key)
                if len(k) > 1 and k[0] == '"' and k[-1] == '"' and isinstance(val, dict):
                    try:
                        if re.fullmatch(k[1:-1], name):
                            entry, pattern = val, k[1:-1]
                            break
                    except re.error:
                        pass
        if isinstance(entry, dict) and entry.get('cellSize') is not None:
            target, src = num(entry['cellSize']), 'localRefinement'
        if overrides and name in overrides:
            # a pending edit; None removes the patch's target
            target = float(overrides[name]) if overrides[name] else None
            src = 'pending edit'
        want = maxc
        if bnd and bnd < want:
            want, wsrc = bnd, 'boundaryCellSize'
        else:
            wsrc = 'maxCellSize'
        if target and target < want:
            want, wsrc = target, src
        k = 0
        while maxc / 2 ** k > want * (1 + 1e-9) and k < 40:
            k += 1
        out[name] = {'target': target, 'source': src, 'governedBy': wsrc,
                     'size': maxc / 2 ** k, 'level': k,
                     'maxCellSize': maxc, 'boundaryCellSize': bnd,
                     'pattern': pattern, 'minCellSize': num(md.get('minCellSize')),
                     'patchMin': num(entry.get('minCellSize')) if isinstance(entry, dict) else None,
                     'thickness': num(entry.get('refinementThickness')) if isinstance(entry, dict) else None}
        # the patch's area, and the number of wall cells that size asks for on it
        try:
            mp = vtk.vtkMassProperties()
            tri = vtk.vtkTriangleFilter()
            tri.SetInputData(_pd)
            tri.Update()
            mp.SetInputData(tri.GetOutput())
            area = float(mp.GetSurfaceArea())
            out[name]['area'] = area
            out[name]['wallCells'] = area / (out[name]['size'] ** 2)
        except Exception:
            pass
    return out


def api_tessellate(case, patch, size=None):
    """Preview of the wall cells on one patch: the octree grid at the patch's
    cell size (maxCellSize / 2^k, placed as cfMesh places its root box) cut
    with the patch surface. The real faces follow these lines closely; the
    mesher then snaps them to the surface and adds layers."""
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy
    sizes = patch_sizes(case, {patch: size} if size else None)
    if patch not in sizes:
        raise mcp.ToolError('no patch %s in the surface' % patch)
    info = sizes[patch]
    h = info['size']
    maxc = info['maxCellSize']
    sf, items, allpts = geometry_polydata(case)
    pd = dict(items)[patch]
    allp = np.concatenate(allpts)
    lo, hi = allp.min(0), allp.max(0)
    c = (lo + hi) / 2
    extent = float((hi - lo).max()) + 0.5 * maxc
    g = 0
    while extent / 2 ** g >= maxc * (1 - 1e-12):
        g += 1
    origin = c - 0.5 * maxc * 2 ** g
    b = np.array(pd.GetBounds()).reshape(3, 2)
    planes = []
    for ax in range(3):
        i0 = int(np.floor((b[ax, 0] - origin[ax]) / h))
        i1 = int(np.ceil((b[ax, 1] - origin[ax]) / h))
        planes.append((ax, [origin[ax] + i * h for i in range(i0, i1 + 1)]))
    nplanes = sum(len(v) for _, v in planes)
    if nplanes > 20000:
        raise mcp.ToolError('%d grid planes across this patch at %.4g: too fine to preview the whole '
                            'patch (use a larger size, or isolate a smaller patch)' % (nplanes, h))
    segs = []
    nseg = 0
    for ax, vals in planes:
        pl = vtk.vtkPlane()
        n = [0, 0, 0]
        n[ax] = 1
        pl.SetNormal(n)
        pl.SetOrigin(0, 0, 0)
        cut = vtk.vtkCutter()
        cut.SetCutFunction(pl)
        cut.SetInputData(pd)
        for i, v in enumerate(vals):
            cut.SetValue(i, v)
        cut.Update()
        o = cut.GetOutput()
        if not o.GetNumberOfCells():
            continue
        P = vtk_to_numpy(o.GetPoints().GetData())
        L = vtk_to_numpy(o.GetLines().GetData())
        # lines come as (2, a, b) cells
        L = L.reshape(-1, 3)[:, 1:]
        segs.append(P[L].reshape(-1, 3))
        nseg += len(L)
        if nseg > 600000:
            raise mcp.ToolError('more than 600k grid lines on this patch at %.4g: too fine to preview' % h)
    seg = np.concatenate(segs) if segs else np.zeros((0, 3))
    return dict(info, patch=patch, nSegments=int(len(seg) // 2), segments=b64(seg, np.float32))


def surface_patch_types(case, md, names):
    """Type each surface patch will have in the mesh: the surface file's own (.fms),
    then renameBoundary (defaultType, and newPatchNames by name or pattern). None: unknown."""
    out = {n: None for n in names}
    sf = case / str(md.get('surfaceFile', '')).strip('"')
    if sf.suffix.lower() == '.fms' and sf.exists():
        m = re.search(r'\d+\s*\(([^()]*)\)', sf.read_text(errors='replace')[:200000])
        if m:
            w = m.group(1).split()
            for n, ty in zip(w[0::2], w[1::2]):
                if n in out:
                    out[n] = ty
    rb = md.get('renameBoundary') if isinstance(md.get('renameBoundary'), dict) else {}
    if rb.get('defaultType'):
        out = {k: str(rb['defaultType']) for k in out}
    new = rb.get('newPatchNames') if isinstance(rb.get('newPatchNames'), dict) else {}
    for name, v in new.items():
        ty = v.get('newType') or v.get('type') if isinstance(v, dict) else None
        if not ty:
            continue
        key = str(name).strip('"')
        for k in out:
            try:
                if k == key or re.fullmatch(key, k):
                    out[k] = str(ty)
            except re.error:
                pass
    return out


def api_layer_plan(case, pending=None, mesher=None, written_names=False):
    """What the boundary-layer settings will give on every layered patch (first layer,
    ratio, stack, jump to the next cell) and warnings, with the GUI's unsaved edits applied;
    and what the last run actually made (run_summary.json: layerReport)."""
    from foamdict import load
    import layer_plan
    md = load(case / 'system' / 'meshDict')
    for k, v in (pending or {}).items():
        try:
            mcp.set_path(md, k, v)
        except mcp.ToolError:
            pass
    try:
        sizes = patch_sizes(case, None, md)
        bounds = bounds_of(geometry_polydata(case)[2])
    except mcp.ToolError as e:
        return {'error_text': str(e), 'patches': {}, 'warnings': [], 'notes': []}
    types = surface_patch_types(case, md, list(sizes))
    mesher = mesher if mesher in mcp.MESHERS else mcp.case_mesher(case)
    plan = layer_plan.plan(md, {n: {'size': v['size'], 'type': types.get(n)} for n, v in sizes.items()}, bounds, mesher)
    if written_names:
        from boundary_audit import patch_mapping
        try:
            mapping, _, _ = patch_mapping(plan['patches'], [], md, {})
        except (ValueError, re.error):
            mapping = {}
        for name, spec in plan['patches'].items():
            spec['meshPatch'] = mapping.get(name)
    summary = mcp.read_summary(case) or {}
    plan['measured'] = summary.get('layerReport') or {}
    return plan


# -------------------------------------------------------- saving settings ----

def api_save_settings(body):
    """Write a proposal's edits into its own case (the GUI user only; the
    assistant's tools always make a new case folder). The edits are applied
    to the meshDict as it is now, and the old file is kept as
    system/meshDict.<time>.bak."""
    import datetime
    f = mcp.PROPOSALS / (str(body.get('proposal', '')) + '.json')
    if not re.fullmatch(r'[0-9T_a-f]+', str(body.get('proposal', ''))) or not f.exists():
        raise mcp.ToolError('unknown proposal')
    prop = json.loads(f.read_text())
    case = mcp.case_dir(prop['case'])
    if mcp.is_running(case) or mesher_alive_in(case):
        raise mcp.ToolError('the mesher is running in this case; save when it has finished')
    md = case / 'system' / 'meshDict'
    from foamdict import edit_text, loads
    text = md.read_text()
    want = loads(text)
    for k, v in prop['edits'].items():
        mcp.set_path(want, k, v)

    def pruned(d):      # empty sub-dictionaries mean the same as none
        if not isinstance(d, dict):
            return d
        out = {k: pruned(v) for k, v in d.items()}
        return {k: v for k, v in out.items() if v != {}}
    # edit only the changed entries (comments and layout stay); if the result
    # does not read back as intended, write the whole file instead
    new = edit_text(text, prop['edits'])
    try:
        exact = pruned(loads(new)) == pruned(want)
    except ValueError:
        exact = False
    if not exact:
        new = mcp.dumps(want)
    stamp = datetime.datetime.now().strftime('%Y%m%dT%H%M%S')
    backup = md.with_name('meshDict.%s.bak' % stamp)
    backup.write_text(text)
    tmp = md.with_name('meshDict.tmp')
    tmp.write_text(new)
    tmp.replace(md)
    return {'case': str(case), 'backup': str(backup.relative_to(case)), 'saved': len(prop['edits']),
            'layoutKept': exact}


# ------------------------------------------------------------------ logs ----

LOG_FILES = ('log.cartesianMesh', 'log.checkMesh', 'log.checkMesh.all')
# lines that say what the mesher is doing (the rest is per-step diagnostics)
KEY_LINE = re.compile(
    r'^(Creating|Generating|Starting|Finished|Quality (pass|loop)|gapFill|Gap (detection|pair|action)|Root box|'
    r'Requested cell size|Writing|Mesh OK|Failed \d+ mesh|\s*--> FOAM|FOAM (FATAL|Warning)|.*\bERROR\b|'
    r'Execution|ExecutionTime|End\b|Smoothing|Optimi[sz]|Untangl|Extracting|Mapping|Adding|Removing|'
    r'Checking|Calculating|Constructing|Refining|Number of|Run summary|\*\*\*|Boundary layers?|'
    r'Selecting|Reading|Surface|Mesh (stats|has)|Face-tet repair|Skew|Fold|Crease|Layer|Octree|Polyhedral|Topological|Geometric|'
    r'Rollback|Rejected|Accepted|Kept|Pass \d|\s+(cells|points|faces|internal faces):|Max skewness|\s+refinement step|'
    r'\s*Mesh non-orthogonality|.*(highly skew|severely non-orthogonal)|STATUS)', re.I)


# mesh-editing chatter that says nothing about progress
NOISE_LINE = re.compile(r'^(Finished )?(removing|adding|reordering|renumbering|Removing|Adding|Reordering|Renumbering)'
                        r'( selected)? (faces|cells|boundary faces|the mesh)', re.I)


def mesher_alive_in(case):
    """A cartesianMesh or checkMesh process working in this case folder,
    however it was started (from the app, the runner or a terminal)."""
    want = str(Path(case).resolve())
    for d in Path('/proc').iterdir():
        if not d.name.isdigit():
            continue
        try:
            if (d / 'comm').read_text().strip() in ('cartesianMesh', 'cartesian2DMesh', 'checkMesh') and \
                    os.readlink(d / 'cwd') == want:
                return True
        except OSError:
            continue
    return False


def api_log(case, name='log.cartesianMesh', offset=-1, key=True):
    """New log text since offset (bytes). offset < 0: the end of the log
    (key lines: the last 400 of the whole file; all lines: the last 64 kB).
    key: only lines that say what the mesher is doing."""
    if name not in LOG_FILES:
        raise mcp.ToolError('unknown log %s' % name)
    f = case / name
    out = {'file': name, 'running': bool(mcp.is_running(case)) or mesher_alive_in(case),
           'available': [n for n in LOG_FILES if (case / n).exists()]}
    st = case / 'STATUS'
    out['status'] = st.read_text().strip() if st.exists() else None
    if not f.exists():
        out.update(offset=0, size=0, lines=[], skipped=0)
        return out
    size = f.stat().st_size
    skipped = 0
    if offset < 0 or offset > size:
        start = 0 if key else max(0, size - (64 << 10))
        limit = 400
    else:
        start = offset
        limit = 2000
        cap = (4 << 20) if key else (256 << 10)      # catching up: skip what is too far behind
        if size - start > cap:
            skipped = size - cap - start
            start = size - cap
    with open(f, 'rb') as fh:
        fh.seek(start)
        data = fh.read(size - start)
    # whole lines only (the last one may still be written); align after a skip
    end = data.rfind(b'\n') + 1
    data = data[:end]
    if (start > 0 and (offset < 0 or skipped)) and b'\n' in data:
        cut = data.index(b'\n') + 1
        data = data[cut:]
    lines = data.decode('utf-8', 'replace').splitlines()
    if key:
        lines = [l for l in lines if KEY_LINE.match(l) and not NOISE_LINE.match(l)]
    out.update(offset=start + (end if end else 0) if end else start, size=size,
               lines=lines[-limit:], skipped=skipped)
    return out


# ------------------------------------------------------------ new cases ----
# (in the tool server, so that the assistant's new_case tool makes a case exactly as this does)

GEOMETRY_TYPES = mcp.GEOMETRY_TYPES
geometry_info = mcp.geometry_info
api_new_case = mcp.new_case


def read_meshdict(case):
    """The case's meshDict; a file that cannot be read gives an error that says where and what to do."""
    from foamdict import load
    f = case / 'system' / 'meshDict'
    try:
        return load(f)
    except (ValueError, KeyError, IndexError) as e:
        hint = ''
        try:
            lines = f.read_text(errors='replace').splitlines()
            for i, line in enumerate(lines[:-1]):
                m = re.match(r'^\s*([A-Za-z_][\w.:-]*(?:\s+[A-Za-z_][\w.:-]*)+)\s*$', line)
                if m and lines[i + 1].strip() == '{':
                    hint = ' Line %d: the block "%s" has spaces in its name; give each name a block of its own.' % (i + 1, m.group(1))
                    break
            if not hint and (sum(x.count('{') for x in lines) != sum(x.count('}') for x in lines)):
                hint = ' It has %d opening and %d closing braces.' % (sum(x.count('{') for x in lines), sum(x.count('}') for x in lines))
        except OSError:
            pass
        baks = sorted(q.name for q in f.parent.glob('meshDict.*.bak'))
        raise mcp.ToolError('system/meshDict of this case cannot be read (%s).%s%s' % (
            e, hint, ' The last saved copy before it is system/%s.' % baks[-1] if baks else ''))


def physical_cores():
    """Count available physical cores in this workstation or scheduler allocation."""
    return len(physical_cpus())


def local_path(text):
    """A path as typed or pasted into the page. The Windows forms of a path on this machine (the WSL share
    path, which starts with two backslashes and wsl.localhost or wsl$, and a drive path such as C:\\...) become
    the path as this machine has it; quotes round it are dropped."""
    import re as _re
    t = str(text or '').strip().strip('"').strip("'").strip()
    m = _re.match(r'^[\\/]{2}(?:wsl\.localhost|wsl\$)[\\/][^\\/]+(.*)$', t, _re.I)
    if m:
        return m.group(1).replace('\\', '/') or '/'
    m = _re.match(r'^([A-Za-z]):[\\/](.*)$', t)
    if m:
        return '/mnt/%s/%s' % (m.group(1).lower(), m.group(2).replace('\\', '/'))
    return t


def api_prep_browse(where):
    """The folders and geometry files in a folder of this machine, for the page's Open dialog.
    where: a folder, or a file (its folder is listed), in any form local_path takes; empty: the work folder."""
    d = Path(local_path(where) or str(mcp.WORK_ROOT)).expanduser()
    if d.is_file():
        d = d.parent
    if not d.is_dir():
        raise prep.PrepError('no such folder: %s' % d)
    d = d.resolve()
    folders, files = [], []
    try:
        entries = sorted(d.iterdir(), key=lambda e: e.name.lower())
    except OSError as e:
        raise prep.PrepError('cannot read %s: %s' % (d, e.strerror or e))
    for e in entries:
        if e.name.startswith('.'):
            continue
        try:
            if e.is_dir():
                folders.append(e.name)
            elif e.suffix.lower() in prep.OPEN_TYPES:
                files.append({'name': e.name, 'size': e.stat().st_size, 'cad': e.suffix.lower() in prep.CAD_TYPES})
        except OSError:
            continue
    return {'dir': str(d), 'parent': str(d.parent) if d.parent != d else None, 'folders': folders, 'files': files,
            'work': str(mcp.WORK_ROOT), 'cadImport': prep.cad_available()}


def api_prep_post(action, body):
    """The pre-processor's actions: open a geometry (a path on this machine, an
    upload, or a case's surface), apply an operation, undo, export."""
    if action == 'open':
        fine = {'per_circle': int(body.get('perCircle') or 48), 'max_size': float(body.get('maxSize') or 0.05)}
        if body.get('upload'):
            src = (mcp.WORK_ROOT / '.uploads' / body['upload']).resolve()
            if (mcp.WORK_ROOT / '.uploads') not in src.parents or not src.is_file():
                raise prep.PrepError('upload not found; send the file again')
            try:
                return prep.open_file(src, **fine)
            finally:
                # the surface is in memory now; the uploaded copy is not kept
                import shutil
                shutil.rmtree(src.parent, ignore_errors=True)
        if body.get('case'):
            from foamdict import load
            case = mcp.case_dir(body['case'])
            md = load(case / 'system' / 'meshDict')
            return prep.open_file(case / str(md.get('surfaceFile', '')).strip('"'))
        if body.get('path'):
            return prep.open_file(local_path(body['path']), **fine)
        raise prep.PrepError('choose a geometry file')
    if action == 'op':
        args = dict(body.get('args') or {})
        if body.get('op') == 'add_file':
            # the file to add: an upload, or a file on this machine
            if args.get('upload'):
                src = (mcp.WORK_ROOT / '.uploads' / args.pop('upload')).resolve()
                if (mcp.WORK_ROOT / '.uploads') not in src.parents or not src.is_file():
                    raise prep.PrepError('upload not found; send the file again')
                args['path'] = str(src)
                try:
                    return prep.apply('add_file', args)
                finally:
                    import shutil
                    shutil.rmtree(src.parent, ignore_errors=True)
            src = Path(local_path(args.get('path', ''))).expanduser().resolve()
            if not src.is_file():
                raise prep.PrepError('no such file: %s' % src)
            if src.suffix.lower() not in prep.OPEN_TYPES:
                raise prep.PrepError('geometry must be one of %s' % ', '.join(prep.OPEN_TYPES))
            args['path'] = str(src)
        return prep.apply(body.get('op'), args)
    if action == 'undo':
        return prep.undo()
    if action == 'export':
        if body.get('folder'):
            body = dict(body, folder=local_path(body['folder']))
        return prep.export(body, mcp.WORK_ROOT, api_new_case)
    raise prep.PrepError('unknown pre-processor action %s' % action)


def api_problems(case):
    d = case / 'postProcessing' / 'checkMesh' / 'constant'
    return sorted(p.stem for p in d.glob('*.vtk')) if d.exists() else []


def api_problem(case, name):
    import vtk
    f = case / 'postProcessing' / 'checkMesh' / 'constant' / (Path(name).name + '.vtk')
    if not f.exists():
        raise mcp.ToolError('no problem set %s' % name)
    r = vtk.vtkPolyDataReader()
    r.SetFileName(str(f))
    r.Update()
    pd = r.GetOutput()
    if pd.GetNumberOfCells() == 0:
        ug = vtk.vtkUnstructuredGridReader()
        ug.SetFileName(str(f))
        ug.Update()
        g = vtk.vtkGeometryFilter()
        g.SetInputData(ug.GetOutput())
        g.Update()
        pd = g.GetOutput()
    out = polydata_payload(pd)
    out['name'] = name
    return out


# ------------------------------------------------------------- settings ----

def api_guide(search=None):
    """The plain-language guide (docs/GUIDE.md) as sections; with search words, only the sections
    that mention all of them."""
    f = HERE.parent / 'docs' / 'GUIDE.md'
    if not f.exists():
        return {'sections': [], 'note': 'docs/GUIDE.md is missing'}
    parts = re.split(r'(?m)^(?=#{1,2} )', f.read_text(errors='replace'))
    out = []
    for part in parts:
        m = re.match(r'(#{1,2}) (.*)\n', part)
        if not m:
            continue
        out.append({'level': len(m.group(1)), 'title': m.group(2).strip(), 'text': part[m.end():].strip()})
    words = (search or '').lower().split()
    if words:
        out = [x for x in out if all(w in (x['title'] + ' ' + x['text']).lower() for w in words)]
    return {'sections': out}


def api_schema():
    return [{k: v for k, v in e.items() if k != 'readAt'} | {'readAt': e.get('readAt', [])[:2]}
            for e in mcp.schema().entries]


def _local_only():
    if REMOTE:
        raise mcp.ToolError('Browsing folders works only when the GUI runs on this machine (not with --remote). '
                            'List case folders in %s instead.' % mcp.ROOTS_CONFIG)


def _has_cases(folder, budget=300):
    """Whether a folder holds cases one or two levels down (a quick look, not a full search)."""
    try:
        for c in folder.iterdir():
            if budget <= 0:
                return False
            budget -= 1
            if c.name.startswith('.') or not c.is_dir():
                continue
            if (c / 'system' / 'meshDict').exists():
                return True
            for g in c.iterdir():
                budget -= 1
                if budget <= 0:
                    return False
                if not g.name.startswith('.') and (g / 'system' / 'meshDict').exists():
                    return True
    except OSError:
        pass
    return False


def api_roots():
    return {'roots': [{'path': str(r), 'default': i == 0, 'missing': not r.is_dir()} for i, r in enumerate(mcp.WORK_ROOTS)],
            'kept': mcp.ROOTS_FROM_CONFIG}


def api_browse(path):
    """One folder for the folder browser: its subfolders, which of them are cases."""
    _local_only()
    mcp.sync_case_roots()
    p = (Path(path).expanduser() if path else Path.home()).resolve()
    if not p.is_dir():
        raise mcp.ToolError('not a folder: %s' % p)
    entries = []
    try:
        children = sorted(p.iterdir(), key=lambda c: c.name.lower())
    except OSError as e:
        raise mcp.ToolError('cannot read %s: %s' % (p, e.strerror or e))
    for c in children:
        if c.name.startswith('.') or re.fullmatch(r'processor\d+', c.name):
            continue
        try:
            if not c.is_dir():
                continue
            e = {'name': c.name, 'path': str(c), 'case': (c / 'system' / 'meshDict').exists()}
            if e['case']:
                line = mcp.summary_line(c)
                e.update(status=line['status'], cells=line['cells'],
                         solved=any(t.is_dir() and re.fullmatch(r'[0-9.eE+-]+', t.name) and t.name != '0' for t in c.iterdir()))
            else:
                e['hasCases'] = _has_cases(c)
        except OSError:
            continue
        entries.append(e)
        if len(entries) >= 1000:
            break
    is_case = (p / 'system' / 'meshDict').exists()
    below = 0
    if not is_case:
        below = sum(1 for md in list(p.glob('*/system/meshDict')) + list(p.glob('*/*/system/meshDict'))
                    if 'processor' not in str(md) and '/runs/' not in str(md))
    out = api_roots()
    out.update(path=str(p), parent=str(p.parent) if p.parent != p else None, home=str(Path.home()),
               isCase=is_case, casesBelow=below, inList=mcp.root_of(p) is not None, entries=entries)
    return out


def api_roots_post(body):
    _local_only()
    kept = None
    if body.get('add'):
        r, kept = mcp.add_case_root(body['add'])
    elif body.get('remove'):
        r, kept = mcp.remove_case_root(body['remove'])
    else:
        raise mcp.ToolError('nothing to do')
    out = api_roots()
    out['folder'] = str(r)
    return out


_boundary_policy_lock = threading.Lock()


def boundary_policy(path):
    data = json.loads(path.read_text()) if path.exists() else {}
    if not isinstance(data, dict) or any(type(data.get(k, False)) is not bool
                                          for k in ('connectivity', 'includePatchConnectivity')):
        raise ValueError('Invalid connectivity settings in system/boundaryAcceptance.json')
    return data


def policy_mode(data):
    if not data.get('connectivity'):
        return 'off'
    return 'patches' if data.get('includePatchConnectivity', True) else 'whole'


def boundary_policy_info(case):
    path = case / 'system/boundaryAcceptance.json'
    try:
        return {'mode': policy_mode(boundary_policy(path)), 'readOnly': path.is_symlink()}
    except (OSError, ValueError) as error:
        return {'error': str(error), 'readOnly': True}


def save_boundary_mode(body):
    case = mcp.case_dir(body['case'])
    mode = body['mode']
    if mode not in ('off', 'whole', 'patches'):
        raise mcp.ToolError('Unknown boundary connectivity check')
    path = case / 'system/boundaryAcceptance.json'
    with _boundary_policy_lock:
        if path.is_symlink() or mcp.is_running(case) or mesher_alive_in(case):
            raise mcp.ToolError('Edit a local policy while the case is idle')
        data = boundary_policy(path)
        if policy_mode(data) != body.get('previous'):
            raise mcp.ToolError('The boundary policy changed. Reopen the case to refresh it.')
        for key in ('connectivity', 'includePatchConnectivity'):
            data.pop(key, None)
        if mode != 'off':
            data['connectivity'] = True
            if mode == 'whole':
                data['includePatchConnectivity'] = False
        if not data or data == {'gaps': []}:
            path.unlink(missing_ok=True)
        else:
            with tempfile.NamedTemporaryFile(mode='w', dir=path.parent, delete=False) as tmp:
                temp = Path(tmp.name)
                try:
                    json.dump(data, tmp, indent=2, allow_nan=False)
                    tmp.write('\n')
                    tmp.flush()
                    if path.exists():
                        shutil.copymode(path, temp)
                    temp.replace(path)
                finally:
                    temp.unlink(missing_ok=True)
    return {'mode': mode}


def api_case(case):
    summary = mcp.read_summary(case)
    status = (case / 'STATUS').read_text().strip() if (case / 'STATUS').exists() else None
    change = case / 'CHANGE.json'
    return {
        'case': str(case), 'status': status, 'summary': summary,
        'boundaryPolicy': boundary_policy_info(case),
        'problems': api_problems(case),
        'hasMesh': (case / 'constant' / 'polyMesh' / 'owner').exists(),
        'running': mcp.is_running(case) or mesher_alive_in(case),
        'mesher': mcp.case_mesher(case),
        'change': json.loads(change.read_text()) if change.exists() else None,
    }


# --------------------------------------------------------------- AI chat ----

AI_SYSTEM = """You are the assistant inside a cfMesh-based mesher GUI. You help the user
understand and change mesh settings, run the mesher and interpret results. Use the tools:
quality_report and locate for results, get_settings / explain_setting for settings,
propose_change then (only after the user agrees) apply_change for changes; apply_change always
creates a new case folder. Hard gate: regular checkMesh passes; skewness target 3.5, limit 3.8.
checkMesh -allGeometry -allTopology is tracked, not gating.
Boundary layers: judge coverage with layer_coverage (by wall area: share with at least one
layer and with all layers, first-cell height); the point-based figure in the run summary
reads high.
Geometry: geometry_summary (patches, sizes, open edges, sharp edges, patch junctions),
geometry_gaps (narrow gaps and cells across), geometry_measure and geometry_at answer questions
about the input surface. Show what you mean in the user's 3D view with the viewer tool
(highlight patches, markers at points, camera to a place); suggest refinement regions with
viewer proposeShape - the user sees the shape, can drag it, and applies it as a pending edit.
Explaining: many users are not meshing specialists. When they ask why something happens,
which method or setting to choose, what a term or a number means, or whether a result can be
trusted, read the guide first (app_help, topic guide, with search words) and answer from it in
plain words: say what it means for their case, give the measured numbers and the limits the
guide states, and say so when the guide does not cover the question instead of guessing. Name
which wall method a case uses (snapped, cut cells or offset layers) whenever it matters.
For a single setting use explain_setting: besides the summary and help it returns, where written,
use (when to use it and when to leave it alone), pros, cons and typical. Give those in your own
plain words; if a setting has no such notes yet, say that its effect has not been written up.
Flow solver (the Solve tab): read the setup and its problems first (solver_get, solver_problems,
solver_explain for one setting), say in words what you would change and why, and change it with
solver_set only after the user agrees; then check the problems it returns. The solver setup is a
settings file the user edits all the time, so solver_set changes it in place (it is not a mesh).
solver_write writes the OpenFOAM files, solver_start runs the case on the number of cores in its
setup (run.cores: say how many before starting), solver_status follows the run. Name how the
case's walls were meshed (solver_get gives it: snapped, cut cells or offset layers) where it
matters for the answer, e.g. wall treatment and y+.
Pre-processing (the Pre-processor tab): prep_inspect reads a geometry file or a case's surface
and previews operations without writing; prep_apply writes the result where the tab's export
puts it (and can make a new case from it); new_case starts a case from a geometry file. The
user's files are never changed; propose first, act after the user agrees.
Be concise. The current case is: {case}"""


# Assistant settings (provider, model, endpoint, key) live only in this
# server's memory: nothing AI is written to disk, and closing the GUI forgets
# everything, so the user signs in again each session. Keys are never sent
# back to the browser and are not taken from environment variables.
# Per-session scratch (the CLI tool config, the 3D-view action queue, the CLI
# working folder) lives in a private temporary folder removed on exit.
_AI_STATE = {}
AI_TMP = Path(tempfile.mkdtemp(prefix='mesher-ai-'))
os.chmod(AI_TMP, 0o700)
os.environ['MESHER_VIEWER_QUEUE'] = str(AI_TMP / 'viewer_actions.json')


def _ai_cleanup(*_):
    shutil.rmtree(AI_TMP, ignore_errors=True)


atexit.register(_ai_cleanup)
# settings files of earlier versions: removed, nothing AI is kept between sessions
for _old in (Path.home() / '.config' / 'mesher-gui' / 'ai.json',
             Path.home() / '.config' / 'mesher-gui' / 'mcp.json'):
    try:
        _old.unlink()
    except OSError:
        pass
AI_DEFAULTS = {
    'anthropic': {'model': 'claude-opus-5-5', 'baseUrl': 'https://api.anthropic.com'},
    'openai': {'model': '', 'baseUrl': 'https://api.openai.com/v1'},
    # subscription providers: the official CLIs, logged in with your plan
    'claude-code': {'model': '', 'baseUrl': ''},
    'codex': {'model': '', 'baseUrl': ''},
}
CLI_OF = {'claude-code': 'claude', 'codex': 'codex'}


def ai_file():
    return dict(_AI_STATE)


def ai_config():
    f = ai_file()
    cfg = {'provider': f.get('provider', 'anthropic'), 'model': f.get('model', ''),
           'baseUrl': f.get('baseUrl', ''),
           'access': f.get('access', 'read')}     # read: diagnose and explain only
    d = AI_DEFAULTS.get(cfg['provider'], AI_DEFAULTS['anthropic'])
    cfg['model'] = cfg['model'] or d['model']
    cfg['baseUrl'] = cfg['baseUrl'] or d['baseUrl']
    cfg['key'] = (f.get('keys') or {}).get(cfg['provider'], '')
    return cfg


def ai_public(cfg=None):
    import shutil as _sh
    cfg = cfg or ai_config()
    local = any(h in cfg['baseUrl'] for h in ('localhost', '127.0.0.1', '[::1]'))
    if cfg['provider'] in CLI_OF:
        cli = _sh.which(CLI_OF[cfg['provider']]) or str(Path.home() / '.local' / 'bin' / CLI_OF[cfg['provider']])
        ready = Path(cli).exists()
        return {'provider': cfg['provider'], 'model': cfg['model'], 'baseUrl': '', 'hasKey': False,
                'keyHint': '', 'ready': ready, 'local': False, 'subscription': True,
                'cli': cli if ready else None, 'access': cfg['access']}
    return {'provider': cfg['provider'], 'model': cfg['model'], 'baseUrl': cfg['baseUrl'],
            'hasKey': bool(cfg['key']), 'keyHint': ('…' + cfg['key'][-4:]) if cfg['key'] else '',
            'ready': bool(cfg['model']) and (bool(cfg['key']) or local), 'local': local,
            'subscription': False, 'access': cfg['access']}


def ai_save(body):
    old = ai_file()
    provider = body.get('provider', old.get('provider', 'anthropic'))
    if provider not in AI_DEFAULTS:
        raise mcp.ToolError('unknown provider %s' % provider)
    keys = dict(old.get('keys') or {})          # one key per provider, kept when switching
    if body.get('key') == '-':
        keys.pop(provider, None)
    elif body.get('key'):
        keys[provider] = body['key'].strip()
    access = body.get('access', old.get('access', 'read'))
    if access not in ('read', 'write'):
        raise mcp.ToolError('access must be read or write')
    new = {'provider': provider, 'model': body.get('model', '').strip(),
           'baseUrl': body.get('baseUrl', '').strip(), 'keys': keys, 'access': access}
    _AI_STATE.clear()
    _AI_STATE.update(new)          # memory only
    return ai_public()


def api_ai_models():
    """The models the saved key can use, asked from the provider (so names
    are never guessed or out of date)."""
    cfg = ai_config()
    if cfg['provider'] == 'openai':
        url = cfg['baseUrl'].rstrip('/') + '/models'
        headers = {'authorization': 'Bearer ' + cfg['key']} if cfg['key'] else {}
    else:
        url = cfg['baseUrl'].rstrip('/') + '/v1/models?limit=100'
        headers = {'x-api-key': cfg['key'], 'anthropic-version': '2023-06-01'}
    if not cfg['key'] and not ai_public(cfg)['local']:
        raise mcp.ToolError('save a key first')
    d = http_json(url, None, headers)
    items = d.get('data') or d.get('models') or []
    ids = sorted({m.get('id') or m.get('name') for m in items if isinstance(m, dict)} - {None})
    return {'provider': cfg['provider'], 'models': ids}


def http_json(url, body, headers):
    data = None if body is None else json.dumps(body).encode()
    req = urllib.request.Request(url, data=data, headers=headers)
    try:
        with urllib.request.urlopen(req, timeout=180) as r:
            return json.loads(r.read())
    except urllib.error.HTTPError as e:
        raise mcp.ToolError('%s %s: %s' % (e.code, e.reason, e.read().decode(errors='replace')[:300]))
    except urllib.error.URLError as e:
        raise mcp.ToolError('cannot reach %s: %s' % (url, e.reason))


def run_ai_tool(name, args, access='read'):
    if name not in mcp.allowed_tools(access):
        return 'error: %s is not allowed at this access level (%s)' % (name, access), True
    if name == 'run_mesh' and args.get('overwrite'):
        return ('error: an AI assistant may not overwrite an existing mesh; apply a change to '
                'get a new case folder, or ask the user to re-run it'), True
    try:
        value = mcp.TOOLS[name][0](args)
        return json.dumps(value, default=str)[:20000], False
    except Exception as e:  # tool errors go back to the model
        return 'error: %s' % e, True


def api_chat(messages, case, session=None):
    cfg = ai_config()
    pub = ai_public(cfg)
    if not pub['ready']:
        return {'reply': 'The assistant is not set up yet: open Assistant settings (⚙ above the '
                         'chat) and choose a provider.', 'messages': messages}
    system = AI_SYSTEM.format(case=case or 'none selected') + (
        '\nAccess: diagnose and explain only. You can look at cases, explain settings and the app '
        '(app_help), read solver setups and runs, inspect geometry, and preview changes with '
        'propose_change and prep_inspect, but not create cases, change a solver setup or run anything; '
        'tell the user how to do it in the GUI (Settings tab, Review changes; Solve tab; Pre-processor tab).'
        if cfg['access'] == 'read' else
        '\nAccess: you may also create new cases (apply_change, new_case, prep_apply), run the mesher, '
        'change and write a solver setup and start or stop a flow run, each only after the user agrees. '
        'Never overwrite an existing mesh.')
    geometry.pop_viewer_actions(mcp.WORK_ROOT)          # nothing stale from a previous chat
    try:
        if cfg['provider'] in CLI_OF:
            res = chat_cli(cfg, pub['cli'], system, messages, session)
        elif cfg['provider'] == 'openai':
            res = chat_openai(cfg, system, messages)
        else:
            res = chat_anthropic(cfg, system, messages)
    except mcp.ToolError as e:
        res = {'reply': 'Assistant error: %s' % e, 'messages': messages, 'session': session}
    res['viewer'] = geometry.pop_viewer_actions(mcp.WORK_ROOT)
    return res


def mcp_config_file(access):
    """MCP config that gives the CLI exactly the mesher tools at this access level."""
    f = AI_TMP / 'mcp.json'          # session scratch, removed on exit
    f.write_text(json.dumps({'mcpServers': {'mesher': {
        'command': sys.executable, 'args': [str(REPO / 'tools' / 'mesher_mcp' / 'server.py')],
        'env': {'MESHER_WORK_ROOT': str(mcp.WORK_ROOT), 'MESHER_BUILD': str(mcp.BUILD),
                'MESHER_ACCESS': access, 'MESHER_AI': '1',
                'MESHER_VIEWER_QUEUE': os.environ['MESHER_VIEWER_QUEUE']}}}}))
    return f


def chat_cli(cfg, cli, system, messages, session):
    """Use your subscription through the official CLI (Claude Code or Codex),
    logged in as you, with only the mesher tools. The CLI saves nothing
    (--no-session-persistence / --ephemeral), so the conversation so far is
    sent with each message instead of resuming a stored session."""
    import subprocess
    turns = [m for m in messages if m.get('role') in ('user', 'assistant') and isinstance(m.get('content'), str)]
    prompt = turns[-1]['content'] if turns else ''
    if len(turns) > 1:
        history = '\n\n'.join('%s: %s' % ('User' if m['role'] == 'user' else 'Assistant', m['content'])
                              for m in turns[:-1])[-30000:]
        prompt = 'Conversation so far:\n' + history + '\n\nUser: ' + prompt
    session = None                     # nothing is stored, nothing to resume
    work = AI_TMP / 'assistant'     # empty folder: no project files; removed on exit
    work.mkdir(parents=True, exist_ok=True)
    if cfg['provider'] == 'claude-code':
        cmd = [cli, '-p', prompt, '--output-format', 'json',
               '--mcp-config', str(mcp_config_file(cfg['access'])), '--strict-mcp-config',
               '--allowedTools', 'mcp__mesher',
               '--disallowedTools', 'Bash', 'Edit', 'Write', 'NotebookEdit', 'Read', 'Glob',
               'Grep', 'WebFetch', 'WebSearch', 'Task', 'Agent',
               '--append-system-prompt', system, '--no-session-persistence']
        if cfg['model']:
            cmd += ['--model', cfg['model']]
    else:
        server = str(REPO / 'tools' / 'mesher_mcp' / 'server.py')
        over = ['-c', 'mcp_servers.mesher.command=%s' % json.dumps(sys.executable),
                '-c', 'mcp_servers.mesher.args=%s' % json.dumps([server]),
                '-c', 'mcp_servers.mesher.env={MESHER_WORK_ROOT=%s,MESHER_BUILD=%s,MESHER_ACCESS=%s,MESHER_AI="1",MESHER_VIEWER_QUEUE=%s}'
                % (json.dumps(str(mcp.WORK_ROOT)), json.dumps(str(mcp.BUILD)), json.dumps(cfg['access']),
                   json.dumps(os.environ['MESHER_VIEWER_QUEUE'])),
                # pre-approve the mesher tools only (they stay inside the work root and
                # never edit or delete); anything else Codex might try is refused
                '-c', 'mcp_servers.mesher.default_tools_approval_mode="approve"',
                # no shell, command runner, image viewer or web search: the
                # mesher tools are the only way to see anything
                '-c', 'features.shell_tool=false', '-c', 'features.unified_exec=false',
                '-c', 'features.view_image=false', '-c', 'web_search="disabled"',
                '-c', 'approval_policy="never"']
        text = prompt if session else system + '\n\n' + prompt
        # exec options go before the 'resume' subcommand
        cmd = [cli, 'exec', '--json', '--ephemeral', '--skip-git-repo-check', '-C', str(work),
               '-s', 'read-only'] + over + (['-m', cfg['model']] if cfg['model'] else []) + [text]
    try:
        r = subprocess.run(cmd, cwd=work, capture_output=True, text=True, timeout=600)
    except subprocess.TimeoutExpired:
        raise mcp.ToolError('%s did not answer within 10 minutes' % CLI_OF[cfg['provider']])
    finally:
        # Claude Code leaves an empty per-folder entry even without session
        # persistence; remove it so no trace of the session stays
        trace = Path.home() / '.claude' / 'projects' / re.sub(r'[^A-Za-z0-9]', '-', str(work))
        try:
            trace.rmdir()
        except OSError:
            pass
    convo = list(messages)
    if cfg['provider'] == 'claude-code':
        try:
            out = json.loads(r.stdout)
        except ValueError:
            raise mcp.ToolError('claude: %s' % (r.stderr or r.stdout)[-400:])
        if out.get('is_error'):
            raise mcp.ToolError('claude: %s' % str(out.get('result'))[:400])
        reply, new_session = out.get('result', ''), out.get('session_id', session)
        actions = []
    else:
        reply, new_session, actions = '', session, []
        for line in r.stdout.splitlines():
            try:
                ev = json.loads(line)
            except ValueError:
                continue
            new_session = ev.get('thread_id') or ev.get('session_id') or new_session
            item = ev.get('item') or {}
            if item.get('type') in ('agent_message', 'assistant_message') and item.get('text'):
                reply = item['text']
            if item.get('type') == 'mcp_tool_call' and ev.get('type', '').endswith('completed'):
                actions.append({'tool': item.get('tool', '?'), 'input': item.get('arguments'),
                                'error': bool(item.get('error'))})
        if not reply:
            raise mcp.ToolError('codex: %s' % (r.stderr or r.stdout)[-400:])
    convo.append({'role': 'assistant', 'content': reply})
    return {'reply': reply, 'messages': convo, 'actions': actions, 'session': new_session}


def chat_anthropic(cfg, system, messages):
    tools = [{'name': t['name'], 'description': t['description'], 'input_schema': t['inputSchema']}
             for t in mcp.tool_list(cfg['access'])]
    convo, actions = list(messages), []
    url = cfg['baseUrl'].rstrip('/') + '/v1/messages'
    for _ in range(8):
        resp = http_json(url, {'model': cfg['model'], 'max_tokens': 2000, 'tools': tools,
                               'system': system, 'messages': convo},
                         {'x-api-key': cfg['key'], 'anthropic-version': '2023-06-01',
                          'content-type': 'application/json'})
        convo.append({'role': 'assistant', 'content': resp['content']})
        uses = [c for c in resp['content'] if c.get('type') == 'tool_use']
        if resp.get('stop_reason') != 'tool_use' or not uses:
            text = '\n'.join(c.get('text', '') for c in resp['content'] if c.get('type') == 'text')
            return {'reply': text, 'messages': convo, 'actions': actions}
        results = []
        for u in uses:
            content, err = run_ai_tool(u['name'], u['input'], cfg['access'])
            actions.append({'tool': u['name'], 'input': u['input'], 'error': err})
            results.append({'type': 'tool_result', 'tool_use_id': u['id'], 'content': content,
                            'is_error': err})
        convo.append({'role': 'user', 'content': results})
    return {'reply': '(stopped after 8 tool rounds)', 'messages': convo, 'actions': actions}


def chat_openai(cfg, system, messages):
    """OpenAI-compatible chat completions with function tools: OpenAI, Azure
    OpenAI-compatible endpoints, and local servers (Ollama, vLLM, LM Studio)."""
    tools = [{'type': 'function', 'function': {'name': t['name'], 'description': t['description'],
                                                'parameters': t['inputSchema']}}
             for t in mcp.tool_list(cfg['access'])]
    convo = [m for m in messages if m.get('role') != 'system']
    actions = []
    url = cfg['baseUrl'].rstrip('/') + '/chat/completions'
    headers = {'content-type': 'application/json'}
    if cfg['key']:
        headers['authorization'] = 'Bearer ' + cfg['key']
    for _ in range(8):
        resp = http_json(url, {'model': cfg['model'], 'tools': tools,
                               'messages': [{'role': 'system', 'content': system}] + convo}, headers)
        msg = resp['choices'][0]['message']
        convo.append({k: v for k, v in msg.items() if k in ('role', 'content', 'tool_calls')})
        calls = msg.get('tool_calls') or []
        if not calls:
            return {'reply': msg.get('content') or '', 'messages': convo, 'actions': actions}
        for c in calls:
            try:
                args = json.loads(c['function'].get('arguments') or '{}')
            except ValueError:
                args = {}
            content, err = run_ai_tool(c['function']['name'], args, cfg['access'])
            actions.append({'tool': c['function']['name'], 'input': args, 'error': err})
            convo.append({'role': 'tool', 'tool_call_id': c['id'], 'content': content})
    return {'reply': '(stopped after 8 tool rounds)', 'messages': convo, 'actions': actions}


# ----------------------------------------------------------------- HTTP ----

class Handler(BaseHTTPRequestHandler):
    server_version = 'MesherGUI/0.1'

    def log_message(self, fmt, *args):
        pass

    def send_json(self, value, status=200):
        data = json.dumps(value, default=str).encode()
        self.send_response(status)
        self.send_header('Content-Type', 'application/json')
        self.send_header('Content-Length', str(len(data)))
        self.send_header('Cache-Control', 'no-store')
        self.end_headers()
        self.wfile.write(data)

    # Protections against other web pages in the same browser (cross-site
    # requests, DNS rebinding) and, with a token, against other local users:
    # * locally, only requests addressed to localhost are served;
    # * POSTs must be JSON and, when the browser says where they come from
    #   (Origin), come from this app; a cross-site page cannot send them;
    # * with a token (--token, or always with --remote), every request needs
    #   it (query ?token=, header X-Token, or the cookie set on first visit).
    def host_ok(self):
        if REMOTE:
            return True
        host = (self.headers.get('Host') or '').lower()
        return host in ALLOWED_HOSTS

    def cookie_token(self):
        for part in (self.headers.get('Cookie') or '').split(';'):
            k, _, v = part.strip().partition('=')
            if k == 'mesher_token':
                return v
        return None

    def authorised(self, q):
        if TOKEN is None:
            return True
        return TOKEN in (q.get('token', [''])[0], self.headers.get('X-Token'), self.cookie_token())

    def post_ok(self):
        if not (self.headers.get('Content-Type') or '').startswith('application/json'):
            return False
        origin = self.headers.get('Origin')
        if origin is None:
            return True                       # not a browser (curl, scripts)
        return urllib.parse.urlparse(origin).netloc.lower() == (self.headers.get('Host') or '').lower()

    def do_GET(self):
        url = urllib.parse.urlparse(self.path)
        q = urllib.parse.parse_qs(url.query)
        if not self.host_ok():
            return self.send_json({'error': 'wrong host'}, 403)
        if not self.authorised(q):
            return self.send_json({'error': 'access token required: open the address printed by the server'}, 403)
        if not url.path.startswith('/api/'):
            return self.static(url.path, set_cookie=TOKEN is not None and q.get('token', [''])[0] == TOKEN)
        try:
            self.send_json(self.route_get(url.path, q))
        except (mcp.ToolError, prep.PrepError) + solve.ERRORS as e:
            self.send_json({'error': str(e)}, 400)
        except Exception as e:
            traceback.print_exc()
            self.send_json({'error': '%s: %s' % (type(e).__name__, e)}, 500)

    def do_POST(self):
        url = urllib.parse.urlparse(self.path)
        q = urllib.parse.parse_qs(url.query)
        if url.path == '/api/upload':
            return self.upload(q)
        if not self.host_ok() or not self.post_ok():
            return self.send_json({'error': 'request refused (not from this app)'}, 403)
        if not self.authorised(q):
            return self.send_json({'error': 'access token required'}, 403)
        n = int(self.headers.get('Content-Length', 0))
        body = json.loads(self.rfile.read(n) or b'{}')
        try:
            if url.path == '/api/selftest/report':
                if SELFTEST_DIR is None:
                    return self.send_json({'error': 'not in test mode'}, 404)
                run = re.sub(r'[^A-Za-z0-9_.-]', '', str(body.get('run', '')))[:80]
                if run:
                    if len(SELFTEST_REPORTS) > 200:
                        SELFTEST_REPORTS.clear()
                    SELFTEST_REPORTS[run] = {k: body.get(k) for k in ('name', 'log', 'errors', 'done', 'toast', 'title', 'asked')}
                return self.send_json({'ok': bool(run)})
            if url.path == '/api/boundary-mode':
                return self.send_json(save_boundary_mode(body))
            if url.path == '/api/savesettings':
                return self.send_json(api_save_settings(body))
            if url.path == '/api/roots':
                return self.send_json(api_roots_post(body))
            if body.get('folder'):
                body['folder'] = local_path(body['folder'])
            if url.path == '/api/newcase':
                return self.send_json(api_new_case(body))
            if url.path.startswith('/api/prep/'):
                return self.send_json(api_prep_post(url.path[len('/api/prep/'):], body))
            if url.path == '/api/solve/assemble':
                # the rotor is another case of the case folders
                body = dict(body, rotorDir=str(mcp.case_dir(body.get('rotor', ''))))
            if url.path.startswith('/api/solve/'):
                route = url.path[len('/api/solve/'):]
                case = mcp.case_dir(body.get('case', ''))
                if route == 'run':
                    with mcp.case_operation(case.parent):
                        return self.send_json(solve.post(route, body, case, mcp.BUILD))
                return self.send_json(solve.post(route, body, case, mcp.BUILD))
            if url.path.startswith('/api/results/'):
                return self.send_json(solve.results_post(url.path[len('/api/results/'):], body,
                                                         mcp.case_dir(body.get('case', '')), mcp.BUILD))
            if url.path == '/api/chat':
                return self.send_json(api_chat(body.get('messages', []), body.get('case'),
                                               body.get('session')))
            if url.path == '/api/ai':
                return self.send_json(ai_save(body))
            name = url.path[len('/api/tool/'):] if url.path.startswith('/api/tool/') else None
            if name not in mcp.TOOLS:
                return self.send_json({'error': 'unknown endpoint'}, 404)
            self.send_json(mcp.TOOLS[name][0](body))
        except (mcp.ToolError, prep.PrepError) + solve.ERRORS as e:
            self.send_json({'error': str(e)}, 400)
        except Exception as e:
            traceback.print_exc()
            self.send_json({'error': '%s: %s' % (type(e).__name__, e)}, 500)

    def upload(self, q):
        """A geometry file sent by the browser (raw bytes), streamed to
        <work root>/.uploads/<id>/<name>. Browsers always send Origin on such
        a request, so it must be present and same-origin."""
        origin = self.headers.get('Origin')
        if not self.host_ok() or origin is None or \
                urllib.parse.urlparse(origin).netloc.lower() != (self.headers.get('Host') or '').lower():
            return self.send_json({'error': 'request refused (not from this app)'}, 403)
        if not self.authorised(q):
            return self.send_json({'error': 'access token required'}, 403)
        name = re.sub(r'[^A-Za-z0-9_.-]', '_', Path(q.get('name', ['geometry'])[0]).name) or 'geometry'
        if Path(name).suffix.lower() not in prep.OPEN_TYPES:
            return self.send_json({'error': 'geometry must be one of %s' % ', '.join(prep.OPEN_TYPES)}, 400)
        n = int(self.headers.get('Content-Length', 0))
        if n <= 0 or n > 4 << 30:
            return self.send_json({'error': 'file is empty or larger than 4 GB'}, 400)
        uid = secrets.token_hex(8)
        d = mcp.WORK_ROOT / '.uploads' / uid
        d.mkdir(parents=True)
        with open(d / name, 'wb') as f:
            left = n
            while left:
                chunk = self.rfile.read(min(left, 1 << 20))
                if not chunk:
                    break
                f.write(chunk)
                left -= len(chunk)
        self.send_json({'upload': '%s/%s' % (uid, name), 'bytes': n})

    def route_get(self, path, q):
        arg = lambda k, d=None: q.get(k, [d])[0]
        if path == '/api/browse':
            return api_browse(arg('path'))
        if path in ('/api/cases', '/api/info'):
            mcp.sync_case_roots()
        if path == '/api/cases':
            return mcp.t_list_cases({'under': arg('under'), 'limit': int(arg('limit', 500))})
        if path == '/api/schema':
            return api_schema()
        if path == '/api/guide':
            return api_guide(arg('search'))
        if path == '/api/selftest/report':
            return (SELFTEST_REPORTS.get(arg('run', '')) or {}) if SELFTEST_DIR is not None else {}
        if path == '/api/info':
            return {'selftest': SELFTEST_DIR is not None, 'cores': physical_cores(), 'workRoot': str(mcp.WORK_ROOT), 'workRoots': [str(r) for r in mcp.WORK_ROOTS],
                    'ai': ai_public(), 'build': str(mcp.BUILD), 'builds': mcp.builds()}
        if path == '/api/ai':
            return ai_public()
        if path == '/api/ai/models':
            return api_ai_models()
        if path == '/api/prep/state':
            return prep.state()
        if path == '/api/prep/browse':
            return api_prep_browse(arg('dir', ''))
        if path == '/api/prep/geometry':
            return prep.geometry()
        case = mcp.case_dir(arg('case', ''))
        if path.startswith('/api/solve/'):
            return solve.get(path[len('/api/solve/'):], case, arg)
        if path.startswith('/api/results/'):
            return solve.results_get(path[len('/api/results/'):], case, arg, mcp.BUILD)
        if path == '/api/case':
            return api_case(case)
        if path == '/api/patches':
            return api_patches(case)
        if path == '/api/geometry':
            return api_geometry(case)
        if path == '/api/log':
            return api_log(case, arg('name', 'log.cartesianMesh'), int(arg('offset', '-1')),
                           arg('key', '1') != '0')
        if path in ('/api/wall/fidelity', '/api/wall/layers'):
            import wall_views
            if not arg('patch'):
                raise mcp.ToolError('Select a mesh patch to inspect')
            if mcp.is_running(case) or mesher_alive_in(case):
                raise mcp.ToolError('The mesh is being written. Wait until the run finishes.')
            if path.endswith('/fidelity'):
                return wall_views.fidelity(case, arg('patch'), polydata_payload, from_input=arg('fromInput') == '1')
            return wall_views.layers(case, arg('patch'), polydata_payload)
        if path == '/api/layerplan':
            return api_layer_plan(case, json.loads(arg('pending', '{}') or '{}'), arg('mesher'),
                                  written_names=arg('writtenNames') == '1')
        if path == '/api/patchsizes':
            ov = json.loads(arg('pending', '{}') or '{}')
            return patch_sizes(case, ov)
        if path == '/api/tessellate':
            s = arg('size')
            return api_tessellate(case, arg('patch', ''), float(s) if s else None)
        if path == '/api/slice':
            vec = lambda s: [float(x) for x in s.split(',')]
            return api_slice(case, vec(arg('origin')), vec(arg('normal')), arg('mode', 'crinkle'))
        if path == '/api/problem':
            return api_problem(case, arg('name'))
        if path == '/api/badcells':
            return api_badcells(case, arg('metric', 'skewness'), float(arg('threshold', 3.5)))
        if path == '/api/settings':
            return mcp.t_get_settings({'case': str(case)})
        if path == '/api/meshdict':
            return read_meshdict(case)
        if path == '/api/validate':
            return mcp.t_validate({'case': str(case)})
        if path == '/api/layers':
            return mcp.t_layer_coverage({'case': str(case)})
        if path == '/api/status':
            st = mcp.t_run_status({'case': str(case)})
            st['running'] = bool(st.get('running')) or mesher_alive_in(case)
            return st
        raise mcp.ToolError('unknown endpoint %s' % path)

    def static(self, path, set_cookie=False):
        if path in ('', '/'):
            path = '/index.html'
        root = STATIC
        if SELFTEST_DIR is not None and path.startswith('/selftest/'):
            root, path = SELFTEST_DIR, path[len('/selftest'):]
        f = (root / path.lstrip('/')).resolve()
        if root not in f.parents or not f.is_file():
            self.send_response(404)
            self.end_headers()
            return
        ctype = {'.html': 'text/html', '.js': 'text/javascript', '.css': 'text/css',
                 '.svg': 'image/svg+xml'}.get(f.suffix, 'application/octet-stream')
        data = f.read_bytes()
        self.send_response(200)
        self.send_header('Content-Type', ctype + '; charset=utf-8')
        self.send_header('Content-Length', str(len(data)))
        self.send_header('Cache-Control', 'no-cache')
        # no framing by other sites, no guessing of content types
        self.send_header('X-Frame-Options', 'DENY')
        self.send_header('X-Content-Type-Options', 'nosniff')
        if set_cookie:
            self.send_header('Set-Cookie', 'mesher_token=%s; HttpOnly; SameSite=Strict; Path=/' % TOKEN)
        self.end_headers()
        self.wfile.write(data)


REMOTE = False
ALLOWED_HOSTS = set()


def main():
    global TOKEN, REMOTE, ALLOWED_HOSTS
    ap = argparse.ArgumentParser(description='Mesher GUI server')
    ap.add_argument('--port', type=int, default=8765)
    ap.add_argument('--work-root', default=None)
    ap.add_argument('--remote', action='store_true',
                    help='listen on all interfaces, with an access token')
    ap.add_argument('--token', action='store_true',
                    help='require an access token locally too (shared machines)')
    args = ap.parse_args()
    if args.work_root:
        # one or more folders (os.pathsep-separated); the first is the default work root
        mcp.WORK_ROOTS = [Path(x).resolve() for x in args.work_root.split(os.pathsep) if x]
        mcp.WORK_ROOT = mcp.WORK_ROOTS[0]
        mcp.ROOTS_FROM_CONFIG = False
        mcp.PROPOSALS = mcp.WORK_ROOT / '.mesher_proposals'
    ALLOWED_HOSTS = {'%s:%d' % (h, args.port) for h in ('localhost', '127.0.0.1', '[::1]')}
    host = '127.0.0.1'
    if args.token:
        TOKEN = secrets.token_urlsafe(16)
    if args.remote:
        host = '0.0.0.0'
        REMOTE = True
        TOKEN = TOKEN or secrets.token_urlsafe(16)
    # load VTK before the first request: a page fires several requests at once, and two
    # threads importing it together left one of them with a half-loaded module
    # ("module 'vtk' has no attribute 'vtkOpenFOAMReader'" on the first case opened)
    try:
        import vtk
        from vtk.util import numpy_support  # noqa: F401
        vtk.vtkOpenFOAMReader, vtk.vtkCutter, vtk.vtkPlane
    except ImportError:
        pass
    httpd = ThreadingHTTPServer((host, args.port), Handler)
    url = 'http://localhost:%d/' % args.port + ('?token=' + TOKEN if TOKEN else '')
    print('Mesher GUI on %s  (case folders: %s)' % (url, ', '.join(map(str, mcp.WORK_ROOTS))), flush=True)
    # closing the GUI (Ctrl+C, kill, logout) forgets the assistant session:
    # the temporary folder goes, and the settings only ever lived in memory
    signal.signal(signal.SIGTERM, lambda *_: sys.exit(0))
    signal.signal(signal.SIGHUP, lambda *_: sys.exit(0))
    try:
        httpd.serve_forever()
    except (KeyboardInterrupt, SystemExit):
        pass
    finally:
        _ai_cleanup()


if __name__ == '__main__':
    main()
