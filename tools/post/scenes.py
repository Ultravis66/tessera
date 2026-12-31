#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Recorded views ("scenes"): the small surface files a run writes for a picture set up in the Results tab, read
back for drawing, and the size of one frame estimated before the run.

The solver setup (tools/solver/setup.py, scene_functions) gives each layer of a scene an OpenFOAM `surfaces`
function object of its own, which writes

    postProcessing/scene_<name>_<i>/<time>/layer<i>.vtk
    postProcessing/<solid>/scene_<name>_<i>_<solid>/<time>/layer<i>.vtk (temperature in a solid)

legacy VTK, binary, with the sampled quantities as point values (interpolated to the points: cellPoint), one merged
file per time also in a parallel run. A layer whose surface is empty at a time (an iso-surface of a value nothing
reaches yet) has no file then.

    scene_times(case, model, name)          the times recorded so far (union over the layers)
    frame(case, model, name, time)          the scene's surfaces at one time, as payloads for the Results tab
    listing(case, model)                    every scene with its times and the disk it uses
    estimate(case, model, scene, time)      bytes of one frame, from the surfaces of a saved time (before the run)

Nothing here reads the volume fields of a recorded time: a frame is read from its small files only.
"""
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / 'solver'))

import fields as F  # noqa: E402

TIME = re.compile(r'^-?\d+(\.\d+)?([eE][+-]?\d+)?$')


class SceneError(Exception):
    pass


def _setup():
    import setup
    return setup


def base(case, model=None):
    """The folder the scenes' function objects write into."""
    case = Path(case)
    region = F.fluid_region_of(case)
    return case / 'postProcessing' / region if region else case / 'postProcessing'


def scene_of(model, name):
    s = (model or {}).get('scenes', {}).get(name)
    if not isinstance(s, dict):
        raise SceneError('no recorded view named %s in this case' % name)
    return s


def layer_dirs(case, model, name):
    """[(layer number from 1, a region's folder)] of a scene, including temperature from solids."""
    S = _setup()
    s = scene_of(model, name)
    b = base(case, model)
    solids = S.read_regions(case)
    out = []
    for i, L in enumerate(s.get('layers') or [], 1):
        out.append((i, b / S.scene_function_name(name, i)))
        if L.get('field') == 'T' and L.get('kind') in ('slice', 'patches'):
            out.extend((i, Path(case) / 'postProcessing' / r / S.scene_function_name(name, i, r)) for r in solids)
    return out


def scene_times(case, model, name, settled=False):
    """The times of a scene. While recording, seeing the next sample makes the previous one safe to read."""
    out = {}
    for _, folder in layer_dirs(case, model, name):
        if not folder.is_dir():
            continue
        for step in folder.iterdir():
            if step.is_dir() and TIME.match(step.name):
                out.setdefault(float(step.name), step.name)
    times = [out[k] for k in sorted(out)]
    return times[:-1] if settled else times


def read_vtk(path):
    """A legacy VTK file as OpenFOAM's surface writer makes it -> vtkPolyData with its point arrays."""
    import vtk
    r = vtk.vtkPolyDataReader()
    r.SetFileName(str(path))
    r.ReadAllScalarsOn()
    r.ReadAllVectorsOn()
    r.ReadAllFieldsOn()
    r.Update()
    out = vtk.vtkPolyData()
    out.ShallowCopy(r.GetOutput())
    if out.GetPointData().GetNumberOfArrays() == 0 and out.GetCellData().GetNumberOfArrays():
        # face values (a surface written without interpolation): moved to the points
        c2p = vtk.vtkCellDataToPointData()
        c2p.SetInputData(out)
        c2p.Update()
        out = vtk.vtkPolyData()
        out.ShallowCopy(c2p.GetOutput())
    return out


def _time_name(case, model, name, time):
    times = scene_times(case, model, name)
    if time in times:
        return time
    try:
        t = float(time)
    except (TypeError, ValueError):
        raise SceneError('time %s is not recorded for %s' % (time, name))
    for x in times:
        if abs(float(x) - t) <= 1e-12 * max(1.0, abs(t)):
            return x
    raise SceneError('time %s is not recorded for %s' % (time, name))


def layer_surface(case, model, name, i, time):
    """The vtkPolyData of layer i at a time, combining the regions that supplied a surface."""
    files = [d / time / ('layer%d.vtk' % i) for j, d in layer_dirs(case, model, name) if j == i]
    surfaces = []
    for f in files:
        if f.exists() and f.stat().st_size > 0:
            data = read_vtk(f)
            if data.GetNumberOfCells() or data.GetNumberOfPoints():
                surfaces.append(data)
    if len(surfaces) <= 1:
        return surfaces[0] if surfaces else None
    import vtk
    combined = vtk.vtkAppendPolyData()
    # Only a temperature layer can span regions. A piece without T would otherwise drop
    # the array from all pieces when VTK computes the intersection of their field names.
    for data in surfaces:
        if data.GetPointData().HasArray('T'):
            combined.AddInputData(data)
    if not combined.GetNumberOfInputConnections(0):
        return surfaces[0]  # let the caller report the missing temperature
    combined.Update()
    return combined.GetOutput()


def frame(case, model, name, time, mesh_lines=()):
    """{'time', 'layers': [{'index', 'kind', 'field', 'parts': [payload]}]}: the payloads are those of the Results
    tab (fields.tri_payload, line payloads for arrows). mesh_lines: the numbers of the plane cuts to send the mesh
    lines of as well (the edges of the recorded polygons, one for each cell cut)."""
    s = scene_of(model, name)
    time = _time_name(case, model, name, time)
    phys = F.Physics(model, case)
    out = []
    for i, L in enumerate(s.get('layers') or [], 1):
        item = {'index': i, 'kind': L.get('kind'), 'field': L.get('field'), 'parts': []}
        pd = layer_surface(case, model, name, i, time)
        if pd is not None and (pd.GetNumberOfCells() or L.get('kind') == 'particles'):
            try:
                if L.get('kind') == 'particles':
                    import parcels
                    item['parts'].append(parcels.recorded(pd, L.get('field', 'pt:speed')))
                elif L.get('kind') == 'vectors':
                    item['parts'].append(F.arrows(pd, L.get('field', 'U'), L.get('normal', [0, 0, 1]), L.get('count', 1500), L.get('scale', 1.0), phys))
                else:
                    p = F.tri_payload(pd, L.get('field', 'p'), phys, outline=L.get('kind') == 'patches')
                    p['name'] = L.get('name') or ''
                    if L.get('kind') == 'slice' and i in mesh_lines:
                        p.update(F.mesh_lines(pd, phys))
                    item['parts'].append(p)
            except F.PostError as e:
                item['error'] = str(e)
        out.append(item)
    return {'time': time, 'layers': out}


def folder_bytes(case, model, name):
    n = 0
    for _, d in layer_dirs(case, model, name):
        if d.is_dir():
            n += sum(f.stat().st_size for f in d.rglob('*') if f.is_file())
    return n


def listing(case, model, settled=False):
    out = []
    for name, s in sorted(((model or {}).get('scenes') or {}).items()):
        if not isinstance(s, dict):
            continue
        times = scene_times(case, model, name, settled=settled)
        out.append({'name': name, 'record': bool(s.get('record', True)), 'every': s.get('every', 'steps'),
                    'steps': s.get('steps', 10), 'interval': s.get('interval', 0.01), 'degrees': s.get('degrees'), 'layers': s.get('layers') or [],
                    'view': s.get('view') or {}, 'bytesPerFrame': s.get('bytesPerFrame'), 'times': times,
                    'bytes': folder_bytes(case, model, name)})
    return out


# ------------------------------------------------------------------ size --
HEADER_BYTES = 120          # '# vtk DataFile Version 2.0', title, BINARY, DATASET, the section lines
FIELD_LINE = 40             # one 'name ncomp ntuples float' line


def vtk_bytes(n_points, faces_vertices, n_faces, comps):
    """The size of a legacy binary VTK surface as OpenFOAM writes it: points and values as 4-byte floats, each
    polygon as its vertex count and vertex numbers (4-byte integers)."""
    if n_faces == 0:
        return 0
    return HEADER_BYTES + 12 * n_points + 4 * (n_faces + faces_vertices) + sum(FIELD_LINE + 4 * c * n_points for c in comps)


def _polys(pd):
    from vtk.util.numpy_support import vtk_to_numpy
    if pd is None or pd.GetNumberOfCells() == 0:
        return 0, 0, 0
    conn = pd.GetPolys()
    n = conn.GetNumberOfCells()
    total = conn.GetNumberOfConnectivityIds() if hasattr(conn, 'GetNumberOfConnectivityIds') else len(vtk_to_numpy(conn.GetData())) - n
    return pd.GetNumberOfPoints(), int(total), int(n)


def estimate(case, model, scene, time):
    """Bytes of one frame of a scene: its surfaces cut from a saved time (the one shown when the view was set up),
    with the quantities each layer samples. A plane cut and a patch keep their size; an iso-surface's size is the one
    it has at that time (it changes as the flow does: an estimate)."""
    import vtk
    S = _setup()
    ctx = S.Ctx(case, model)
    d = F._data(case, time)
    total = 0
    known = S.scene_known(ctx)
    patch_names = S.scene_patch_names(ctx)
    for L in scene.get('layers') or []:
        kind = L.get('kind')
        if kind == 'particles':             # (as many as at the time shown; 3 + 3 + 6 numbers each)
            import parcels
            total += 48 * sum(c['count'] for c in parcels.clouds(case, time) if not c['tracks'])
            continue
        sampled = [f for f in S.scene_sampled(ctx, L.get('field', 'p')) + ([S.scene_velocity(ctx, L.get('field'))] if kind == 'vectors' else []) if f in known]
        comps = [3 if S.scene_vector(f) else 1 for f in dict.fromkeys(sampled)]
        for solid, patches in S.scene_targets(ctx, L, patch_names):
            pd = None
            if kind in ('slice', 'vectors'):
                grid = d.regions.get(solid) if solid else d.grid
                if grid is None:
                    continue
                # OpenFOAM keeps one polygon per cut cell.
                cut = vtk.vtkCutter()
                cut.SetInputData(grid)
                cut.SetCutFunction(F.plane_of(L['origin'], L['normal']))
                cut.GenerateTrianglesOff()
                cut.Update()
                pd = cut.GetOutput()
            elif kind == 'patches':
                ap = vtk.vtkAppendPolyData()
                for p in patches:
                    key = solid + ':' + p if solid else p
                    if key in d.patches:
                        ap.AddInputData(d.patches[key])
                if ap.GetNumberOfInputConnections(0):
                    ap.Update()
                    pd = ap.GetOutput()
            elif kind == 'iso':
                try:
                    pd = F.iso_surface(d, L['of'], L['value'], F.Physics(model, case))[0]
                except F.PostError:
                    pass  # Q and other computed quantities may be absent before the run.
            n_pts, n_vert, n_faces = _polys(pd)
            total += vtk_bytes(n_pts, n_vert, n_faces, [1] if solid else comps)
    return int(total)
