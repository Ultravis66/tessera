#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""A recorded view (tools/post/scenes.py) drawn to numbered pictures without a browser: on a cluster, over ssh, or
for the assistant.

    tools/post/scene_frames.py <case> <scene> [--out DIR] [--size 1280x800] [--format png|jpg] [--every K]
                               [--title TEXT] [--label top-left|top-right|bottom-left|bottom-right] [--video [--fps N]]
                               [--2d]

Each recorded time becomes images/<scene>_frames_<date>/frame_0001.png, frame_0002.png, ... in the case folder (or
--out): the layers with the colours, ranges and camera the view was saved with in the Results tab, the colour
scale with the quantity's name and unit, and the solution time in large figures with a fixed number of decimals
(iterations for a steady run). --video stitches them afterwards (tools/post/stitch.py: GIF, WebP, and MP4 when
ffmpeg is there).

The pictures are drawn by VTK off-screen. The VTK installed here draws through the X display (it has no EGL or
OSMesa build): with no display (DISPLAY unset, as on most cluster nodes) it cannot open a window and the script
says so and stops (exit 2), after trying it in a separate process. --2d then draws with matplotlib instead, which
needs no display, but only where a flat picture is the honest one: every layer shown a plane cut, all in one plane,
seen face-on. An iso-surface or a wall is a 3D picture and is not drawn that way.
"""
import argparse
import os
import subprocess
import sys
import time as _time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / 'solver'))

import fields as F  # noqa: E402
import scenes as SC  # noqa: E402

# the colour maps of the Results tab (gui/static/results.js)
STOPS = {
    'viridis': ['#440154', '#472d7b', '#3b528b', '#2c728e', '#21918c', '#28ae80', '#5ec962', '#addc30', '#fde725'],
    'coolwarm': ['#3b4cc0', '#6f92f3', '#aac7fd', '#dddddd', '#f7b89c', '#e7745b', '#b40426'],
    'grey': ['#16181c', '#f2f4f6'],
    'jet': ['#00007f', '#0000ff', '#007fff', '#00ffff', '#7fff7f', '#ffff00', '#ff7f00', '#ff0000', '#7f0000'],
    'plasma': ['#0d0887', '#5c01a6', '#9c179e', '#cc4778', '#ed7953', '#fdb42f', '#f0f921'],
    'inferno': ['#000004', '#320a5e', '#781c6d', '#bc3754', '#ed6925', '#fbb61a', '#fcffa4'],
    'magma': ['#000004', '#2c115f', '#721f81', '#b73779', '#f1605d', '#feb078', '#fcfdbf'],
    'cividis': ['#00224e', '#35456c', '#666970', '#948e77', '#c8b866', '#fee838'],
    'bwr': ['#0000ff', '#ffffff', '#ff0000'],
    'spectral': ['#5e4fa2', '#3288bd', '#66c2a5', '#abdda4', '#e6f598', '#ffffbf', '#fee08b', '#fdae61', '#f46d43', '#d53e4f', '#9e0142'],
    'blackbody': ['#000000', '#7f0000', '#e60000', '#ff8c00', '#ffe14d', '#ffffff'],
}


class FramesError(Exception):
    pass


def colour(t, cmap='turbo', levels=0, reverse=False):
    t = min(1.0, max(0.0, float(t)))
    if levels > 1:
        t = min(levels - 1, int(np.floor(t * levels))) / (levels - 1)
    if reverse:
        t = 1 - t
    if cmap == 'turbo':
        r = 0.13572138 + t * (4.61539260 + t * (-42.66032258 + t * (132.13108234 + t * (-152.94239396 + t * 59.28637943))))
        g = 0.09140261 + t * (2.19418839 + t * (4.84296658 + t * (-14.18503333 + t * (4.27729857 + t * 2.82956604))))
        b = 0.10667330 + t * (12.64194608 + t * (-60.58204836 + t * (110.36276771 + t * (-89.90310912 + t * 27.34824973))))
        return [min(1, max(0, r)), min(1, max(0, g)), min(1, max(0, b))]
    stops = [[int(h[i:i + 2], 16) / 255.0 for i in (1, 3, 5)] for h in STOPS.get(cmap, STOPS['viridis'])]
    x = t * (len(stops) - 1)
    i = min(len(stops) - 2, int(np.floor(x)))
    f = x - i
    return [stops[i][k] + (stops[i + 1][k] - stops[i][k]) * f for k in range(3)]


def table(view, n=256):
    levels = int(view.get('levels') or 0)
    n = levels if levels > 1 else n
    return [colour((i + 0.5) / n if levels > 1 else i / (n - 1), view.get('cmap', 'turbo'), levels, bool(view.get('reverse'))) for i in range(n)]


def time_digits(times):
    d = 0
    for t in times:
        s = str(t)
        if 'e' in s.lower():
            v = abs(float(s))
            if v > 0:
                d = max(d, int(np.ceil(-np.log10(v))) + 2)
            continue
        if '.' in s:
            d = max(d, len(s) - s.index('.') - 1)
    return min(d, 6)


def time_text(t, times, iterating):
    return ('iteration %d' % round(float(t))) if iterating else ('t = %.*f s' % (time_digits(times), float(t)))


def title_of(fid):
    name, _, comp = str(fid).partition(':')
    label, unit = F.LABELS.get(name, (name, ''))
    if name.startswith('alpha.') and name != 'alphat':
        label, unit = 'Phase fraction of %s' % name[6:], '-'
    if comp:
        label += ' ' + comp
    elif name in ('U', 'vorticity', 'wallShearStress'):
        label += ' magnitude'
    return label + (' [%s]' % unit if unit and unit != '-' else '')


def ranges_of(case, model, name, s, times, phys):
    """The range of each colouring quantity over the movie: fixed where the view fixed it, else the span over up to 20
    recorded times (without the extreme 1 % at each end where the view asked for that)."""
    view = s.get('view') or {}
    want = view.get('ranges') or {}
    out = {}
    pick = times if len(times) <= 20 else [times[int(i)] for i in np.linspace(0, len(times) - 1, 20)]
    for i, L in enumerate(s.get('layers') or [], 1):
        fid = L.get('field', 'p')
        r = want.get(fid) or {}
        if r.get('mode') == 'fixed' and r.get('max', 0) > r.get('min', 0):
            out[fid] = (float(r['min']), float(r['max']))
            continue
        vals = []
        for t in pick:
            pd = SC.layer_surface(case, model, name, i, t)
            if pd is not None and pd.GetNumberOfPoints():
                try:
                    vals.append(np.asarray(F.values(pd.GetPointData(), fid, phys), float))
                except F.PostError:
                    pass
        if not vals:
            continue
        v = np.concatenate(vals)
        v = v[np.isfinite(v)]
        if not len(v):
            continue
        lo, hi = (np.percentile(v, [1, 99]) if r.get('mode') == 'robust' else (v.min(), v.max()))
        old = out.get(fid)
        out[fid] = (min(lo, old[0]), max(hi, old[1])) if old else (float(lo), float(hi))
    for fid, (lo, hi) in list(out.items()):
        span = hi - lo
        lo, hi = (0.0 if abs(lo) < 1e-9 * span else lo), (0.0 if abs(hi) < 1e-9 * span else hi)   # (rounding noise about 0)
        out[fid] = (lo, hi)
        if not hi > lo:
            d = abs(lo) * 0.01 if lo else 1.0
            out[fid] = (lo - d, hi + d)
    return out


# ------------------------------------------------------------------ probe --
PROBE = r'''
import vtk
w = vtk.vtkRenderWindow(); w.SetOffScreenRendering(1); w.SetSize(8, 8)
r = vtk.vtkRenderer(); w.AddRenderer(r); w.Render()
f = vtk.vtkWindowToImageFilter(); f.SetInput(w); f.Update()
print('ok', w.GetClassName(), f.GetOutput().GetDimensions())
'''


def probe_offscreen():
    """Can VTK draw off-screen here? Tried in a separate process (a VTK without a display aborts the process that
    asks). -> (ok, what was found)"""
    import vtk
    cls = vtk.vtkRenderWindow().GetClassName()
    if cls == 'vtkXOpenGLRenderWindow' and not os.environ.get('DISPLAY'):
        return False, ('this VTK draws through an X display (%s; no EGL or OSMesa build) and DISPLAY is not set' % cls)
    try:
        r = subprocess.run([sys.executable, '-c', PROBE], capture_output=True, text=True, timeout=90)
    except subprocess.TimeoutExpired:
        return False, 'VTK did not finish drawing a test picture within 90 s (%s)' % cls
    if r.returncode != 0 or not r.stdout.startswith('ok'):
        tail = [x for x in (r.stderr or r.stdout).splitlines() if x.strip()][-1:] or ['no message']
        return False, 'VTK could not draw off-screen (%s): %s' % (cls, tail[0][-200:])
    return True, r.stdout.strip()


# ------------------------------------------------------------------- 3D --
def render_3d(case, model, name, s, times, out, size, fmt, label_pos, title, phys, say):
    import vtk
    from vtk.util.numpy_support import numpy_to_vtk
    view = s.get('view') or {}
    layers = s.get('layers') or []
    shown = view.get('layers') or []
    lut_rgb = table(view)
    ranges = ranges_of(case, model, name, s, times, phys)
    w = vtk.vtkRenderWindow()
    w.SetOffScreenRendering(1)
    w.SetSize(*size)
    ren = vtk.vtkRenderer()
    ren.SetBackground(1, 1, 1)
    w.AddRenderer(ren)
    luts = {}
    for fid, (lo, hi) in ranges.items():
        lut = vtk.vtkLookupTable()
        lut.SetNumberOfTableValues(len(lut_rgb))
        for i, c in enumerate(lut_rgb):
            lut.SetTableValue(i, c[0], c[1], c[2], 1.0)
        lut.SetRange(lo, hi)
        lut.Build()
        luts[fid] = lut
    actors = []
    for i, L in enumerate(layers):
        m = vtk.vtkPolyDataMapper()
        m.SetScalarModeToUsePointData()
        m.SetColorModeToMapScalars()
        a = vtk.vtkActor()
        a.SetMapper(m)
        opacity = shown[i].get('opacity', 1) if i < len(shown) and isinstance(shown[i], dict) else 1
        a.GetProperty().SetOpacity(float(opacity))
        if L.get('kind') in ('slice', 'vectors'):
            a.GetProperty().LightingOff()
        if i < len(shown) and isinstance(shown[i], dict) and shown[i].get('visible') is False:
            a.VisibilityOff()
        ren.AddActor(a)
        actors.append((a, m))
    # the colour scale of the first shown layer, with its quantity and unit
    hidden = [i < len(shown) and isinstance(shown[i], dict) and shown[i].get('visible') is False for i in range(len(layers))]
    first = next((L for i, L in enumerate(layers) if L.get('field') in luts and not hidden[i]), None)
    if first is not None:
        bar = vtk.vtkScalarBarActor()
        bar.SetLookupTable(luts[first['field']])
        bar.SetTitle(title_of(first['field']))
        bar.SetOrientationToHorizontal()
        bar.SetNumberOfLabels(5)
        bar.SetPosition(0.62, 0.03)
        bar.SetWidth(0.35)
        bar.SetHeight(0.12)
        for tp in (bar.GetTitleTextProperty(), bar.GetLabelTextProperty()):
            tp.SetColor(0.1, 0.1, 0.1)
            tp.ShadowOff()
            tp.ItalicOff()
        bar.GetLabelTextProperty().SetFontSize(14)
        bar.GetTitleTextProperty().SetFontSize(16)
        bar.SetLabelFormat('%-#6.4g')
        ren.AddActor2D(bar)
    label = vtk.vtkTextActor()
    tp = label.GetTextProperty()
    tp.SetFontFamilyToCourier()
    tp.BoldOn()
    tp.SetFontSize(max(18, size[1] // 28))
    tp.SetColor(0.08, 0.08, 0.08)
    tp.SetBackgroundColor(1, 1, 1)
    tp.SetBackgroundOpacity(0.85)
    left = label_pos.endswith('left')
    top = label_pos.startswith('top')
    tp.SetJustificationToLeft() if left else tp.SetJustificationToRight()
    tp.SetVerticalJustificationToTop() if top else tp.SetVerticalJustificationToBottom()
    label.GetPositionCoordinate().SetCoordinateSystemToNormalizedViewport()
    label.SetPosition(0.02 if left else 0.98, 0.97 if top else (0.2 if not left else 0.03))
    ren.AddActor2D(label)
    iterating = model and _iterating(case, model)
    cam = view.get('camera') or {}
    placed = False
    written = []
    for k, t in enumerate(times, 1):
        for i, (a, m) in enumerate(actors):
            L = layers[i]
            pd = SC.layer_surface(case, model, name, i + 1, t)
            if pd is None or not pd.GetNumberOfCells():
                m.SetInputData(vtk.vtkPolyData())
                continue
            if L.get('kind') == 'vectors':
                p = F.arrows(pd, L.get('field', 'U'), L.get('normal', [0, 0, 1]), L.get('count', 1500), L.get('scale', 1.0), phys)
                pd = _lines(p)
                vals = pd.GetPointData().GetArray('s')
            else:
                tri = vtk.vtkTriangleFilter()
                tri.SetInputData(pd)
                tri.Update()
                pd = vtk.vtkPolyData()
                pd.DeepCopy(tri.GetOutput())
                if L.get('kind') in ('patches', 'iso'):
                    nf = vtk.vtkPolyDataNormals()
                    nf.SetInputData(pd)
                    nf.SplittingOff()
                    nf.Update()
                    pd = nf.GetOutput()
                try:
                    v = np.ascontiguousarray(F.values(pd.GetPointData(), L.get('field', 'p'), phys), dtype=np.float64)
                except F.PostError:
                    v = np.zeros(pd.GetNumberOfPoints())
                vals = numpy_to_vtk(v, deep=True)
                vals.SetName('s')
                pd.GetPointData().AddArray(vals)
            pd.GetPointData().SetActiveScalars('s')
            m.SetInputData(pd)
            lut = luts.get(L.get('field'))
            if lut is not None:
                m.SetLookupTable(lut)
                m.UseLookupTableScalarRangeOn()
            m.ScalarVisibilityOn()
        label.SetInput(((title + '\n') if title else '') + time_text(t, times, iterating))
        if not placed:
            if cam.get('position') and cam.get('target'):
                c = ren.GetActiveCamera()
                c.SetPosition(*cam['position'])
                c.SetFocalPoint(*cam['target'])
                c.SetViewUp(*(cam.get('up') or [0, 1, 0]))
                c.SetViewAngle(float(cam.get('fov', 35)))
                ren.ResetCameraClippingRange()
            else:
                ren.ResetCamera()
            placed = True
        else:
            ren.ResetCameraClippingRange()
        w.Render()
        grab = vtk.vtkWindowToImageFilter()
        grab.SetInput(w)
        grab.ReadFrontBufferOff()
        grab.Update()
        f = out / ('frame_%04d.%s' % (k, fmt))
        wr = vtk.vtkJPEGWriter() if fmt == 'jpg' else vtk.vtkPNGWriter()
        if fmt == 'jpg':
            wr.SetQuality(92)
        wr.SetFileName(str(f))
        wr.SetInputConnection(grab.GetOutputPort())
        wr.Write()
        written.append(f)
        if k % 25 == 0 or k == len(times):
            say('  %d of %d frames' % (k, len(times)))
    return written


def _lines(p):
    import base64
    import vtk
    from vtk.util.numpy_support import numpy_to_vtk
    pts = np.frombuffer(base64.b64decode(p['positions']), np.float32).reshape(-1, 3) if p['n'] else np.zeros((0, 3), np.float32)
    seg = np.frombuffer(base64.b64decode(p['index']), np.uint32).reshape(-1, 2) if p['n'] else np.zeros((0, 2), np.uint32)
    s = np.frombuffer(base64.b64decode(p['scalars']), np.float32) if p['n'] else np.zeros(0, np.float32)
    out = vtk.vtkPolyData()
    vp = vtk.vtkPoints()
    vp.SetData(numpy_to_vtk(np.ascontiguousarray(pts, dtype=np.float64), deep=True))
    out.SetPoints(vp)
    cells = vtk.vtkCellArray()
    for a, b in seg:
        cells.InsertNextCell(2)
        cells.InsertCellPoint(int(a))
        cells.InsertCellPoint(int(b))
    out.SetLines(cells)
    arr = numpy_to_vtk(np.ascontiguousarray(s, dtype=np.float64), deep=True)
    arr.SetName('s')
    out.GetPointData().AddArray(arr)
    return out


def _iterating(case, model):
    import setup
    return setup.Ctx(case, model).iterating


# ------------------------------------------------------------------- 2D --
def render_2d(case, model, name, s, times, out, size, fmt, label_pos, title, phys, say):
    """Plane cuts seen face-on, drawn with matplotlib (no display needed). Refused for anything else."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap, Normalize
    from matplotlib.tri import Triangulation
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy
    view = s.get('view') or {}
    shown = view.get('layers') or []
    layers = [(i, L) for i, L in enumerate(s.get('layers') or [], 1)
              if not (i - 1 < len(shown) and isinstance(shown[i - 1], dict) and shown[i - 1].get('visible') is False)]
    if not layers or any(L.get('kind') != 'slice' for _, L in layers):
        raise FramesError('--2d draws plane cuts only (seen face-on): this view also has %s, a 3D picture that needs the '
                          'off-screen renderer' % ', '.join(sorted({SC._setup().SCENE_KIND_NAME.get(L.get('kind'), '?') for _, L in layers if L.get('kind') != 'slice'})))
    n0 = np.asarray(layers[0][1]['normal'], float)
    n0 /= np.linalg.norm(n0)
    for _, L in layers:
        n = np.asarray(L['normal'], float) / np.linalg.norm(L['normal'])
        o = np.asarray(L['origin'], float) - np.asarray(layers[0][1]['origin'], float)
        if abs(abs(n @ n0) - 1) > 1e-6 or abs(o @ n0) > 1e-9 * max(1.0, np.linalg.norm(o)):
            raise FramesError('--2d draws plane cuts that lie in one plane: this view has cuts in different planes (a 3D picture)')
    # axes in the plane: the camera's up direction where it lies in the plane, else the model's axes
    cam = view.get('camera') or {}
    up = np.asarray(cam.get('up') or [0, 1, 0], float)
    up = up - (up @ n0) * n0
    if np.linalg.norm(up) < 1e-6:
        up = np.array([0, 0, 1.0]) - n0[2] * n0
    ey = up / np.linalg.norm(up)
    ex = np.cross(ey, n0)
    ranges = ranges_of(case, model, name, s, times, phys)
    cmap = ListedColormap(table(view))
    iterating = _iterating(case, model)
    written = []
    dpi = 100
    for k, t in enumerate(times, 1):
        fig = plt.figure(figsize=(size[0] / dpi, size[1] / dpi), dpi=dpi)
        ax = fig.add_axes([0.04, 0.20, 0.92, 0.76])
        ax.set_aspect('equal')
        ax.axis('off')
        mappable = None
        for i, L in layers:
            pd = SC.layer_surface(case, model, name, i, t)
            if pd is None or not pd.GetNumberOfCells():
                continue
            tri = vtk.vtkTriangleFilter()
            tri.SetInputData(pd)
            tri.Update()
            q = tri.GetOutput()
            pts = vtk_to_numpy(q.GetPoints().GetData()).astype(float)
            conn = vtk_to_numpy(q.GetPolys().GetData()).reshape(-1, 4)[:, 1:]
            v = F.values(q.GetPointData(), L.get('field', 'p'), phys)
            lo, hi = ranges.get(L.get('field'), (float(np.nanmin(v)), float(np.nanmax(v))))
            mappable = ax.tripcolor(Triangulation(pts @ ex, pts @ ey, conn), v, shading='gouraud', cmap=cmap, norm=Normalize(lo, hi))
            last = L
        if mappable is not None:
            cax = fig.add_axes([0.55, 0.10, 0.40, 0.03])
            cb = fig.colorbar(mappable, cax=cax, orientation='horizontal')
            cb.set_label(title_of(last.get('field')))
        text = ((title + '\n') if title else '') + time_text(t, times, iterating)
        left, top = label_pos.endswith('left'), label_pos.startswith('top')
        fig.text(0.02 if left else 0.98, 0.98 if top else 0.02, text, ha='left' if left else 'right', va='top' if top else 'bottom',
                 family='monospace', weight='bold', fontsize=max(12, size[1] // 45), bbox=dict(facecolor='white', alpha=0.85, edgecolor='#cccccc'))
        f = out / ('frame_%04d.%s' % (k, fmt))
        fig.savefig(f, dpi=dpi, **({'pil_kwargs': {'quality': 92}} if fmt == 'jpg' else {}))
        plt.close(fig)
        written.append(f)
        if k % 25 == 0 or k == len(times):
            say('  %d of %d frames' % (k, len(times)))
    return written


def frames(case, name, out=None, size=None, fmt='png', every=1, title=None, label=None, two_d=False, say=print):
    import run
    import setup
    case = Path(case).resolve()
    model = setup.load(case)
    s = SC.scene_of(model, name)
    times = SC.scene_times(case, model, name, settled=run.running(case))[::max(1, int(every))]
    if not times:
        raise FramesError('%s has no recorded times yet (it is recorded while the solver runs)' % name)
    view = s.get('view') or {}
    cam = view.get('camera') or {}
    if size is None:
        aspect = float(cam.get('aspect') or 1.6)
        size = (1280, int(round(1280 / aspect / 2)) * 2)
    lb = view.get('label') or {}
    label = label or (lb.get('pos') if lb.get('pos') not in (None, 'none') else 'top-left')
    title = lb.get('title', '') if title is None else title
    fmt = 'jpg' if fmt in ('jpg', 'jpeg') else 'png'
    out = Path(out) if out else case / 'images' / ('%s_frames_%s' % (name, _time.strftime('%Y%m%d_%H%M%S')))
    out.mkdir(parents=True, exist_ok=True)
    phys = F.Physics(model, case)
    if two_d:
        return out, render_2d(case, model, name, s, times, out, size, fmt, label, title, phys, say)
    ok, why = probe_offscreen()
    if not ok:
        raise FramesError('off-screen drawing is not available here: %s. Run it where an X display is set (DISPLAY), '
                          'or with --2d for a view of plane cuts in one plane' % why)
    return out, render_3d(case, model, name, s, times, out, size, fmt, label, title, phys, say)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('case')
    ap.add_argument('scene')
    ap.add_argument('--out', default=None)
    ap.add_argument('--size', default=None, help='W x H in pixels (default 1280 wide, the shape of the view it was saved from)')
    ap.add_argument('--format', default='png', choices=['png', 'jpg', 'jpeg'])
    ap.add_argument('--every', type=int, default=1, help='every K-th recorded time')
    ap.add_argument('--title', default=None)
    ap.add_argument('--label', default=None, choices=['top-left', 'top-right', 'bottom-left', 'bottom-right'])
    ap.add_argument('--video', action='store_true', help='stitch the frames afterwards (tools/post/stitch.py)')
    ap.add_argument('--fps', type=float, default=10.0)
    ap.add_argument('--2d', dest='two_d', action='store_true', help='plane cuts in one plane, face-on, with matplotlib (no display needed)')
    a = ap.parse_args()
    size = None
    if a.size:
        w, h = a.size.lower().split('x')
        size = (int(w), int(h))
    try:
        out, written = frames(a.case, a.scene, a.out, size, a.format, a.every, a.title, a.label, a.two_d)
    except (FramesError, SC.SceneError, F.PostError) as e:
        print('scene_frames: %s' % e)
        sys.exit(2)
    print('%d frames in %s' % (len(written), out))
    if a.video:
        import stitch
        r = stitch.stitch(out, a.fps, say=print)
        for k, v in r['written'].items():
            print('  %-5s %s' % (k, v))


if __name__ == '__main__':
    main()
