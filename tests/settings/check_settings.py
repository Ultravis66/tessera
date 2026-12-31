#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Does every mesher setting do what it says?  One small mesh per setting, measured.

For each option of the Geometry, Refinement and Boundary layers tabs a small case is meshed
with the option changed, and the mesh is measured (cell sizes where the option should act,
boundary-layer heights, log lines). The verdict per option:

    works           the measured effect is the documented one
    has effect      the mesh changes, the effect is not one this check can put a number on
    no effect here  the mesh is identical on this test geometry (the option needs geometry
                    this check does not have, or it does nothing)
    BROKEN          the mesher fails, or the effect contradicts the documentation
    not covered     no test here (says why)

    tests/settings/check_settings.py [--only substring] [--jobs 6] [--redo] [--report file.md]

Cases go to work/settings_check/<id>/ (CHECK_WORK to change); a finished case is reused
unless --redo. Two base geometries: S, a sphere (D = 1) in a box, and P, a straight pipe
(wall, inlet, outlet).
"""
import argparse
import copy
import json
import os
import re
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(REPO / 'tools/summary'), str(REPO / 'tools/schema'), str(REPO / 'tools/validation')]
import foamdict  # noqa: E402
import geom  # noqa: E402
from layer_report import Mesh, measure_patch  # noqa: E402

WORK = Path(os.environ.get('CHECK_WORK', str(REPO / 'work/settings_check')))
BUILD = Path(os.environ.get('CHECK_BUILD', str(REPO / 'build')))
MAXC = 0.5


def snapped(size, maxc=MAXC):
    k = 0
    while maxc / 2 ** k > size * (1 + 1e-9):
        k += 1
    return maxc / 2 ** k


# ------------------------------------------------------------- geometry ----

def surface_S():
    return geom.box_with_body([-3, -3, -3], [5, 3, 3], geom.sphere([0, 0, 0], 0.5, 48),
                              faces=('inlet', 'outlet', 'side', 'side', 'side', 'side'))


def surface_P():
    x = np.linspace(0, 3, 13)
    return geom.revolve(x, 0.5 + 0 * x, 48)


def write_base(kind, d):
    (d / 'constant').mkdir(parents=True, exist_ok=True)
    geom.write(surface_S() if kind == 'S' else surface_P(), d / 'constant/geometry.fms')


def write_soup_stl(path, jitter):
    """The sphere-in-box surface as an STL whose triangles do not share points exactly:
    every corner is moved by up to `jitter`, so the surface has hairline cracks."""
    P, T, R, patches = surface_S()
    rng = np.random.default_rng(3)
    with open(path, 'w') as f:
        for i, p in enumerate(patches):
            f.write('solid %s\n' % p['name'])
            for t in T[R == i]:
                q = P[t] + rng.uniform(-jitter, jitter, (3, 3))
                n = np.cross(q[1] - q[0], q[2] - q[0])
                n = n / (np.linalg.norm(n) + 1e-300)
                f.write(' facet normal %.9g %.9g %.9g\n  outer loop\n' % tuple(n))
                for v in q:
                    f.write('   vertex %.12g %.12g %.12g\n' % tuple(v))
                f.write('  endloop\n endfacet\n')
            f.write('endsolid %s\n' % p['name'])


def write_small_sphere_stl(path):
    P, T, R, patches = geom.sphere([3, 0, 0], 0.4, 24, name='probe')
    with open(path, 'w') as f:
        f.write('solid probe\n')
        for t in T:
            q = P[t]
            n = np.cross(q[1] - q[0], q[2] - q[0])
            n = n / (np.linalg.norm(n) + 1e-300)
            f.write(' facet normal %.9g %.9g %.9g\n  outer loop\n' % tuple(n))
            for v in q:
                f.write('   vertex %.12g %.12g %.12g\n' % tuple(v))
            f.write('  endloop\n endfacet\n')
        f.write('endsolid probe\n')


def write_edge_vtk(path):
    pts = [(2.5 + 0.1 * i, 0.0, 0.0) for i in range(11)]
    with open(path, 'w') as f:
        f.write('# vtk DataFile Version 3.0\nline\nASCII\nDATASET POLYDATA\nPOINTS %d float\n' % len(pts))
        for p in pts:
            f.write('%g %g %g\n' % p)
        f.write('LINES %d %d\n' % (len(pts) - 1, 3 * (len(pts) - 1)))
        for i in range(len(pts) - 1):
            f.write('2 %d %d\n' % (i, i + 1))


CONTROL = ('FoamFile\n{\n    version 2.0;\n    format ascii;\n    class dictionary;\n    object controlDict;\n}\n'
           'application cartesianMesh;\nstartFrom latestTime;\nstartTime 0;\nstopAt endTime;\nendTime 1;\ndeltaT 1;\n'
           'writeControl timeStep;\nwriteInterval 1;\nwriteFormat binary;\nwritePrecision 10;\n')
SCHEMES = ('FoamFile\n{\n    version 2.0;\n    format ascii;\n    class dictionary;\n    object %s;\n}\n')


def base_dict(kind):
    if kind == 'S':
        return {'surfaceFile': 'constant/geometry.fms', 'maxCellSize': MAXC,
                'localRefinement': {'sphere': {'cellSize': 0.125}}}
    return {'surfaceFile': 'constant/geometry.fms', 'maxCellSize': 0.125}


def sphere_layers(n=5, ratio=1.2, **kw):
    v = {'nLayers': n, 'thicknessRatio': ratio}
    v.update(kw)
    return {'patchBoundaryLayers': {'sphere': v}}


def wall_layers(n=4, ratio=1.2, **kw):
    v = {'nLayers': n, 'thicknessRatio': ratio}
    v.update(kw)
    return {'patchBoundaryLayers': {'wall': v}}


# --------------------------------------------------------------- running ----

class Run:
    def __init__(self, tid, d):
        self.id, self.dir = tid, d
        self.status = (d / 'STATUS').read_text().strip() if (d / 'STATUS').exists() else 'no STATUS'
        self.ok = self.status.startswith(('PASS', 'REVIEW', 'FAIL'))   # a mesh was made
        self.passed = self.status.startswith('PASS')
        self._mesh = None
        self._log = None

    @property
    def m(self):
        if self._mesh is None:
            self._mesh = Mesh(self.dir)
        return self._mesh

    @property
    def log(self):
        if self._log is None:
            p = self.dir / 'log.cartesianMesh'
            self._log = p.read_text(errors='replace') if p.exists() else ''
        return self._log

    def fingerprint(self):
        m = self.m
        return (m.nCells, len(m.P), round(float(np.abs(m.P).sum()), 5))

    def patch_size(self, name, q=50):
        """Size (cube root of the volume) of the cells at a patch. Cells cut by the surface
        are somewhat smaller than the octree size: see at()."""
        p = self.m.patch(name)
        if not p or not p['n']:
            return None
        own = np.unique(self.m.own[p['start']:p['start'] + p['n']])
        return float(np.percentile(self.m.cell_size()[own], q))

    def size_where(self, mask, q=50):
        c = self.m.cCentre
        sel = mask(c[:, 0], c[:, 1], c[:, 2])
        if not sel.any():
            return None
        return float(np.percentile(self.m.cell_size()[sel], q))

    def extent_where(self, mask):
        """Median cell extent along x, y, z of the cells selected."""
        m = self.m
        lo = np.full((m.nCells, 3), np.inf)
        hi = np.full((m.nCells, 3), -np.inf)
        fcell = np.repeat(m.own, m.fSize)
        p = m.P[m.fIdx]
        for k in range(3):
            np.minimum.at(lo[:, k], fcell, p[:, k])
            np.maximum.at(hi[:, k], fcell, p[:, k])
        fi = np.repeat(np.arange(m.nFaces), m.fSize)
        intern = fi < m.nInt
        ncell = m.nei[fi[intern]]
        for k in range(3):
            np.minimum.at(lo[:, k], ncell, p[intern, k])
            np.maximum.at(hi[:, k], ncell, p[intern, k])
        c = m.cCentre
        sel = mask(c[:, 0], c[:, 1], c[:, 2])
        if not sel.any():
            return None
        return np.median(hi[sel] - lo[sel], axis=0)

    def layers(self, patch, n=None):
        p = self.m.patch(patch)
        if not p or not p['n']:
            return None
        return measure_patch(self.m, p, n, sample=1500)


def run_case(t, redo, threads):
    d = WORK / t['id']
    if (d / 'STATUS').exists() and not redo:
        return
    if d.exists():
        shutil.rmtree(d)
    (d / 'system').mkdir(parents=True)
    write_base(t['base'], d)
    (d / 'system/controlDict').write_text(CONTROL)
    (d / 'system/fvSchemes').write_text(SCHEMES % 'fvSchemes' + 'ddtSchemes {}\ngradSchemes {}\ndivSchemes {}\nlaplacianSchemes {}\ninterpolationSchemes {}\nsnGradSchemes {}\n')
    (d / 'system/fvSolution').write_text(SCHEMES % 'fvSolution')
    md = base_dict(t['base'])
    if t.get('change'):
        t['change'](md, d)
    (d / 'system/meshDict').write_text(foamdict.dumps(md))
    subprocess.run([str(REPO / 'tests/tools/run_mesher.sh'), str(d), str(BUILD), str(threads), '15'],
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


# ------------------------------------------------------------------ tests ----

TESTS = []


def test(tid, tab, option, base='S', change=None, about=''):
    def deco(fn):
        TESTS.append({'id': tid, 'tab': tab, 'option': option, 'base': base, 'change': change, 'check': fn, 'about': about})
        return fn
    return deco


def near(a, b, tol=0.25):
    return a is not None and b is not None and abs(a - b) <= tol * abs(b)


def at(size, asked):
    """Cells at a surface that were asked to be `asked` large: cut cells, 75 to 105 percent of it."""
    return size is not None and 0.75 * asked <= size <= 1.05 * asked


def g(v):
    return '-' if v is None else '%.3g' % v


RENAME = {'newPatchNames': {'inlet': {'newName': 'inlet', 'type': 'patch'}, 'outlet': {'newName': 'outlet', 'type': 'patch'},
                            'side': {'newName': 'side', 'type': 'patch'}, 'sphere': {'newName': 'sphere', 'type': 'wall'}}}


def bl(md, **kw):
    md.setdefault('boundaryLayers', {}).update(copy.deepcopy(kw))


def differs(r, other):
    return r.fingerprint() != other.fingerprint()


def generic(r, ref, what=''):
    """Verdict for an option whose effect is only 'the mesh changes'."""
    if not r.ok:
        return 'BROKEN', 'mesher failed: ' + r.status[:80]
    if differs(r, ref):
        return 'has effect', 'mesh changes (%d -> %d cells)%s%s' % (ref.m.nCells, r.m.nCells, '' if r.passed else '; checkMesh FAILS', what)
    return 'no effect here', 'mesh identical to the reference on this geometry'


# -- references
@test('S_base', 'reference', '(sphere in a box, sphere cells 0.125)')
def _(r, R):
    return 'works' if r.passed else 'BROKEN', '%d cells, sphere faces %.3g' % (r.m.nCells, r.patch_size('sphere'))


@test('P_base', 'reference', '(pipe, cells 0.125)', base='P')
def _(r, R):
    return 'works' if r.passed else 'BROKEN', '%d cells' % r.m.nCells


# ---------------------------------------------------------- refinement ----
FAR = lambda x, y, z: (x > 2.7) & (x < 3.3) & (abs(y) < 0.3) & (abs(z) < 0.3)           # inside the test shapes
OUT = lambda x, y, z: (x > 2.2) & (x < 3.8) & (abs(y) > 1.6) & (abs(y) < 2.4) & (abs(z) < 0.6)   # well away from them


@test('R_patch_cellSize', 'Refinement', 'localRefinement/<patch>/cellSize',
      change=lambda md, d: md['localRefinement']['sphere'].update(cellSize=0.0625))
def _(r, R):
    s = r.patch_size('sphere')
    return ('works' if at(s, 0.0625) else 'BROKEN'), 'asked 0.0625 on the sphere: cells there %.3g (reference, asked 0.125: %.3g)' % (s, R['S_base'].patch_size('sphere'))


@test('R_patch_cellSize_snap', 'Refinement', 'localRefinement/<patch>/cellSize (a size that is not a halving)',
      change=lambda md, d: md['localRefinement']['sphere'].update(cellSize=0.1))
def _(r, R):
    s = r.patch_size('sphere')
    return ('works' if at(s, snapped(0.1)) else 'BROKEN'), 'asked 0.1: cells there %.3g, the next halving below (%.4g)' % (s, snapped(0.1))


@test('R_patch_levels', 'Refinement', 'localRefinement/<patch>/additionalRefinementLevels',
      change=lambda md, d: md['localRefinement'].update(sphere={'additionalRefinementLevels': 3}))
def _(r, R):
    s = r.patch_size('sphere')
    return ('works' if at(s, MAXC / 8) else 'BROKEN'), '3 levels below %.3g: cells there %.3g (expected %.4g)' % (MAXC, s, MAXC / 8)


SHELL = lambda x, y, z: (np.sqrt(x * x + y * y + z * z) > 0.75) & (np.sqrt(x * x + y * y + z * z) < 0.95)


@test('R_patch_thickness', 'Refinement', 'localRefinement/<patch>/refinementThickness',
      change=lambda md, d: md['localRefinement']['sphere'].update(cellSize=0.0625, refinementThickness=0.5))
def _(r, R):
    a, b = r.size_where(SHELL), R['R_patch_cellSize'].size_where(SHELL)
    return ('works' if near(a, 0.0625) and b > 1.4 * a else 'BROKEN'), 'cells 0.25-0.45 from the sphere: %.3g with thickness 0.5, %.3g without' % (a, b)


@test('R_patch_min_ref', 'Refinement', '(reference: automatic refinement, minCellSize 0.03125)',
      change=lambda md, d: md.update(minCellSize=0.03125))
def _(r, R):
    return 'works', 'smallest cells at the sphere %.3g (without minCellSize %.3g); %d cells' % (r.patch_size('sphere', 5), R['S_base'].patch_size('sphere', 5), r.m.nCells)


@test('R_patch_minCellSize', 'Refinement', 'localRefinement/<patch>/minCellSize',
      change=lambda md, d: (md.update(minCellSize=0.03125), md['localRefinement']['sphere'].update(minCellSize=0.125)))
def _(r, R):
    a, b, c = r.patch_size('sphere', 5), R['R_patch_min_ref'].patch_size('sphere', 5), R['S_base'].patch_size('sphere', 5)
    if near(b, c, 0.1):
        return 'no effect here', 'automatic refinement does not refine this sphere at all (%.3g), so the per-patch limit has nothing to hold back' % b
    return ('works' if a > 1.4 * b else 'BROKEN'), 'smallest cells at the sphere %.3g with the patch limit 0.125, %.3g without it' % (a, b)


def obj(kind, **kw):
    v = {'type': kind}
    v.update(kw)
    return lambda md, d: md.update(objectRefinements={'probe': v})


BOX = dict(centre=[3.0, 0.0, 0.0], lengthX=1.0, lengthY=1.0, lengthZ=1.0)


@test('R_box_cellSize', 'Refinement', 'objectRefinements/<name> type box: cellSize, centre, lengthX/Y/Z', change=obj('box', cellSize=0.0625, **BOX))
def _(r, R):
    a, b, c = r.size_where(FAR), R['S_base'].size_where(FAR), r.size_where(OUT)
    return ('works' if near(a, 0.0625) and c > 2 * a else 'BROKEN'), 'inside the box %s (asked 0.0625; reference %s); 1.5 away %s' % (g(a), g(b), g(c))


@test('R_box_levels', 'Refinement', 'objectRefinements/<name>/additionalRefinementLevels', change=obj('box', additionalRefinementLevels=3, **BOX))
def _(r, R):
    a = r.size_where(FAR)
    return ('works' if near(a, MAXC / 8) else 'BROKEN'), '3 levels: inside the box %.3g (expected %.4g)' % (a, MAXC / 8)


BOXSHELL = lambda x, y, z: (x > 2.75) & (x < 3.25) & (abs(y) > 0.65) & (abs(y) < 0.85) & (abs(z) < 0.25)


@test('R_box_thickness', 'Refinement', 'objectRefinements/<name>/refinementThickness', change=obj('box', cellSize=0.0625, refinementThickness=0.5, **BOX))
def _(r, R):
    a, b = r.size_where(BOXSHELL), R['R_box_cellSize'].size_where(BOXSHELL)
    return ('works' if near(a, 0.0625) and b > 1.4 * a else 'BROKEN'), '0.15-0.35 outside the box: %.3g with thickness 0.5, %.3g without' % (a, b)


@test('R_sphere', 'Refinement', 'objectRefinements/<name> type sphere: centre, radius', change=obj('sphere', cellSize=0.0625, centre=[3.0, 0.0, 0.0], radius=0.5))
def _(r, R):
    a, c = r.size_where(FAR), r.size_where(OUT)
    return ('works' if near(a, 0.0625) and c > 2 * a else 'BROKEN'), 'inside the sphere %.3g (asked 0.0625); 1.5 away %.3g' % (a, c)


WIDE_END = lambda x, y, z: (x > 2.55) & (x < 2.8) & (np.hypot(y, z) > 0.3) & (np.hypot(y, z) < 0.45)
NARROW_END = lambda x, y, z: (x > 3.2) & (x < 3.45) & (np.hypot(y, z) > 0.45) & (np.hypot(y, z) < 0.6)


@test('R_cone', 'Refinement', 'objectRefinements/<name> type cone: p0, p1, radius0, radius1',
      change=obj('cone', cellSize=0.0625, p0=[2.5, 0.0, 0.0], p1=[3.5, 0.0, 0.0], radius0=0.5, radius1=0.1))
def _(r, R):
    a, b = r.size_where(WIDE_END), r.size_where(NARROW_END)
    return ('works' if near(a, 0.0625) and b > 1.4 * a else 'BROKEN'), 'radius 0.3-0.45 at the wide end %.3g; radius 0.45-0.6 at the narrow end (outside the cone) %.3g' % (a, b)


RING = lambda x, y, z: (x > 2.7) & (x < 3.3) & (np.hypot(y, z) > 0.45) & (np.hypot(y, z) < 0.65)
AXIS = lambda x, y, z: (x > 2.7) & (x < 3.3) & (np.hypot(y, z) < 0.2)


@test('R_hollowCone', 'Refinement', 'objectRefinements/<name> type hollowCone: p0, p1, radius0/1_Inner, radius0/1_Outer',
      change=obj('hollowCone', cellSize=0.0625, p0=[2.5, 0.0, 0.0], p1=[3.5, 0.0, 0.0], radius0_Inner=0.4, radius0_Outer=0.7, radius1_Inner=0.4, radius1_Outer=0.7))
def _(r, R):
    a, b = r.size_where(RING), r.size_where(AXIS)
    return ('works' if near(a, 0.0625) and b is not None and b > 1.4 * a else 'BROKEN'), 'in the ring (radius 0.45-0.65) %s; on the axis, inside the hole, %s' % (g(a), g(b))


LINE = lambda x, y, z: (x > 2.6) & (x < 3.4) & (np.hypot(y, z) < 0.06)


@test('R_line', 'Refinement', 'objectRefinements/<name> type line: p0, p1',
      change=obj('line', cellSize=0.0625, p0=[2.5, 0.0, 0.0], p1=[3.5, 0.0, 0.0]))
def _(r, R):
    a, c = r.size_where(LINE), r.size_where(OUT)
    return ('works' if near(a, 0.0625) and c > 2 * a else 'BROKEN'), 'cells on the line %.3g (asked 0.0625); away from it %.3g' % (a, c)


NEAR_SURF = lambda x, y, z: abs(np.sqrt((x - 3) ** 2 + y * y + z * z) - 0.4) < 0.05
SURF_SHELL = lambda x, y, z: (np.sqrt((x - 3) ** 2 + y * y + z * z) > 0.65) & (np.sqrt((x - 3) ** 2 + y * y + z * z) < 0.8)


def surf(**kw):
    def change(md, d):
        write_small_sphere_stl(d / 'constant/probe.stl')
        v = {'surfaceFile': 'constant/probe.stl'}
        v.update(kw)
        md['surfaceMeshRefinement'] = {'probe': v}
    return change


@test('R_surface_cellSize', 'Refinement', 'surfaceMeshRefinement/<name>: surfaceFile, cellSize', change=surf(cellSize=0.0625))
def _(r, R):
    a, c = r.size_where(NEAR_SURF), r.size_where(OUT)
    return ('works' if near(a, 0.0625) and c > 2 * a else 'BROKEN'), 'cells at the extra surface %.3g (asked 0.0625); away from it %.3g' % (a, c)


@test('R_surface_levels', 'Refinement', 'surfaceMeshRefinement/<name>/additionalRefinementLevels', change=surf(additionalRefinementLevels=3))
def _(r, R):
    a = r.size_where(NEAR_SURF)
    return ('works' if near(a, MAXC / 8) else 'BROKEN'), '3 levels: cells at the extra surface %.3g (expected %.4g)' % (a, MAXC / 8)


@test('R_surface_thickness', 'Refinement', 'surfaceMeshRefinement/<name>/refinementThickness', change=surf(cellSize=0.0625, refinementThickness=0.4))
def _(r, R):
    a, b = r.size_where(SURF_SHELL), R['R_surface_cellSize'].size_where(SURF_SHELL)
    return ('works' if near(a, 0.0625) and b > 1.4 * a else 'BROKEN'), '0.25-0.4 off the extra surface: %.3g with thickness 0.4, %.3g without' % (a, b)


def edge(**kw):
    def change(md, d):
        write_edge_vtk(d / 'constant/probe.vtk')
        v = {'edgeFile': 'constant/probe.vtk'}
        v.update(kw)
        md['edgeMeshRefinement'] = {'probe': v}
    return change


EDGE_SHELL = lambda x, y, z: (x > 2.7) & (x < 3.3) & (np.hypot(y, z) > 0.2) & (np.hypot(y, z) < 0.35)


@test('R_edge_cellSize', 'Refinement', 'edgeMeshRefinement/<name>: edgeFile, cellSize', change=edge(cellSize=0.0625))
def _(r, R):
    a, c = r.size_where(LINE), r.size_where(OUT)
    return ('works' if near(a, 0.0625) and c > 2 * a else 'BROKEN'), 'cells on the edge %.3g (asked 0.0625); away from it %.3g' % (a, c)


@test('R_edge_levels', 'Refinement', 'edgeMeshRefinement/<name>/additionalRefinementLevels', change=edge(additionalRefinementLevels=3))
def _(r, R):
    a = r.size_where(LINE)
    return ('works' if near(a, MAXC / 8) else 'BROKEN'), '3 levels: cells on the edge %.3g (expected %.4g)' % (a, MAXC / 8)


@test('R_edge_thickness', 'Refinement', 'edgeMeshRefinement/<name>/refinementThickness', change=edge(cellSize=0.0625, refinementThickness=0.4))
def _(r, R):
    a, b = r.size_where(EDGE_SHELL), R['R_edge_cellSize'].size_where(EDGE_SHELL)
    return ('works' if near(a, 0.0625) and b > 1.4 * a else 'BROKEN'), '0.2-0.35 off the edge: %.3g with thickness 0.4, %.3g without' % (a, b)


SLABX = lambda x, y, z: (abs(x - 3.0) < 0.6) & (abs(y) < 0.6) & (abs(z) < 0.6)


@test('R_aniso_plane', 'Refinement', 'anisotropicSources/<name> type plane: origin, normal, scalingDistance, scalingFactor',
      change=lambda md, d: md.update(anisotropicSources={'probe': {'type': 'plane', 'origin': [3.0, 0.0, 0.0], 'normal': [1.0, 0.0, 0.0],
                                                                   'scalingDistance': 1.0, 'scalingFactor': 0.5}}))
def _(r, R):
    e, e0 = r.extent_where(SLABX), R['S_base'].extent_where(SLABX)
    ratio = (e[0] / e[1]) / (e0[0] / e0[1])
    return ('works' if near(ratio, 0.5, 0.3) else ('has effect' if abs(ratio - 1) > 0.15 else 'BROKEN')), \
        'factor 0.5 normal to x: cells near the plane are %.3g x %.3g x %.3g (x/y %.2f of the reference)' % (e[0], e[1], e[2], ratio)


@test('R_aniso_box', 'Refinement', 'anisotropicSources/<name> type box: centre, lengthX/Y/Z, scaleX/Y/Z',
      change=lambda md, d: md.update(anisotropicSources={'probe': {'type': 'box', 'centre': [3.0, 0.0, 0.0], 'lengthX': 2.0, 'lengthY': 2.0, 'lengthZ': 2.0,
                                                                   'scaleX': 1.0, 'scaleY': 0.5, 'scaleZ': 1.0}}))
def _(r, R):
    e, e0 = r.extent_where(SLABX), R['S_base'].extent_where(SLABX)
    ratio = (e[1] / e[0]) / (e0[1] / e0[0])
    return ('works' if near(ratio, 0.5, 0.3) else ('has effect' if abs(ratio - 1) > 0.15 else 'BROKEN')), \
        'scaleY 0.5 in the box: cells are %.3g x %.3g x %.3g (y/x %.2f of the reference)' % (e[0], e[1], e[2], ratio)


@test('R_patchCellSize', 'Refinement', 'patchCellSize/<name>/cellSize (stock cfMesh spelling)',
      change=lambda md, d: (md.pop('localRefinement'), md.update(patchCellSize={'sphere': {'cellSize': 0.0625}})))
def _(r, R):
    s = r.patch_size('sphere')
    return ('works' if at(s, 0.0625) else 'BROKEN'), 'asked 0.0625 on the sphere: cells there %.3g' % s


# ------------------------------------------------------------- geometry ----

def soup(jitter, **pre):
    def change(md, d):
        write_soup_stl(d / 'constant/soup.stl', jitter)
        md['surfaceFile'] = 'constant/soup.stl'
        md['renameBoundary'] = copy.deepcopy(RENAME)
        if pre:
            md['geometryPreprocessing'] = dict(pre)
    return change


def welded(log):
    m = re.search(r'(?im)^.*(weld|merg)[^\n]*?(\d+)[^\n]*$', log)
    lines = [l.strip() for l in log.splitlines() if re.search(r'(?i)geometry preprocessing|weld|near-coincident|  Surface:', l)]
    return lines[:8]


@test('G_stl', 'Geometry', 'surfaceFile (.stl with solid names in place of .fms)',
      change=lambda md, d: (geom.write(surface_S(), d / 'constant/geometry.stl'), md.update(surfaceFile='constant/geometry.stl', renameBoundary=copy.deepcopy(RENAME))))
def _(r, R):
    names = sorted(p['name'] for p in r.m.patches if p['n'])
    ref = sorted(p['name'] for p in R['S_base'].m.patches if p['n'])
    ok = r.passed and names == ref and near(r.m.nCells, R['S_base'].m.nCells, 0.1)
    return ('works' if ok else 'BROKEN'), 'patches %s; %d cells (.fms: %d)' % (', '.join(names), r.m.nCells, R['S_base'].m.nCells)


@test('G_stl_notypes', 'Geometry', 'surfaceFile .stl without patch types under Patches (renameBoundary)',
      change=lambda md, d: (geom.write(surface_S(), d / 'constant/geometry.stl'), md.update(surfaceFile='constant/geometry.stl')))
def _(r, R):
    types = sorted({p['type'] for p in r.m.patches if p['n']})
    return 'has effect', 'every patch comes out as type %s and checkMesh %s: an .stl carries no types, they must be set under Patches (New case in the GUI does it)' % (
        '/'.join(types), 'passes' if r.passed else 'fails')


@test('G_soup_off', 'Geometry', '(reference: surface with hairline cracks, no preprocessing)', change=soup(2e-5))
def _(r, R):
    return 'works', 'status %s' % r.status[:70]


@test('G_active', 'Geometry', 'geometryPreprocessing/active + weldNearPoints + weldTolerance', change=soup(2e-5, active=True, weldNearPoints=True, weldTolerance=1e-4))
def _(r, R):
    lines = welded(r.log)
    ok = r.passed and any('Welded' in l for l in lines)
    return ('works' if ok else 'BROKEN'), 'status %s (without preprocessing: %s) | log: %s' % (r.status[:30], R['G_soup_off'].status[:30], ' / '.join(lines[1:5]))


@test('G_inactive', 'Geometry', 'geometryPreprocessing/active false', change=soup(2e-5, active=False, weldNearPoints=True, weldTolerance=1e-4))
def _(r, R):
    ran = 'Geometry preprocessing' in r.log
    return ('works' if not ran else 'BROKEN'), 'preprocessing %s; status %s' % ('ran' if ran else 'did not run', r.status[:40])


@test('G_reportOnly', 'Geometry', 'geometryPreprocessing/reportOnly', change=soup(2e-5, active=True, reportOnly=True, weldTolerance=1e-4))
def _(r, R):
    lines = welded(r.log)
    same = r.ok and R['G_soup_off'].ok and not differs(r, R['G_soup_off'])
    return ('works' if lines and same else 'BROKEN'), 'log: %s | mesh %s the run without preprocessing' % (' / '.join(lines[1:5]), 'identical to' if same else 'differs from')


@test('G_noWeld', 'Geometry', 'geometryPreprocessing/weldNearPoints false', change=soup(2e-5, active=True, weldNearPoints=False, weldTolerance=1e-4))
def _(r, R):
    lines = welded(r.log)
    same = r.ok and R['G_soup_off'].ok and not differs(r, R['G_soup_off'])
    return ('works' if same and not any('Welded' in l for l in lines) else 'BROKEN'), 'nothing welded; mesh %s the run without preprocessing' % ('identical to' if same else 'differs from')


@test('G_tolSmall', 'Geometry', 'geometryPreprocessing/weldTolerance (smaller than the cracks)', change=soup(2e-5, active=True, weldNearPoints=True, weldTolerance=1e-7))
def _(r, R):
    lines = welded(r.log)
    n = [re.search(r'Welded: (\d+)', l) for l in lines]
    n = [int(m.group(1)) for m in n if m]
    n0 = [int(m.group(1)) for m in [re.search(r'Welded: (\d+)', l) for l in welded(R['G_active'].log)] if m]
    return ('works' if n0 and (not n or n[0] < n0[0]) else 'BROKEN'), 'tolerance 1e-7 welds %s points, 1e-4 welds %s (cracks are 2e-5 wide)' % (n[0] if n else 0, n0[0] if n0 else '?')


@test('G_autoScale', 'Geometry', 'geometryPreprocessing/autoScaleWithCellSize + minFeatureToCellRatio',
      change=soup(2e-5, active=True, weldNearPoints=True, weldTolerance=1.0, autoScaleWithCellSize=True, minFeatureToCellRatio=0.001))
def _(r, R):
    m = re.search(r'autoScaleWithCellSize minCellSize=(\S+) ratio=(\S+) => weldTolerance=(\S+)', r.log)
    if not m:
        return 'BROKEN', 'no autoScale line in the log'
    tol = float(m.group(3))
    return ('works' if near(tol, 0.001 * MAXC, 0.01) else 'BROKEN'), 'tolerance 1.0 asked, limited to ratio x cell size = %g (log: %g)' % (0.001 * MAXC, tol)


@test('G_selective', 'Geometry', 'geometryPreprocessing/selectiveWeld', change=soup(2e-5, active=True, weldNearPoints=True, weldTolerance=1e-4, selectiveWeld=True))
def _(r, R):
    lines = welded(r.log)
    same = r.ok and R['G_active'].ok and not differs(r, R['G_active'])
    return ('no effect here' if same else 'has effect'), 'log: %s | mesh %s the plain weld' % (' / '.join(lines[:4]), 'identical to' if same else 'differs from')


@test('G_diag', 'Geometry', 'geometryPreprocessing/writeDiagnostics', change=soup(2e-5, active=True, weldNearPoints=True, weldTolerance=1e-4, writeDiagnostics=True))
def _(r, R):
    a = {p.name for p in r.dir.rglob('*') if p.is_file()}
    b = {p.name for p in R['G_active'].dir.rglob('*') if p.is_file()}
    new = sorted(a - b)
    return ('works' if new else 'no effect here'), ('extra files: ' + ', '.join(new[:6])) if new else 'no extra files written'


# ------------------------------------------------------ boundary layers ----

def rep(v):
    if not v:
        return 'no layers'
    return '%.0f %% of the wall, %d layers, first %.3g, ratio %s, stack %.3g, jump to next cell %s' % (
        v['areaWithLayersPct'], v['layersMedian'], v['firstLayer'] or 0, '%.2f' % v['ratio'] if v['ratio'] else '-',
        v['stack'] or 0, '%.1f' % v['jumpToNextCell'] if v['jumpToNextCell'] else '-')


@test('B_patch_n', 'Boundary layers', 'patchBoundaryLayers/<patch>/nLayers', change=lambda md, d: bl(md, **sphere_layers(5, 1.2)))
def _(r, R):
    v = r.layers('sphere', 5)
    others = [p['name'] for p in r.m.patches if p['n'] and p['name'] != 'sphere' and (r.layers(p['name'], 5) or {}).get('areaWithAllLayersPct', 0) > 10]
    ok = v['layersMedian'] == 5 and v['areaWithLayersPct'] > 90 and not others
    return ('works' if ok else 'BROKEN'), 'sphere: %s; layers on other patches: %s' % (rep(v), ', '.join(others) or 'none')


@test('B_global_n', 'Boundary layers', 'nLayers (global: every patch)', change=lambda md, d: bl(md, nLayers=3, thicknessRatio=1.2))
def _(r, R):
    got = {p['name']: (r.layers(p['name'], 3) or {}) for p in r.m.patches if p['n']}
    txt = '; '.join('%s %.0f %%' % (k, v.get('areaWithAllLayersPct', 0)) for k, v in got.items())
    ok = all(v.get('areaWithAllLayersPct', 0) > 50 for v in got.values())
    return ('works' if ok else 'has effect'), 'area with all 3 layers, on every patch, inlet and outlet included: ' + txt + ('' if r.passed else ' | checkMesh FAILS')


@test('B_ratio12', 'Boundary layers', '(reference: 5 layers, ratio 1.2)', change=lambda md, d: bl(md, **sphere_layers(5, 1.2)))
def _(r, R):
    return 'works', rep(r.layers('sphere', 5))


@test('B_patch_ratio', 'Boundary layers', 'patchBoundaryLayers/<patch>/thicknessRatio', change=lambda md, d: bl(md, **sphere_layers(5, 1.5)))
def _(r, R):
    v, w = r.layers('sphere', 5), R['B_ratio12'].layers('sphere', 5)
    ok = near(v['ratio'], 1.5, 0.05) and near(w['ratio'], 1.2, 0.05)
    return ('works' if ok else 'BROKEN'), 'ratio measured %.2f (asked 1.5) and %.2f (asked 1.2); stack %.3g and %.3g: the ratio redistributes a fixed stack' % (v['ratio'], w['ratio'], v['stack'], w['stack'])


@test('B_global_ratio', 'Boundary layers', 'thicknessRatio (global)',
      change=lambda md, d: bl(md, thicknessRatio=1.5, patchBoundaryLayers={'sphere': {'nLayers': 5}}))
def _(r, R):
    v = r.layers('sphere', 5)
    return ('works' if near(v['ratio'], 1.5, 0.05) else 'BROKEN'), 'ratio measured %.2f (asked 1.5 globally, layers per patch)' % (v['ratio'] or 0)


@test('B_patch_h1', 'Boundary layers', 'patchBoundaryLayers/<patch>/maxFirstLayerThickness (a limit that applies)',
      change=lambda md, d: bl(md, **sphere_layers(5, 1.2, maxFirstLayerThickness=0.002)))
def _(r, R):
    v, w = r.layers('sphere', 5), R['B_ratio12'].layers('sphere', 5)
    ok = near(v['firstLayer'], 0.002, 0.1)
    return ('works' if ok else 'BROKEN'), 'first layer %.3g (limit 0.002; without it %.3g); %d layers found, jump to the next cell %.1f' % (
        v['firstLayer'], w['firstLayer'], v['layersMedian'], v['jumpToNextCell'] or 0)


@test('B_global_h1', 'Boundary layers', 'maxFirstLayerThickness (global)',
      change=lambda md, d: bl(md, maxFirstLayerThickness=0.002, patchBoundaryLayers={'sphere': {'nLayers': 5, 'thicknessRatio': 1.2}}))
def _(r, R):
    v = r.layers('sphere', 5)
    return ('works' if near(v['firstLayer'], 0.002, 0.1) else 'BROKEN'), 'first layer %.3g (global limit 0.002)' % v['firstLayer']


@test('B_h1_large', 'Boundary layers', 'maxFirstLayerThickness larger than the layers (documented: an upper limit only)',
      change=lambda md, d: bl(md, **sphere_layers(5, 1.2, maxFirstLayerThickness=0.05)))
def _(r, R):
    v, w = r.layers('sphere', 5), R['B_ratio12'].layers('sphere', 5)
    same = near(v['firstLayer'], w['firstLayer'], 0.02)
    return ('works' if same else 'BROKEN'), 'first layer %.3g, the same as without the setting (%.3g): it is not a target height' % (v['firstLayer'], w['firstLayer'])


@test('B_stretch', 'Boundary layers', 'cappedFirstLayerGrowth stretch',
      change=lambda md, d: bl(md, cappedFirstLayerGrowth='stretch', **sphere_layers(5, 1.2, maxFirstLayerThickness=0.002)))
def _(r, R):
    v, w = r.layers('sphere', 5), R['B_patch_h1'].layers('sphere', 5)
    ok = near(v['firstLayer'], 0.002, 0.1) and (v['jumpToNextCell'] or 99) < 0.6 * (w['jumpToNextCell'] or 0)
    return ('works' if ok else 'BROKEN'), 'stretch: %s | remainder: %s' % (rep(v), rep(w))


for _m in ('legacy', 'legacyEnhanced', 'constraintPlanner'):
    @test('B_method_' + _m, 'Boundary layers', 'boundaryLayerArchitecture ' + _m,
          change=(lambda m: lambda md, d: bl(md, boundaryLayerArchitecture=m, **sphere_layers(5, 1.2)))(_m))
    def _(r, R):
        v = r.layers('sphere', 5)
        ok = r.passed and v['layersMedian'] == 5 and near(v['ratio'], 1.2, 0.05)
        return ('works' if ok else 'BROKEN'), rep(v) + ('' if r.passed else ' | ' + r.status[:60])


@test('B_method_offsetLayers', 'Boundary layers', 'boundaryLayerArchitecture offsetLayers',
      change=lambda md, d: bl(md, boundaryLayerArchitecture='offsetLayers', **sphere_layers(5, 1.3, maxFirstLayerThickness=0.01)))
def _(r, R):
    if not r.ok:
        return 'BROKEN', r.status[:90]
    v = r.layers('sphere', 5)
    want = 0.01 * (1.3 ** 5 - 1) / 0.3
    ok = r.passed and v['layersMedian'] == 5 and near(v['firstLayer'], 0.01, 0.05) and near(v['ratio'], 1.3, 0.05) and near(v['stack'], want, 0.1)
    return ('works' if ok else 'BROKEN'), 'asked first 0.01, ratio 1.3, 5 layers (stack %.3g): %s%s' % (want, rep(v), '' if r.passed else ' | ' + r.status[:60])


@test('B_offset_noH1', 'Boundary layers', 'offsetLayers without maxFirstLayerThickness (documented: no layers there)',
      change=lambda md, d: bl(md, boundaryLayerArchitecture='offsetLayers', **sphere_layers(5, 1.3)))
def _(r, R):
    msg = [l.strip() for l in r.log.splitlines() if 'maxFirstLayerThickness' in l][:1]
    v = r.layers('sphere', 5) if r.ok else None
    none = not v or v.get('areaWithAllLayersPct', 0) < 10
    return ('works' if msg and none else 'BROKEN'), 'no layers are made and the log says why: %s' % (msg[0][:140] if msg else 'NO MESSAGE')


@test('B_offset_target', 'Boundary layers', 'offsetLayers + targetLayerThickness with a first layer height (the ratio is found)',
      change=lambda md, d: bl(md, boundaryLayerArchitecture='offsetLayers',
                              **sphere_layers(5, 1.3, maxFirstLayerThickness=0.01, targetLayerThickness=0.08)))
def _(r, R):
    if not r.ok:
        return 'BROKEN', r.status[:90]
    v = r.layers('sphere', 5)
    want = 1.2391                                    # 0.01 (r^5 - 1)/(r - 1) = 0.08
    ok = (r.passed and v['layersMedian'] == 5 and near(v['firstLayer'], 0.01, 0.05)
          and near(v['ratio'], want, 0.03) and near(v['stack'], 0.08, 0.05))
    return ('works' if ok else 'BROKEN'), 'asked 5 layers, 0.08 thick, first 0.01 (ratio %.4g): %s%s' % (want, rep(v), '' if r.passed else ' | ' + r.status[:60])


@test('B_offset_target_noH1', 'Boundary layers', 'offsetLayers + targetLayerThickness without a first layer height (thicknessRatio stays)',
      change=lambda md, d: bl(md, boundaryLayerArchitecture='offsetLayers', **sphere_layers(5, 1.3, targetLayerThickness=0.08)))
def _(r, R):
    if not r.ok:
        return 'BROKEN', r.status[:90]
    v = r.layers('sphere', 5)
    first = 0.08 * 0.3 / (1.3 ** 5 - 1)
    ok = (r.passed and v['layersMedian'] == 5 and near(v['firstLayer'], first, 0.05)
          and near(v['ratio'], 1.3, 0.03) and near(v['stack'], 0.08, 0.05))
    return ('works' if ok else 'BROKEN'), 'asked 5 layers, 0.08 thick, ratio 1.3 (first %.3g): %s%s' % (first, rep(v), '' if r.passed else ' | ' + r.status[:60])


# the pipe: a layered wall that meets an inlet and an outlet
@test('B_pipe_ref', 'Boundary layers', '(reference: pipe, 4 layers on the wall)', base='P', change=lambda md, d: bl(md, **wall_layers()))
def _(r, R):
    return ('works' if r.passed else 'BROKEN'), 'wall: %s | %s' % (rep(r.layers('wall', 4)), r.status[:40])


@test('B_excluded', 'Boundary layers', 'excludedPatches', base='P',
      change=lambda md, d: bl(md, nLayers=4, thicknessRatio=1.2, excludedPatches=['inlet', 'outlet']))
def _(r, R):
    io = [(r.layers(n, 4) or {}).get('areaWithAllLayersPct', 0) for n in ('wall', 'inlet', 'outlet')]
    ref = [(R['B_global_pipe'].layers(n, 4) or {}).get('areaWithAllLayersPct', 0) for n in ('wall', 'inlet', 'outlet')]
    ok = io[0] > 80 and max(io[1:]) < 10 and min(ref[1:]) > 30
    return ('works' if ok else 'BROKEN'), 'area with all 4 layers: wall %.0f %%, inlet %.0f %%, outlet %.0f %% (nothing excluded: %.0f / %.0f / %.0f %%)' % (io[0], io[1], io[2], ref[0], ref[1], ref[2])


@test('B_global_pipe', 'Boundary layers', '(reference: pipe, global 4 layers, nothing excluded)', base='P',
      change=lambda md, d: bl(md, nLayers=4, thicknessRatio=1.2))
def _(r, R):
    io = [(r.layers(n, 4) or {}).get('areaWithAllLayersPct', 0) for n in ('wall', 'inlet', 'outlet')]
    return 'works', 'area with all 4 layers: wall %.0f %%, inlet %.0f %%, outlet %.0f %% | %s' % (io[0], io[1], io[2], r.status[:50])


@test('B_roles_io', 'Boundary layers', 'patchRoles/inletOutlet (documented: no layers on these)', base='P',
      change=lambda md, d: bl(md, nLayers=4, thicknessRatio=1.2, patchRoles={'inletOutlet': ['inlet', 'outlet'], 'wall': ['wall']}))
def _(r, R):
    io = [(r.layers(n, 4) or {}).get('areaWithAllLayersPct', 0) for n in ('wall', 'inlet', 'outlet')]
    ok = io[0] > 80 and max(io[1:]) < 10
    same = not differs(r, R['B_global_pipe'])
    return ('works' if ok else ('no effect here' if same else 'BROKEN')), 'area with all 4 layers: wall %.0f %%, inlet %.0f %%, outlet %.0f %%%s' % (
        io[0], io[1], io[2], ' (mesh identical to the run without roles)' if same else '')


def pipe_generic(tid, option, **kw):
    @test(tid, 'Boundary layers', option, base='P', change=lambda md, d: bl(md, **dict(wall_layers(), **kw)))
    def _(r, R):
        v, t = generic(r, R['B_pipe_ref'])
        if r.ok:
            t += ' | wall: ' + rep(r.layers('wall', 4))
        return v, t


pipe_generic('B_termination', 'terminationPatches', terminationPatches=['inlet', 'outlet'])
pipe_generic('B_roles_wall', 'patchRoles/wall + inletOutlet (with layers per patch)', patchRoles={'inletOutlet': ['inlet', 'outlet'], 'wall': ['wall']})
pipe_generic('B_roles_periodic', 'patchRoles/periodic', patchRoles={'periodic': ['inlet', 'outlet'], 'wall': ['wall']})
pipe_generic('B_roles_blade', 'patchRoles/blade, hub, shroud (turbomachinery)', patchRoles={'blade': ['wall'], 'hub': ['inlet'], 'shroud': ['outlet']})
pipe_generic('B_untangle', 'untangleLayers false', untangleLayers=False)
pipe_generic('B_postSnap', 'postBLSnap true', postBLSnap=True)
pipe_generic('B_postSnapTol', 'postBLSnap + postBLSnapTolerance 1e-9', postBLSnap=True, postBLSnapTolerance=1e-9)
pipe_generic('B_census', 'cfmitchV52aFrontCensus true (a diagnostic: the mesh must not change)', cfmitchV52aFrontCensus=True)


@test('B_discontinuity', 'Boundary layers', 'patchBoundaryLayers/<patch>/allowDiscontinuity', base='P',
      change=lambda md, d: bl(md, **wall_layers(allowDiscontinuity=True)))
def _(r, R):
    v, t = generic(r, R['B_pipe_ref'])
    return v, t + (' | wall: ' + rep(r.layers('wall', 4)) if r.ok else '')


@test('B_opt_ref', 'Boundary layers', 'optimiseLayer true', base='P', change=lambda md, d: bl(md, optimiseLayer=True, **wall_layers()))
def _(r, R):
    v, t = generic(r, R['B_pipe_ref'])
    return v, t + (' | wall: ' + rep(r.layers('wall', 4)) if r.ok else '')


def opt_generic(tid, option, **params):
    @test(tid, 'Boundary layers', option, base='P',
          change=lambda md, d: bl(md, optimiseLayer=True, optimisationParameters=dict(params), **wall_layers()))
    def _(r, R):
        return generic(r, R['B_opt_ref'], ' against optimiseLayer with defaults')


opt_generic('B_opt_nSmooth', 'optimisationParameters/nSmoothNormals 0', nSmoothNormals=0)
opt_generic('B_opt_iter', 'optimisationParameters/maxNumIterations 1', maxNumIterations=1)
opt_generic('B_opt_thickIter', 'optimisationParameters/maxThicknessIterations 1', maxThicknessIterations=1)
opt_generic('B_opt_relTol', 'optimisationParameters/relThicknessTol 0.01', relThicknessTol=0.01)
opt_generic('B_opt_feature', 'optimisationParameters/featureSizeFactor 0.05', featureSizeFactor=0.05)
opt_generic('B_opt_minFrac', 'optimisationParameters/minThicknessFraction 0.9', minThicknessFraction=0.9)
opt_generic('B_opt_recalc', 'optimisationParameters/reCalculateNormals false', reCalculateNormals=False)
opt_generic('B_opt_recalc2', 'optimisationParameters/recalculateNormals false (other spelling)', recalculateNormals=False)
opt_generic('B_opt_flat', 'optimisationParameters/relFlatnessTol 0.9', relFlatnessTol=0.9)


@test('B_opt_buffer', 'Boundary layers', 'optimiseLayerBuffer true (with optimiseLayer)', base='P',
      change=lambda md, d: bl(md, optimiseLayer=True, optimiseLayerBuffer=True, **wall_layers()))
def _(r, R):
    return generic(r, R['B_opt_ref'], ' against optimiseLayer alone')


@test('B_plan_ref', 'Boundary layers', '(reference: pipe, constraintPlanner)', base='P',
      change=lambda md, d: bl(md, boundaryLayerArchitecture='constraintPlanner', **wall_layers()))
def _(r, R):
    same = r.ok and not differs(r, R['B_pipe_ref'])
    return ('works' if r.passed else 'BROKEN'), 'wall: %s | mesh %s Legacy enhanced' % (rep(r.layers('wall', 4)), 'identical to' if same else 'differs from')


def plan_generic(tid, option, cp):
    @test(tid, 'Boundary layers', option, base='P',
          change=lambda md, d: bl(md, boundaryLayerArchitecture='constraintPlanner', constraintPlanner=copy.deepcopy(cp), **wall_layers()))
    def _(r, R):
        return generic(r, R['B_plan_ref'], ' against the planner with defaults')


plan_generic('B_plan_step', 'constraintPlanner/maxLayerStep 1', {'maxLayerStep': 1})
plan_generic('B_plan_floor', 'constraintPlanner/neutralProjectionFloor 0.5', {'neutralProjectionFloor': 0.5})
plan_generic('B_plan_hp_off', 'constraintPlanner/heightPlanner/enabled false', {'heightPlanner': {'enabled': False}})
plan_generic('B_plan_hp_iter', 'constraintPlanner/heightPlanner/iterations 1', {'heightPlanner': {'enabled': True, 'iterations': 1}})
plan_generic('B_plan_hp_ratio', 'constraintPlanner/heightPlanner/maxEdgeRatio 1.05', {'heightPlanner': {'enabled': True, 'maxEdgeRatio': 1.05}})
plan_generic('B_plan_hp_move', 'constraintPlanner/heightPlanner/maxMoveFraction 0.01', {'heightPlanner': {'enabled': True, 'maxMoveFraction': 0.01}})

# ------------------------------------------------------------ cut cells ----

def wall_error(r, patch, radius, axis=None):
    """Distance of a patch's points from the sphere (axis None) or the cylinder about x."""
    p = r.m.patch(patch)
    ids = np.unique(np.concatenate([r.m.face_points(f) for f in range(p['start'], p['start'] + p['n'])]))
    P = r.m.P[ids]
    rr = np.hypot(P[:, 1], P[:, 2]) if axis == 'x' else np.linalg.norm(P, axis=1)
    e = np.abs(rr - radius)
    return float(e.mean()), float(e.max())


def patch_area(r, patch):
    p = r.m.patch(patch)
    return float(r.m.fMag[p['start']:p['start'] + p['n']].sum())


def cut(**kw):
    v = {'enabled': True}
    v.update(kw)
    return v


def cut_summary(r, R, ref, patch, radius, axis=None):
    e, e0 = wall_error(r, patch, radius, axis), wall_error(R[ref], patch, radius, axis)
    return '%s; %d cells (snapped mesh: %d); wall points off the true surface: mean %.2g, worst %.2g (snapped: %.2g, %.2g)' % (
        r.status.split(' time=')[0][:70], r.m.nCells, R[ref].m.nCells, e[0], e[1], e0[0], e0[1])


@test('C_sphere', 'Cut cells', 'cutCell/enabled (sphere in a box, no layers)', change=lambda md, d: md.update(cutCell=cut()))
def _(r, R):
    return ('works' if r.passed else 'BROKEN'), cut_summary(r, R, 'S_base', 'sphere', 0.5)


@test('C_sphere_layers', 'Cut cells', 'cutCell/enabled + Legacy enhanced layers on the sphere',
      change=lambda md, d: (md.update(cutCell=cut()), bl(md, **sphere_layers(5, 1.2))))
def _(r, R):
    return ('works' if r.passed else 'BROKEN'), cut_summary(r, R, 'B_ratio12', 'sphere', 0.5) + ' | layers: ' + rep(r.layers('sphere', 5))


@test('C_pipe', 'Cut cells', 'cutCell/enabled (pipe: a wall meeting an inlet and an outlet in a sharp circular edge)', base='P',
      change=lambda md, d: md.update(cutCell=cut()))
def _(r, R):
    a, a0 = patch_area(r, 'inlet'), patch_area(R['P_base'], 'inlet')
    exact = np.pi * 0.25
    return ('works' if r.passed else 'BROKEN'), cut_summary(r, R, 'P_base', 'wall', 0.5, 'x') + '; inlet area %+.2f %% off the true disc (snapped: %+.2f %%)' % (
        100 * (a / exact - 1), 100 * (a0 / exact - 1))


@test('C_pipe_layers', 'Cut cells', 'cutCell/enabled + Legacy enhanced layers on the pipe wall', base='P',
      change=lambda md, d: (md.update(cutCell=cut()), bl(md, **wall_layers())))
def _(r, R):
    return ('works' if r.passed else 'BROKEN'), cut_summary(r, R, 'B_pipe_ref', 'wall', 0.5, 'x') + ' | layers: ' + rep(r.layers('wall', 4))


@test('C_pipe_offset', 'Cut cells', 'offsetLayers (built on cut cells) on the pipe wall, which ends at an inlet and an outlet', base='P',
      change=lambda md, d: bl(md, boundaryLayerArchitecture='offsetLayers', **wall_layers(4, 1.3, maxFirstLayerThickness=0.01)))
def _(r, R):
    if not r.ok:
        return 'BROKEN', r.status[:100]
    return ('works' if r.passed else 'has effect'), r.status.split(' time=')[0][:90] + ' | layers: ' + rep(r.layers('wall', 4))


# (edge recovery is the default since 2026-11-21: the references for it are the runs with it switched off)
@test('C_pipe_noedges', 'Cut cells', 'cutCell/splitAtPatchJunctions false (edges between patches chamfered), pipe', base='P',
      change=lambda md, d: md.update(cutCell=cut(splitAtPatchJunctions=False)))
def _(r, R):
    return generic(r, R['C_pipe'], 'against cut cells with defaults')


@test('C_sphere_noedges', 'Cut cells', 'cutCell/splitAtPatchJunctions false on the sphere in a box',
      change=lambda md, d: md.update(cutCell=cut(splitAtPatchJunctions=False)))
def _(r, R):
    return generic(r, R['C_sphere'], 'against cut cells with defaults')


@test('C_pipe_edges', 'Cut cells', 'cutCell/splitAtPatchJunctions (sharp edges between patches recovered), pipe', base='P',
      change=lambda md, d: md.update(cutCell=cut(splitAtPatchJunctions=True)))
def _(r, R):
    e, e0 = wall_error(r, 'wall', 0.5, 'x'), wall_error(R['C_pipe_noedges'], 'wall', 0.5, 'x')
    a, a0 = patch_area(r, 'inlet'), patch_area(R['C_pipe_noedges'], 'inlet')
    exact = np.pi * 0.25
    ok = r.passed and e[1] < 0.3 * e0[1] and abs(a / exact - 1) < abs(a0 / exact - 1)
    return ('works' if ok else ('has effect' if r.ok else 'BROKEN')), '%s; worst wall point %.2g off the cylinder (without: %.2g); inlet area %+.2f %% off the disc (without: %+.2f %%)' % (
        r.status.split(' time=')[0][:60], e[1], e0[1], 100 * (a / exact - 1), 100 * (a0 / exact - 1))


@test('C_pipe_edges_layers', 'Cut cells', 'cutCell/splitAtPatchJunctions + Legacy enhanced layers, pipe', base='P',
      change=lambda md, d: (md.update(cutCell=cut(splitAtPatchJunctions=True)), bl(md, **wall_layers())))
def _(r, R):
    if not r.ok:
        return 'BROKEN', r.status[:100]
    e = wall_error(r, 'wall', 0.5, 'x')
    return ('works' if r.passed else 'has effect'), '%s; worst wall point %.2g off | layers: %s' % (r.status.split(' time=')[0][:60], e[1], rep(r.layers('wall', 4)))


@test('C_pipe_edges_offset', 'Cut cells', 'cutCell/splitAtPatchJunctions + offsetLayers, pipe', base='P',
      change=lambda md, d: (md.update(cutCell={'splitAtPatchJunctions': True}), bl(md, boundaryLayerArchitecture='offsetLayers', **wall_layers(4, 1.3, maxFirstLayerThickness=0.01))))
def _(r, R):
    if not r.ok:
        return 'BROKEN', r.status[:100]
    a = patch_area(r, 'inlet'); exact = np.pi * 0.25
    return ('works' if r.passed else 'has effect'), '%s; inlet area %+.2f %% off the disc | layers: %s' % (r.status.split(' time=')[0][:60], 100 * (a / exact - 1), rep(r.layers('wall', 4)))


@test('C_sphere_edges', 'Cut cells', 'cutCell/splitAtPatchJunctions on the sphere in a box (box edges recovered)',
      change=lambda md, d: md.update(cutCell=cut(splitAtPatchJunctions=True)))
def _(r, R):
    a, a0 = patch_area(r, 'inlet'), patch_area(R['C_sphere_noedges'], 'inlet')
    return ('works' if r.passed and abs(a / 36.0 - 1) < 1e-3 else ('has effect' if r.ok else 'BROKEN')), '%s; inlet area %.4f (exact 36; without: %.4f)' % (
        r.status.split(' time=')[0][:60], a, a0)


def cut_generic(tid, option, ref='C_pipe_layers', **kw):
    @test(tid, 'Cut cells', option, base='P', change=lambda md, d: (md.update(cutCell=cut(**kw)), bl(md, **wall_layers())))
    def _(r, R):
        return generic(r, R[ref], ' against cut cells with defaults')


cut_generic('C_snap', 'cutCell/snapFraction 0.35', snapFraction=0.35)
cut_generic('C_noFinal', 'cutCell/finalRepair false', finalRepair=False)
cut_generic('C_noMoves', 'cutCell/repairMoves false', repairMoves=False)
cut_generic('C_noGroups', 'cutCell/repairGroupMerges false', repairGroupMerges=False)
cut_generic('C_rounds', 'cutCell/repairRounds 1', repairRounds=1)
cut_generic('C_skew', 'cutCell/repairMaxSkewness 2', repairMaxSkewness=2)
cut_generic('C_nonOrtho', 'cutCell/repairMaxNonOrtho 60', repairMaxNonOrtho=60)
cut_generic('C_absorb', 'cutCell/absorbFraction 0.01', absorbFraction=0.01)
cut_generic('C_drop', 'cutCell/dropFraction 0.5', dropFraction=0.5)


@test('C_noSlide', 'Cut cells', 'cutCell/slideLayersAtEndPlanes false', base='P',
      change=lambda md, d: (md.update(cutCell=cut(slideLayersAtEndPlanes=False)), bl(md, **wall_layers())))
def _(r, R):
    # (the layers that cross the end planes are left out, and the runner says so: that is what the setting does)
    ref = R['C_pipe_layers']
    good = r.status.startswith(('PASS', 'REVIEW(layers)')) and differs(r, ref)
    return 'works' if good else 'BROKEN', 'without the slide layers are missing at the inlet and the outlet: %s' % r.status.split(' ')[0]


cut_generic('C_noVolume', 'cutCell/optimiseVolume false', optimiseVolume=False)
cut_generic('C_closed', 'cutCell/finalRepairKeepWallClosed true', finalRepairKeepWallClosed=True)

NOT_COVERED = [
    ('Refinement', 'gapFill/<name>: patches, cellsAcrossGap, layersInGap, maxGap', 'needs two walls facing each other across a narrow gap (a blade tip); covered by the Rotor37 regression case, not by these two geometries'),
    ('Refinement', 'subsetCellSize/<name>/cellSize', 'needs a surface file with named facet subsets'),
]


# ------------------------------------------------------------------ main ----

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--only', default='')
    ap.add_argument('--jobs', type=int, default=6)
    ap.add_argument('--threads', type=int, default=4)
    ap.add_argument('--redo', action='store_true')
    ap.add_argument('--report')
    a = ap.parse_args()
    WORK.mkdir(parents=True, exist_ok=True)
    tests = [t for t in TESTS if a.only in t['id'] or t['tab'] == 'reference' or '_ref' in t['id'] or t['id'] in ('R_patch_cellSize', 'R_box_cellSize', 'R_surface_cellSize', 'R_edge_cellSize', 'B_ratio12', 'B_patch_h1', 'G_active', 'B_global_pipe', 'C_pipe_layers')] if a.only else TESTS
    t0 = time.time()
    with ThreadPoolExecutor(a.jobs) as ex:
        list(ex.map(lambda t: run_case(t, a.redo, a.threads), tests))
    R = {t['id']: Run(t['id'], WORK / t['id']) for t in tests}
    rows = []
    for t in tests:
        r = R[t['id']]
        try:
            if not r.ok and t['id'] not in ('B_offset_noH1',) and not t['id'].startswith('G_'):
                verdict, text = 'BROKEN', 'mesher failed: ' + r.status[:100]
            else:
                verdict, text = t['check'](r, R)
        except Exception as e:                                  # a check that cannot measure is a finding too
            verdict, text = 'BROKEN', 'check failed: %s: %s | %s' % (type(e).__name__, e, r.status[:60])
        rows.append({'id': t['id'], 'tab': t['tab'], 'option': t['option'], 'verdict': verdict, 'text': text, 'status': r.status})
        print('%-15s %-24s %s\n%17s%s' % (verdict, t['id'], t['option'], '', text))
    for tab, option, why in NOT_COVERED:
        rows.append({'id': '-', 'tab': tab, 'option': option, 'verdict': 'not covered', 'text': why, 'status': ''})
    count = {}
    for r in rows:
        if r['tab'] != 'reference' and not r['option'].startswith('(reference'):
            count[r['verdict']] = count.get(r['verdict'], 0) + 1
    print('\n' + ', '.join('%d %s' % (v, k) for k, v in count.items()) + '   (%.0f s)' % (time.time() - t0))
    (WORK / 'results.json').write_text(json.dumps(rows, indent=1))
    if a.report:
        lines = ['# Settings check', '', 'One small mesh per setting, measured (tests/settings/check_settings.py). '
                 'Geometry S: a sphere (D = 1) in a box, base cell 0.5, sphere cells 0.125. Geometry P: a pipe (D = 1, L = 3), cells 0.125.', '',
                 '**' + ', '.join('%d %s' % (v, k) for k, v in count.items()) + '**', '']
        for tab in ('Geometry', 'Refinement', 'Boundary layers', 'Cut cells'):
            lines += ['## ' + tab, '', '| Setting | Verdict | Measured |', '|---|---|---|']
            for r in rows:
                if r['tab'] == tab:
                    lines.append('| %s | %s | %s |' % (r['option'].replace('|', '/'), '**BROKEN**' if r['verdict'] == 'BROKEN' else r['verdict'], r['text'].replace('|', '/')))
            lines.append('')
        Path(a.report).write_text('\n'.join(lines))
    return 1 if count.get('BROKEN') else 0


if __name__ == '__main__':
    sys.exit(main())
