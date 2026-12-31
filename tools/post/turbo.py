#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Turbomachinery views of a solved case: blade to blade, meridional, radial profiles, performance, speed line.

For an axial machine that turns about an axis (a rotating frame or turning walls) between a hub and a casing:

    setup(case)                          what the case knows: axis, origin, speed, sector angle, blade count, which
                                         patches are hub, casing, blades, inflow and outflow (guessed from the solver
                                         setup, the names and the geometry; confirmed choices kept in
                                         system/turboPost.json)
    blade_to_blade(case, opts)           a surface of constant span unrolled to (axial or meridional distance, r*theta),
                                         the sector repeated over N blade passages, coloured by a quantity -> PNG, CSV
    meridional(case, opts)               circumferential (pitch) averages in the (axial, radial) plane -> PNG, CSV
    profiles(case, opts)                 mass-averaged total-pressure ratio, total-temperature ratio, efficiency and
                                         flow angle against span at an axial station -> PNG, CSV
    performance(case, opts)              mass flow (the whole wheel), total-pressure and total-temperature ratio and
                                         adiabatic efficiency between an inflow and an outflow station -> dict
    speedline(case, opts)                total-pressure ratio and efficiency against mass flow of the finished
                                         operating points of a run -> PNG, CSV

Velocity in the result files is the absolute velocity (OpenFOAM's MRF and moving meshes); the relative velocity is
W = U - Omega x (x - origin). Totals: p0 = p (1 + (g-1)/2 M^2)^(g/(g-1)), T0 = T + |U|^2 / (2 cp) (perfect gas);
relative totals use W. Stations are slabs of cells across the annulus (mass flow = sum(rho u_a V) / slab thickness,
averages weighted by rho u_a V). The mesh and the fields are read from the case files directly (no OpenFOAM needed;
a time still split over processor folders is joined first by the caller, as the Results tab does).

Command line (each prints JSON with --json; pictures with --out):

    turbo.py setup CASE [--json]
    turbo.py quantities CASE [--time T]
    turbo.py b2b CASE [--time T] [--span 0.1 0.5 0.9] [--quantity MaRel] [--passages 3] [--levels 15] [--edges] --out F.png
    turbo.py meridional CASE [--time T] [--quantity MaRel p] [--weight mass|area] --out F.png
    turbo.py profiles CASE [--time T] [--station Z] [--reference R.csv] --out F.png [--csv F.csv]
    turbo.py performance CASE [--time T] [--inflow Z] [--outflow Z] [--slab D] --json
    turbo.py speedline CASE [--rows FILE] [--reference R.csv] --out F.png
"""
import argparse
import base64
import csv
import gzip
import io
import json
import math
import re
import sys
import threading
from collections import OrderedDict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO / 'tools' / 'summary'))

SETUP_FILE = Path('system') / 'turboPost.json'
STAGE_FILES = ('.solver/stages.json', 'tessera_run/stages.json','tessera_run/speedline.json', 'stages.json', 'speedline.json')


class TurboError(Exception):
    pass


# --------------------------------------------------------------- reading --
def _bytes(path):
    path = Path(path)
    if path.exists():
        return path.read_bytes()
    gz = path.with_name(path.name + '.gz')
    if gz.exists():
        return gzip.decompress(gz.read_bytes())
    raise TurboError('no file %s' % path)


def internal_field(path, n):
    """The internal field of an OpenFOAM field file as n values (scalar) or n x k (vector, tensor). Uniform or not,
    ASCII or binary."""
    raw = _bytes(path)
    m = re.search(rb'internalField\s+uniform\s+(\([^)]*\)|[-+0-9.eE]+)\s*;', raw)
    if m:
        v = np.array(m.group(1).strip(b'()').split(), float)
        return np.tile(v, (n, 1)) if len(v) > 1 else np.full(n, float(v[0]))
    m = re.search(rb'internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\(', raw)
    if not m:
        m = re.search(rb'internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\{\s*([^}]*)\}', raw)
        if m:                                          # n{value}: every cell the same
            v = np.array(m.group(3).strip(b'() \n').split(), float)
            return np.tile(v, (n, 1)) if len(v) > 1 else np.full(n, float(v[0]))
        raise TurboError('%s: no internal field' % path)
    k = int(m.group(2))
    width = {b'scalar': 1, b'vector': 3, b'symmTensor': 6, b'tensor': 9, b'sphericalTensor': 1}.get(m.group(1), 1)
    if k != n:
        raise TurboError('%s: %d values for %d cells (another mesh?)' % (path, k, n))
    head = raw[:1500]
    if re.search(rb'format\s+binary', head):
        size = 4 if b'scalar=32' in head else 8
        a = np.frombuffer(raw[m.end():m.end() + k * width * size], dtype='<f%d' % size).astype(float)
    else:
        end = raw.index(b';', m.end())
        a = np.array(raw[m.end():end].replace(b'(', b' ').replace(b')', b' ').split(), float)[:k * width]
    return a.reshape(k, width) if width > 1 else a


def field_kind(path):
    """'scalar', 'vector', ... of a field file (from its class), or None for a file that is not a volume field."""
    try:
        head = _bytes(path)[:1500]
    except TurboError:
        return None
    m = re.search(rb'class\s+vol(\w+)Field\s*;', head)
    return m.group(1).decode().lower() if m else None


def time_dirs(case):
    import fields
    return fields.time_dirs(case)


def latest_time(case):
    times = time_dirs(case)
    if not times:
        raise TurboError('no saved times in %s' % case)
    non_zero = [t for t in times if float(t) != 0]
    return (non_zero or times)[-1]


def field_dir(case, time):
    """Where the fields of a time are: <case>/<time>, or <case>/<time>/<region> for a fluid run as a named region."""
    import fields
    d = Path(case) / time
    if not d.is_dir():
        raise TurboError('time %s is not saved (joined) in %s' % (time, case))
    fr = fields.fluid_region_of(case)
    return d / fr if fr and (d / fr).is_dir() else d


def load_model(case):
    f = Path(case) / 'system' / 'solverSetup.json'
    if f.exists():
        try:
            return json.loads(f.read_text())
        except ValueError:
            return None
    return None


# ------------------------------------------------------------------ mesh --
class MeshData:
    """A polyMesh with what the views need: points, faces, cells, patches; the point-cell incidence for smooth
    point values."""

    def __init__(self, case):
        from layer_report import Mesh
        self.m = Mesh(case)
        self._pc = None

    def point_cells(self):
        if self._pc is None:
            m = self.m
            sizes = np.diff(m.fOff)
            fid = np.repeat(np.arange(m.nFaces), sizes)
            pts = m.fIdx.astype(np.int64)
            base = m.nCells + 1
            keys = [pts * base + m.own[fid]]
            inner = fid < m.nInt
            keys.append(pts[inner] * base + m.nei[fid[inner]])
            k = np.unique(np.concatenate(keys))
            self._pc = (k // base, k % base)
        return self._pc

    def to_points(self, cellvals):
        """Cell values -> point values: the plain mean over the cells that share each point."""
        pts, cells = self.point_cells()
        n = len(self.m.P)
        cnt = np.maximum(np.bincount(pts, minlength=n), 1)
        return np.bincount(pts, cellvals[cells], n) / cnt

    def axial_extent(self, frame):
        """Each cell's smallest and largest axial position (over its points), for the share of a cell in a slab."""
        return self._extent(frame, 'a')

    def radial_extent(self, frame):
        """Each cell's smallest and largest distance from the axis (over its points)."""
        return self._extent(frame, 'r')

    def _extent(self, frame, which):
        key = (which,) + tuple(np.round(np.concatenate([frame.origin, frame.e_a]), 12))
        ext = getattr(self, '_exts', None)
        if ext is None:
            ext = self._exts = {}
        if key not in ext:
            m = self.m
            d = m.P - frame.origin
            a = d @ frame.e_a
            v = a if which == 'a' else np.linalg.norm(d - a[:, None] * frame.e_a[None, :], axis=1)
            fa = v[m.fIdx]
            flo = np.minimum.reduceat(fa, m.fOff[:-1])
            fhi = np.maximum.reduceat(fa, m.fOff[:-1])
            cell = np.concatenate([m.own, m.nei])
            order = np.argsort(cell, kind='stable')
            fidx = np.concatenate([np.arange(m.nFaces), np.arange(m.nInt)])[order]
            starts = np.searchsorted(cell[order], np.arange(m.nCells))
            ext[key] = (np.minimum.reduceat(flo[fidx], starts), np.maximum.reduceat(fhi[fidx], starts))
        return ext[key]

    def patch_faces(self, names):
        out = []
        for q in self.m.patches:
            if q['name'] in names and q['n'] > 0:
                out.append(np.arange(q['start'], q['start'] + q['n']))
        return np.concatenate(out) if out else np.zeros(0, int)


class _Cache:
    def __init__(self, keep):
        self.keep, self.items, self.lock = keep, OrderedDict(), threading.Lock()

    def get(self, key, make):
        with self.lock:
            if key in self.items:
                self.items.move_to_end(key)
                return self.items[key]
        v = make()
        with self.lock:
            self.items[key] = v
            while len(self.items) > self.keep:
                self.items.popitem(last=False)
        return v

    def drop(self, prefix):
        with self.lock:
            for k in [k for k in self.items if k[0] == prefix]:
                del self.items[k]

    def clear(self):
        with self.lock:
            self.items.clear()


_MESHES = _Cache(2)
_FLOWS = _Cache(3)
_CUTS = _Cache(12)


def clear():
    """Lets go of the meshes, flows and cuts held."""
    for c in (_MESHES, _FLOWS, _CUTS):
        c.clear()


def _stamp(path):
    try:
        st = Path(path).stat()
        return (st.st_mtime_ns, st.st_size)
    except OSError:
        return None


def mesh_of(case):
    case = Path(case).resolve()
    f = case / 'constant' / 'polyMesh' / 'faces'
    if not f.exists() and not f.with_name('faces.gz').exists():
        raise TurboError('%s has no mesh' % case)
    key = (str(case), _stamp(f) or _stamp(f.with_name('faces.gz')), _stamp(case / 'constant' / 'polyMesh' / 'points'))
    return _MESHES.get(key, lambda: MeshData(case))


# ----------------------------------------------------------------- setup --
INFLOW_ROLES = ('velocityInlet', 'massFlowInlet', 'totalPressureInlet', 'supersonicInlet')
OUTFLOW_ROLES = ('pressureOutlet', 'supersonicOutlet')
HUB_NAMES = re.compile(r'hub|spinner|root|disc|disk|inner', re.I)
CASING_NAMES = re.compile(r'shroud|casing|case\b|housing|outer|endwall_out|ring', re.I)
BLADE_NAMES = re.compile(r'blade|vane|airfoil|aerofoil|foil|rotor|stator|tip|fillet|le\b|te\b', re.I)
PERIODIC_NAMES = re.compile(r'periodic|cyclic|perio|side', re.I)


def _unit(v, fallback=(0.0, 0.0, 1.0)):
    v = np.asarray(v if v is not None else fallback, float)
    n = np.linalg.norm(v)
    return v / n if n > 0 else np.asarray(fallback, float)


def _sector_from_files(case):
    """The sector angle (degrees) from the case's couple or cyclic definitions, or None."""
    case = Path(case)
    for f in (case / 'system' / 'createNonConformalCouplesDict', case / 'constant' / 'polyMesh' / 'boundary',
              case / 'system' / 'createPatchDict'):
        if f.exists():
            t = f.read_text(errors='replace')
            m = re.search(r'rotationAngle\s+([-+0-9.eE]+)\s*;', t)
            if m and abs(float(m.group(1))) > 1e-9:
                return abs(float(m.group(1))), str(f.relative_to(case))
    return None, None


class Frame:
    """The machine's coordinates: axial direction e_a (along the flow), radius, angle theta about e_a; the rotation
    Omega (rad/s, a vector) and the sector."""

    def __init__(self, s):
        self.origin = np.asarray(s['origin'], float)
        self.e_a = _unit(s['axialDirection'])
        ref = np.eye(3)[int(np.argmin(np.abs(self.e_a)))]
        if abs(self.e_a[2]) > 0.9:
            ref = np.array([1.0, 0, 0])
        self.e1 = _unit(ref - self.e_a * (ref @ self.e_a))
        self.e2 = np.cross(self.e_a, self.e1)
        self.omega = _unit(s['axis']) * float(s.get('rpm') or 0.0) * 2 * math.pi / 60.0
        self.rotating = bool(s.get('rotating')) and float(s.get('rpm') or 0) != 0
        self.sector = math.radians(float(s.get('sectorAngle') or 360.0))
        self.blades = max(1, int(s.get('blades') or 1))

    def coords(self, X):
        """axial position a, radius r, angle theta (rad, -pi..pi) of points X (n x 3)."""
        rel = np.asarray(X, float) - self.origin
        a = rel @ self.e_a
        x1, x2 = rel @ self.e1, rel @ self.e2
        return a, np.hypot(x1, x2), np.arctan2(x2, x1)

    def basis(self, X):
        """Unit radial and circumferential vectors at points X."""
        rel = np.asarray(X, float) - self.origin
        x1, x2 = rel @ self.e1, rel @ self.e2
        r = np.maximum(np.hypot(x1, x2), 1e-300)
        e_r = (x1 / r)[:, None] * self.e1 + (x2 / r)[:, None] * self.e2
        e_t = (-x2 / r)[:, None] * self.e1 + (x1 / r)[:, None] * self.e2
        return e_r, e_t

    def blade_speed(self, X):
        return np.cross(self.omega, np.asarray(X, float) - self.origin)


def _patch_geometry(md, frame, names):
    f = md.patch_faces(names)
    if not len(f):
        return None
    a, r, _ = frame.coords(md.m.fCentre[f])
    return a, r, md.m.fMag[f]


def wall_profile(md, frame, names, nbins=240):
    """r(a) of a set of wall patches (median radius in bins along the axis), as (a, r) arrays; None if empty."""
    g = _patch_geometry(md, frame, names)
    if g is None:
        return None
    a, r, w = g
    lo, hi = a.min(), a.max()
    if hi - lo <= 0:
        return np.array([lo - 1, lo + 1]), np.array([np.median(r)] * 2)
    edges = np.linspace(lo, hi, nbins + 1)
    idx = np.clip(np.digitize(a, edges) - 1, 0, nbins - 1)
    order = np.lexsort((r, idx))
    idx_s, r_s, w_s = idx[order], r[order], w[order]
    out_a, out_r = [], []
    starts = np.searchsorted(idx_s, np.arange(nbins))
    ends = np.searchsorted(idx_s, np.arange(nbins), side='right')
    for b in range(nbins):
        if ends[b] > starts[b]:
            cw = np.cumsum(w_s[starts[b]:ends[b]])
            k = int(np.searchsorted(cw, 0.5 * cw[-1]))
            out_a.append(0.5 * (edges[b] + edges[b + 1]))
            out_r.append(r_s[starts[b] + min(k, ends[b] - starts[b] - 1)])
    return np.array(out_a), np.array(out_r)


class Span:
    """Span fraction between a hub and a casing profile: 0 at the hub, 1 at the casing."""

    def __init__(self, hub, casing):
        self.ha, self.hr = hub
        self.ca, self.cr = casing

    def hub(self, a):
        return np.interp(a, self.ha, self.hr)

    def casing(self, a):
        return np.interp(a, self.ca, self.cr)

    def of(self, a, r):
        h, c = self.hub(a), self.casing(a)
        return (r - h) / np.maximum(c - h, 1e-300)

    def radius(self, a, s):
        return self.hub(a) + s * (self.casing(a) - self.hub(a))

    def meridional(self, s, a0=0.0):
        """Arc length along the line of constant span s as a function of a (m = 0 at a = a0): (a grid, m grid)."""
        a = np.linspace(min(self.ha.min(), self.ca.min()), max(self.ha.max(), self.ca.max()), 600)
        r = self.radius(a, s)
        dm = np.hypot(np.diff(a), np.diff(r))
        m = np.concatenate([[0.0], np.cumsum(dm)])
        return a, m - np.interp(a0, a, m)


def guess_setup(case, model=None, md=None):
    """What the case says about the machine, guessed where it does not say: see the module's text. -> dict"""
    case = Path(case)
    model = model if model is not None else load_model(case)
    md = md or mesh_of(case)
    notes = []
    ph = (model or {}).get('physics', {})
    bnd = (model or {}).get('boundaries', {})
    patches = [q for q in md.m.patches if q['n'] > 0]
    names = [q['name'] for q in patches]
    ptype = {q['name']: q['type'] for q in patches}
    rotating = bool(ph.get('rotation')) and float(ph.get('rotationRpm') or 0) != 0
    axis = list(_unit(ph.get('rotationAxis'))) if ph.get('rotationAxis') else [0.0, 0.0, 1.0]
    origin = list(map(float, ph.get('rotationOrigin') or [0.0, 0.0, 0.0]))
    rpm = float(ph.get('rotationRpm') or 0.0) if rotating else 0.0
    if not ph.get('rotationAxis'):
        notes.append('no rotation axis in the solver setup: the z axis is assumed')
    role = {n: (bnd.get(n) or {}).get('role') for n in names}
    inflow = [n for n in names if role[n] in INFLOW_ROLES]
    outflow = [n for n in names if role[n] in OUTFLOW_ROLES]
    if not inflow:
        inflow = [n for n in names if re.search(r'inlet|inflow', n, re.I)]
        if inflow:
            notes.append('inflow detected from patch names (no solver roles)')
    if not outflow:
        outflow = [n for n in names if re.search(r'outlet|outflow|exit', n, re.I) and n not in inflow]
    walls = [n for n in names if role[n] == 'wall' or (role[n] is None and ptype[n] == 'wall')]
    periodic = [n for n in names if role[n] in ('slidingInterface',) or ptype[n] in ('cyclic', 'cyclicAMI') or
                (PERIODIC_NAMES.search(n) and n not in walls and n not in inflow and n not in outflow)]
    # the axial direction: along the flow, from the inflow to the outflow
    e = _unit(axis)
    fr0 = Frame({'origin': origin, 'axialDirection': e, 'axis': axis, 'rpm': rpm, 'rotating': rotating})
    ai = _patch_geometry(md, fr0, inflow)
    ao = _patch_geometry(md, fr0, outflow)
    if ai is not None and ao is not None and np.average(ao[0], weights=ao[2]) < np.average(ai[0], weights=ai[2]):
        e = -e
    fr = Frame({'origin': origin, 'axialDirection': e, 'axis': axis, 'rpm': rpm, 'rotating': rotating})
    # walls: hub, casing, blades, by name, by motion, then by where they lie between the smallest and largest radius
    hub, casing, blades = [], [], []
    geo = {}
    allw = _patch_geometry(md, fr, walls)
    if allw is not None:
        aw, rw, _ = allw
        edges = np.linspace(aw.min(), aw.max() + 1e-12, 61)
        lo = np.full(60, np.nan)
        hi = np.full(60, np.nan)
        idx = np.clip(np.digitize(aw, edges) - 1, 0, 59)
        np.fmin.at(lo, idx, rw)
        np.fmax.at(hi, idx, rw)
        for n in walls:
            a, r, w = _patch_geometry(md, fr, [n])
            k = np.clip(np.digitize(a, edges) - 1, 0, 59)
            frac = (r - lo[k]) / np.maximum(hi[k] - lo[k], 1e-300)
            geo[n] = float(np.average(frac, weights=w))
    for n in walls:
        motion = (bnd.get(n) or {}).get('motion')
        if HUB_NAMES.search(n) and not BLADE_NAMES.search(n):
            hub.append(n)
        elif CASING_NAMES.search(n):
            casing.append(n)
        elif BLADE_NAMES.search(n):
            blades.append(n)
        elif rotating and motion == 'stationary' and geo.get(n, 0) > 0.9:
            casing.append(n)
        elif geo.get(n, 0.5) < 0.03:
            hub.append(n)
        elif geo.get(n, 0.5) > 0.97:
            casing.append(n)
        else:
            blades.append(n)
    sector, src = _sector_from_files(case)
    if sector:
        notes.append('sector angle %.6g degrees from %s' % (sector, src))
    elif len(periodic) >= 2:
        th = []
        for n in periodic[:2]:
            f = md.patch_faces([n])
            _, _, t = fr.coords(md.m.fCentre[f])
            th.append(math.atan2(np.average(np.sin(t), weights=md.m.fMag[f]), np.average(np.cos(t), weights=md.m.fMag[f])))
        d = abs(math.degrees(math.atan2(math.sin(th[1] - th[0]), math.cos(th[1] - th[0]))))
        sector = round(d, 3) if d > 0.1 else None
        if sector:
            notes.append('sector angle %.4g degrees measured between the periodic patches %s' % (sector, ', '.join(periodic[:2])))
    if not sector:
        _, _, t = fr.coords(md.m.P[::max(1, len(md.m.P) // 200000)])
        sector = 360.0
        if np.ptp(t) < 1.9 * math.pi:
            sector = round(math.degrees(np.ptp(t)), 3)
            notes.append('sector angle %.4g degrees from the angular extent of the mesh (no periodic couple found)' % sector)
        else:
            notes.append('the mesh covers the full annulus')
    out = {'axis': [float(x) for x in axis], 'origin': origin, 'rpm': rpm, 'rotating': rotating,
           'axialDirection': [float(x) for x in e], 'sectorAngle': float(sector),
           'sectors': int(round(360.0 / sector)) if sector else 1,
           'hub': hub, 'casing': casing, 'blades': blades, 'inflow': inflow, 'outflow': outflow, 'periodic': periodic,
           'walls': walls, 'patches': names, 'radialPosition': {k: round(v, 4) for k, v in geo.items()}, 'notes': notes}
    out['bladeCount'] = None
    if hub and casing and blades:
        try:
            out['bladeCount'] = int(blades_per_sector(case, md, out) * out['sectors'])
        except Exception as ex:                             # noqa: BLE001 (a guess only)
            notes.append('blade count not found (%s)' % ex)
    if not out['bladeCount']:
        out['bladeCount'] = out['sectors']
    else:
        notes.append('%d blades in the full annulus (%d per sector), counted on the mid-span surface' % (out['bladeCount'], out['bladeCount'] // out['sectors']))
    return out


def setup(case, model=None, overrides=None):
    """The guessed setup with the choices saved in the case (system/turboPost.json) and the given overrides on top."""
    case = Path(case)
    md = mesh_of(case)
    key = (str(case.resolve()), 'setup', _stamp(case / 'system' / 'solverSetup.json'), _stamp(case / 'constant' / 'polyMesh' / 'faces'))
    base = _CUTS.get(key, lambda: guess_setup(case, model, md))
    s = json.loads(json.dumps(base))
    s['guess'] = {k: base[k] for k in ('hub', 'casing', 'blades', 'inflow', 'outflow', 'sectorAngle', 'bladeCount', 'axialDirection')}
    saved = {}
    f = case / SETUP_FILE
    if f.exists():
        try:
            saved = json.loads(f.read_text())
        except ValueError:
            saved = {}
    for src in (saved, overrides or {}):
        for k, v in src.items():
            if k in EDITABLE and v is not None:
                s[k] = v
    s['saved'] = sorted(k for k in saved if k in EDITABLE)
    s['blades'] = s['blades'] if isinstance(s['blades'], list) else []
    s['sectors'] = int(round(360.0 / float(s['sectorAngle']))) if float(s['sectorAngle']) > 0 else 1
    return s


EDITABLE = ('hub', 'casing', 'blades', 'inflow', 'outflow', 'sectorAngle', 'bladeCount', 'axialDirection',
            'inflowStation', 'outflowStation', 'slab', 'reference')


def save_setup(case, values):
    """Keep the user's choices (only the editable keys; None removes one)."""
    f = Path(case) / SETUP_FILE
    old = {}
    if f.exists():
        try:
            old = json.loads(f.read_text())
        except ValueError:
            old = {}
    for k, v in (values or {}).items():
        if k not in EDITABLE:
            raise TurboError('not a turbomachinery setting: %s' % k)
        if v is None:
            old.pop(k, None)
        else:
            old[k] = v
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(json.dumps(old, indent=1) + '\n')
    _CUTS.drop(str(Path(case).resolve()))
    return setup(case)


def frame_of(s):
    fr = Frame({'origin': s['origin'], 'axialDirection': s['axialDirection'], 'axis': s['axis'], 'rpm': s['rpm'],
                'rotating': s['rotating'], 'sectorAngle': s['sectorAngle'], 'blades': s.get('bladeCount')})
    return fr


def span_of(md, s):
    fr = frame_of(s)
    if not s.get('hub') or not s.get('casing'):
        raise TurboError('choose the hub and the casing patches first (turbomachinery setup)')
    h = wall_profile(md, fr, s['hub'])
    c = wall_profile(md, fr, s['casing'])
    if h is None or c is None:
        raise TurboError('the hub or casing patches have no faces')
    return Span(h, c)


# ------------------------------------------------------------------- flow --
class Flow:
    """The fields of one time on the cells, and the quantities made from them (computed when first asked for)."""

    def __init__(self, case, time, s, model):
        import fields
        self.case, self.time, self.s = Path(case), time, s
        self.md = mesh_of(case)
        self.fr = frame_of(s)
        self.phys = fields.Physics(model)
        self.dir = field_dir(case, time)
        n = self.md.m.nCells
        self.n = n
        self.raw = {}
        for f in sorted(self.dir.iterdir()):
            if f.is_file() and not f.name.startswith('.'):
                name = f.name[:-3] if f.name.endswith('.gz') else f.name
                kind = field_kind(f)
                if kind in ('scalar', 'vector'):
                    self.raw[name] = kind
        self.arrays, self.files = {}, {}
        self.lock = threading.RLock()           # (a quantity asks for the ones it is made of)
        self.cp = self.phys.gamma * self.phys.R / (self.phys.gamma - 1.0)

    def field(self, name):
        with self.lock:
            if name not in self.files:
                if name not in self.raw:
                    raise TurboError('field %s is not in time %s' % (name, self.time))
                self.files[name] = internal_field(self.dir / name if (self.dir / name).exists() else self.dir / (name + '.gz'), self.n)
            return self.files[name]

    def has(self, *names):
        return all(n in self.raw for n in names)

    def catalog(self):
        """The quantities these results give: id, label, unit, group."""
        out = []
        comp = self.phys.compressible and not self.phys.liquid
        add = lambda i, l, u, g: out.append({'id': i, 'label': l, 'unit': u, 'group': g})
        if self.has('p'):
            add('p', 'Static pressure', 'Pa', 'flow')
        if self.has('T'):
            add('T', 'Static temperature', 'K', 'flow')
        if self.has('U'):
            add('U', 'Speed (absolute)', 'm/s', 'flow')
            add('Ua', 'Axial velocity', 'm/s', 'flow')
            add('Ur', 'Radial velocity', 'm/s', 'flow')
            add('Ut', 'Circumferential velocity (absolute)', 'm/s', 'flow')
            add('alpha', 'Absolute flow angle', 'deg', 'flow')
        if comp and self.has('T', 'U'):
            add('Ma', 'Mach number (absolute)', '-', 'flow')
        if self.has('p', 'U') and (comp and self.has('T') or not comp):
            add('pTotal', 'Total pressure (absolute)', 'Pa', 'flow')
        if comp and self.has('T', 'U'):
            add('TTotal', 'Total temperature (absolute)', 'K', 'flow')
        if comp and self.has('p', 'T'):
            add('rho', 'Density', 'kg/m3', 'flow')
            add('entropy', 'Entropy rise s - s(101325 Pa, 288.15 K)', 'J/(kg K)', 'flow')
            if self.has('U'):
                add('loss', 'Total-pressure loss', '-', 'flow')      # 1 - p0 / the loss-free p0 (see _make)
        if self.fr.rotating and self.has('U'):
            add('W', 'Speed relative to the blades', 'm/s', 'relative frame')
            add('Wt', 'Circumferential velocity relative to the blades', 'm/s', 'relative frame')
            add('beta', 'Relative flow angle', 'deg', 'relative frame')
            if comp and self.has('T'):
                add('MaRel', 'Mach number relative to the blades', '-', 'relative frame')
                add('TTotalRel', 'Relative total temperature', 'K', 'relative frame')
            if self.has('p') and (comp and self.has('T') or not comp):
                add('pTotalRel', 'Relative total pressure', 'Pa', 'relative frame')
        known = {'p', 'T', 'U', 'rho', 'phi', 'rDeltaT'}
        for name, kind in sorted(self.raw.items()):
            if name in known or kind != 'scalar' or name.startswith('alphaPhi'):
                continue
            add(name, name, '', 'solution')
        if 'rho' in self.raw and not any(o['id'] == 'rho' for o in out):
            add('rho', 'Density', 'kg/m3', 'flow')
        return out

    def get(self, q):
        with self.lock:
            if q not in self.arrays:
                self.arrays[q] = self._make(q)
            return self.arrays[q]

    def _make(self, q):
        ph, fr, m = self.phys, self.fr, self.md.m
        comp = ph.compressible and not ph.liquid
        X = m.cCentre
        if q == 'p':
            return self.field('p') * (1.0 if ph.compressible or ph.vof else ph.rho)
        if q == 'rho':
            if self.has('rho'):
                return self.field('rho')
            if comp:
                return self.get('p') / np.maximum(ph.R * self.field('T'), 1e-300)
            return np.full(self.n, ph.rho)
        if q in ('Uvec',):
            return self.field('U')
        if q == 'Wvec':
            return self.field('U') - fr.blade_speed(X)
        if q in ('e_r', 'e_t'):
            e_r, e_t = fr.basis(X)
            self.arrays['e_r'], self.arrays['e_t'] = e_r, e_t
            return e_r if q == 'e_r' else e_t
        if q == 'U':
            return np.linalg.norm(self.field('U'), axis=1)
        if q == 'W':
            return np.linalg.norm(self.get('Wvec'), axis=1)
        if q == 'Ua':
            return self.field('U') @ fr.e_a
        if q == 'Ur':
            return np.einsum('ij,ij->i', self.field('U'), self.get('e_r'))
        # circumferential components and flow angles: positive in the direction the blades move
        sgn = -1.0 if fr.rotating and float(fr.omega @ fr.e_a) < 0 else 1.0
        if q == 'Ut':
            return sgn * np.einsum('ij,ij->i', self.field('U'), self.get('e_t'))
        if q == 'Wt':
            return sgn * np.einsum('ij,ij->i', self.get('Wvec'), self.get('e_t'))
        if q == 'alpha':
            return np.degrees(np.arctan2(self.get('Ut'), self.get('Ua')))
        if q == 'beta':
            return np.degrees(np.arctan2(self.get('Wt'), self.get('Ua')))
        if q == 'a':
            return np.sqrt(np.maximum(ph.gamma * ph.R * self.field('T'), 1e-300))
        if q == 'Ma':
            return self.get('U') / self.get('a')
        if q == 'MaRel':
            return self.get('W') / self.get('a')
        if q in ('pTotal', 'pTotalRel'):
            speed = self.get('U' if q == 'pTotal' else 'W')
            if comp:
                g = ph.gamma
                m2 = speed ** 2 / self.get('a') ** 2
                return self.get('p') * (1 + 0.5 * (g - 1) * m2) ** (g / (g - 1))
            return self.get('p') + 0.5 * self.get('rho') * speed ** 2
        if q in ('TTotal', 'TTotalRel'):
            speed = self.get('U' if q == 'TTotal' else 'W')
            return self.field('T') + speed ** 2 / (2 * self.cp)
        if q == 'entropy':
            return self.cp * np.log(self.field('T') / 288.15) - ph.R * np.log(np.maximum(self.get('p'), 1e-300) / 101325.0)
        if q == 'loss':
            # the total pressure a loss-free (isentropic) flow from the inflow station's mass-averaged totals would have
            # at the local total temperature, p0_in (T0 / T0_in)^(g/(g-1)); loss = 1 - p0 / that = 1 - exp(-ds/R)
            st = performance_stations(self).get('inflow')
            if not st:
                raise TurboError('the loss needs an inflow station (choose the inflow patches or give its position)')
            ref = station_average(self, st['axial'], st['slab'])
            if not ref.get('pTotal') or not ref.get('TTotal'):
                raise TurboError('no flow through the inflow station: the loss coefficient has no reference')
            g = ph.gamma
            return 1.0 - self.get('pTotal') / ref['pTotal'] * (ref['TTotal'] / self.get('TTotal')) ** (g / (g - 1))
        if q == 'T':
            return self.field('T')
        if q in self.raw:
            v = self.field(q)
            return np.linalg.norm(v, axis=1) if v.ndim == 2 else v
        raise TurboError('unknown quantity %s' % q)

    def label(self, q):
        for c in self.catalog():
            if c['id'] == q:
                return c['label'], c['unit']
        return q, ''


def flow_of(case, time=None, overrides=None):
    case = Path(case).resolve()
    time = time or latest_time(case)
    model = load_model(case)
    s = setup(case, model, overrides)
    d = Path(case) / time
    key = (str(case), time, _stamp(d), json.dumps(s, sort_keys=True, default=str))
    return _FLOWS.get(key, lambda: Flow(case, time, s, model))


def drop(case):
    """Forget what is cached for a case (its results changed)."""
    c = str(Path(case).resolve())
    _FLOWS.drop(c)
    _CUTS.drop(c)


# ------------------------------------------------------------- span cuts --
class Cut:
    """The mesh cut by a surface given by values g at the mesh points (g = level): crossing points on the edges,
    segments (one per cut face), and cell fans (each segment with the centre of the cell on each side) as
    triangles. Values on it: interpolated point values on the edges, cell values at the centres."""

    def __init__(self, md, g, level, faces=None):
        m = md.m
        lo = np.minimum.reduceat(g[m.fIdx], m.fOff[:-1])
        hi = np.maximum.reduceat(g[m.fIdx], m.fOff[:-1])
        sel = (lo < level) & (hi > level)
        if faces is not None:
            sel &= faces
        faces = np.nonzero(sel)[0]
        if not len(faces):
            raise TurboError('the surface does not cut the mesh')
        sizes = np.diff(m.fOff)[faces]
        starts = m.fOff[faces]
        fid = np.repeat(faces, sizes)
        loc = np.arange(sizes.sum()) - np.repeat(np.cumsum(sizes) - sizes, sizes)
        a = m.fIdx[np.repeat(starts, sizes) + loc]
        nxt = np.where(loc + 1 < np.repeat(sizes, sizes), loc + 1, 0)
        b = m.fIdx[np.repeat(starts, sizes) + nxt]
        ga, gb = g[a] - level, g[b] - level
        cross = (ga < 0) != (gb < 0)
        fid, loc, a, b = fid[cross], loc[cross], a[cross], b[cross]
        lo_, hi_ = np.minimum(a, b).astype(np.int64), np.maximum(a, b).astype(np.int64)
        npts = len(m.P)
        ukey, inv = np.unique(lo_ * npts + hi_, return_inverse=True)
        self.ea, self.eb = ukey // npts, ukey % npts
        gea, geb = g[self.ea] - level, g[self.eb] - level
        self.w = gea / (gea - geb)
        self.X = (1 - self.w)[:, None] * m.P[self.ea] + self.w[:, None] * m.P[self.eb]
        order = np.lexsort((loc, fid))
        fid, inv = fid[order], inv[order]
        uf, start, cnt = np.unique(fid, return_index=True, return_counts=True)
        segs, sface = [], []
        for k in range(0, int(cnt.max()), 2):
            ok = cnt > k + 1
            segs.append(np.stack([inv[start[ok] + k], inv[start[ok] + k + 1]], 1))
            sface.append(uf[ok])
        self.segs, self.sface = np.concatenate(segs), np.concatenate(sface)
        self.patch_of = np.full(len(self.sface), -1)
        for i, q in enumerate(m.patches):
            k = (self.sface >= q['start']) & (self.sface < q['start'] + q['n'])
            self.patch_of[k] = i
        self.names = [q['name'] for q in m.patches]
        f = self.sface
        inner = f < m.nInt
        segc = np.concatenate([self.segs, self.segs[inner]])
        cell = np.concatenate([m.own[f], m.nei[f[inner]]])
        uc, ci = np.unique(cell, return_inverse=True)
        mid = 0.5 * (self.X[segc[:, 0]] + self.X[segc[:, 1]])
        cntc = np.bincount(ci, minlength=len(uc))
        self.C = np.stack([np.bincount(ci, mid[:, k], len(uc)) for k in range(3)], 1) / cntc[:, None]
        self.cells = uc
        self.tri = np.stack([len(self.X) + ci, segc[:, 0], segc[:, 1]], 1)

    def points(self):
        return np.concatenate([self.X, self.C])

    def values(self, pointvals, cellvals):
        e = (1 - self.w) * pointvals[self.ea] + self.w * pointvals[self.eb]
        return np.concatenate([e, cellvals[self.cells]])

    def on_patches(self, names):
        idx = [i for i, n in enumerate(self.names) if n in set(names)]
        return np.isin(self.patch_of, idx)


def span_cut(case, md, s, span):
    """The cut at a span fraction (cached)."""
    key = (str(Path(case).resolve()), 'cut', round(float(span), 6), tuple(s['hub']), tuple(s['casing']),
           tuple(s['origin']), tuple(s['axialDirection']), id(md))

    def make():
        sp = span_of(md, s)
        a, r, _ = frame_of(s).coords(md.m.P)
        return Cut(md, sp.of(a, r), float(span))
    return _CUTS.get(key, make)


def blades_per_sector(case, md, s):
    """Blades in the sector: crossings of the blade walls along a circle at mid span through the blade row, halved."""
    cut = span_cut(case, md, s, 0.5)
    fr = frame_of(s)
    wall = cut.on_patches(s['blades'])
    if not wall.any():
        raise TurboError('no blade on the mid-span surface')
    P = cut.X[cut.segs[wall]]                                   # (k, 2, 3)
    a0, _, _ = fr.coords(P[:, 0])
    a1, _, _ = fr.coords(P[:, 1])
    aw = np.concatenate([a0, a1])
    best = 0
    for q in (0.35, 0.5, 0.65):
        at = np.quantile(aw, q)
        crossing = (a0 - at) * (a1 - at) < 0
        best = max(best, int(crossing.sum()))
    return max(1, int(round(best / 2.0)))


def _theta_centre(theta):
    return math.atan2(np.mean(np.sin(theta)), np.mean(np.cos(theta)))


def _wrap(t, c):
    return c + np.arctan2(np.sin(t - c), np.cos(t - c))


# ----------------------------------------------------------- rendering --
STYLE = {'font.family': 'DejaVu Sans', 'font.size': 10, 'axes.titlesize': 11, 'axes.labelsize': 10,
         'xtick.labelsize': 9, 'ytick.labelsize': 9, 'axes.linewidth': 0.8}
CMAPS = {'MaRel': 'viridis', 'Ma': 'viridis', 'p': 'RdBu_r', 'pTotal': 'RdBu_r', 'pTotalRel': 'RdBu_r', 'entropy': 'magma'}
BLADE_FILL = '#9a9ca3'


def _plt():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update(STYLE)
    return plt


def _png(fig, dpi):
    buf = io.BytesIO()
    fig.savefig(buf, format='png', dpi=dpi, facecolor=fig.get_facecolor())
    import matplotlib.pyplot as plt
    plt.close(fig)
    return buf.getvalue()


def _note(ax, text):
    """A short note in a box in the lower left corner of a panel."""
    ax.text(0.012, 0.015, str(text).replace('\\n', '\n'), transform=ax.transAxes, fontsize=8.5, va='bottom', ha='left', zorder=10,
            bbox=dict(boxstyle='round,pad=0.35', fc='white', ec='0.6', lw=0.6, alpha=0.95))


def _scale_of(q, unit):
    """Quantities in kPa when given in Pa (the pictures read better)."""
    if unit == 'Pa':
        return 1e-3, 'kPa'
    return 1.0, unit


def _length_unit(r):
    return (1e3, 'mm') if r < 2.0 else (1.0, 'm')


def _nice_levels(lo, hi, levels):
    """Contour levels: a number of levels, or a step given as {'step': x}."""
    if isinstance(levels, dict) and levels.get('step'):
        st = float(levels['step'])
        return np.arange(math.ceil(lo / st) * st, hi + 0.5 * st, st)
    n = int(levels or 0)
    if n <= 1:
        return None
    return np.linspace(lo, hi, n + 2)[1:-1]


def blade_to_blade(case, opts=None):
    """Constant-span surfaces unrolled, repeated over N blade passages. opts: time, spans [..], quantity, passages,
    levels (count or {'step': x}), edges (bool), range [lo, hi], xaxis ('a' axial or 'm' meridional), xrange
    [lo, hi] (in the plot's length unit), cmap, dpi, title, setup (overrides). -> dict with png (bytes), csv,
    and what was drawn."""
    opts = dict(opts or {})
    F = flow_of(case, opts.get('time'), opts.get('setup'))
    s, fr, md = F.s, F.fr, F.md
    spans = [float(x) for x in (opts.get('spans') or [0.5])][:6]
    q = opts.get('quantity') or ('MaRel' if F.fr.rotating and any(c['id'] == 'MaRel' for c in F.catalog()) else 'p')
    mesh_only = q in ('mesh', 'none')
    if not mesh_only and q not in {c['id'] for c in F.catalog()}:
        raise TurboError('quantity %s is not available here (see the list of quantities)' % q)
    passages = max(1, min(int(opts.get('passages') or 3), 40))
    blades = int(s.get('bladeCount') or s.get('sectors') or 1)
    pitch = 2 * math.pi / blades
    sector = math.radians(float(s['sectorAngle']))
    xaxis = opts.get('xaxis') or 'a'
    sp = span_of(md, s)
    if not mesh_only:
        label, unit = F.label(q)
        k, unit_s = _scale_of(q, unit)
        cv = F.get(q) * k
        pv = md.to_points(cv)
    plt = _plt()
    cuts = [span_cut(case, md, s, x) for x in spans]
    rmax = float(np.max(sp.cr))
    L, lunit = _length_unit(rmax)
    panels = []
    allv = []
    for x, cut in zip(spans, cuts):
        P3 = cut.points()
        a, r, t = fr.coords(P3)
        tc = _theta_centre(t[:len(cut.X)])
        t = _wrap(t, tc)
        if xaxis == 'm':
            ga, gm = sp.meridional(x)
            xx = np.interp(a, ga, gm)
        else:
            xx = a
        blade = cut.on_patches(s['blades'])
        walls = cut.on_patches(s.get('walls') or s['blades'])
        wa = a[:len(cut.X)][cut.segs[blade].ravel()] if blade.any() else a[:len(cut.X)]
        if xaxis == 'm':
            wa = np.interp(wa, ga, gm)
        chord = float(wa.max() - wa.min()) if blade.any() else float(np.ptp(xx))
        rm = float(np.median(r[:len(cut.X)]))
        vals = cut.values(pv, cv) if not mesh_only else None
        if vals is not None:
            allv.append(vals)
        panels.append(dict(span=x, cut=cut, x=xx * L, r=r, t=t, tc=tc, rm=rm, blade=blade, walls=walls,
                           xb=(float(wa.min()) - 0.4 * chord, float(wa.max()) + 0.4 * chord) if blade.any() else (float(xx.min()), float(xx.max())),
                           vals=vals))
    if not mesh_only:
        allv = np.concatenate(allv)
        rng = opts.get('range')
        if rng and len(rng) == 2 and rng[0] is not None and rng[1] is not None and float(rng[1]) > float(rng[0]):
            lo, hi = float(rng[0]), float(rng[1])
        else:
            lo, hi = np.percentile(allv[np.isfinite(allv)], [0.5, 99.5])
        levels = _nice_levels(lo, hi, opts.get('levels'))
        cmap = opts.get('cmap') or CMAPS.get(q, 'viridis')
    from matplotlib.collections import LineCollection
    from matplotlib.tri import Triangulation
    from matplotlib.colors import Normalize
    npan = len(panels)
    # one box size for all panels: N passages high, the blade row and 40 % of its chord either side wide
    hy = passages * pitch * max(p['rm'] for p in panels) * L
    xr = opts.get('xrange')
    yr = opts.get('yrange')            # circumferential range (r*theta, in the plot's length unit): a close-up
    boxes = []
    for p in panels:
        x0, x1 = (float(xr[0]), float(xr[1])) if xr and len(xr) == 2 else \
            (min(q['xb'][0] for q in panels) * L, max(q['xb'][1] for q in panels) * L)
        yc = p['tc'] * p['rm'] * L
        if yr and len(yr) == 2 and float(yr[1]) > float(yr[0]):
            boxes.append([x0, x1, float(yr[0]), float(yr[1])])
        else:
            boxes.append([x0, x1, yc - hy / 2, yc + hy / 2])
    hy = max(b[3] - b[2] for b in boxes)
    w = max(b[1] - b[0] for b in boxes)
    width = float(opts.get('width') or (4.6 * npan + 1.4 if npan > 1 else 7.5))
    fig_h = min(14.0, max(3.5, (width - 1.4) / npan * hy / w + 1.4))
    fig, axs = plt.subplots(1, npan, figsize=(width, fig_h), constrained_layout=True, squeeze=False)
    axs = axs[0]
    pc = None
    edges = bool(opts.get('edges')) or mesh_only
    csv_rows = []
    for ax, p, box in zip(axs, panels, boxes):
        cut = p['cut']
        ax.set_facecolor(BLADE_FILL if not mesh_only else '#d9dadf')
        step = sector * p['rm'] * L
        y_lo, y_hi = float(np.min(p['r'] * p['t'])) * L, float(np.max(p['r'] * p['t'])) * L
        copies = range(int(math.floor((box[2] - y_hi) / step)) - 1, int(math.ceil((box[3] - y_lo) / step)) + 2)
        nX = len(cut.X)
        for kcopy in copies:
            tt = p['t'] + kcopy * sector
            Y = p['r'] * tt * L
            Q = np.stack([p['x'], Y], 1)
            c = Q[cut.tri].mean(1)
            keep = (c[:, 0] > box[0] - 0.05 * w) & (c[:, 0] < box[1] + 0.05 * w) & (c[:, 1] > box[2] - 0.05 * hy) & (c[:, 1] < box[3] + 0.05 * hy)
            if not keep.any():
                continue
            if mesh_only:
                from matplotlib.collections import PolyCollection
                ax.add_collection(PolyCollection(Q[cut.tri[keep]], facecolors='white', edgecolors='white', linewidths=0.3))
            else:
                tri = Triangulation(Q[:, 0], Q[:, 1], cut.tri[keep])
                pc = ax.tripcolor(tri, p['vals'], shading='gouraud', cmap=cmap, norm=Normalize(lo, hi), rasterized=True)
                if levels is not None and len(levels):
                    try:
                        ax.tricontour(tri, p['vals'], levels=levels, colors='k', linewidths=0.35, alpha=0.6)
                    except (ValueError, RuntimeError):
                        pass
            A, B = Q[:nX][cut.segs[:, 0]], Q[:nX][cut.segs[:, 1]]
            mid = 0.5 * (A + B)
            inb = (mid[:, 0] > box[0] - 0.05 * w) & (mid[:, 0] < box[1] + 0.05 * w) & (mid[:, 1] > box[2] - 0.05 * hy) & (mid[:, 1] < box[3] + 0.05 * hy)
            # thin lines on the whole row, thicker in a close-up (the lines of a few large cells read better)
            zoom = float(np.clip(60.0 * (L / 1e3) / max(w, 1e-12), 1.0, 3.0)) if lunit == 'mm' else 1.0
            if edges:
                k_in = inb & (cut.patch_of < 0)
                ax.add_collection(LineCollection(np.stack([A[k_in], B[k_in]], 1), colors='#33343a', linewidths=(0.25 if not mesh_only else 0.3) * zoom))
            kw = inb & p['walls']
            ax.add_collection(LineCollection(np.stack([A[kw], B[kw]], 1), colors='#c62828' if mesh_only else 'k', linewidths=1.0 * min(zoom, 2.0)))
            if opts.get('outline'):
                # the blade as it is at another span (e.g. just under the tip, for a surface in the gap): white
                if 'oc' not in p:
                    ocut = span_cut(case, md, s, float(opts['outline']))
                    ob = ocut.on_patches(s['blades'])
                    oa, orr, ot = fr.coords(ocut.X)
                    p['oc'] = (ocut.segs[ob], oa * L, orr, _wrap(ot, p['tc']))
                segs_o, oa_, or_, ot_ = p['oc']
                Yo = or_ * (ot_ + kcopy * sector) * L
                Qo = np.stack([oa_, Yo], 1)
                ax.add_collection(LineCollection(Qo[segs_o], colors='white', linewidths=1.6, zorder=4))
            if opts.get('arrows') and F.has('U') and len(cut.cells):
                # the relative velocity in the surface (axial and circumferential parts), thinned to a grid
                cc = Q[nX:]
                ok = np.nonzero((cc[:, 0] > box[0]) & (cc[:, 0] < box[1]) & (cc[:, 1] > box[2]) & (cc[:, 1] < box[3]))[0]
                if len(ok):
                    nxa = int(opts.get('arrowsAcross') or 28)
                    nya = max(4, int(round(nxa * (box[3] - box[2]) / max(box[1] - box[0], 1e-12))))
                    gi = np.floor((cc[ok, 0] - box[0]) / (box[1] - box[0]) * nxa).astype(int) * (nya + 1) + \
                        np.floor((cc[ok, 1] - box[2]) / (box[3] - box[2]) * nya).astype(int)
                    _, first = np.unique(gi, return_index=True)
                    pick = ok[first]
                    Wc = F.get('Wvec')[cut.cells[pick]]
                    _, e_t = fr.basis(cut.C[pick])
                    ax.quiver(cc[pick, 0], cc[pick, 1], Wc @ fr.e_a, np.einsum('ij,ij->i', Wc, e_t), color='#111111',
                              angles='xy', scale_units='xy', width=0.0022, headwidth=3.5, zorder=5,
                              scale=float(opts.get('arrowScale') or 450.0 / (0.05 * w)))
            if kcopy == 0 and not mesh_only:
                csv_rows.append((p['span'], Q[:, 0], Y, p['vals']))
        ax.set_xlim(box[0], box[1])
        ax.set_ylim(box[2], box[3])
        ax.set_aspect('equal')
        rr = sp.radius(np.array([0.5 * (box[0] + box[1]) / L]), p['span'])[0] if xaxis == 'a' else p['rm']
        ax.set_title('%g %% span (r ≈ %.4g %s)' % (round(100 * p['span'], 1), rr * L, lunit))
        ax.set_xlabel(('axial position (%s)' if xaxis == 'a' else 'meridional distance (%s)') % lunit)
    axs[0].set_ylabel('circumferential position r·θ (%s)' % lunit)
    if opts.get('note'):
        _note(axs[0], opts['note'])
    if pc is not None:
        fig.colorbar(pc, ax=list(axs), shrink=0.8, pad=0.01, label='%s (%s)' % (label, unit_s) if unit_s and unit_s != '-' else label)
    title = opts.get('title')
    if title is None:
        what = 'Mesh' if mesh_only else label
        title = 'Blade-to-blade: %s; %s' % (what, _time_text(F))
    if title:
        fig.suptitle(title, fontsize=11)
    png = _png(fig, int(opts.get('dpi') or 150))
    out = {'png': png, 'quantity': q, 'spans': spans, 'passages': passages, 'blades': blades, 'time': F.time,
           'box': boxes, 'lengthUnit': lunit}
    if not mesh_only:
        out.update(range=[float(lo), float(hi)], label=label, unit=unit_s)
        buf = io.StringIO()
        wr = csv.writer(buf)
        wr.writerow(['span', 'x_' + lunit, 'rtheta_' + lunit, '%s_%s' % (q, unit_s or '-')])
        for spn, xs, ys, vs in csv_rows:
            for a_, b_, c_ in zip(xs, ys, vs):
                wr.writerow([spn, '%.6g' % a_, '%.6g' % b_, '%.6g' % c_])
        out['csv'] = buf.getvalue()
    return out


def _time_text(F):
    model = load_model(F.case) or {}
    it = (model.get('physics') or {}).get('time') in ('steady', 'pseudo')
    return ('iteration %s' % F.time) if it else ('time %s s' % F.time)


# ------------------------------------------------------- meridional view --
def pitch_average(F, qs, weight='area', na=None, nr=None):
    """Circumferential averages of quantities in bins of (a, r): volume weighted ('area') or mass weighted (rho u_a
    V; bins where that is not positive fall back to the volume). -> (a edges, r edges, {q: 2D array (nan: empty)})"""
    m = F.md.m
    a, r, _ = F.fr.coords(m.cCentre)
    V = np.abs(m.cVol)
    # Bins of half the larger cells. Each cell is spread over its own axial and radial extent (4 x 4 points, each
    # with a sixteenth of its weight), then the sums are smoothed over about a bin: a cell counted at its centre
    # only aliases with bins smaller than the cells (stripes and dots where a bin catches one centre more or less).
    hc = float(np.percentile(np.cbrt(V), 90))
    h = 0.5 * hc
    na = na or int(np.clip(np.ptp(a) / h, 60, 400))
    nr = nr or int(np.clip(np.ptp(r) / h, 24, 240))
    ae = np.linspace(a.min(), a.max(), na + 1)
    re_ = np.linspace(r.min(), r.max(), nr + 1)
    lo, hi = F.md.axial_extent(F.fr)
    rlo, rhi = F.md.radial_extent(F.fr)
    n_a, n_r = 4, 4
    sa = lo[:, None] + (hi - lo)[:, None] * ((np.arange(n_a) + 0.5) / n_a)[None, :]
    sr = rlo[:, None] + (rhi - rlo)[:, None] * ((np.arange(n_r) + 0.5) / n_r)[None, :]
    pa = np.repeat(sa, n_r, axis=1).ravel()
    pr = np.tile(sr, (1, n_a)).ravel()
    from scipy.ndimage import gaussian_filter

    def hist(w_):
        return gaussian_filter(np.histogram2d(pa, pr, [ae, re_], weights=np.repeat(w_ / (n_a * n_r), n_a * n_r))[0], 0.6, mode='nearest')
    Wv = hist(V)
    some = Wv > 1e-6 * Wv.max()
    if weight == 'mass' and F.has('U'):
        wm = F.get('rho') * F.get('Ua') * V
        Wm = hist(wm)
        ok = Wm > 0.05 * Wv * np.nanmax(np.abs(wm / V))
    out = {}
    for q in qs:
        v = F.get(q)
        A = np.where(some, hist(V * v) / np.where(some, Wv, 1.0), np.nan)
        if weight == 'mass' and F.has('U'):
            A = np.where(ok, hist(wm * v) / np.where(ok, Wm, 1.0), A)
        out[q] = A
    return ae, re_, out


def meridional(case, opts=None):
    """Pitch-averaged quantities in the (axial, radial) plane, one panel per quantity, with the hub and casing lines
    and the inflow and outflow stations. opts: time, quantities [..], weight ('area' or 'mass'), ranges {q: [lo, hi]},
    levels, cmap, dpi, title, setup."""
    opts = dict(opts or {})
    F = flow_of(case, opts.get('time'), opts.get('setup'))
    s, md = F.s, F.md
    cat = {c['id']: c for c in F.catalog()}
    qs = [x for x in (opts.get('quantities') or ['MaRel' if 'MaRel' in cat else 'U', 'p']) if x][:4]
    for q in qs:
        if q not in cat:
            raise TurboError('quantity %s is not available here' % q)
    weight = opts.get('weight') or 'area'
    sp = span_of(md, s)
    ae, re_, avg = pitch_average(F, qs, weight)
    from scipy.interpolate import griddata, RegularGridInterpolator
    ac, rc = 0.5 * (ae[1:] + ae[:-1]), 0.5 * (re_[1:] + re_[:-1])
    AC, RC = np.meshgrid(ac, rc, indexing='ij')
    inside = (RC >= sp.hub(AC) - 1e-9) & (RC <= sp.casing(AC) + 1e-9)
    L, lunit = _length_unit(float(np.max(sp.cr)))
    plt = _plt()
    npan = len(qs)
    asp = np.ptp(ae) / max(np.ptp(re_), 1e-12)
    width = float(opts.get('width') or 9.0)
    fig, axs = plt.subplots(npan, 1, figsize=(width, min(16, npan * (width - 1.6) / asp + 0.9)), constrained_layout=True, squeeze=False)
    fa = np.linspace(ae[0], ae[-1], 4 * len(ac))
    fr_ = np.linspace(re_[0], re_[-1], 4 * len(rc))
    FA, FR = np.meshgrid(fa, fr_, indexing='ij')
    out_mask = (FR < sp.hub(FA)) | (FR > sp.casing(FA))
    stations = performance_stations(F)
    csvbuf = io.StringIO()
    wr = csv.writer(csvbuf)
    wr.writerow(['a_m', 'r_m'] + qs)
    ranges = opts.get('ranges') or {}
    for ax, q in zip(axs[:, 0], qs):
        label, unit = F.label(q)
        k, unit_s = _scale_of(q, unit)
        A = avg[q] * k
        ok = np.isfinite(A)
        G = A.copy()
        if ok.sum() > 3:
            fill = griddata((AC[ok], RC[ok]), A[ok], (AC, RC), method='linear')
            near = griddata((AC[ok], RC[ok]), A[ok], (AC, RC), method='nearest')
            fill = np.where(np.isfinite(fill), fill, near)
            G = np.where(ok, A, fill)
        Gf = RegularGridInterpolator((ac, rc), G, bounds_error=False, fill_value=None)((FA, FR))
        Gf[out_mask] = np.nan
        rng = ranges.get(q)
        if rng and len(rng) == 2 and float(rng[1]) > float(rng[0]):
            lo, hi = float(rng[0]), float(rng[1])
        else:
            vv = A[ok & inside]
            lo, hi = (np.percentile(vv, [1, 99]) if len(vv) else (0, 1))
        pc = ax.pcolormesh(FA * L, FR * L, Gf, cmap=opts.get('cmap') or CMAPS.get(q, 'viridis'), vmin=lo, vmax=hi, shading='gouraud', rasterized=True)
        levels = _nice_levels(lo, hi, opts.get('levels'))
        if levels is not None:
            try:
                ax.contour(FA * L, FR * L, Gf, levels=levels, colors='k', linewidths=0.4, alpha=0.6)
            except (ValueError, RuntimeError):
                pass
        line_a = np.linspace(ae[0], ae[-1], 400)
        ax.plot(line_a * L, sp.hub(line_a) * L, 'k', lw=1.0)
        ax.plot(line_a * L, sp.casing(line_a) * L, 'k', lw=1.0)
        for name, st in stations.items():
            ax.axvline(st['axial'] * L, color='k', ls='--', lw=0.8)
            ya = sp.hub(st['axial']) + 0.03 * (sp.casing(st['axial']) - sp.hub(st['axial']))
            ax.text(st['axial'] * L, ya * L, ' %s ' % name, fontsize=8, va='bottom', ha='left' if name == 'inflow' else 'right')
        ax.set_aspect('equal')
        xr = opts.get('xrange')
        ax.set_xlim(*((float(xr[0]), float(xr[1])) if xr and len(xr) == 2 else (ae[0] * L, ae[-1] * L)))
        ax.set_ylabel('radius (%s)' % lunit)
        fig.colorbar(pc, ax=ax, shrink=0.9, pad=0.01, label='%s (%s)' % (label, unit_s) if unit_s and unit_s != '-' else label)
    axs[-1, 0].set_xlabel('axial position (%s)' % lunit)
    title = opts.get('title')
    if title is None:
        title = 'Meridional average (%s-weighted); %s' % ('mass' if weight == 'mass' else 'volume', _time_text(F))
    if title:
        fig.suptitle(title, fontsize=11)
    for i in range(len(ac)):
        for j in range(len(rc)):
            if inside[i, j] and any(np.isfinite(avg[q][i, j]) for q in qs):
                wr.writerow(['%.6g' % ac[i], '%.6g' % rc[j]] + ['%.6g' % avg[q][i, j] if np.isfinite(avg[q][i, j]) else '' for q in qs])
    return {'png': _png(fig, int(opts.get('dpi') or 150)), 'csv': csvbuf.getvalue(), 'quantities': qs, 'weight': weight,
            'time': F.time, 'stations': stations}


# ------------------------------------------------------------- stations --
def _cell_size_near(F, at):
    """The size of the larger cells near an axial position (90th percentile of the cube root of the volume)."""
    a, _, _ = F.fr.coords(F.md.m.cCentre)
    V = np.abs(F.md.m.cVol)
    near = np.argsort(np.abs(a - at))[:4000]
    return float(np.percentile(np.cbrt(V[near]), 90))


def performance_stations(F, opts=None):
    """The inflow and outflow stations: axial positions given (opts or the saved setup), else a little inside the
    inflow and outflow patches. -> {'inflow': {axial, slab}, 'outflow': {...}}"""
    opts = opts or {}
    s, md, fr = F.s, F.md, F.fr
    out = {}
    for name, key in (('inflow', 'inflowStation'), ('outflow', 'outflowStation')):
        z = opts.get(name) if opts.get(name) is not None else s.get(key)
        slab = opts.get('slab') or s.get('slab')
        if z is None:
            g = _patch_geometry(md, fr, s.get(name) or [])
            if g is None:
                continue
            at = float(np.average(g[0], weights=g[2]))
            h = _cell_size_near(F, at)
            slab = float(slab or 2 * h)
            a_all, _, _ = fr.coords(md.m.cCentre)
            inward = 1.0 if np.median(a_all) >= at else -1.0
            z = at + inward * (0.5 * slab + h)
            src = 'beside the %s patches' % name
        else:
            z = float(z)
            slab = float(slab or 2 * _cell_size_near(F, z))
            src = 'given'
        out[name] = {'axial': float(z), 'slab': float(slab), 'source': src}
    return out


def station_cells(F, at, slab):
    """The cells in a slab across the annulus and the share of each inside it (from its axial extent: exact for
    cells with faces normal to the axis, the Cartesian cells; a cell is not counted whole when the slab cuts it)."""
    lo, hi = F.md.axial_extent(F.fr)
    a0, a1 = at - 0.5 * slab, at + 0.5 * slab
    k = np.nonzero((hi > a0) & (lo < a1))[0]
    length = np.maximum(hi[k] - lo[k], 1e-300)
    share = np.clip((np.minimum(hi[k], a1) - np.maximum(lo[k], a0)) / length, 0.0, 1.0)
    keep = share > 0
    return k[keep], share[keep]


def station_average(F, at, slab):
    """Mass flow through a slab of cells (sector and whole wheel) and the mass-weighted totals there."""
    k, share = station_cells(F, at, slab)
    if not len(k):
        raise TurboError('no cells at the axial position %.6g (slab %.3g)' % (at, slab))
    V = np.abs(F.md.m.cVol[k]) * share
    rho = F.get('rho')[k]
    w = rho * F.get('Ua')[k] * V
    ws = w.sum()
    out = {'cells': int(len(k)), 'massFlowSector': float(ws / slab)}
    out['massFlow'] = out['massFlowSector'] * 360.0 / float(F.s['sectorAngle'])
    if ws <= 0:
        out['note'] = 'no net axial flow here'
        return out
    for q in ('pTotal', 'TTotal', 'p', 'T', 'alpha'):
        try:
            out[q] = float((F.get(q)[k] * w).sum() / ws)
        except TurboError:
            out[q] = None
    return out


def performance(case, opts=None):
    """Mass flow (whole wheel), mass-averaged total-pressure ratio, total-temperature ratio and adiabatic efficiency
    between the inflow and outflow stations. opts: time, inflow, outflow (axial positions, m), slab (m), setup."""
    opts = dict(opts or {})
    F = flow_of(case, opts.get('time'), opts.get('setup'))
    st = performance_stations(F, opts)
    if 'inflow' not in st or 'outflow' not in st:
        raise TurboError('no inflow or outflow station: choose the inflow and outflow patches or give their axial positions')
    i = station_average(F, st['inflow']['axial'], st['inflow']['slab'])
    o = station_average(F, st['outflow']['axial'], st['outflow']['slab'])
    st['inflow'].update(i)
    st['outflow'].update(o)
    g = F.phys.gamma
    PR = TR = eta = None
    if i.get('pTotal') and o.get('pTotal'):
        PR = o['pTotal'] / i['pTotal']
    if i.get('TTotal') and o.get('TTotal'):
        TR = o['TTotal'] / i['TTotal']
    if PR and TR and abs(TR - 1) > 1e-9 and PR > 0:
        ideal = PR ** ((g - 1) / g) - 1
        eta = ideal / (TR - 1) if PR >= 1 else (TR - 1) / ideal if abs(ideal) > 1e-12 else None
    return {'massFlow': i['massFlow'], 'massFlowOutflow': o['massFlow'], 'massFlowSector': i['massFlowSector'],
            'imbalance': (o['massFlow'] - i['massFlow']) / i['massFlow'] if i['massFlow'] else None,
            'totalPressureRatio': PR, 'totalTemperatureRatio': TR, 'efficiency': eta,
            'efficiencyKind': ('compression' if PR and PR >= 1 else 'expansion') if eta is not None else None,
            'time': F.time, 'stations': st, 'sectorAngle': float(F.s['sectorAngle']), 'sectors': 360.0 / float(F.s['sectorAngle']),
            'rpm': F.s['rpm'], 'gamma': g, 'R': F.phys.R, 'case': str(F.case),
            'weighting': 'mass flow (rho u_axial V) over slabs of cells'}


# --------------------------------------------------------------- profiles --
def _xlsx_rows(path, sheet=None):
    """The rows of one sheet of an .xlsx workbook (read with the standard library: the workbook is a zip of XML
    files), each a list of cell texts by column (A, B, ...). sheet: its name (default the first sheet)."""
    import zipfile
    try:
        z = zipfile.ZipFile(path)
    except (OSError, zipfile.BadZipFile) as e:
        raise TurboError('%s is not a readable .xlsx workbook (%s)' % (path, e)) from e
    try:
        shared = z.read('xl/sharedStrings.xml').decode()
        strings = [''.join(re.findall(r'<t[^>]*>([^<]*)</t>', si)) for si in re.findall(r'<si>(.*?)</si>', shared, re.S)]
    except KeyError:
        strings = []
    book = z.read('xl/workbook.xml').decode()
    rels = z.read('xl/_rels/workbook.xml.rels').decode()
    sheets = []
    for tag in re.findall(r'<sheet\b[^>]*>', book):
        nm, rid = re.search(r'\bname="([^"]*)"', tag), re.search(r'\br:id="([^"]*)"', tag)
        if nm and rid:
            sheets.append((nm.group(1), rid.group(1)))
    if not sheets:
        raise TurboError('%s has no sheets' % path)
    pick = sheets[0] if not sheet else next((x for x in sheets if x[0].strip().lower() == sheet.strip().lower()), None)
    if pick is None:
        raise TurboError('%s has no sheet "%s" (sheets: %s)' % (path, sheet, ', '.join(x[0] for x in sheets)))
    target = None
    for tag in re.findall(r'<Relationship\b[^>]*>', rels):
        if re.search(r'\bId="%s"' % re.escape(pick[1]), tag):
            target = re.search(r'\bTarget="([^"]*)"', tag).group(1)
    if not target:
        raise TurboError('%s: sheet "%s" not found in the workbook' % (path, pick[0]))
    xml = z.read('xl/' + target.lstrip('/').replace('xl/', '', 1)).decode()

    def col(ref):
        k = 0
        for ch in ref:
            k = 26 * k + ord(ch) - 64
        return k - 1
    rows = []
    for row in re.findall(r'<row\b[^>]*>(.*?)</row>', xml, re.S):
        cells = {}
        for ref, attr, inner in re.findall(r'<c r="([A-Z]+)\d+"([^>]*?)(?:/>|>(.*?)</c>)', row, re.S):
            v = re.search(r'<v>([^<]*)</v>', inner or '')
            v = v.group(1) if v else ''
            if 't="s"' in attr and v:
                v = strings[int(v)]
            elif 't="inlineStr"' in attr:
                v = ''.join(re.findall(r'<t[^>]*>([^<]*)</t>', inner or ''))
            cells[col(ref)] = v.strip()
        rows.append([cells.get(i, '') for i in range(max(cells) + 1)] if cells else [])
    return rows


def _number(v):
    try:
        x = float(v)
        return x if math.isfinite(x) else None
    except (TypeError, ValueError):
        return None


def _table(rows, block=None, source=''):
    """A table in rows of cell texts: the header row (the row after the one whose first text is `block`, or the first
    row with two or more texts), then the rows with numbers up to the first row without any. Columns without a name
    are left out; a name used twice gets _2. -> {column: [floats or None]}"""
    start = 0
    if block:
        want = block.strip().lower()
        hit = next((i for i, r in enumerate(rows) if next((c for c in r if c), '').strip().lower() == want), None)
        if hit is None:
            raise TurboError('%s: no table headed "%s"' % (source, block))
        start = hit + 1
    head_i = next((i for i in range(start, len(rows)) if sum(1 for c in rows[i] if c and _number(c) is None) >= 2), None)
    if head_i is None:
        raise TurboError('%s: no header row (column names) found' % source)
    head, names = rows[head_i], {}
    for j, h in enumerate(head):
        if h and _number(h) is None:
            nm, k = h, 2
            while nm in names.values():
                nm, k = '%s_%d' % (h, k), k + 1
            names[j] = nm
    cols = {nm: [] for nm in names.values()}
    for r in rows[head_i + 1:]:
        if not any(_number(c) is not None for c in r):
            break
        for j, nm in names.items():
            cols[nm].append(_number(r[j]) if j < len(r) else None)
    return cols


def read_reference(path):
    """Reference data: a CSV with a header row of column names (# lines skipped), or a table of an .xlsx workbook
    given as FILE.xlsx[#sheet[#heading]] (the rows under the row whose first cell is the heading, e.g.
    rotor37_exp_data.xlsx#exit data#peak efficiency). -> {column: [floats or None]}"""
    spec = str(path)
    m = re.match(r'^(.*?\.xlsx)(?:#([^#]*))?(?:#(.*))?$', spec, re.I)
    if m:
        if not Path(m.group(1)).exists():
            raise TurboError('no file %s' % m.group(1))
        return _table(_xlsx_rows(m.group(1), m.group(2) or None), m.group(3) or None, spec)
    if not Path(path).exists():
        raise TurboError('no file %s' % path)
    text = Path(path).read_text(errors='replace')
    rows = [r for r in csv.reader(l for l in text.splitlines() if l.strip() and not l.lstrip().startswith('#'))]
    if not rows:
        raise TurboError('%s is empty' % path)
    head = [h.strip() for h in rows[0]]
    cols = {h: [] for h in head}
    for r in rows[1:]:
        for h, v in zip(head, r + [''] * (len(head) - len(r))):
            try:
                cols[h].append(float(v))
            except ValueError:
                cols[h].append(None)
    return cols


REF_PR = [r'pressure.?ratio', r'^\s*(pr|p0|pt|p0.?ratio)\s*$']
REF_TR = [r'temperature.?ratio', r'^\s*(tr|t0|tt|t0.?ratio)\s*$']
REF_ANGLE = [r'angle|alpha', r'^\s*ang\s*$']


def _ref_label(opts):
    """The legend text of the reference points: opts referenceLabel, else the file's name (and sheet, table)."""
    if opts.get('referenceLabel'):
        return str(opts['referenceLabel'])
    parts = str(opts.get('reference') or '').split('#')
    return Path(parts[0]).stem + (' (%s)' % ', '.join(p for p in parts[1:] if p) if len(parts) > 1 else '')


def _ref_column(cols, *patterns):
    for p in patterns:
        for h in cols:
            if re.search(p, h, re.I):
                return h
    return None


def profiles(case, opts=None):
    """Mass-averaged values against span at an axial station: total-pressure ratio and total-temperature ratio
    (to the inflow station's mass averages), adiabatic efficiency, absolute flow angle. opts: time, station (axial
    position, m; default the outflow station), slab, bins, reference (CSV path), dpi, title, setup."""
    opts = dict(opts or {})
    F = flow_of(case, opts.get('time'), opts.get('setup'))
    sts = performance_stations(F, opts)
    if 'inflow' not in sts:
        raise TurboError('no inflow station: choose the inflow patches or give its axial position')
    at = opts.get('station')
    at = float(at) if at is not None else sts.get('outflow', {}).get('axial')
    if at is None:
        raise TurboError('give the axial position of the station')
    slab = float(opts.get('slab') or 2 * _cell_size_near(F, at))
    ref = station_average(F, sts['inflow']['axial'], sts['inflow']['slab'])
    k, share = station_cells(F, at, slab)
    if not len(k):
        raise TurboError('no cells at the station %.6g' % at)
    sp = span_of(F.md, F.s)
    a, r, _ = F.fr.coords(F.md.m.cCentre[k])
    span = sp.of(a, r)
    V = np.abs(F.md.m.cVol[k]) * share
    w = F.get('rho')[k] * F.get('Ua')[k] * V
    # a smooth average over span: each cell counts with a Gaussian weight of about its own size in span (bins
    # narrower than the cells would alias with the Cartesian cells and zig-zag)
    nb = int(opts.get('bins') or 50)
    height = float(np.median(sp.casing(a) - sp.hub(a)))
    hc = np.cbrt(np.abs(F.md.m.cVol[k])) / max(height, 1e-300)
    width = max(float(np.percentile(hc, 75)) * float(opts.get('smooth') or 1.0), 0.5 / nb)
    res = {'span': np.linspace(0.5 / nb, 1 - 0.5 / nb, nb)}
    K = np.exp(-0.5 * ((res['span'][:, None] - span[None, :]) / width) ** 2) * w[None, :]
    W = K.sum(1)
    comp = F.has('T') and F.phys.compressible
    g = F.phys.gamma

    def avg(q):
        v = F.get(q)[k]
        return (K @ v) / np.where(W > 0, W, np.nan)
    res['pTotalRatio'] = avg('pTotal') / ref['pTotal'] if ref.get('pTotal') else None
    if comp and ref.get('TTotal'):
        res['TTotalRatio'] = avg('TTotal') / ref['TTotal']
        with np.errstate(invalid='ignore', divide='ignore'):
            res['efficiency'] = (res['pTotalRatio'] ** ((g - 1) / g) - 1) / (res['TTotalRatio'] - 1)
    res['alpha'] = avg('alpha')
    res['massFlowFraction'] = W / max(W.sum(), 1e-300)
    plots = [('pTotalRatio', 'total pressure ratio'), ('TTotalRatio', 'total temperature ratio'),
             ('efficiency', 'adiabatic efficiency'), ('alpha', 'absolute flow angle (degrees)')]
    plots = [(key, lab) for key, lab in plots if res.get(key) is not None]
    refcols = read_reference(opts['reference']) if opts.get('reference') else None
    ref_span = _ref_column(refcols, r'^span', r'span') if refcols else None
    plt = _plt()
    fig, axs = plt.subplots(1, len(plots), figsize=(3.3 * len(plots) + 0.6, 5.0), sharey=True, constrained_layout=True, squeeze=False)
    for ax, (key, lab) in zip(axs[0], plots):
        ok = np.isfinite(res[key]) & (W > 0)
        band = opts.get('band')
        if band and len(band) == 2:
            ax.axhspan(float(band[0]), float(band[1]), color='#f6e7c1', alpha=0.75, lw=0, zorder=0)
        ax.plot(res[key][ok], 100 * res['span'][ok], '-', color='#1f5aa6', lw=1.8, label=opts.get('label') or 'computed')
        if refcols and ref_span:
            pat = {'pTotalRatio': REF_PR, 'TTotalRatio': REF_TR,
                   'efficiency': [r'eff|eta'], 'alpha': REF_ANGLE}[key]
            col = _ref_column(refcols, *pat)
            if col:
                xs = np.array([np.nan if v is None else v for v in refcols[col]], float)
                ys = np.array([np.nan if v is None else v for v in refcols[ref_span]], float)
                if np.nanmax(ys) <= 1.5:
                    ys = ys * 100
                ax.plot(xs, ys, 'o', mfc='white', mec='k', mew=1.2, ms=6, label=_ref_label(opts))
        ax.set_xlabel(lab)
        ax.grid(color='#e3e3e0', lw=0.7)
        ax.set_ylim(0, 100)
    axs[0][0].set_ylabel('span (%), hub to casing')
    axs[0][0].legend(loc='lower left', fontsize=8)
    L, lunit = _length_unit(float(np.max(sp.cr)))
    title = opts.get('title')
    if title is None:
        title = 'Spanwise profiles at axial position %.4g %s (mass-weighted over the pitch); %s' % (at * L, lunit, _time_text(F))
    if title:
        fig.suptitle(title, fontsize=11)
    buf = io.StringIO()
    wr = csv.writer(buf)
    keys = ['span'] + [key for key, _ in plots] + ['massFlowFraction']
    wr.writerow(keys)
    for j in range(nb):
        wr.writerow(['%.6g' % res['span'][j]] + ['' if not np.isfinite(res[key2][j]) else '%.6g' % res[key2][j] for key2 in keys[1:]])
    return {'png': _png(fig, int(opts.get('dpi') or 150)), 'csv': buf.getvalue(), 'station': at, 'slab': slab, 'time': F.time,
            'inflow': {'pTotal': ref.get('pTotal'), 'TTotal': ref.get('TTotal'), 'axial': sts['inflow']['axial']},
            'profile': {key: [None if not np.isfinite(x) else float(x) for x in res[key]] for key in keys}}


# -------------------------------------------------------------- speed line --
def stage_rows(case, rows_file=None):
    """The finished operating points the runner recorded in the case (a JSON list, or {'rows'|'stages'|'points': [...]}),
    each with at least a mass flow and a pressure ratio (directly or in its 'performance' object)."""
    case = Path(case)
    files = [Path(rows_file)] if rows_file else [case / f for f in STAGE_FILES]
    for f in files:
        if not f.is_absolute():
            f = case / f
        if f.exists():
            data = json.loads(f.read_text())
            rows = data if isinstance(data, list) else next((data[k] for k in ('rows', 'stages', 'points', 'records') if isinstance(data.get(k), list)), None)
            if rows is None and isinstance(data, dict):
                rows = [dict(v, name=k) for k, v in data.items() if isinstance(v, dict)]
            out = []
            for i, r in enumerate(rows or []):
                if not isinstance(r, dict):
                    continue
                perf = r.get('performance') or r.get('results') or {}
                pick = lambda *ks: next((float(src[k]) for src in (perf, r) for k in ks if isinstance(src.get(k), (int, float))), None)
                out.append({'index': i, 'name': r.get('label') or r.get('name') or r.get('stage') or str(i + 1),
                            'kind': r.get('kind'),
                            'rpm': pick('rpm'), 'backPressure': pick('backPressure', 'value', 'p', 'pressure', 'outletPressure'),
                            'massFlow': pick('massFlow', 'massflow', 'mdot'),
                            'totalPressureRatio': pick('totalPressureRatio', 'PR', 'pressureRatio'),
                            'totalTemperatureRatio': pick('totalTemperatureRatio', 'TR'),
                            'efficiency': pick('efficiency', 'eta'),
                            'settled': r.get('settled', r.get('converged')), 'failed': r.get('failed'), 'time': r.get('time'),
                            'error': r.get('performanceError')})
            return {'file': str(f), 'rows': out}
    return {'file': None, 'rows': []}


def _stage_stations(case, rows_file=None):
    """The axial positions of the stations each recorded point was taken at ({index: {'inflow': a, 'outflow': a}}),
    from the 'performance' object the runner keeps with each row."""
    case = Path(case)
    files = [Path(rows_file)] if rows_file else [case / f for f in STAGE_FILES]
    for f in files:
        f = f if f.is_absolute() else case / f
        if f.exists():
            try:
                data = json.loads(f.read_text())
            except ValueError:
                return {}
            rows = data if isinstance(data, list) else next((data[k] for k in ('rows', 'stages', 'points', 'records') if isinstance(data.get(k), list)), [])
            out = {}
            for i, r in enumerate(rows):
                st = ((r.get('performance') or {}).get('stations') if isinstance(r, dict) else None) or {}
                if all(isinstance(st.get(k), dict) and st[k].get('axial') is not None for k in ('inflow', 'outflow')):
                    out[i] = {k: float(st[k]['axial']) for k in ('inflow', 'outflow')}
            return out
    return {}


def _stations_text(st, how):
    if not st or st.get('inflow') is None or st.get('outflow') is None:
        return ''
    L, unit = _length_unit(max(abs(st['inflow']), abs(st['outflow'])))
    return ',\n%s: stations at %.4g and %.4g %s' % (how, st['inflow'] * L, st['outflow'] * L, unit)


def speedline(case, opts=None):
    """Total-pressure ratio and efficiency against mass flow for the recorded operating points, one line per speed,
    with an optional reference CSV (columns for mass flow, pressure ratio, efficiency)."""
    opts = dict(opts or {})
    got = stage_rows(case, opts.get('rows'))
    rows = [r for r in got['rows'] if r['massFlow'] is not None and r['totalPressureRatio'] is not None and not r.get('failed')]
    if any(r.get('kind') == 'point' for r in rows) and not opts.get('allStages'):
        rows = [r for r in rows if r.get('kind') == 'point']          # (the points of a sweep, not the staged start)
    if not rows and not opts.get('reference'):
        raise TurboError('no finished operating points with a mass flow and a pressure ratio yet%s' % (
            ' in ' + got['file'] if got['file'] else ' (the runner writes them into tessera_run/stages.json)'))
    refcols = read_reference(opts['reference']) if opts.get('reference') else None
    # where the recorded numbers were taken (the runner's stations), and the points whose fields are still saved
    # computed again at the stations of the setup now (opts recompute)
    raw = _stage_stations(case, opts.get('rows'))
    for r in rows:
        r['stations'] = raw.get(r['index'])
    again = []
    if opts.get('recompute'):
        saved = set(time_dirs(case))
        for r in rows:
            t = r.get('time')
            if t is not None and str(t) not in saved and opts.get('_join'):
                try:
                    opts['_join'](str(t))
                    saved = set(time_dirs(case))
                except Exception:                     # noqa: BLE001 (a time that cannot be joined is left out)
                    pass
            if t is not None and str(t) in saved:
                p = performance(case, {'time': str(t)})
                again.append(dict(r, massFlow=p['massFlow'], totalPressureRatio=p['totalPressureRatio'],
                                  totalTemperatureRatio=p['totalTemperatureRatio'], efficiency=p['efficiency'],
                                  stations={k: v['axial'] for k, v in p['stations'].items()}))
    plt = _plt()
    has_eta = any(r['efficiency'] is not None for r in rows) or (refcols and _ref_column(refcols, r'eff|eta'))
    fig, axs = plt.subplots(1, 2 if has_eta else 1, figsize=(12 if has_eta else 6.5, 5), constrained_layout=True, squeeze=False)
    axs = axs[0]
    speeds = sorted({r['rpm'] for r in rows}, key=lambda x: (x is None, x))
    colours = ['#00796b', '#1f5aa6', '#c62828', '#6a1b9a', '#ef6c00']
    for ax, key, title in zip(axs, ('totalPressureRatio', 'efficiency'), ('Total pressure ratio', 'Adiabatic efficiency')):
        if refcols:
            cm = _ref_column(refcols, r'mass|flow|mdot')
            cy = _ref_column(refcols, *(REF_PR if key == 'totalPressureRatio' else [r'eff|eta']))
            if cm and cy:
                # in the file's order (a measured line can turn back on itself near choke)
                pts = [(a, b) for a, b in zip(refcols[cm], refcols[cy]) if a is not None and b is not None]
                if pts:
                    ax.plot([p[0] for p in pts], [p[1] for p in pts], '-o', color='#3f4b5b', ms=4, lw=1.5, label=_ref_label(opts))
        for i, rpm in enumerate(speeds):
            pts = sorted(((r['massFlow'], r[key], r) for r in rows if r['rpm'] == rpm and r[key] is not None), key=lambda p: p[0])
            if not pts:
                continue
            ax.plot([p[0] for p in pts], [p[1] for p in pts], '-s', color=colours[i % len(colours)], ms=7, lw=1.8,
                    label=(opts.get('label') or 'computed') + (', %.6g rpm' % rpm if rpm and len(speeds) > 1 else '')
                    + _stations_text(pts[0][2].get('stations'), 'as recorded during the run'))
            for p in pts:
                bp = p[2].get('backPressure') or (p[2].get('value') if p[2].get('value') and p[2]['value'] > 1000 else None)
                if bp:
                    ax.annotate('%.4g kPa' % (bp / 1e3), (p[0], p[1]), xytext=(6, -3), textcoords='offset points', fontsize=7.5, color='#55575c')
        pts = sorted(((r['massFlow'], r[key]) for r in again if r[key] is not None), key=lambda p: p[0])
        if pts:
            ax.plot([p[0] for p in pts], [p[1] for p in pts], 'D', mfc='white', mec='#c62828', mew=1.6, ms=8, ls='none',
                    label='recomputed from the saved fields' + _stations_text(again[0].get('stations'), 'at the stations of the setup'))
        ax.set_title(title, loc='left', fontweight='bold')
        ax.set_xlabel('mass flow, full annulus (kg/s)')
        ax.grid(color='#e3e3e0', lw=0.7)
        for sname in ('top', 'right'):
            ax.spines[sname].set_visible(False)
    axs[0].legend(fontsize=8, frameon=False)
    if opts.get('title'):
        fig.suptitle(opts['title'], fontsize=11)
    buf = io.StringIO()
    wr = csv.writer(buf)
    cols = ['name', 'rpm', 'backPressure', 'massFlow', 'totalPressureRatio', 'totalTemperatureRatio', 'efficiency', 'settled', 'time']
    wr.writerow(cols)
    for r in got['rows']:
        wr.writerow(['' if r.get(c) is None else r.get(c) for c in cols])
    for r in again:
        wr.writerow([r['name'] + ' (recomputed at the stations of the setup)'] + ['' if r.get(c) is None else r.get(c) for c in cols[1:]])
    return {'png': _png(fig, int(opts.get('dpi') or 150)), 'csv': buf.getvalue(), 'file': got['file'], 'rows': got['rows'],
            'recomputed': [{k: r.get(k) for k in ('name', 'time', 'massFlow', 'totalPressureRatio', 'totalTemperatureRatio', 'efficiency', 'stations')} for r in again]}


# ------------------------------------------------- a plane across the blade --
def _rotation_sign(fr):
    return -1.0 if fr.rotating and float(fr.omega @ fr.e_a) < 0 else 1.0


def _blade_section_plane(F, span, at):
    """The plane across a blade (normal to the blade's direction) where the blade crosses the surface of constant
    span `span` at axial position `at`: (point on the blade's middle, unit normal, unit vector across the blade in the
    plane), for the blade nearest the middle of the sector."""
    s, fr, md = F.s, F.fr, F.md
    cut = span_cut(F.case, md, s, span)
    wall = cut.on_patches(s['blades'])
    if not wall.any():
        raise TurboError('no blade on the %g %% span surface' % (100 * span))
    P3 = cut.X[cut.segs[wall]]
    mid = P3.mean(1)
    a, r, t = fr.coords(mid)
    pitch = 2 * math.pi / max(1, int(s.get('bladeCount') or s.get('sectors') or 1))
    for half in (1.5e-3, 3e-3, 6e-3):
        near = np.abs(a - at) < half
        if near.sum() >= 2:
            break
    else:
        raise TurboError('the blade does not reach axial position %.4g m at %g %% span' % (at, 100 * span))
    _, _, tall = fr.coords(md.m.P[::max(1, len(md.m.P) // 50000)])
    tc = _theta_centre(tall)
    dt = np.arctan2(np.sin(t - tc), np.cos(t - tc))
    t0 = t[near][np.argmin(np.abs(dt[near]))]
    k = near & (np.abs(np.arctan2(np.sin(t - t0), np.cos(t - t0))) < 0.25 * pitch)
    p0 = mid[k].mean(0)
    e_r, e_t = fr.basis(p0[None, :])
    e_r, e_t = e_r[0], e_t[0]
    d = P3[k, 1] - P3[k, 0]
    da, dtt = d @ fr.e_a, d @ e_t
    sgn = np.where(np.abs(da) >= np.abs(dtt), np.sign(da), np.sign(dtt))
    sgn[sgn == 0] = 1.0
    ang = math.atan2(float((dtt * sgn).sum()), float((da * sgn).sum()))
    n = math.cos(ang) * fr.e_a + math.sin(ang) * e_t
    u = np.cross(e_r, n)
    u /= np.linalg.norm(u)
    return p0, n, u


def section(case, opts=None):
    """The mesh or a quantity in a plane across a blade (normal to the blade's direction where it crosses axial
    position `at` at span `span`), in (distance across the blade, radius): the tip gap, the blade-hub corner, the
    wall layers. opts: time, at (axial position, m; default the middle of the blade row), span (where the blade is
    found; default 0.97 for where='tip', 0.05 for 'hub'), where ('tip', 'hub' or 'mid': the default window),
    across [lo, hi] and radius [lo, hi] (the window, in the plot's length unit), quantity ('mesh', a quantity, or
    'Wacross': the relative velocity across the blade, positive towards the suction side), arrows (in-plane
    relative velocity), edges, levels, range, cmap, note, dpi, title, setup."""
    opts = dict(opts or {})
    F = flow_of(case, opts.get('time'), opts.get('setup'))
    s, fr, md = F.s, F.fr, F.md
    m = md.m
    q = opts.get('quantity') or 'mesh'
    mesh_only = q in ('mesh', 'none')
    cat = {c['id']: c for c in F.catalog()}
    if not mesh_only and q != 'Wacross' and q not in cat:
        raise TurboError('quantity %s is not available here' % q)
    if (q == 'Wacross' or opts.get('arrows')) and not F.has('U'):
        raise TurboError('the relative velocity needs the velocity field U')
    sp = span_of(md, s)
    where = opts.get('where') or 'tip'
    span = float(opts.get('span') if opts.get('span') is not None else {'tip': 0.97, 'hub': 0.05}.get(where, 0.5))
    blade_a = None
    if opts.get('at') is None:
        g = _patch_geometry(md, fr, s['blades'])
        if g is None:
            raise TurboError('choose the blade patches first (turbomachinery setup)')
        blade_a = 0.5 * (float(g[0].min()) + float(g[0].max()))
    at = float(opts['at']) if opts.get('at') is not None else blade_a
    p0, n, u = _blade_section_plane(F, span, at)
    a0, r0, _ = fr.coords(p0[None, :])
    L, lunit = _length_unit(float(np.max(sp.cr)))
    # the side the blade moves towards (pressure side of a compressor) on the left: from the pressure either side
    # when there is a result, else from the turning direction
    flip = False
    e_r0, e_t0 = fr.basis(p0[None, :])
    if F.has('p'):
        C = m.cCentre
        near = np.nonzero(np.linalg.norm(C - p0, axis=1) < 0.006)[0]
        x = (C[near] - p0) @ u
        rad = np.linalg.norm((C[near] - fr.origin) - ((C[near] - fr.origin) @ fr.e_a)[:, None] * fr.e_a, axis=1)
        band = np.abs(rad - r0[0]) < 0.002
        pl = F.get('p')[near][band & (x < -0.0015) & (x > -0.005)]
        pr = F.get('p')[near][band & (x > 0.0015) & (x < 0.005)]
        if len(pl) and len(pr):
            flip = float(pl.mean()) < float(pr.mean())
    else:
        flip = float(u @ e_t0[0]) * _rotation_sign(fr) > 0
    if flip:
        u = -u
    # the cut, near the point only
    near_pts = np.linalg.norm(m.P - p0, axis=1) < float(opts.get('reach') or 0.03)
    fmask = np.minimum.reduceat(near_pts[m.fIdx].astype(np.int8), m.fOff[:-1]).astype(bool)
    cut = Cut(md, (m.P - p0) @ n, 0.0, faces=fmask)
    P3 = cut.points()
    _, rr, _ = fr.coords(P3)
    Q = np.stack([(P3 - p0) @ u * L, rr * L], 1)
    # the window: from the hub and casing as the plane cuts them beside the blade (the plane leans to the axis)
    hub_r, cas_r = float(sp.hub(a0)[0]), float(sp.casing(a0)[0])
    QX = Q[:len(cut.X)]
    for names, pick in ((s['casing'], max), (s['hub'], min)):
        ww = cut.on_patches(names)
        if ww.any():
            seg = QX[cut.segs[ww]]
            close = np.abs(seg[..., 0]).max(1) < 4e-3 * L
            if close.any():
                val = pick(seg[close][..., 1].ravel()) / L
                if names is s['casing']:
                    cas_r = float(val)
                else:
                    hub_r = float(val)
    if where == 'hub':
        win = [-5.0e-3 * L, 5.0e-3 * L, (hub_r - 0.25e-3) * L, (hub_r + 3.6e-3) * L]
    elif where == 'tip':
        win = [-5.0e-3 * L, 5.0e-3 * L, (cas_r - 3.6e-3) * L, (cas_r + 0.25e-3) * L]
    else:
        win = [-8e-3 * L, 8e-3 * L, (r0[0] - 5e-3) * L, (r0[0] + 5e-3) * L]
    if opts.get('across') and len(opts['across']) == 2:
        win[0], win[1] = float(opts['across'][0]), float(opts['across'][1])
    if opts.get('radius') and len(opts['radius']) == 2:
        win[2], win[3] = float(opts['radius'][0]), float(opts['radius'][1])
    bw, bh = win[1] - win[0], win[3] - win[2]
    Wv = F.get('Wvec') if F.has('U') else None
    if not mesh_only:
        if q == 'Wacross':
            cv = Wv @ u
            label, unit_s = 'relative velocity across the blade', 'm/s'
        else:
            label, unit = F.label(q)
            k_, unit_s = _scale_of(q, unit)
            cv = F.get(q) * k_
        vals = cut.values(md.to_points(cv), cv)
    plt = _plt()
    from matplotlib.collections import LineCollection, PolyCollection
    from matplotlib.tri import Triangulation
    from matplotlib.colors import Normalize, TwoSlopeNorm
    width = float(opts.get('width') or 10.0)
    fig, ax = plt.subplots(figsize=(width, min(12.0, max(3.2, (width - 1.6) * bh / max(bw, 1e-12) + 1.5))), constrained_layout=True)
    cT = Q[cut.tri].mean(1)
    pad = 0.05 * max(bw, bh)
    kt = (cT[:, 0] > win[0] - pad) & (cT[:, 0] < win[1] + pad) & (cT[:, 1] > win[2] - pad) & (cT[:, 1] < win[3] + pad)
    if not kt.any():
        raise TurboError('nothing of the mesh in the window (across %s, radius %s %s)' % (win[:2], win[2:], lunit))
    nX = len(cut.X)
    A, B = Q[:nX][cut.segs[:, 0]], Q[:nX][cut.segs[:, 1]]
    mid2 = 0.5 * (A + B)
    inb = (mid2[:, 0] > win[0] - pad) & (mid2[:, 0] < win[1] + pad) & (mid2[:, 1] > win[2] - pad) & (mid2[:, 1] < win[3] + pad)
    walls = cut.on_patches(s.get('walls') or (s['blades'] + s['hub'] + s['casing']))
    pc = None
    if mesh_only:
        ax.set_facecolor('#d9dadf')
        ax.add_collection(PolyCollection(Q[cut.tri[kt]], facecolors='white', edgecolors='white', linewidths=0.2))
    else:
        ax.set_facecolor(BLADE_FILL)
        rng = opts.get('range')
        vw = vals[np.unique(cut.tri[kt])]
        if rng and len(rng) == 2 and float(rng[1]) > float(rng[0]):
            lo, hi = float(rng[0]), float(rng[1])
        else:
            lo, hi = np.percentile(vw[np.isfinite(vw)], [0.5, 99.5])
        norm = Normalize(lo, hi)
        cmap = opts.get('cmap') or ('RdBu_r' if q == 'Wacross' else CMAPS.get(q, 'viridis'))
        if q == 'Wacross' and lo < 0 < hi and not rng:
            mx = max(-lo, hi)
            lo, hi = -mx, mx
            norm = TwoSlopeNorm(0.0, lo, hi)
        tri = Triangulation(Q[:, 0], Q[:, 1], cut.tri[kt])
        pc = ax.tripcolor(tri, vals, shading='gouraud', cmap=cmap, norm=norm, rasterized=True)
        levels = _nice_levels(lo, hi, opts.get('levels'))
        if levels is not None and len(levels):
            try:
                ax.tricontour(tri, vals, levels=levels, colors='k', linewidths=0.35, alpha=0.6)
            except (ValueError, RuntimeError):
                pass
    zoom = float(np.clip(12.0 * (L / 1e3) / max(bw, 1e-12), 0.6, 2.5)) if lunit == 'mm' else 1.0
    if mesh_only or opts.get('edges'):
        k_in = inb & (cut.patch_of < 0)
        ax.add_collection(LineCollection(np.stack([A[k_in], B[k_in]], 1), colors='#33343a', linewidths=0.55 * zoom if mesh_only else 0.25 * zoom))
    kw = inb & walls
    ax.add_collection(LineCollection(np.stack([A[kw], B[kw]], 1), colors='#c62828' if mesh_only else 'k', linewidths=2.2 if mesh_only else 1.3))
    if opts.get('arrows') and Wv is not None:
        cc = Q[nX:]
        cells = cut.cells
        ok = (cc[:, 0] > win[0]) & (cc[:, 0] < win[1]) & (cc[:, 1] > win[2]) & (cc[:, 1] < win[3])
        nx_ = int(opts.get('arrowsAcross') or 36)
        ny_ = max(4, int(round(nx_ * bh / max(bw, 1e-12))))
        idx = np.nonzero(ok)[0]
        gi = np.floor((cc[idx, 0] - win[0]) / bw * nx_).astype(int) * (ny_ + 1) + np.floor((cc[idx, 1] - win[2]) / bh * ny_).astype(int)
        _, first = np.unique(gi, return_index=True)
        pick = idx[first]
        Wc = Wv[cells[pick]]
        er_c, _ = fr.basis(cut.C[pick])
        ax.quiver(cc[pick, 0], cc[pick, 1], Wc @ u, np.einsum('ij,ij->i', Wc, er_c), color='#1b1b1b', angles='xy',
                  scale_units='xy', scale=float(opts.get('arrowScale') or 400.0 / (0.06 * bw)), width=0.0016, headwidth=3.5, zorder=5)
    ax.set_xlim(win[0], win[1])
    ax.set_ylim(win[2], win[3])
    ax.set_aspect('equal')
    ax.set_xlabel('across the blade (%s): direction of blade motion on the left' % lunit if not F.has('p') else
                  'across the blade (%s): pressure side on the left, suction side on the right' % lunit)
    ax.set_ylabel('radius r (%s)' % lunit)
    if pc is not None:
        cl = '%s (%s)' % (label, unit_s) if unit_s and unit_s != '-' else label
        fig.colorbar(pc, ax=ax, shrink=0.9, pad=0.01, label=cl + (',\npositive towards the suction side' if q == 'Wacross' else ''))
    if opts.get('note'):
        _note(ax, opts['note'])
    title = opts.get('title')
    if title is None:
        title = '%s in a plane across the blade at axial position %.4g %s%s' % (
            'Mesh' if mesh_only else label[0].upper() + label[1:], at * L, lunit, '' if mesh_only else '\n' + _time_text(F))
    if title:
        ax.set_title(str(title).replace('\\n', '\n'), fontsize=11)
    out = {'png': _png(fig, int(opts.get('dpi') or 160)), 'at': at, 'span': span, 'where': where, 'window': win,
           'lengthUnit': lunit, 'point': p0.tolist(), 'normal': n.tolist(), 'across': u.tolist(), 'time': F.time,
           'quantity': q}
    buf = io.StringIO()
    wr = csv.writer(buf)
    inwin = (Q[:, 0] >= win[0]) & (Q[:, 0] <= win[1]) & (Q[:, 1] >= win[2]) & (Q[:, 1] <= win[3])
    wr.writerow(['across_' + lunit, 'r_' + lunit] + ([] if mesh_only else ['%s_%s' % (q, unit_s or '-')]))
    for j in np.nonzero(inwin)[0]:
        wr.writerow(['%.6g' % Q[j, 0], '%.6g' % Q[j, 1]] + ([] if mesh_only else ['%.6g' % vals[j]]))
    out['csv'] = buf.getvalue()
    if not mesh_only:
        out.update(range=[float(lo), float(hi)], label=label, unit=unit_s)
    return out


# ------------------------------------------------------- the tip leakage --
class TipGeometry:
    """The blade tips of a sector: their faces (blade patches, facing the casing), the blade each belongs to and,
    for one blade, its middle line and tip radius against the axial position."""

    def __init__(self, F):
        s, fr, md = F.s, F.fr, F.md
        m = md.m
        sp = span_of(md, s)
        f = md.patch_faces(s['blades'])
        if not len(f):
            raise TurboError('choose the blade patches first (turbomachinery setup)')
        X = m.fCentre[f]
        a, r, t = fr.coords(X)
        e_r, _ = fr.basis(X)
        nrm = m.fArea[f] / np.maximum(m.fMag[f], 1e-300)[:, None]
        tip = (sp.of(a, r) > 0.85) & (np.abs(np.einsum('ij,ij->i', nrm, e_r)) > 0.7)
        if tip.sum() < 10:
            raise TurboError('no blade tip found (blade faces facing the casing near it)')
        a, r, t = a[tip], r[tip], t[tip]
        blades = int(s.get('bladeCount') or s.get('sectors') or 1)
        pitch = 2 * math.pi / blades
        # the tips are parallel lines theta = k a + c (+ a pitch per blade): the slope k at which they fall together
        span_a = max(float(np.ptp(a)), 1e-9)
        ks = np.linspace(-4 * pitch / span_a, 4 * pitch / span_a, 1601)

        def spread(k):
            ph = (t - k * a) / pitch * 2 * math.pi
            return 1 - math.hypot(float(np.cos(ph).mean()), float(np.sin(ph).mean()))
        k = float(ks[int(np.argmin([spread(x) for x in ks]))])
        c0 = float(np.angle(np.exp(1j * (t - k * a) / pitch * 2 * math.pi).mean())) * pitch / (2 * math.pi)
        bl = np.round((t - k * a - c0) / pitch).astype(int)
        _, _, tall = fr.coords(m.P[::max(1, len(m.P) // 50000)])
        tc = _theta_centre(tall)
        # the blade whose tip middle is nearest the middle of the sector
        cand = np.unique(bl)
        mids = [float(np.mean(t[bl == b])) for b in cand]
        b0 = int(cand[int(np.argmin([abs(math.atan2(math.sin(x - tc), math.cos(x - tc))) for x in mids]))])
        sel = bl == b0
        a, r, t = a[sel], r[sel], t[sel]
        pf = t - k * a - c0 - b0 * pitch
        step = float(np.clip(span_a / 100, 2e-4, 2e-3))
        ab = np.arange(a.min(), a.max() + step, step)
        ib = np.clip(np.digitize(a, ab) - 1, 0, len(ab) - 2)
        have = np.unique(ib)
        self.a = 0.5 * (ab[have] + ab[have + 1])
        self.lo = np.array([pf[ib == i].min() for i in have])
        self.hi = np.array([pf[ib == i].max() for i in have])
        self.rt = np.array([np.median(r[ib == i]) for i in have])
        self.k, self.c0, self.b0, self.pitch = k, c0, b0, pitch
        self.sp, self.fr = sp, fr
        self.a_le, self.a_te = float(a.min()), float(a.max())
        self.r_tip = float(np.median(self.rt))

    def theta_mid(self, a, b=0):
        return np.interp(a, self.a, 0.5 * (self.lo + self.hi)) + self.k * a + self.c0 + (self.b0 + b) * self.pitch

    def sides(self, b=0):
        """The two sides of the tip of blade b (0: this one): (a, theta_low, theta_high)."""
        off = self.k * self.a + self.c0 + (self.b0 + b) * self.pitch
        return self.a, self.lo + off, self.hi + off

    def gap(self, a):
        return self.sp.casing(a) - np.interp(a, self.a, self.rt)


def _cell_tree(F):
    with F.lock:
        if getattr(F, '_tree', None) is None:
            from scipy.spatial import cKDTree
            F._tree = cKDTree(F.md.m.cCentre)
        return F._tree


def tip_paths(F, count=90, heights=(0.4, 0.7), start=0.02, end=0.9, step=2e-4, downstream=0.02, steps=None):
    """Paths of the flow that crosses the tip of one blade, followed in the rotating frame (the relative velocity of
    the nearest cell, second-order steps of `step` m) from points in the gap: count in all, at the given fractions of
    the gap height, spread from `start` to `end` of the axial chord. -> dict: paths (steps x count x 3: a, r,
    theta unwrapped), frac (start position, share of the axial chord), tip (TipGeometry)."""
    if not F.fr.rotating:
        raise TurboError('the leakage paths are computed in the rotating frame: this case has no rotation')
    if not F.has('U'):
        raise TurboError('no velocity field U in this time')
    tg = TipGeometry(F)
    fr, md = F.fr, F.md
    C = md.m.cCentre
    e_r, e_t = fr.basis(C)
    W = F.get('Wvec')
    Wcyl = np.stack([W @ fr.e_a, np.einsum('ij,ij->i', W, e_r), np.einsum('ij,ij->i', W, e_t)], 1)     # a, r, theta
    tree = _cell_tree(F)
    _, _, tcell = fr.coords(C[::max(1, len(C) // 200000)])
    tmin = float(tcell.min())
    sector = fr.sector
    hub_c = tg.sp

    def vel(P):
        th = (P[:, 2] - tmin) % sector + tmin
        X = fr.origin + P[:, 0:1] * fr.e_a + P[:, 1:2] * (np.cos(th)[:, None] * fr.e1 + np.sin(th)[:, None] * fr.e2)
        return Wcyl[tree.query(X)[1]]
    npos = max(2, int(round(count / max(1, len(heights)))))
    fr_ = np.linspace(start, end, npos)
    a_s = tg.a_le + fr_ * (tg.a_te - tg.a_le)
    seeds, frac = [], []
    for h in heights:
        seeds.append(np.stack([a_s, np.interp(a_s, tg.a, tg.rt) + h * tg.gap(a_s), tg.theta_mid(a_s)], 1))
        frac.append(fr_)
    P = np.concatenate(seeds)
    frac = np.concatenate(frac)
    chord = tg.a_te - tg.a_le
    nsteps = int(steps or max(200, min(3000, round((chord + downstream + 0.6 * chord) / step * 1.6))))
    alive = np.ones(len(P), bool)
    out = [P.copy()]

    def d(Q):
        w = vel(Q)
        sp_ = np.linalg.norm(w, axis=1)[:, None] + 1e-9
        dd = w / sp_ * step
        dd[:, 2] /= Q[:, 1]
        return dd
    for _ in range(nsteps):
        d1 = d(P)
        d2 = d(P + 0.5 * d1)
        P = P + d2 * alive[:, None]
        P[:, 1] = np.minimum(P[:, 1], hub_c.casing(P[:, 0]) - 2e-5)
        alive &= (P[:, 0] < tg.a_te + downstream) & (P[:, 0] > tg.a_le - downstream) & (P[:, 1] > hub_c.hub(P[:, 0]))
        out.append(P.copy())
        if not alive.any():
            break
    return {'paths': np.array(out), 'frac': frac, 'tip': tg}


def _xyz(fr, P):
    """Machine coordinates (a, r, theta) -> x, y, z."""
    return fr.origin + P[..., 0:1] * fr.e_a + P[..., 1:2] * (np.cos(P[..., 2:3]) * fr.e1 + np.sin(P[..., 2:3]) * fr.e2)


def tip_paths_lines(case, time=None, count=90, setup_overrides=None):
    """The leakage paths as line segments for the Results tab's 3D view (fields.line_payload), each point carrying
    where its path starts (% of the axial chord)."""
    import fields
    F = flow_of(case, time, setup_overrides)
    tp = tip_paths(F, count=int(count or 90))
    paths, frac = tp['paths'], tp['frac']
    nst, npath, _ = paths.shape
    # drop the frozen tail of a path that stopped (repeated points)
    pts, segs, vals = [], [], []
    base = 0
    for j in range(npath):
        Pj = paths[:, j, :]
        moved = np.any(np.abs(np.diff(Pj, axis=0)) > 0, axis=1)
        last = int(np.nonzero(moved)[0].max()) + 2 if moved.any() else 1
        Pj = Pj[:last]
        pts.append(_xyz(F.fr, Pj))
        vals.append(np.full(len(Pj), 100.0 * frac[j]))
        if len(Pj) > 1:
            i = np.arange(len(Pj) - 1) + base
            segs.append(np.stack([i, i + 1], 1))
        base += len(Pj)
    X = np.concatenate(pts)
    out = fields.line_payload(X.astype(np.float32), np.concatenate(segs) if segs else np.zeros((0, 2), int), np.concatenate(vals))
    out['label'] = 'starting position in the tip gap (% of axial chord)'
    out['range'] = [0.0, 100.0]
    return out


def tip_leakage(case, opts=None):
    """Paths of the flow that crosses a blade tip seen from the casing (axial position against the circumferential
    position at the tip radius, rotating frame), coloured by where they start in the gap, with the mean path of the
    flow from the front of the tip and its angle from the blade, and reference angles. opts: time, count (paths, 90),
    vortexChord (the share of the axial chord whose paths make the mean path, 0.12), fit ([from, to] share of the
    chord where the angle is fitted, [0.1, 0.5]), references ([[angle, label], ...]), passages, dpi, title, setup."""
    opts = dict(opts or {})
    F = flow_of(case, opts.get('time'), opts.get('setup'))
    tp = tip_paths(F, count=int(opts.get('count') or 90))
    paths, frac, tg = tp['paths'], tp['frac'], tp['tip']
    L, lunit = _length_unit(float(np.max(tg.sp.cr)))
    RT = tg.r_tip
    th_le = float(tg.theta_mid(np.array([tg.a_le]))[0])
    sgn = -_rotation_sign(F.fr)            # (up in the picture: against the way the blades move)

    def xy(a, th):
        return a * L, sgn * RT * (th - th_le) * L
    le = np.array(xy(tg.a_le, th_le))
    te = np.array(xy(tg.a_te, float(tg.theta_mid(np.array([tg.a_te]))[0])))
    chord = float(np.linalg.norm(te - le))
    ec = (te - le) / chord
    en = np.array([-ec[1], ec[0]])
    plt = _plt()
    cm = plt.get_cmap(opts.get('cmap') or 'plasma')
    first = float(opts.get('vortexChord') or 0.12)
    fit = opts.get('fit') or [0.1, 0.5]
    kk = frac < first
    if not kk.any():
        kk = frac <= frac.min()
    x, y = xy(paths[:, kk, 0], paths[:, kk, 2])
    x, y = x.mean(1), y.mean(1)
    s_ = (x - le[0]) * ec[0] + (y - le[1]) * ec[1]
    n_ = (x - le[0]) * en[0] + (y - le[1]) * en[1]
    far = s_ > 0.2 * chord
    side = float(np.sign(np.nanmean(n_[far]))) if far.any() else 1.0
    side = side or 1.0
    g = (s_ > float(fit[0]) * chord) & (s_ < float(fit[1]) * chord)
    ang = float(np.degrees(np.arctan(np.sum(s_[g] * np.abs(n_[g])) / np.sum(s_[g] ** 2)))) if g.sum() > 5 else float('nan')
    pm = RT * tg.pitch * L
    box = [le[0] - 12e-3 * L, te[0] + 22e-3 * L,
           min(le[1], te[1]) - (0.6 if side < 0 else 0.4) * pm, max(le[1], te[1]) + (0.4 if side < 0 else 0.9) * pm]
    bw, bh = box[1] - box[0], box[3] - box[2]
    width = float(opts.get('width') or 8.5)
    fig, ax = plt.subplots(figsize=(width, min(14.0, (width - 1.6) * bh / bw + 1.3)), constrained_layout=True)
    for b in range(-3, 4):
        aa, lo_, hi_ = tg.sides(b)
        for arr in (lo_, hi_):
            ax.plot(*xy(aa, arr), color='k', lw=1.0)
    for j in range(paths.shape[1]):
        xa, ya = xy(paths[:, j, 0], paths[:, j, 2])
        ax.plot(xa, ya, color=cm(float(frac[j])), lw=0.7, alpha=0.85)
    ax.plot(x, y, color='k', lw=2.2, label='mean path of the flow leaving the first %g %% of the axial chord: %.1f° from the blade' % (round(100 * first, 1), ang))
    Ls = np.array([0, 0.6 * chord])
    styles = ['--', ':', '-.']
    for i, ref in enumerate(opts.get('references') or []):
        try:
            a_, lab = float(ref[0]), str(ref[1]) if len(ref) > 1 else '%g°' % float(ref[0])
        except (TypeError, ValueError, IndexError):
            continue
        ax.plot(le[0] + Ls * ec[0] + side * Ls * math.tan(math.radians(a_)) * en[0],
                le[1] + Ls * ec[1] + side * Ls * math.tan(math.radians(a_)) * en[1], styles[i % 3], color='#d95f02', lw=1.8, label=lab)
    ax.set_xlim(box[0], box[1])
    ax.set_ylim(box[2], box[3])
    ax.set_aspect('equal')
    ax.set_xlabel('axial position (%s)' % lunit)
    ax.set_ylabel('circumferential position at the tip radius (%s)' % lunit)
    title = opts.get('title')
    if title is None:
        title = 'Tip leakage: flow paths across the blade tip (viewed from the casing, rotating frame)\n%s' % _time_text(F)
    if title:
        ax.set_title(title, fontsize=10.5)
    ax.legend(loc='lower center' if side > 0 else 'upper center', fontsize=8, framealpha=0.95)
    sm = plt.cm.ScalarMappable(cmap=cm, norm=plt.Normalize(0, 100))
    fig.colorbar(sm, ax=ax, shrink=0.6, pad=0.015, label='starting position in the tip gap (% of axial chord)')
    gap = tg.gap(tg.a)
    out = {'png': _png(fig, int(opts.get('dpi') or 170)), 'angle': ang, 'chord': chord, 'chordUnit': lunit, 'side': side,
           'paths': int(paths.shape[1]), 'steps': int(paths.shape[0]), 'time': F.time,
           'leadingEdge': tg.a_le, 'trailingEdge': tg.a_te, 'tipRadius': RT,
           'gap': {'min': float(gap.min()), 'median': float(np.median(gap)), 'max': float(gap.max())}}
    buf = io.StringIO()
    wr = csv.writer(buf)
    wr.writerow(['path', 'start_share_of_axial_chord', 'step', 'a_m', 'r_m', 'theta_rad'])
    for j in range(paths.shape[1]):
        for i_ in range(0, paths.shape[0], 5):
            wr.writerow([j, '%.4f' % frac[j], i_, '%.6g' % paths[i_, j, 0], '%.6g' % paths[i_, j, 1], '%.6g' % paths[i_, j, 2]])
    out['csv'] = buf.getvalue()
    return out


# ------------------------------------------------- planes across the axis --
def planes(case, opts=None):
    """A quantity on planes across the axis (constant axial position), seen from upstream: circumferential position
    against radius, the sector repeated. opts: time, stations [a, ...] (m), labels [...], quantity (default 'loss'),
    sectors (copies of the sector, 1), range, levels, cmap, dpi, title, setup."""
    opts = dict(opts or {})
    F = flow_of(case, opts.get('time'), opts.get('setup'))
    s, fr, md = F.s, F.fr, F.md
    cat = {c['id']: c for c in F.catalog()}
    q = opts.get('quantity') or ('loss' if 'loss' in cat else 'p')
    if q not in cat:
        raise TurboError('quantity %s is not available here' % q)
    st = [float(x) for x in (opts.get('stations') or [])][:4]
    if not st:
        stn = performance_stations(F)
        st = [stn[k]['axial'] for k in ('inflow', 'outflow') if k in stn]
    if not st:
        raise TurboError('give the axial positions of the planes')
    labels = list(opts.get('labels') or [])
    label, unit = F.label(q)
    k_, unit_s = _scale_of(q, unit)
    cv = F.get(q) * k_
    pv = md.to_points(cv)
    a_pts, _, _ = fr.coords(md.m.P)
    sp = span_of(md, s)
    L, lunit = _length_unit(float(np.max(sp.cr)))
    _, _, tall = fr.coords(md.m.P[::max(1, len(md.m.P) // 50000)])
    tc = _theta_centre(tall)
    copies = max(1, min(int(opts.get('sectors') or 1), 36))
    ks = [i - (copies - 1) / 2.0 for i in range(copies)]
    cuts, allv = [], []
    for z in st:
        cut = Cut(md, a_pts, z)
        v = cut.values(pv, cv)
        cuts.append((z, cut, v))
        allv.append(v)
    allv = np.concatenate(allv)
    rng = opts.get('range')
    if rng and len(rng) == 2 and float(rng[1]) > float(rng[0]):
        lo, hi = float(rng[0]), float(rng[1])
    else:
        lo, hi = np.percentile(allv[np.isfinite(allv)], [1, 99])
    plt = _plt()
    from matplotlib.tri import Triangulation
    from matplotlib.colors import Normalize
    from matplotlib.collections import LineCollection
    npan = len(cuts)
    width = float(opts.get('width') or 5.0 * npan + 1.2)
    fig, axs = plt.subplots(1, npan, figsize=(width, 4.6 if copies == 1 else 5.4), constrained_layout=True, squeeze=False)
    cmap = opts.get('cmap') or ('magma_r' if q == 'loss' else CMAPS.get(q, 'viridis'))
    pc = None
    walls = s.get('walls') or (s['blades'] + s['hub'] + s['casing'])
    for i, (ax, (z, cut, v)) in enumerate(zip(axs[0], cuts)):
        P3 = cut.points()
        _, r, t = fr.coords(P3)
        ax.set_facecolor(BLADE_FILL)
        _, rx, tx = fr.coords(cut.X)
        wl = cut.on_patches(walls)
        for kc in ks:
            tt = np.arctan2(np.sin(t - tc), np.cos(t - tc)) + kc * fr.sector
            X2 = np.stack([-r * np.sin(tt) * L, r * np.cos(tt) * L], 1)
            pc = ax.tripcolor(Triangulation(X2[:, 0], X2[:, 1], cut.tri), v, shading='gouraud', cmap=cmap, norm=Normalize(lo, hi), rasterized=True)
            ttx = np.arctan2(np.sin(tx - tc), np.cos(tx - tc)) + kc * fr.sector
            Xw = np.stack([-rx * np.sin(ttx) * L, rx * np.cos(ttx) * L], 1)
            ax.add_collection(LineCollection(Xw[cut.segs[wl]], colors='k', linewidths=0.6))
        ax.set_aspect('equal')
        ax.autoscale_view()
        ax.set_title(labels[i] if i < len(labels) and labels[i] else 'axial position %.4g %s' % (z * L, lunit), fontsize=10)
        ax.set_xlabel('circumferential position (%s)' % lunit)
    axs[0][0].set_ylabel('radius (%s)' % lunit)
    fig.colorbar(pc, ax=list(axs[0]), shrink=0.85, pad=0.01, label='%s (%s)' % (label, unit_s) if unit_s and unit_s != '-' else label)
    title = opts.get('title')
    if title is None:
        title = '%s on axial planes, viewed from upstream; %s' % (label, _time_text(F))
    if title:
        fig.suptitle(title, fontsize=11)
    buf = io.StringIO()
    wr = csv.writer(buf)
    wr.writerow(['a_m', 'x_m', 'y_m', 'z_m', '%s_%s' % (q, unit_s or '-')])
    for z, cut, v in cuts:
        P3 = cut.points()
        for j in range(len(P3)):
            wr.writerow(['%.6g' % z] + ['%.6g' % c for c in P3[j]] + ['%.6g' % v[j]])
    return {'png': _png(fig, int(opts.get('dpi') or 160)), 'csv': buf.getvalue(), 'stations': st, 'quantity': q,
            'range': [float(lo), float(hi)], 'time': F.time}


# ------------------------------------- quantities on the Results tab's 3D layers --
def layer(case, time, kind, q, origin=None, normal=None, patches=None, setup_overrides=None):
    """A quantity of these views (relative Mach number, relative total pressure, loss, ...) on a plane cut or on
    patches, as the Results tab's 3D layers take them (fields.py payloads: triangles with a value per point)."""
    import fields
    F = flow_of(case, time, setup_overrides)
    if q not in {c['id'] for c in F.catalog()}:
        raise TurboError('quantity %s is not available here' % q)
    md, m = F.md, F.md.m
    cv = F.get(q)
    pv = md.to_points(cv)
    if kind == 'slice':
        n = _unit(normal)
        cut = Cut(md, (m.P - np.asarray(origin, float)) @ n, 0.0)
        P3, v, tri = cut.points(), cut.values(pv, cv), cut.tri
        parts = [(P3, v, tri, 'slice')]
    elif kind == 'patches':
        parts = []
        for qp in m.patches:
            if qp['name'] not in (patches or []) or qp['n'] == 0:
                continue
            fs = np.arange(qp['start'], qp['start'] + qp['n'])
            sizes = np.diff(m.fOff)[fs]
            starts = m.fOff[fs]
            tris = []
            for kk in range(1, int(sizes.max()) - 1):
                ok = sizes > kk + 1
                tris.append(np.stack([m.fIdx[starts[ok]], m.fIdx[starts[ok] + kk], m.fIdx[starts[ok] + kk + 1]], 1))
            T = np.concatenate(tris)
            used, inv = np.unique(T, return_inverse=True)
            parts.append((m.P[used], pv[used], inv.reshape(-1, 3), qp['name']))
    else:
        raise TurboError('a turbomachinery quantity is shown on a plane cut or on patches')
    out = []
    for P3, v, tri, name in parts:
        fin = v[np.isfinite(v)]
        out.append({'kind': 'tri', 'positions': fields.b64(P3, np.float32), 'index': fields.b64(tri, np.uint32),
                    'scalars': fields.b64(np.nan_to_num(v), np.float32), 'n': int(len(tri)),
                    'range': [float(fin.min()), float(fin.max())] if len(fin) else None,
                    'bounds': [P3.min(0).tolist(), P3.max(0).tolist()], 'name': name})
    return out


# ------------------------------------------------- for the GUI and the assistant --
VIEWS = {'b2b': blade_to_blade, 'meridional': meridional, 'profiles': profiles, 'performance': performance,
         'speedline': speedline, 'section': section, 'tipleakage': tip_leakage, 'planes': planes}
PICTURES = 'pictures'


def safe_name(name, default='picture'):
    n = re.sub(r'[^A-Za-z0-9_.-]', '_', str(name or '').strip())[:100].lstrip('.')
    n = re.sub(r'\.(png|csv|json)$', '', n, flags=re.I)
    return n or default


def save_files(case, name, png=None, text=None, ext='csv'):
    """Write a picture (and its numbers) into <case>/pictures/<name>.png (.csv). -> {'png': path, 'csv': path}"""
    folder = Path(case) / PICTURES
    folder.mkdir(parents=True, exist_ok=True)
    name = safe_name(name)
    out = {}
    if png is not None:
        if not png.startswith(b'\x89PNG\r\n\x1a\n'):
            raise TurboError('not a PNG image')
        (folder / (name + '.png')).write_bytes(png)
        out['png'] = str(folder / (name + '.png'))
    if text is not None:
        (folder / ('%s.%s' % (name, ext))).write_text(text)
        out[ext] = str(folder / ('%s.%s' % (name, ext)))
    return out


def read_views(case):
    """The named camera views kept with the case (<case>/pictures/views.json): {name: {position, target, up, fov}}."""
    f = Path(case) / PICTURES / 'views.json'
    try:
        return json.loads(f.read_text()) if f.exists() else {}
    except ValueError:
        return {}


def save_view(case, name, camera=None, remove=False):
    """Keep (or with remove=True forget) a named camera view of the case. camera: {position, target, up: [x,y,z],
    fov, orthographic}. -> all views"""
    name = re.sub(r'[\x00-\x1f"\\<>]', '', str(name or '')).strip()[:60]
    if not name:
        raise TurboError('give the view a name')
    views = read_views(case)
    if remove:
        views.pop(name, None)
    else:
        cam = camera or {}
        try:
            v = {k: [float(x) for x in cam[k]][:3] for k in ('position', 'target', 'up') if cam.get(k) is not None}
            if cam.get('fov') is not None:
                v['fov'] = float(cam['fov'])
        except (TypeError, ValueError) as e:
            raise TurboError('a camera is position, target and up, three numbers each') from e
        if len(v.get('position', ())) != 3 or len(v.get('target', ())) != 3:
            raise TurboError('a camera needs at least position and target, three numbers each')
        if cam.get('orthographic'):
            v['orthographic'] = True
        views[name] = v
    f = Path(case) / PICTURES / 'views.json'
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(json.dumps(views, indent=1) + '\n')
    return views


def run_view(case, view, opts=None, save=None, join=None):
    """One of the views as JSON for the GUI or the assistant: the PNG as base64 ('png'), the numbers ('csv'), and
    what was drawn; with save=<name> also written into <case>/pictures/. join(time): makes a time that is still
    split over processor folders readable (the Results tab's reconstructPar)."""
    if view not in VIEWS:
        raise TurboError('view must be one of %s' % ', '.join(VIEWS))
    opts = dict(opts or {})
    if view != 'speedline':
        import fields
        times, split = fields.all_times(case)
        t = opts.get('time')
        if t in split and join:
            join(t)
        elif t is None:
            joined = [x for x in times if x not in split]
            if not joined and split and join:
                t = max(split, key=float)
                join(t)
                opts['time'] = t
    if view == 'speedline' and join:
        opts['_join'] = join                     # (recompute: a point's time still split over processor folders)
    if isinstance(opts.get('title'), str):
        opts['title'] = opts['title'].replace('\\n', '\n')     # (a line break typed as \n in a form)
    out = VIEWS[view](case, opts)
    if save:
        if view == 'performance':
            out['saved'] = save_files(case, save, text=json.dumps(out, indent=1, default=_jsonable), ext='json')
        else:
            out['saved'] = save_files(case, save, out.get('png'), out.get('csv'))
    if isinstance(out.get('png'), bytes):
        out['png'] = base64.b64encode(out['png']).decode()
    return json.loads(json.dumps(out, default=_jsonable))


def quantities(case, time=None):
    F = flow_of(case, time)
    return {'time': F.time, 'quantities': F.catalog(), 'times': time_dirs(case)}


# ------------------------------------------------------------------ CLI --
def _write_outputs(out, args):
    if getattr(args, 'out', None) and out.get('png'):
        Path(args.out).write_bytes(out['png'])
    if getattr(args, 'csv', None) and out.get('csv'):
        Path(args.csv).write_text(out['csv'])
    shown = {k: v for k, v in out.items() if k not in ('png', 'csv')}
    if args.out:
        shown['png'] = args.out
    return shown


def bashrc_default():
    for b in (REPO / 'build-of14', REPO / 'build'):
        f = b / 'openfoam_bashrc'
        if f.exists():
            return f.read_text().strip()
    return '/opt/openfoam13/etc/bashrc'


def _join_if_split(case, time):
    import fields
    if time is None:
        times, split = fields.all_times(case)
        joined = [t for t in times if t not in split]
        if not joined or (split and float(max(split, key=float)) > float(joined[-1])):
            time = max(split, key=float) if split else None
    if time is not None and time not in fields.time_dirs(case):
        times, split = fields.all_times(case)
        if time in split:
            fields.join_time(case, time, bashrc_default())
    return time


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    sub = ap.add_subparsers(dest='cmd', required=True)

    def common(p, picture=True):
        p.add_argument('case')
        p.add_argument('--time')
        p.add_argument('--json', action='store_true')
        if picture:
            p.add_argument('--out', help='PNG file to write')
            p.add_argument('--csv', help='CSV file to write')
            p.add_argument('--dpi', type=int, default=150)
            p.add_argument('--title')
        return p
    common(sub.add_parser('setup', help='the detected and saved turbomachinery setup'), False)
    common(sub.add_parser('quantities', help='the quantities of a time'), False)
    p = common(sub.add_parser('b2b', help='blade-to-blade view'))
    p.add_argument('--span', type=float, nargs='+', default=[0.5])
    p.add_argument('--quantity')
    p.add_argument('--passages', type=int, default=3)
    p.add_argument('--levels', type=float, default=0, help='number of contour lines (or with --step, none)')
    p.add_argument('--step', type=float, help='contour line every STEP')
    p.add_argument('--edges', action='store_true')
    p.add_argument('--range', type=float, nargs=2)
    p.add_argument('--xaxis', choices=('a', 'm'), default='a')
    p.add_argument('--xrange', type=float, nargs=2)
    p = common(sub.add_parser('meridional', help='pitch-averaged meridional view'))
    p.add_argument('--quantity', nargs='+')
    p.add_argument('--weight', choices=('area', 'mass'), default='area')
    p.add_argument('--levels', type=int, default=0)
    p = common(sub.add_parser('profiles', help='radial profiles at an axial station'))
    p.add_argument('--station', type=float)
    p.add_argument('--slab', type=float)
    p.add_argument('--bins', type=int)
    p.add_argument('--reference')
    p.add_argument('--inflow', type=float)
    p = common(sub.add_parser('performance', help='mass flow, pressure and temperature ratio, efficiency'), False)
    p.add_argument('--inflow', type=float, help='axial position of the inflow station (m)')
    p.add_argument('--outflow', type=float, help='axial position of the outflow station (m)')
    p.add_argument('--slab', type=float, help='slab thickness (m)')
    p = common(sub.add_parser('speedline', help='speed line of the recorded operating points'))
    p.add_argument('--rows')
    p.add_argument('--reference')
    args = ap.parse_args(argv)
    case = Path(args.case).resolve()
    try:
        if args.cmd == 'setup':
            out = setup(case)
        elif args.cmd == 'speedline':
            out = _write_outputs(speedline(case, {'rows': args.rows, 'reference': args.reference, 'dpi': args.dpi, 'title': args.title}), args)
        else:
            time = _join_if_split(case, args.time)
            if args.cmd == 'quantities':
                F = flow_of(case, time)
                out = {'time': F.time, 'quantities': F.catalog(), 'times': time_dirs(case)}
            elif args.cmd == 'performance':
                out = performance(case, {'time': time, 'inflow': args.inflow, 'outflow': args.outflow, 'slab': args.slab})
            elif args.cmd == 'b2b':
                levels = {'step': args.step} if args.step else int(args.levels)
                out = _write_outputs(blade_to_blade(case, {'time': time, 'spans': args.span, 'quantity': args.quantity, 'passages': args.passages,
                                                           'levels': levels, 'edges': args.edges, 'range': args.range, 'xaxis': args.xaxis,
                                                           'xrange': args.xrange, 'dpi': args.dpi, 'title': args.title}), args)
            elif args.cmd == 'meridional':
                out = _write_outputs(meridional(case, {'time': time, 'quantities': args.quantity, 'weight': args.weight, 'levels': args.levels,
                                                       'dpi': args.dpi, 'title': args.title}), args)
            elif args.cmd == 'profiles':
                out = _write_outputs(profiles(case, {'time': time, 'station': args.station, 'slab': args.slab, 'bins': args.bins,
                                                     'reference': args.reference, 'inflow': args.inflow, 'dpi': args.dpi, 'title': args.title}), args)
    except TurboError as e:
        if getattr(args, 'json', False):
            print(json.dumps({'error': str(e)}))
        else:
            print('error: %s' % e, file=sys.stderr)
        return 1
    if getattr(args, 'json', False) or args.cmd in ('setup', 'quantities', 'performance'):
        print(json.dumps(out, default=_jsonable, indent=None if args.cmd == 'performance' else 1))
    else:
        print(json.dumps(out, default=_jsonable, indent=1))
    return 0


def _jsonable(o):
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, bytes):
        return base64.b64encode(o).decode()
    return str(o)


if __name__ == '__main__':
    sys.exit(main())
