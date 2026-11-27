#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Results of an OpenFOAM case as drawable surfaces: patches, slices, iso-surfaces, streamlines,
vector arrows, each carrying one scalar per point; plus area-weighted reports per patch.

    info(case, model)                               times, fields, patches, bounds
    patches(case, time, field, names, model)        boundary surfaces
    slice(case, time, field, origin, normal, model) plane cut
    iso(case, time, of, value, field, model)        iso-surface of one field, coloured by another
    streamlines(case, time, field, seed, model)     lines along the velocity
    vectors(case, time, field, origin, normal, n, model)   arrows on a plane
    report(case, time, field, names, model)         min / max / area-weighted mean per patch
    along_line(case, time, fields, p0, p1, n, model)  values along a straight line (XY plot)

Fields are named by id: a scalar by its name (p, T, k, ...), a vector by name (magnitude) or
name:x / name:y / name:z. Derived ids: pTotal, Ma, Cp, rho. Pressure is always given in Pa
(an incompressible solver stores p / density). Q, Lambda2, vorticity and wallShearStress are
computed by OpenFOAM on demand (ensure()) and written into the result folder like any field.

VTK reads the case (vtkOpenFOAMReader); values are smooth point values.
"""
import math
import os
import re
import shutil
import subprocess
import threading
from collections import OrderedDict
from pathlib import Path

import numpy as np

TIME_DIR = re.compile(r'^\d+(\.\d+)?([eE][+-]?\d+)?$')

LABELS = {
    'p': ('Pressure', 'Pa'), 'U': ('Velocity', 'm/s'), 'T': ('Temperature', 'K'), 'k': ('Turbulent kinetic energy', 'm2/s2'),
    'omega': ('Specific dissipation rate', '1/s'), 'epsilon': ('Dissipation rate', 'm2/s3'), 'nut': ('Eddy viscosity', 'm2/s'),
    'nuTilda': ('Modified eddy viscosity', 'm2/s'), 'alphat': ('Turbulent thermal diffusivity', 'kg/(m s)'),
    'yPlus': ('Wall y+', '-'), 'Q': ('Q criterion', '1/s2'), 'Lambda2': ('Lambda-2 criterion', '1/s2'),
    'vorticity': ('Vorticity', '1/s'), 'wallShearStress': ('Wall shear stress', 'Pa'),
    'pTotal': ('Total pressure', 'Pa'), 'Ma': ('Mach number', '-'), 'Cp': ('Pressure coefficient', '-'),
    'rho': ('Density', 'kg/m3'), 'p_rgh': ('Pressure less the hydrostatic part (p_rgh)', 'Pa'), 'thermo:mu': ('Dynamic viscosity', 'Pa s'), 'thermo:psi': ('Compressibility', 's2/m2'),
}
# fields OpenFOAM computes on request: function name, needs the solver's models
ON_DEMAND = {'Q': ('Q', False), 'Lambda2': ('Lambda2', False), 'vorticity': ('vorticity', False),
             'wallShearStress': ('wallShearStress', True), 'yPlus': ('yPlus', True)}


class PostError(Exception):
    pass


def time_dirs(case):
    case = Path(case)
    out = {}
    for d in case.iterdir():
        if d.is_dir() and TIME_DIR.match(d.name):
            out[float(d.name)] = d.name
    return [out[k] for k in sorted(out)]


def decomposed_times(case):
    p0 = Path(case) / 'processor0'
    if not p0.is_dir():
        return []
    out = {}
    for d in p0.iterdir():
        if d.is_dir() and TIME_DIR.match(d.name):
            out[float(d.name)] = d.name
    return [out[k] for k in sorted(out)]


def segments(case):
    """The earlier parts of a run whose mesh was made anew on the way (tools/solver/remesh.py continue): the
    folders before_<time>, each with its own mesh (constant/polyMesh) and the times saved on it, oldest first.
    -> [(the time it ended, folder)]"""
    out = []
    for d in Path(case).iterdir():
        m = re.match(r'before_(\S+)$', d.name)
        if m and d.is_dir() and (d / 'constant' / 'polyMesh').is_dir() and TIME_DIR.match(m.group(1)):
            out.append((float(m.group(1)), d))
    return sorted(out)


def segment_of(case, time):
    """The earlier part a saved time belongs to (its folder), or None: the time as it was computed, on the mesh it
    was computed on. A time saved at a new mesh is in two folders (computed on the old mesh, mapped onto the new):
    the old one is taken. Time 0 belongs to the first mesh."""
    segs = segments(case)
    if not segs:
        return None
    if float(time) == 0:
        return segs[0][1]
    for _, d in segs:
        if (d / time).is_dir():
            return d
    return None


def segment_view(case, time):
    """A folder VTK and OpenFOAM can read a time of an earlier part from (or None for a time of the case itself):
    <case>/.segments/<part>/, with that part's mesh, the case's other constant files and system, and the time."""
    case = Path(case)
    seg = segment_of(case, time)
    if seg is None:
        return None
    view = case / '.segments' / seg.name
    (view / 'constant').mkdir(parents=True, exist_ok=True)
    if not (view / 'system').exists():
        os.symlink(os.path.join('..', '..', 'system'), view / 'system')
    if not (view / 'constant' / 'polyMesh').exists():
        os.symlink(os.path.join('..', '..', '..', seg.name, 'constant', 'polyMesh'), view / 'constant' / 'polyMesh')
    for f in (case / 'constant').iterdir():
        if f.name not in ('polyMesh', 'meshes') and not (view / 'constant' / f.name).exists():
            os.symlink(os.path.join('..', '..', '..', 'constant', f.name), view / 'constant' / f.name)
    src = os.path.join('..', '..', seg.name, time) if (seg / time).is_dir() else os.path.join('..', '..', time)
    if not (view / time).exists():
        os.symlink(src, view / time)
    return view


def all_times(case):
    """Saved times: joined ones, and those still split over processor folders; and those of the earlier parts of a
    run whose mesh was made anew on the way (read on their own mesh, see segment_view)."""
    joined = time_dirs(case)
    have = {float(t) for t in joined}
    extra = [t for t in decomposed_times(case) if float(t) not in have]
    earlier = []
    for _, d in segments(case):
        for t in time_dirs(d):
            if float(t) not in have and float(t) not in {float(x) for x in earlier}:
                earlier.append(t)
    times = sorted(set(joined) | set(extra) | set(earlier), key=float)
    return times, set(extra)


def run_foam(case, bashrc, command, log):
    cmd = 'source "%s" >/dev/null 2>&1; cd "%s" && %s > "%s" 2>&1' % (bashrc, case, command, log)
    r = subprocess.run(['bash', '-c', cmd])
    if r.returncode != 0:
        tail = Path(case, log).read_text(errors='replace').splitlines()[-5:] if Path(case, log).exists() else []
        raise PostError('%s failed: %s' % (command.split()[0], ' | '.join(tail)))


_foam_lock = threading.Lock()


def join_time(case, time, bashrc):
    """Join one saved time of a parallel run (reconstructPar) so it can be read."""
    with _foam_lock:
        if time in time_dirs(case):
            return
        run_foam(case, bashrc, 'reconstructPar -time %s' % time, 'log.reconstructPar.view')


def fluid_region_of(case):
    """The fluid's region name when the fluid runs as a named region (constant/<name>/polyMesh a link to the case's
    own mesh: a case joined from parts with a wall that conducts heat), else None."""
    c = Path(case) / 'constant'
    if not c.is_dir():
        return None
    for d in c.iterdir():
        m = d / 'polyMesh'
        if d.is_dir() and m.is_symlink() and m.resolve() == (c / 'polyMesh').resolve():
            return d.name
    return None


def ensure(case, time, fields, bashrc, solver):
    """Have OpenFOAM compute the on-demand fields that are not in the result folder yet."""
    top = Path(case)
    case = segment_view(top, time) or top              # (a time of an earlier part: computed on its own mesh)
    fr = fluid_region_of(top)
    at = case / time / fr if fr else case / time                # (a named fluid region keeps its fields in <time>/<region>)
    region = ' -region %s' % fr if fr else ''
    need = [f for f in fields if f in ON_DEMAND and not (at / f).exists()]
    if not need:
        return []
    with _foam_lock:
        need = [f for f in need if not (at / f).exists()]
        plain = [ON_DEMAND[f][0] for f in need if not ON_DEMAND[f][1]]
        model = [ON_DEMAND[f][0] for f in need if ON_DEMAND[f][1]]
        if plain:
            run_foam(case, bashrc, 'foamPostProcess%s -funcs "(%s)" -time %s' % (region, ' '.join(plain), time), 'log.fields')
        for f in model:
            run_foam(case, bashrc, 'foamPostProcess%s -solver %s -func %s -time %s' % (region, solver, f, time), 'log.fields')
    _DATA.drop(top)
    return need


# ------------------------------------------------- sliding-mesh cases: a view --
# A non-conformal couple (a sliding interface) is stored as patches without faces in polyMesh:
# its faces are made when the solver starts. The solver's fields still carry values on those
# patches, and VTK's reader then drops the whole field ("number of cells/points in mesh and field
# do not match": no velocity to look at). Such a case is read through a view: a folder of links to
# the case, in which the fields are copies without the entries of those patches.
_LIST_BYTES = {b'scalar': 8, b'vector': 24, b'sphericalTensor': 8, b'symmTensor': 48, b'tensor': 72, b'label': 4}
_BLOCK_TOKEN = re.compile(rb'\{|\}|List<(\w+)>\s*(\d+)\s*\(')


def coupled_patches(case):
    """Names of the patches of non-conformal couples (no faces in the stored mesh)."""
    f = Path(case) / 'constant' / 'polyMesh' / 'boundary'
    if not f.exists():
        return []
    text = f.read_text(errors='replace')
    if 'nonConformal' not in text:
        return []
    return [m.group(1) for m in re.finditer(r'([A-Za-z_][\w.+-]*)\s*\{([^{}]*)\}', text)
            if re.search(r'\btype\s+nonConformal\w*\s*;', m.group(2))]


def patch_entry_spans(raw):
    """The boundaryField entries of a field file (bytes) as [(start, end, name)], in file order; None if the file
    is not a field with a boundaryField. Binary lists are stepped over by their size."""
    binary = re.search(rb'format\s+binary', raw[:1000]) is not None

    def after_list(m):
        if not binary:
            return m.end()
        size = _LIST_BYTES.get(m.group(1))
        if size is None:
            raise ValueError('list of %s' % m.group(1).decode())
        return m.end() + int(m.group(2)) * size

    i = raw.find(b'internalField')
    if i < 0:
        return None
    m = re.compile(rb'internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\(').match(raw, i)
    if m:
        i = after_list(m)
    b = raw.find(b'boundaryField', i)
    if b < 0:
        return None
    i = raw.find(b'{', b) + 1
    spans = []
    entry = re.compile(rb'\s*([^\s{}]+)\s*\{')
    while True:
        m = entry.match(raw, i)
        if not m:
            break                                   # the closing brace of boundaryField
        start, name, depth, j = m.start(), m.group(1).strip(b'"'), 1, m.end()
        while depth:
            t = _BLOCK_TOKEN.search(raw, j)
            if t is None:
                raise ValueError('unclosed entry %s' % name.decode(errors='replace'))
            if t.group(0) == b'{':
                depth += 1
                j = t.end()
            elif t.group(0) == b'}':
                depth -= 1
                j = t.end()
            else:
                j = after_list(t)
        spans.append((start, j, name))
        i = j
    return spans


def replace_patch_entries(raw, entries):
    """A field file (bytes) with the boundaryField entries of the patches in `entries` ({name: the entry's text,
    from its name to its closing brace}) put in place of the ones it has; the internal field and the other entries
    are kept byte for byte. -> (new bytes, names replaced). Patches the file does not have are left out."""
    spans = patch_entry_spans(raw) or []
    wanted = {n.encode(): t for n, t in entries.items()}
    out, at, done = [], 0, []
    for a, z, name in spans:
        if name not in wanted:
            continue
        out.append(raw[at:a])
        text = wanted[name]
        out.append(b'\n' + (text.encode() if isinstance(text, str) else text).strip(b'\n'))
        at = z
        done.append(name.decode())
    out.append(raw[at:])
    return b''.join(out), done


def strip_patch_entries(raw, names):
    """A field file in which the boundaryField entries of these patches hold no values (VTK wants an
    entry for every patch of the mesh, but not values for faces the mesh does not have); None if
    the file has none of them or is not a field with a boundaryField. Binary lists are stepped
    over by their size."""
    spans = patch_entry_spans(raw)
    if spans is None:
        return None
    wanted = {n.encode() for n in names}
    cuts = [s for s in spans if s[2] in wanted]
    if not cuts:
        return None
    out, at = [], 0
    for a, z, name in cuts:
        out.append(raw[at:a])
        out.append(b'\n    ' + name + b'\n    {\n        type            calculated;\n    }')
        at = z
    out.append(raw[at:])
    return b''.join(out)


def view_case(case, time):
    """The folder VTK reads for this time: the case itself, or for a case with a sliding interface a
    view of it (<case>/.view) whose fields hold no values on the coupling patches."""
    case = Path(case)
    names = coupled_patches(case)
    if not names:
        return case
    view = case / '.view'
    view.mkdir(exist_ok=True)
    for name in ('constant', 'system'):
        if (case / name).exists() and not (view / name).exists():
            os.symlink(os.path.join('..', name), view / name)
    src = case / time
    if not src.is_dir():
        return view
    stamp = '%d %d' % (max([src.stat().st_mtime_ns] + [f.stat().st_mtime_ns for f in src.iterdir()]), len(list(src.iterdir())))
    dst = view / time
    mark = dst / '.stamp'
    if not (mark.exists() and mark.read_text() == stamp):
        if dst.exists():
            shutil.rmtree(dst)
        dst.mkdir()
        for f in sorted(src.iterdir()):
            cleaned = None
            if f.is_file():
                raw = f.read_bytes()
                if b'nonConformal' in raw and b'boundaryField' in raw:
                    try:
                        cleaned = strip_patch_entries(raw, names)
                    except ValueError:
                        cleaned = None
            if cleaned is not None:
                (dst / f.name).write_bytes(cleaned)
            else:
                os.symlink(os.path.join('..', '..', time, f.name), dst / f.name)
        mark.write_text(stamp)
    return view


# ------------------------------------------------------------------ reading --
class Data:
    """One loaded time of one case: the volume grid and the patch surfaces, with point values."""

    def __init__(self, case, time):
        import vtk
        self.case, self.time = Path(case), time
        # (a case with a sliding interface is read through a view without the coupling patches' values; a time of an
        # earlier part of a run whose mesh was made anew on the way, through a view with that part's mesh)
        folder = segment_view(self.case, time) or view_case(self.case, time)
        foam = folder / (self.case.name + '.foam')
        if not foam.exists():
            foams = sorted(folder.glob('*.foam'))
            foam = foams[0] if foams else foam
            foam.touch()
        r = vtk.vtkOpenFOAMReader()
        r.SetFileName(str(foam))
        r.UpdateInformation()
        r.SetDecomposePolyhedra(0)
        r.CreateCellToPointOn()
        r.SetAddDimensionsToArrayNames(0)
        for i in range(r.GetNumberOfPatchArrays()):
            r.SetPatchArrayStatus(r.GetPatchArrayName(i), 1)
        for i in range(r.GetNumberOfCellArrays()):
            r.SetCellArrayStatus(r.GetCellArrayName(i), 1)
        r.UpdateTimeStep(float(time))
        r.Update()
        self.grid, self.patches = None, OrderedDict()
        # solid regions beside the fluid (conjugate heat transfer): their volume grids; their
        # patches are listed with the fluid's as "<region>:<patch>"
        self.regions = OrderedDict()
        c = self.case / 'constant'
        region_names = {d.name for d in c.iterdir() if (d / 'polyMesh' / 'boundary').exists()} if c.is_dir() else set()
        # the fluid run as a named region (a case joined from parts with a wall that conducts heat): constant/<it>/
        # polyMesh is a link to the case's own mesh; its region is the fluid, the unnamed one has no fields
        fluid = fluid_region_of(self.case)
        unnamed = {}

        def walk(block, path):
            if isinstance(block, vtk.vtkMultiBlockDataSet):
                for i in range(block.GetNumberOfBlocks()):
                    md = block.GetMetaData(i)
                    walk(block.GetBlock(i), path + [md.Get(vtk.vtkCompositeDataSet.NAME()) if md is not None else str(i)])
                return
            if block is None or not path:
                return
            region = path[0] if path[0] in region_names else None
            name = path[-1]
            if fluid and region is None:
                # the unnamed region of a case whose fluid is a named region: kept aside, used only if that is empty
                if name == 'internalMesh':
                    unnamed['grid'] = block
                elif block.GetNumberOfCells() > 0:
                    unnamed.setdefault('patches', OrderedDict())[name] = block
                return
            if region == fluid:
                region = None
            if name == 'internalMesh':
                if region:
                    self.regions[region] = block
                else:
                    self.grid = block
            elif block.GetNumberOfCells() > 0:
                if not isinstance(block, vtk.vtkPolyData):
                    g = vtk.vtkGeometryFilter()
                    g.SetInputData(block)
                    g.Update()
                    block = g.GetOutput()
                self.patches[(region + ':' + name) if region else name] = block

        walk(r.GetOutput(), [])
        if fluid and self.grid is None and unnamed.get('grid') is not None:
            self.grid = unnamed['grid']
        if self.grid is None:
            raise PostError('no volume mesh could be read for time %s' % time)
        self.lock = threading.Lock()

    def arrays(self):
        pd = self.grid.GetPointData()
        return {pd.GetArrayName(i): pd.GetArray(i).GetNumberOfComponents() for i in range(pd.GetNumberOfArrays())}

    def bounds(self):
        b = self.grid.GetBounds()
        return [[b[0], b[2], b[4]], [b[1], b[3], b[5]]]


class DataCache:
    def __init__(self, keep=2):
        self.keep, self.items, self.lock = keep, OrderedDict(), threading.Lock()

    def stamp(self, case, time):
        seg = segment_of(case, time)
        d = (seg if seg is not None else Path(case)) / time
        if not d.is_dir():
            d = Path(case) / time
        try:
            return (d.stat().st_mtime_ns, len(list(d.iterdir())))
        except OSError:
            return None

    def get(self, case, time):
        key = (str(case), time, self.stamp(case, time))
        with self.lock:
            if key in self.items:
                self.items.move_to_end(key)
                return self.items[key]
        d = Data(case, time)
        with self.lock:
            self.items[key] = d
            while len(self.items) > self.keep:
                self.items.popitem(last=False)
        return d

    def drop(self, case):
        with self.lock:
            for k in [k for k in self.items if k[0] == str(case)]:
                del self.items[k]


_DATA = DataCache()


# ------------------------------------------------------------------- fields --
class Physics:
    """What the conversion to physical quantities needs, from the solver setup (or defaults)."""

    def __init__(self, model=None, case=None):
        ph = (model or {}).get('physics', {})
        self.compressible = ph.get('flow') in ('compressible', 'supersonic')
        self.rho = float(ph.get('rho', 1.225))
        W, Cp = float(ph.get('molWeight', 28.96)), float(ph.get('Cp', 1005.0))
        self.R = 8314.462618 / W
        self.gamma = Cp / (Cp - self.R) if Cp > self.R else 1.4
        self.solver = 'fluid' if self.compressible else 'incompressibleFluid'
        # two fluids with a free surface: pressure and stresses in Pa already; fluid 1's density for the coefficients
        self.vof = ph.get('flow') == 'vof'
        if self.vof:
            self.rho = float(ph.get('rho1', 998.2))
            self.solver = 'incompressibleVoF'
        # reference state of the pressure coefficient
        self.Uref, self.Tref = 1.0, 288.15
        # a liquid with energy (constant density): pressure in Pa as for a gas, but a gauge level
        self.liquid = self.compressible and ph.get('densityLaw', 'perfectGas') == 'constant'
        self.pref = 101325.0 if self.compressible and not self.liquid else 0.0
        if model and case:
            import sys
            sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'solver'))
            import setup
            self.Uref = setup.Ctx(case, model).reference_speed()
            ini = model.get('initial', {})
            self.Tref = float(ini.get('T', 288.15))
            if self.compressible and not self.liquid and float(ini.get('p', 0)) > 0:
                self.pref = float(ini['p'])


def catalog(data, phys):
    """The fields that can be shown at this time: id, label, unit, kind."""
    arrays = data.arrays()
    out = []

    def add(fid, label, unit, group):
        out.append({'id': fid, 'label': label, 'unit': unit, 'group': group})

    def named(name):
        return LABELS.get(name, (name, ''))

    order = ['p', 'U', 'T'] + sorted(n for n in arrays if n not in ('p', 'U', 'T'))
    for name in order:
        if name not in arrays:
            continue
        label, unit = named(name)
        if name.startswith('alpha.') and name != 'alphat':
            label, unit = 'Phase fraction of %s (1: all %s)' % (name[6:], name[6:]), '-'
        if arrays[name] == 1:
            add(name, label, unit, 'solution')
        elif arrays[name] == 3:
            add(name, label + ' magnitude', unit, 'solution')
            for c in 'xyz':
                add('%s:%s' % (name, c), '%s %s' % (label, c), unit, 'solution')
    if 'p' in arrays and 'U' in arrays:
        add('pTotal', 'Total pressure', 'Pa', 'derived')
        add('Cp', 'Pressure coefficient', '-', 'derived')
    if phys.compressible and 'T' in arrays and 'U' in arrays:
        add('Ma', 'Mach number', '-', 'derived')
        if 'p' in arrays and 'rho' not in arrays:
            add('rho', 'Density', 'kg/m3', 'derived')
    for name in ON_DEMAND:
        if name not in arrays and 'U' in arrays:
            label, unit = named(name)
            if name in ('vorticity', 'wallShearStress'):
                add(name, label + ' magnitude', unit, 'computed on request')
            else:
                add(name, label, unit, 'computed on request')
    return out


def values(pd, fid, phys):
    """One number per point for a field id, from a vtkPointData."""
    from vtk.util.numpy_support import vtk_to_numpy

    def raw(name):
        a = pd.GetArray(name)
        if a is None:
            raise PostError('field %s is not in these results' % name)
        v = vtk_to_numpy(a).astype(np.float64)
        # an incompressible solver stores stresses divided by density
        return v * phys.rho if name == 'wallShearStress' and not phys.compressible and not phys.vof else v

    def speed():
        return np.linalg.norm(raw('U'), axis=1)

    def pressure():
        return raw('p') * (1.0 if phys.compressible or phys.vof else phys.rho)

    if ':' in fid:
        name, c = fid.split(':')
        return raw(name)[:, 'xyz'.index(c)]
    if fid == 'p':
        return pressure()
    if fid == 'Ma':
        return speed() / np.sqrt(np.maximum(phys.gamma * phys.R * raw('T'), 1e-30))
    if fid == 'rho' and pd.GetArray('rho') is None:
        return raw('p') / np.maximum(phys.R * raw('T'), 1e-30)
    if fid == 'pTotal':
        if phys.compressible and not phys.liquid:
            m2 = speed() ** 2 / np.maximum(phys.gamma * phys.R * raw('T'), 1e-30)
            g = phys.gamma
            return raw('p') * (1.0 + 0.5 * (g - 1.0) * m2) ** (g / (g - 1.0))
        if phys.vof and pd.GetArray('rho') is not None:
            return pressure() + 0.5 * raw('rho') * speed() ** 2        # the density of the mixture in each cell
        return pressure() + 0.5 * phys.rho * speed() ** 2
    if fid == 'Cp':
        if phys.compressible and not phys.liquid:
            rho_ref = phys.pref / (phys.R * phys.Tref)
        else:
            rho_ref = phys.rho
        return (pressure() - phys.pref) / max(0.5 * rho_ref * phys.Uref ** 2, 1e-30)
    a = raw(fid)
    return np.linalg.norm(a, axis=1) if a.ndim == 2 else a


def label_of(fid, cat):
    for c in cat:
        if c['id'] == fid:
            return c['label'], c['unit']
    return fid, ''


# ----------------------------------------------------------------- payloads --
def b64(a, dtype):
    import base64
    return base64.b64encode(np.ascontiguousarray(a, dtype=dtype).tobytes()).decode()


def tri_payload(pd_surface, fid, phys, outline=False):
    """Triangles of a vtkPolyData with one scalar per point."""
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy
    tri = vtk.vtkTriangleFilter()
    tri.SetInputData(pd_surface)
    tri.PassVertsOff()
    tri.PassLinesOff()
    tri.Update()
    t = tri.GetOutput()
    if t.GetNumberOfPoints() == 0 or t.GetNumberOfCells() == 0:
        return {'kind': 'tri', 'positions': '', 'index': '', 'scalars': '', 'n': 0, 'range': None}
    pts = vtk_to_numpy(t.GetPoints().GetData())
    conn = vtk_to_numpy(t.GetPolys().GetData()).reshape(-1, 4)[:, 1:]
    s = values(t.GetPointData(), fid, phys)
    finite = s[np.isfinite(s)]
    out = {'kind': 'tri', 'positions': b64(pts, np.float32), 'index': b64(conn, np.uint32), 'scalars': b64(np.nan_to_num(s), np.float32),
           'n': int(len(conn)), 'range': [float(finite.min()), float(finite.max())] if len(finite) else None,
           'bounds': [pts.min(0).tolist(), pts.max(0).tolist()]}
    if outline:
        fe = vtk.vtkFeatureEdges()
        fe.SetInputData(t)
        fe.BoundaryEdgesOn()
        fe.FeatureEdgesOn()
        fe.SetFeatureAngle(35)
        fe.NonManifoldEdgesOff()
        fe.ManifoldEdgesOff()
        fe.ColoringOff()
        fe.Update()
        e = fe.GetOutput()
        if e.GetNumberOfCells():
            out['edgePositions'] = b64(vtk_to_numpy(e.GetPoints().GetData()), np.float32)
            out['edges'] = b64(vtk_to_numpy(e.GetLines().GetData()).reshape(-1, 3)[:, 1:], np.uint32)
    return out


def line_payload(pts, segments, s):
    finite = s[np.isfinite(s)] if len(s) else s
    return {'kind': 'line', 'positions': b64(pts, np.float32), 'index': b64(segments, np.uint32), 'scalars': b64(np.nan_to_num(s), np.float32),
            'n': int(len(segments)), 'range': [float(finite.min()), float(finite.max())] if len(finite) else None,
            'bounds': [pts.min(0).tolist(), pts.max(0).tolist()] if len(pts) else None}


def _data(case, time):
    if time not in time_dirs(case) and segment_of(case, time) is None:
        raise PostError('time %s is not saved in this case' % time)
    return _DATA.get(case, time)


def info(case, model=None, time=None):
    case = Path(case)
    times, split = all_times(case)
    out = {'times': times, 'split': sorted(split, key=float), 'fields': [], 'patches': [], 'bounds': None}
    use = time if time in times else None
    if use is None:
        joined = [t for t in times if t not in split]
        use = joined[-1] if joined else None
    out['time'] = use
    if use is not None and use not in split:
        d = _data(case, use)
        phys = Physics(model, case)
        out['fields'] = catalog(d, phys)
        out['patches'] = [{'name': n, 'faces': int(ds.GetNumberOfCells())} for n, ds in d.patches.items()]
        out['bounds'] = d.bounds()
    return out


def patches(case, time, fid, names, model=None):
    d, phys = _data(case, time), Physics(model, case)
    out = []
    for n in names:
        if n in d.patches:
            try:
                p = tri_payload(d.patches[n], fid, phys, outline=True)
            except PostError:
                if ':' not in n:
                    raise
                continue                    # a solid's surface has temperature only
            p['name'] = n
            out.append(p)
    return out


def outline(case, time, names=None):
    """Sharp and open edges of the boundary patches as line segments: the shape of the domain
    and the bodies in it, to give slices and iso-surfaces their surroundings."""
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy
    d = _data(case, time)
    P, E, off = [], [], 0
    for n, ds in d.patches.items():
        if names and n not in names:
            continue
        fe = vtk.vtkFeatureEdges()
        fe.SetInputData(ds)
        fe.BoundaryEdgesOn()
        fe.FeatureEdgesOn()
        fe.SetFeatureAngle(35)
        fe.NonManifoldEdgesOff()
        fe.ManifoldEdgesOff()
        fe.ColoringOff()
        fe.Update()
        e = fe.GetOutput()
        if e.GetNumberOfCells() == 0:
            continue
        pts = vtk_to_numpy(e.GetPoints().GetData())
        seg = vtk_to_numpy(e.GetLines().GetData()).reshape(-1, 3)[:, 1:]
        P.append(pts)
        E.append(seg + off)
        off += len(pts)
    if not P:
        return {'kind': 'line', 'positions': '', 'index': '', 'n': 0}
    P, E = np.concatenate(P), np.concatenate(E)
    return {'kind': 'line', 'positions': b64(P, np.float32), 'index': b64(E, np.uint32), 'n': int(len(E)),
            'bounds': [P.min(0).tolist(), P.max(0).tolist()]}


def plane_of(origin, normal):
    import vtk
    n = np.asarray(normal, float)
    if np.linalg.norm(n) == 0:
        raise PostError('the plane normal has zero length')
    pl = vtk.vtkPlane()
    pl.SetOrigin(*[float(x) for x in origin])
    pl.SetNormal(*(n / np.linalg.norm(n)))
    return pl


def cut_plane(d, origin, normal):
    import vtk
    cut = vtk.vtkCutter()
    cut.SetInputData(d.grid)
    cut.SetCutFunction(plane_of(origin, normal))
    cut.Update()
    return cut.GetOutput()


def slice(case, time, fid, origin, normal, model=None):
    d, phys = _data(case, time), Physics(model, case)
    cut = cut_plane(d, origin, normal)
    if d.regions and fid == 'T':
        # temperature runs on through the solid: the cut through every region, as one surface
        import vtk
        both = vtk.vtkAppendPolyData()
        for grid in [d.grid] + list(d.regions.values()):
            c = vtk.vtkCutter()
            c.SetInputData(grid)
            c.SetCutFunction(plane_of(origin, normal))
            c.Update()
            piece = vtk.vtkPolyData()
            piece.ShallowCopy(c.GetOutput())
            keep = piece.GetPointData().GetArray('T')
            if keep is None:
                continue
            for arrays in (piece.GetPointData(), piece.GetCellData()):
                for i in reversed(range(arrays.GetNumberOfArrays())):
                    if arrays.GetArrayName(i) != 'T':
                        arrays.RemoveArray(i)
            both.AddInputData(piece)
        both.Update()
        cut = both.GetOutput()
    return tri_payload(cut, fid, phys)


def iso_surface(d, of, value, phys):
    """The iso-surface of field 'of' at 'value' through a loaded time (vtkPolyData), and the values of 'of'."""
    import vtk
    from vtk.util.numpy_support import numpy_to_vtk
    with d.lock:
        s = values(d.grid.GetPointData(), of, phys)
        arr = numpy_to_vtk(np.ascontiguousarray(s), deep=True)
        arr.SetName('__iso')
        d.grid.GetPointData().AddArray(arr)
        c = vtk.vtkContourFilter()
        c.SetInputData(d.grid)
        c.SetInputArrayToProcess(0, 0, 0, vtk.vtkDataObject.FIELD_ASSOCIATION_POINTS, '__iso')
        c.SetValue(0, float(value))
        c.ComputeNormalsOff()
        c.Update()
        out = vtk.vtkPolyData()
        out.DeepCopy(c.GetOutput())
        d.grid.GetPointData().RemoveArray('__iso')
    return out, s


def iso(case, time, of, value, fid, model=None):
    """Iso-surface of field 'of' at 'value', carrying field 'fid'."""
    d, phys = _data(case, time), Physics(model, case)
    out, s = iso_surface(d, of, value, phys)
    p = tri_payload(out, fid, phys)
    finite = s[np.isfinite(s)]
    p['isoRange'] = [float(finite.min()), float(finite.max())] if len(finite) else None
    return p


def along_line(case, time, fids, p0, p1, n=200, model=None):
    """Values of the fields along the straight line p0 -> p1 at n points: distance from p0, one
    list per field (None where the point lies outside the mesh)."""
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy
    d, phys = _data(case, time), Physics(model, case)
    a, b = np.asarray(p0, float), np.asarray(p1, float)
    length = float(np.linalg.norm(b - a))
    if not length > 0:
        raise PostError('the two ends of the line are the same point')
    n = max(2, min(int(n), 2000))
    line = vtk.vtkLineSource()
    line.SetPoint1(*a)
    line.SetPoint2(*b)
    line.SetResolution(n - 1)
    line.Update()
    with d.lock:
        probe = vtk.vtkProbeFilter()
        probe.SetInputData(line.GetOutput())
        probe.SetSourceData(d.grid)
        probe.Update()
        out = probe.GetOutput()
        valid = vtk_to_numpy(out.GetPointData().GetArray(probe.GetValidPointMaskArrayName())).astype(bool)
        cat = {f['id']: f for f in catalog(d, phys)}
        series = []
        for fid in fids:
            v = np.asarray(values(out.GetPointData(), fid, phys), float)
            ok_here = valid.copy()
            if fid == 'T':
                # temperature runs on through the solid regions
                for grid in d.regions.values():
                    pr = vtk.vtkProbeFilter()
                    pr.SetInputData(line.GetOutput())
                    pr.SetSourceData(grid)
                    pr.Update()
                    inside = vtk_to_numpy(pr.GetOutput().GetPointData().GetArray(pr.GetValidPointMaskArrayName())).astype(bool)
                    tr = pr.GetOutput().GetPointData().GetArray('T')
                    if tr is not None:
                        take = inside & ~ok_here
                        v[take] = vtk_to_numpy(tr)[take]
                        ok_here |= take
            f = cat.get(fid, {})
            series.append({'field': fid, 'label': f.get('label', fid), 'unit': f.get('unit', ''),
                           'values': [float(x) if (ok and np.isfinite(x)) else None for x, ok in zip(v, ok_here)]})
    return {'distance': np.linspace(0.0, length, n).tolist(), 'length': length, 'series': series,
            'inside': int(valid.sum()), 'points': n}


def field_stats(case, time, fid, model=None):
    """Range and percentiles of a field over the volume (to choose legend ranges and iso values)."""
    d, phys = _data(case, time), Physics(model, case)
    s = values(d.grid.GetPointData(), fid, phys)
    s = s[np.isfinite(s)]
    if not len(s):
        return {'min': 0, 'max': 1, 'percentiles': {}}
    q = np.percentile(s, [1, 5, 25, 50, 75, 95, 99])
    return {'min': float(s.min()), 'max': float(s.max()), 'mean': float(s.mean()),
            'percentiles': dict(zip(['1', '5', '25', '50', '75', '95', '99'], [float(x) for x in q]))}


def seed_points(d, seed, n):
    """Seed points: on a patch, or along a line."""
    from vtk.util.numpy_support import vtk_to_numpy
    n = max(2, min(int(n), 2000))
    if seed.get('patch'):
        ds = d.patches.get(seed['patch'])
        if ds is None:
            raise PostError('no patch named %s' % seed['patch'])
        pts = vtk_to_numpy(ds.GetPoints().GetData())
        idx = np.linspace(0, len(pts) - 1, min(n, len(pts))).astype(int)
        b = d.bounds()
        size = float(np.linalg.norm(np.array(b[1]) - np.array(b[0])))
        # a hair inside the domain, towards its middle, so the seeds are in cells
        centre = (np.array(b[0]) + np.array(b[1])) / 2
        p = pts[idx].astype(float)
        dirs = centre - p
        dirs /= np.maximum(np.linalg.norm(dirs, axis=1, keepdims=True), 1e-30)
        return p + dirs * size * 1e-3
    a, b = np.asarray(seed['from'], float), np.asarray(seed['to'], float)
    return a[None, :] + np.linspace(0, 1, n)[:, None] * (b - a)[None, :]


def streamlines(case, time, fid, seed, n=100, model=None):
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy, numpy_to_vtk
    d, phys = _data(case, time), Physics(model, case)
    if d.grid.GetPointData().GetArray('U') is None:
        raise PostError('these results have no velocity field')
    pts = seed_points(d, seed, n)
    vp = vtk.vtkPoints()
    vp.SetData(numpy_to_vtk(np.ascontiguousarray(pts), deep=True))
    seeds = vtk.vtkPolyData()
    seeds.SetPoints(vp)
    b = d.bounds()
    size = float(np.linalg.norm(np.array(b[1]) - np.array(b[0])))
    with d.lock:
        d.grid.GetPointData().SetActiveVectors('U')
        st = vtk.vtkStreamTracer()
        st.SetInputData(d.grid)
        st.SetSourceData(seeds)
        st.SetIntegrationDirectionToBoth()
        st.SetIntegratorTypeToRungeKutta45()
        st.SetMaximumPropagation(4 * size)
        st.SetInitialIntegrationStep(0.2)
        st.SetIntegrationStepUnit(2)          # cell lengths
        st.SetMaximumNumberOfSteps(4000)
        st.SetTerminalSpeed(1e-12)
        st.Update()
        out = vtk.vtkPolyData()
        out.DeepCopy(st.GetOutput())
    if out.GetNumberOfPoints() == 0:
        return line_payload(np.zeros((0, 3)), np.zeros((0, 2), int), np.zeros(0))
    p = vtk_to_numpy(out.GetPoints().GetData())
    s = values(out.GetPointData(), fid, phys)
    segs = []
    lines = out.GetLines()
    lines.InitTraversal()
    ids = vtk.vtkIdList()
    while lines.GetNextCell(ids):
        m = ids.GetNumberOfIds()
        a = np.array([ids.GetId(i) for i in range(m)])
        if m > 1:
            segs.append(np.stack([a[:-1], a[1:]], axis=1))
    segs = np.concatenate(segs) if segs else np.zeros((0, 2), int)
    return line_payload(p, segs, s)


def vectors(case, time, fid, origin, normal, n=1500, scale=1.0, model=None):
    """Arrows of the velocity on a plane, as line segments (shaft and two head strokes)."""
    d, phys = _data(case, time), Physics(model, case)
    return arrows(cut_plane(d, origin, normal), fid, normal, n, scale, phys)


def arrows(cut, fid, normal, n, scale, phys):
    """Arrows of the velocity on a plane cut (vtkPolyData with U and the colouring field at its points)."""
    from vtk.util.numpy_support import vtk_to_numpy
    if cut.GetNumberOfPoints() == 0 or cut.GetPointData().GetArray('U') is None:
        return line_payload(np.zeros((0, 3)), np.zeros((0, 2), int), np.zeros(0))
    pts = vtk_to_numpy(cut.GetPoints().GetData()).astype(float)
    U = vtk_to_numpy(cut.GetPointData().GetArray('U')).astype(float)
    s = values(cut.GetPointData(), fid, phys)
    n = max(10, min(int(n), 20000))
    # an even pick over the plane: one point per cell of a grid laid over it
    nn = np.asarray(normal, float) / np.linalg.norm(normal)
    a = np.cross(nn, [1.0, 0, 0] if abs(nn[0]) < 0.9 else [0, 1.0, 0])
    a /= np.linalg.norm(a)
    b = np.cross(nn, a)
    uv = np.stack([pts @ a, pts @ b], axis=1)
    lo, hi = uv.min(0), uv.max(0)
    span = np.maximum(hi - lo, 1e-30)
    cell = math.sqrt(span[0] * span[1] / n)
    key = np.floor((uv - lo) / cell).astype(np.int64)
    _, pick = np.unique(key[:, 0] * 100003 + key[:, 1], return_index=True)
    pts, U, s = pts[pick], U[pick], s[pick]
    speed = np.linalg.norm(U, axis=1)
    top = np.percentile(speed, 98) if len(speed) else 1.0
    length = cell * 0.9 * float(scale) * np.minimum(speed / max(top, 1e-30), 1.5)
    dirs = U / np.maximum(speed[:, None], 1e-30)
    tip = pts + dirs * length[:, None]
    side = np.cross(dirs, nn)
    back = tip - dirs * (0.3 * length[:, None])
    h1 = back + side * (0.12 * length[:, None])
    h2 = back - side * (0.12 * length[:, None])
    m = len(pts)
    P = np.concatenate([pts, tip, h1, h2])
    i = np.arange(m)
    segs = np.concatenate([np.stack([i, i + m], 1), np.stack([i + m, i + 2 * m], 1), np.stack([i + m, i + 3 * m], 1)])
    return line_payload(P, segs, np.concatenate([s, s, s, s]))


def report(case, time, fid, names, model=None):
    """Per patch: area, minimum, maximum and area-weighted mean of a field; the integral too."""
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy
    d, phys = _data(case, time), Physics(model, case)
    rows = []
    for n in names:
        ds = d.patches.get(n)
        if ds is None:
            continue
        tri = vtk.vtkTriangleFilter()
        tri.SetInputData(ds)
        tri.Update()
        t = tri.GetOutput()
        if t.GetNumberOfCells() == 0:
            continue
        pts = vtk_to_numpy(t.GetPoints().GetData()).astype(float)
        conn = vtk_to_numpy(t.GetPolys().GetData()).reshape(-1, 4)[:, 1:]
        s = values(t.GetPointData(), fid, phys)
        area = 0.5 * np.linalg.norm(np.cross(pts[conn[:, 1]] - pts[conn[:, 0]], pts[conn[:, 2]] - pts[conn[:, 0]]), axis=1)
        face = s[conn].mean(axis=1)
        A = float(area.sum())
        rows.append({'patch': n, 'area': A, 'min': float(s.min()), 'max': float(s.max()),
                     'mean': float((face * area).sum() / A) if A > 0 else float('nan'), 'integral': float((face * area).sum())})
    return rows
