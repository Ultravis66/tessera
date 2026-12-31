# SPDX-License-Identifier: GPL-3.0-or-later
"""Particles of a saved result for the Results page: a point for each, with its speed, size, temperature, age ...

OpenFOAM saves a particle by its cell and its place in one of the cell's tetrahedra; foamToVTK turns that into points. It
runs on a folder of links that holds the mesh and the cloud alone, so no field and no file of the case is touched; what
comes out is kept as <case>/.solver/particles/<cloud>_<time>.npz until the result changes.

    clouds(case, time)                     [{name, count, tracks, fields: [{id, label, unit}]}]
    points(case, time, cloud, bashrc)      {'P': positions, field: values}
    payload(...)                           what the page draws: points, or lines for the paths of a steady run
"""
import os
import re
import shutil
import tempfile
import threading
from pathlib import Path

import numpy as np

import fields

LABELS = {                                  # field of the cloud -> (id, label, unit)
    'U': ('pt:speed', 'Particle velocity magnitude', 'm/s'), 'd': ('pt:d', 'Particle diameter', 'm'), 'T': ('pt:T', 'Particle temperature', 'K'),
    'age': ('pt:age', 'Particle age', 's'), 'nParticle': ('pt:nParticle', 'Particles per parcel', '-'),
    'rho': ('pt:rho', 'Particle density', 'kg/m3'), 'active': ('pt:active', 'Moving (1) or stuck (0)', '-')}
ORDER = ('U', 'd', 'T', 'age', 'nParticle', 'rho', 'active')
TRACKS = 'Tracks'                           # <cloud>Tracks: the paths of a steady run (cloud function particleTracks)
MOST = 400000                               # points sent to the page
_lock = threading.Lock()


def _folders(case, time):
    """The lagrangian folders of a time: the joined one, or those of the processors."""
    case = Path(case)
    one = case / str(time) / 'lagrangian'
    if one.is_dir():
        return [one]
    return sorted((p / str(time) / 'lagrangian' for p in case.glob('processor*') if (p / str(time) / 'lagrangian').is_dir()), key=str)


def _count(f):
    """The number of particles: the length of the list in the positions file."""
    with open(f, 'rb') as h:
        head = h.read(4096)
    at = head.find(b'* * //')
    m = re.search(rb'\n\s*(\d+)\s*\(', head[at if at > 0 else 0:])
    return int(m.group(1)) if m else 0


def clouds(case, time):
    out = {}
    for d in _folders(case, time):
        for c in sorted(d.iterdir()):
            f = c / 'positions'
            if not f.is_file():
                continue
            e = out.setdefault(c.name, {'name': c.name, 'count': 0, 'tracks': c.name.endswith(TRACKS), 'files': set()})
            e['count'] += _count(f)
            e['files'] |= {x.name for x in c.iterdir()}
    rows = []
    for e in out.values():
        files = e.pop('files')
        e['fields'] = [dict(zip(('id', 'label', 'unit'), LABELS[k])) for k in ORDER if k in files]
        rows.append(e)
    return sorted(rows, key=lambda e: (-e['count'], e['name']))


def points(case, time, cloud, bashrc):
    case, time = Path(case), str(time)
    if not re.match(r'^[A-Za-z][\w.]*$', str(cloud)) or time not in fields.time_dirs(case):
        raise fields.PostError('no particles %s at time %s' % (cloud, time))
    src = case / time / 'lagrangian' / cloud / 'positions'
    if not src.is_file():
        raise fields.PostError('no particles are saved at time %s' % time)
    keep = case / '.solver' / 'particles'
    store = keep / ('%s_%s.npz' % (cloud, time))
    stamp = src.stat().st_mtime_ns
    with _lock:
        if store.is_file():
            with np.load(store) as z:
                if int(z['stamp']) == stamp:
                    return {k: z[k] for k in z.files if k != 'stamp'}
        if _count(src) == 0:
            return {'P': np.zeros((0, 3))}
        keep.mkdir(parents=True, exist_ok=True)
        work = Path(tempfile.mkdtemp(prefix='.convert', dir=keep))
        try:
            for name in ('constant', 'system'):
                os.symlink(case / name, work / name)
            (work / time).mkdir()
            for name in ('uniform', 'polyMesh'):                      # (the mesh of that time where it moves)
                if (case / time / name).exists():
                    os.symlink(case / time / name, work / time / name)
            (work / time / 'lagrangian').mkdir()
            os.symlink(src.parent, work / time / 'lagrangian' / cloud)
            fields.run_foam(work, bashrc, 'foamToVTK -noFunctionObjects -noInternal -excludePatches \'(".*")\' -useTimeName -time %s' % time, 'log.foamToVTK')
            made = list((work / 'VTK' / 'lagrangian' / cloud).glob('*.vtk'))
            if not made:
                raise fields.PostError('foamToVTK gave no particles')
            out = _read(made[0])
        finally:
            shutil.rmtree(work, ignore_errors=True)
        for old in sorted(keep.glob('*.npz'), key=lambda f: f.stat().st_mtime)[:-60]:
            old.unlink()                    # (the newest 60 times stay)
        np.savez(store, stamp=np.int64(stamp), **out)
        return out


def _read(f):
    import vtk
    r = vtk.vtkPolyDataReader()
    r.SetFileName(str(f))
    r.ReadAllScalarsOn()
    r.ReadAllVectorsOn()
    r.ReadAllFieldsOn()
    r.Update()
    return arrays(r.GetOutput())


def arrays(o):
    from vtk.util.numpy_support import vtk_to_numpy
    if o.GetNumberOfPoints() == 0:
        return {'P': np.zeros((0, 3))}
    out = {'P': vtk_to_numpy(o.GetPoints().GetData()).astype(np.float64)}
    pd = o.GetPointData()
    for i in range(pd.GetNumberOfArrays()):
        a = pd.GetArray(i)
        if a is not None and a.GetName() in tuple(LABELS) + ('origId', 'origProcId'):
            out[a.GetName()] = vtk_to_numpy(a).astype(np.float64)
    return out


def value(data, fid):
    n = len(data['P'])
    name = next((k for k, x in LABELS.items() if x[0] == fid), None)
    if name not in data:
        if n == 0:
            return np.zeros(0)
        raise fields.PostError('the particles have no %s' % fid)
    a = data[name]
    if name == 'U':
        a = np.linalg.norm(a, axis=1)
        if 'active' in data:
            a = np.where(data['active'] > 0.5, a, 0.0)          # (OpenFOAM goes on computing a velocity for stuck ones)
    return a


def segments(data):
    """Point numbers and pairs of the paths: the samples of one particle in the order of its age."""
    key = np.stack([data.get('origProcId', np.zeros(len(data['P']))), data.get('origId', np.zeros(len(data['P'])))], axis=1)
    order = np.lexsort((data['age'], key[:, 1], key[:, 0]))
    k = key[order]
    same = np.all(k[1:] == k[:-1], axis=1)
    return np.stack([order[:-1][same], order[1:][same]], axis=1) if len(order) > 1 else np.zeros((0, 2), int)


def payload(case, time, fid, cloud, bashrc):
    found = {c['name']: c for c in clouds(case, time)}
    if not found:
        raise fields.PostError('no particles are saved at time %s' % time)
    cloud = cloud if cloud in found else next(iter(found))
    data = points(case, time, cloud, bashrc)
    P, s = data['P'], value(data, fid)
    if found[cloud]['tracks'] and len(P):
        return fields.line_payload(P, segments(data), s)
    return point_payload(P, s)


def title_of(fid):
    return next(('%s%s' % (x[1], ' [%s]' % x[2] if x[2] and x[2] != '-' else '') for x in LABELS.values() if x[0] == fid), fid)


def dots(pd, fid):
    """The particles of a recorded view as something VTK draws: a vertex each, coloured by the array s."""
    import vtk
    from vtk.util.numpy_support import numpy_to_vtk
    out = vtk.vtkPolyData()
    out.SetPoints(pd.GetPoints())
    cells = vtk.vtkCellArray()
    for i in range(pd.GetNumberOfPoints()):
        cells.InsertNextCell(1)
        cells.InsertCellPoint(i)
    out.SetVerts(cells)
    s = numpy_to_vtk(np.ascontiguousarray(value(arrays(pd), fid), dtype=np.float64), deep=True)
    s.SetName('s')
    out.GetPointData().AddArray(s)
    return out


def recorded(pd, fid):
    """The particles of a recorded view (tools/solver/openfoam/particleRecord)."""
    d = arrays(pd)
    return point_payload(d['P'], value(d, fid))


def point_payload(P, s):
    n = len(P)
    if n > MOST:
        pick = np.linspace(0, n - 1, MOST).astype(int)
        P, s = P[pick], s[pick]
    out = fields.line_payload(P, np.zeros((0, 2), int), s)
    out.update(kind='point', n=len(P), of=n)
    return out


def numbers(case, time, cloud, bashrc):
    """The cloud in numbers: how many, their mass, the Sauter mean diameter and the span of speed and temperature."""
    d = points(case, time, cloud, bashrc)
    n = len(d['P'])
    out = {'computed': n}
    if n and 'nParticle' in d and 'd' in d:
        w = d['nParticle']
        out['particles'] = float(w.sum())
        out['mass'] = float((w * d['rho'] * np.pi / 6 * d['d'] ** 3).sum()) if 'rho' in d else None
        out['d32'] = float((w * d['d'] ** 3).sum() / max((w * d['d'] ** 2).sum(), 1e-300))
    if n and 'active' in d:
        out['stuck'] = int((d['active'] < 0.5).sum())
    return out
