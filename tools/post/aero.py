#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""External aerodynamics of a solved case: a wing section (or a body) in a far field.

    point(case, model, time)        lift, drag (pressure and friction parts) and moment coefficients of a saved
                                    result, with wall y+ statistics over the wall faces (largest, 95th percentile and
                                    mean by area, area share under 1 and under 5) -> dict
    surface(case, opts)             pressure coefficient and y+ along the chord (x/c) of the walls -> PNG, CSV
    polar(case, opts)               lift and drag coefficients against the angle of attack of the recorded points
                                    (an angle sweep, .solver/stages.json; a study of turned geometries,
                                    .solver/study.json) against reference data, with the differences -> PNG, CSV

The coefficients are those of the forces function object (tools/solver/run.py monitors): drag along the stream,
lift across it, with the reference area, length, density and speed of the setup's Monitors. The moment coefficient is
nose-up positive about the moment point: -Mz/(q A L) for an angle in the x-y plane, My/(q A L) in the x-z plane.
The chord line runs from the wall point farthest from the walls' centre (the trailing edge) to the wall point
farthest from it (the leading edge), so a turned section is measured along its own chord. y+ is the yPlus field the
setup has written with each saved result (Monitors: "Wall y+ with each saved result").

Reference data: a file of rows "alpha cl cd" (Tecplot zones such as tests/validation/data/naca0012/
CLCD_Ladson_expdata.dat or a CSV with those columns); several zones are each interpolated to the angle and averaged,
each only up to its stall (the last angle before the lift falls). "ladson" names the NACA 0012 data of the
repository (Ladson, NASA TM 4074, Re 6 million, M 0.15, tripped); for the pressure coefficient, "ladson" names
CP_Ladson.dat (Ladson et al., NASA TM 100526, Re 6 million, M 0.3: the zone nearest the angle, within 1 degree).

Command line (JSON with --json, pictures with --out):

    aero.py point CASE [--time T] --json
    aero.py surface CASE [--time T] [--reference ladson|FILE] --out F.png [--csv F.csv]
    aero.py polar CASE [--reference ladson|FILE] --out F.png [--csv F.csv]
"""
import argparse
import base64
import csv
import io
import json
import math
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
for p in (HERE, REPO / 'tools' / 'solver'):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

DATA = REPO / 'tests' / 'validation' / 'data' / 'naca0012'
REFERENCES = {'ladson': DATA / 'CLCD_Ladson_expdata.dat'}
CP_REFERENCES = {'ladson': DATA / 'CP_Ladson.dat'}
RECORDS = ('.solver/stages.json', '.solver/study.json')
PICTURES = 'pictures'
STYLE = {'font.size': 9, 'axes.titlesize': 10, 'axes.labelsize': 9, 'figure.facecolor': 'white'}


class AeroError(Exception):
    pass


# ------------------------------------------------------------------ setup --
def load_model(case):
    import setup as S
    f = Path(case) / 'system' / 'solverSetup.json'
    if not f.exists():
        raise AeroError('%s has no solver setup (system/solverSetup.json)' % case)
    return S.load(case) if hasattr(S, 'load') else json.loads(f.read_text())


def far_field(model):
    """(patch name, its values) of the setup's far field; (None, {}) without one."""
    for name, b in (model.get('boundaries') or {}).items():
        if isinstance(b, dict) and b.get('role') == 'farField':
            return name, b
    return None, {}


def is_external(model):
    """A case these numbers are for: a far field and walls whose forces are monitored."""
    return far_field(model)[0] is not None and bool((model.get('monitors') or {}).get('forcePatches'))


def plane_of(model):
    """'xy' or 'xz': the plane the angle of attack turns in (the far field's; else from the lift direction)."""
    _, b = far_field(model)
    if b.get('given') == 'angle':
        return b.get('alphaPlane', 'xy')
    lift = (model.get('monitors') or {}).get('liftDirection') or [0, 1, 0]
    return 'xz' if abs(float(lift[2])) > abs(float(lift[1])) else 'xy'


def angle_of(model):
    """The angle of attack of the setup in degrees: the far field's, else from its velocity vector."""
    _, b = far_field(model)
    if b.get('given') == 'angle':
        return float(b.get('alpha', 0.0))
    v = b.get('velocity') or [1.0, 0.0, 0.0]
    k = 2 if plane_of(model) == 'xz' else 1
    return math.degrees(math.atan2(float(v[k]), float(v[0])))


def reference(case, model):
    """{'q': dynamic pressure in the units of the pressure field, 'pInf', 'speed', 'density', 'area', 'length',
    'kinematic'}: what the coefficients are made with."""
    import setup as S
    ctx = S.Ctx(Path(case), model)
    area, density, speed, issue = ctx.force_reference()
    if issue:
        raise AeroError(issue[1])
    _, b = far_field(model)
    kinematic = not ctx.compressible
    p_inf = float(b.get('p', 0.0) or 0.0)
    if kinematic:
        p_inf /= float(density)
    q = 0.5 * speed * speed * (1.0 if kinematic else density)
    return {'q': q, 'pInf': p_inf, 'speed': speed, 'density': density, 'area': area,
            'length': float((model.get('monitors') or {}).get('referenceLength', 1.0)), 'kinematic': kinematic}


# ------------------------------------------------------------ the numbers --
def coefficients(case, model, time=None, start=None):
    """Cl, Cd, the drag's pressure and friction parts and Cm of the last force record up to `time` (after `start`),
    and how much Cl and Cd moved over the last fifth of those records."""
    import run as R
    mon = R.monitors(case, model, max_points=None)
    f = mon.get('forces')
    if not f or not f.get('time'):
        raise AeroError('no force records yet (Monitors: select the walls under "Force and moment on")')
    t_end = float(time) + 0.5 if time is not None else math.inf
    t_start = float(start) if start is not None else -math.inf
    idx = [i for i, t in enumerate(f['time']) if t_start < t <= t_end]
    if not idx:
        raise AeroError('no force records between %s and %s' % (start, time))
    i = idx[-1]
    ref = reference(case, model)
    # (the forces function object gives forces in N, with rho inf for an incompressible run; the monitors' coefficients
    # use the reference density, and so does the moment's)
    qA = 0.5 * ref['density'] * ref['speed'] ** 2 * ref['area']
    cm = None
    if qA > 0:
        cm = (f['My'][i] if plane_of(model) == 'xz' else -f['Mz'][i]) / (qA * ref['length'])
    parts = f.get('dragComponents') or {}
    tail = idx[-max(2, len(idx) // 5):]
    spread = lambda key: (max(f[key][j] for j in tail) - min(f[key][j] for j in tail)) if all(f[key][j] is not None for j in tail) else None
    return {'time': f['time'][i], 'Cl': f['Cl'][i], 'Cd': f['Cd'][i],
            'CdPressure': (parts.get('pressure') or [None] * len(f['time']))[i],
            'CdFriction': (parts.get('viscous') or [None] * len(f['time']))[i], 'Cm': cm,
            'lift': f['lift'][i], 'drag': f['drag'][i], 'ClChange': spread('Cl'), 'CdChange': spread('Cd'),
            'records': len(idx)}


def _surface_data(case, time, patches):
    """Face centres, areas and the face values of p and yPlus of the walls (from the saved result)."""
    import fields
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy
    d = fields.Data(case, time)
    out = {'centre': [], 'area': [], 'p': [], 'yPlus': [], 'patch': []}
    missing = [p for p in patches if p not in d.patches]
    if missing:
        raise AeroError('no wall patch %s in the result of time %s' % (', '.join(missing), time))
    for name in patches:
        pd = d.patches[name]
        size = vtk.vtkCellSizeFilter()
        size.SetInputData(pd)
        size.ComputeAreaOn(); size.ComputeVolumeOff(); size.ComputeLengthOff(); size.ComputeVertexCountOff()
        size.Update()
        area = vtk_to_numpy(size.GetOutput().GetCellData().GetArray('Area')).astype(float)
        cc = vtk.vtkCellCenters()
        cc.SetInputData(pd)
        cc.Update()
        centre = vtk_to_numpy(cc.GetOutput().GetPoints().GetData()).astype(float)
        cd = pd.GetCellData()
        get = lambda n: vtk_to_numpy(cd.GetArray(n)).astype(float) if cd.GetArray(n) is not None else np.full(len(area), np.nan)
        out['centre'].append(centre); out['area'].append(area); out['p'].append(get('p')); out['yPlus'].append(get('yPlus'))
        out['patch'].append(np.full(len(area), len(out['patch'])))
    return {k: np.concatenate(v) if v else np.zeros(0) for k, v in out.items()}, list(patches)


def yplus_stats(yp, area):
    """Largest, 95th percentile (by area), mean (by area), area share under 1 and under 5 of wall y+."""
    ok = np.isfinite(yp) & (area > 0)
    yp, area = yp[ok], area[ok]
    if not len(yp):
        return None
    order = np.argsort(yp)
    cum = np.cumsum(area[order]) / area.sum()
    p95 = float(yp[order][min(np.searchsorted(cum, 0.95), len(yp) - 1)])
    return {'max': float(yp.max()), 'p95': float(p95), 'mean': float((yp * area).sum() / area.sum()),
            'below1': float(area[yp < 1].sum() / area.sum()), 'below5': float(area[yp < 5].sum() / area.sum()),
            'faces': int(len(yp)), 'facesOver1': int((yp >= 1).sum()), 'facesOver5': int((yp >= 5).sum())}


def share_text(share):
    """An area share in percent that never rounds a share below 1 up to 100 % (3 faces of 6000 at y+ 186 read
    "under 5: 100.0 %" - G40)."""
    p = 100.0 * share
    if p < 100.0 and '%.1f' % p == '100.0':
        return '>99.9 %'
    return '%.1f %%' % p


def yplus_text(st):
    """The one-line y+ summary of a stats dict (yplus_stats): with the count of faces at 5 or more when there are any."""
    t = 'y+: max %.3g, 95%% %.3g, mean %.3g; area under 1: %s, under 5: %s' % (
        st['max'], st['p95'], st['mean'], share_text(st['below1']), share_text(st['below5']))
    if st.get('facesOver5'):
        t += ' (%d of %d faces at 5 or more, largest %.3g)' % (st['facesOver5'], st['faces'], st['max'])
    return t


def chord_frame(centre, plane):
    """Leading edge, trailing edge and the chord length of the walls, in the plane of the section: the two points
    farthest apart; of these the trailing edge is the end where the section is thinner (within 3 % of the chord)."""
    ax = (0, 2) if plane == 'xz' else (0, 1)
    pts = centre[:, ax]
    c = pts.mean(axis=0)
    a = pts[np.argmax(((pts - c) ** 2).sum(axis=1))]
    b = pts[np.argmax(((pts - a) ** 2).sum(axis=1))]
    chord = float(np.linalg.norm(b - a))
    u = (b - a) / max(chord, 1e-30)
    s = (pts - a) @ u
    n = (pts - a) @ np.array([-u[1], u[0]])
    near_a, near_b = s < 0.03 * chord, s > 0.97 * chord
    thick_a = float(np.ptp(n[near_a])) if near_a.any() else 0.0
    thick_b = float(np.ptp(n[near_b])) if near_b.any() else 0.0
    le, te = (b, a) if thick_a < thick_b else (a, b)
    return le, te, chord, ax


def point(case, model=None, time=None, start=None):
    """The numbers of one saved result: coefficients, y+ statistics (all walls and each), angle of attack."""
    import stages
    case = Path(case)
    model = model or load_model(case)
    time = time or stages.latest_time(case)
    out = {'time': time, 'alpha': angle_of(model)}
    out.update(coefficients(case, model, time, start))
    walls = list((model.get('monitors') or {}).get('forcePatches') or [])
    yfile = case / str(time) / 'yPlus'
    if walls and yfile.exists():
        data, names = _surface_data(case, time, walls)
        out['yPlus'] = yplus_stats(data['yPlus'], data['area'])
        out['yPlusPatches'] = {n: yplus_stats(data['yPlus'][data['patch'] == i], data['area'][data['patch'] == i]) for i, n in enumerate(names)}
    else:
        out['yPlusError'] = 'no yPlus field in time %s (Monitors: "Wall y+ with each saved result")' % time
    return out


def model_for_time(case, time):
    """The setup a saved time was run with: for the result of a stage or point of a staged run (an angle sweep), the
    stage's setup (its angle, velocity, drag and lift directions), else the case's own. -> (model, start or None)."""
    import setup as S
    case = Path(case)
    rec = _read_json(case / '.solver' / 'stages.json')
    doc = _read_json(case / '.solver' / 'stage_plan.json')
    if rec and doc and time is not None:
        for r in rec.get('rows', []):
            if r.get('time') is not None and abs(float(r['time']) - float(time)) < 1e-9:
                plan = doc.get('plan') or []
                st = next((s for s in plan if s.get('index') == r.get('index')), None)
                if st is not None and doc.get('model'):
                    return S.stage_model(doc['model'], st, float(r['startTime'])), r['startTime']
    return load_model(case), None


def _read_json(path):
    try:
        return json.loads(Path(path).read_text())
    except (OSError, ValueError):
        return None


def stage_point(case, model, time, start):
    """For the record of a staged run (tools/solver/stages.py): the numbers of a stage just finished; None for a
    case without a far field and monitored walls."""
    if not is_external(model):
        return None
    return point(case, model, time, start)


# ------------------------------------------------------------ reference --
def read_reference(path):
    """Zones of (alpha, cl, cd) rows from a Tecplot-like file or a CSV."""
    path = REFERENCES.get(str(path).lower(), Path(path)) if path else None
    if not path or not Path(path).exists():
        raise AeroError('no reference file %s' % path)
    zones, cur, cols = [], [], None
    for line in Path(path).read_text(errors='replace').splitlines():
        s = line.strip()
        if not s or s.startswith('#'):
            continue
        if s.lower().startswith('zone'):
            if cur:
                zones.append(cur)
            cur = []
            continue
        words = re.split(r'[\s,;]+', s)
        try:
            row = [float(w) for w in words if w]
        except ValueError:
            low = s.lower()
            if 'alpha' in low and cols is None and ',' in s and 'variables' not in low:
                cols = [w.strip().strip('"').lower() for w in s.split(',')]
            continue
        if len(row) >= 3:
            cur.append(row[:3])
    if cur:
        zones.append(cur)
    if not zones:
        raise AeroError('no rows "alpha cl cd" in %s' % path)
    return {'file': str(path), 'zones': zones}


def _pre_stall(zone):
    z = sorted(zone)
    k = int(np.argmax([r[1] for r in z]))
    return z[:k + 1]


def reference_at(ref, alpha):
    """(Cl, Cd) of the reference at an angle: the mean of the zones that cover it (before stall); None outside."""
    cls, cds = [], []
    for zone in ref['zones']:
        z = _pre_stall(zone)
        a = [r[0] for r in z]
        if len(z) >= 2 and a[0] - 1e-9 <= alpha <= a[-1] + 1e-9:
            cls.append(float(np.interp(alpha, a, [r[1] for r in z])))
            cds.append(float(np.interp(alpha, a, [r[2] for r in z])))
    if not cls:
        return None, None
    return sum(cls) / len(cls), sum(cds) / len(cds)


def read_cp_reference(path, alpha):
    """[(x/c, cp)] of the reference zone nearest the angle (within 1 degree; Re 6 million preferred), and its title."""
    path = CP_REFERENCES.get(str(path).lower(), Path(path)) if path else None
    if not path or not Path(path).exists():
        return None, None
    zones, cur, title = [], None, None
    for line in Path(path).read_text(errors='replace').splitlines():
        s = line.strip()
        if s.lower().startswith('zone'):
            m = re.search(r'alpha\s*=\s*([-\d.]+)', s)
            cur = {'title': s.split('=', 1)[-1].strip().strip('"'), 'alpha': float(m.group(1)) if m else None, 'rows': []}
            zones.append(cur)
            continue
        if cur is None or not s or s.startswith('#'):
            continue
        try:
            row = [float(w) for w in s.split()]
        except ValueError:
            continue
        if len(row) >= 2:
            cur['rows'].append(row[:2])
    near = [z for z in zones if z['alpha'] is not None and abs(z['alpha'] - alpha) <= 1.0 and z['rows']]
    if not near:
        return None, None
    near.sort(key=lambda z: (('6 million' not in z['title']), abs(z['alpha'] - alpha)))
    title = near[0]['title']
    return near[0]['rows'], title


# ------------------------------------------------------------- records --
def records(case):
    """The recorded points with their aerodynamic numbers: rows of an angle sweep (stages.json, its points) and of a
    study of turned geometries (study.json)."""
    case = Path(case)
    rows = []
    for name in RECORDS:
        f = case / name
        if not f.exists():
            continue
        try:
            doc = json.loads(f.read_text())
        except ValueError:
            continue
        got = [r for r in doc.get('rows', []) if isinstance(r, dict) and isinstance(r.get('aero'), dict)]
        if any(r.get('kind') == 'point' for r in got):
            got = [r for r in got if r.get('kind') == 'point']
        for r in got:
            a = dict(r['aero'])
            rows.append(dict(a, source=name, label=r.get('label'), settled=r.get('converged'), failed=r.get('failed'),
                             kept=r.get('kept', True), seconds=r.get('seconds'), cells=r.get('cells')))
    rows.sort(key=lambda r: (r.get('alpha') is None, r.get('alpha')))
    return rows


# ------------------------------------------------------------- pictures --
def _plt():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update(STYLE)
    return plt


def _png(fig, dpi=150):
    import matplotlib.pyplot as plt
    buf = io.BytesIO()
    fig.savefig(buf, format='png', dpi=dpi, facecolor='white')
    plt.close(fig)
    return buf.getvalue()


def _tidy(ax):
    ax.grid(color='#e3e3e0', lw=0.7)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)


def surface(case, opts=None):
    """Pressure coefficient and wall y+ along the chord of the walls of a saved result."""
    import stages
    opts = dict(opts or {})
    case = Path(case)
    time = opts.get('time') or stages.latest_time(case)
    model, _ = model_for_time(case, time)
    walls = list(opts.get('patches') or (model.get('monitors') or {}).get('forcePatches') or [])
    if not walls:
        raise AeroError('no walls: select them under Monitors, "Force and moment on"')
    ref = reference(case, model)
    data, names = _surface_data(case, time, walls)
    plane = plane_of(model)
    le, te, chord, ax = chord_frame(data['centre'], plane)
    along = (te - le) / chord
    rel = data['centre'][:, ax] - le
    xc = rel @ along / chord
    side = np.sign(along[0] * rel[:, 1] - along[1] * rel[:, 0])          # +1 above the chord line
    cp = (data['p'] - ref['pInf']) / ref['q']
    alpha = float(opts['alpha']) if opts.get('alpha') is not None else angle_of(model)
    plt = _plt()
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(7.5, 8), constrained_layout=True, sharex=True)
    colours = {1.0: '#1f5aa6', -1.0: '#c62828', 0.0: '#555555'}
    for sgn, lab in ((1.0, 'upper side'), (-1.0, 'lower side')):
        m = side == sgn
        if m.any():
            o = np.argsort(xc[m])
            a1.plot(xc[m][o], cp[m][o], '.', ms=2.5, color=colours[sgn], label=lab)
            a2.plot(xc[m][o], data['yPlus'][m][o], '.', ms=2.5, color=colours[sgn], label=lab)
    rows, title = read_cp_reference(opts.get('reference'), alpha) if opts.get('reference') else (None, None)
    if rows:
        a1.plot([r[0] for r in rows], [r[1] for r in rows], 'o', mfc='none', color='#222222', ms=4.5, label='Ladson et al. (%s)' % title)
    a1.invert_yaxis()
    a1.set_ylabel('pressure coefficient Cp')
    a1.set_title('Cp along the chord, alpha %.4g deg (time %s)' % (alpha, time), loc='left', fontweight='bold')
    a1.legend(fontsize=8, frameon=False)
    st = yplus_stats(data['yPlus'], data['area'])
    a2.set_yscale('log')
    for lv in (1, 5):
        a2.axhline(lv, color='#888888', lw=0.8, ls='--')
    a2.set_ylabel('wall y+')
    a2.set_xlabel('x/c (along the chord, %.4g m)' % chord)
    if st:
        a2.set_title(yplus_text(st).replace(' (', '\n(', 1), loc='left', fontsize=9, color='#c62828' if st.get('facesOver5') else 'black')
    for a in (a1, a2):
        _tidy(a)
    buf = io.StringIO()
    wr = csv.writer(buf)
    wr.writerow(['patch', 'x_over_c', 'side', 'Cp', 'yPlus', 'area', 'x', 'y', 'z'])
    for i in np.argsort(xc):
        wr.writerow([names[int(data['patch'][i])], '%.6g' % xc[i], 'upper' if side[i] > 0 else 'lower', '%.6g' % cp[i],
                     '%.6g' % data['yPlus'][i], '%.6g' % data['area'][i]] + ['%.6g' % v for v in data['centre'][i]])
    return {'png': _png(fig, int(opts.get('dpi') or 150)), 'csv': buf.getvalue(), 'time': time, 'alpha': alpha,
            'chord': chord, 'yPlus': st, 'reference': title}


def polar(case, opts=None):
    """Cl and Cd against the angle of attack of the recorded points, with a reference and the differences."""
    opts = dict(opts or {})
    rows = [r for r in records(case) if r.get('alpha') is not None and r.get('Cl') is not None and not r.get('failed')]
    ref = read_reference(opts['reference']) if opts.get('reference') else None
    if not rows and not ref:
        raise AeroError('no recorded points with lift and drag yet (an angle sweep records them in .solver/stages.json, '
                        'a study of turned geometries in .solver/study.json)')
    for r in rows:
        cl, cd = reference_at(ref, r['alpha']) if ref else (None, None)
        r['ClRef'], r['CdRef'] = cl, cd
        r['dCl'] = r['Cl'] - cl if cl is not None else None
        r['dClPercent'] = 100.0 * (r['Cl'] - cl) / abs(cl) if cl not in (None, 0) and abs(cl) > 0.05 else None
        r['dCd'] = r['Cd'] - cd if cd is not None and r.get('Cd') is not None else None
        r['dCdPercent'] = 100.0 * (r['Cd'] - cd) / cd if cd and r.get('Cd') is not None else None
    plt = _plt()
    fig, axs = plt.subplots(1, 3, figsize=(14, 4.6), constrained_layout=True)
    if ref:
        for k, zone in enumerate(ref['zones']):
            z = sorted(zone)
            lab = Path(ref['file']).stem if k == 0 else None
            axs[0].plot([q[0] for q in z], [q[1] for q in z], 'o', mfc='none', color='#3f4b5b', ms=4, label=lab)
            axs[1].plot([q[0] for q in z], [q[2] for q in z], 'o', mfc='none', color='#3f4b5b', ms=4, label=lab)
            axs[2].plot([q[2] for q in z], [q[1] for q in z], 'o', mfc='none', color='#3f4b5b', ms=4, label=lab)
    groups = {}
    for r in rows:
        groups.setdefault(r['source'], []).append(r)
    marks = {'.solver/stages.json': ('#00796b', 's', 'one mesh, free stream rotated'), '.solver/study.json': ('#c62828', '^', 'geometry rotated, one mesh per angle')}
    for src, rs in groups.items():
        col, mk, lab = marks.get(src, ('#1f5aa6', 'D', src))
        a = [r['alpha'] for r in rs]
        axs[0].plot(a, [r['Cl'] for r in rs], '-' + mk, color=col, ms=6, label=lab)
        axs[1].plot(a, [r['Cd'] for r in rs], '-' + mk, color=col, ms=6, label=lab)
        if all(r.get('CdPressure') is not None for r in rs):
            axs[1].plot(a, [r['CdPressure'] for r in rs], ':', color=col, lw=1, label='pressure component')
            axs[1].plot(a, [r['CdFriction'] for r in rs], '--', color=col, lw=1, label='friction component')
        axs[2].plot([r['Cd'] for r in rs], [r['Cl'] for r in rs], '-' + mk, color=col, ms=6, label=lab)
    axs[0].set_xlabel('angle of attack (deg)'); axs[0].set_ylabel('lift coefficient Cl')
    axs[1].set_xlabel('angle of attack (deg)'); axs[1].set_ylabel('drag coefficient Cd')
    axs[2].set_xlabel('Cd'); axs[2].set_ylabel('Cl')
    if rows:
        hi = max(r['alpha'] for r in rows)
        lo = min(r['alpha'] for r in rows)
        for a in axs[:2]:
            a.set_xlim(min(lo, 0) - 1, hi + 2)
        cds = [r['Cd'] for r in rows if r.get('Cd') is not None] + ([q[2] for z in ref['zones'] for q in z if lo - 1 <= q[0] <= hi + 2] if ref else [])
        if cds:
            axs[1].set_ylim(0, max(cds) * 1.25)
            axs[2].set_xlim(0, max(cds) * 1.25)
    for a, t in zip(axs, ('Lift', 'Drag', 'Polar')):
        a.set_title(t, loc='left', fontweight='bold')
        _tidy(a)
    axs[0].legend(fontsize=8, frameon=False)
    if opts.get('title'):
        fig.suptitle(opts['title'], fontsize=11)
    cols = ['alpha', 'Cl', 'Cd', 'CdPressure', 'CdFriction', 'Cm', 'ClRef', 'CdRef', 'dCl', 'dClPercent', 'dCd', 'dCdPercent',
            'yPlusMax', 'yPlusP95', 'yPlusMean', 'areaBelow1', 'areaBelow5', 'ClChange', 'settled', 'source', 'time', 'seconds']
    buf = io.StringIO()
    wr = csv.writer(buf)
    wr.writerow(cols)
    for r in rows:
        y = r.get('yPlus') or {}
        vals = dict(r, yPlusMax=y.get('max'), yPlusP95=y.get('p95'), yPlusMean=y.get('mean'), areaBelow1=y.get('below1'), areaBelow5=y.get('below5'))
        wr.writerow(['' if vals.get(c) is None else ('%.6g' % vals[c] if isinstance(vals[c], float) else vals[c]) for c in cols])
    return {'png': _png(fig, int(opts.get('dpi') or 150)), 'csv': buf.getvalue(), 'rows': rows,
            'reference': ref['file'] if ref else None}


# --------------------------------------------------- for the GUI and the assistant --
VIEWS = {'surface': surface, 'polar': polar}


def safe_name(name, default='picture'):
    n = re.sub(r'[^A-Za-z0-9_.-]', '_', str(name or '').strip())[:100].lstrip('.')
    n = re.sub(r'\.(png|csv|json)$', '', n, flags=re.I)
    return n or default


def save_files(case, name, png=None, text=None, ext='csv'):
    folder = Path(case) / PICTURES
    folder.mkdir(parents=True, exist_ok=True)
    name = safe_name(name)
    out = {}
    if png is not None:
        (folder / (name + '.png')).write_bytes(png)
        out['png'] = str(folder / (name + '.png'))
    if text is not None:
        (folder / ('%s.%s' % (name, ext))).write_text(text)
        out[ext] = str(folder / ('%s.%s' % (name, ext)))
    return out


def point_pictures(case, time, name, into=None, alpha=None, reference='ladson'):
    """The pictures of a point saved before its fields go (a sweep point, a study angle; G36): Cp and y+ along the
    chord, PNG and CSV, as <into or case>/pictures/<name>_cp_yplus.png/.csv. -> {'png', 'csv'} or {'error'}."""
    try:
        opts = {'time': str(time), 'reference': reference}
        if alpha is not None:
            opts['alpha'] = float(alpha)
        out = surface(case, opts)
        return save_files(into or case, '%s_cp_yplus' % name, out['png'], out['csv'])
    except Exception as e:                          # noqa: BLE001  (a picture must not stop the run)
        return {'error': str(e)[:300]}


def _jsonable(o):
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, bytes):
        return base64.b64encode(o).decode()
    return str(o)


def run_view(case, view, opts=None, save=None, join=None):
    """A view for the Results tab or the assistant: 'point' (numbers), 'surface' or 'polar' (PNG and CSV); saved into
    <case>/pictures/<save>.png/.csv when asked."""
    opts = dict(opts or {})
    if view not in VIEWS and view != 'point':
        raise AeroError('unknown view %s (point, surface, polar)' % view)
    if join and opts.get('time'):
        join(opts['time'])
    if view == 'point':
        import stages
        t = opts.get('time') or stages.latest_time(case)
        model, start = model_for_time(case, t)
        out = point(case, model, t, start)
        if save:
            out['saved'] = save_files(case, save, text=json.dumps(out, indent=1, default=_jsonable), ext='json')
        return json.loads(json.dumps(out, default=_jsonable))
    out = VIEWS[view](case, opts)
    if save:
        out['saved'] = save_files(case, save, out.get('png'), out.get('csv'))
    if isinstance(out.get('png'), bytes):
        out['png'] = base64.b64encode(out['png']).decode()
    return json.loads(json.dumps(out, default=_jsonable))


def info(case):
    """What the Results tab shows before anything is drawn: whether the case is external aero, its angle, walls and
    reference, and the recorded points."""
    model = load_model(case)
    name, b = far_field(model)
    out = {'external': is_external(model), 'farField': name, 'given': b.get('given', 'vector'), 'alpha': angle_of(model) if name else None,
           'plane': plane_of(model), 'walls': list((model.get('monitors') or {}).get('forcePatches') or []),
           'coefficients': bool((model.get('monitors') or {}).get('coefficients')), 'records': records(case),
           'references': sorted(REFERENCES)}
    try:
        out['reference'] = reference(case, model)
    except AeroError as e:
        out['referenceError'] = str(e)
    return json.loads(json.dumps(out, default=_jsonable))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('view', choices=['point', 'surface', 'polar', 'info'])
    ap.add_argument('case')
    ap.add_argument('--time')
    ap.add_argument('--reference')
    ap.add_argument('--out')
    ap.add_argument('--csv')
    ap.add_argument('--json', action='store_true')
    a = ap.parse_args(argv)
    try:
        if a.view == 'info':
            out = info(a.case)
        elif a.view == 'point':
            out = run_view(a.case, 'point', {'time': a.time})
        else:
            out = VIEWS[a.view](a.case, {'time': a.time, 'reference': a.reference})
            if a.out:
                Path(a.out).write_bytes(out.pop('png'))
            else:
                out.pop('png')
            if a.csv:
                Path(a.csv).write_text(out.pop('csv'))
            else:
                out.pop('csv')
    except AeroError as e:
        print('error: %s' % e, file=sys.stderr)
        return 2
    print(json.dumps(out, indent=1, default=_jsonable))
    return 0


if __name__ == '__main__':
    sys.exit(main())
