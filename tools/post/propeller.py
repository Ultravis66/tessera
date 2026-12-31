#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Open-water propeller performance of a solved case: thrust, torque and their coefficients.

    point(case, model, time)        advance ratio J, thrust and torque coefficients KT, 10KQ and the open-water
                                    efficiency eta0 of a saved result: the mean over the last revolution (a transient
                                    run) or over the last tenth of the iterations (a steady run), with how much they
                                    moved there, and wall y+ statistics -> dict
    history(case, opts)             thrust and torque against time (or iteration) with a running mean over one
                                    revolution (or the averaging window), and KT, 10KQ from that mean -> PNG, CSV
    curve(case, opts)               KT, 10KQ and eta0 against J of the recorded points (a sweep of the inlet speed,
                                    .solver/stages.json) against a reference, with the differences -> PNG, CSV

The numbers:
    n = |rpm| / 60 (rev/s), J = V / (n D), KT = T / (rho n^2 D^4), KQ = Q / (rho n^2 D^5), eta0 = J KT / (2 pi KQ).
T is the force on the propeller's walls against the stream (positive when it pushes the propeller upstream),
T = -F . e with e the stream direction (by default the rotation axis). Q is the torque the shaft must give, about the
rotation axis through the rotation origin: Q = -M_O . w, with w the unit vector of the turning (the axis, turned round
for negative rpm) and the moment moved from the forces' moment point C to the axis point O: M_O = M_C + (C - O) x F.
F and M are those of the forces function object of the setup (Monitors: "Force and moment on"); V is the inflow speed
of the setup (the fastest velocity inlet or far field, as the turbulence and time step use it), rho the fluid's
density, rpm the setup's rotation speed. D is given (Results, Propeller: "Diameter"), else measured from the walls:
twice the largest distance of their points from the axis.

The settings are kept in system/propellerPost.json: {"patches", "diameter", "axis", "origin", "flowDirection",
"density", "speed", "rpm", "reference"}; each one not given comes from the setup. A sweep of the inlet speed
(Simulation, Run control: "Sweep a boundary value", inlet.speed) records the numbers of each point in
.solver/stages.json when the case has this file or is a propeller case (a turning frame or region, monitored walls
and a velocity inlet or far field).

Reference: a CSV with the columns J, KT and 10KQ (or KQ), optionally eta; rows starting with # are notes. "marine"
names tests/validation/data/propeller_reference.csv (the published marine-propeller-simulation case: D 0.72 m,
42 rad/s, 2 m/s, water 1000 kg/m3; its OpenFOAM MRF and STAR-CCM+ rigid-body-motion results: computed, not measured).

Command line (JSON with --json, pictures with --out):

    propeller.py point CASE [--time T] [--diameter D] --json
    propeller.py history CASE [--diameter D] --out F.png [--csv F.csv]
    propeller.py curve CASE [--reference marine|FILE] --out F.png [--csv F.csv]
    propeller.py info CASE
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

DATA = REPO / 'tests' / 'validation' / 'data'
REFERENCES = {'marine': DATA / 'propeller_reference.csv'}
CONFIG = 'system/propellerPost.json'
RECORDS = ('.solver/stages.json',)
PICTURES = 'pictures'
STYLE = {'font.size': 9, 'axes.titlesize': 10, 'axes.labelsize': 9, 'figure.facecolor': 'white'}
KEYS = ('patches', 'diameter', 'axis', 'origin', 'flowDirection', 'density', 'speed', 'rpm', 'reference', 'window')


class PropellerError(Exception):
    pass


# ------------------------------------------------------------------ setup --
def load_model(case):
    import setup as S
    f = Path(case) / 'system' / 'solverSetup.json'
    if not f.exists():
        raise PropellerError('%s has no solver setup (system/solverSetup.json)' % case)
    return S.load(case) if hasattr(S, 'load') else json.loads(f.read_text())


def read_config(case):
    try:
        doc = json.loads((Path(case) / CONFIG).read_text())
    except (OSError, ValueError):
        return {}
    return {k: v for k, v in doc.items() if k in KEYS} if isinstance(doc, dict) else {}


def save_config(case, cfg):
    """Keep the settings that were given (empty ones dropped) in system/propellerPost.json."""
    clean = {}
    for k in KEYS:
        v = (cfg or {}).get(k)
        if v in (None, '', []):
            continue
        if k in ('diameter', 'density', 'speed', 'rpm', 'window'):
            v = float(v)
            if not math.isfinite(v) or (k != 'rpm' and v <= 0):
                raise PropellerError('%s must be a positive number' % k)
        elif k in ('axis', 'origin', 'flowDirection'):
            v = _vec(v, k)
        elif k == 'patches':
            v = [str(x) for x in (v if isinstance(v, list) else re.split(r'[\s,]+', str(v))) if str(x).strip()]
        clean[k] = v
    f = Path(case) / CONFIG
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(json.dumps(clean, indent=1) + '\n')
    return clean


def _vec(v, name='vector'):
    if isinstance(v, str):
        v = [w for w in re.split(r'[\s,()]+', v) if w]
    try:
        out = [float(x) for x in v]
    except (TypeError, ValueError):
        raise PropellerError('%s must be three numbers' % name)
    if len(out) != 3 or not all(math.isfinite(x) for x in out):
        raise PropellerError('%s must be three numbers' % name)
    return out


def _unit(v, name='direction'):
    v = np.asarray(_vec(v, name), float)
    n = float(np.linalg.norm(v))
    if n == 0:
        raise PropellerError('%s must not be zero' % name)
    return v / n


def is_propeller(model):
    """A case these numbers are for without settings of its own: a turning frame or region, monitored walls and a
    velocity inlet or far field (a compressor stage has total-pressure inlets instead)."""
    ph = model.get('physics') or {}
    if not ph.get('rotation') or ph.get('rotationMethod', 'frame') not in ('frame', 'slidingMesh'):
        return False
    if not (model.get('monitors') or {}).get('forcePatches'):
        return False
    roles = {b.get('role') for b in (model.get('boundaries') or {}).values() if isinstance(b, dict)}
    return bool(roles & {'velocityInlet', 'farField'})


def wants_record(case, model):
    """Whether a staged run records propeller numbers: the case has propeller settings or is a propeller case."""
    return (Path(case) / CONFIG).exists() or is_propeller(model)


def settings(case, model, opts=None):
    """The inputs of the numbers: those of propellerPost.json and of `opts` over those of the setup.
    -> dict with patches, diameter (None when to be measured), axis, origin, flowDirection, density, speed, rpm,
    transient, and 'from': where each came from."""
    import setup as S
    case = Path(case)
    cfg = read_config(case)
    cfg.update({k: v for k, v in (opts or {}).items() if k in KEYS and v not in (None, '', [])})
    ctx = S.Ctx(case, model)
    ph = model.get('physics') or {}
    mon = model.get('monitors') or {}
    src = {}

    def pick(key, setup_value):
        if cfg.get(key) not in (None, '', []):
            src[key] = 'given'
            return cfg[key]
        src[key] = 'setup'
        return setup_value

    patches = pick('patches', list(mon.get('forcePatches') or []))
    if isinstance(patches, str):
        patches = [w for w in re.split(r'[\s,]+', patches) if w]
    axis = _unit(pick('axis', ph.get('rotationAxis') or [1, 0, 0]), 'axis')
    origin = np.asarray(_vec(pick('origin', ph.get('rotationOrigin') or [0, 0, 0]), 'origin'), float)
    flow = _unit(pick('flowDirection', axis.tolist()), 'flowDirection')
    rpm = float(pick('rpm', ph.get('rotationRpm') or 0.0))
    try:
        speed_setup = ctx.reference_speed(fallback=None)
    except Exception:                               # noqa: BLE001
        speed_setup = None
    speed = pick('speed', speed_setup)
    density = float(pick('density', mon.get('referenceDensity') or ctx.rho))
    diameter = cfg.get('diameter')
    src['diameter'] = 'given' if diameter else 'measured'
    return {'patches': patches, 'axis': axis, 'origin': origin, 'flowDirection': flow, 'rpm': rpm,
            'speed': float(speed) if speed is not None else None, 'density': density,
            'diameter': float(diameter) if diameter else None, 'window': cfg.get('window'),
            'transient': ph.get('time') == 'transient', 'from': src, 'reference': cfg.get('reference')}


def measure_diameter(case, patches, axis, origin, time=None):
    """Twice the largest distance of the walls' points from the axis (from the mesh of a saved time)."""
    import fields
    import stages
    from vtk.util.numpy_support import vtk_to_numpy
    case = Path(case)
    t = time or stages.latest_time(case)
    d = fields.Data(case, t)
    r = 0.0
    found = False
    for name in patches:
        pd = d.patches.get(name)
        if pd is None or pd.GetPoints() is None:
            continue
        pts = vtk_to_numpy(pd.GetPoints().GetData()).astype(float) - origin
        radial = pts - np.outer(pts @ axis, axis)
        if len(radial):
            r = max(r, float(np.sqrt((radial ** 2).sum(axis=1)).max()))
            found = True
    if not found or r <= 0:
        raise PropellerError('could not measure the diameter from the walls %s: give it (Diameter)' % ', '.join(patches))
    return 2.0 * r


# ------------------------------------------------------------ the numbers --
def _series(case, model, s):
    """Times, thrust (N) and torque (N m) of the force records of the walls in s['patches']."""
    import run as R
    mon = R.monitors(case, model, max_points=None)
    f = None
    wanted = sorted(s['patches'])
    total = mon.get('forces')
    if total and total.get('time') and (not wanted or sorted(total.get('patches') or []) == wanted):
        f = total
    else:
        for g in mon.get('forceGroups') or []:
            if sorted(g.get('patches') or []) == wanted and g.get('time'):
                f = g
                break
    if f is None:
        if total and total.get('time') and not s['from'].get('patches') == 'given':
            f = total
        else:
            raise PropellerError('no force records of %s yet (Monitors: select the propeller walls under "Force '
                                 'and moment on", or add a force monitor on them)' % (', '.join(wanted) or 'the walls'))
    t = np.asarray(f['time'], float)
    F = np.column_stack([np.asarray(f[k], float) for k in ('Fx', 'Fy', 'Fz')])
    M = np.column_stack([np.asarray(f[k], float) for k in ('Mx', 'My', 'Mz')])
    c = np.asarray(f.get('origin') or (model.get('monitors') or {}).get('forceOrigin') or [0, 0, 0], float)
    M_o = M + np.cross(c - s['origin'], F)
    w = s['axis'] * (1.0 if s['rpm'] >= 0 else -1.0)
    thrust = -(F @ s['flowDirection'])
    torque = -(M_o @ w)
    return t, thrust, torque, F, M_o


def coefficients(thrust, torque, s):
    """J, KT, KQ, 10KQ, eta0 of a thrust and torque with the settings s (D, n, rho, V)."""
    n = abs(s['rpm']) / 60.0
    D, rho, V = s['diameter'], s['density'], s['speed']
    if not n:
        raise PropellerError('the setup has no rotation (Rotation: speed in rpm)')
    if not D or D <= 0:
        raise PropellerError('no diameter (Results, Propeller and rotor performance: Diameter)')
    kt = thrust / (rho * n * n * D ** 4)
    kq = torque / (rho * n * n * D ** 5)
    J = V / (n * D) if V is not None else None
    eta = J * kt / (2 * math.pi * kq) if J is not None and kq else None
    return {'J': J, 'KT': kt, 'KQ': kq, 'tenKQ': 10.0 * kq, 'eta0': eta, 'n': n}


def window_of(t, s):
    """Indices of the records averaged: the last revolution of a transient run, else the last tenth (at least one
    record; or the given window in s['window'], seconds or iterations)."""
    if not len(t):
        return np.zeros(0, int)
    if s.get('window'):
        span = float(s['window'])
    elif s['transient'] and s['rpm']:
        span = 60.0 / abs(s['rpm'])
    else:
        span = max(0.1 * (t[-1] - t[0]), 0.0)
    idx = np.nonzero(t >= t[-1] - span - 1e-12)[0]
    return idx if len(idx) else np.array([len(t) - 1])


def running_mean(t, y, span):
    """Mean of y over the span before each time (trapezoid in time; the plain mean where the span holds one record)."""
    out = np.empty(len(y))
    j = 0
    for i in range(len(y)):
        while t[j] < t[i] - span - 1e-12:
            j += 1
        if i - j >= 1:
            out[i] = np.trapz(y[j:i + 1], t[j:i + 1]) / max(t[i] - t[j], 1e-300)
        else:
            out[i] = y[i]
    return out


def point(case, model=None, time=None, start=None, opts=None):
    """The numbers of one saved result (the records up to that time, after `start`)."""
    import stages
    case = Path(case)
    model = model or load_model(case)
    time = time or stages.latest_time(case)
    s = settings(case, model, opts)
    if s['diameter'] is None:
        s['diameter'] = measure_diameter(case, s['patches'], s['axis'], s['origin'], time)
    t, thrust, torque, F, M = _series(case, model, s)
    t_end = float(time) + 0.5 * (1.0 if not s['transient'] else 1e-6) if time is not None else math.inf
    t_start = float(start) if start is not None else -math.inf
    keep = (t > t_start) & (t <= t_end)
    if not keep.any():
        raise PropellerError('no force records between %s and %s' % (start, time))
    t, thrust, torque, F, M = t[keep], thrust[keep], torque[keep], F[keep], M[keep]
    idx = window_of(t, s)
    T_mean, Q_mean = float(np.mean(thrust[idx])), float(np.mean(torque[idx]))
    if s['transient'] and len(idx) > 1:
        span = t[idx[-1]] - t[idx[0]]
        if span > 0:
            T_mean = float(np.trapz(thrust[idx], t[idx]) / span)
            Q_mean = float(np.trapz(torque[idx], t[idx]) / span)
    out = {'time': time, 'thrust': T_mean, 'torque': Q_mean, 'thrustLast': float(thrust[-1]), 'torqueLast': float(torque[-1]),
           'thrustChange': float(np.ptp(thrust[idx])), 'torqueChange': float(np.ptp(torque[idx])),
           'window': [float(t[idx[0]]), float(t[idx[-1]])], 'records': int(len(idx)),
           'averaged': 'last revolution' if s['transient'] and not s.get('window') else ('given window' if s.get('window') else 'last tenth of the records'),
           'force': [float(x) for x in F[idx].mean(axis=0)], 'moment': [float(x) for x in M[idx].mean(axis=0)],
           'diameter': s['diameter'], 'density': s['density'], 'speed': s['speed'], 'rpm': s['rpm'],
           'axis': s['axis'].tolist(), 'origin': s['origin'].tolist(), 'flowDirection': s['flowDirection'].tolist(),
           'patches': s['patches'], 'from': s['from'], 'transient': s['transient']}
    if s['transient'] and len(t) > 1 and s['rpm']:
        out['revolutions'] = float((t[-1] - t[0]) * abs(s['rpm']) / 60.0)
        if not s.get('window') and out['revolutions'] < 0.999:
            # shorter than one revolution: the mean of the whole run (its start included), not a revolution's mean
            out['averaged'] = 'the whole run: %.3g of a revolution, shorter than one (not a revolution mean)' % out['revolutions']
    out.update(coefficients(T_mean, Q_mean, s))
    out['thrustChangePercent'] = 100.0 * out['thrustChange'] / abs(T_mean) if T_mean else None
    out['torqueChangePercent'] = 100.0 * out['torqueChange'] / abs(Q_mean) if Q_mean else None
    yfile = case / str(time) / 'yPlus'
    if s['patches'] and yfile.exists():
        try:
            import aero as A
            data, names = A._surface_data(case, time, s['patches'])
            out['yPlus'] = A.yplus_stats(data['yPlus'], data['area'])
        except Exception as e:                      # noqa: BLE001
            out['yPlusError'] = str(e)[:300]
    else:
        out['yPlusError'] = 'no yPlus field in time %s (Monitors: "Wall y+ with each saved result")' % time
    return out


def stage_point(case, model, time, start):
    """For the record of a staged run (tools/solver/stages.py): the numbers of a point just finished; None for a case
    that is no propeller case."""
    if not wants_record(case, model):
        return None
    return point(case, model, time, start)


def model_for_time(case, time):
    import aero as A
    try:
        return A.model_for_time(case, time)
    except A.AeroError as e:
        raise PropellerError(str(e))


# ------------------------------------------------------------ reference --
def read_reference(path):
    """Rows {J, KT, tenKQ, eta} of a CSV with a header naming J, KT and 10KQ (or KQ), optionally eta; and its notes."""
    path = REFERENCES.get(str(path).lower(), Path(path)) if path else None
    if not path or not Path(path).exists():
        raise PropellerError('no reference file %s' % path)
    rows, notes, cols = [], [], None
    for line in Path(path).read_text(errors='replace').splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith('#'):
            notes.append(s.lstrip('# '))
            continue
        words = [w.strip().strip('"') for w in re.split(r'[,;\t]', s)] if re.search(r'[,;\t]', s) else s.split()
        if cols is None:
            cols = [w.lower().replace(' ', '') for w in words]
            continue
        rec = dict(zip(cols, words))

        def num(*names):
            for n in names:
                try:
                    if rec.get(n) not in (None, ''):
                        return float(rec[n])
                except ValueError:
                    pass
            return None
        J, kt = num('j'), num('kt')
        tkq = num('10kq', 'tenkq')
        if tkq is None and num('kq') is not None:
            tkq = 10.0 * num('kq')
        if J is None or kt is None:
            continue
        eta = num('eta', 'eta0')
        if eta is None and tkq:
            eta = J * kt / (2 * math.pi * tkq / 10.0)
        rows.append({'J': J, 'KT': kt, 'tenKQ': tkq, 'eta': eta, 'label': rec.get('source') or rec.get('label') or ''})
    if not rows:
        raise PropellerError('no rows with J and KT in %s' % path)
    rows.sort(key=lambda r: r['J'])
    return {'file': str(path), 'rows': rows, 'notes': notes}


def reference_at(ref, J, tolerance=0.01):
    """(KT, 10KQ, eta) of the reference at J: interpolated between its points (mean of rows at the same J), or the
    point(s) within `tolerance` of J; (None, None, None) outside."""
    groups = {}
    for r in ref['rows']:
        groups.setdefault(round(r['J'], 9), []).append(r)
    Js = sorted(groups)
    mean = lambda rs, k: (sum(r[k] for r in rs if r[k] is not None) / max(1, sum(1 for r in rs if r[k] is not None))) if any(r[k] is not None for r in rs) else None
    pts = [(j, mean(groups[j], 'KT'), mean(groups[j], 'tenKQ'), mean(groups[j], 'eta')) for j in Js]
    near = [p for p in pts if abs(p[0] - J) <= tolerance]
    if near:
        p = min(near, key=lambda q: abs(q[0] - J))
        return p[1], p[2], p[3]
    if len(pts) >= 2 and pts[0][0] <= J <= pts[-1][0]:
        out = []
        for k in (1, 2, 3):
            xs = [p[0] for p in pts if p[k] is not None]
            ys = [p[k] for p in pts if p[k] is not None]
            out.append(float(np.interp(J, xs, ys)) if len(xs) >= 2 else None)
        return tuple(out)
    return None, None, None


# ------------------------------------------------------------- records --
def records(case):
    """The recorded points with their propeller numbers (rows of a staged run or sweep, .solver/stages.json)."""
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
        got = [r for r in doc.get('rows', []) if isinstance(r, dict) and isinstance(r.get('propeller'), dict)]
        if any(r.get('kind') == 'point' for r in got):
            got = [r for r in got if r.get('kind') == 'point']
        for r in got:
            rows.append(dict(r['propeller'], source=name, label=r.get('label'), settled=r.get('converged'),
                             failed=r.get('failed'), kept=r.get('kept', True), seconds=r.get('seconds')))
    rows.sort(key=lambda r: (r.get('J') is None, r.get('J')))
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


def _fmt(v):
    return '' if v is None else ('%.6g' % v if isinstance(v, float) else v)


def history(case, opts=None):
    """Thrust and torque against time with a running mean over one revolution (transient) or the averaging window
    (steady), and the mean's KT and 10KQ."""
    opts = dict(opts or {})
    case = Path(case)
    model = load_model(case)
    s = settings(case, model, opts)
    if s['diameter'] is None:
        s['diameter'] = measure_diameter(case, s['patches'], s['axis'], s['origin'])
    t, thrust, torque, _, _ = _series(case, model, s)
    if not len(t):
        raise PropellerError('no force records yet')
    idx = window_of(t, s)
    span = (60.0 / abs(s['rpm'])) if s['transient'] and s['rpm'] and not s.get('window') else max(t[idx[-1]] - t[idx[0]], 0.0)
    Tm, Qm = running_mean(t, thrust, span), running_mean(t, torque, span)
    n = abs(s['rpm']) / 60.0
    kt = Tm / (s['density'] * n * n * s['diameter'] ** 4) if n else Tm * np.nan
    kq = Qm / (s['density'] * n * n * s['diameter'] ** 5) if n else Qm * np.nan
    pt = point(case, model, None, None, opts)
    plt = _plt()
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(8, 7), constrained_layout=True, sharex=True)
    xl = 'time (s)' if s['transient'] else 'iteration'
    lab = 'mean over one revolution' if s['transient'] and not s.get('window') else 'mean over %.4g' % span
    a1.plot(t, thrust, color='#9ab7d8', lw=0.8, label='thrust')
    a1.plot(t, Tm, color='#1f5aa6', lw=1.6, label=lab)
    a2.plot(t, torque, color='#e2a3a3', lw=0.8, label='torque')
    a2.plot(t, Qm, color='#c62828', lw=1.6, label=lab)
    for a in (a1, a2):
        a.axvspan(t[idx[0]], t[idx[-1]], color='#f2c14e', alpha=0.15, lw=0)
    a1.set_ylabel('thrust T (N)')
    a2.set_ylabel('torque Q (N m)')
    a2.set_xlabel(xl)
    a1.set_title('Thrust: %.5g N (KT %.4g)  J %.4g, D %.4g m, %.5g rpm' % (pt['thrust'], pt['KT'], pt['J'] or float('nan'),
                 s['diameter'], s['rpm']), loc='left', fontweight='bold')
    a2.set_title('Torque: %.5g N m (10KQ %.4g), eta0 %.4g; averaged over the shaded window (%s)' % (
        pt['torque'], pt['tenKQ'], pt['eta0'] if pt['eta0'] is not None else float('nan'), pt['averaged']), loc='left', fontsize=9)
    for a in (a1, a2):
        _tidy(a)
        a.legend(fontsize=8, frameon=False)
    if len(t) > 3:
        lo = t[len(t) // 10]
        for a, y in ((a1, thrust), (a2, torque)):
            tail = y[t >= lo]
            if len(tail):
                pad = 0.1 * (np.ptp(tail) or abs(tail.mean()) or 1.0)
                a.set_ylim(tail.min() - pad, tail.max() + pad)
    buf = io.StringIO()
    wr = csv.writer(buf)
    wr.writerow(['time', 'thrust_N', 'torque_Nm', 'thrust_mean_N', 'torque_mean_Nm', 'KT_mean', 'tenKQ_mean'])
    for i in range(len(t)):
        wr.writerow(['%.9g' % t[i], '%.6g' % thrust[i], '%.6g' % torque[i], '%.6g' % Tm[i], '%.6g' % Qm[i],
                     '%.6g' % kt[i], '%.6g' % (10 * kq[i])])
    return {'png': _png(fig, int(opts.get('dpi') or 150)), 'csv': buf.getvalue(), 'point': pt}


def curve(case, opts=None):
    """KT, 10KQ and eta0 against J of the recorded points, with a reference and the differences."""
    opts = dict(opts or {})
    case = Path(case)
    rows = [r for r in records(case) if r.get('J') is not None and r.get('KT') is not None and not r.get('failed')]
    refname = opts.get('reference') or read_config(case).get('reference')
    ref = read_reference(refname) if refname else None
    if opts.get('includeLatest', True) and not rows:
        try:
            p = point(case, None, None, None, opts)
            rows = [dict(p, source='latest result', label='latest result')]
        except PropellerError:
            rows = []
    if not rows and not ref:
        raise PropellerError('no recorded points yet (a sweep of the inlet speed records them in .solver/stages.json)')
    for r in rows:
        kt, tkq, eta = reference_at(ref, r['J']) if ref else (None, None, None)
        r['KTRef'], r['tenKQRef'], r['etaRef'] = kt, tkq, eta
        r['dKT'] = r['KT'] - kt if kt is not None else None
        r['dKTPercent'] = 100.0 * (r['KT'] - kt) / abs(kt) if kt else None
        r['dtenKQ'] = r['tenKQ'] - tkq if tkq is not None else None
        r['dtenKQPercent'] = 100.0 * (r['tenKQ'] - tkq) / abs(tkq) if tkq else None
        r['deta'] = r['eta0'] - eta if eta is not None and r.get('eta0') is not None else None
    plt = _plt()
    fig, ax = plt.subplots(figsize=(8, 5.5), constrained_layout=True)
    ax2 = ax.twinx()
    if ref:
        rr = ref['rows']
        lab = Path(ref['file']).stem
        ax.plot([r['J'] for r in rr], [r['KT'] for r in rr], 'o', mfc='none', color='#1f5aa6', ms=7, label='KT ' + lab)
        ax.plot([r['J'] for r in rr if r['tenKQ'] is not None], [r['tenKQ'] for r in rr if r['tenKQ'] is not None], 's',
                mfc='none', color='#c62828', ms=7, label='10KQ ' + lab)
        ax2.plot([r['J'] for r in rr if r['eta'] is not None], [r['eta'] for r in rr if r['eta'] is not None], '^',
                 mfc='none', color='#2e7d32', ms=7, label='eta0 ' + lab)
    if rows:
        J = [r['J'] for r in rows]
        ax.plot(J, [r['KT'] for r in rows], '-o', color='#1f5aa6', ms=5, label='KT')
        ax.plot(J, [r['tenKQ'] for r in rows], '-s', color='#c62828', ms=5, label='10KQ')
        ax2.plot(J, [r.get('eta0') for r in rows], '-^', color='#2e7d32', ms=5, label='eta0')
    ax.set_xlabel('advance ratio J = V / (n D)')
    ax.set_ylabel('KT, 10KQ')
    ax2.set_ylabel('open-water efficiency eta0', color='#2e7d32')
    ax.set_ylim(bottom=0)
    ax2.set_ylim(0, 1)
    lo, hi = ax.get_xlim()
    if hi - lo < 0.2:
        # one or two points: a span of J that reads as a curve's axis, not a hundredth of it
        mid = 0.5 * (lo + hi)
        ax.set_xlim(max(0.0, mid - 0.1), mid + 0.1)
    ax.set_title(opts.get('title') or 'Open-water curve', loc='left', fontweight='bold')
    _tidy(ax)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=8, frameon=False, loc='upper right')
    cols = ['J', 'KT', 'tenKQ', 'eta0', 'thrust', 'torque', 'speed', 'rpm', 'diameter', 'KTRef', 'tenKQRef', 'etaRef',
            'dKT', 'dKTPercent', 'dtenKQ', 'dtenKQPercent', 'deta', 'thrustChangePercent', 'torqueChangePercent',
            'yPlusMax', 'yPlusMean', 'settled', 'source', 'time', 'seconds']
    buf = io.StringIO()
    wr = csv.writer(buf)
    wr.writerow(cols)
    for r in rows:
        y = r.get('yPlus') or {}
        vals = dict(r, yPlusMax=y.get('max'), yPlusMean=y.get('mean'))
        wr.writerow([_fmt(vals.get(c)) for c in cols])
    return {'png': _png(fig, int(opts.get('dpi') or 150)), 'csv': buf.getvalue(), 'rows': rows,
            'reference': ref['file'] if ref else None, 'notes': ref['notes'] if ref else []}


# --------------------------------------------------- for the GUI and the assistant --
VIEWS = {'history': history, 'curve': curve}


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


def _jsonable(o):
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, bytes):
        return base64.b64encode(o).decode()
    return str(o)


def run_view(case, view, opts=None, save=None, join=None):
    """A view for the Results tab or the assistant: 'point' (numbers), 'history' or 'curve' (PNG and CSV); saved into
    <case>/pictures/<save>.png/.csv (.json for the point) when asked. opts may carry the settings (diameter, ...);
    with opts['keep'] they are kept in system/propellerPost.json first."""
    opts = dict(opts or {})
    if view not in VIEWS and view != 'point':
        raise PropellerError('unknown view %s (point, history, curve)' % view)
    if opts.get('keep'):
        save_config(case, {k: opts.get(k) for k in KEYS})
    if join and opts.get('time'):
        join(opts['time'])
    if view == 'point':
        import stages
        t = opts.get('time') or stages.latest_time(case)
        model, start = model_for_time(case, t)
        out = point(case, model, t, start, opts)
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
    """What the Results tab shows before anything is drawn: whether this is a propeller case, the settings and where
    they come from, and the recorded points."""
    model = load_model(case)
    out = {'propeller': wants_record(case, model), 'config': read_config(case), 'records': records(case),
           'references': sorted(REFERENCES)}
    try:
        s = settings(case, model)
        out['settings'] = {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in s.items()}
    except PropellerError as e:
        out['settingsError'] = str(e)
    return json.loads(json.dumps(out, default=_jsonable))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('view', choices=['point', 'history', 'curve', 'info'])
    ap.add_argument('case')
    ap.add_argument('--time')
    ap.add_argument('--diameter', type=float)
    ap.add_argument('--reference')
    ap.add_argument('--out')
    ap.add_argument('--csv')
    ap.add_argument('--json', action='store_true')
    a = ap.parse_args(argv)
    opts = {'time': a.time, 'diameter': a.diameter, 'reference': a.reference}
    try:
        if a.view == 'info':
            out = info(a.case)
        elif a.view == 'point':
            out = run_view(a.case, 'point', opts)
        else:
            out = VIEWS[a.view](a.case, opts)
            if a.out:
                Path(a.out).write_bytes(out.pop('png'))
            else:
                out.pop('png')
            if a.csv:
                Path(a.csv).write_text(out.pop('csv'))
            else:
                out.pop('csv')
    except PropellerError as e:
        print('error: %s' % e, file=sys.stderr)
        return 2
    print(json.dumps(out, indent=1, default=_jsonable))
    return 0


if __name__ == '__main__':
    sys.exit(main())
