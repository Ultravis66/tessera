# SPDX-License-Identifier: GPL-3.0-or-later
"""Surface pressure and skin friction of a 2D NACA 0012 run against the NASA TMR data (tests/validation/data/naca0012).

    python3 tools/validation/naca0012_surface.py CASE [CASE ...] --alpha 10 --out DIR

CASE is a finished 2D run of the case naca0012_sweep (the 2D mesher: patches upper and lower, the blunt base part
of lower). The run is copied (the copy goes to DIR), its last time is written in ascii with the wall shear stress
added (OpenFOAM's foamPostProcess and foamFormatConvert: the bashrc of OPENFOAM_BASHRC, default OpenFOAM 14),
and then:
  * cp and cf along the chord on both sides (and on the base), against CFL3D SST (897 x 257 grid) and, for cp,
    the measurements of Gregory and O'Reilly and of Ladson;
  * the excess of the pressure force over the reference, split into the nose (first 5 % of the chord), the mid
    chord, the last 10 % and the blunt base, in lift and in drag; the friction drag per region likewise;
  * plots (matplotlib) and a table (CSV and Markdown) in DIR.

The reference section is the TMR one (the NACA 0012 formula on 0..1.00893, scaled to a sharp trailing edge at
x/c = 1); the case meshes the standard NACA formula on 0..1 with its blunt base. The comparison is made at the same
point of the shape: a point x of the case's section is the reference's x / 1.00893.
"""
import argparse
import csv
import os
import re
import shutil
import subprocess
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE.parent.parent / 'tests' / 'validation' / 'data' / 'naca0012'
SCALE = 1.008930411365            # the TMR section is the NACA formula on 0..SCALE, divided by SCALE
U, T2D = 6.0e6 * 1.81e-5 / 1.225, 0.1


# ------------------------------------------------------------------ reference data --
def tecplot_zones(path):
    """{zone title: array} of a TMR Tecplot-style data file."""
    zones, cur, rows = {}, None, []
    for line in open(path, errors='replace'):
        s = line.strip()
        if not s or s.startswith('#') or s.lower().startswith('variables'):
            continue
        m = re.match(r'zone.*?t\s*=\s*"([^"]*)"', s, re.I)
        if m:
            if cur is not None:
                zones[cur] = np.array(rows)
            cur, rows = m.group(1), []
            continue
        try:
            rows.append([float(v) for v in s.split()])
        except ValueError:
            pass
    if cur is not None:
        zones[cur] = np.array(rows)
    return zones


def split_surfaces(z):
    """a closed cp zone (TE -> LE -> TE) into (upper, lower), each sorted by x; upper is the side of the lower
    cp near the nose (the suction side for a positive angle)."""
    i = int(np.argmin(z[:, 0]))
    a, b = z[:i + 1], z[i:]
    a, b = a[np.argsort(a[:, 0])], b[np.argsort(b[:, 0])]
    near = lambda s: s[s[:, 0] < 0.05, 1].mean()
    return (a, b) if near(a) < near(b) else (b, a)


def reference(alpha):
    """the TMR curves at alpha (0, 10 or 15): dict of arrays (x, value)."""
    ref = {}
    cp = tecplot_zones(DATA / 'n0012cp_cfl3d_sst.dat').get('alpha=%d' % alpha)
    if cp is not None:
        ref['cp_upper'], ref['cp_lower'] = split_surfaces(cp)
    cf = tecplot_zones(DATA / 'n0012cf_cfl3d_sst.dat').get('alpha=%d, upper surface' % alpha)
    if cf is not None:
        ref['cf_upper'] = cf[np.argsort(cf[:, 0])]
    g = tecplot_zones(DATA / 'CP_Gregory_expdata.dat').get('alpha=%d' % alpha)
    if g is not None:
        ref['gregory_upper'] = g
    for k, z in tecplot_zones(DATA / 'CP_Ladson.dat').items():
        if k.startswith('Re=6 million') and abs(float(re.search(r'alpha=([\d.]+)', k).group(1)) - alpha) < 0.5:
            ref['ladson'] = z
    if alpha == 10:
        # SA, grid family II 7169 x 2049 (grid-converged), both sides: the only lower-side cf the TMR gives
        sa = tecplot_zones(DATA / 'cfl3d_cf_sa.dat')['CFL3D']
        up = sa[sa[:, 1] >= 0]
        lo = sa[sa[:, 1] < 0]
        ref['cf_sa_upper'] = up[np.argsort(up[:, 0])][:, [0, 2]]
        ref['cf_sa_lower'] = lo[np.argsort(lo[:, 0])][:, [0, 2]]
        sp = tecplot_zones(DATA / 'cfl3d_cp_sa.dat')['CFL3D']
        up, lo = sp[sp[:, 1] >= 0], sp[sp[:, 1] < 0]
        ref['cp_sa_upper'] = up[np.argsort(up[:, 0])][:, [0, 2]]
        ref['cp_sa_lower'] = lo[np.argsort(lo[:, 0])][:, [0, 2]]
    return ref


def tmr_y(x):
    return 0.594689181 * (0.298222773 * np.sqrt(x) - 0.127125232 * x - 0.357907906 * x ** 2
                          + 0.291984971 * x ** 3 - 0.105174606 * x ** 4)


def ref_pressure_forces(cpu, cpl, alpha):
    """lift and drag of a reference cp on the TMR section (closed polygon, counter-clockwise), wind axes."""
    xu, xl = cpu[:, 0], cpl[:, 0]
    P = np.vstack([np.stack([xu[::-1], tmr_y(xu[::-1])], 1), np.stack([xl[1:], -tmr_y(xl[1:])], 1)])
    cp = np.concatenate([cpu[::-1, 1], cpl[1:, 1]])
    e = np.diff(P, axis=0)
    cm = 0.5 * (cp[1:] + cp[:-1])
    F = -(cm[:, None] * np.stack([e[:, 1], -e[:, 0]], 1)).sum(0)
    a = np.radians(alpha)
    return F[1] * np.cos(a) - F[0] * np.sin(a), F[0] * np.cos(a) + F[1] * np.sin(a)


# ------------------------------------------------------------------ the run --
def _strip(t):
    return re.sub(r'//[^\n]*', '', re.sub(r'/\*.*?\*/', '', t, flags=re.S))


def _body(t, start):
    m = re.compile(r'(\d+)\s*\(').search(t, start)
    i = j = m.end()
    depth = 1
    while depth:
        depth += {'(': 1, ')': -1}.get(t[j], 0)
        j += 1
    return int(m.group(1)), t[i:j - 1]


def _read(path):
    t = _strip(open(path).read())
    return t, t.find('}', t.find('FoamFile')) + 1


def _vectors(b):
    return np.array([[float(v) for v in s.split()] for s in re.findall(r'\(([^()]+)\)', b)])


def prepare(case, out):
    """a copy of the run's mesh and last time, in ascii, with the wall shear stress; returns (copy, time)."""
    case, out = Path(case), Path(out)
    times = sorted((d for d in case.iterdir() if re.fullmatch(r'[\d.eE+-]+', d.name) and float(d.name) > 0), key=lambda d: float(d.name))
    t = times[-1].name
    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)
    for d in ('constant', 'system', t):
        shutil.copytree(case / d, out / d)
    bashrc = os.environ.get('OPENFOAM_BASHRC', '/opt/openfoam14/etc/bashrc')
    cmd = ('source %s >/dev/null 2>&1; foamDictionary -entry writeFormat -set ascii system/controlDict >/dev/null && '
           'foamPostProcess -solver incompressibleFluid -func wallShearStress -latestTime > log.wss 2>&1 && '
           'foamFormatConvert -constant -noFunctionObjects > log.convert 2>&1') % bashrc
    subprocess.run(['bash', '-c', cmd], cwd=out, check=True)
    return out, t


def wall(case, t, alpha):
    """per wall face: side ('upper', 'lower', 'base'), body-frame x, wind-frame area vector (out of the fluid),
    cp, and the friction force on the body per unit q (wind frame)."""
    tp, i = _read(case / 'constant/polyMesh/points')
    P = _vectors(_body(tp, i)[1])
    tf, i = _read(case / 'constant/polyMesh/faces')
    F = [[int(v) for v in s.split()] for s in re.findall(r'\d+\s*\(([^()]+)\)', _body(tf, i)[1])]
    to, i = _read(case / 'constant/polyMesh/owner')
    own = np.array(_body(to, i)[1].split(), int)
    tb = _strip(open(case / 'constant/polyMesh/boundary').read())
    bnd = {m.group(1): dict(re.findall(r'(\w+)\s+([^;]+);', m.group(2))) for m in re.finditer(r'(\w+)\s*\{([^}]*)\}', tb)}
    tpf, i = _read(case / t / 'p')
    p = np.array(_body(tpf, tpf.find('internalField'))[1].split(), float)
    tw = _strip(open(case / t / 'wallShearStress').read())
    a = np.radians(alpha)
    rot = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])       # wind -> body (undo the nose-up turn)
    out = []
    for patch in ('upper', 'lower'):
        n, s = int(bnd[patch]['nFaces']), int(bnd[patch]['startFace'])
        k = re.compile(r'\b%s\s*\{' % patch).search(tw, tw.find('boundaryField')).end()
        w = _vectors(_body(tw, re.search(r'\bvalue\s+nonuniform', tw[k:]).end() + k)[1])
        for j in range(n):
            f = F[s + j]
            q = P[f]
            c = q.mean(0)
            A = np.zeros(3)
            for m in range(len(f)):
                A += 0.5 * np.cross(q[m] - c, q[(m + 1) % len(f)] - c)
            xb = rot @ (c[:2] - [0.25, 0.0]) + [0.25, 0.0]
            nb = rot @ A[:2] / np.linalg.norm(A[:2])
            side = patch
            if patch == 'lower' and xb[0] > 0.995 and nb[0] < -0.9:       # A points into the body: base faces point -x
                side = 'base'
            out.append((side, xb[0], xb[1], A[0], A[1], p[own[s + j]] / (0.5 * U ** 2),
                        -w[j, 0] * np.linalg.norm(A) / (0.5 * U ** 2), -w[j, 1] * np.linalg.norm(A) / (0.5 * U ** 2),
                        (rot @ (-w[j, :2]))[0] / (0.5 * U ** 2)))
    dt = [('side', 'U5'), ('x', float), ('y', float), ('Ax', float), ('Ay', float), ('cp', float), ('fx', float), ('fy', float), ('cfx', float)]
    return np.array(out, dtype=dt)


REGIONS = (('nose (x/c < 0.05)', 0.0, 0.05), ('mid chord (0.05 to 0.9)', 0.05, 0.9),
           ('last 10 % (0.9 to the trailing edge)', 0.9, 1.0 / SCALE))
TAIL = ('reference tail beyond the case\'s base (x/c 0.991 to 1)', 1.0 / SCALE, 1.01)


def side_forces(x, cp, upper, alpha):
    """per-segment lift and drag (wind axes) of cp on one side of the TMR section, points sorted by x; returns
    (segment mid x, L, D)."""
    y = tmr_y(x) * (1 if upper else -1)
    P = np.stack([x, y], 1)
    e = (P[:-1] - P[1:]) if upper else (P[1:] - P[:-1])        # counter-clockwise: the upper side runs nose-wards
    cm = 0.5 * (cp[1:] + cp[:-1])
    F = -cm[:, None] * np.stack([e[:, 1], -e[:, 0]], 1)
    a = np.radians(alpha)
    return 0.5 * (x[1:] + x[:-1]), F[:, 1] * np.cos(a) - F[:, 0] * np.sin(a), F[:, 0] * np.cos(a) + F[:, 1] * np.sin(a)


def budget(W, ref, alpha):
    """Where the pressure force differs from the reference. Both cp distributions are integrated on the same
    (reference) section and the same points (the reference's own), so the difference by region is the difference
    of the distributions alone; the case's cp is taken at the same point of the shape (x / SCALE). The rows on
    the case's own faces (Cl_p_own, Cd_p_own) give the totals as the run's force; the difference between the two
    (the case's longer chord, 1.00893 of the reference section's scale, and the faces' own geometry) is a row of
    its own. Friction: the run's own friction drag by region (from its faces)."""
    area = 1.0 * T2D
    acc = {r[0]: dict(L=0.0, D=0.0, Lr=0.0, Dr=0.0) for r in REGIONS + (TAIL,)}
    for side in ('upper', 'lower'):
        rx, rc = ref['cp_' + side][:, 0], ref['cp_' + side][:, 1]
        s = W[W['side'] == side]
        s = s[np.argsort(s['x'])]
        xs = s['x'] / SCALE
        mine = np.interp(rx, xs, s['cp'])
        xm, Lr, Dr = side_forces(rx, rc, side == 'upper', alpha)
        _, L, D = side_forces(rx, mine, side == 'upper', alpha)
        for lab, x0, x1 in REGIONS + (TAIL,):
            m = (xm >= x0) & (xm < x1)
            acc[lab]['Lr'] += Lr[m].sum()
            acc[lab]['Dr'] += Dr[m].sum()
            if lab != TAIL[0]:
                acc[lab]['L'] += L[m].sum()
                acc[lab]['D'] += D[m].sum()
    rows = []
    for lab, x0, x1 in REGIONS + (TAIL,):
        X0, X1 = x0 * SCALE, x1 * SCALE
        m = np.isin(W['side'], ['upper', 'lower']) & (W['x'] >= X0) & (W['x'] < X1)
        own_L = (W['cp'][m] * W['Ay'][m]).sum() / area
        own_D = (W['cp'][m] * W['Ax'][m]).sum() / area
        a = acc[lab]
        rows.append({'region': lab, 'Cl_p': a['L'], 'Cl_p_ref': a['Lr'], 'dCl': a['L'] - a['Lr'], 'Cd_p': a['D'], 'Cd_p_ref': a['Dr'],
                     'dCd_p': a['D'] - a['Dr'], 'Cl_p_own': own_L, 'Cd_p_own': own_D, 'Cd_f': W['fx'][m].sum() / area})
    m = W['side'] == 'base'
    Lb, Db = (W['cp'][m] * W['Ay'][m]).sum() / area, (W['cp'][m] * W['Ax'][m]).sum() / area
    rows.append({'region': 'blunt base (the case only)', 'Cl_p': Lb, 'Cl_p_ref': 0.0, 'dCl': Lb, 'Cd_p': Db, 'Cd_p_ref': 0.0, 'dCd_p': Db,
                 'Cl_p_own': Lb, 'Cd_p_own': Db, 'Cd_f': W['fx'][m].sum() / area})
    tot = {'region': 'total'}
    for k in rows[0]:
        if k != 'region':
            tot[k] = sum(r[k] for r in rows)
    geo = {'region': 'chord and faces (own faces minus reference section)', 'Cl_p': 0.0, 'Cl_p_ref': 0.0, 'dCl': tot['Cl_p_own'] - tot['Cl_p'],
           'Cd_p': 0.0, 'Cd_p_ref': 0.0, 'dCd_p': tot['Cd_p_own'] - tot['Cd_p'], 'Cl_p_own': 0.0, 'Cd_p_own': 0.0, 'Cd_f': 0.0}
    rows.append(geo)
    rows.append(tot)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('cases', nargs='+')
    ap.add_argument('--alpha', type=float, default=10)
    ap.add_argument('--out', required=True)
    ap.add_argument('--labels', nargs='*')
    a = ap.parse_args()
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    aref = int(round(a.alpha))
    ref = reference(aref) if aref in (0, 10, 15) else reference(10)
    Lr, Dr = ref_pressure_forces(ref['cp_upper'], ref['cp_lower'], aref)
    lines = ['Reference (CFL3D SST, 897 x 257) cp integrated on the TMR section: Cl_p %.4f, Cd_p %.5f' % (Lr, Dr)]
    runs = []
    for k, c in enumerate(a.cases):
        lab = a.labels[k] if a.labels and k < len(a.labels) else Path(c).name
        cp_, t = prepare(c, out / ('ascii_' + lab))
        W = wall(cp_, t, a.alpha)
        runs.append((lab, W))
        np.save(out / ('wall_%s.npy' % lab), W)
        rows = budget(W, ref, aref)
        with open(out / ('budget_%s.csv' % lab), 'w', newline='') as fh:
            wr = csv.DictWriter(fh, fieldnames=list(rows[0]))
            wr.writeheader()
            wr.writerows(rows)
        lines += ['', '%s (time %s): pressure Cl %.4f, Cd_p %.5f, friction Cd_f %.5f (own faces)' % (lab, t, rows[-1]['Cl_p_own'], rows[-1]['Cd_p_own'], rows[-1]['Cd_f']),
                  'Cl_p, Cd_p: the case\'s cp on the reference section; *_own: on the case\'s own faces; d*: case minus reference',
                  '| region | Cl_p | Cl_p ref | dCl | Cd_p | Cd_p ref | dCd_p | Cl_p own | Cd_p own | Cd_f own |', '|---|---|---|---|---|---|---|---|---|---|']
        lines += ['| %s | %.4f | %.4f | %+.4f | %.5f | %.5f | %+.5f | %.4f | %.5f | %.5f |' % (
            r['region'], r['Cl_p'], r['Cl_p_ref'], r['dCl'], r['Cd_p'], r['Cd_p_ref'], r['dCd_p'], r['Cl_p_own'], r['Cd_p_own'], r['Cd_f']) for r in rows]
        up = W[W['side'] == 'upper']
        up = up[np.argsort(up['x'])]
        i = int(np.argmin(up['cp']))
        lo = W[W['side'] == 'lower']
        lo = lo[np.argsort(lo['x'])]
        base = W[W['side'] == 'base']
        ru = ref['cp_upper']
        j = int(np.argmin(ru[:, 1]))
        lines += ['', 'suction peak: %.3f at x/c %.4f (reference %.3f at %.4f, on the reference chord: x/c %.4f here)' % (up['cp'][i], up['x'][i], ru[j, 1], ru[j, 0], up['x'][i] / SCALE),
                  'trailing edge: cp upper %.3f, lower %.3f at the last faces (x/c %.4f, %.4f); base cp mean %.3f (%d faces); reference cp at x/c 1: %.3f / %.3f' % (
                      up['cp'][-1], lo['cp'][-1], up['x'][-1], lo['x'][-1], base['cp'].mean() if len(base) else float('nan'), len(base), ref['cp_upper'][-1, 1], ref['cp_lower'][-1, 1]),
                  'smallest cf_x upper %.2e (x/c %.3f), lower %.2e: %s' % (up['cfx'].min(), up['x'][np.argmin(up['cfx'])], lo['cfx'][lo['x'] > 0.05].min(),
                                                                     'no separation' if up['cfx'][up['x'] > 0.05].min() > 0 and lo['cfx'][lo['x'] > 0.05].min() > 0 else 'reversed flow')]
    (out / 'summary.md').write_text('\n'.join(lines) + '\n')
    print('\n'.join(lines))
    # plots
    fig, ax = plt.subplots(1, 2, figsize=(13, 5))
    for side, st in (('upper', '-'), ('lower', '--')):
        ax[0].plot(ref['cp_' + side][:, 0], ref['cp_' + side][:, 1], 'k' + st, lw=1.2, label='CFL3D SST %s' % side)
    if 'gregory_upper' in ref:
        ax[0].plot(ref['gregory_upper'][:, 0], ref['gregory_upper'][:, 1], 'ks', ms=4, mfc='none', label='Gregory & O\'Reilly (upper)')
    if 'ladson' in ref:
        ax[0].plot(ref['ladson'][:, 0], ref['ladson'][:, 1], 'k^', ms=4, mfc='none', label='Ladson (M 0.3, untripped)')
    for k, (lab, W) in enumerate(runs):
        col = 'C%d' % k
        for side, st in (('upper', '-'), ('lower', '--')):
            s = W[W['side'] == side]
            s = s[np.argsort(s['x'])]
            ax[0].plot(s['x'] / SCALE, s['cp'], col + st, lw=1, label='%s %s' % (lab, side))
    ax[0].invert_yaxis()
    ax[0].set_xlabel('x/c (reference chord)')
    ax[0].set_ylabel('cp')
    ax[0].legend(fontsize=7)
    ax[0].set_title('cp, alpha %g' % a.alpha)
    for k, (lab, W) in enumerate(runs):
        s = W[W['side'] == 'upper']
        s = s[np.argsort(s['x'])]
        ax[1].plot(s['x'] / SCALE, s['cp'] - np.interp(s['x'] / SCALE, ref['cp_upper'][:, 0], ref['cp_upper'][:, 1]), 'C%d-' % k, lw=1, label='%s upper' % lab)
        s = W[W['side'] == 'lower']
        s = s[np.argsort(s['x'])]
        ax[1].plot(s['x'] / SCALE, s['cp'] - np.interp(s['x'] / SCALE, ref['cp_lower'][:, 0], ref['cp_lower'][:, 1]), 'C%d--' % k, lw=1, label='%s lower' % lab)
    ax[1].axhline(0, color='k', lw=0.5)
    ax[1].set_xlabel('x/c (reference chord)')
    ax[1].set_ylabel('cp - cp(CFL3D SST)')
    ax[1].legend(fontsize=7)
    ax[1].set_title('cp difference')
    fig.tight_layout()
    fig.savefig(out / 'cp.png', dpi=130)
    for xl, name in (((0, 0.06), 'cp_nose.png'), ((0.85, 1.0), 'cp_te.png')):
        for axx in ax:
            axx.set_xlim(*xl)
        ax[0].autoscale(axis='y')
        fig.savefig(out / name, dpi=130)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(8, 5))
    if 'cf_upper' in ref:
        ax.plot(ref['cf_upper'][:, 0], ref['cf_upper'][:, 1], 'k-', lw=1.2, label='CFL3D SST upper (897 x 257)')
    if 'cf_sa_lower' in ref:
        ax.plot(ref['cf_sa_upper'][:, 0], ref['cf_sa_upper'][:, 1], 'k:', lw=1, label='CFL3D SA upper (7169 x 2049)')
        ax.plot(ref['cf_sa_lower'][:, 0], ref['cf_sa_lower'][:, 1], 'k--', lw=1, label='CFL3D SA lower (7169 x 2049)')
    for k, (lab, W) in enumerate(runs):
        for side, st in (('upper', '-'), ('lower', '--')):
            s = W[W['side'] == side]
            s = s[np.argsort(s['x'])]
            ax.plot(s['x'] / SCALE, s['cfx'], 'C%d%s' % (k, st), lw=1, label='%s %s' % (lab, side))
    ax.set_ylim(-0.002, 0.03)
    ax.set_xlabel('x/c (reference chord)')
    ax.set_ylabel('cf (x component, body axes)')
    ax.legend(fontsize=7)
    ax.set_title('skin friction, alpha %g' % a.alpha)
    fig.tight_layout()
    fig.savefig(out / 'cf.png', dpi=130)
    ax.set_ylim(0, 0.008)
    fig.savefig(out / 'cf_zoom.png', dpi=130)
    plt.close(fig)


if __name__ == '__main__':
    main()
