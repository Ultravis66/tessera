# SPDX-License-Identifier: GPL-3.0-or-later
"""Sajben transonic diffuser, air: a normal shock on turbulent wall layers, against measured wall pressures.

Every reference number comes from the NASA Glenn NPARC Alliance Validation Archive (fetched 2026-11-26);
the files are kept unchanged in tests/validation/data/sajben_diffuser/ (SOURCES.txt there: URLs, sha256).

  * Flow conditions: case page "Sajben Transonic Diffuser",
    https://www.grc.nasa.gov/www/wind/valid/transdif/transdif.html, Table 1: total pressure 19.58 psia,
    total temperature 500.0 R, outflow static pressure 16.05 psia (weak shock) and 14.10 psia (strong
    shock). Study #2 (transdif02/transdif02.html) names the cases by R = exit static / inflow total pressure:
    0.82 (weak) and 0.72 (strong); 16.05 / 19.58 = 0.820 and 14.10 / 19.58 = 0.720.
  * Geometry: the case page gives no formula; it gives the walls as the J1 and JMAX lines of its 81 x 51
    grid, files lower.pts and upper.pts (inches, x from the throat). Throat height 1.7322 in (44 mm,
    0.14435 ft) at x = 0. The analytic wall formula with tabulated constants found in the original papers
    is NOT on the archive and was not used (not found in any fetchable source; not typed in from memory).
    The top wall here is a monotone cubic (PCHIP) through the 81 archive points; the bottom wall is flat.
    Check values (`geometry_checks`): inlet x/h* = -4.040 and exit 8.650 (Study #5: outflow at x/h* 8.65;
    data headers: 8.649), inlet height 1.411 h* and exit height 1.500 h* (Study #2: entrance-to-throat area
    ratio 1.4, exit-to-throat 1.5), smallest height 1.000 h* (the archive's minimum point is at x = -0.039 in).
  * Measured wall pressures: Study #2, Table 2, files sajwpres.data (weak) and sajspres.data (strong): p/p0
    on the top and bottom walls against x/h*. Velocity profiles: sajwvel.data, sajsvel.data (kept, written
    beside the computed profiles, not graded).
  * Tolerance basis: Study #3, Table 5 (WIND 5.182, Spalart-Allmaras and SST, weak shock), files
    p.bot.5sa.gen, p.top.5sa.gen, p.bot.5sst.gen, p.top.5sst.gen: computed wall pressures the archive calls
    in "generally good agreement" with the data. With this case's own measures they give (`archive_rans`):
    shock shifts -0.04 to +0.18 h*, RMS of p/p0 0.010 to 0.027. Study #2: "the WIND SST model ... predicts
    the shock to occur roughly three grid points too far upstream" (strong shock); three points of the
    archive grid at the shock are 3 x 0.0785 h* = 0.24 h*.

Not from a source, and said so: the turbulence at the inlet (2 % intensity, length scale 7 % of the inlet
height: the archive's computations start from uniform inflow and give no inflow turbulence), and the mesh.
"""
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator
import geom

TITLE = 'Sajben transonic diffuser, air, normal shock on turbulent wall layers (measured wall pressures)'
ABOUT = '''
A two-dimensional converging-diverging duct: flat bottom wall, contoured top wall, throat height
h* = 44 mm (1.7322 in), inlet at x = -4.04 h*, exit at 8.65 h*, heights 1.41 h* at the inlet and 1.5 h*
at the exit (2D as a slab with symmetry faces). Air from 19.58 psia (135.0 kPa) and 500 R (277.8 K)
total; the exit static pressure is R times that: R = 0.82 gives a weak shock just behind the throat
(Mach about 1.3 ahead of it), R = 0.72 a strong shock further downstream that separates the top
wall's boundary layer. No-slip walls, k-omega SST with wall functions, density-based solver, steady
state by pseudo-time marching. Compared with the measurements of Sajben, Bogar and Kroutil: where the
wall pressure rises most steeply (shock position) on the top and bottom walls, and the RMS difference of
the wall p/p0 over all measured points. Computed and measured wall pressures are in result.json
(pw_<wall>@<x/h*> at the measured points) and in wall_pressure.csv of each variant.
'''
REFERENCE = ('Measurements: NASA Glenn NPARC Alliance Validation Archive, "Sajben Transonic Diffuser" '
             '(https://www.grc.nasa.gov/www/wind/valid/transdif/transdif.html; conditions Table 1; walls lower.pts, '
             'upper.pts) and its Study #2 (transdif02: sajwpres.data, sajspres.data, Bogar, Sajben and Kroutil, '
             'AIAA J. 21(9) 1983). Tolerances from the archive\'s own RANS results (Study #3, WIND SA and SST: '
             'shock within -0.04 to +0.18 h*, RMS p/p0 0.010 to 0.027) and Study #2 (SST shock three grid points, '
             '0.24 h*, upstream on the strong case). Copies in tests/validation/data/sajben_diffuser.')

DATA = Path(__file__).resolve().parents[1] / 'data' / 'sajben_diffuser'
INCH = 0.0254
HT = 1.7322 * INCH                              # throat height h*, m (case page)
PSI = 6894.757293168                            # Pa per psi
P0 = 19.58 * PSI                                # inflow total pressure (case page, Table 1)
T0 = 500.0 / 1.8                                # 500 R
PB_WEAK, PB_STRONG = 16.05 * PSI, 14.10 * PSI   # outflow static pressures (case page, Table 1)
R_WEAK, R_STRONG = PB_WEAK / P0, PB_STRONG / P0
M_IN = 0.46                                     # inflow Mach number (Study #1 text; Study #3, Table 1)
U_IN = M_IN * np.sqrt(1.4 * 287.05 * T0 / (1 + 0.2 * M_IN ** 2))     # 150.6 m/s
SHOCK_WINDOW = (0.0, 5.0)                       # x/h* searched for the steepest rise: from the throat to 5 h*
GRID_DX = 0.0785                                # x/h* spacing of the archive's grid at the shock (from lower.pts)
BIN = 0.01                                      # x/h* bins of the computed wall curve (0.44 mm; the finest cells are 0.9 mm)


# ---------------------------------------------------------------- the source's data --
def _rows(name):
    rows = []
    for line in (DATA / name).read_text().splitlines():
        s = line.strip()
        if s and s[0] in '-+.0123456789':
            rows.append([float(v) for v in s.split()])
    return rows


def _dedupe(x, p):
    """The data files pad the shorter column by repeating its last row (8.649 on the bottom wall)."""
    x, p = np.asarray(x, float), np.asarray(p, float)
    keep = np.r_[True, (np.diff(x) != 0) | (np.diff(p) != 0)]
    return x[keep], p[keep]


def measured(case):
    """Measured wall pressures {'bottom': (x/h*, p/p0), 'top': (...)} of 'weak' or 'strong'.
    The rows commented out in the file (taps beyond the exit, x/h* > 10) are not read."""
    a = np.array(_rows({'weak': 'sajwpres.data', 'strong': 'sajspres.data'}[case]))
    return {'bottom': _dedupe(a[:, 0], a[:, 1]), 'top': _dedupe(a[:, 2], a[:, 3])}


def measured_velocity(case):
    """Measured axial velocity profiles {x/h*: (y/H, u m/s)}; H is the local duct height."""
    name = {'weak': 'sajwvel.data', 'strong': 'sajsvel.data'}[case]
    a = np.array([r for r in _rows(name) if len(r) == 9])
    return {xs: (a[:, 1 + 2 * k], a[:, 2 + 2 * k]) for k, xs in enumerate((2.882, 4.611, 6.340, 7.493))}


def walls():
    """The archive's wall points in x/h*: (x, y_bottom), (x, y_top)."""
    lo, up = np.loadtxt(DATA / 'lower.pts'), np.loadtxt(DATA / 'upper.pts')
    return lo / 1.7322, up / 1.7322


_UP = walls()[1]
TOP = PchipInterpolator(_UP[:, 0], _UP[:, 1])   # top wall height y/h*(x/h*), through the 81 archive points
X_IN, X_OUT = float(_UP[0, 0]), float(_UP[-1, 0])


def height(xh):
    """Duct height over h* at x/h* (the bottom wall is y = 0)."""
    return TOP(np.clip(np.asarray(xh, float), X_IN, X_OUT))


def geometry_checks():
    """The geometry's numbers against what the archive states (see the module text)."""
    xs = np.linspace(X_IN, X_OUT, 20001)
    hs = height(xs)
    i = int(np.argmin(hs))
    return {'x_inlet': X_IN, 'x_exit': X_OUT, 'h_inlet': float(hs[0]), 'h_exit': float(hs[-1]),
            'h_min': float(hs[i]), 'x_h_min': float(xs[i]), 'h_at_0': float(height(0.0)),
            'throat_m': HT, 'bottom_flat': float(np.abs(walls()[0][:, 1]).max())}


# ------------------------------------------------------------------------- measures --
def shock_position(x, p, window=SHOCK_WINDOW):
    """x/h* where the wall pressure rises most steeply: the middle of the steepest segment between
    neighbouring points, within window. The same function for the measured taps and the computed curve."""
    x, p = np.asarray(x, float), np.asarray(p, float)
    o = np.argsort(x, kind='stable')
    x, p = x[o], p[o]
    m = (x >= window[0]) & (x <= window[1]) & np.isfinite(p)
    x, p = x[m], p[m]
    if len(x) < 2:
        return None
    dx = np.diff(x)
    ok = dx > 0
    s = np.where(ok, np.diff(p) / np.where(ok, dx, 1.0), -np.inf)
    i = int(np.argmax(s))
    return float(0.5 * (x[i] + x[i + 1]))


def rms_difference(xc, pc, xm, pm):
    """RMS of computed minus measured p/p0 at the measured points, the computed curve interpolated
    linearly; measured points more than 0.05 h* outside the computed curve are left out."""
    xc, pc, xm, pm = (np.asarray(a, float) for a in (xc, pc, xm, pm))
    o = np.argsort(xc)
    xc, pc = xc[o], pc[o]
    m = (xm >= xc[0] - 0.05) & (xm <= xc[-1] + 0.05)
    if not m.any():
        return None
    return float(np.sqrt(np.mean((np.interp(xm[m], xc, pc) - pm[m]) ** 2)))


def _gen(name):
    lines = (DATA / name).read_text().splitlines()
    i = next(k for k, l in enumerate(lines) if l.strip().startswith('ZONE'))
    n = int(lines[i + 1])
    return np.array([[float(v) for v in lines[j].split()] for j in range(i + 2, i + 2 + n)])


def archive_rans():
    """The archive's RANS results (WIND 5.182, Study #3, weak shock) measured as this case measures its runs."""
    data = measured('weak')
    out = {}
    for model in ('5sa', '5sst'):
        for wall, short in (('bottom', 'bot'), ('top', 'top')):
            g = _gen('p.%s.%s.gen' % (short, model))
            xm, pm = data[wall]
            out[(model, wall)] = (shock_position(g[:, 0], g[:, 1]) - shock_position(xm, pm), rms_difference(g[:, 0], g[:, 1], xm, pm))
    return out


def _expected(case):
    """The comparison of a weak- or strong-shock variant. Shock positions: the measured position, within
    0.25 h* (the archive's RANS results: -0.04 to +0.18 h* on the weak case; SST three grid points, 0.24 h*,
    upstream on the strong case; the runner's tolerance is a fraction of the reference, so 0.25 h* is
    divided by it). RMS of p/p0: reference 0, so the runner compares the value itself with the tolerance,
    0.03 (the archive's RANS results: 0.010 to 0.027). Fixed 2026-11-26 before any run of this case."""
    data = measured(case)
    xb, xt = shock_position(*data['bottom']), shock_position(*data['top'])
    return {'shock_x_bottom': (xb, 0.25 / xb, 'x/h*'), 'shock_x_top': (xt, 0.25 / xt, 'x/h*'),
            'p_rms_bottom': (0.0, 0.03, 'p/p0'), 'p_rms_top': (0.0, 0.03, 'p/p0')}


EXPECTED = _expected('weak')
EXPECTED_STRONG = _expected('strong')


# ------------------------------------------------------------------------- geometry --
def geometry(v):
    """The duct in metres, x from the throat, the bottom wall at y = 0, a slab from z = 0 to t."""
    t = v['t']
    xs = np.linspace(X_IN, X_OUT, int(np.ceil((X_OUT - X_IN) * HT / (t / 4))) + 1)    # top wall points every t/4
    top = [(x * HT, float(height(x)) * HT) for x in xs[::-1]]
    poly = [(X_IN * HT, 0.0), (X_OUT * HT, 0.0)] + top
    names = ['bottom', 'outlet'] + ['top'] * (len(top) - 2) + ['top', 'inlet']
    return geom.extrude(poly, names[:len(poly)], t, h=t / 2, wall_names=('top', 'bottom'))


def wall_layers(first, ratio, n):
    """Offset layers on both walls: first cell `first`, growth `ratio`, n layers."""
    one = {'nLayers': n, 'thicknessRatio': ratio, 'maxFirstLayerThickness': first}
    return {'boundaryLayerArchitecture': 'offsetLayers', 'patchBoundaryLayers': {'top': dict(one), 'bottom': dict(one)}}


BASE_SETUP = {
    'physics.flow': 'supersonic', 'physics.inviscid': False, 'physics.turbulence': 'kOmegaSST', 'physics.fluid': 'air',
    'boundaries.inlet.role': 'totalPressureInlet', 'boundaries.inlet.p0': P0, 'boundaries.inlet.T0': T0,
    # inflow turbulence: not given by the archive (its computations start from uniform flow); 2 % and 7 % of the
    # inlet height (62 mm) as the nozzle's viscous variants take 7 % of their throat diameter
    'boundaries.inlet.intensity': 0.02, 'boundaries.inlet.lengthScale': 0.0043,
    'boundaries.outlet.role': 'pressureOutlet', 'boundaries.outlet.p': PB_WEAK, 'boundaries.outlet.T': T0,
    'boundaries.top.role': 'wall', 'boundaries.bottom.role': 'wall', 'boundaries.front.role': 'symmetry',
    # the steady stop watches the monitored values; the mass flow is set by the choked throat and settles while
    # the shock may still creep, so the mean pressure on both walls is watched too (a shock 0.1 h* further
    # moves it by about 0.1 %), over 2000 steps instead of 300
    'monitors.yPlus': True, 'monitors.pressurePatches': ['top', 'bottom'], 'run.steadyWindow': 2000,
    # starting speed: the archive's inflow Mach number 0.46 (Study #1 and #3) at 500 R total, 150 m/s; it is also
    # the speed AUSM+-up takes its reference Mach number from (0.45) when the inlet gives no speed
    # starting pressure: half the inlet's total pressure, under both exit pressures. Started at the exit pressure,
    # a coarse throwaway mesh (6 mm cells) was choked after 3800 steps but had no supersonic flow yet (smallest
    # wall p/p0 0.60); started at 0.5 p0 it had a supersonic pocket (smallest p/p0 0.43) and the shock at 1.39 h*
    # after the same steps, and on 8 mm cells the mass flow had settled (in and out within 1 %) by about 4000
    # steps (2026-11-26). The archive's computations also start the shock from a low exit pressure (Study #1, #2);
    # here that is done by the starting field, as the runner's stages rewrite the system files but not the
    # boundary values of the saved fields.
    'initial.U': [U_IN, 0, 0], 'initial.p': 0.5 * P0, 'initial.T': T0, 'numerics.pseudoCo': 0.5,
    # steps: about 4000 on 8 mm cells (70 along the duct) until the mass flow settled; the local pseudo-time step
    # goes with the cell size, so 6.4 times as many on 1.25 mm cells: 26 000, taken as 30 000 (the steady stop
    # ends the run sooner when the monitored values have settled)
    'run.iterations': 30000, 'run.writeEvery': 30000,
}
STRONG = {'boundaries.outlet.p': PB_STRONG}
# Wall functions as the nozzle's and the ramp's viscous variants. First cell 0.1 mm: its centre at y+ about 25
# in the inlet duct and about 45 at the throat (estimated: Cf 0.003, Mach 0.46 and 1.3); 12 layers, ratio 1.25,
# stack 5.3 mm, the last layer 1.16 mm against the 1.25 mm cells (a flat-plate turbulent layer from the inlet
# is about 4 mm thick at the throat). The slab is four cells thick, as the ramp's.
VARIANTS = [
    # time limit: 139 000 cells x 30 000 steps at the speed of nozzle_shock h010_bl on 16 cores (0.54 microseconds
    # per cell and step: 38 minutes), doubled
    {'name': 'weak_h00125_bl', 't': 0.005, 'cores': 16, 'solveMinutes': 75,
     'mesh': {'maxCellSize': 0.00125, 'boundaryLayers': wall_layers(1e-4, 1.25, 12)},
     'note': 'R = 0.82 (weak shock), cells 1.25 mm (35 across the throat), snapped mesh (cartesianMesh, slab four cells thick, '
             'symmetry sides) with offset layers on both walls: 12 layers, first cell 0.1 mm, ratio 1.25 (stack 5.3 mm); '
             'k-omega SST with wall functions; central face flux (shockFluid)'},
]
# the base variant with an upwind face flux of the density-based add-on densityFluid (numerics.densityFlux;
# the central flux smears boundary layers: see nozzle_shock), then the strong shock with it
_b = VARIANTS[0]
VARIANTS.append(dict(_b, name='weak_h00125_bl_ausm', setup={'numerics.densityFlux': 'ausm'}, solveMinutes=2 * _b['solveMinutes'],
                     note=_b['note'].replace('central face flux (shockFluid)', 'face flux AUSM+-up (densityFluid)')))
VARIANTS.append(dict(_b, name='strong_h00125_bl_ausm', setup=dict(STRONG, **{'numerics.densityFlux': 'ausm'}),
                     solveMinutes=2 * _b['solveMinutes'], expected=EXPECTED_STRONG,
                     note=_b['note'].replace('R = 0.82 (weak shock)', 'R = 0.72 (strong shock)')
                                    .replace('central face flux (shockFluid)', 'face flux AUSM+-up (densityFluid)')))
# implicit steps with the automatic Courant number (numerics.densityStepping implicit; it starts at cflStart,
# keeps between cflMin and cflMax; tests/solver/density_based/run.py), the same step count as the explicit twin
_a = [v for v in VARIANTS if v['name'] == 'weak_h00125_bl_ausm'][0]
VARIANTS.append(dict(_a, name='weak_h00125_bl_ausm_cfl',
                     setup=dict(_a['setup'], **{'numerics.densityStepping': 'implicit', 'numerics.cflStart': 2.0,
                                                'numerics.cflMin': 1.0, 'numerics.cflMax': 20.0}),
                     note=_a['note'] + '; implicit steps, Courant number from 2, between 1 and 20'))
# finer: cells 0.9 mm, first cell 0.07 mm (centre at y+ about 18 to 32), 13 layers, ratio 1.25 (stack 4.9 mm);
# 247 000 cells, 1.4 times the steps (40 000); AUSM+-up at 0.82 microseconds per cell and step (nozzle_shock
# h010_bl_ausm): 135 minutes, doubled
VARIANTS.append({'name': 'weak_h0009_bl_ausm', 't': 0.0036, 'cores': 16, 'solveMinutes': 270,
                'mesh': {'maxCellSize': 0.0009, 'boundaryLayers': wall_layers(7e-5, 1.25, 13)},
                'setup': {'numerics.densityFlux': 'ausm', 'run.iterations': 40000, 'run.writeEvery': 40000},
                'note': 'R = 0.82, cells 0.9 mm (49 across the throat), snapped mesh with offset layers: 13 layers, first cell 0.07 mm, '
                        'ratio 1.25 (stack 4.9 mm); k-omega SST with wall functions; face flux AUSM+-up (densityFluid)'})


# ----------------------------------------------------------------------------- post --
def _wall_curve(ctx, wall, bin_h):
    """Computed wall p/p0 against x/h*: the wall faces' values, area-weighted over the slab's width in
    bins of bin_h (x/h*)."""
    X, p, A = ctx.patch_cells('p', wall, areas=True)
    xh = X[:, 0] / HT
    k = np.floor((xh - X_IN) / bin_h).astype(int)
    xs, ps = [], []
    for b in np.unique(k):
        s = k == b
        w = A[s].sum()
        if w > 0:
            xs.append(float((xh[s] * A[s]).sum() / w))
            ps.append(float((p[s] * A[s]).sum() / w) / P0)
    return np.array(xs), np.array(ps)


def post(ctx):
    pb = float(ctx.model['boundaries']['outlet']['p'])
    case = 'strong' if abs(pb - PB_STRONG) < abs(pb - PB_WEAK) else 'weak'
    data = measured(case)
    out, rows = {}, ['wall,x_over_h,p_over_p0,source']
    for wall in ('bottom', 'top'):
        xc, pc = _wall_curve(ctx, wall, BIN)
        xm, pm = data[wall]
        xs = shock_position(xc, pc) if len(xc) > 1 else None
        out['shock_x_' + wall] = xs
        out['shock_x_%s_measured' % wall] = shock_position(xm, pm)
        out['p_rms_' + wall] = rms_difference(xc, pc, xm, pm) if len(xc) > 1 else None
        for x, v in zip(xm, np.interp(xm, xc, pc) if len(xc) > 1 else np.full(len(xm), np.nan)):
            out['pw_%s@%.3f' % (wall, x)] = float(v)
        rows += ['%s,%.5f,%.6f,computed' % (wall, x, v) for x, v in zip(xc, pc)]
        rows += ['%s,%.5f,%.6f,measured' % (wall, x, v) for x, v in zip(xm, pm)]
    Path(ctx.case, 'wall_pressure.csv').write_text('\n'.join(rows) + '\n')
    # velocity profiles at the measured stations (written beside the measured ones; not graded)
    z = float(ctx.data.bounds()[1][2]) / 2
    rows = ['x_over_h,y_over_H,u_ms,source']
    for xs, (yH, u) in measured_velocity(case).items():
        H = float(height(xs))
        uc = ctx.probe('U:x', np.stack([np.full_like(yH, xs * HT), yH * H * HT, np.full_like(yH, z)], 1))
        rows += ['%.3f,%.4f,%.3f,computed' % (xs, a, b) for a, b in zip(yH, np.atleast_1d(uc))]
        rows += ['%.3f,%.4f,%.3f,measured' % (xs, a, b) for a, b in zip(yH, u)]
    Path(ctx.case, 'velocity_profiles.csv').write_text('\n'.join(rows) + '\n')
    pe = ctx.patch('p', 'outlet')
    out['exit_p_over_p0'] = pe['mean'] / P0 if pe else None
    flows = ctx.monitor()['flows']
    out['mass_flow_per_m'] = (abs(float(np.mean(flows['outlet']['massFlow'][-100:]))) / float(ctx.data.bounds()[1][2])
                              if 'outlet' in flows else None)
    return out


NOTES = """
**Reading the table.** The shock positions are x/h* (the steepest rise of the wall pressure, the same measure
on the measured taps and on the computed curve); the tolerance, 0.25 h*, is shown as a fraction of the
measured position, as the runner compares relatively. The RMS columns have the reference 0: the runner then
compares the value itself with the tolerance, so "±3%" there means an RMS of 0.03 in p/p0. The measured
taps are 0.14 h* apart at the weak shock and 0.21 h* at the strong one, so the measured position is itself
uncertain by about half that. Computed and measured wall pressures at every tap are in each result.json
(pw_bottom@x, pw_top@x; measured values in tests/validation/data/sajben_diffuser), the full computed curves
and the velocity profiles at x/h* = 2.882, 4.611, 6.340, 7.493 (with the measured ones) in the variant's
wall_pressure.csv and velocity_profiles.csv.

**Tolerances (fixed 2026-11-26, before any run).** The archive gives no numbers for the agreement of its
RANS codes, only their curves and words ("generally good agreement"). Measured with this case's functions,
its WIND 5 results on the weak shock (Study #3: Spalart-Allmaras / SST) are: shock -0.04 / +0.10 h* (bottom
SST / top SST), +0.12 / +0.18 h* (bottom SA / top SA); RMS p/p0 0.025 / 0.010 (bottom SA / SST), 0.027 /
0.015 (top). Study #2 says the SST shock on the strong case is "roughly three grid points too far upstream"
(0.24 h* on the archive's grid). Hence 0.25 h* and 0.03.

**Geometry and start.** The walls are the archive's own points (lower.pts, upper.pts: the 81 x 51 grid's
wall lines), the top wall a monotone cubic through them; the analytic wall formula of the original papers is
not on the archive and was not used. Every variant starts from half the inlet's total pressure inside the
duct, so that the throat chokes and a supersonic region forms at once; the exit pressure then sets the shock
(the archive's computations start from a low exit pressure instead: the runner cannot change a boundary
value between stages). The steady stop also watches the mean pressure on both walls, over 2000 steps.

**Known differences between the archive's own numbers.** The case page gives 19.58 psia and 500 R (taken
here); Studies #2 and #4 used 19.50 psia, Study #5 19.58 psia and 540 R, and the header of sajwpres.data says
"P0/PATM = 1.195; T0 = 300 K". The pressures are compared as p/p0, so only the Reynolds number changes with
these (by 10 to 20 %). Study #5 notes that the strong-shock flow can still be separated at the exit plane
(8.65 h*) and adds a duct 10 h* long behind it; the other studies, like this case, put the exit pressure
on that plane.
"""
