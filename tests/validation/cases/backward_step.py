# SPDX-License-Identifier: GPL-3.0-or-later
"""Backward-facing step of Driver and Seegmiller, turbulent, the NASA Turbulence Modeling Resource validation case.

Every reference number comes from the NASA Turbulence Modeling Resource (TMR), "2DBFS: 2D Backward Facing Step"
(fetched 2026-11-26 from its current home https://tmbwg.github.io/turbmodels/backstep_val.html; the old address
turbmodels.larc.nasa.gov now redirects). The files are kept unchanged in tests/validation/data/backward_step/
(SOURCES.txt there: URLs, sha256).

  * Geometry and boundaries: the TMR's grids (backstep5_4levdn.p2dfmt.gz, the coarsest of its five nested grids,
    every-other point of the next finer one, so all have the same boundaries) and their neutral map file
    (backstep5_4levdn.nmf). In step heights H: step at x = 0 from y = 1 down to 0; inflow plane x = -130 (y 1..9);
    outflow plane x = 50 (y 0..9); top wall y = 9 (flat: the experiment's tilted top wall is not part of the TMR
    case); symmetry on the bottom and top boundaries from x = -130 to -110, viscous walls after that (the TMR:
    "a short region with symmetry imposed (to avoid possible incompatibilities between freestream inflow and wall
    BCs)"); the step face is a wall. `geometry_checks` reads these numbers from the grid file.
  * Flow: Re_H = 36 000 (the page: "approximately 36,000 based on step height H"; CFL3D input: REUE 0.036 million
    per grid unit H), M = 0.128 (computed incompressible here). Inflow turbulence of CFL3D and FUN3D (SST page):
    intensity 0.061 %, eddy viscosity 0.009 of the molecular one; SA: nuTilda 3 nu (SA page). The run-in length
    is the TMR's: "the inflow length ... has been adjusted so that the naturally developing turbulent boundary
    layer on the lower wall ... grows to approximately the correct thickness".
  * Reference results: the CFL3D SST and SA solutions on the TMR's second-finest grid (backstep_cfl3d_cf_*.dat,
    _cp_*.dat, _vel_*.dat). The TMR gives files for CFL3D only; its FUN3D (and for SA WIND) results are shown in
    plots only, so the code-to-code scatter cannot be measured from the files. The page's words: SST reattaches
    "near x/H = 6.50", SA "near x/H = 6.1"; the SST "does not converge readily to a steady-state result ... when
    run time-accurately, the solution settles down and becomes reasonably steady (quasi-steady)".
  * Measurements (Driver and Seegmiller, AIAA J. 23(2) 1985): cf.exp.dat (bottom-wall skin friction with error
    bars), cp.expnew.dat (wall pressure, shifted so that Cp is about 0 near x/H = 40, and the original), and
    profiles.exp.dat (u/Uref at x/H = -4, 1, 4, 6, 10). Reattachment x/H = 6.26 +- 0.10 (page text).
  * Normalisation as the TMR: Uref is the speed at the centre of the channel near x/H = -4 (taken here at
    x = -4, y = 5); Cf and Cp with 0.5 rho Uref^2; Cp shifted so that it is 0 at x/H = 40.

Not from the source, and said so: the mesh (the 2D mesher's Cartesian cells, not the TMR's grids) and the
incompressible solver (the TMR codes are compressible at M = 0.128).
"""
import gzip
from pathlib import Path

import numpy as np
import geom

TITLE = 'Backward-facing step, Re_H 36 000, k-omega SST (NASA TMR, Driver and Seegmiller)'
ABOUT = '''
The TMR's two-dimensional backward-facing step: a channel 8 H high runs 130 H to a step of height H, then 50 H at
9 H high to the outlet. A turbulent boundary layer grows from the inflow on both walls (symmetry on them for the
first 20 H, as the TMR), separates at the step's edge and reattaches downstream. Re_H = 36 000, incompressible,
steady, k-omega SST (one variant Spalart-Allmaras), the TMR's inflow turbulence. Meshed with the 2D mesher
(cartesian2DMesh, one cell thick between empty planes) with its own wall layers: wall-function variants (first
cell centre at y+ of tens upstream of the step) and wall-resolved variants (first cell centre at y+ below 1), each
at a coarse and a finer size. Compared with the CFL3D SST results the TMR gives: where the flow reattaches on the
bottom wall (Cf from negative to positive), and the RMS difference of Cf and of Cp along the bottom wall at the
measured stations; the same against the measurements as a second reference. Computed curves are in
wall_bottom.csv and the velocity profiles at x/H = -4, 1, 4, 6, 10 in profiles.csv of each variant.
'''
REFERENCE = ('NASA Turbulence Modeling Resource, "2DBFS: 2D Backward Facing Step" (tmbwg.github.io/turbmodels/backstep_val.html, '
             'SST and SA results pages, grids page): geometry and boundaries from its grid and map files, Re_H 36 000, CFL3D '
             'SST and SA results (second-finest grid), measurements of Driver and Seegmiller (AIAA J. 23(2) 1985; reattachment '
             'x/H 6.26 +- 0.10). Graded against CFL3D SST: reattachment 6.54 H (its Cf file; the page says "near 6.50") within '
             '0.35 H; RMS Cf within 2.5e-4 and RMS Cp within 0.02 at the measured stations (CFL3D SST itself against the '
             'measurements: 2.3e-4 and 0.018). Copies in tests/validation/data/backward_step.')

DATA = Path(__file__).resolve().parents[1] / 'data' / 'backward_step'
H = 1.0
RE_H = 36000.0
NU = 1.81e-5 / 1.225
U_IN = RE_H * NU / H                     # inflow speed, m/s (0.53 m/s for H = 1 m)
X_IN, X_SYM, X_OUT, Y_TOP = -130.0, -110.0, 50.0, 9.0      # read from the grid file (geometry_checks)
T2D = 0.1                                # thickness of the 2D mesher's ribbon
X_REF, Y_REF = -4.0, 5.0                 # where Uref is taken
X_CP0 = 40.0                             # Cp is shifted to 0 here
STATIONS = (-4.0, 1.0, 4.0, 6.0, 10.0)
REATTACH_WINDOW = (0.5, 20.0)
TU, NUT_RATIO = 0.00061, 0.009           # inflow turbulence of CFL3D and FUN3D (SST page)
# the mixing length that gives nut/nu = 0.009 with the setup's omega inlet (omega = sqrt(k) / (Cmu^0.25 l))
_K = 1.5 * (U_IN * TU) ** 2
L_MIX = NUT_RATIO * NU / (0.09 ** 0.25 * np.sqrt(_K))


# ---------------------------------------------------------------- the source's data --
def _xy(name, skip):
    a = np.loadtxt(DATA / name, skiprows=skip)
    x, v = a[:, 0], a[:, 1]
    x, i = np.unique(x, return_index=True)      # the block interfaces repeat a point (x = -4, 0, 8)
    return x, v[i]


def cfl3d(model='sst'):
    """CFL3D results of the TMR: {'cf': (x, cf), 'cp': (x, cp shifted)} along the bottom wall."""
    return {'cf': _xy('backstep_cfl3d_cf_%s.dat' % model, 2), 'cp': _xy('backstep_cfl3d_cp_%s.dat' % model, 3)}


def measured():
    """{'cf': (x, cf, error), 'cp': (x, cp shifted, cp original) bottom wall, 'cp_top': (...)}."""
    cf = np.loadtxt(DATA / 'cf.exp.dat', comments='#', skiprows=3)
    zones = (DATA / 'cp.expnew.dat').read_text().split('zone')
    tab = [np.array([[float(v) for v in s.split()] for s in z.splitlines()[1:] if s.strip()]) for z in zones[1:]]
    return {'cf': (cf[:, 0], cf[:, 1], cf[:, 2]), 'cp': (tab[0][:, 0], tab[0][:, 1], tab[0][:, 2]),
            'cp_top': (tab[1][:, 0], tab[1][:, 1], tab[1][:, 2])}


def _zones(name, cols):
    out, cur = {}, None
    for s in (DATA / name).read_text().splitlines():
        t = s.strip()
        if t.lower().startswith('zone'):
            cur = float(t.split('=')[-1].strip('"'))
            out[cur] = []
        elif cur is not None and t and t[0] in '-+.0123456789':
            out[cur].append([float(v) for v in t.split()])
    return {k: (np.array(v)[:, cols[0]], np.array(v)[:, cols[1]]) for k, v in out.items()}


def measured_profiles():
    """{x/H: (y/H, u/Uref)} of the experiment."""
    return _zones('profiles.exp.dat', [1, 2])


def cfl3d_profiles(model='sst'):
    """{x/H: (y/H, u/Uref)} of CFL3D."""
    return _zones('backstep_cfl3d_vel_%s.dat' % model, [1, 2])


def geometry_checks():
    """The boundaries read from the TMR's coarsest grid (4 blocks) and its map file."""
    t = gzip.open(DATA / 'backstep5_4levdn.p2dfmt.gz', 'rt').read().split()
    nb = int(t[0])
    dims = [(int(t[1 + 2 * i]), int(t[2 + 2 * i])) for i in range(nb)]
    vals = np.array(t[1 + 2 * nb:], float)
    blocks, k = [], 0
    for I, J in dims:
        x = vals[k:k + I * J].reshape(J, I)
        y = vals[k + I * J:k + 2 * I * J].reshape(J, I)
        blocks.append((x, y))
        k += 2 * I * J
    allx = np.concatenate([b[0].ravel() for b in blocks])
    ally = np.concatenate([b[1].ravel() for b in blocks])
    x1, y1 = blocks[0]
    nmf = (DATA / 'backstep5_4levdn.nmf').read_text()
    # map file: symmetry on block 1's walls (faces 1 and 2) for points 1..3 along the flow
    sym_end = float(x1[0, 2]) if "'symmetry_z_strong'  1   1   1    2   1    3" in nmf else None
    up = np.concatenate([b[1][0] for b in blocks[:2]])
    return {'x_in': float(allx.min()), 'x_out': float(allx.max()), 'y_top': float(ally.max()), 'y_bottom': float(ally.min()),
            'upstream_floor': float(up.min()), 'upstream_floor_max': float(up.max()), 'x_symmetry_end': sym_end,
            'step_x': float(blocks[2][0][:, 0].min()), 'blocks': len(blocks)}


# ------------------------------------------------------------------------- measures --
def reattachment(x, cf, window=REATTACH_WINDOW):
    """x/H of the last change of Cf from negative to positive inside the window (behind any secondary eddy at
    the step's foot), linear between the two points."""
    x, cf = np.asarray(x, float), np.asarray(cf, float)
    o = np.argsort(x, kind='stable')
    x, cf = x[o], cf[o]
    m = (x >= window[0]) & (x <= window[1]) & np.isfinite(cf)
    x, cf = x[m], cf[m]
    i = np.where((cf[:-1] < 0) & (cf[1:] >= 0))[0]
    if not len(i):
        return None
    i = i[-1]
    return float(x[i] - cf[i] * (x[i + 1] - x[i]) / (cf[i + 1] - cf[i]))


def rms_at(xc, vc, xs, vs):
    """RMS of a computed curve (interpolated linearly) minus values vs at the stations xs."""
    xc, vc = np.asarray(xc, float), np.asarray(vc, float)
    o = np.argsort(xc)
    return float(np.sqrt(np.mean((np.interp(np.asarray(xs, float), xc[o], vc[o]) - np.asarray(vs, float)) ** 2)))


def _expected(model):
    """Graded against the CFL3D results of the TMR (fixed 2026-11-26 before any run of this case).
    Reattachment within 0.35 H: CFL3D SST lies 0.28 H behind the measured 6.26 (+-0.10), SST-Vm on the TMR 0.15 H
    before SST; 0.35 H covers the model's distance to the experiment plus the experiment's uncertainty. The runner's
    tolerance is a fraction of the reference, so 0.35 H is divided by it.
    RMS of Cf at the 20 measured stations within 2.5e-4, of Cp at the 33 measured bottom-wall stations within 0.02:
    CFL3D SST itself differs from the measurements by 2.3e-4 and 0.018 (rounded up), so a run is asked to be as close
    to CFL3D as CFL3D is to the experiment (the measured Cf carries error bars of 1.4e-4 on average). Code-to-code
    scatter: the TMR gives no files for FUN3D or WIND (plots only), so it could not be measured; SST against SA on
    CFL3D (a model difference, not a code one) is 3.5e-4 in Cf and 0.029 in Cp, larger than the tolerances.
    RMS measures have the reference 0, so the runner compares the value itself with the tolerance."""
    c = cfl3d(model)
    xr = reattachment(*c['cf'])
    return {'reattach_x': (xr, 0.35 / xr, 'x/H'), 'cf_rms': (0.0, 2.5e-4, '-'), 'cp_rms': (0.0, 0.02, '-')}


EXPECTED = _expected('sst')
EXPECTED_SA = _expected('sa')
# the measurements, as a second reference (information); the same widths
_MEAS = {'reattach_x': (6.26, 0.35 / 6.26, 'x/H'), 'cf_rms_exp': (0.0, 2.5e-4, '-'), 'cp_rms_exp': (0.0, 0.02, '-')}


def cfl3d_against_measurements(model='sst'):
    """The TMR's own CFL3D result measured as this case measures a run against the experiment."""
    c, m = cfl3d(model), measured()
    return {'reattach_x': reattachment(*c['cf']), 'cf_rms_exp': rms_at(*c['cf'], m['cf'][0], m['cf'][1]),
            'cp_rms_exp': rms_at(*c['cp'], m['cp'][0], m['cp'][1])}


# ------------------------------------------------------------------------- geometry --
def geometry(v=None):
    """The channel in metres (H = 1 m), clockwise as the other 2D cases, for the 2D mesher."""
    return geom.ribbon([('inlet', geom.line((X_IN, 1.0), (X_IN, Y_TOP), 8)),
                        ('symTop', geom.line((X_IN, Y_TOP), (X_SYM, Y_TOP), 8)),
                        ('upper', geom.line((X_SYM, Y_TOP), (X_OUT, Y_TOP), 160)),
                        ('outlet', geom.line((X_OUT, Y_TOP), (X_OUT, 0.0), 9)),
                        ('lower', geom.line((X_OUT, 0.0), (0.0, 0.0), 50) + geom.line((0.0, 0.0), (0.0, 1.0), 4)[1:]
                         + geom.line((0.0, 1.0), (X_SYM, 1.0), 110)[1:]),
                        ('symBottom', geom.line((X_SYM, 1.0), (X_IN, 1.0), 8))],
                       T2D, walls=('upper', 'lower'))


def mesh2d(wall, shear, layers, ratio=1.2, first=None, near=None):
    """2D mesher sizes: 0.5 H in the core, `wall` along both walls (0.5 H deep), `shear` round the step and its
    shear layer (x -2..16 H, y 0..3 H); `near` (if given) along both walls from x = -10 H to 30 H, in bands 0.5 H
    deep (finer walls where the flow separates, reattaches and recovers, without the 110 H of run-in); the 2D
    mesher's own layers on both walls (the wall cell divided into `layers`, ratio `ratio`, first cell at most
    `first`)."""
    m = {'maxCellSize': 0.5,
         'localRefinement': {p: {'cellSize': wall, 'refinementThickness': 0.5} for p in ('upper', 'lower')},
         'objectRefinements': {'step': {'type': 'box', 'cellSize': shear, 'centre': [7.0, 1.5, T2D / 2],
                                        'lengthX': 18.0, 'lengthY': 3.0, 'lengthZ': 4 * T2D}}}
    if near:
        for name, (x0, x1, y) in {'floorUp': (-10.0, 0.0, 1.0), 'floorDown': (0.0, 30.0, 0.0), 'top': (-10.0, 30.0, Y_TOP)}.items():
            m['objectRefinements'][name] = {'type': 'box', 'cellSize': near, 'centre': [(x0 + x1) / 2, y, T2D / 2],
                                            'lengthX': x1 - x0, 'lengthY': 1.0, 'lengthZ': 4 * T2D}
    if layers:
        one = {'nLayers': layers, 'thicknessRatio': ratio}
        if first:
            one['maxFirstLayerThickness'] = first
        m['boundaryLayers'] = {'patchBoundaryLayers': {p: dict(one) for p in ('upper', 'lower')}}
    return m


BASE_SETUP = {
    'physics.fluid': 'air', 'physics.turbulence': 'kOmegaSST',
    'boundaries.inlet.role': 'velocityInlet', 'boundaries.inlet.speed': U_IN,
    'boundaries.inlet.intensity': TU, 'boundaries.inlet.lengthScale': float(L_MIX),
    'boundaries.outlet.role': 'pressureOutlet',
    'boundaries.symTop.role': 'symmetry', 'boundaries.symBottom.role': 'symmetry', 'boundaries.front.role': 'symmetry',
    'boundaries.upper.role': 'wall', 'boundaries.lower.role': 'wall',
    'initial.U': [U_IN, 0, 0], 'initial.intensity': TU, 'initial.viscosityRatio': NUT_RATIO,
    # start from a potential-flow solution: started from the uniform stream, the wall-resolved coarse mesh (16 layers,
    # first cell 7e-4 H) fell into a spurious circulation filling the channel behind the step (speeds 3.6 m/s against
    # 0.53 m/s at the inlet, reversed flow on the top wall upstream of the step, mean wall pressure -1.3 m2/s2 after
    # 2100 steps and falling only slowly). From potential flow the same mesh and settings give a mean wall pressure of
    # -0.018 m2/s2 at once and the pressure residual falls to 1e-5 within 800 steps (2026-11-26).
    'initial.potentialFlow': True,
    # the steady stop watches the mean wall pressures (no force is monitored), over 2000 steps rather than 300: on
    # the coarse wall-function mesh it stopped after 966 steps with the pressure residual still at 5e-5 (2026-11-26)
    'monitors.pressurePatches': ['lower', 'upper'], 'monitors.yPlus': True, 'run.steadyWindow': 2000,
    'numerics.residualTarget': 1e-6, 'run.iterations': 8000, 'run.writeEvery': 8000,
}
RESOLVED = {'boundaries.upper.wallTreatment': 'resolved', 'boundaries.lower.wallTreatment': 'resolved'}

# Wall functions: first cell centre at y+ of about 30 to 45 upstream of the step (Cf 0.003: u_tau = 0.039 U, 1390 y+
# per H). Wall-resolved: first cell 7e-4 H (centre at y+ about 0.5), 16 layers, ratio 1.2, filling the wall cell
# (fewer where the wall cell is smaller: the first cell stays at most 7e-4 H).
VARIANTS = [
    {'name': 'wf_coarse', 'twoD': True, 'cores': 2, 'solveMinutes': 40, 'mesh': mesh2d(0.125, 0.0625, 2),
     'note': '2D mesher, walls 0.125 H with 2 layers (ratio 1.2: first cell about 0.057 H), step box 0.0625 H; SST with wall functions'},
    {'name': 'wf_fine', 'twoD': True, 'cores': 2, 'solveMinutes': 60, 'mesh': mesh2d(0.0625, 0.03125, 0),
     'note': '2D mesher, walls 0.0625 H, no layers (first cell 0.0625 H), step box 0.03125 H; SST with wall functions'},
    {'name': 'res_coarse', 'twoD': True, 'cores': 2, 'solveMinutes': 60, 'mesh': mesh2d(0.0625, 0.0625, 16, 1.2, 7e-4),
     'setup': RESOLVED,
     'note': '2D mesher, walls 0.0625 H with 16 layers (first cell 7e-4 H), step box 0.0625 H; SST resolved to the wall'},
    # finer: the walls from x = -10 H to 30 H and the step box at 0.03125 H (with 0.03125 H along all 180 H of wall the
    # mesh had 378 000 cells, over an hour on 2 cores)
    {'name': 'res_fine', 'twoD': True, 'cores': 2, 'solveMinutes': 90, 'mesh': mesh2d(0.0625, 0.03125, 16, 1.2, 7e-4, near=0.03125),
     'setup': RESOLVED,
     'note': '2D mesher, walls 0.0625 H and 0.03125 H from x = -10 to 30 H, 16 layers (first cell 7e-4 H), step box 0.03125 H; SST resolved to the wall'},
    {'name': 'res_fine_sa', 'twoD': True, 'cores': 2, 'solveMinutes': 90, 'mesh': mesh2d(0.0625, 0.03125, 16, 1.2, 7e-4, near=0.03125),
     'setup': {'physics.turbulence': 'SpalartAllmaras'}, 'expected': EXPECTED_SA,
     'note': 'as res_fine, Spalart-Allmaras (inflow nuTilda 3 nu as the TMR); graded against CFL3D SA'},
]
for _v in VARIANTS:
    _v['secondReference'] = {'label': 'measurements (Driver and Seegmiller)', 'expected': _MEAS,
                             'about': 'Reattachment 6.26 +- 0.10 H (TMR page), Cf at 20 and Cp at 33 bottom-wall stations '
                                      '(cf.exp.dat, cp.expnew.dat), with the same tolerances. Information only.'}


# ----------------------------------------------------------------------------- post --
def _bottom_wall(ctx):
    """Bottom-wall faces (the floor upstream at y = 1 and downstream at y = 0, not the step face): x, Cf, p."""
    ctx.ensure(['wallShearStress'])
    X, tau = ctx.patch_cells('wallShearStress:x', 'lower')
    _, p = ctx.patch_cells('p', 'lower')
    floor = ((X[:, 0] < -1e-6) & (np.abs(X[:, 1] - 1.0) < 1e-3)) | ((X[:, 0] > 1e-6) & (np.abs(X[:, 1]) < 1e-3))
    x, tau, p = X[floor, 0], tau[floor], p[floor]
    o = np.argsort(x)
    x, tau, p = x[o], tau[o], p[o]
    # faces at the same x (several along the ribbon's thickness are not expected, but averaged if there)
    xu, inv = np.unique(np.round(x, 9), return_inverse=True)
    tau = np.bincount(inv, tau) / np.bincount(inv)
    p = np.bincount(inv, p) / np.bincount(inv)
    return xu, tau, p


def post(ctx):
    z = 0.5 * float(ctx.data.bounds()[1][2])
    model = ctx.model['physics']['turbulence']
    ref = cfl3d('sa' if model == 'SpalartAllmaras' else 'sst')
    uref = float(ctx.probe('U:x', [[X_REF * H, Y_REF * H, z]]))
    x, tau, p = _bottom_wall(ctx)
    q = 0.5 * uref ** 2                         # kinematic: p and wallShearStress are per unit density
    # OpenFOAM's wallShearStress is the force of the fluid on the wall per area, opposite to the near-wall flow:
    # Cf positive where the flow along the wall goes along +x
    cf = -tau / q
    cp = (p - np.interp(X_CP0, x, p)) / q
    xs = x / H
    m = measured()
    out = {'Uref_over_Uin': uref / U_IN, 'reattach_x': reattachment(xs, cf),
           'cf_rms': rms_at(xs, cf, m['cf'][0], np.interp(m['cf'][0], *ref['cf'])),
           'cp_rms': rms_at(xs, cp, m['cp'][0], np.interp(m['cp'][0], *ref['cp'])),
           'cf_rms_exp': rms_at(xs, cf, m['cf'][0], m['cf'][1]), 'cp_rms_exp': rms_at(xs, cp, m['cp'][0], m['cp'][1]),
           'cf_at_minus4': float(np.interp(-4.0, xs, cf))}
    for a in m['cf'][0]:
        out['cf@%.3f' % a] = float(np.interp(a, xs, cf))
    for a in m['cp'][0]:
        out['cp@%.1f' % a] = float(np.interp(a, xs, cp))
    rows = ['x_over_H,cf,cp']
    rows += ['%.5f,%.6e,%.6e' % r for r in zip(xs, cf, cp)]
    Path(ctx.case, 'wall_bottom.csv').write_text('\n'.join(rows) + '\n')
    # velocity profiles at the TMR's stations, with the experiment's and CFL3D's (RMS of u/Uref: information)
    rows = ['x_over_H,y_over_H,u_over_Uref,source']
    mp, cp_ = measured_profiles(), cfl3d_profiles('sa' if model == 'SpalartAllmaras' else 'sst')
    for st in STATIONS:
        y0 = 1.0 if st < 0 else 0.0
        ys = np.linspace(y0 + 1e-4, Y_TOP - 1e-4, 400)
        u = np.atleast_1d(ctx.probe('U:x', np.stack([np.full_like(ys, st * H), ys * H, np.full_like(ys, z)], 1))) / uref
        rows += ['%g,%.5f,%.5f,computed' % (st, a, b) for a, b in zip(ys, u)]
        if st in mp:
            ye, ue = mp[st]
            rows += ['%g,%.4f,%.4f,measured' % (st, a, b) for a, b in zip(ye, ue)]
            out['u_rms_exp@x%g' % st] = rms_at(ys, u, ye, ue)
        if st in cp_ and st in mp:
            # at the measured heights (CFL3D's own points crowd at the walls and would weigh the first cell)
            yc, uc = cp_[st]
            o = np.argsort(yc)
            ye = mp[st][0]
            out['u_rms_cfl3d@x%g' % st] = rms_at(ys, u, ye, np.interp(ye, yc[o], uc[o]))
    Path(ctx.case, 'profiles.csv').write_text('\n'.join(rows) + '\n')
    return out


NOTES = """
**Reading the table.** reattach_x is x/H where Cf on the bottom wall turns from negative to positive (the last such
change between 0.5 H and 20 H, behind the small corner eddy at the step's foot); the tolerance 0.35 H is shown as
a fraction of the reference. The RMS columns have the reference 0: the runner compares the value itself with the
tolerance (Cf 2.5e-4, Cp 0.02). Cf and Cp use Uref, the speed at x = -4 H, y = 5 H, as the TMR; Cp is shifted to 0
at x = 40 H as the TMR shifts both the data and its CFD. The second row of each variant compares with the
measurements (information only). Computed Cf and Cp at every measured station are in result.json (cf@x, cp@x),
the whole curves in wall_bottom.csv, velocity profiles at x/H = -4, 1, 4, 6, 10 beside the measured and CFL3D ones
in profiles.csv (their RMS differences in result.json: u_rms_exp@x, u_rms_cfl3d@x; not graded).

**Tolerances (fixed 2026-11-26, before any run).** CFL3D SST on the TMR: reattachment 6.54 H (its Cf file;
"near 6.50" in the text), the measured 6.26 +- 0.10 H; SST-Vm 6.35, SA 6.1 (TMR pages). CFL3D SST against the
measurements: RMS Cf 2.3e-4, RMS Cp 0.018 (the measured Cf has error bars of 1.4e-4 on average); CFL3D SA: 4.7e-4,
0.028. Hence 0.35 H, 2.5e-4 and 0.02 against CFL3D. The TMR's code-to-code scatter (CFL3D against FUN3D, and
WIND for SA) is shown in its plots only, without files, so it is not a number here.

**What the TMR says about steadiness.** "For this particular case the SSTm model does not converge readily to a
steady-state result when using any of these codes on this refined grid. However, when run time-accurately, the
solution settles down and becomes reasonably steady (quasi-steady)."

**Runs of 2026-11-26/27 (OpenFOAM 14 build, 2 cores each, steady SIMPLE from potential flow): reattachment
passes on every SST variant, Cp misses on every one, Cf passes on the wall-resolved ones.** Against CFL3D SST
(reattachment 6.54 H, tolerance 0.35 H; RMS Cf 2.5e-4; RMS Cp 0.02):
wf_coarse (37 404 cells, 4031 steps to the steady stop, pressure residual stalled at 5e-5, 3 min): 6.44 H, Cf
2.7e-4 (miss), Cp 0.027 (miss). wf_fine (106 434 cells, residuals 1e-6 in 2558 steps, 7 min): 6.41 H, Cf 3.0e-4
(miss), Cp 0.028 (miss). res_coarse (149 850 cells, 1e-6 in 1753 steps, 7 min): 6.65 H, Cf 2.3e-4, Cp 0.029
(miss). res_fine (237 370 cells, 1e-6 in 3133 steps, 21 min): 6.67 H, Cf 2.1e-4, Cp 0.027 (miss). Against the
measurements (6.26 H): 6.41 to 6.67 H; RMS Cf 2.6e-4 to 3.3e-4, RMS Cp 0.042 to 0.044. The steady solver did
converge here (unlike the TMR's codes on their second-finest grid).
Where it differs, the same on every mesh: (1) Cf ahead of the step is 7 to 18 % above CFL3D's (x = -60 H: 0.0036
to 0.0039 against 0.0030; x = -4 H: 0.0031 to 0.0034 against 0.0029, measured 0.0029), and with it the pressure
falls faster along the run-in; (2) the suction under the separated shear layer is stronger (Cp at x = 1 to 2 H
-0.25 to -0.27 against CFL3D's -0.20 to -0.21, measured -0.18 to -0.19). As Cp is shifted to 0 at 40 H, both show
as Cp about 0.03 too low upstream of 8 H. Behind reattachment (x 15 to 45 H) Cf is 10 to 20 % above CFL3D's and
closer to the measured values. The velocity profiles at x/H = -4, 1, 4, 6, 10 differ from CFL3D's by RMS 0.014 to
0.034 Uref and from the measured ones by 0.015 to 0.089 Uref (result.json; not graded).
res_fine_sa (Spalart-Allmaras, against CFL3D SA: reattachment 6.07 H; residuals 1e-6 in 2896 steps, 24 min):
6.40 H (+0.34 H, inside 0.35 H), Cf 3.2e-4 (miss), Cp 0.028 (miss); against the measurements 6.40 H, Cf 5.5e-4,
Cp 0.041. Its Cf ahead of the step is 0.0035 at -4 H (CFL3D SA 0.0030).

**A spurious start (found 2026-11-26).** Started from the uniform stream, res_coarse fell into a circulation
filling the channel (3.6 m/s against 0.53 m/s at the inlet, reversed flow along the top wall upstream of the step,
the wall pressure decaying slowly from -47 to -1.3 m2/s2 over 2100 steps); started from potential flow the same mesh
converged as above. The wall-function meshes gave the same result from either start.
"""
