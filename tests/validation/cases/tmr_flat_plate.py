# SPDX-License-Identifier: GPL-3.0-or-later
"""Turbulent flat plate at zero pressure gradient (NASA TMR "2DZP"), k-omega SST, against the TMR's CFL3D results.

Every reference number comes from the NASA Turbulence Modeling Resource (TMR, fetched 2026-11-26 from its present
home https://tmbwg.github.io/turbmodels/, where the site moved from turbmodels.larc.nasa.gov on 2026-02-24); the files
are kept unchanged in tests/validation/data/tmr_flat_plate/ (SOURCES.txt there: URLs, sha256).

  * Set-up (page "2D Zero Pressure Gradient Flat Plate Verification - Intro Page", flatplate.html): M = 0.2,
    Re = 5 million per unit length, the plate from x = 0 to 2 (Re_x 5 million at x = 1), a symmetry run-in in
    front of it, the top at y = 1 ("far enough away to have very little influence": moving it to 0.48 changed
    the friction at x = 0.97 by less than 0.2 %). The grid file flatplate_clust2_4levelsdown_35x25.p2dfmt gives
    the run-in's start: x = -0.33333.
  * Inflow turbulence (page "SST-Vm Expected Results", flatplate_sst.html): k = 9e-9 a^2, omega = 1e-6 rho a^2 / mu
    (here 1.125 U^2 / Re_L and 125 U / L), "freestream turbulence intensity = 0.039 % and freestream turbulent
    viscosity (relative to laminar) = 0.009". The same page's table shows the result moves by less than 0.1 % for
    intensities 0.01 to 1 % and viscosity ratios 0.001 to 10.
  * Reference curves (the same page): cf_plate_sstv.dat (skin friction along the plate, CFL3D and FUN3D on the
    finest 545 x 385 grid), flatplate_u+y+_sstv.dat (u+ against log10 y+ at x = 0.97008 and 1.90334, CFL3D, finest
    grid), cf_convergence_sstv.dat (Cf at x = 0.970084071 on all five grids, both codes). The page says SST, SST-V and
    SST-Vm give "nearly identical" results here; OpenFOAM's kOmegaSST is the SST-2003 form (strain rate in the eddy
    viscosity limiter, production limited at 10 beta* k omega), which the TMR does not give for this case.
  * Incompressible: the page notes this is a compressible case; cf_incomp_results_sstv.dat (linked from the same
    page) has three incompressible codes on the same grids: on the finest grid 0.7 to 1.1 % above CFL3D's
    compressible Cf at x = 0.97 (2.7109e-3 to 2.7212e-3 against 2.6909e-3). That is the cost of running this case
    incompressible here, and it is part of the tolerances below rather than taken off the reference.

Not from a source, and said so: the mesh and the solver numerics; the inflow is a velocity inlet with the TMR's
turbulence, the outlet a fixed pressure, the top a symmetry plane (the TMR's own boundary types are a figure).
"""
from pathlib import Path
import re

import numpy as np
import geom

TITLE = 'Turbulent flat plate, zero pressure gradient, Re 5 million per m (NASA TMR), k-omega SST'
ABOUT = '''
The NASA Turbulence Modeling Resource's zero-pressure-gradient flat plate: a sharp plate from x = 0 to 2 m
behind a symmetry run-in from x = -0.333 m, the top at y = 1 m a symmetry plane, air at 73.9 m/s
(Re = 5 million per metre, Re_x = 5 million at x = 1 m), incompressible here (the TMR runs Mach 0.2), fully
turbulent, k-omega SST with the TMR's inflow turbulence (intensity 0.039 %, eddy viscosity 0.009 of the
molecular one), steady. Compared with the TMR's CFL3D results on its finest grid: the skin friction at
x = 0.97 (the station of the TMR's grid-convergence study), the RMS difference of the skin friction over
0.1 <= x <= 1.9 relative to the reference, and the RMS difference of u+ against y+ at x = 0.97. The computed
curves are in each variant's skin_friction.csv and uplus_x097.csv.
'''
REFERENCE = ('NASA Turbulence Modeling Resource, "2D Zero Pressure Gradient Flat Plate" (verification case pages '
             'flatplate.html and flatplate_sst.html, https://tmbwg.github.io/turbmodels/): CFL3D SST-Vm on the finest '
             '545 x 385 grid, Cf 2.6909e-3 at x = 0.97 (FUN3D 2.6905e-3); skin friction along the plate '
             '(cf_plate_sstv.dat) and u+ at x = 0.97008 (flatplate_u+y+_sstv.dat). Tolerances from the same pages: '
             'the two codes\' scatter, their grid convergence (cf_convergence_sstv.dat) and the incompressible '
             'codes\' offset (cf_incomp_results_sstv.dat). Copies in tests/validation/data/tmr_flat_plate.')

DATA = Path(__file__).resolve().parents[1] / 'data' / 'tmr_flat_plate'
RHO, MU = 1.225, 1.81e-5                 # the setup's air
NU = MU / RHO
RE = 5.0e6                               # per metre (the grid's unit length is taken as 1 m)
U = RE * NU                              # 73.88 m/s
X_IN, X_TE, H = -0.33333, 2.0, 1.0       # run-in start (grid file), plate end, top (flatplate.html)
X_CF = 0.970084071                       # station of cf_convergence_sstv.dat
X_PROF = 0.97008                         # station of the u+ profile (flatplate_u+y+_sstv.dat)
CF_WINDOW = (0.1, 1.9)                   # x range of the RMS measure: away from the leading edge, where the
                                         # codes' turbulence "activates" (0 < x < 0.01) and the friction is
                                         # singular, and from the trailing edge's "anomalous behavior" (page)
M_TMR = 0.2
# the TMR's inflow turbulence: k = 9e-9 a^2, omega = 1e-6 rho a^2 / mu, a = U / M
K_IN = 9e-9 * (U / M_TMR) ** 2
OMEGA_IN = 1e-6 * (U / M_TMR) ** 2 / NU
TU_IN = np.sqrt(2.0 * K_IN / 3.0) / U                    # 0.039 %
NUT_RATIO_IN = K_IN / OMEGA_IN / NU                      # 0.009
# OpenFOAM's turbulentMixingLengthFrequencyInlet: omega = sqrt(k) / (Cmu^0.25 L): the length that gives OMEGA_IN
L_IN = np.sqrt(K_IN) / (0.09 ** 0.25 * OMEGA_IN)
T2D = 0.1                                # thickness of the 2D mesher's ribbon (one cell)


# ---------------------------------------------------------------- the source's data --
def zones(path):
    """{zone title: array} of a Tecplot-style data file of the TMR (rows of numbers under 'zone' lines)."""
    out, cur = {}, None
    for line in Path(path).read_text().splitlines():
        s = line.strip()
        if s.lower().startswith('zone'):
            m = re.search(r't\s*=\s*"([^"]*)"', s, re.I)
            cur = m.group(1).strip() if m else 'zone%d' % len(out)
            out[cur] = []
        elif s and s[0] in '-+.0123456789' and cur is not None:
            out[cur].append([float(v) for v in s.split()])
    return {k: np.array(v) for k, v in out.items()}


def reference_cf(code='CFL3D'):
    """(x, Cf) along the plate from cf_plate_sstv.dat (finest grid), the plate only (x >= 0)."""
    a = zones(DATA / 'cf_plate_sstv.dat')[code]
    a = a[a[:, 0] >= 0.0]
    return a[:, 0], a[:, 1]


def reference_uplus(station='x=     0.97008'):
    """(y+, u+) at x = 0.97008 from flatplate_u+y+_sstv.dat (the file gives log10 y+)."""
    a = zones(DATA / 'flatplate_u+y+_sstv.dat')[station]
    return 10.0 ** a[:, 0], a[:, 1]


def convergence(name='cf_convergence_sstv.dat'):
    """{zone: array of (N, h^2, h, Cf)} of a grid-convergence file."""
    return zones(DATA / name)


CF_REF = float(convergence()['CFL3D'][0, 3])             # Cf at x = 0.97, CFL3D, finest grid: 2.6909e-3


def grid_file():
    """The TMR's coarsest grid (35 x 25), x and y as (j, i) arrays: only its extents are used."""
    v = (DATA / 'flatplate_clust2_4levelsdown_35x25.p2dfmt').read_text().split()
    ni, nj = int(v[1]), int(v[2])
    a = np.array(v[3:3 + 2 * ni * nj], float)
    return a[:ni * nj].reshape(nj, ni), a[ni * nj:].reshape(nj, ni)


def geometry_checks():
    gx, gy = grid_file()
    i0 = int(np.argmin(np.abs(gx[0])))
    return {'x_inlet': float(gx.min()), 'x_outlet': float(gx.max()), 'top': float(gy.max()), 'plate_start': float(gx[0, i0]),
            'U': U, 'Re_x1': U * 1.0 / NU, 'Tu': TU_IN, 'nut_ratio': NUT_RATIO_IN, 'k_over_U2_Re': K_IN / U ** 2 * RE,
            'omega_L_over_U': OMEGA_IN / U}


# ------------------------------------------------------------------------- measures --
def wall_curve(x, v, a):
    """A wall quantity against x: faces at the same x (a slab's faces across its width) area-weighted together."""
    x, v, a = (np.asarray(q, float) for q in (x, v, a))
    key = np.round(x, 7)
    ux, inv = np.unique(key, return_inverse=True)
    w = np.bincount(inv, a)
    return ux, np.bincount(inv, v * a) / np.maximum(w, 1e-300)


def at(xc, vc, x):
    """The curve (xc, vc) linearly interpolated at x (None outside it)."""
    o = np.argsort(xc)
    xc, vc = np.asarray(xc, float)[o], np.asarray(vc, float)[o]
    if len(xc) < 2 or x < xc[0] or x > xc[-1]:
        return None
    return float(np.interp(x, xc, vc))


def rms_relative(xc, vc, xr, vr, window):
    """RMS of computed / reference - 1 at the reference points inside window, the computed curve interpolated."""
    o = np.argsort(xc)
    xc, vc = np.asarray(xc, float)[o], np.asarray(vc, float)[o]
    xr, vr = np.asarray(xr, float), np.asarray(vr, float)
    m = (xr >= window[0]) & (xr <= window[1]) & (xr >= xc[0]) & (xr <= xc[-1]) & (vr != 0)
    if not m.any():
        return None
    return float(np.sqrt(np.mean((np.interp(xr[m], xc, vc) / vr[m] - 1.0) ** 2)))


def uplus_rms(yp, up, window):
    """RMS of u+ / u+_ref - 1 at the computed points with y+ inside window, u+_ref interpolated in log10 y+."""
    yr, ur = reference_uplus()
    yp, up = np.asarray(yp, float), np.asarray(up, float)
    m = (yp >= window[0]) & (yp <= window[1]) & (yp >= yr[0]) & (yp <= yr[-1])
    if m.sum() < 2:
        return None
    ref = np.interp(np.log10(yp[m]), np.log10(yr), ur)
    return float(np.sqrt(np.mean((up[m] / ref - 1.0) ** 2)))


# ---------------------------------------------------------------- tolerances --------
# Fixed 2026-11-26 before any run of this case, from the TMR's own numbers (the files named):
#  * Cf at x = 0.97, wall-resolved: 3 %. Incompressible codes sit +0.7 to +1.1 % above the compressible reference on
#    the finest grid (cf_incomp_results_sstv.dat); on the TMR's third grid (137 x 97, 13 056 cells, of the order of
#    this case's meshes along the plate) CFL3D and FUN3D are -1.0 and -1.2 % off their finest-grid value
#    (cf_convergence_sstv.dat) and the incompressible codes spread by 1.0 % there. 1.1 + 1.2 + 0.5 (half that
#    spread), rounded up: 3 %.
#  * Cf RMS over 0.1 <= x <= 1.9, wall-resolved: 3 % for the same reasons; CFL3D against FUN3D on the finest grid
#    differ by 0.18 % RMS (0.5 % at most) over that range (cf_plate_sstv.dat), which the 3 % covers.
#  * Wall functions: 3 % plus what the wall function's log law (OpenFOAM's defaults kappa 0.41, E 9.8, i.e.
#    B = 5.57) differs from the SST profile at the first cell: at y+ 30, 50 and 100 the reference u+ at x = 0.97
#    lies 1.28, 0.91 and 0.59 below that law (flatplate_u+y+_sstv.dat). With the free stream fixed, u+ at the edge
#    of the layer (27.3 = sqrt(2 / Cf)) is what the wall function shifts, so Cf moves by 2 dB / 27.3: 9.4, 6.6 and
#    4.3 % low for a first cell centre at y+ 30, 50 and 100. 3 + 9.4, rounded: 12 %.
#  * u+ RMS at x = 0.97: u+ goes with Cf^-1/2, so half the Cf tolerance: 2 % (wall-resolved, 1 <= y+ <= 1000),
#    6 % (wall functions, 100 <= y+ <= 1000: above their first cell).
UPLUS_WINDOW_RES, UPLUS_WINDOW_WF = (1.0, 1000.0), (100.0, 1000.0)
EXPECTED = {'Cf_x097': (CF_REF, 0.03, '-'), 'Cf_rms': (0.0, 0.03, 'fraction'), 'uplus_rms_x097': (0.0, 0.02, 'fraction')}
EXPECTED_WF = {'Cf_x097': (CF_REF, 0.12, '-'), 'Cf_rms': (0.0, 0.12, 'fraction'), 'uplus_rms_x097': (0.0, 0.06, 'fraction')}


# ------------------------------------------------------------------------- geometry --
def geometry(v):
    """The 2D mesher's ribbon: run-in (symmetry), plate (wall), outlet, top (symmetry), inlet."""
    return geom.ribbon([('runin', geom.line((X_IN, 0.0), (0.0, 0.0), 8)), ('plate', geom.line((0.0, 0.0), (X_TE, 0.0), 40)),
                        ('outlet', geom.line((X_TE, 0.0), (X_TE, H), 4)), ('top', geom.line((X_TE, H), (X_IN, H), 24)),
                        ('inlet', geom.line((X_IN, H), (X_IN, 0.0), 4))], T2D, walls=('plate',))


def mesh2d(size, n, ratio, first, band=0.05):
    """2D mesher: cells of `size` within `band` of the plate and the run-in, coarser to 0.128 m away from them; the
    2D mesher's own layers on both (on the run-in, a symmetry plane, they cost nothing and let the stack run on past
    the leading edge: see flat_plate, 2026-11-24): n layers, growth ratio, first cell at most `first`."""
    one = {'nLayers': n, 'thicknessRatio': ratio, 'maxFirstLayerThickness': first}
    return {'maxCellSize': 0.128,
            'localRefinement': {p: {'cellSize': size, 'refinementThickness': band} for p in ('plate', 'runin')},
            'boundaryLayers': {'patchBoundaryLayers': {'plate': dict(one), 'runin': dict(one)}}}


BASE_SETUP = {
    'physics.fluid': 'air', 'physics.turbulence': 'kOmegaSST',
    'boundaries.inlet.role': 'velocityInlet', 'boundaries.inlet.speed': U,
    'boundaries.inlet.intensity': float(TU_IN), 'boundaries.inlet.lengthScale': float(L_IN),
    'boundaries.outlet.role': 'pressureOutlet', 'boundaries.top.role': 'symmetry', 'boundaries.runin.role': 'symmetry',
    'boundaries.plate.role': 'wall',
    'initial.U': [U, 0.0, 0.0], 'initial.intensity': float(TU_IN), 'initial.viscosityRatio': float(NUT_RATIO_IN),
    'numerics.residualTarget': 1e-7, 'run.iterations': 8000, 'run.writeEvery': 8000,
}
RESOLVED = {'boundaries.plate.wallTreatment': 'resolved'}
VARIANTS = [
    {'name': 'res_coarse', 'twoD': True, 'cores': 2, 'solveMinutes': 40, 'mesh': mesh2d(0.004, 18, 1.3, 1e-5), 'setup': RESOLVED,
     'note': 'wall-resolved, 2D mesher, plate cells 4 mm, 18 layers ratio 1.3, first cell at most 0.01 mm'},
    {'name': 'res_fine', 'twoD': True, 'cores': 2, 'solveMinutes': 120, 'mesh': mesh2d(0.002, 17, 1.25, 1e-5), 'setup': RESOLVED,
     'note': 'wall-resolved, 2D mesher, plate cells 2 mm, 17 layers ratio 1.25, first cell at most 0.01 mm'},
    {'name': 'wf_coarse', 'twoD': True, 'cores': 2, 'solveMinutes': 40, 'mesh': mesh2d(0.004, 4, 1.2, 1e-3), 'expected': EXPECTED_WF,
     'note': 'wall functions, 2D mesher, plate cells 4 mm, 4 layers ratio 1.2 (first cell 0.66 mm)'},
    {'name': 'wf_fine', 'twoD': True, 'cores': 2, 'solveMinutes': 120, 'mesh': mesh2d(0.002, 3, 1.2, 1e-3), 'expected': EXPECTED_WF,
     'note': 'wall functions, 2D mesher, plate cells 2 mm, 3 layers ratio 1.2 (first cell 0.49 mm)'},
]
# 2026-11-26, diagnostics of the first runs (Cf -6.7 % coarse, -4.7 % fine; u+ 0.7 too high from y+ 10 up on both):
# the same coarse mesh with the layers growing at 1.15 instead of 1.3 (26 layers to the same stack): is the
# buffer layer resolved?
VARIANTS.append(dict(VARIANTS[0], name='res_coarse_r115', mesh=mesh2d(0.004, 26, 1.15, 1e-5),
                     note='as res_coarse, 26 layers ratio 1.15 (diagnostic: the layers\' growth)'))
# and with the first cell 2.5 times thinner (0.004 mm, its centre at y+ about 0.35; 20 layers ratio 1.25) on the
# 2 mm plate cells: is the near-wall omega resolved? (0.002 mm on the 4 mm cells gave aspect ratio over 1000: the
# mesh check failed)
VARIANTS.append(dict(VARIANTS[1], name='res_fine_y04', mesh=mesh2d(0.002, 20, 1.25, 4e-6),
                     note='as res_fine, first cell at most 0.004 mm, 20 layers ratio 1.25 (diagnostic: the first cell)'))
# and on the 1 mm plate cells with the first cell at 0.002 mm (centre at y+ about 0.18): the first cell's series
VARIANTS.append(dict(VARIANTS[1], name='res_xfine_y02', mesh=mesh2d(0.001, 20, 1.25, 2e-6), solveMinutes=180,
                     note='wall-resolved, 2D mesher, plate cells 1 mm, first cell at most 0.002 mm, 20 layers ratio 1.25'))
# plate cells 1 mm: the third step of the cell-size series (4, 2, 1 mm)
VARIANTS.append(dict(VARIANTS[0], name='res_xfine', mesh=mesh2d(0.001, 14, 1.25, 1e-5), solveMinutes=180,
                     note='wall-resolved, 2D mesher, plate cells 1 mm, 14 layers ratio 1.25, first cell at most 0.01 mm'))


# ----------------------------------------------------------------------------- post --
def friction_curve(ctx, patch, speed=None):
    """(x, Cf) along a wall: the wall shear's magnitude, signed by its x component (positive where the flow runs
    downstream; OpenFOAM's sign of the shear is taken from the attached flow ahead of x = 0.3), against the free
    stream `speed` (this case's U if not given)."""
    ctx.ensure(['wallShearStress'])
    X, tx, A = ctx.patch_cells('wallShearStress:x', patch, areas=True)
    ty = ctx.patch_cells('wallShearStress:y', patch)[1]
    tz = ctx.patch_cells('wallShearStress:z', patch)[1]
    up = (X[:, 0] > 0.05) & (X[:, 0] < 0.3)
    s = -1.0 if np.median(tx[up]) < 0 else 1.0
    cf = np.sqrt(tx ** 2 + ty ** 2 + tz ** 2) * np.sign(s * tx) / (0.5 * ctx.phys.rho * (speed or U) ** 2)
    return wall_curve(X[:, 0], cf, A)


def column(ctx, x):
    """(y, u) of the cells cut by the plane at x: the middle of each cut piece's height and the cell's U:x (the
    reader may give a cell as two pieces: the same y and value twice, harmless for the measures)."""
    import fields as FIELDS
    from vtk.util.numpy_support import vtk_to_numpy
    cut = FIELDS.cut_plane(ctx.data, (x, 0.5, T2D / 2), (1, 0, 0))
    pts = vtk_to_numpy(cut.GetPoints().GetData()).astype(float)
    ys = []
    for i in range(cut.GetNumberOfCells()):
        ids = cut.GetCell(i).GetPointIds()
        yy = [pts[ids.GetId(k), 1] for k in range(ids.GetNumberOfIds())]
        ys.append(0.5 * (min(yy) + max(yy)))       # the middle of the cell's height (its piece may be a triangle)
    u = ctx.values(cut.GetCellData(), 'U:x')
    y = np.array(ys)
    o = np.argsort(y)
    return y[o], np.asarray(u)[o]


def post(ctx):
    xc, cf = friction_curve(ctx, 'plate')
    xr, cr = reference_cf()
    out = {'Cf_x097': at(xc, cf, X_CF), 'Cf_x190': at(xc, cf, 1.90334),
           'Cf_rms': rms_relative(xc, cf, xr, cr, CF_WINDOW)}
    rows = ['x,cf_computed,cf_reference_cfl3d']
    rows += ['%.6f,%.7e,%s' % (x, c, ('%.7e' % np.interp(x, xr, cr)) if xr[0] <= x <= xr[-1] else '') for x, c in zip(xc, cf)]
    Path(ctx.case, 'skin_friction.csv').write_text('\n'.join(rows) + '\n')
    # u+ against y+ at x = 0.97008, in the computed wall units (each code its own, as the TMR's file)
    c = at(xc, cf, X_PROF)
    resolved = ctx.model['boundaries'].get('plate', {}).get('wallTreatment') == 'resolved'
    if c and c > 0:
        ut = U * np.sqrt(0.5 * c)
        y, u = column(ctx, X_PROF)
        yp, up = y * ut / NU, u / ut
        out['uplus_rms_x097'] = uplus_rms(yp, up, UPLUS_WINDOW_RES if resolved else UPLUS_WINDOW_WF)
        out['yplus_first_x097'] = float(yp[0]) if len(yp) else None
        yr, ur = reference_uplus()
        rows = ['yplus,uplus_computed,uplus_reference_cfl3d']
        rows += ['%.5g,%.5g,%s' % (a, b, ('%.5g' % np.interp(np.log10(a), np.log10(yr), ur)) if yr[0] <= a <= yr[-1] else '')
                 for a, b in zip(yp, up)]
        Path(ctx.case, 'uplus_x097.csv').write_text('\n'.join(rows) + '\n')
    else:
        out['uplus_rms_x097'] = None
    # first-cell y+ over the plate from the wall shear (cell centre at half the first layer)
    return out


NOTES = """
**Where it stands (runs of 2026-11-26, OpenFOAM 14, two cores each): two variants pass, wall functions on 2 mm
plate cells and wall-resolved on 1 mm cells with the first cell centre at y+ 0.18. Wall-resolved, the friction
depends on the first cell: 4.5 to 7 % low with its centre at y+ 0.85, 0.8 % low at y+ 0.37, +0.5 % at 0.18.**

| variant | cells | first cell centre y+ | Cf x=0.97 | Cf RMS 0.1..1.9 | u+ RMS | iterations | s |
|---|---|---|---|---|---|---|---|
| res_coarse (4 mm) | 19 318 | 0.84 | -6.7 % | 6.1 % | 5.7 % | 8000 | 163 |
| res_fine (2 mm) | 52 584 | 0.90 | -4.7 % | 6.4 % | 5.8 % | 8000 | 476 |
| res_xfine (1 mm) | 155 198 | 0.90 | -4.5 % | 6.3 % | 5.8 % | 2441 (residuals 1e-7) | 603 |
| res_fine_y04 (2 mm) | 56 082 | 0.37 | -0.8 % | 3.8 % | 3.0 % | 8000 | 582 |
| res_xfine_y02 (1 mm) | 169 190 | 0.18 | +0.5 % | 2.4 % | 1.6 % | 8000 | 2918 |
| res_coarse_r115 (4 mm) | 23 974 | 0.88 | -7.2 % | 6.4 % | 5.6 % | 8000 | 211 |
| wf_coarse (4 mm) | 11 170 | 60 | -0.8 % | 18.5 % | 2.8 % | 8000 | 104 |
| wf_fine (2 mm) | 36 260 | 45 | +1.1 % | 4.6 % | 2.1 % | 1181 (residuals 1e-7) | 63 |

(tolerances, fixed before the runs: wall-resolved 3 %, 3 %, 2 %; wall functions 12 %, 12 %, 6 %.)

- **Wall-resolved, the first cell.** With the first cell 0.01 mm (centre at y+ 0.85 to 0.9 at x = 0.97) the
  friction is low on every plate cell size and converges to about -4.4 % (4, 2, 1 mm: -6.7, -4.7, -4.5 %), and
  u+ is 0.7 to 1.2 too high from y+ 10 outwards: the buffer layer is too laminar. With the first cell at
  0.004 mm (centre at y+ 0.37) the same 2 mm mesh gives -0.8 % at x = 0.97 and u+ only 0.3 to 0.5 too high;
  between x = 0.2 and 0.6, where the friction is higher and so the first cell's y+ too, it is still 3 to 5.5 %
  low (that is the Cf RMS of 3.8 %). On 1 mm cells with the first cell at 0.002 mm (centre at y+ 0.18) every
  measure passes: Cf +0.5 % at x = 0.97, RMS 2.4 %, u+ RMS 1.6 %. OpenFOAM's omegaWallFunction puts the near-wall value 6 nu / (beta1 y^2) into
  the first cell's centre; the TMR's codes set the wall value from it (60 nu / (beta1 d^2)). OpenFOAM's k-omega
  SST with a resolved wall wants the first cell centre at y+ of 0.2 to 0.3 for 1 % on the friction, not "about
  1". Ruled out on the coarse mesh: the layers' growth (1.15 instead of 1.3: -7.2 %), the gradient scheme (Gauss
  linear instead of limited least squares: -8.2 %), second-order turbulence convection (-6.5 %), k = 0 at the
  wall instead of the wall function's zero gradient (Cf unchanged to 5 digits), iterative convergence (continued
  from 8000 to 12000 iterations: Cf unchanged to 5 digits).
- **Wall functions.** At x = 0.97 within 1.1 % on both meshes (first cell centre y+ 45 and 60). The boundary layer
  becomes turbulent late: the friction is 0.2 to 0.35 of the reference (laminar) up to x = 0.13 on 4 mm cells
  and up to 0.08 on 2 mm cells, against at once (x = 0.003) when resolved. The TMR's inflow turbulence is very
  low (0.039 %, eddy viscosity 0.009 of the molecular one) and the turbulence has to start in the layer itself,
  which a wall-function cell 0.5 to 0.7 mm tall does later. wf_coarse misses on the Cf RMS for that alone (it
  starts at x = 0.1); past x = 0.2 it is within 6 %, past 0.3 within 4.5 %.
- **The cost of incompressible flow** is in the tolerances: the TMR's incompressible codes are 0.7 to 1.1 % above
  the compressible reference at x = 0.97 on the finest grid.
- **Note on the TMR and OpenFOAM.** The TMR's page "OpenFOAM issues for SA, SST, and Wilcox2006 models" says that in
  2014 OpenFOAM's SST did not match its equations (Gomez et al., AIAA 2014-2087; the changes are in the TMR's
  ChangesToOpenFOAM.pdf, fetched but not read here: no PDF reader on this machine). The SST here is OpenFOAM 14's.

**Mesh.** The 2D mesher's layer stack is about one plate cell thick (2.5 mm on 4 mm cells, 1.4 mm on 2 mm cells),
the cell above it 4.6 to 4.9 times the last layer. A slab with offset layers was not tried: the slab needs its
four cells across everywhere in the 2.3 m by 1 m domain (about 100 times the 2D mesher's cells).
"""
