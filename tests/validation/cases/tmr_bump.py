# SPDX-License-Identifier: GPL-3.0-or-later
"""Bump in a channel (NASA TMR "2DB"), k-omega SST, against the TMR's CFL3D results (SST-2003m).

Every reference number comes from the NASA Turbulence Modeling Resource (TMR, fetched 2026-11-26 from
https://tmbwg.github.io/turbmodels/, the site's home since 2026-02-24); the files are kept unchanged in
tests/validation/data/tmr_bump/ (SOURCES.txt there: URLs, sha256).

  * Set-up and geometry (page "2D Bump-in-channel Verification Case - Intro Page", bump.html): M = 0.2,
    Re = 3 million per unit length; the viscous wall from x = 0 to 1.5 with the bump
    y = 0.05 sin^4(pi x / 0.9 - pi / 3) for 0.3 <= x <= 1.2 (y = 0 elsewhere on the wall); symmetry on the lower
    boundary from the inflow at x = -25 to the wall and from the wall to the outflow at x = 26.5 (grids page,
    bump_grids.html); the top at y = 5, a symmetry plane. The TMR's coarsest grid (bump_4levelsdown_89x41.p2dfmt)
    follows the formula to 1.3e-7 (checked in tests/validation/setup_checks.py).
  * Inflow turbulence (pages "SSTm Expected Results" and "SST-2003m Expected Results", bump_sst.html and
    bump_sst2003.html): k = 9e-9 a^2, omega = 1e-6 rho a^2 / mu; at M = 0.2 that is an intensity of 0.039 % and an
    eddy viscosity of 0.009 times the molecular one (the same numbers as the flat plate's page states).
  * Reference: SST-2003m, the TMR's form closest to OpenFOAM's kOmegaSST (strain rate in the eddy-viscosity limiter,
    production limited at 10 beta* k omega, the 2003 cross-diffusion floor): cf_bump_sst2003.dat and
    cp_bump_sst2003.dat (CFL3D and FUN3D, finest grid 1409 x 641), cf_convergence_sst2003.dat (Cf at x = 0.6321975,
    0.75 and 0.8678025 on five grids), force_convergence_sst2003.dat. The SSTm files (cf_bump_sst.dat,
    cp_bump_sst.dat, cf_convergence_sst.dat) are kept as the second reference: the TMR says the versions' results
    "are somewhat different" (Cf 1.4 % lower at the peak, 4.3 % lower at x = 0.8678 with SSTm).
  * Incompressible here: the TMR says its case is compressible and an incompressible code's results "may be close -
    but not quite the same". Cost, from sources: on the flat plate the incompressible codes' Cf is 0.7 to 1.1 %
    higher (tmr_flat_plate); the pressure coefficient at M = 0.2 is larger than the incompressible one by the
    Prandtl-Glauert factor 1 / sqrt(1 - 0.04) = 1.0206 (linear theory, apt for a 5 % bump). Both are in the
    tolerances, not taken off the reference.

Not from a source, and said so: the mesh, the solver numerics, and the boundary types (a velocity inlet with the
TMR's turbulence, a fixed-pressure outlet; the TMR's own boundary types are a figure). Cp is taken against the
outlet's static pressure, as the TMR's codes fix the outflow pressure at the free-stream value.
"""
from pathlib import Path
import importlib.util

import numpy as np
import geom

_spec = importlib.util.spec_from_file_location('vcase_tmr_flat_plate_helpers', str(Path(__file__).with_name('tmr_flat_plate.py')))
FP = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(FP)

TITLE = 'Bump in a channel, Re 3 million per m (NASA TMR), k-omega SST'
ABOUT = '''
The NASA Turbulence Modeling Resource's bump-in-channel: a viscous wall from x = 0 to 1.5 m carrying a bump
0.05 m high (y = 0.05 sin^4(pi x / 0.9 - pi / 3) for 0.3 <= x <= 1.2 m), symmetry from the inflow at x = -25 m
to the wall and from the wall to the outflow at x = 26.5 m, the top at y = 5 m a symmetry plane; air at
44.3 m/s (Re = 3 million per metre), incompressible here (the TMR runs Mach 0.2), fully turbulent, k-omega SST
with the TMR's inflow turbulence (0.039 %, eddy viscosity 0.009 of the molecular one), steady. Compared with
the TMR's CFL3D SST-2003m results on its finest grid: the skin friction at the three stations of its
grid-convergence study (x = 0.632, 0.75, 0.868 m), the pressure coefficient at the bump's top (x = 0.75), the
RMS difference of Cf over 0.1 <= x <= 1.4 relative to the reference, and the RMS difference of Cp over the
wall. The curves are in each variant's skin_friction.csv and pressure.csv.
'''
REFERENCE = ('NASA Turbulence Modeling Resource, "2D Bump-in-channel" (verification case pages bump.html, bump_sst2003.html, '
             'https://tmbwg.github.io/turbmodels/): CFL3D SST-2003m on the finest 1409 x 641 grid, Cf 5.0247e-3, 5.9333e-3 and '
             '2.6025e-3 at x = 0.632, 0.75 and 0.868 (cf_convergence_sst2003.dat), Cp -0.6699 at x = 0.75 (cp_bump_sst2003.dat), '
             'skin friction along the wall (cf_bump_sst2003.dat). Tolerances from the same pages: the two codes\' grid '
             'convergence and scatter and the cost of running incompressible. The SSTm results are a second reference '
             '(information). Copies in tests/validation/data/tmr_bump.')

DATA = Path(__file__).resolve().parents[1] / 'data' / 'tmr_bump'
RHO, MU = FP.RHO, FP.MU
NU = MU / RHO
RE = 3.0e6                                       # per metre
U = RE * NU                                      # 44.33 m/s
X_IN, X_OUT, H = -25.0, 26.5, 5.0                # bump_grids.html
X_LE, X_TE = 0.0, 1.5                            # the viscous wall
STATIONS = (0.6321975, 0.75, 0.8678025)          # cf_convergence_sst2003.dat
CF_WINDOW = (0.1, 1.4)                           # away from the singular leading edge and the trailing edge's
                                                 # "locally anomalous behavior" (page)
CP_WINDOW = (0.0, 1.5)                           # the whole wall
M_TMR = 0.2
PG = 1.0 / np.sqrt(1.0 - M_TMR ** 2)             # Prandtl-Glauert factor, 1.0206
K_IN = 9e-9 * (U / M_TMR) ** 2
OMEGA_IN = 1e-6 * (U / M_TMR) ** 2 / NU
TU_IN = np.sqrt(2.0 * K_IN / 3.0) / U
NUT_RATIO_IN = K_IN / OMEGA_IN / NU
L_IN = np.sqrt(K_IN) / (0.09 ** 0.25 * OMEGA_IN)
T2D = 0.1
RUN = 0.3                                        # the stretch of the symmetry planes next to the wall that gets the
                                                 # wall's cells and layers (see mesh2d)


def bump_y(x):
    """The TMR's bump: y = 0.05 sin^4(pi x / 0.9 - pi / 3) on 0.3 <= x <= 1.2, 0 elsewhere."""
    x = np.asarray(x, float)
    return np.where((x >= 0.3) & (x <= 1.2), 0.05 * np.sin(np.pi * x / 0.9 - np.pi / 3.0) ** 4, 0.0)


# ---------------------------------------------------------------- the source's data --
def reference(kind='cf', model='sst2003', code='CFL3D'):
    """(x, value) of cf or cp on the wall (0 <= x <= 1.5), finest grid, from cf_bump_<model>.dat / cp_bump_<model>.dat."""
    a = FP.zones(DATA / ('%s_bump_%s.dat' % (kind, model)))[code]
    a = a[(a[:, 0] >= X_LE) & (a[:, 0] <= X_TE)]
    return a[:, 0], a[:, 1]


def convergence(model='sst2003'):
    return FP.zones(DATA / ('cf_convergence_%s.dat' % model))


def _station_refs(model):
    z = convergence(model)
    pre = 'CFL3D sst-2003, x=' if model == 'sst2003' else 'CFL3D, x='
    return {s: float(z[pre + str(s)][0, 3]) for s in STATIONS}


CF_REF = _station_refs('sst2003')
CF_REF_SSTM = _station_refs('sst')
CP_REF = {s: float(np.interp(s, *reference('cp'))) for s in STATIONS}
CP_REF_SSTM = {s: float(np.interp(s, *reference('cp', 'sst'))) for s in STATIONS}


def grid_file():
    v = (DATA / 'bump_4levelsdown_89x41.p2dfmt').read_text().split()
    ni, nj = int(v[1]), int(v[2])
    a = np.array(v[3:3 + 2 * ni * nj], float)
    return a[:ni * nj].reshape(nj, ni), a[ni * nj:].reshape(nj, ni)


def geometry_checks():
    gx, gy = grid_file()
    xs = np.linspace(0, 1.5, 150001)
    ys = bump_y(xs)
    return {'x_inlet': float(gx.min()), 'x_outlet': float(gx.max()), 'top': float(gy.max()),
            'grid_wall_vs_formula': float(np.abs(gy[0] - bump_y(gx[0])).max()),
            'bump_height': float(ys.max()), 'x_bump_top': float(xs[np.argmax(ys)]),
            'U': U, 'Tu': TU_IN, 'nut_ratio': NUT_RATIO_IN}


# ---------------------------------------------------------------- tolerances --------
# Fixed 2026-11-26 before any run of this case, from the TMR's numbers (files named):
#  * Cf at the three stations, wall-resolved: 6 %. On the TMR's third grid (177 x 81, 14 080 cells) the two codes are
#    -4.0 / -3.9 % (x = 0.75), -2.0 / -1.7 % (0.632), -0.6 / +4.9 % (0.868) off CFL3D's finest-grid value
#    (cf_convergence_sst2003.dat); the incompressible offset on the flat plate is +0.7 to +1.1 %. 4.9 + 1.1: 6 %.
#  * Cf RMS over 0.1 <= x <= 1.4, wall-resolved: 7 %: the codes differ by 0.9 % RMS over that range on the finest grid
#    (cf_bump_sst2003.dat), plus the 6 % above.
#  * Cp at x = 0.75: 5 %: the Prandtl-Glauert factor (incompressible |Cp| 2.0 % smaller), the lift's grid error on the
#    third grid (CFL3D -2.1 %, FUN3D -0.4 %, force_convergence_sst2003.dat; the lift is the integrated pressure), 0.1 %
#    between the codes on the finest grid: 4.2, rounded up.
#  * Cp RMS over the wall (absolute, in Cp): 0.01: 2.0 % of the reference's RMS Cp over the wall (0.185) is 0.0037,
#    and 2.1 % of it for the grid is 0.0039: 0.0076, rounded up.
#  * Wall functions: the flat plate's wall-function allowance (the log law's shift against the SST profile at a first
#    cell centre of y+ 30: 9.4 %, tmr_flat_plate) added to the Cf tolerances: 15 % at the stations, 16 % RMS. Over the
#    bump the friction falls to 0.0012 (x = 0.98), where a first cell sized for y+ 50 on the plate sits near y+ 25:
#    the allowance may be short there, which is a finding, not a reason to widen it. Cp keeps its tolerances: it is
#    the outer flow's, which the wall treatment changes only through the displacement thickness.
def _expected(cf_tol, rms_tol):
    e = {'Cf_x%.4f' % s: (CF_REF[s], cf_tol, '-') for s in STATIONS}
    e.update({'Cp_x0.7500': (CP_REF[0.75], 0.05, '-'), 'Cf_rms': (0.0, rms_tol, 'fraction'), 'Cp_rms': (0.0, 0.01, 'Cp')})
    return e


EXPECTED = _expected(0.06, 0.07)
EXPECTED_WF = _expected(0.15, 0.16)
SECOND = {'label': 'TMR SSTm (CFL3D)', 'expected': dict({'Cf_x%.4f' % s: (CF_REF_SSTM[s], 0.06, '-') for s in STATIONS},
                                                         **{'Cp_x0.7500': (CP_REF_SSTM[0.75], 0.05, '-')}),
          'about': 'The TMR\'s SSTm results (the 1994 form with vorticity in the eddy-viscosity limiter), information only: '
                   'the TMR says SSTm and SST-2003m give "somewhat different" results on this case.'}


# ------------------------------------------------------------------------- geometry --
def wall_points(dx):
    """The wall from x = 0 to 1.5: straight ends, the bump sampled every dx."""
    xs = np.r_[0.0, np.linspace(0.3, 1.2, int(np.ceil(0.9 / dx)) + 1), 1.5]
    return [(float(x), float(bump_y(x))) for x in xs]


def geometry(v):
    """The 2D mesher's ribbon. The symmetry planes next to the wall are split: the RUN m beside it (runin_near,
    runout_near) take the wall's cells and layers; the rest (runin, runout) have neither."""
    return geom.ribbon([('inlet', geom.line((X_IN, H), (X_IN, 0.0), 4)), ('runin', geom.line((X_IN, 0.0), (-RUN, 0.0), 50)),
                        ('runin_near', geom.line((-RUN, 0.0), (0.0, 0.0), 6)), ('bump', wall_points(v.get('dx', 0.002))),
                        ('runout_near', geom.line((X_TE, 0.0), (X_TE + RUN, 0.0), 6)),
                        ('runout', geom.line((X_TE + RUN, 0.0), (X_OUT, 0.0), 50)),
                        ('outlet', geom.line((X_OUT, 0.0), (X_OUT, H), 4)), ('top', geom.line((X_OUT, H), (X_IN, H), 100))],
                       T2D, walls=('bump',))


def mesh2d(size, n, ratio, first, band=0.05):
    """2D mesher: cells of `size` within `band` of the wall and of the symmetry stretches next to it, coarser to
    0.512 m away; the 2D mesher's own layers on the wall and those stretches (so that the stack runs on past the
    wall's ends instead of turning round them: see flat_plate, 2026-11-24)."""
    one = {'nLayers': n, 'thicknessRatio': ratio, 'maxFirstLayerThickness': first}
    near = ('bump', 'runin_near', 'runout_near')
    return {'maxCellSize': 0.512,
            'localRefinement': {p: {'cellSize': size, 'refinementThickness': band} for p in near},
            'boundaryLayers': {'patchBoundaryLayers': dict({p: dict(one) for p in near},
                                                            **{p: dict(one, maxFirstLayerThickness=0.1) for p in ('runin', 'runout')})}}


BASE_SETUP = {
    'physics.fluid': 'air', 'physics.turbulence': 'kOmegaSST',
    'boundaries.inlet.role': 'velocityInlet', 'boundaries.inlet.speed': U,
    'boundaries.inlet.intensity': float(TU_IN), 'boundaries.inlet.lengthScale': float(L_IN),
    'boundaries.outlet.role': 'pressureOutlet', 'boundaries.top.role': 'symmetry',
    'boundaries.runin.role': 'symmetry', 'boundaries.runin_near.role': 'symmetry',
    'boundaries.runout.role': 'symmetry', 'boundaries.runout_near.role': 'symmetry', 'boundaries.bump.role': 'wall',
    'initial.U': [U, 0.0, 0.0], 'initial.intensity': float(TU_IN), 'initial.viscosityRatio': float(NUT_RATIO_IN),
    'numerics.residualTarget': 1e-7, 'run.iterations': 8000, 'run.writeEvery': 8000,
}
RESOLVED = {'boundaries.bump.wallTreatment': 'resolved'}
VARIANTS = [
    {'name': 'res_coarse', 'twoD': True, 'cores': 2, 'solveMinutes': 40, 'mesh': mesh2d(0.004, 18, 1.3, 1e-5), 'setup': RESOLVED,
     'secondReference': SECOND, 'note': 'wall-resolved, 2D mesher, wall cells 4 mm, 18 layers ratio 1.3, first cell at most 0.01 mm'},
    {'name': 'res_fine', 'twoD': True, 'cores': 2, 'solveMinutes': 40, 'mesh': mesh2d(0.002, 17, 1.25, 1e-5), 'setup': RESOLVED,
     'secondReference': SECOND, 'note': 'wall-resolved, 2D mesher, wall cells 2 mm, 17 layers ratio 1.25, first cell at most 0.01 mm'},
    {'name': 'wf_coarse', 'twoD': True, 'cores': 2, 'solveMinutes': 40, 'mesh': mesh2d(0.004, 3, 1.2, 1e-3), 'expected': EXPECTED_WF,
     'note': 'wall functions, 2D mesher, wall cells 4 mm, 3 layers ratio 1.2 (first cell about 0.97 mm)'},
    {'name': 'wf_fine', 'twoD': True, 'cores': 2, 'solveMinutes': 40, 'mesh': mesh2d(0.002, 2, 1.2, 1e-3), 'expected': EXPECTED_WF,
     'note': 'wall functions, 2D mesher, wall cells 2 mm, 2 layers ratio 1.2 (first cell about 0.8 mm)'},
]
# 2026-11-26: on the flat plate a first cell 2.5 times thinner (centre at y+ 0.35 instead of 0.85) took the
# wall-resolved friction from -4.7 % to -0.8 % (tmr_flat_plate res_fine_y04); the same here
VARIANTS.append(dict(VARIANTS[1], name='res_fine_y04', mesh=mesh2d(0.002, 20, 1.25, 4e-6),
                     note='as res_fine, first cell at most 0.004 mm, 20 layers ratio 1.25'))


# ----------------------------------------------------------------------------- post --
def pressure_curve(ctx):
    """(x, Cp) on the wall against the outlet's static pressure."""
    X, p, A = ctx.patch_cells('p', 'bump', areas=True)
    pe = ctx.patch('p', 'outlet')
    p0 = float(pe['mean']) if pe else 0.0
    return FP.wall_curve(X[:, 0], (p - p0) / (0.5 * ctx.phys.rho * U ** 2), A)


def post(ctx):
    xc, cf = FP.friction_curve(ctx, 'bump', U)
    xp, cp = pressure_curve(ctx)
    out = {}
    for s in STATIONS:
        out['Cf_x%.4f' % s] = FP.at(xc, cf, s)
        out['Cp_x%.4f' % s] = FP.at(xp, cp, s)
    xr, cr = reference('cf')
    out['Cf_rms'] = FP.rms_relative(xc, cf, xr, cr, CF_WINDOW)
    xq, cq = reference('cp')
    m = (xq >= CP_WINDOW[0]) & (xq <= CP_WINDOW[1]) & (xq >= xp.min()) & (xq <= xp.max())
    out['Cp_rms'] = float(np.sqrt(np.mean((np.interp(xq[m], xp, cp) - cq[m]) ** 2))) if m.any() else None
    out['Cf_min'] = float(cf[(xc > 0.1) & (xc < 1.4)].min())
    # information, not compared (added 2026-11-26 after the first runs): the wall values ripple from face to face
    # over the bump's slopes with a period of the cell size over the slope (8 mm on 2 mm cells), where the layer
    # stack's top steps through the grid; the means over x = s - 0.01 .. s + 0.01, computed and reference, show
    # the trend under the ripple
    for s in STATIONS:
        w = np.abs(xc - s) <= 0.01
        wr = np.abs(xr - s) <= 0.01
        out['Cf_mean_x%.4f' % s] = float(cf[w].mean()) if w.any() else None
        out['Cf_mean_ref_x%.4f' % s] = float(cr[wr].mean()) if wr.any() else None
        w = np.abs(xp - s) <= 0.01
        wq = np.abs(xq - s) <= 0.01
        out['Cp_mean_x%.4f' % s] = float(cp[w].mean()) if w.any() else None
        out['Cp_mean_ref_x%.4f' % s] = float(cq[wq].mean()) if wq.any() else None
    rows = ['x,cf_computed,cf_reference_cfl3d_sst2003']
    rows += ['%.6f,%.7e,%s' % (x, c, ('%.7e' % np.interp(x, xr, cr)) if xr[0] <= x <= xr[-1] else '') for x, c in zip(xc, cf)]
    Path(ctx.case, 'skin_friction.csv').write_text('\n'.join(rows) + '\n')
    rows = ['x,cp_computed,cp_reference_cfl3d_sst2003']
    rows += ['%.6f,%.6f,%s' % (x, c, ('%.6f' % np.interp(x, xq, cq)) if xq[0] <= x <= xq[-1] else '') for x, c in zip(xp, cp)]
    Path(ctx.case, 'pressure.csv').write_text('\n'.join(rows) + '\n')
    return out


NOTES = """
**Where it stands (runs of 2026-11-26, OpenFOAM 14, two cores each): no variant passes.** The pressure is
right, the skin friction is not.

| variant | cells | Cf x=0.632 | Cf x=0.75 | Cf x=0.868 | Cp x=0.75 | Cf RMS | Cp RMS |
|---|---|---|---|---|---|---|---|
| res_coarse | 22 734 | -7.5 % | -10.8 % | +3.4 % | -0.7 % | 13.2 % | 0.0084 |
| res_fine | 55 362 | -21.4 % | -6.9 % | -9.3 % | +4.5 % | 17.8 % | 0.0080 |
| res_fine_y04 | 59 244 | -14.8 % | -8.7 % | -19.0 % | +2.3 % | 14.1 % | 0.0059 |
| wf_coarse | 12 054 | -24.5 % | -9.1 % | -45.7 % | -1.0 % | 31.9 % | 0.0252 |
| wf_fine | 35 952 | -76.7 % | -35.8 % | -61.0 % | +14.9 % | 38.0 % | 0.0171 |

(tolerances: Cf 6 %, wall functions 15 %; Cp 5 %; Cf RMS 7 %, 16 %; Cp RMS 0.01). Against the TMR's SSTm results
(second reference) the wall-resolved numbers move by 1 to 5 points, not enough to matter.

- **A ripple over the slopes.** The wall values swing from face to face over the bump's slopes, with a period of
  the cell size divided by the slope (8 mm on the 2 mm cells, where the slope is about 0.25): the 2D mesher's
  layer stack is about as thick as one grid cell, and over a slope its top steps through the grid. On res_fine
  the wall Cp swings by up to 0.15 between neighbouring faces at the crest (-0.583 to -0.735 within 8 mm;
  reference -0.670) and Cf between 0.76 and 1.04 of the reference. The comparison at a station takes the curve at that point, so it reads
  whatever phase of the ripple lies there: that alone gives the +4.5 % on Cp at x = 0.75 of res_fine and the
  scatter between the stations. The ripple is steady (res_fine continued from 8000 to 10000 iterations: every
  compared number constant to 4 digits).
- **Under the ripple** (the mean over x = s +- 0.01, written to result.json as Cf_mean_x.. and Cp_mean_x.. with
  the reference's mean beside it; information, added after these runs): Cp is within 2.5 % at the three
  stations on every variant except wf_fine (+5 % at 0.868, +3 % at the crest). Wall-resolved Cf is 9 % low at
  0.632 and 0.75 and 9 % high at 0.868 (res_coarse), 10 to 14 % low at all three (res_fine); ahead of the bump
  (x = 0.1 to 0.4) it is 5 to 8 % low, as on the flat plate (tmr_flat_plate: -4.7 to -6.7 % at x = 0.97).
  The finer mesh is further off, not nearer. A first cell 2.5 times thinner (res_fine_y04: centre at y+ about
  0.35, which on the flat plate took the error at x = 0.97 from -4.7 to -0.8 %) brings the flat part ahead of the
  bump to 3 to 6 % low, but over the bump the friction stays 10 to 21 % low under the ripple (-10, -13, -21 % at
  the three stations; at x = 1.0, after the crest, -36 % at the point). So on the bump the first cell is not the main error;
  the ripple, from the layer stack stepping through the grid, is the suspect.
- **Wall functions fail on the bump.** The friction is 0.3 to 0.4 of the reference up to x = 0.15 (the layer
  becomes turbulent late on a wall-function mesh: see tmr_flat_plate), 0.9 to 1.25 of it from 0.2 to 0.4,
  then, under the ripple, 10 to 40 % low (wf_coarse) and 50 to 70 % low (wf_fine) over the bump. The wall function there takes its y+ from k (the k-based y+ is 20 to 65 over the
  bump), and k in the first cell lags behind the friction in the strong acceleration ahead of the crest: the
  friction it gives follows k, not the flow. wf_fine stopped on its residual target at 1310 iterations (all
  residuals 1e-7).
- **Convergence.** Wall-resolved: 8000 iterations, the pressure residual levels at 3e-4 to 1e-3 (the
  nearly uniform pressure of most of the domain scales it), every compared number constant to 4 digits from
  8000 to 10000 (res_fine continued). wf_coarse ran 8000 iterations with residuals 1e-4 to 3e-3 (not
  continued). Time on two cores: 62 to 540 s.

**Mesh.** The 2D mesher carries the layer count along the whole lower boundary, also onto the 25 m symmetry
stretches without layers asked for; with the wall's first-cell limit (0.01 mm) on them too, the cells there
reached aspect ratio 54 853 and the mesh check failed. Those stretches now keep the count without the limit
(largest aspect ratio 765). The 0.3 m of symmetry beside the wall's ends (runin_near, runout_near) take the
wall's cells and layers, so that the stack runs on past the wall's ends.

**Open:** the ripple (a 2D-mesher matter: a thicker stack, or more cells across it, would move the step away from
the wall); the low wall-resolved friction, shared with the flat plate; offset layers on a slab were not tried
(the slab needs its 4 cells across everywhere, 50 m long: far more cells than the 2D mesher).
"""
