# SPDX-License-Identifier: GPL-3.0-or-later
"""Lid-driven square cavity, laminar, Re = 100, 400 and 1000, against the centreline tables of Ghia, Ghia and Shin.

Every reference number comes from files kept unchanged in tests/validation/data/lid_cavity/ (SOURCES.txt there:
URLs, sha256). The paper itself (J. Comput. Phys. 48, 387-411, 1982) could not be fetched; its tables were taken
from two independent machine-readable reproductions that both say they are Ghia's tables, and checked against
each other (`reproductions_agree`):

  * ghiau.txt, ghiav.txt: Table I (u along the vertical centreline) and Table II (v along the horizontal
    centreline), as published by I. Pribec (GitHub gists, 2019). ghiav.txt carries the note "The velocity for
    Re = 400 and point (x,v) = (0.9063,-0.23827) is probably wrong" (quoted, not corrected here).
  * oceananigans_plot_lid_driven_cavity.py: the same tables in the validation script of the Oceananigans.jl
    model ("Data from tables 1, 2, and 4 of Ghia et al. (1982)"). Every value of Table I agrees with ghiau.txt;
    in Table II one value differs: Re = 1000 at x = 0.9063, -0.51500 in ghiav.txt and -0.51550 in Oceananigans.
    Which one the paper prints could not be checked; ghiav.txt is used, and the difference (0.0005) is far
    below the tolerances.
  * lethe_ref-2d-erturk-u.txt: u along the vertical centreline at Re = 1000 by Erturk, Corke and Gokcol (2005,
    601 x 601 grid), from the examples of the Lethe CFD code. Used only to set the tolerances: the difference
    between two published solutions (see TOL below).

Not compared, and said so: the centre of the primary vortex. Ghia's Table V (vortex centres) is not in any of the
fetched files and no fetchable source tabulating it was found; the computed centre (minimum of the stream
function) is written to result.json as information only (vortex_x, vortex_y, psi_min).
"""
from pathlib import Path
import ast
import re

import numpy as np
import geom

TITLE = 'Lid-driven square cavity, laminar, Re 100, 400 and 1000 (2D)'
ABOUT = '''
A square cavity of side L = 1, its top wall (the lid) sliding along +x at U = 1, the three other walls at rest;
density 1 and viscosity 1/Re, so the run is Ghia's non-dimensional problem itself. Steady laminar flow. The lid is
a wall with a given velocity (wall motion "moving"). Compared with the tables of Ghia, Ghia and Shin (1982): u
along the vertical centreline x = 0.5 (their Table I) and v along the horizontal centreline y = 0.5 (Table II), at
their 15 points inside the cavity on each line: the RMS and the largest difference, in units of the lid speed.
Meshed with the 2D mesher (cartesian2DMesh, one cell thick between empty planes) at cells L/64, L/128 and L/256,
with and without the 2D mesher's wall layers, and with the 3D mesher (cartesianMesh, snapped) as a slab L/16
thick with symmetry faces (it comes out two cells thick). The computed and tabulated profiles are in centrelines.csv of each variant.
'''
REFERENCE = ('Ghia, Ghia and Shin, J. Comput. Phys. 48 (1982) 387-411, Tables I and II, as reproduced in two independent '
             'files that agree to one value (I. Pribec, GitHub gists ghiau.txt and ghiav.txt; Oceananigans.jl validation '
             'script); copies and checksums in tests/validation/data/lid_cavity. Tolerances from the difference between '
             'Ghia and Erturk, Corke and Gokcol (2005) at Re 1000 (u on the vertical centreline, from the Lethe CFD code\'s '
             'examples): RMS 0.0039, largest 0.0056 of the lid speed; allowed: RMS 0.01, largest 0.02. The primary vortex '
             'centre (Ghia Table V) could not be fetched from a source and is not compared.')

DATA = Path(__file__).resolve().parents[1] / 'data' / 'lid_cavity'
L, U = 1.0, 1.0
T2D = 0.05                      # thickness of the 2D mesher's ribbon (one cell)
RES = (100, 400, 1000, 3200, 5000, 7500, 10000)

# Tolerances, in units of the lid speed U, fixed 2026-11-26 before any run of this case.
# Basis: the two published solutions fetched, Ghia (129 x 129, second order) and Erturk, Corke and Gokcol (601 x 601,
# fourth order), differ at Re 1000 on the vertical centreline by RMS 0.0039 and at most 0.0056 at the 9 Ghia points
# their tables share (Erturk's 0.02-spaced table interpolated by a cubic spline; `published_difference`). Allowed:
# about two and a half times that, rounded: RMS 0.01, largest 0.02. The same at Re 100 and 400 (the differences
# between solutions shrink with the Reynolds number, so this is the looser case). The runner compares relatively
# unless the reference is 0, so these quantities have the reference 0 and the tolerance is the value itself.
TOL_RMS, TOL_MAX = 0.01, 0.02
EXPECTED = {'u_rms': (0.0, TOL_RMS, 'U'), 'u_max': (0.0, TOL_MAX, 'U'),
            'v_rms': (0.0, TOL_RMS, 'U'), 'v_max': (0.0, TOL_MAX, 'U')}


# ---------------------------------------------------------------- the source's data --
def _table(name):
    rows = [[float(x) for x in s.split()] for s in (DATA / name).read_text().splitlines()
            if s.strip() and not s.lstrip().startswith('#')]
    a = np.array(rows)
    return a[np.argsort(a[:, 0])]


def ghia(re_):
    """Ghia's tables at a Reynolds number: {'u': (y, u) on x = 0.5, 'v': (x, v) on y = 0.5}, all 17 points."""
    k = 1 + RES.index(int(re_))
    tu, tv = _table('ghiau.txt'), _table('ghiav.txt')
    return {'u': (tu[:, 0], tu[:, k]), 'v': (tv[:, 0], tv[:, k])}


# points the source itself marks as probably wrong: (Re, line, coordinate). ghiav.txt: "The velocity for Re = 400 and
# point (x,v) = (0.9063,-0.23827) is probably wrong". Left out of the graded measures (and reported apart), not changed.
FLAGGED = {(400, 'v', 0.9063)}


def flagged_notes():
    """The source's own notes on doubtful values, quoted from the files."""
    out = []
    for name in ('ghiau.txt', 'ghiav.txt'):
        out += [s.strip('# ').strip() for s in (DATA / name).read_text().splitlines() if 'wrong' in s.lower()]
    return out


def graded_points(re_, line):
    """Coordinates and values of Ghia's points used in the measures: the 15 inside the cavity (the walls' 0 and 1
    are boundary values, not results), less the points the source flags."""
    x, v = ghia(re_)[line]
    keep = (x > 0) & (x < 1) & np.array([(int(re_), line, round(float(c), 4)) not in FLAGGED for c in x])
    return x[keep], v[keep]


def oceananigans_tables():
    """Tables I and II as written in the Oceananigans script (its y and v are this case's x and u; its z and w
    are x and v): {'u': {Re: (y, u)}, 'v': {Re: (x, v)}}."""
    src = (DATA / 'oceananigans_plot_lid_driven_cavity.py').read_text()

    def lst(name):
        return np.array(ast.literal_eval(re.search(r'\n%s\s*=\s*(\[.*?\])' % name, src).group(1)))

    def dct(name):
        body = re.search(r'\n%s\s*=\s*\{(.*?)\n\}' % name, src, re.S).group(1)
        return {int(k): np.array(ast.literal_eval(v)) for k, v in re.findall(r'(\d+):\s*(\[[^\]]*\])', body)}
    y, z = lst('y_Ghia'), lst('z_Ghia')
    return {'u': {r: (y, a) for r, a in dct('v_Ghia').items()}, 'v': {r: (z, a) for r, a in dct('w_Ghia').items()}}


def reproductions_agree():
    """Where the two reproductions of Ghia's tables differ: [(line, Re, coordinate, gist value, Oceananigans value)]."""
    oc = oceananigans_tables()
    out = []
    for line in ('u', 'v'):
        for r in RES:
            x, a = ghia(r)[line]
            xo, b = oc[line][r]
            o = np.argsort(xo)
            xo, b = xo[o], b[o]
            if not np.array_equal(x, xo):
                out.append((line, r, None, None, None))
                continue
            out += [(line, r, float(c), float(p), float(q)) for c, p, q in zip(x, a, b) if p != q]
    return out


def published_difference():
    """Ghia against Erturk, Corke and Gokcol at Re 1000 (u on x = 0.5) at Ghia's points inside the ranges of
    Erturk's table (y 0..0.2 and 0.9..1, spaced 0.02 / 0.01; spline through each range): (n, RMS, largest)."""
    from scipy.interpolate import CubicSpline
    e = np.loadtxt(DATA / 'lethe_ref-2d-erturk-u.txt', comments='#')
    e = e[np.argsort(e[:, 0])]
    y, u = ghia(1000)['u']
    d = []
    for lo, hi in ((0.0, 0.2), (0.9, 1.0)):
        m = (e[:, 0] >= lo - 1e-9) & (e[:, 0] <= hi + 1e-9)
        cs = CubicSpline(e[m, 0], e[m, 1])
        d += [float(b - cs(a)) for a, b in zip(y, u) if lo < a < hi]
    d = np.array(d)
    return len(d), float(np.sqrt(np.mean(d ** 2))), float(np.abs(d).max())


# ------------------------------------------------------------------------- measures --
def differences(xc, vc, xr, vr):
    """RMS and largest difference of a computed profile (xc, vc), interpolated linearly, at the reference points."""
    xc, vc = np.asarray(xc, float), np.asarray(vc, float)
    ok = np.isfinite(vc)
    xc, vc = xc[ok], vc[ok]
    o = np.argsort(xc)
    d = np.interp(np.asarray(xr, float), xc[o], vc[o]) - np.asarray(vr, float)
    return float(np.sqrt(np.mean(d ** 2))), float(np.abs(d).max())


def vortex_centre(xs, ys, u):
    """Centre of the primary vortex: the minimum of the stream function psi = integral of u dy from the bottom
    wall (u on the grid xs x ys, u[j, i] at (xs[i], ys[j])), refined by a parabola through the neighbours.
    -> (x, y, psi_min)."""
    u = np.nan_to_num(np.asarray(u, float))
    psi = np.concatenate([np.zeros((1, len(xs))), np.cumsum(0.5 * (u[1:] + u[:-1]) * np.diff(ys)[:, None], 0)], 0)
    j, i = np.unravel_index(int(np.argmin(psi)), psi.shape)

    def refine(c, f0, fm, fp, h):
        den = fm - 2 * f0 + fp
        return c + (0.5 * h * (fm - fp) / den if den > 0 else 0.0)
    x = refine(xs[i], psi[j, i], psi[j, i - 1], psi[j, i + 1], xs[1] - xs[0]) if 0 < i < len(xs) - 1 else xs[i]
    y = refine(ys[j], psi[j, i], psi[j - 1, i], psi[j + 1, i], ys[1] - ys[0]) if 0 < j < len(ys) - 1 else ys[j]
    return float(x), float(y), float(psi[j, i])


# ------------------------------------------------------------------------- geometry --
def geometry(v):
    if v.get('twoD'):
        return geom.ribbon([('lid', geom.line((L, L), (0, L), 16)), ('walls', geom.line((0, L), (0, 0), 16)),
                            ('walls', geom.line((0, 0), (L, 0), 16)), ('walls', geom.line((L, 0), (L, L), 16))],
                           T2D, walls=('lid', 'walls'))
    t = v['t']
    return geom.extrude([(0, 0), (L, 0), (L, L), (0, L)], ['walls', 'walls', 'lid', 'walls'], t, h=t / 2,
                        wall_names=('lid', 'walls'))


def layers2d(n, ratio=1.2):
    """The 2D mesher's own wall layers on the lid and the walls (the stack is the wall cell divided)."""
    return {'patchBoundaryLayers': {p: {'nLayers': n, 'thicknessRatio': ratio} for p in ('lid', 'walls')}}


BASE_SETUP = {
    'physics.flow': 'incompressible', 'physics.turbulence': 'laminar',
    'physics.rho': 1.0, 'physics.mu': 1.0 / 100,          # set per variant: mu = 1 / Re
    'boundaries.lid.role': 'wall', 'boundaries.lid.motion': 'moving', 'boundaries.lid.velocity': [U, 0, 0],
    'boundaries.walls.role': 'wall', 'boundaries.front.role': 'symmetry',
    # the lid's friction force is monitored: the steady stop ends a run when it has settled
    'monitors.forcePatches': ['lid'], 'monitors.referenceArea': 1.0, 'monitors.dragDirection': [1, 0, 0],
    'monitors.liftDirection': [0, 1, 0], 'monitors.referenceLength': L,
    'numerics.residualTarget': 1e-6, 'run.iterations': 6000, 'run.writeEvery': 6000,
}


def _v(re_, kind, n, layers=0, **kw):
    h = L / n
    name = 're%d_%s%d%s' % (re_, kind, n, '_bl' if layers else '')
    v = {'name': name, 're': re_, 'cores': 2, 'solveMinutes': 30, 'setup': {'physics.mu': 1.0 / re_}}
    if kind == 'twod':
        v.update(twoD=True, mesh=dict({'maxCellSize': h}, **({'boundaryLayers': layers2d(layers)} if layers else {})),
                 note='Re %d, 2D mesher, cells L/%d%s' % (re_, n, ', %d wall layers (ratio 1.2) on all four walls' % layers if layers else ', no layers'))
    else:
        v.update(t=4 * h, mesh={'maxCellSize': h},
                 note='Re %d, snapped 3D mesher (cartesianMesh), slab L/16 thick with symmetry faces (two cells), cells L/%d, no layers' % (re_, n))
    v.update(kw)
    return v


VARIANTS = []
for _re in (100, 400, 1000):
    VARIANTS += [_v(_re, 'twod', 64), _v(_re, 'twod', 128), _v(_re, 'twod', 64, layers=4), _v(_re, 'slab', 64)]
VARIANTS += [_v(1000, 'twod', 256, solveMinutes=60, setup={'physics.mu': 1.0 / 1000, 'run.iterations': 12000, 'run.writeEvery': 12000})]


# ----------------------------------------------------------------------------- post --
def post(ctx):
    mu, rho = float(ctx.model['physics']['mu']), float(ctx.model['physics']['rho'])
    re_ = int(round(U * L * rho / mu))
    z = 0.5 * float(ctx.data.bounds()[1][2])
    s = np.linspace(0.0, L, 401)
    s[0], s[-1] = 1e-6, L - 1e-6
    uc = np.atleast_1d(ctx.probe('U:x', np.stack([np.full_like(s, 0.5 * L), s, np.full_like(s, z)], 1))) / U
    vc = np.atleast_1d(ctx.probe('U:y', np.stack([s, np.full_like(s, 0.5 * L), np.full_like(s, z)], 1))) / U
    out = {'Re': re_}
    rows = ['line,coordinate,velocity,source']
    rows += ['u_on_x0.5,%.6f,%.6f,computed' % (a, b) for a, b in zip(s, uc)]
    rows += ['v_on_y0.5,%.6f,%.6f,computed' % (a, b) for a, b in zip(s, vc)]
    for line, prof in (('u', uc), ('v', vc)):
        xr, vr = graded_points(re_, line)
        out[line + '_rms'], out[line + '_max'] = differences(s, prof, xr, vr)
        xa, va = ghia(re_)[line]
        rows += ['%s,%.4f,%.5f,Ghia1982' % ('u_on_x0.5' if line == 'u' else 'v_on_y0.5', a, b) for a, b in zip(xa, va)]
        for a, b in zip(xa, va):
            if 0 < a < 1:
                out['%s@%.4f' % (line, a)] = float(np.interp(a, s, np.nan_to_num(prof)))
        # with the flagged points too (information)
        m = (xa > 0) & (xa < 1)
        out[line + '_rms_all'], out[line + '_max_all'] = differences(s, prof, xa[m], va[m])
    Path(ctx.case, 'centrelines.csv').write_text('\n'.join(rows) + '\n')
    # primary vortex centre (information only: no reference fetched)
    g = np.linspace(0.0, L, 201)
    g[0], g[-1] = 1e-6, L - 1e-6
    X, Y = np.meshgrid(g, g)
    u = ctx.probe('U:x', np.stack([X.ravel(), Y.ravel(), np.full(X.size, z)], 1)).reshape(X.shape) / U
    out['vortex_x'], out['vortex_y'], out['psi_min'] = vortex_centre(g, g, u)
    return out


NOTES = """
**Reading the table.** All four measures have the reference 0, so the runner compares the value itself with the
tolerance: "±1%" in the RMS columns means an RMS difference of 0.01 U, "±2%" in the largest-difference columns
0.02 U. The point values at each of Ghia's stations (u@y, v@x) are in result.json, the computed profiles (401
points) beside Ghia's in centrelines.csv.

**Tolerances (fixed 2026-11-26, before any run).** Ghia's tables against the only second published solution
fetched (Erturk, Corke and Gokcol 2005, Re 1000, u on the vertical centreline) differ by RMS 0.0039 U and at most
0.0056 U at the nine points both cover; allowed here: RMS 0.01 U and 0.02 U at most, on both centrelines and at all
three Reynolds numbers.

**Doubtful reference values.** The file of Table II says: "The velocity for Re = 400 and point (x,v) =
(0.9063,-0.23827) is probably wrong". That point is left out of the graded measures at Re 400 (it is in
centrelines.csv, and the measures with it are in result.json as v_rms_all, v_max_all). The two reproductions of
the tables differ in one value (Table II, Re 1000, x = 0.9063: -0.51500 against -0.51550); the first is used.
Table I at Re 3200 has u = -0.86636 at y = 0.4531 in both reproductions (not used here: Re 3200 is not run).

**Runs of 2026-11-26 (OpenFOAM 14 build, 2 cores each, steady SIMPLE, no time marching needed at Re 1000): 11
of 13 pass.** Every run converged: residuals below 1e-6 (L/64 and L/128 at Re 100 and 400, 1162 to 2971 steps) or
the steady stop on the lid's force (less than 0.05 % change over 300 steps; residuals then 1.5e-6 to 6e-6), in 11 s
(L/64) to 512 s (L/256, 5973 steps). The largest of the four measures per run, in units of U:
Re 100: L/64 0.0074, L/128 0.0066, L/64 with layers 0.0087, slab 0.0075. Re 400: 0.0128, 0.0041, 0.0080, 0.0099.
Re 1000: L/64 0.046 (MISS: RMS u 0.022, v 0.024), L/128 0.0088, L/64 with layers 0.019, slab 0.032 (MISS: RMS
0.017), L/256 0.0128. At Re 1000, 62 cells across (what the 2D mesher makes of L/64) without layers are too coarse
for the walls' boundary layers; four wall layers on the same mesh bring it inside. From L/128 to L/256 the v profile
moves away from Ghia's near the right wall (x 0.9453: -0.3944, then -0.4047, against Ghia's -0.39188): Ghia's own
grid was 129 x 129, and differences of about 0.01 there are of the size of those between published solutions.
The flagged point at Re 400 (x 0.9063, Ghia -0.23827): every run gives -0.370 to -0.386 there; with it the RMS of v
at Re 400 would be 0.035 to 0.038 and all four Re 400 variants would miss. Vortex centres (information): Re 100
x 0.612 to 0.617, y 0.736 to 0.738; Re 400 x 0.552 to 0.558, y 0.605 to 0.609; Re 1000 x 0.530 to 0.531, y 0.565
to 0.570.

**Not compared.** The primary vortex centre: Ghia's Table V could not be fetched from any source; the computed
centre is in result.json (vortex_x, vortex_y, psi_min: the minimum of the stream function from the bottom wall).
"""
