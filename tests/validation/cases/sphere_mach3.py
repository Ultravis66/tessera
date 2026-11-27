# SPDX-License-Identifier: GPL-3.0-or-later
"""Inviscid supersonic flow past a sphere, Mach 3: bow-shock stand-off and stagnation pressure."""
import numpy as np
import geom
from surface import Model

TITLE = 'Sphere, air, Mach 3 (bow shock, inviscid)'
ABOUT = '''
A sphere, D = 1 m, in air at Mach 3 (1021 m/s, 101 325 Pa, 288 K). A detached bow shock stands in
front of it. Quarter model (symmetry planes y = 0 and z = 0), domain from -1.5 D to 3 D along the
flow and 3 D sideways; inviscid, density-based shock-capturing solver, pseudo-time marching.
Compared: shock stand-off distance on the stagnation line (where the density is halfway through
its jump) and the pressure at the stagnation point.
The variants test the cell size on the sphere.
'''
REFERENCE = ('Stand-off: Billig (1967) correlation for spheres, delta/R = 0.143 exp(3.24/M^2) -> delta/D = 0.1026 at '
             'Mach 3 (experiments scatter about 5 %). Stagnation pressure: normal shock + isentropic compression '
             '(Rayleigh pitot formula), p0_2/p_inf = 12.06.')

D = 1.0
P1, T1 = 101325.0, 288.15
A1 = np.sqrt(1.4 * 287.05 * T1)
M = 3.0
U1 = M * A1
DELTA = 0.143 * np.exp(3.24 / M ** 2) * D / 2
G = 1.4
PSTAG = ((G + 1) ** 2 * M ** 2 / (4 * G * M ** 2 - 2 * (G - 1))) ** (G / (G - 1)) * (1 - G + 2 * G * M ** 2) / (G + 1)


def geometry(v=None):
    P, T, R, patches = geom.box_with_body([-1.5, -3, -3], [3, 3, 3], geom.sphere([0, 0, 0], D / 2, 96),
                                          faces=('inlet', 'outlet', 'side', 'side', 'side', 'side'))
    if v and v.get('full'):
        return P, T, R, patches
    m = Model(P, T, R, [dict(p) for p in patches])
    m.apply('cut_plane', axis='y', position=0.0, keep='+', cap=True, name='symmetry_y', type='patch')
    m.apply('cut_plane', axis='z', position=0.0, keep='+', cap=True, name='symmetry_z', type='patch')
    return m.P, m.T, m.R, m.patches


def mesh(s, full=False):
    c, w = (0.0, 2.0) if full else (0.4, 1.0)
    return {'maxCellSize': 0.2, 'localRefinement': {'sphere': {'cellSize': s, 'refinementThickness': 0.3 * D}},
            'objectRefinements': {'shock': {'type': 'box', 'cellSize': s, 'centre': [-0.45, c, c],
                                            'lengthX': 0.5, 'lengthY': w, 'lengthZ': w}}}


def offset_layers(patch, first, ratio, n):
    """A boundary layer sized for the flow: Offset layers, first cell `first`, growth `ratio`,
    n layers (stack = first (ratio^n - 1)/(ratio - 1))."""
    return {'boundaryLayerArchitecture': 'offsetLayers',
            'patchBoundaryLayers': {patch: {'nLayers': n, 'thicknessRatio': ratio, 'maxFirstLayerThickness': first}}}


BASE_SETUP = {
    'physics.flow': 'supersonic', 'physics.inviscid': True, 'physics.fluid': 'air',
    'boundaries.inlet.role': 'supersonicInlet', 'boundaries.inlet.velocity': [U1, 0, 0],
    'boundaries.inlet.p': P1, 'boundaries.inlet.T': T1,
    'boundaries.outlet.role': 'supersonicOutlet', 'boundaries.side.role': 'supersonicOutlet',
    'boundaries.symmetry_y.role': 'symmetry', 'boundaries.symmetry_z.role': 'symmetry', 'boundaries.sphere.role': 'wall',
    'initial.U': [U1, 0, 0], 'initial.p': P1, 'initial.T': T1, 'numerics.pseudoCo': 0.2,
    'run.iterations': 3000, 'run.writeEvery': 3000,
}
VARIANTS = [
    {'name': 'd25_robust', 'mesh': mesh(D / 25), 'setup': {'numerics.accuracy': 'robust'}, 'note': 'D/25, first-order fluxes'},
    {'name': 'd50_robust', 'mesh': mesh(D / 50), 'setup': {'numerics.accuracy': 'robust', 'run.iterations': 4000, 'run.writeEvery': 4000},
     'note': 'D/50, first-order fluxes', 'cores': 12},
    {'name': 'd25_transient', 'mesh': mesh(D / 25), 'note': 'D/25, second order (Minmod), real-time marching to 20 ms (Courant 0.3)',
     'setup': {'physics.time': 'transient', 'run.endTime': 0.02, 'run.deltaT': 1e-7, 'run.adjustTimeStep': True, 'run.maxCo': 0.3, 'run.writeInterval': 0.02}},
    {'name': 'd50_transient', 'mesh': mesh(D / 50), 'note': 'D/50, second order (Minmod), real-time marching to 20 ms (Courant 0.3)', 'cores': 12,
     'setup': {'physics.time': 'transient', 'run.endTime': 0.02, 'run.deltaT': 1e-7, 'run.adjustTimeStep': True, 'run.maxCo': 0.3, 'run.writeInterval': 0.02},
     'solveMinutes': 120},
    {'name': 'd25_full', 'full': True, 'mesh': mesh(D / 25, full=True), 'note': 'D/25, whole sphere (no symmetry planes), second order, real-time marching',
     'setup': {'physics.time': 'transient', 'run.endTime': 0.02, 'run.deltaT': 1e-7, 'run.adjustTimeStep': True, 'run.maxCo': 0.3, 'run.writeInterval': 0.02}},
    {'name': 'd25_viscous', 'mesh': mesh(D / 25), 'note': 'D/25, laminar viscous (no-slip sphere), first order, pseudo-time',
     'setup': {'physics.inviscid': False, 'physics.turbulence': 'laminar', 'numerics.accuracy': 'robust'}},
    {'name': 'd25_rest', 'mesh': mesh(D / 25), 'note': 'D/25, first order, started from rest (flow enters through the inlet)',
     'setup': {'numerics.accuracy': 'robust', 'initial.U': [0, 0, 0]}},
    {'name': 'd50_rest', 'mesh': mesh(D / 50), 'note': 'D/50, first order, started from rest', 'cores': 6,
     'setup': {'numerics.accuracy': 'robust', 'initial.U': [0, 0, 0], 'run.iterations': 5000, 'run.writeEvery': 5000}, 'solveMinutes': 120},
    {'name': 'd25_full_robust', 'full': True, 'mesh': mesh(D / 25, full=True), 'note': 'D/25, whole sphere (no symmetry planes), first order', 'cores': 8,
     'setup': {'numerics.accuracy': 'robust'}},
    {'name': 'd25_staged', 'mesh': mesh(D / 25), 'note': 'D/25: 1000 first-order iterations, then second order (Minmod)',
     'setup': {'numerics.accuracy': 'robust', 'run.iterations': 1000}, 'stages': [{'setup': {'numerics.accuracy': 'balanced', 'numerics.pseudoCo': 0.05}, 'iterations': 3000}]},
    # 2026-11-20: second order runs since the solver setup limits the cell gradients
    {'name': 'd25_full_second', 'full': True, 'mesh': mesh(D / 25, full=True), 'cores': 16,
     'note': 'D/25, whole sphere, second order (Minmod, limited gradients), pseudo-time', 'setup': {'numerics.accuracy': 'balanced'}},
    {'name': 'd25_full_accurate', 'full': True, 'mesh': mesh(D / 25, full=True), 'cores': 16,
     'note': 'D/25, whole sphere, second order (vanLeer, limited gradients), pseudo-time', 'setup': {'numerics.accuracy': 'accurate'}},
    {'name': 'd25_second', 'mesh': mesh(D / 25), 'note': 'D/25, quarter model, second order (Minmod, limited gradients)',
     'setup': {'numerics.accuracy': 'balanced'}},
    {'name': 'd50_second', 'mesh': mesh(D / 50), 'cores': 12, 'note': 'D/50, quarter model, second order (Minmod, limited gradients)',
     'setup': {'numerics.accuracy': 'balanced', 'run.iterations': 5000, 'run.writeEvery': 5000}, 'solveMinutes': 120},
    # 2026-11-20 upgrade: laminar viscous flow with a boundary layer. The viscosity is set for
    # Re = 2e4 on the diameter (air at these conditions gives 7e7, a layer far too thin for small
    # meshes); the stand-off distance and the stagnation pressure do not depend on Re there.
    {'name': 'd25_full_bl', 'full': True, 'cores': 16, 'solveMinutes': 180,
     'mesh': dict(mesh(D / 25, full=True), boundaryLayers=offset_layers('sphere', D / 2000, 1.3, 12)),
     'setup': {'physics.inviscid': False, 'physics.turbulence': 'laminar', 'physics.mu': 1.225 * U1 * D / 2e4,
               'numerics.accuracy': 'balanced', 'run.iterations': 5000, 'run.writeEvery': 5000},
     'note': 'D/25, whole sphere, laminar no-slip at Re 2e4, second order: offset layers, 12 layers, first D/2000, ratio 1.3 (stack 0.037 D)'},
    {'name': 'd35_full_second', 'full': True, 'mesh': mesh(D / 35, full=True), 'cores': 16, 'solveMinutes': 180,
     'setup': {'numerics.accuracy': 'balanced', 'run.iterations': 4000, 'run.writeEvery': 4000},
     'note': 'D/35 (snaps to D/40), whole sphere, inviscid, second order'},
    # 2026-11-20: the same mesh sizes with cut cells at the walls, to compare the solution with the snapped mesh
    {'name': 'd25_full_cut', 'full': True, 'mesh': dict(mesh(D / 25, full=True), cutCell={'enabled': True, 'splitAtPatchJunctions': True}), 'cores': 16,
     'note': 'D/25, whole sphere, inviscid, second order, cut cells (compare d25_full_second)', 'setup': {'numerics.accuracy': 'balanced'}},
]
# 2026-11-25: the same variants with an upwind face flux of the density-based add-on densityFluid
# (numerics.densityFlux; tests/solver/density_based/run.py). The central flux (Kurganov, shockFluid) smears
# boundary layers and contacts: laminar plate at Mach 0.3, skin friction 51 % high with it, 1 % with AUSM+-up
# or HLLC. The upwind fluxes take two stages per step, so the time limit is doubled.
# d25_full_bl: the laminar boundary layer, which the central flux smears
# 2026-11-26: and its Roe twin (Roe's flux-difference splitting, entropy fix, HLLE at strong shocks against the
# carbuncle, which a bow shock is where Roe's flux shows it)
for _n, _f in [('d25_full_bl', 'ausm'), ('d25_full_bl', 'roe')]:
    _b = [v for v in VARIANTS if v['name'] == _n][0]
    VARIANTS.append(dict(_b, name='%s_%s' % (_n, _f), setup=dict(_b.get('setup', {}), **{'numerics.densityFlux': _f}),
                         solveMinutes=2 * _b.get('solveMinutes', 60),
                         note=_b.get('note', '') + '; face flux %s (densityFluid)' % {'ausm': 'AUSM+-up', 'hllc': 'HLLC', 'roe': 'Roe'}[_f]))
EXPECTED = {'standoff_over_D': (DELTA / D, 0.08, '-'), 'p_stag_over_p_inf': (PSTAG, 0.02, '-')}


def post(ctx):
    x = np.linspace(-1.2, -D / 2 - 1e-3, 3000)
    e = 2e-3
    pts = np.stack([x, np.full_like(x, e), np.full_like(x, e)], 1)
    rho = ctx.probe('rho', pts)
    rho1 = np.nanmedian(rho[:200])
    rho2 = np.nanmax(rho)
    half = (rho1 + rho2) / 2
    xs = None
    for i in range(1, len(x)):
        if rho[i - 1] < half <= rho[i]:
            xs = x[i - 1] + (x[i] - x[i - 1]) * (half - rho[i - 1]) / (rho[i] - rho[i - 1])
            break
    pst = ctx.patch('p', 'sphere')['max']
    return {'standoff_over_D': (-D / 2 - xs) / D if xs is not None else None, 'p_stag_over_p_inf': pst / P1}


NOTES = """
**Where it stands (runs of 2026-11-26).** Second order now runs to the end on this case: on the whole
sphere it passes (d25_full, d25_full_second, d25_full_accurate, d35_full_second: stand-off +5.5 to +5.7 %,
stagnation pressure -0.9 %), and on the quarter model in real time on D/50 (d50_transient +4.5 / -1.9 %).
The quarter model in first order is no longer at +28 / -8 %: D/25 +9.9 / +0.2 % (d25_robust), D/50
-9.8 / +2.9 % (d50_robust, ended by the steady-state stop after 619 of 4000 iterations). The whole sphere in first order is
still +13.1 / +4.4 % (d25_full_robust). The notes below are those of 2026-11-20 and describe the meshes
and the solver of that day.

**History, 2026-11-20. Mesher finding: a bent face where the inlet meets a symmetry plane.** With the caps written as
symmetryPlane, checkMesh stops: one face of symmetry_y at the inlet corner (-1.45, 0.03, 0.12) has
its normal 47 degrees off the plane. The caps are now plain patches (the solver setup gives them
the tolerant symmetry type).

**The density-based solver is fragile on this case.** The meshes are good (skewness 1.9,
non-orthogonality 45 degrees), yet:
- second order fails within about 16 steps (square root of a negative value in the flux step):
  in pseudo time and in real time (Courant 0.3), with the vanLeer and the Minmod limiter, after a
  1000-iteration first-order start, on the quarter model and on the whole sphere (so not the
  symmetry planes);
- first order runs on the D/25 mesh (inviscid, viscous, from rest), but failed on D/50 when
  started impulsively.
The ramp and the nozzle run second order without trouble. What differs here is a strong normal
shock in front of a curved wall meshed with polyhedral cells. Not resolved; first-order results
are reported, and first order smears the shock over several cells, which lengthens the measured
stand-off and lowers the peak stagnation pressure.

**The quarter model spoils the stagnation line.** First order on D/25 and D/50 gives the same
stand-off (+28 %) and stagnation pressure (-8 %) on the quarter model. Probing shows why: along the
line where the two symmetry planes meet (which is the stagnation streamline) the flow reaching the
shock is Mach 2.72 at 323 K instead of Mach 3 at 288 K, while 0.3 m away from that line the free
stream is exact. The line starts at the bent inlet-corner face (first note). On the whole sphere
(no symmetry planes, D/25, first order) the errors drop to +13 % (stand-off; first order smears the
shock) and +4.4 % (stagnation pressure). So: quarter models with two symmetry planes meeting on the
axis of interest are unreliable on this mesher until the corner face is fixed.
"""
