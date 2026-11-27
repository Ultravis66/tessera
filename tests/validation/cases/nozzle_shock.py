# SPDX-License-Identifier: GPL-3.0-or-later
"""Converging-diverging nozzle with a normal shock in the diverging part, air, inviscid."""
import numpy as np
import geom

TITLE = 'Converging-diverging nozzle with a normal shock, air (inviscid)'
ABOUT = '''
An axisymmetric nozzle, throat radius 0.1 m, area 3 A* at the inlet and 2 A* at the exit (smooth,
parabolic area laws). Air from a reservoir at 200 kPa and 300 K; the back pressure, 0.7057 p0, puts
a normal shock where A/A* = 1.5 (x = 0.566 m). The nozzle is choked, so the mass flow is set by the
throat alone. Inviscid, density-based shock-capturing solver, steady state by pseudo-time marching.
Compared: mass flow, the area ratio at the shock (where the axis pressure rises fastest), and the
exit pressure.
'''
REFERENCE = ('Quasi-one-dimensional isentropic flow with a normal shock (Anderson, Modern Compressible Flow, ch. 5): '
             'choked mass flow 0.04042 p0 A*/sqrt(T0) = 14.67 kg/s; shock at A/A* = 1.5 for pb/p0 = 0.7057. '
             'The real (axisymmetric) flow differs from quasi-1D by curvature effects of about 1 %.')

RT = 0.1
P0, T0 = 200e3, 300.0
PB = 0.7057 * P0
G, RG = 1.4, 287.05
ASTAR = np.pi * RT ** 2
MDOT = ASTAR * P0 / np.sqrt(T0) * np.sqrt(G / RG) * (2 / (G + 1)) ** ((G + 1) / (2 * (G - 1)))
X0, X1 = -0.4, 0.8


def area_ratio(x):
    x = np.asarray(x, float)
    return np.where(x < 0, 1 + 2 * (x / X0) ** 2, 1 + (x / X1) ** 2)


def geometry(v=None):
    x = np.linspace(X0, X1, 241)
    return geom.revolve(x, RT * np.sqrt(area_ratio(x)), 96)


def offset_layers(patch, first, ratio, n):
    """A boundary layer sized for the flow: Offset layers, first cell `first`, growth `ratio`,
    n layers (stack = first (ratio^n - 1)/(ratio - 1))."""
    return {'boundaryLayerArchitecture': 'offsetLayers',
            'patchBoundaryLayers': {patch: {'nLayers': n, 'thicknessRatio': ratio, 'maxFirstLayerThickness': first}}}


BASE_SETUP = {
    'physics.flow': 'supersonic', 'physics.inviscid': True, 'physics.fluid': 'air',
    'boundaries.inlet.role': 'totalPressureInlet', 'boundaries.inlet.p0': P0, 'boundaries.inlet.T0': T0,
    'boundaries.outlet.role': 'pressureOutlet', 'boundaries.outlet.p': PB, 'boundaries.outlet.T': T0,
    'boundaries.wall.role': 'wall',
    'initial.U': [50.0, 0, 0], 'initial.p': PB, 'initial.T': T0, 'numerics.pseudoCo': 0.5,
    'run.iterations': 5000, 'run.writeEvery': 5000,
}
# 2026-11-27: the variants with no-slip walls are shown without a verdict. The reference is the inviscid
# (quasi-1D) flow; the wall layers move the shock (displacement thickness grows behind it), so the shock's place in a
# viscous run differs from the inviscid one by physics, not error. Mass flow and exit pressure are shown as before.
VISCOUS_NO_VERDICT = ('no-slip walls against an inviscid reference: the boundary layer moves the shock, so the shock '
                      'position has no reference to be judged against here; shown without a verdict')
VARIANTS = [
    {'name': 'h020', 'mesh': {'maxCellSize': 0.02}, 'note': 'cells 20 mm (10 across the throat)'},
    {'name': 'h010', 'mesh': {'maxCellSize': 0.01}, 'note': 'cells 10 mm (20 across the throat)'},
    {'name': 'h005', 'mesh': {'maxCellSize': 0.005}, 'note': 'cells 5 mm (40 across the throat), 15 000 iterations', 'cores': 12,
     'setup': {'run.iterations': 15000, 'run.writeEvery': 15000}, 'solveMinutes': 180},
    # 2026-11-20 upgrade: viscous and turbulent (k-omega SST, wall functions), with a boundary layer.
    # Re is about 5e6 on the throat diameter; y+ = 1 is about 1.1 micron near the throat.
    {'name': 'h010_bl', 'verdict': False, 'verdictReason': VISCOUS_NO_VERDICT, 'mesh': {'maxCellSize': 0.01, 'boundaryLayers': offset_layers('wall', 2e-4, 1.3, 12)}, 'cores': 10, 'solveMinutes': 120,
     'setup': dict({'physics.inviscid': False, 'physics.turbulence': 'kOmegaSST', 'boundaries.inlet.intensity': 0.02, 'boundaries.inlet.lengthScale': 0.014, 'monitors.yPlus': True}, **{'run.iterations': 8000, 'run.writeEvery': 8000}),
     'note': 'cells 10 mm, no-slip walls, k-omega SST: offset layers, 12 layers, first cell 0.2 mm (centre at y+ about 90), ratio 1.3 (stack 14.9 mm)'},
    {'name': 'h0075_bl', 'verdict': False, 'verdictReason': VISCOUS_NO_VERDICT, 'mesh': {'maxCellSize': 0.0075, 'boundaryLayers': offset_layers('wall', 1.5e-4, 1.3, 12)}, 'cores': 12, 'solveMinutes': 240,
     'setup': dict({'physics.inviscid': False, 'physics.turbulence': 'kOmegaSST', 'boundaries.inlet.intensity': 0.02, 'boundaries.inlet.lengthScale': 0.014, 'monitors.yPlus': True}, **{'run.iterations': 12000, 'run.writeEvery': 12000}),
     'note': 'cells 7.5 mm, no-slip walls, k-omega SST: offset layers, 12 layers, first cell 0.15 mm (centre at y+ about 70), ratio 1.3 (stack 11.2 mm)'},
    # 2026-11-20: the same mesh sizes with cut cells at the walls, to compare the solution with the snapped mesh
    {'name': 'h010_cut', 'mesh': {'maxCellSize': 0.01, 'cutCell': {'enabled': True, 'splitAtPatchJunctions': True}}, 'cores': 6, 'solveMinutes': 240,
     'setup': {'run.iterations': 20000, 'run.writeEvery': 20000},
     'note': 'cells 10 mm, inviscid, cut cells with edges recovered (compare h010); 20 000 iterations: at 5 000 the mass flow was still swinging between 2 and 20 kg/s'},
    # 2026-11-21: tiny cut cells merged with a neighbour (cutCell/minCellVolumeFraction): 5 000 iterations like h010
    {'name': 'h010_cut_m10', 'mesh': {'maxCellSize': 0.01, 'cutCell': {'enabled': True, 'minCellVolumeFraction': 0.1}}, 'cores': 6,
     'note': 'cells 10 mm, inviscid, cut cells, no cell under 0.1 of its largest neighbour (compare h010)'},
    {'name': 'h010_cut_m20', 'mesh': {'maxCellSize': 0.01, 'cutCell': {'enabled': True, 'minCellVolumeFraction': 0.2}}, 'cores': 6,
     'note': 'cells 10 mm, inviscid, cut cells, no cell under 0.2 of its largest neighbour (compare h010)'},
    {'name': 'h010_cut_default', 'mesh': {'maxCellSize': 0.01, 'cutCell': {'enabled': True}}, 'cores': 6,
     'note': 'cells 10 mm, inviscid, cut cells with the defaults of 2026-11-21 (small cells merged at 0.2 of their grid cell, edges recovered, grid shifted)'},
]
# 2026-11-25: the same variants with an upwind face flux of the density-based add-on densityFluid
# (numerics.densityFlux; tests/solver/density_based/run.py). The central flux (Kurganov, shockFluid) smears
# boundary layers and contacts: laminar plate at Mach 0.3, skin friction 51 % high with it, 1 % with AUSM+-up
# or HLLC. The upwind fluxes take two stages per step, so the time limit is doubled.
# h010_bl: the viscous nozzle, whose boundary layer the central flux smears
# 2026-11-26: and its Roe twin (Roe's flux-difference splitting, entropy fix, HLLE at strong shocks)
for _n, _f in [('h010_bl', 'ausm'), ('h010_bl', 'roe')]:
    _b = [v for v in VARIANTS if v['name'] == _n][0]
    VARIANTS.append(dict(_b, name='%s_%s' % (_n, _f), setup=dict(_b.get('setup', {}), **{'numerics.densityFlux': _f}),
                         solveMinutes=2 * _b.get('solveMinutes', 60),
                         note=_b.get('note', '') + '; face flux %s (densityFluid)' % {'ausm': 'AUSM+-up', 'hllc': 'HLLC', 'roe': 'Roe'}[_f]))
# 2026-11-26: the upwind variants again, stepped implicitly with the automatic Courant number
# (numerics.densityStepping implicit; numerics.cflStart, cflMin, cflMax: it starts at the first, the solver pushes
# it towards the third and takes it down, not below the second, when a step was too long;
# tests/solver/density_based/run.py). The step count and the steady stop are those of the explicit twin, so the
# two are compared at equal effort.
for _n, _c in {'h010_bl_ausm': (2.0, 1.0, 20.0), 'h010_bl_roe': (2.0, 1.0, 20.0)}.items():
    _b = [v for v in VARIANTS if v['name'] == _n][0]
    VARIANTS.append(dict(_b, name=_n + '_cfl', setup=dict(_b.get('setup', {}), **{'numerics.densityStepping': 'implicit', 'numerics.cflStart': _c[0],
                                                                                'numerics.cflMin': _c[1], 'numerics.cflMax': _c[2]}),
                         note=_b.get('note', '') + '; implicit steps, Courant number from %g, between %g and %g' % _c))
EXPECTED = {'mass_flow': (MDOT, 0.015, 'kg/s'), 'shock_area_ratio': (1.5, 0.04, '-'), 'exit_p_over_p0': (0.7057, 0.01, '-')}


def post(ctx):
    flows = ctx.monitor()['flows']
    md = abs(float(np.mean(flows['outlet']['massFlow'][-100:]))) if 'outlet' in flows else None
    x = np.linspace(0.05, X1 - 0.02, 1500)
    p = ctx.probe('p', np.stack([x, np.zeros_like(x), np.zeros_like(x)], 1))
    ok = np.isfinite(p)
    dp = np.gradient(np.where(ok, p, np.nan), x)
    xs = x[np.nanargmax(dp)] if ok.any() else None
    pe = ctx.patch('p', 'outlet')
    return {'mass_flow': md, 'shock_area_ratio': float(area_ratio(xs)) if xs is not None else None,
            'exit_p_over_p0': pe['mean'] / P0 if pe else None}
