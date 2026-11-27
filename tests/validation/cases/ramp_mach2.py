# SPDX-License-Identifier: GPL-3.0-or-later
"""Supersonic flow over a 10 degree compression ramp, Mach 2, inviscid (oblique shock)."""
import numpy as np
import geom

TITLE = 'Compression ramp, air, Mach 2, 10 degrees (oblique shock, inviscid)'
ABOUT = '''
Air at Mach 2 (680 m/s, 101 325 Pa, 288 K) over a flat wall that turns up by 10 degrees at x = 1 m.
An attached oblique shock starts at the corner. Inviscid, density-based solver with shock-capturing
fluxes (shockFluid), steady state by pseudo-time marching. 2D, as a slab four cells thick with
symmetry faces. Compared: pressure on the ramp behind the shock and the shock angle, measured where
the pressure crosses halfway through the jump along y = 0.8 m.
The variants test the cell size.
'''
REFERENCE = 'Exact oblique-shock relations (NACA Report 1135): Mach 2, 10 degrees -> shock angle 39.31 degrees, p2/p1 = 1.7066.'

TH = np.radians(10.0)
P1, T1 = 101325.0, 288.15
A1 = np.sqrt(1.4 * 287.05 * T1)
U1 = 2.0 * A1
BETA, P21 = 39.3139, 1.7066


def geometry(v):
    t, xe = v['t'], v.get('xEnd', 3.0)
    # onePatch: the plate and the ramp are one wall patch (the layers run through the 10 degree corner)
    names = ['wall', 'wall', 'outlet', 'top', 'inlet'] if v.get('onePatch') else ['wall', 'ramp', 'outlet', 'top', 'inlet']
    return geom.extrude([(0, 0), (1, 0), (xe, (xe - 1) * np.tan(TH)), (xe, 2), (0, 2)], names,
                        t, h=t / 2, wall_names=('wall', 'ramp'))


def offset_layers(patch, first, ratio, n):
    """A boundary layer sized for the flow: Offset layers, first cell `first`, growth `ratio`,
    n layers (stack = first (ratio^n - 1)/(ratio - 1))."""
    return {'boundaryLayerArchitecture': 'offsetLayers',
            'patchBoundaryLayers': {patch: {'nLayers': n, 'thicknessRatio': ratio, 'maxFirstLayerThickness': first}}}



BASE_SETUP = {
    'physics.flow': 'supersonic', 'physics.inviscid': True, 'physics.fluid': 'air',
    'boundaries.inlet.role': 'supersonicInlet', 'boundaries.inlet.velocity': [U1, 0, 0],
    'boundaries.inlet.p': P1, 'boundaries.inlet.T': T1,
    'boundaries.outlet.role': 'supersonicOutlet', 'boundaries.top.role': 'symmetry', 'boundaries.front.role': 'symmetry',
    'boundaries.wall.role': 'wall', 'boundaries.ramp.role': 'wall',
    'initial.U': [U1, 0, 0], 'initial.p': P1, 'initial.T': T1, 'numerics.pseudoCo': 0.5,
    'run.iterations': 3000, 'run.writeEvery': 3000,
}
VARIANTS = [
    {'name': 'h040', 't': 0.16, 'mesh': {'maxCellSize': 0.04}, 'note': 'cells 40 mm'},
    {'name': 'h020', 't': 0.08, 'mesh': {'maxCellSize': 0.02}, 'note': 'cells 20 mm'},
    {'name': 'h010', 't': 0.04, 'mesh': {'maxCellSize': 0.01}, 'note': 'cells 10 mm', 'cores': 8},
    {'name': 'h040_long', 't': 0.16, 'xEnd': 4.0, 'mesh': {'maxCellSize': 0.04}, 'note': 'cells 40 mm, ramp and domain 1 m longer'},
    {'name': 'h040_probe', 't': 0.16, 'mesh': {'maxCellSize': 0.04}, 'setup': {'run.iterations': 300, 'run.writeEvery': 300}, 'note': 'diagnostic: 300 iterations'},
    {'name': 'h040_co02', 't': 0.16, 'mesh': {'maxCellSize': 0.04}, 'setup': {'numerics.pseudoCo': 0.2}, 'note': 'cells 40 mm, pseudo-time Courant 0.2'},
    {'name': 'h040_transient', 't': 0.16, 'mesh': {'maxCellSize': 0.04}, 'note': 'cells 40 mm, real-time marching (Courant 0.5) to 20 ms',
     'setup': {'physics.time': 'transient', 'run.endTime': 0.02, 'run.deltaT': 1e-6, 'run.adjustTimeStep': True, 'run.maxCo': 0.5, 'run.writeInterval': 0.02}},
    # 2026-11-20 upgrade: viscous and turbulent (k-omega SST, wall functions) with a boundary layer.
    # Re 4.6e7 per metre: a turbulent layer about 11 mm thick where the ramp starts; y+ = 1 is 0.7 micron.
    {'name': 'h010_bl', 't': 0.04, 'onePatch': True, 'cores': 10, 'solveMinutes': 120,
     'mesh': {'maxCellSize': 0.01, 'boundaryLayers': offset_layers('wall', 1e-4, 1.3, 14)}, 'setup': {'physics.inviscid': False, 'physics.turbulence': 'kOmegaSST', 'boundaries.inlet.intensity': 0.01, 'boundaries.inlet.lengthScale': 0.005, 'monitors.yPlus': True, 'run.iterations': 6000, 'run.writeEvery': 6000},
     'note': 'cells 10 mm, no-slip wall, k-omega SST: offset layers, 14 layers, first cell 0.1 mm (centre at y+ about 70), ratio 1.3 (stack 12.8 mm)'},
    {'name': 'h0075_bl', 't': 0.03, 'onePatch': True, 'cores': 12, 'solveMinutes': 180,
     'mesh': {'maxCellSize': 0.0075, 'boundaryLayers': offset_layers('wall', 1e-4, 1.3, 13)}, 'setup': {'physics.inviscid': False, 'physics.turbulence': 'kOmegaSST', 'boundaries.inlet.intensity': 0.01, 'boundaries.inlet.lengthScale': 0.005, 'monitors.yPlus': True, 'run.iterations': 8000, 'run.writeEvery': 8000},
     'note': 'cells 7.5 mm, no-slip wall, k-omega SST: offset layers, 13 layers, first cell 0.1 mm, ratio 1.3 (stack 9.8 mm)'},
    {'name': 'h0075', 't': 0.03, 'mesh': {'maxCellSize': 0.0075}, 'cores': 10, 'note': 'cells 7.5 mm, inviscid (finer than the earlier meshes)'},
    # 2026-11-20: the same mesh sizes with cut cells at the walls, to compare the solution with the snapped mesh
    {'name': 'h010_cut', 't': 0.04, 'mesh': {'maxCellSize': 0.01, 'cutCell': {'enabled': True, 'splitAtPatchJunctions': True}}, 'cores': 8, 'note': 'cells 10 mm, inviscid, cut cells (compare h010)'},
]
# 2026-11-25: the same variants with an upwind face flux of the density-based add-on densityFluid
# (numerics.densityFlux; tests/solver/density_based/run.py). The central flux (Kurganov, shockFluid) smears
# boundary layers and contacts: laminar plate at Mach 0.3, skin friction 51 % high with it, 1 % with AUSM+-up
# or HLLC. The upwind fluxes take two stages per step, so the time limit is doubled.
# h010_bl missed by -7 % (pressure ratio) with the central flux; h040 unstarts with it (see NOTES)
# 2026-11-26: and their Roe twins (numerics.densityFlux roe: Roe's flux-difference splitting with Harten's entropy
# fix and HLLE at strong shocks against the carbuncle)
for _n, _f in [('h010_bl', 'ausm'), ('h040', 'hllc'), ('h010_bl', 'roe'), ('h040', 'roe')]:
    _b = [v for v in VARIANTS if v['name'] == _n][0]
    VARIANTS.append(dict(_b, name='%s_%s' % (_n, _f), setup=dict(_b.get('setup', {}), **{'numerics.densityFlux': _f}),
                         solveMinutes=2 * _b.get('solveMinutes', 60),
                         note=_b.get('note', '') + '; face flux %s (densityFluid)' % {'ausm': 'AUSM+-up', 'hllc': 'HLLC', 'roe': 'Roe'}[_f]))
# 2026-11-26: the upwind variants again, stepped implicitly with the automatic Courant number
# (numerics.densityStepping implicit; numerics.cflStart, cflMin, cflMax: it starts at the first, the solver pushes
# it towards the third and takes it down, not below the second, when a step was too long;
# tests/solver/density_based/run.py). The step count and the steady stop are those of the explicit twin, so the
# two are compared at equal effort.
for _n, _c in {'h010_bl_ausm': (2.0, 1.0, 20.0), 'h040_hllc': (5.0, 1.0, 50.0),
               'h010_bl_roe': (2.0, 1.0, 20.0), 'h040_roe': (5.0, 1.0, 50.0)}.items():
    _b = [v for v in VARIANTS if v['name'] == _n][0]
    VARIANTS.append(dict(_b, name=_n + '_cfl', setup=dict(_b.get('setup', {}), **{'numerics.densityStepping': 'implicit', 'numerics.cflStart': _c[0],
                                                                                'numerics.cflMin': _c[1], 'numerics.cflMax': _c[2]}),
                         note=_b.get('note', '') + '; implicit steps, Courant number from %g, between %g and %g' % _c))
EXPECTED = {'p2_over_p1': (P21, 0.02, '-'), 'shock_angle': (BETA, 0.03, 'deg')}


def post(ctx):
    v = ctx.data
    z = float(v.bounds()[1][2]) / 2
    x = np.linspace(1.0, 3.0, 2000)
    yline = 0.8
    p = ctx.probe('p', np.stack([x, np.full_like(x, yline), np.full_like(x, z)], 1))
    half = P1 * (1 + P21) / 2
    xs = None
    for i in range(1, len(x)):
        if p[i - 1] < half <= p[i]:
            xs = x[i - 1] + (x[i] - x[i - 1]) * (half - p[i - 1]) / (p[i] - p[i - 1])
            break
    # pressure on the ramp, away from the corner and the outlet
    xr = np.linspace(1.6, 2.6, 50)
    pr = ctx.probe('p', np.stack([xr, (xr - 1) * np.tan(TH) + 0.03, np.full_like(xr, z)], 1))
    return {'p2_over_p1': float(np.nanmean(pr)) / P1, 'shock_angle': np.degrees(np.arctan(yline / (xs - 1.0))) if xs else None}


NOTES = """
**Where it stands (runs of 2026-11-26): the 40 mm mesh no longer unstarts.** All five 40 mm variants
pass with the pressure ratio within 0.4 % and the shock angle within 0.7 % (h040 +0.1 / +0.6 %), as do
the 20, 10 and 7.5 mm meshes; what changed it since 2026-11-20 is not recorded here. The two meshes with
a no-slip wall and a boundary layer run with the central flux miss (h010_bl, h0075_bl: pressure ratio
-7.6 and -8.0 %); the same 10 mm layered mesh with the AUSM+-up flux passes (h010_bl_ausm).

**History, 2026-11-20: the 40 mm mesh unstarted.** The whole domain ended near 7 bar with the flow almost stopped,
with pseudo-time Courant 0.5 or 0.2, with real-time marching, and with the domain 1 m longer
behind the ramp (so it is not the outlet). After 300 iterations the outflow is only 83 % of the
inflow. Mesh quality is like the finer meshes (skewness 1.35) and every outlet face is in the
outlet patch. The 20 mm and 10 mm meshes give the exact answer within 1.5 %. So at 25 cells per
metre this setup fails outright instead of degrading gently; not explained yet.
"""
