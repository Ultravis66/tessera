# SPDX-License-Identifier: GPL-3.0-or-later
"""Unsteady laminar flow past a circular cylinder, air, Re = 100: vortex shedding (2D slab)."""
import numpy as np
import geom

TITLE = 'Cylinder, air, Re 100 (laminar, vortex shedding, 2D)'
ABOUT = '''
The cylinder of the Re 40 case (slab 1 D thick, symmetry faces, domain -10 D to 20 D by +-15 D)
at Re = 100, where a von Karman vortex street sheds behind it. Transient, second-order in time
(backward), Courant number up to 1.5 with two outer correctors. Run for 25 shedding periods; the
last half is used. No boundary layers: their thin cells would cut the time step tenfold.
Compared: Strouhal number (from the lift signal) and the mean drag coefficient.
'''
REFERENCE = ('Strouhal number 0.164-0.166 (Williamson 1996, measured; numerical 0.164-0.167). '
             'Mean drag Cd = 1.33-1.35 (Park et al. 1998: 1.33; Braza et al. 1986: 1.36).')

D, T = 1.0, 1.0
NU = 1.81e-5 / 1.225
U = 100.0 * NU / D
PERIOD = D / (0.165 * U)


def geometry(v=None):
    return geom.slab_with_cylinder([-10, -15, 0], [20, 15, T], [0, 0], D / 2, 128,
                                   faces=('inlet', 'outlet', 'bottom', 'top'), body='cylinder', side='front')


def mesh(surface_size, layers=0):
    m = {'maxCellSize': T / 4,
         'localRefinement': {'cylinder': {'cellSize': surface_size, 'refinementThickness': 0.1 * D}},
         'objectRefinements': {'wake': {'type': 'box', 'cellSize': max(2 * surface_size, D / 10), 'centre': [4.0, 0, T / 2],
                                        'lengthX': 9.0, 'lengthY': 3.0, 'lengthZ': 2 * T}}}
    if layers:
        m['boundaryLayers'] = {'patchBoundaryLayers': {'cylinder': {'nLayers': layers, 'thicknessRatio': 1.2}}}
    return m


def offset_layers(patch, first, ratio, n):
    """A boundary layer sized for the flow: Offset layers, first cell `first`, growth `ratio`,
    n layers (stack = first (ratio^n - 1)/(ratio - 1))."""
    return {'boundaryLayerArchitecture': 'offsetLayers',
            'patchBoundaryLayers': {patch: {'nLayers': n, 'thicknessRatio': ratio, 'maxFirstLayerThickness': first}}}


BASE_SETUP = {
    'physics.fluid': 'air', 'physics.turbulence': 'laminar', 'physics.time': 'transient',
    'boundaries.inlet.role': 'velocityInlet', 'boundaries.inlet.speed': U,
    'boundaries.outlet.role': 'pressureOutlet', 'boundaries.top.role': 'symmetry', 'boundaries.bottom.role': 'symmetry',
    'boundaries.front.role': 'symmetry', 'boundaries.cylinder.role': 'wall',
    'monitors.forcePatches': ['cylinder'], 'monitors.referenceArea': D * T, 'monitors.dragDirection': [1, 0, 0],
    'monitors.liftDirection': [0, 1, 0], 'monitors.referenceLength': D,
    'numerics.timeScheme': 'backward', 'numerics.outerCorrectors': 2, 'numerics.pressureCorrectors': 2,
    'run.endTime': 25 * PERIOD, 'run.deltaT': PERIOD / 400, 'run.adjustTimeStep': True, 'run.maxCo': 1.5,
    'run.writeInterval': 25 * PERIOD,
    'initial.U': [U, 0, 0],
}
VARIANTS = [
    {'name': 'd20', 'mesh': mesh(D / 20), 'note': 'cylinder cells D/20', 'cores': 6, 'solveMinutes': 150},
    {'name': 'd40', 'mesh': mesh(D / 40), 'note': 'cylinder cells D/40', 'cores': 10, 'solveMinutes': 240},
    # 2026-11-20 upgrade: 8 cells across the boundary layer (about 0.1 D at this Re)
    {'name': 'd20_bl', 'mesh': dict(mesh(D / 20), boundaryLayers=offset_layers('cylinder', D / 200, 1.25, 8)), 'cores': 10, 'solveMinutes': 360,
     'note': 'cylinder cells D/20 (snaps to D/32), offset layers: 8 layers, first D/200, ratio 1.25 (stack 0.099 D)'},
    # 2026-11-20: the same mesh sizes with cut cells at the walls, to compare the solution with the snapped mesh
    {'name': 'd20_cut', 'mesh': dict(mesh(D / 20), cutCell={'enabled': True, 'splitAtPatchJunctions': True}), 'cores': 8, 'solveMinutes': 240, 'note': 'D/20, no layers, cut cells (compare d20)'},
]
EXPECTED = {'strouhal': (0.165, 0.03, '-'), 'Cd_mean': (1.34, 0.05, '-')}


def post(ctx):
    f = ctx.monitor()['forces']
    t, cl, cd = np.array(f['time']), np.array(f['Cl']), np.array(f['Cd'])
    keep = t > t[-1] / 2
    t, cl, cd = t[keep], cl[keep], cd[keep]
    # shedding frequency from upward zero crossings of the lift
    c = cl - cl.mean()
    up = [t[i - 1] + (t[i] - t[i - 1]) * (-c[i - 1]) / (c[i] - c[i - 1]) for i in range(1, len(c)) if c[i - 1] < 0 <= c[i]]
    st = None
    if len(up) >= 3 and np.ptp(cl) > 1e-3:
        st = D / (np.mean(np.diff(up)) * U)
    return {'strouhal': st, 'Cd_mean': float(cd.mean())}
