# SPDX-License-Identifier: GPL-3.0-or-later
"""Steady laminar flow past a circular cylinder, air, Re = 40 (2D, as a thin slab)."""
import numpy as np
import geom

TITLE = 'Cylinder, air, Re 40 (laminar, steady, 2D)'
ABOUT = '''
A circular cylinder, D = 1 m, in a domain from -10 D to 20 D along the flow and +-15 D across
(blockage 3.3 %). The mesher is 3D, so the 2D flow is computed in a slab 1 D thick with
symmetry on both faces. The far-field cells are D/4, so the slab is four cells thick: with
fewer, the mesher cannot tell the slab's thin side faces from its front and back and merges them. At Re = 40 the flow is steady with two attached eddies behind the
cylinder. Compared: drag coefficient and the length of the eddies.
The variants test the cell size on the cylinder and the boundary-layer methods.
'''
REFERENCE = ('Drag Cd = 1.52 (Dennis & Chang 1970: 1.522; Fornberg 1980: 1.498; Tritton 1959 measured 1.59). '
             'Eddy length L/D = 2.25 (Dennis & Chang 2.345, Coutanceau & Bouard 1977 measured 2.13).')

D, T = 1.0, 1.0
NU = 1.81e-5 / 1.225
U = 40.0 * NU / D


def geometry(v):
    H = v.get('H', 15)
    if v.get('twoD'):
        # the 2D mesher: outline extruded along z, no end faces
        x0, x1 = v.get('X0', -10), v.get('X1', 20)
        th = np.linspace(0, 2 * np.pi, 257)
        return geom.ribbon([('inlet', geom.line((x0, -H), (x0, H))), ('top', geom.line((x0, H), (x1, H))),
                            ('outlet', geom.line((x1, H), (x1, -H))), ('bottom', geom.line((x1, -H), (x0, -H))),
                            ('cylinder', [(D / 2 * np.cos(t), D / 2 * np.sin(t)) for t in th])], T, walls=('cylinder',))
    return geom.slab_with_cylinder([v.get('X0', -10), -H, 0], [v.get('X1', 20), H, T], [0, 0], D / 2, 128,
                                   faces=('inlet', 'outlet', 'bottom', 'top'), body='cylinder', side='front')


def mesh(surface_size, layers=None, arch='legacyEnhanced', first=None):
    m = {'maxCellSize': T / 4,
         'localRefinement': {'cylinder': {'cellSize': surface_size, 'refinementThickness': 0.1 * D}},
         'objectRefinements': {'wake': {'type': 'box', 'cellSize': max(2 * surface_size, D / 10), 'centre': [2.0, 0, T / 2],
                                        'lengthX': 5.0, 'lengthY': 2.0, 'lengthZ': 2 * T}}}
    if layers:
        bl = {'boundaryLayerArchitecture': arch, 'patchBoundaryLayers': {'cylinder': {'nLayers': layers, 'thicknessRatio': 1.2}}}
        if first:
            bl['patchBoundaryLayers']['cylinder']['maxFirstLayerThickness'] = first
        m['boundaryLayers'] = bl
    return m


def offset_layers(patch, first, ratio, n):
    """A boundary layer sized for the flow: Offset layers, first cell `first`, growth `ratio`,
    n layers (stack = first (ratio^n - 1)/(ratio - 1))."""
    return {'boundaryLayerArchitecture': 'offsetLayers',
            'patchBoundaryLayers': {patch: {'nLayers': n, 'thicknessRatio': ratio, 'maxFirstLayerThickness': first}}}


# The 2D runs march in time to the steady state (200 D/U, Courant 0.9; with one outer corrector a
# Courant number of 5 blew up in the smallest layer cells): the steady solver did not
# settle on the 2D mesh (residuals stayed near 1e-2 after 6000 iterations; Re 40 is not far below
# the onset of shedding at 47, and the 2D mesh damps less than the slab meshes did).
# One non-orthogonal corrector (2026-11-25): with none (the setup's choice below 60 degrees) and one
# outer corrector, the explicit non-orthogonal part of the pressure equation fed a pressure spot in the
# wall layers (Cp up to 280, velocities 12 times the stream) within the first 100 steps, on the D/32,
# D/64 and D/128 meshes (not on D/16). It then stood still: Cd 31 and Cl +-22 on twod_d64 and
# twod_d64_far, a chaotic Cd of -390 on twod_d128_far. With one corrector (or uncorrected snGrad, or 4
# pressure correctors, or 3 outer correctors, or Courant 0.3) the force falls smoothly. The first step
# is smaller too: 0.002 D/U ran the first step at Courant 1.6 (D/64) and 7.2 (D/128).
# Since 2026-11-26 the setup gives every run marched in time (transient or pseudo-time) at least one
# non-orthogonal corrector when the number is chosen from the mesh, so the default covers this; the
# explicit setting below stays (it writes the same file).
MARCH = {'physics.time': 'transient', 'numerics.outerCorrectors': 1, 'numerics.pressureCorrectors': 2,
         'numerics.nonOrthCorrectors': 1,
         'run.endTime': 200 * D / U, 'run.deltaT': 0.0002 * D / U, 'run.adjustTimeStep': True, 'run.maxCo': 0.9,
         'run.writeInterval': 200 * D / U, 'initial.U': [U, 0, 0]}


def mesh2d(surface_size, layers):
    """For the 2D mesher: coarse far field (1 D), a 0.25 D zone around the body and wake, a fine wake."""
    return {'maxCellSize': 1.0,
            'localRefinement': {'cylinder': {'cellSize': surface_size, 'refinementThickness': 0.2 * D}},
            'objectRefinements': {'wake': {'type': 'box', 'cellSize': max(4 * surface_size, D / 32), 'centre': [2.5, 0, T / 2],
                                           'lengthX': 7.0, 'lengthY': 2.5, 'lengthZ': 4 * T},
                                  'near': {'type': 'box', 'cellSize': 0.25, 'centre': [4.0, 0, T / 2],
                                           'lengthX': 20.0, 'lengthY': 10.0, 'lengthZ': 4 * T}},
            'boundaryLayers': {'patchBoundaryLayers': {'cylinder': {'nLayers': layers, 'thicknessRatio': 1.2}}}}


BASE_SETUP = {
    'physics.fluid': 'air', 'physics.turbulence': 'laminar',
    'boundaries.inlet.role': 'velocityInlet', 'boundaries.inlet.speed': U,
    'boundaries.outlet.role': 'pressureOutlet', 'boundaries.top.role': 'symmetry', 'boundaries.bottom.role': 'symmetry',
    'boundaries.front.role': 'symmetry', 'boundaries.cylinder.role': 'wall',
    'monitors.forcePatches': ['cylinder'], 'monitors.referenceArea': D * T, 'monitors.dragDirection': [1, 0, 0],
    'monitors.liftDirection': [0, 1, 0], 'monitors.referenceLength': D,
    'numerics.residualTarget': 1e-5,
    'run.iterations': 3000, 'run.writeEvery': 3000,
}
VARIANTS = [
    {'name': 'd20', 'mesh': mesh(D / 20, 3), 'note': 'cylinder cells D/20, 3 layers'},
    {'name': 'd40', 'mesh': mesh(D / 40, 3), 'note': 'cylinder cells D/40, 3 layers'},
    {'name': 'd40_wide', 'H': 40, 'mesh': mesh(D / 40, 3), 'note': 'D/40, domain +-40 D across (blockage 1.25 %)'},
    {'name': 'd40_nolayers', 'mesh': mesh(D / 40), 'note': 'D/40, no layers'},
    {'name': 'd40_offset', 'mesh': mesh(D / 40, 5, 'offsetLayers', D / 400), 'note': 'D/40, offset layers, first cell D/400'},
    # 2026-11-20 upgrade: 10 cells across the boundary layer (about 0.16 D at this Re)
    {'name': 'd40_bl', 'mesh': dict(mesh(D / 40), boundaryLayers=offset_layers('cylinder', D / 250, 1.25, 10)), 'cores': 8,
     'note': 'cylinder cells D/40 (snaps to D/64), offset layers: 10 layers, first D/250, ratio 1.25 (stack 0.133 D)'},
    # 2026-11-20: the same mesh sizes with cut cells at the walls, to compare the solution with the snapped mesh
    {'name': 'd40_cut', 'mesh': dict(mesh(D / 40, 3), cutCell={'enabled': True, 'splitAtPatchJunctions': True}), 'cores': 8, 'note': 'D/40, 3 layers, cut cells (compare d40)'},
    # 2026-11-20: is the drag offset the size of the domain? At low Reynolds numbers the far
    # boundaries are felt a long way off (Posdziech & Grundmann 2007 needed thousands of diameters).
    {'name': 'd40_far', 'X0': -50, 'X1': 60, 'H': 50, 'mesh': mesh(D / 40, 3), 'cores': 12, 'solveMinutes': 240,
     'setup': {'run.iterations': 6000, 'run.writeEvery': 6000},
     'note': 'D/40, 3 layers, inlet 50 D upstream, outlet 60 D downstream, sides at +-50 D (blockage 1 %)'},
    {'name': 'd40_mid', 'X0': -25, 'X1': 40, 'H': 25, 'mesh': mesh(D / 40, 3), 'cores': 8, 'solveMinutes': 180,
     'setup': {'run.iterations': 5000, 'run.writeEvery': 5000},
     'note': 'D/40, 3 layers, inlet 25 D upstream, outlet 40 D downstream, sides at +-25 D (blockage 2 %)'},
    # 2026-11-20: truly two-dimensional (cartesian2DMesh: one cell thick, empty planes). No slab side
    # planes for the layers to meet, and 20 times fewer cells, so the domain can be large.
    {'name': 'twod_d64', 'twoD': True, 'X0': -25, 'X1': 40, 'H': 25, 'cores': 4, 'solveMinutes': 300, 'mesh': mesh2d(D / 64, 5),
     'setup': MARCH, 'note': '2D mesher, cylinder cells D/64, 5 layers, domain -25..40 x +-25 D'},
    {'name': 'twod_d64_steady', 'twoD': True, 'X0': -25, 'X1': 40, 'H': 25, 'cores': 2, 'mesh': mesh2d(D / 64, 5),
     'setup': {'run.iterations': 8000, 'run.writeEvery': 8000}, 'note': '2D mesher, as twod_d64, steady solver'},
    {'name': 'twod_d64_far', 'twoD': True, 'X0': -60, 'X1': 80, 'H': 60, 'cores': 4, 'solveMinutes': 300, 'mesh': mesh2d(D / 64, 5),
     'setup': MARCH, 'note': '2D mesher, cylinder cells D/64, 5 layers, domain -60..80 x +-60 D'},
    {'name': 'twod_d128_far', 'twoD': True, 'X0': -60, 'X1': 80, 'H': 60, 'cores': 6, 'mesh': mesh2d(D / 128, 8), 'solveMinutes': 300,
     'setup': MARCH, 'note': '2D mesher, cylinder cells D/128, 8 layers, domain -60..80 x +-60 D'},
]
EXPECTED = {'Cd': (1.52, 0.05, '-'), 'eddy_L_over_D': (2.25, 0.10, '-')}


def post(ctx):
    f = ctx.monitor()['forces']
    cd = float(np.mean(f['Cd'][-50:])) if f else None
    x = np.linspace(D / 2 + 1e-3, 6 * D, 1200)
    u = ctx.probe('U:x', np.stack([x, np.zeros_like(x), np.full_like(x, T / 2)], 1))
    eddy = None
    for i in range(1, len(x)):
        if u[i - 1] < 0 <= u[i]:
            eddy = (x[i - 1] + (x[i] - x[i - 1]) * (-u[i - 1]) / (u[i] - u[i - 1]) - D / 2) / D
            break
    return {'Cd': cd, 'eddy_L_over_D': eddy}


NOTES = """
**Slab meshes (runs of 2026-11-25, least-squares gradients): Cd 1.45 to 1.60, eddy length 2.23 to 2.36.**
In the standard domain (inlet 10 D upstream, sides +-15 D) Cd is 1.526-1.599: D/20 1.539, D/40 1.532,
+-40 D wide 1.526, no layers 1.580, cut cells 1.572, offset layers 1.575 (5 layers) and 1.599 (10 layers,
the one miss, +5.2 %). The larger domains give less: 1.473 (inlet 25 D, sides +-25 D) and 1.453 (inlet
50 D, sides +-50 D), so the distance of the inlet and sides moves Cd by about 5 %, as much as the layer
method; the computed references (1.50-1.52) lie inside that spread. The eddy length is within 5 % on
every slab mesh. Until 2026-11-24 this note said "1.592-1.599 on every mesh": those were the runs of
2026-11-20 with Gauss gradients and the meshes of that day.

**2D mesher, marched in time (twod_*):** the runs of 2026-11-25 had no non-orthogonal corrector with
one outer corrector, and a spurious pressure spot in the wall layers held Cd at 31 (see MARCH above);
fixed by one non-orthogonal corrector, to be run again. The steady 2D run (twod_d64_steady) gives Cd
1.535 but its lift swings slowly (+-0.02) and the residuals stay near 1e-2, so its eddy length
(-24 %) is not a settled value; one non-orthogonal corrector does not change that run.
"""

