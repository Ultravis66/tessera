# SPDX-License-Identifier: GPL-3.0-or-later
"""Turbulent pipe flow of water, Re = 1e5, k-omega SST with wall functions."""
import numpy as np
import geom

TITLE = 'Turbulent pipe flow, water, Re 100 000'
ABOUT = '''
A straight smooth pipe, D = 50 mm, L = 60 D, water at 20 C, bulk speed for Re = 1e5 (2.0 m/s),
inlet turbulence 5 %, k-omega SST with wall functions (first cell centre around y+ 30-100).
The flow develops over about 40 D; the pressure gradient is measured between 40 D and 55 D
and turned into the Darcy friction factor f = (dp/dx) D / (rho U^2 / 2).
The variants test the cell size and the boundary-layer methods.
'''
REFERENCE = ('Smooth-pipe friction factor at Re = 1e5: Petukhov f = (0.79 ln Re - 1.64)^-2 = 0.0180 '
             '(Colebrook / Moody chart 0.0180, Blasius 0.0178). Centreline to bulk speed 1.22 (1/7 power law; '
             'measured 1.2-1.25 at this Re).')

D, L = 0.05, 3.0
RHO, MU = 998.2, 1.002e-3
RE = 1e5
U = RE * MU / (RHO * D)
X1, X2 = 40 * D, 55 * D
F = (0.79 * np.log(RE) - 1.64) ** -2


def geometry():
    x = np.linspace(0, L, 121)
    return geom.revolve(x, np.full_like(x, D / 2), 96)


def mesh(h, layers=3, arch='legacyEnhanced', first=None):
    m = {'maxCellSize': h}
    if layers:
        bl = {'boundaryLayerArchitecture': arch, 'patchBoundaryLayers': {'wall': {'nLayers': layers, 'thicknessRatio': 1.2}}}
        if first:
            bl['patchBoundaryLayers']['wall']['maxFirstLayerThickness'] = first
        m['boundaryLayers'] = bl
    return m


def offset_layers(patch, first, ratio, n):
    """A boundary layer sized for the flow: Offset layers, first cell `first`, growth `ratio`,
    n layers (stack = first (ratio^n - 1)/(ratio - 1))."""
    return {'boundaryLayerArchitecture': 'offsetLayers',
            'patchBoundaryLayers': {patch: {'nLayers': n, 'thicknessRatio': ratio, 'maxFirstLayerThickness': first}}}


BASE_SETUP = {
    'physics.fluid': 'water', 'physics.turbulence': 'kOmegaSST',
    'boundaries.inlet.role': 'velocityInlet', 'boundaries.inlet.speed': U,
    'boundaries.inlet.intensity': 0.05, 'boundaries.inlet.lengthScale': 0.07 * D,
    'boundaries.outlet.role': 'pressureOutlet', 'boundaries.wall.role': 'wall',
    'numerics.residualTarget': 1e-5, 'run.iterations': 3000, 'run.writeEvery': 3000,
}
VARIANTS = [
    {'name': 'h12', 'mesh': mesh(D / 12), 'note': 'cells D/12, 3 layers'},
    {'name': 'h16', 'mesh': mesh(D / 16), 'note': 'cells D/16, 3 layers'},
    {'name': 'h24', 'mesh': mesh(D / 24), 'note': 'cells D/24, 3 layers', 'cores': 8},
    {'name': 'h16_nolayers', 'mesh': mesh(D / 16, 0), 'note': 'cells D/16, no layers'},
    {'name': 'h16_accurate', 'mesh': mesh(D / 16), 'setup': {'numerics.accuracy': 'accurate'}, 'note': 'cells D/16, second-order convection of k and omega too'},
    {'name': 'h16_offset', 'mesh': mesh(D / 16, 4, 'offsetLayers', 6e-4), 'note': 'offset layers, 4 layers, first cell 0.6 mm (y+ about 60)'},
    # 2026-11-20 upgrade. Friction velocity at Re 1e5: U sqrt(f/8) = 0.095 m/s, so y+ = 1 is 0.0106 mm.
    {'name': 'h20_wf', 'mesh': dict(mesh(D / 20, 0), boundaryLayers=offset_layers('wall', 0.45e-3, 1.25, 5)), 'cores': 8,
     'note': 'cells D/20, wall functions: offset layers, 5 layers, first cell 0.45 mm (centre at y+ about 21), ratio 1.25 (stack 3.7 mm)'},
    {'name': 'h16_resolved', 'mesh': dict(mesh(D / 16, 0), boundaryLayers=offset_layers('wall', 0.0106e-3, 1.3, 20)), 'cores': 12, 'solveMinutes': 480,
     'setup': {'run.iterations': 5000, 'run.writeEvery': 5000},
     'note': 'cells D/16, wall-resolved: offset layers, 20 layers, first cell 0.0106 mm (y+ 1, centre at 0.5), ratio 1.3 (stack 6.6 mm)'},
    # 2026-11-23: the same without merging small cut cells at the layers' outer edge (the default since 22 November
    # merged 14 600 of them here and fused the faces the columns stand on: 33 000 uneven columns instead of 46 000)
    {'name': 'h16_resolved_nomerge', 'mesh': dict(mesh(D / 16, 0), boundaryLayers=offset_layers('wall', 0.0106e-3, 1.3, 20),
                                                    cutCell={'minCellVolumeFraction': 0}), 'cores': 12, 'solveMinutes': 480,
     'note': 'as h16_resolved, small cut cells not merged'},
    {'name': 'h16_resolved_r12', 'mesh': dict(mesh(D / 16, 0), boundaryLayers=offset_layers('wall', 0.0212e-3, 1.2, 28)), 'cores': 12, 'solveMinutes': 300,
     'setup': {'run.iterations': 5000, 'run.writeEvery': 5000},
     'note': 'cells D/16, wall-resolved: offset layers, 28 layers, first cell 0.0212 mm (y+ 2, centre at 1), ratio 1.2 (stack 17 mm)'},
    {'name': 'h16_y5', 'mesh': dict(mesh(D / 16, 0), boundaryLayers=offset_layers('wall', 0.053e-3, 1.25, 16)), 'cores': 12, 'solveMinutes': 240,
     'setup': {'run.iterations': 5000, 'run.writeEvery': 5000},
     'note': 'cells D/16, wall y+ 5: offset layers, 16 layers, first cell 0.053 mm (y+ 5, centre at 2.5), ratio 1.25 (stack 7.3 mm)'},
    # 2026-11-20: the same mesh sizes with cut cells at the walls, to compare the solution with the snapped mesh
    {'name': 'h16_cut', 'mesh': dict(mesh(D / 16), cutCell={'enabled': True, 'splitAtPatchJunctions': True}), 'cores': 8, 'note': 'cells D/16, 3 layers, cut cells (compare h16)'},
]
EXPECTED = {'friction_factor': (F, 0.10, '-'), 'u_center_over_bulk': (1.22, 0.05, '-'), 'u_bulk': (U, 0.02, 'm/s')}


def post(ctx):
    p1 = ctx.plane_average('p', [X1, 0, 0], [1, 0, 0])
    p2 = ctx.plane_average('p', [X2, 0, 0], [1, 0, 0])
    q, area = ctx.plane_integral('U:x', [X2, 0, 0], [1, 0, 0])
    ub = q / (np.pi * D ** 2 / 4)
    dpdx = (p1 - p2) / (X2 - X1)
    return {'friction_factor': dpdx * D / (0.5 * RHO * U ** 2), 'u_center_over_bulk': ctx.probe('U:x', [X2, 0, 0]) / U,
            'u_bulk': ub}


NOTES = """
**Centreline speed.** The flow is fully developed from 40 D on (centreline 1.148 times the bulk
speed from 40 D to 58 D) and the wall y+ is 26-48, inside the wall-function range. The same
value on the D/12 and D/16 meshes says it is not mesh resolution. The computed profile is
flatter than measured pipe profiles (1.20-1.22), while the friction factor is within 4 %.
Second-order convection of k and omega (variant h16_accurate) gives the same 1.148, and the
inlet turbulence no longer matters 40 D downstream, so neither scheme nor inlet is the cause.
What remains is the turbulence model with wall functions on a mesh whose first cell sits at
y+ 26-48; the flat core is a property of that model setup, not of the mesh (four meshes and
two layer methods agree within 0.3 %).
"""



def no_outer_merge(m):
    """The same mesh settings without the merge of the small cells the cut leaves outside offset layers."""
    return dict(m, boundaryLayers=dict(m['boundaryLayers'], minOuterCellFraction=0))


# 2026-12-05: boundaryLayers/minOuterCellFraction (default 0.05) merges the cells the cut leaves under a
# twentieth of a grid cell outside the layers. These repeat two offset-layer variants without it.
VARIANTS += [
    {'name': 'h16_offset_nomerge', 'mesh': no_outer_merge(mesh(D / 16, 4, 'offsetLayers', 6e-4)),
     'note': 'h16_offset without the merge of small cells outside the layers (minOuterCellFraction 0)'},
    {'name': 'h20_wf_nomerge', 'mesh': no_outer_merge(dict(mesh(D / 20, 0), boundaryLayers=offset_layers('wall', 0.45e-3, 1.25, 5))),
     'cores': 8, 'note': 'h20_wf without the merge of small cells outside the layers (minOuterCellFraction 0)'},
]
