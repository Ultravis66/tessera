# SPDX-License-Identifier: GPL-3.0-or-later
"""Steady laminar flow past a sphere, air, Re = 100."""
import numpy as np
import geom

TITLE = 'Sphere, air, Re 100 (laminar, steady)'
ABOUT = '''
A sphere of diameter D = 1 m in a box from -5 D to 15 D (flow along x), side faces at 5 D treated
as symmetry (blockage 0.8 %). Air, inflow speed for Re = 100. At this Reynolds number the flow
separates into a steady, axisymmetric ring vortex behind the sphere. Compared: drag coefficient
and the length of the recirculation bubble behind the sphere.
The variants test the mesh: the cell size on the sphere, and the boundary-layer methods.
'''
REFERENCE = ('Drag: Schiller-Naumann correlation Cd = 24/Re (1 + 0.15 Re^0.687) = 1.093, within 2-3 % of '
             'experiments (Roos & Willmarth 1971) and of resolved simulations (Johnson & Patel 1999: 1.08). '
             'Wake length L/D = 0.88 (Johnson & Patel 1999; Taneda 1956: 0.86).')

D = 1.0
NU = 1.81e-5 / 1.225
U = 100.0 * NU / D
CD = 24 / 100.0 * (1 + 0.15 * 100.0 ** 0.687)


def geometry():
    return geom.box_with_body([-5, -5, -5], [15, 5, 5], geom.sphere([0, 0, 0], D / 2, 64),
                              faces=('inlet', 'outlet', 'side', 'side', 'side', 'side'))


def mesh(surface_size, layers=None, arch='legacyEnhanced', first=None):
    m = {'maxCellSize': 0.5,
         'localRefinement': {'sphere': {'cellSize': surface_size}},
         'objectRefinements': {'wake': {'type': 'box', 'cellSize': 4 * surface_size, 'centre': [1.5, 0, 0],
                                        'lengthX': 4.0, 'lengthY': 2.0, 'lengthZ': 2.0}}}
    if layers:
        bl = {'boundaryLayerArchitecture': arch, 'patchBoundaryLayers': {'sphere': {'nLayers': layers, 'thicknessRatio': 1.2}}}
        if first:
            bl['patchBoundaryLayers']['sphere']['maxFirstLayerThickness'] = first
        m['boundaryLayers'] = bl
    return m


def offset_layers(patch, first, ratio, n):
    """A boundary layer sized for the flow: Offset layers, first cell `first`, growth `ratio`,
    n layers (stack = first (ratio^n - 1)/(ratio - 1))."""
    return {'boundaryLayerArchitecture': 'offsetLayers',
            'patchBoundaryLayers': {patch: {'nLayers': n, 'thicknessRatio': ratio, 'maxFirstLayerThickness': first}}}


BASE_SETUP = {
    'physics.fluid': 'air', 'physics.turbulence': 'laminar',
    'boundaries.inlet.role': 'velocityInlet', 'boundaries.inlet.speed': U,
    'boundaries.outlet.role': 'pressureOutlet', 'boundaries.side.role': 'symmetry', 'boundaries.sphere.role': 'wall',
    'monitors.forcePatches': ['sphere'], 'monitors.referenceArea': np.pi * D ** 2 / 4, 'monitors.dragDirection': [1, 0, 0],
    'monitors.liftDirection': [0, 0, 1], 'monitors.referenceLength': D,
    'numerics.residualTarget': 1e-6, 'run.iterations': 3000, 'run.writeEvery': 3000,
}
VARIANTS = [
    {'name': 'd16', 'mesh': mesh(D / 16, 3), 'note': 'sphere cells D/16, 3 layers'},
    {'name': 'd32', 'mesh': mesh(D / 32, 3), 'note': 'sphere cells D/32, 3 layers'},
    {'name': 'd64', 'mesh': mesh(D / 64, 3), 'note': 'sphere cells D/64, 3 layers', 'cores': 8},
    {'name': 'd32_nolayers', 'mesh': mesh(D / 32), 'note': 'D/32, no layers'},
    {'name': 'd32_planner', 'mesh': mesh(D / 32, 3, 'constraintPlanner'), 'note': 'D/32, constraint planner'},
    {'name': 'd32_offset', 'mesh': mesh(D / 32, 5, 'offsetLayers', D / 200), 'note': 'D/32, offset layers, 5 layers, first cell D/200'},
    # 2026-11-20 upgrade: finer, with 10-12 cells across the boundary layer (about 0.1 D at this Re)
    {'name': 'd40_bl', 'mesh': dict(mesh(D / 40), boundaryLayers=offset_layers('sphere', D / 250, 1.25, 10)), 'cores': 8,
     'note': 'sphere cells D/40 (snaps to D/64), offset layers: 10 layers, first D/250, ratio 1.25 (stack 0.133 D)'},
    {'name': 'd64_bl', 'mesh': dict(mesh(D / 64), boundaryLayers=offset_layers('sphere', D / 400, 1.2, 12)), 'cores': 10,
     'note': 'sphere cells D/64, offset layers: 12 layers, first D/400, ratio 1.2 (stack 0.099 D)'},
    # 2026-11-20: the same mesh sizes with cut cells at the walls, to compare the solution with the snapped mesh
    {'name': 'd32_cut', 'mesh': dict(mesh(D / 32, 3), cutCell={'enabled': True, 'splitAtPatchJunctions': True}), 'note': 'D/32, 3 layers, cut cells (compare d32)'},
    {'name': 'd32_cut_nolayers', 'mesh': dict(mesh(D / 32), cutCell={'enabled': True, 'splitAtPatchJunctions': True}), 'note': 'D/32, no layers, cut cells (compare d32_nolayers)'},
    # 2026-11-20: the wake box given its own size. Until the refinement-level fix a wake size of
    # 4 x the sphere size (an exact halving) was meshed one level finer than asked; these ask for
    # that finer level outright.
    {'name': 'd40_bl_wake', 'cores': 8,
     'mesh': dict(mesh(D / 40), boundaryLayers=offset_layers('sphere', D / 250, 1.25, 10),
                  objectRefinements={'wake': {'type': 'box', 'cellSize': D / 32, 'centre': [1.5, 0, 0], 'lengthX': 4.0, 'lengthY': 2.0, 'lengthZ': 2.0}}),
     'note': 'as d40_bl with wake cells D/32 (d40_bl: D/16)'},
    {'name': 'd40_bl_wake64', 'cores': 12, 'solveMinutes': 120,
     'mesh': dict(mesh(D / 40), boundaryLayers=offset_layers('sphere', D / 250, 1.25, 10),
                  objectRefinements={'wake': {'type': 'box', 'cellSize': D / 64, 'centre': [1.0, 0, 0], 'lengthX': 3.0, 'lengthY': 1.5, 'lengthZ': 1.5}}),
     'note': 'as d40_bl with wake cells D/64 in a box 3 x 1.5 x 1.5 D'},
]
# 2026-11-21: the cut-cell variant again with tiny cut cells merged (cutCell/minCellVolumeFraction 0.2)
for _b in [v for v in VARIANTS if v['name'] == 'd32_cut']:
    _m = dict(_b['mesh']); _m['cutCell'] = dict(_m.get('cutCell', {}), minCellVolumeFraction=0.2)
    VARIANTS.append(dict(_b, name='d32_cut_m20', mesh=_m, note=_b.get('note', '') + '; no cell under 0.2 of its largest neighbour'))
EXPECTED = {'Cd': (CD, 0.05, '-'), 'wake_L_over_D': (0.88, 0.10, '-')}


def post(ctx):
    f = ctx.monitor()['forces']
    cd = float(np.mean(f['Cd'][-50:])) if f else None
    x = np.linspace(D / 2 + 1e-3, 3 * D, 600)
    u = ctx.probe('U:x', np.stack([x, np.zeros_like(x), np.zeros_like(x)], 1))
    wake = None
    for i in range(1, len(x)):
        if u[i - 1] < 0 <= u[i]:
            wake = (x[i - 1] + (x[i] - x[i - 1]) * (-u[i - 1]) / (u[i] - u[i - 1]) - D / 2) / D
            break
    return {'Cd': cd, 'wake_L_over_D': wake}


def no_outer_merge(m):
    """The same mesh settings without the merge of the small cells the cut leaves outside offset layers."""
    return dict(m, boundaryLayers=dict(m['boundaryLayers'], minOuterCellFraction=0))


# 2026-12-05: boundaryLayers/minOuterCellFraction (default 0.05); these repeat two offset-layer variants without it.
VARIANTS += [
    {'name': 'd32_offset_nomerge', 'mesh': no_outer_merge(mesh(D / 32, 5, 'offsetLayers', D / 200)),
     'note': 'd32_offset without the merge of small cells outside the layers (minOuterCellFraction 0)'},
    {'name': 'd40_bl_nomerge', 'mesh': no_outer_merge(dict(mesh(D / 40), boundaryLayers=offset_layers('sphere', D / 250, 1.25, 10))), 'cores': 8,
     'note': 'd40_bl without the merge of small cells outside the layers (minOuterCellFraction 0)'},
]
