# SPDX-License-Identifier: GPL-3.0-or-later
"""Laminar pipe flow of water, Re = 100 (Hagen-Poiseuille)."""
import numpy as np
import geom

TITLE = 'Laminar pipe flow, water, Re 100'
ABOUT = '''
A straight pipe, D = 20 mm, L = 25 D, water at 20 C, plug inflow at the bulk speed for Re = 100.
After the entrance length (about 0.06 Re D = 6 D) the flow is fully developed: parabolic profile,
centreline speed twice the bulk speed, and a pressure gradient fixed by the Hagen-Poiseuille law.
Measured between x = 12.5 D and 20 D. Steady, laminar, incompressible.
The variants test the mesh: three cell sizes, and the boundary-layer methods at the middle size.
'''
REFERENCE = 'Hagen-Poiseuille (exact): dp/dx = 32 mu U / D^2, u_max = 2 U.'

D, L = 0.02, 0.5
RHO, MU = 998.2, 1.002e-3
RE = 100.0
U = RE * MU / (RHO * D)
X1, X2 = 12.5 * D, 20 * D


def geometry():
    x = np.linspace(0, L, 51)
    return geom.revolve(x, np.full_like(x, D / 2), 96)


def _layers(n=3, arch='legacyEnhanced', first=None):
    bl = {'boundaryLayerArchitecture': arch, 'patchBoundaryLayers': {'wall': {'nLayers': n, 'thicknessRatio': 1.2}}}
    if first:
        bl['patchBoundaryLayers']['wall']['maxFirstLayerThickness'] = first
    return {'boundaryLayers': bl}


def offset_layers(patch, first, ratio, n):
    """A boundary layer sized for the flow: Offset layers, first cell `first`, growth `ratio`,
    n layers (stack = first (ratio^n - 1)/(ratio - 1))."""
    return {'boundaryLayerArchitecture': 'offsetLayers',
            'patchBoundaryLayers': {patch: {'nLayers': n, 'thicknessRatio': ratio, 'maxFirstLayerThickness': first}}}


BASE_MESH = {}
BASE_SETUP = {
    'physics.fluid': 'water', 'physics.turbulence': 'laminar',
    'boundaries.inlet.role': 'velocityInlet', 'boundaries.inlet.speed': U,
    'boundaries.outlet.role': 'pressureOutlet', 'boundaries.outlet.p': 0.0,
    'boundaries.wall.role': 'wall',
    'numerics.residualTarget': 1e-7, 'run.iterations': 4000, 'run.writeEvery': 4000,
}
VARIANTS = [
    {'name': 'h08', 'mesh': dict(maxCellSize=D / 8, **_layers()), 'note': 'cells D/8, 3 layers'},
    {'name': 'h12', 'mesh': dict(maxCellSize=D / 12, **_layers()), 'note': 'cells D/12, 3 layers'},
    {'name': 'h16', 'mesh': dict(maxCellSize=D / 16, **_layers()), 'note': 'cells D/16, 3 layers'},
    {'name': 'h12_nolayers', 'mesh': dict(maxCellSize=D / 12), 'note': 'cells D/12, no boundary layers'},
    {'name': 'h12_planner', 'mesh': dict(maxCellSize=D / 12, **_layers(arch='constraintPlanner')), 'note': 'constraint planner'},
    {'name': 'h12_legacy', 'mesh': dict(maxCellSize=D / 12, **_layers(arch='legacy')), 'note': 'legacy (original cfMesh) layers'},
    {'name': 'h12_offset', 'mesh': dict(maxCellSize=D / 12, **_layers(arch='offsetLayers', first=D / 100)), 'note': 'offset layers, first cell D/100'},
    # 2026-11-20 upgrade: finer, with a boundary layer of 8-10 cells (stack about D/6)
    {'name': 'h20_bl', 'mesh': dict(maxCellSize=D / 20, boundaryLayers=offset_layers('wall', D / 100, 1.2, 8)),
     'note': 'cells D/20, offset layers: 8 layers, first D/100, ratio 1.2 (stack 0.165 D)'},
    {'name': 'h24_bl', 'mesh': dict(maxCellSize=D / 24, boundaryLayers=offset_layers('wall', D / 150, 1.2, 10)), 'cores': 8,
     'note': 'cells D/24, offset layers: 10 layers, first D/150, ratio 1.2 (stack 0.173 D)'},
    # 2026-11-20: the same mesh sizes with cut cells at the walls, to compare the solution with the snapped mesh
    {'name': 'h16_cut', 'mesh': dict(maxCellSize=D / 16, cutCell={'enabled': True, 'splitAtPatchJunctions': True}, **_layers()), 'note': 'cells D/16, 3 layers, cut cells (compare h16)'},
    {'name': 'h16_cut_nolayers', 'mesh': dict(maxCellSize=D / 16, cutCell={'enabled': True, 'splitAtPatchJunctions': True}), 'note': 'cells D/16, no layers, cut cells'},
]
# 2026-11-21: the cut-cell variant again with tiny cut cells merged (cutCell/minCellVolumeFraction 0.2)
for _b in [v for v in VARIANTS if v['name'] == 'h16_cut']:
    _m = dict(_b['mesh']); _m['cutCell'] = dict(_m.get('cutCell', {}), minCellVolumeFraction=0.2)
    VARIANTS.append(dict(_b, name='h16_cut_m20', mesh=_m, note=_b.get('note', '') + '; no cell under 0.2 of its largest neighbour'))
EXPECTED = {
    'dpdx': (32 * MU * U / D ** 2, 0.03, 'Pa/m'),
    'u_max': (2 * U, 0.03, 'm/s'),
    'u_bulk': (U, 0.01, 'm/s'),
}


def post(ctx):
    p1 = ctx.plane_average('p', [X1, 0, 0], [1, 0, 0])
    p2 = ctx.plane_average('p', [X2, 0, 0], [1, 0, 0])
    q, area = ctx.plane_integral('U:x', [X2, 0, 0], [1, 0, 0])
    return {'dpdx': (p1 - p2) / (X2 - X1), 'u_max': ctx.probe('U:x', [X2, 0, 0]),
            'u_bulk': q / (np.pi * D ** 2 / 4)}
