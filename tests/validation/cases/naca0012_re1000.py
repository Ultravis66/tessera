# SPDX-License-Identifier: GPL-3.0-or-later
"""Laminar flow past a NACA 0012 section at Re = 1000: a sharp trailing edge, snapped and cut cells."""
import numpy as np
import geom

TITLE = 'NACA 0012 airfoil, air, Re 1000, laminar'
ABOUT = '''
A NACA 0012 section (chord 1 m, sharp trailing edge) in a uniform stream at zero incidence,
Re = 1000 on the chord, laminar and steady; 2D as a slab 0.4 chords thick with symmetry faces,
domain 8 chords upstream, 12 downstream and 8 to each side. The upper and lower sides are separate
patches, so the leading and trailing edges are edges between patches. Compared: drag coefficient,
and lift (zero by symmetry). The case is here mainly to compare the snapped mesh with cut cells on
a body with a sharp trailing edge.
'''
REFERENCE = ('Drag coefficient about 0.120 at zero incidence and Re 1000 in several numerical studies '
             '(Kurtulus 2015: 0.1198; values of 0.1196 to 0.122 are quoted). Recalled, not re-read: treat the '
             'tolerance as loose. Lift is zero by symmetry.')

C, T = 1.0, 0.4
NU = 1.81e-5 / 1.225
U = 1000.0 * NU / C


def geometry(v):
    pts, le = geom.naca4(0.12, 100, C, v.get('alpha', 0.0))
    names = ['upper'] * le + ['lower'] * (len(pts) - le)
    return geom.slab_with_body([-8, -8, 0], [12, 8, T], pts, names)


def mesh(surface_size, layers=3, cut=False):
    m = {'maxCellSize': T / 4,
         'localRefinement': {'upper': {'cellSize': surface_size, 'refinementThickness': 0.05 * C},
                             'lower': {'cellSize': surface_size, 'refinementThickness': 0.05 * C}},
         'objectRefinements': {'wake': {'type': 'box', 'cellSize': 0.025, 'centre': [2.0, 0, T / 2],
                                        'lengthX': 4.5, 'lengthY': 0.8, 'lengthZ': 2 * T}}}
    if layers:
        m['boundaryLayers'] = {'patchBoundaryLayers': {'upper': {'nLayers': layers, 'thicknessRatio': 1.2},
                                                       'lower': {'nLayers': layers, 'thicknessRatio': 1.2}}}
    if cut:
        m['cutCell'] = {'enabled': True, 'splitAtPatchJunctions': True}
    return m


BASE_SETUP = {
    'physics.fluid': 'air', 'physics.turbulence': 'laminar',
    'boundaries.inlet.role': 'velocityInlet', 'boundaries.inlet.speed': U,
    'boundaries.outlet.role': 'pressureOutlet', 'boundaries.top.role': 'symmetry', 'boundaries.bottom.role': 'symmetry',
    'boundaries.front.role': 'symmetry', 'boundaries.upper.role': 'wall', 'boundaries.lower.role': 'wall',
    'monitors.forcePatches': ['upper', 'lower'], 'monitors.referenceArea': C * T, 'monitors.dragDirection': [1, 0, 0],
    'monitors.liftDirection': [0, 1, 0], 'monitors.referenceLength': C,
    'numerics.residualTarget': 1e-6, 'run.iterations': 4000, 'run.writeEvery': 4000,
}
VARIANTS = [
    {'name': 'c128', 'mesh': mesh(C / 128), 'cores': 8, 'solveMinutes': 240, 'note': 'surface cells c/128 (snaps to c/160), 3 layers, snapped mesh'},
    {'name': 'c128_cut', 'mesh': mesh(C / 128, cut=True), 'cores': 8, 'solveMinutes': 240, 'note': 'the same sizes with cut cells and sharp edges recovered'},
    {'name': 'c128_cut_nolayers', 'mesh': mesh(C / 128, layers=0, cut=True), 'cores': 8, 'note': 'cut cells, no layers'},
]
EXPECTED = {'Cd': (0.120, 0.06, '-'), 'Cl': (0.0, 0.01, '-')}


def post(ctx):
    f = ctx.monitor()['forces']
    return {'Cd': float(np.mean(f['Cd'][-50:])) if f else None, 'Cl': float(np.mean(f['Cl'][-50:])) if f else None}
