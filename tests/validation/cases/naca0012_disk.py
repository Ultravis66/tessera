# SPDX-License-Identifier: GPL-3.0-or-later
'''NACA 0012 at Re 6 million on ONE mesh for every angle of attack: a disk-shaped domain.

The section stays where it is (chord along x) inside a disk of radius R chords; the rim of the disk is a free
stream whose direction is the angle of attack (speed times cos a, sin a), and drag and lift are taken along and
across that direction. The two flat faces are symmetry planes, one chord apart (the variant a10_s04: 0.4 chord). So one mesh serves the whole
polar: nothing is re-meshed between angles, and the mesh is the same for all of them.

Geometry as the pre-processor makes it: a wing longer than the domain, a cylinder as the enclosure, the wing cut
off at its flat faces (tools/preprocess/surface.py, the exact subtract through flat faces).

Mesh: offset layers (8, first cell 0.1 mm, ratio 1.3) on walls of c/320, boxes of c/20 round the section and
along the wake, cells up to 3.2 chords far away: about 2.5 million cells at one chord of span (1.0 million at
0.4). Wall functions (y+ about 25).

Reference and tolerances: those of naca0012_sweep (Ladson's tripped measurements, lift 5 %, drag 10 %).
A free stream at 50 chords without a point-vortex correction is known to cost drag at lift (the square domain of
naca0012_sweep at 100 chords: +7.6 % drag at 10 degrees against 500 chords): the variant a10_r500 measures it
here.
'''
import math
import sys
from pathlib import Path

import numpy as np

_REPO = Path(__file__).resolve().parents[3]
for _p in (_REPO / 'tools' / 'preprocess', _REPO / 'tools' / 'validation'):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

REFERENCE = ('Ladson, NASA TM 4074: NACA 0012 at Re 6 million, tripped, 80, 120 and 180 grit averaged '
             '(tests/validation/data/naca0012/CLCD_Ladson_expdata.dat); as naca0012_sweep.')

C, SPAN = 1.0, 1.0
NU = 1.81e-5 / 1.225
U = 6.0e6 * NU / C
# angle: (Cl, tolerance, Cd, tolerance), as naca0012_sweep
REF = {0: (0.0, 0.03, 0.00808, 0.10), 4: (0.4283, 0.05, 0.00838, 0.10), 8: (0.8589, 0.05, 0.00999, 0.10),
       10: (1.0628, 0.05, 0.01169, 0.10), 12: (1.2546, 0.05, 0.01297, 0.10)}


def geometry(v):
    import wing_solid
    R, span = float(v.get('R', 50.0)), float(v.get('span', SPAN))
    m = wing_solid.wing(-0.5 * span - 0.1, 0.5 * span + 0.1, dz=0.0213)
    m.apply('add_cylinder', p0=[0.5 * C, 0, -0.5 * span], p1=[0.5 * C, 0, 0.5 * span], radius=R * C, name='freestream',
            ends=['side1', 'side2'], type='patch', segments=360)
    m.apply('boolean', operation='difference', a=['freestream', 'side1', 'side2'], b=['upper', 'lower', 'tip'])
    for p in ('side1', 'side2'):
        m.apply('set_type', patch=p, type='symmetryPlane')
    c = m.checks()
    if c['openEdges'] or c['nonManifoldEdges']:
        raise RuntimeError('the disk domain is not a closed surface: %s' % c)
    return m.P, m.T, m.R, m.patches


def mesh():
    return {'maxCellSize': 3.2,
            'localRefinement': {p: {'cellSize': 0.0032} for p in ('upper', 'lower')},
            'objectRefinements': {'near': {'type': 'box', 'cellSize': 0.05, 'centre': [0.6, 0.0, 0.0], 'lengthX': 3.0, 'lengthY': 1.2, 'lengthZ': 2.0},
                                  'wake': {'type': 'box', 'cellSize': 0.05, 'centre': [2.5, 0.0, 0.0], 'lengthX': 5.0, 'lengthY': 1.6, 'lengthZ': 2.0}},
            'boundaryLayers': {'boundaryLayerArchitecture': 'offsetLayers',
                               'patchBoundaryLayers': {p: {'nLayers': 8, 'thicknessRatio': 1.3, 'maxFirstLayerThickness': 1e-4}
                                                       for p in ('upper', 'lower')}}}


BASE_SETUP = {
    'physics.fluid': 'air', 'physics.turbulence': 'kOmegaSST',
    'boundaries.freestream.role': 'farField', 'boundaries.freestream.given': 'angle', 'boundaries.freestream.speed': U,
    'boundaries.freestream.intensity': 0.001,
    'boundaries.side1.role': 'symmetry', 'boundaries.side2.role': 'symmetry',
    'boundaries.upper.role': 'wall', 'boundaries.lower.role': 'wall',
    'monitors.forcePatches': ['upper', 'lower'], 'monitors.referenceArea': C * SPAN, 'monitors.referenceLength': C,
    'initial.U': [U, 0.0, 0.0],
    'numerics.residualTarget': 1e-5, 'run.iterations': 4000, 'run.writeEvery': 4000,
}


def _v(a, R=50.0, suffix='', keep=False, span=SPAN):
    cl, tcl, cd, tcd = REF[a]
    return {'name': 'a%02d%s' % (a, suffix), 'alpha': float(a), 'R': R, 'span': span, 'mesh': mesh(), 'cores': 16, 'solveMinutes': 360,
            'expected': {'Cl': (cl, tcl, '-'), 'Cd': (cd, tcd, '-')}, 'discardFields': not keep,
            # the angle last: the velocity vector and the force directions follow from it
            'setup': {'boundaries.freestream.alpha': float(a), 'monitors.referenceArea': C * span,
                      'initial.U': [U * math.cos(math.radians(a)), U * math.sin(math.radians(a)), 0.0]},
            'note': '%d degrees by the direction of the free stream, disk of radius %g chords, span %g, the same mesh for every angle' % (a, R, span)}


VARIANTS = [_v(0), _v(4), _v(8, keep=True), _v(10), _v(12), _v(10, R=500.0, suffix='_r500'), _v(10, span=0.4, suffix='_s04')]


def post(ctx):
    f = ctx.monitor()['forces']
    if not f:
        return {'Cl': None, 'Cd': None}
    n = max(1, min(200, len(f['Cl']) // 10))      # the last tenth of the run, at most 200 steps
    return {'Cl': float(np.mean(f['Cl'][-n:])), 'Cd': float(np.mean(f['Cd'][-n:])),
            'Cl_swing': float(np.max(f['Cl'][-n:]) - np.min(f['Cl'][-n:]))}
