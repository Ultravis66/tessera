# SPDX-License-Identifier: GPL-3.0-or-later
"""Collapse of a water column (dam break) in a tank open to the air: two fluids with a free surface (VOF), 2D."""
import math

import numpy as np
import geom

TITLE = 'Dam break, water column collapsing on a dry bed (VOF, laminar, 2D)'
ABOUT = '''
The water column of Martin and Moyce (1952), a = 57.15 mm wide (their 2.25 in) and 2a = 114.3 mm high (their
n^2 = 2), stands at the end wall of a tank 8a long and 3.5a high, open to the air at the top; air above and beside
it. At t = 0 it is let go and collapses along the dry bed. Compared: the mean speed of the front along the bed over
the time t* = t sqrt(g/H) > 1 (H the column's height) until it has crossed 85 % of the tank, and that the volume of
water stays what it was. Water and air at 20 C, surface tension 0.07 N/m, laminar.
Meshed with the 2D mesher (cartesian2DMesh: one cell thick between empty planes; the snapped path, no cut cells,
no boundary layers) at three cell sizes, a/10, a/20 and a/40. Fields saved every 5 ms; the front is the 0.5
crossing of the phase fraction 1 mm above the bed (inside the first cell at every size), found at every saved time.
'''
REFERENCE = ('Mean front speed for t* > 1: 1.69 sqrt(gH) (Martin and Moyce 1952, H = 114 mm, as tabulated by Lobovsky, '
             'Botia-Vera, Castellana, Mas-Soler and Souto-Iglesias 2014, J. Fluids Struct. 48, 407-434, Table 1; '
             'arXiv 1308.0115). Upper bound of any dam-break front: 2 sqrt(gH) (Ritter\'s shallow-water solution). '
             'Volume of water: constant (to 1e-5 of itself).')

A, H = 0.05715, 0.1143                  # column: width, height
L, HT = 8 * A, 3.5 * A                  # tank: length, height
T = 0.01                                # the ribbon's thickness (one cell across it in the 2D mesher)
G = 9.81
PROBE_Y = 0.001                         # height of the line along the bed where the front is found
V_MM = 1.69


def geometry(v=None):
    return geom.ribbon([('leftWall', geom.line((0, 0), (0, HT))), ('top', geom.line((0, HT), (L, HT), 16)),
                        ('rightWall', geom.line((L, HT), (L, 0))), ('bottom', geom.line((L, 0), (0, 0), 16))],
                       T, walls=('leftWall', 'bottom', 'rightWall'))


def mesh(size):
    return {'maxCellSize': size}


BASE_SETUP = {
    'physics.flow': 'vof',                       # first: it sets the run transient and laminar
    'physics.gravity': [0, -G, 0],
    'boundaries.leftWall.role': 'wall', 'boundaries.bottom.role': 'wall', 'boundaries.rightWall.role': 'wall',
    'boundaries.top.role': 'atmosphere',
    'initial.fill': 'none', 'initial.regions': 1, 'initial.region1.shape': 'box', 'initial.region1.fluid': 'phase1',
    'initial.region1.min': [-1.0, -1.0, -1.0], 'initial.region1.max': [A, H, 1.0],
    'run.endTime': 0.3, 'run.deltaT': 1e-4, 'run.writeInterval': 0.005,
}
# One process each: post() reads every saved time, and a parallel run here joins only the last.
VARIANTS = [
    {'name': 'a10', 'twoD': True, 'allTimes': True, 'mesh': mesh(A / 10), 'cores': 1, 'solveMinutes': 20, 'note': 'cells a/10 (5.7 mm), 2D mesher'},
    {'name': 'a20', 'twoD': True, 'allTimes': True, 'mesh': mesh(A / 20), 'cores': 1, 'solveMinutes': 40, 'note': 'cells a/20 (2.9 mm), 2D mesher'},
    {'name': 'a40', 'twoD': True, 'allTimes': True, 'mesh': mesh(A / 40), 'cores': 1, 'solveMinutes': 120, 'note': 'cells a/40 (1.4 mm), 2D mesher'},
]
# Tolerances. Front speed 15 %: the table of Lobovsky et al. gives 1.30 to 1.74 sqrt(gH) for the dam breaks of this
# kind measured since (Dressler 1954: 1.54 to 1.74 over three heights; Koshizuka 1996: 1.30; Lobovsky's own 1.34 and
# 1.56), about +-15 % about their middle; a laminar 2D run carries no gate and no bed roughness. Volume: MULES moves the
# phase fraction by face fluxes, so what is lost is the solvers' tolerance (1e-7 measured in tests/solver/vof).
EXPECTED = {'front_speed': (V_MM, 0.15, 'sqrt(gH)'), 'volume_change': (0.0, 1e-5, '-')}


def front(ctx, t):
    """The front at saved time t: the 0.5 crossing of the phase fraction along the bed, from the column's wall on."""
    c = ctx.__class__(ctx.case, ctx.model, t)
    x = np.linspace(0.5e-3, L - 0.5e-3, 1600)
    a = np.nan_to_num(np.asarray(c.probe('alpha.' + ctx.model['physics']['phase1'],
                                         np.stack([x, np.full_like(x, PROBE_Y), np.full_like(x, T / 2)], 1)), float))
    if a[0] < 0.5:
        return 0.0
    i = 0
    while i + 1 < len(a) and a[i + 1] >= 0.5:
        i += 1
    if i + 1 >= len(a):
        return float(x[-1])
    return float(x[i] + (a[i] - 0.5) / max(a[i] - a[i + 1], 1e-12) * (x[i + 1] - x[i]))


def post(ctx):
    import fields as FIELDS
    times = [t for t in FIELDS.time_dirs(ctx.case) if float(t) > 0]
    ts = math.sqrt(H / G)
    hist = [(float(t), front(ctx, t)) for t in times]
    use = [(t, x) for t, x in hist if t / ts >= 1.0 and x <= 0.85 * L]
    speed = float(np.polyfit([t for t, _ in use], [x for _, x in use], 1)[0]) / math.sqrt(G * H) if len(use) >= 4 else None
    v = ctx.monitor().get('volume')
    change = max(abs(x - v['volume'][0]) for x in v['volume']) / v['volume'][0] if v and v['volume'] else None
    out = {'front_speed': speed, 'volume_change': change}
    # the front at t* = 1, 1.5, 2 (x / a), for the report
    for tstar in (1.0, 1.5, 2.0):
        if hist and hist[-1][0] >= tstar * ts:
            out['front_Z_at_t*%g' % tstar] = float(np.interp(tstar * ts, [t for t, _ in hist], [x for _, x in hist])) / A
    return out


NOTES = """
**Reference.** The paper of Martin and Moyce tabulates the front position against time, but the copy that could be
fetched is a scan that could not be read here; their mean front speed for t* > 1 is taken from the table of Lobovsky
et al. (2014), which lists it beside the other experiments of the kind. The comparison of the position against time,
point by point, is not made.

**Runs of 2026-11-26** (OpenFOAM 14 build, one process each): a10 (2652 cells, 16 s): 1.484 sqrt(gH) (-12.2 %),
volume change 1.2e-6; a20 (10 744 cells, 30 s): 1.534 (-9.2 %), 1.4e-7. The front closes in on the measurement as the
cells get smaller. At a/10 the mesher's cells do not fit the column's edges (setFields puts 2.5 % less water in than
the column holds); from a/20 on they do. a40 (43 884 cells) not run yet.
The same column in tests/solver/vof (blockMesh, cells a/10, OpenFOAM 13 and 14 alike): 1.505 sqrt(gH) (-11 %), volume
constant to 2e-7.
"""
