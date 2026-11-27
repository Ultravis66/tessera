# SPDX-License-Identifier: GPL-3.0-or-later
"""Subsonic compressible flow through the converging-diverging nozzle (pressure-based solver)."""
import numpy as np
from scipy.optimize import brentq
import geom

TITLE = 'Venturi, air, subsonic compressible (pressure-based solver)'
ABOUT = '''
The nozzle of the shock case (throat radius 0.1 m, inlet 3 and exit 2 times the throat area) with
the back pressure at 0.98 p0, so the flow stays subsonic everywhere (Mach 0.36 at the throat).
Air from 200 kPa and 300 K. Pressure-based compressible solver (fluid) with slip walls (no
friction), steady state by pseudo-time marching. Compared: mass flow, and the Mach number and
pressure at the throat (area averages over the throat plane).
'''
REFERENCE = 'Quasi-one-dimensional isentropic flow (Anderson, Modern Compressible Flow, ch. 5), computed from pb/p0 and the area ratios.'

RT = 0.1
P0, T0 = 200e3, 300.0
PB_RATIO = 0.98
G, RG = 1.4, 287.05
X0, X1 = -0.4, 0.8


def area_ratio(x):
    x = np.asarray(x, float)
    return np.where(x < 0, 1 + 2 * (x / X0) ** 2, 1 + (x / X1) ** 2)


def a_over_astar(m):
    return (1 / m) * ((2 / (G + 1)) * (1 + (G - 1) / 2 * m * m)) ** ((G + 1) / (2 * (G - 1)))


ME = np.sqrt(2 / (G - 1) * (PB_RATIO ** (-(G - 1) / G) - 1))
ASTAR_SONIC = np.pi * RT ** 2 * 2.0 / a_over_astar(ME)          # sonic reference area of this flow
MT = brentq(lambda m: a_over_astar(m) - np.pi * RT ** 2 / ASTAR_SONIC, 1e-4, 1.0)
PT_RATIO = (1 + (G - 1) / 2 * MT ** 2) ** (-G / (G - 1))
MDOT = ASTAR_SONIC * P0 / np.sqrt(T0) * np.sqrt(G / RG) * (2 / (G + 1)) ** ((G + 1) / (2 * (G - 1)))


def _subsonic_mach(ratio):
    """Subsonic Mach number of the area ratio A/A* (>= 1), for arrays: bisection."""
    ratio = np.asarray(ratio, float)
    lo, hi = np.full_like(ratio, 1e-4), np.ones_like(ratio)
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        big = a_over_astar(mid) > ratio           # A/A* falls with Mach below 1
        lo, hi = np.where(big, mid, lo), np.where(big, hi, mid)
    return 0.5 * (lo + hi)


def viscous_estimate(H=1.6, n=241):
    """The venturi with no-slip walls and a turbulent boundary layer, quasi one-dimensional: the core keeps
    the inlet's total pressure, the exit core Mach number is set by pb/p0 as in the inviscid flow, and the
    walls' displacement thickness d* = H theta blocks part of every section. theta from the turbulent
    momentum integral (1/7 law with Ludwieg-Tillmann friction; White, Viscous Fluid Flow):
    theta = 0.037 nu^0.2 ue^-3.29 (int ue^3.86 ds)^0.8 along the wall from the inlet, ue the core speed of
    the blocked areas, iterated. H = 1.4 is a flat plate; the diffuser's adverse pressure gradient raises
    it (1.6 taken; 1.4 and 1.8 bracket it). Returns (mass flow, area-averaged throat Mach number, throat
    p/p0, exit d* [m])."""
    x = np.linspace(X0, X1, n)
    area = np.pi * RT ** 2 * area_ratio(x)
    rw = np.sqrt(area / np.pi)
    s = np.concatenate([[0], np.cumsum(np.hypot(np.diff(x), np.diff(rw)))])
    # kinematic viscosity of the core (Sutherland, inviscid temperatures and densities), one value along the wall
    m0 = _subsonic_mach(area / ASTAR_SONIC)
    t = T0 / (1 + (G - 1) / 2 * m0 ** 2)
    rho = P0 * (t / T0) ** (1 / (G - 1)) / (RG * T0)
    nu = float(np.mean(1.458e-6 * t ** 1.5 / (t + 110.4) / rho))
    block = np.zeros_like(x)
    for _ in range(60):
        eff = area * (1 - block)
        astar = eff[-1] / a_over_astar(ME)
        m = _subsonic_mach(np.maximum(eff / astar, 1.0 + 1e-9))
        ue = m * np.sqrt(G * RG * T0 / (1 + (G - 1) / 2 * m ** 2))
        integral = np.concatenate([[0], np.cumsum(0.5 * (ue[1:] ** 3.86 + ue[:-1] ** 3.86) * np.diff(s))])
        ds = H * 0.037 * nu ** 0.2 * ue ** -3.29 * integral ** 0.8
        block = 0.5 * block + 0.5 * (2 * rw * ds - ds ** 2) / rw ** 2
    i = int(np.argmin(np.abs(x)))
    mt = float(m[i] * (1 - block[i]))                  # the area average over the throat includes its thin layer
    return float(MDOT * astar / ASTAR_SONIC), mt, float((1 + (G - 1) / 2 * m[i] ** 2) ** (-G / (G - 1))), float(ds[-1])


# The variants with no-slip walls are shown against this beside the inviscid flow, as information (2026-11-26;
# judged against it from 2026-11-25): the subsonic venturi's flow is set at its exit, where the diffuser's
# boundary layer blocks 13 % of the area. The estimate was built after seeing those results, so it is no
# independent reference and gives no verdict (NOTES).
MDOT_V, MT_V, PT_RATIO_V, DSTAR_EXIT_V = viscous_estimate()
EXPECTED_VISCOUS = {'mass_flow': (MDOT_V, 0.015, 'kg/s'), 'throat_mach': (MT_V, 0.03, '-'),
                    'throat_p_over_p0': (PT_RATIO_V, 0.005, '-')}
_LO, _HI = viscous_estimate(1.4), viscous_estimate(1.8)      # the bracket over the shape factor
VISCOUS_REFERENCE = {
    'label': 'viscous estimate', 'expected': EXPECTED_VISCOUS,
    'bracket': {q: (_LO[i], _HI[i]) for i, q in enumerate(('mass_flow', 'throat_mach', 'throat_p_over_p0'))}, 'bracketLabel': 'H 1.4 to 1.8',
    'about': 'quasi-one-dimensional core plus a turbulent momentum integral for the walls (`viscous_estimate`), '
             'shape factor H 1.6; the bracket is H 1.4 to 1.8 (mass flow about +-1.2 %). Built after the runs with '
             'no-slip walls were seen: information, not a verdict.'}
NO_VERDICT = 'viscous internal flow without an independent reference here (the viscous estimate was built after these runs were seen; see the notes)'


def geometry(v=None):
    x = np.linspace(X0, X1, 241)
    return geom.revolve(x, RT * np.sqrt(area_ratio(x)), 96)


def offset_layers(patch, first, ratio, n):
    """A boundary layer sized for the flow: Offset layers, first cell `first`, growth `ratio`,
    n layers (stack = first (ratio^n - 1)/(ratio - 1))."""
    return {'boundaryLayerArchitecture': 'offsetLayers',
            'patchBoundaryLayers': {patch: {'nLayers': n, 'thicknessRatio': ratio, 'maxFirstLayerThickness': first}}}


BASE_SETUP = {
    'physics.flow': 'compressible', 'physics.time': 'pseudo', 'physics.turbulence': 'laminar', 'physics.fluid': 'air',
    'boundaries.inlet.role': 'totalPressureInlet', 'boundaries.inlet.p0': P0, 'boundaries.inlet.T0': T0,
    'boundaries.outlet.role': 'pressureOutlet', 'boundaries.outlet.p': PB_RATIO * P0, 'boundaries.outlet.T': T0,
    'boundaries.wall.role': 'wall', 'boundaries.wall.motion': 'slip',
    'initial.U': [20.0, 0, 0], 'initial.p': PB_RATIO * P0, 'initial.T': T0,
    'run.iterations': 4000, 'run.writeEvery': 4000,
    # the pseudo-time step is raised after the start (2026-11-24): at 0.5 throughout, 4000 iterations left the
    # flow 0.1 % short of its end, and the variants with wall layers 15 % short after 6000. Inviscid: 1.5
    # (2 reaches the state and leaves it again); with wall layers and turbulence: 5 (set on those variants)
    'numerics.pseudoCoMax': 1.5,
}
VARIANTS = [
    {'name': 'h020', 'mesh': {'maxCellSize': 0.02}, 'note': 'cells 20 mm (10 across the throat)'},
    {'name': 'h010', 'mesh': {'maxCellSize': 0.01}, 'note': 'cells 10 mm (20 across the throat)', 'cores': 8},
    # 2026-11-20 upgrade: no-slip walls, k-omega SST with wall functions, and a boundary layer
    {'name': 'h010_bl', 'mesh': {'maxCellSize': 0.01, 'boundaryLayers': offset_layers('wall', 2e-4, 1.3, 12)}, 'cores': 10, 'solveMinutes': 120,
     'setup': {'physics.turbulence': 'kOmegaSST', 'boundaries.wall.motion': 'stationary', 'boundaries.inlet.intensity': 0.02,
               'boundaries.inlet.lengthScale': 0.014, 'monitors.yPlus': True, 'run.iterations': 6000, 'run.writeEvery': 6000, 'numerics.pseudoCoMax': 5.0},
     'verdict': False, 'verdictReason': NO_VERDICT, 'secondReference': VISCOUS_REFERENCE,
     'note': 'cells 10 mm, no-slip walls, k-omega SST: offset layers, 12 layers, first cell 0.2 mm, ratio 1.3 (stack 14.9 mm); '
             'shown against the inviscid flow and the viscous estimate, without a verdict'},
    {'name': 'h0075_bl', 'mesh': {'maxCellSize': 0.0075, 'boundaryLayers': offset_layers('wall', 1.5e-4, 1.3, 12)}, 'cores': 12, 'solveMinutes': 240,
     'setup': {'physics.turbulence': 'kOmegaSST', 'boundaries.wall.motion': 'stationary', 'boundaries.inlet.intensity': 0.02,
               'boundaries.inlet.lengthScale': 0.014, 'monitors.yPlus': True, 'run.iterations': 8000, 'run.writeEvery': 8000, 'numerics.pseudoCoMax': 5.0},
     'verdict': False, 'verdictReason': NO_VERDICT, 'secondReference': VISCOUS_REFERENCE,
     'note': 'cells 7.5 mm, no-slip walls, k-omega SST: offset layers, 12 layers, first cell 0.15 mm, ratio 1.3 (stack 11.2 mm); '
             'shown against the inviscid flow and the viscous estimate, without a verdict'},
    # 2026-11-20: the same mesh sizes with cut cells at the walls, to compare the solution with the snapped mesh
    {'name': 'h010_cut', 'mesh': {'maxCellSize': 0.01, 'cutCell': {'enabled': True, 'splitAtPatchJunctions': True}}, 'cores': 8, 'note': 'cells 10 mm, slip walls, cut cells (compare h010)'},
]
EXPECTED = {'mass_flow': (MDOT, 0.015, 'kg/s'), 'throat_mach': (MT, 0.03, '-'), 'throat_p_over_p0': (PT_RATIO, 0.005, '-')}


def post(ctx):
    flows = ctx.monitor()['flows']
    md = abs(float(np.mean(flows['outlet']['massFlow'][-100:]))) if 'outlet' in flows else None
    return {'mass_flow': md, 'throat_mach': ctx.plane_average('Ma', [0, 0, 0], [1, 0, 0]),
            'throat_p_over_p0': ctx.plane_average('p', [0, 0, 0], [1, 0, 0]) / P0,
            'mass_flow_over_inviscid': md / MDOT if md else None}


NOTES = """
**The variants with no-slip walls (h010_bl, h0075_bl) are shown without a verdict (2026-11-26).** They are
run and reported with their numbers against the inviscid flow and against the viscous estimate below (both
in the table, the estimate with its bracket), as information: neither PASS nor MISS. The estimate was built
on 2026-11-25 after these results were seen, and judging the runs against it would be a soft verdict, not a
comparison with an independent reference. The validation of viscous internal flow against measured data is
the Sajben transonic diffuser case.

**Why the variants with no-slip walls are far from the inviscid flow (2026-11-25).**
Against the inviscid (isentropic) flow they give mass flow -13.8 and -14.5 %, throat Mach -15.4 and -16.2 %,
throat p/p0 +2.5 and +2.6 % on converged runs (2026-11-24). That is the boundary layer, not an error of the
mesh or the setup: (1) the layered meshes' throat is the geometry's (plane cut 0.2 % smaller, as without
layers; the wall stands off the surface by 0.09 mm median, 0.2 mm at most); (2) the core of the flow keeps
the inlet's total pressure (exit core speed 59.9 m/s against 60.6 m/s inviscid) and the mass-averaged
total-pressure loss at the exit is only 490 Pa; (3) but a subsonic venturi between a fixed total and back
pressure (here only 2 % apart) passes what its exit section lets through, and there the diffuser's
boundary layer, grown under the adverse pressure gradient, has a displacement thickness of 8.9 mm (h010_bl)
and 9.5 mm (h0075_bl) on a radius of 140 mm: 12.8 and 13.6 % of the exit area, measured from the saved
fields (0.6 % in the inviscid run). At the throat the layer is thin (d* 0.3 mm) because the flow
accelerates. The viscous estimate (`viscous_estimate`: quasi-1D core plus a turbulent momentum integral)
gives -13.1 % mass flow with H = 1.6 (-11.9 % with H = 1.4, -14.2 % with 1.8), exit d* 9.6 mm (8.7 to
10.4), throat Mach 0.308, p/p0 0.935. Against it the two runs are at -0.8 and -1.6 % in mass flow, -0.7 and
-1.6 % in throat Mach, +0.1 and +0.2 % in throat pressure; the estimate itself is uncertain by about
+-1.2 % in mass flow (the shape factor H). From 2026-11-25 to 2026-11-26 the two variants were judged
against the estimate with the tolerances of the inviscid comparison; since then that is information only.
"""
