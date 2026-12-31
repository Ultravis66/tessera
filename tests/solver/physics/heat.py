#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Heat, radiation, porous regions and sources, species and flames of tools/solver/physics on small block meshes, against
formulas.

    tests/solver/physics/heat.py                       what is written (no OpenFOAM)
    tests/solver/physics/heat.py --run [13|14] [name ...]   the small cases, with OpenFOAM"""
import json
import math
import os
import re
import shutil
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import blocks as B  # noqa: E402
S = B.S

FAIL = []
CASES = {}


def check(ok, what):
    print('  %-4s %s' % ('ok' if ok else 'FAIL', what), flush=True)
    if not ok:
        FAIL.append(what)


def case_of(f):
    CASES[f.__name__] = f
    return f


def near(got, want, percent):
    return got is not None and abs(got - want) <= abs(want) * percent / 100.0


def roles(**r):
    return tuple(('boundaries.%s.role' % k, v) for k, v in r.items())


SLIP = lambda *names: tuple(('boundaries.%s.role' % n, 'symmetry') for n in names)      # noqa: E731
AIR = (('physics.mu', 1.81e-5), ('physics.Cp', 1005.0), ('physics.Pr', 0.71))
KAPPA = 1.81e-5 * 1005.0 / 0.71


@case_of
def wall_heat(case, v):
    """A slab of still air, hot side up: 20 W/m2 in on one side, layers and a heat transfer coefficient on the other."""
    out = []
    for how, steady in (('flux', [('physics.time', 'steady'), ('numerics.relaxEnergy', 0.9)]), ('power', [])):       # (the second as it starts by itself: in pseudo-time)
        c = case / how
        B.block(c, (20, 4, 4), B.box(0.02, 0.02, 0.02))
        m = B.model(c, ('physics.flow', 'buoyant'), ('px.buoyant.gravity', [9.81, 0, 0]), ('physics.turbulence', 'laminar'), *AIR, ('initial.T', 330.0), *roles(xmin='wall', xmax='wall'),
                    *SLIP('ymin', 'ymax', 'zmin', 'zmax'), ('boundaries.xmin.thermal', how), ('boundaries.xmin.' + ('q' if how == 'flux' else 'Q'), 20.0 if how == 'flux' else 20.0 * 4e-4),
                    ('boundaries.xmax.thermal', 'convection'), ('boundaries.xmax.h', 5.0), ('boundaries.xmax.Ta', 300.0), ('boundaries.xmax.layers', '0.01 0.05; 0.002 0.1'),
                    *steady, ('px.wallheat.reference', True), ('px.wallheat.Tref', 300.0), ('px.wallheat.length', 0.02), iterations=1000, writeEvery=1000)
        code, log, _ = B.solve(c, m, v)
        if code:
            return [(False, '%s: %s' % (how, log))]
        cold = 300 + 20 * (1 / 5.0 + 0.01 / 0.05 + 0.002 / 0.1)
        hot = cold + 20 * 0.02 / KAPPA
        T = B.cells(c, 'T')
        grad = (T[0] - T[19]) / 19 * 20
        mon = {x['id']: {s['name']: s['y'][-1] for s in x['series']} for x in B.R.monitors(c, m)['custom']}
        q = mon.get('wallheat_q', {})
        out += [(near(T[0] + grad / 40, hot, 0.1) and near(T[19] - grad / 40, cold, 0.1), '%s: wall temperatures %.2f and %.2f K (exact %.2f and %.2f)' % (how, T[0] + grad / 40, T[19] - grad / 40, hot, cold)),
                (near(q.get('xmin'), 20, 1) and near(q.get('xmax'), -20, 1), '%s: recorded heat flux %s and %s W/m2 (20 and -20)' % (how, q.get('xmin'), q.get('xmax'))),
                (near(mon.get('wallheat_Nu', {}).get('xmin'), 20 * 0.02 / KAPPA / (hot - 300), 1), '%s: recorded Nusselt number %s' % (how, mon.get('wallheat_Nu', {}).get('xmin'))),
                ((B.last_time(c) / 'wallHeatFlux').exists(), '%s: the heat flux is saved as a field' % how)]
    return out


def duct(c, flow, *more, **run):
    """0.4 m long, 0.1 x 0.1 m, frictionless sides, along x."""
    B.block(c, (80, 4, 4), B.box(0.4, 0.1, 0.1), {'xmin': 'patch', 'xmax': 'patch'})
    return B.model(c, ('physics.flow', flow), ('physics.turbulence', 'laminar'), *roles(xmin='velocityInlet', xmax='pressureOutlet'), *SLIP('ymin', 'ymax', 'zmin', 'zmax'),
                   ('boundaries.xmin.speed', 2.0), ('physics.time', 'steady'), *more, **dict(dict(iterations=300, writeEvery=300), **run))


def row(key, **values):
    return tuple(('px.porous.items.%s.%s' % (key, k), v) for k, v in values.items())


HEATED = (('boundaries.xmin.T', 300.0), ('boundaries.xmax.T', 300.0), ('initial.T', 300.0))


@case_of
def porous_block(case, v):
    """The pressure loss of a block across the duct, from coefficients and from two measured points, against the formula."""
    out = []
    for flow in ('incompressible', 'compressible'):
        c = case / flow
        m = duct(c, flow, ('px.porous.on', True), ('+', ('porous', 'items', 'porous')), ('+', ('porous', 'items', 'porous')),
                 *row('r1', min=[0.1, -1, -1], max=[0.15, 1, 1], d=2.0e6, f=40.0),
                 *row('r2', min=[0.25, -1, -1], max=[0.30, 1, 1], given='measured', v1=1.0, dp1=5.0, v2=3.0, dp2=27.0, thickness=0.05, directed='yes', across=100.0), *(HEATED if flow == 'compressible' else ()))
        code, log, _ = B.solve(c, m, v)
        if code:
            return [(False, log)]
        ctx = S.Ctx(c, m)
        rho = ctx.rho if flow == 'incompressible' else 101325 * 28.96 / 8314.46 / 300
        want = 0.05 * (ctx.mu * 2.0e6 * 2 + 0.5 * rho * 40 * 4) + (3 * 2 + 2 * 4 * rho / ctx.rho)
        p = B.cells(c, 'p')
        got = (p[0] - p[79]) * (ctx.rho if flow == 'incompressible' else 1.0)
        out.append((near(got, want, 1.0), '%s: pressure loss %.3f Pa (by hand %.3f)' % (flow, got, want)))
    return out


@case_of
def fins_block(case, v):
    """Straight fins: the stream along them (they stack up along y, then along z) and through them (along x, three times the
    resistance), there against the formula and against an ordinary block of that resistance: ten cells leave both 2 % below the formula."""
    c = case / 'fins'
    fins = dict(d=2.0e6, f=40.0, directed='plates', across=3.0)
    m = duct(c, 'incompressible', ('px.porous.on', True), *[('+', ('porous', 'items', 'porous'))] * 4,
             *row('r1', min=[0.05, -1, -1], max=[0.10, 1, 1], **fins, direction=[0, 1, 0]), *row('r2', min=[0.15, -1, -1], max=[0.20, 1, 1], **fins, direction=[0, 0, 1]),
             *row('r3', min=[0.25, -1, -1], max=[0.30, 1, 1], **fins, direction=[1, 0, 0]), *row('r4', min=[0.33, -1, -1], max=[0.38, 1, 1], d=6.0e6, f=120.0))
    code, log, _ = B.solve(c, m, v)
    if code:
        return [(False, log)]
    ctx, p = S.Ctx(c, m), B.cells(c, 'p')
    one = 0.05 * (ctx.mu * 2.0e6 * 2 + 0.5 * ctx.rho * 40 * 4)
    got = [(p[a] - p[b]) * ctx.rho for a, b in ((5, 24), (25, 44), (45, 62), (63, 78))]
    return [(near(g, w, percent), '%s: pressure loss %.3f Pa (%.3f expected)' % (what, g, w))
            for what, g, w, percent in (('fins along y', got[0], one, 1.0), ('fins along z', got[1], one, 1.0), ('through the fins', got[2], 3 * one, 2.5), ('through the fins, as an ordinary block', got[2], got[3], 1.0))]


@case_of
def conducting_block(case, v):
    """A porous block whose solid conducts: heat through still gas, half of it with the block (in series), and a heated wall under a block in a turbulent stream."""
    out = []
    c = case / 'still'
    B.block(c, (20, 4, 4), B.box(0.02, 0.02, 0.02))
    m = B.model(c, ('physics.flow', 'buoyant'), ('px.buoyant.gravity', [9.81, 0, 0]), ('physics.turbulence', 'laminar'), *AIR, ('initial.T', 350.0), *roles(xmin='wall', xmax='wall'), *SLIP('ymin', 'ymax', 'zmin', 'zmax'),
                ('boundaries.xmin.thermal', 'temperature'), ('boundaries.xmin.T', 400.0), ('boundaries.xmax.thermal', 'temperature'), ('boundaries.xmax.T', 300.0), ('physics.time', 'steady'),
                ('px.porous.on', True), ('+', ('porous', 'items', 'porous')), *row('r1', min=[-1, -1, -1], max=[0.01, 1, 1], d=1.0e6, conducts='yes', kappa=[0.1, 7.0, 0.0]), iterations=600, writeEvery=600)
    code, log, _ = B.solve(c, m, v)
    if code:
        return [(False, 'still gas: %s' % log)]
    q = 100 / (0.01 / (0.1 + KAPPA) + 0.01 / KAPPA)
    T = B.cells(c, 'T')
    a, b = 400 - q * 0.0045 / (0.1 + KAPPA), 300 + q * 0.0045 / KAPPA
    out.append((near(T[4], a, 0.05) and near(T[15], b, 0.05), 'still gas: %.2f K in the block and %.2f K outside it (exact %.2f and %.2f)' % (T[4], T[15], a, b)))
    c = case / 'stream'
    m = S.set_value(c, duct(c, 'compressible', *HEATED, ('boundaries.ymin.role', 'wall'), ('boundaries.ymin.motion', 'slip'), ('boundaries.ymin.thermal', 'flux'), ('boundaries.ymin.q', 1.0e4),
                            ('px.porous.on', True), ('+', ('porous', 'items', 'porous')), *row('r1', min=[0.1, -1, -1], max=[0.3, 1, 1], d=1.0e6, conducts='yes', kappa=[0.0, 500.0, 0.0]), iterations=600, writeEvery=600),
                    'physics.turbulence', 'kOmegaSST')
    code, log, _ = B.solve(c, m, v)
    if code:
        return out + [(False, 'turbulent stream: %s' % log)]
    T = B.cells(c, 'T')
    drop = T[50] - T[50 + 3 * 80]
    out.append((near(drop, 1.0e4 * 0.1 / (2 * 500) * 0.75, 3.0), 'turbulent stream: %.4f K between the lowest and the highest cells of the block (exact 0.75)' % drop))
    return out


@case_of
def sources(case, v):
    """A fan (pressure rise), a turbine disk, a force, a heater and a limit in the duct."""
    c = case / 'gas'
    disk = dict(point1=[0.1, 0.05, 0.05], point2=[0.12, 0.05, 0.05], radius=0.2)
    m = duct(c, 'compressible', *HEATED, ('px.porous.on', True), *[('+', ('porous', 'items', k)) for k in ('force', 'heat', 'limitT')],
             *row('r1', min=[0.1, -1, -1], max=[0.12, 1, 1], F=[0.5, 0, 0]), *row('r2', min=[0.2, -1, -1], max=[0.25, 1, 1], Q=200.0), *row('r3', Tmin=290.0, Tmax=1000.0))
    code, log, _ = B.solve(c, m, v)
    if code:
        return [(False, log)]
    T, p = B.cells(c, 'T'), B.cells(c, 'p')
    rho = 101325 * 28.96 / 8314.46 / 300
    flow = rho * 2.0 * 0.01
    u2 = 2.0 * T[79] / 300
    rise = p[30] - p[5]
    out = [(near(T[79] - 300, 200 / (flow * 1005), 1), 'gas heated by %.3f K (Q/(m cp) = %.3f)' % (T[79] - 300, 200 / (flow * 1005))),
           (near(rise, 0.5 / 0.01, 1), 'force of 0.5 N over 0.01 m2: %.3f Pa (50)' % rise),
           (near(p[30] - p[79], flow / 0.01 * (u2 - 2.0), 6), 'pressure drop of the heated gas %.3f Pa (rho u du = %.3f)' % (p[30] - p[79], flow / 0.01 * (u2 - 2.0)))]
    # a disk wider than the duct, and one about an edge of it (a quarter model): only what lies in the mesh pushes, so the rise is the one given
    for name, middle in (('air', 0.05), ('quarter', 0.0)):
        c = case / name
        m = duct(c, 'incompressible', ('px.porous.on', True), ('+', ('porous', 'items', 'fan')),
                 *row('r1', dp=30.0, **dict(disk, point1=[0.1, middle, middle], point2=[0.12, middle, middle])))
        code, log, _ = B.solve(c, m, v)
        if code:
            return out + [(False, log)]
        p = B.cells(c, 'p')
        got = (p[79] - p[5]) * S.Ctx(c, m).rho
        out.append((near(got, 30.0, 1), 'fan, %s: pressure rise %.3f Pa (30)' % (name, got)))
    c = case / 'disk'
    m = duct(c, 'incompressible', ('px.porous.on', True), ('+', ('porous', 'items', 'disk')), *row('r1', upstream=[0.02, 0.05, 0.05], **disk))
    code, log, _ = B.solve(c, m, v)
    if code:
        return out + [(False, log)]
    p, rho = B.cells(c, 'p'), S.Ctx(c, m).rho
    got, want = (p[5] - p[79]) * rho, 0.5 * rho * 2.0 ** 2 * 0.36                                    # (the disk fills the duct: thrust over its area)
    return out + [(near(got, want, 1), 'turbine disk: pressure loss %.3f Pa (from its thrust coefficient %.3f)' % (got, want))]


def flue(c, n, flow, *more, **run):
    """1 m high, 0.1 x 0.1 m, frictionless sides, open to still air at 300 K at the bottom (what flows in) and at the top."""
    B.block(c, (2, 2, n), B.box(0.1, 0.1, 1.0), {'zmin': 'patch', 'zmax': 'patch'})
    return B.model(c, ('physics.flow', flow), ('physics.turbulence', 'laminar'), ('initial.T', 300.0), *more[:1], *roles(zmin='totalPressureInlet', zmax='pressureOutlet'),
                   *SLIP('xmin', 'xmax', 'ymin', 'ymax'), *(AIR if flow == 'buoyant' else ()), *more[1:], **dict(dict(iterations=600, writeEvery=600), **run))


def upward(c):
    return sum(u[2] for u in B.cells(c, 'U')) / len(B.cells(c, 'U'))


@case_of
def openings(case, v):
    """Air as warm as the still air outside stays at rest between two openings 1 m apart (with the same pressure at both it falls);
    heated, it rises as the lighter column says: G (Uh - Ua) + G Ua / 2 = g (weight of the cold column less that of the warm one)."""
    none = ('physics.mu', 1.81e-5)
    out = []
    for name, more in (('gas', (none,)), ('boussinesq', (none, ('px.buoyant.law', 'boussinesq'), ('px.buoyant.T0', 290.0))),
                       ('table', (none, ('px.buoyant.law', 'material'), ('px.properties.material', 'gasLevel'), ('px.properties.Tlow', 250.0), ('px.properties.Thigh', 400.0))),
                       ('mixture', (('px.species.gravityOn', True),)),
                       ('formula', (none, ('boundaries.zmin.outside', 'same'), ('boundaries.zmax.outside', 'same')))):
        c = case / name
        m = flue(c, 20, 'species' if name == 'mixture' else 'buoyant', *more)
        if name == 'formula':
            a = 28.96 * 9.81 / 8314.46 / 300
            m['extras'] = [{'id': 'x%d' % i, 'vary': 'boundaries.%s' % k, 'space': {'kind': 'formula', 'text': '101325*exp(-%.9g*z)' % a}} for i, k in enumerate(('zmin.p0', 'zmax.p'))]
        code, log, _ = B.solve(c, m, v)
        out.append((not code and abs(upward(c)) < 0.02, '%s: at rest beside still air of the same warmth, %s' % (name, log[-300:] if code else '%.4f m/s' % upward(c))))
    c = case / 'same'
    code, log, _ = B.solve(c, flue(c, 20, 'buoyant', none, ('boundaries.zmin.outside', 'same'), ('boundaries.zmax.outside', 'same')), v)
    out.append((bool(code) or upward(c) < -1, 'the same pressure at every height: it falls, %s' % (log[-200:] if code else '%.2f m/s' % upward(c))))
    c, n, Q = case / 'heated', 80, 500.0
    m = flue(c, n, 'buoyant', none, ('px.porous.on', True), ('+', ('porous', 'items', 'heat')), *row('r1', min=[-1, -1, 0.1], max=[1, 1, 0.15], Q=Q), iterations=3000, writeEvery=3000)
    code, log, _ = B.solve(c, m, v)
    if code:
        return out + [(False, log)]
    rho = 101325 * 28.96 / 8314.46 / 300
    lo, hi = 0.05, 10.0
    for _ in range(60):
        u = 0.5 * (lo + hi)
        warm = 1 + Q / (rho * u * 0.01 * 1005) / 300
        in_heater = rho * math.log(warm) / (warm - 1)
        force = 9.81 * ((rho - in_heater) * 0.05 + (rho - rho / warm) * 0.85) - rho * u * u * (warm - 1 + 0.5)
        lo, hi = (u, hi) if force > 0 else (lo, u)
    got = B.cells(c, 'U')[0][2]
    T = B.cells(c, 'T')[-1]
    return out + [(near(got, u, 2), 'a heated flue draws %.3f m/s (by hand %.3f)' % (got, u)), (near(T - 300, (warm - 1) * 300, 2), 'the air leaves %.1f K warmer (by hand %.1f)' % (T - 300, (warm - 1) * 300))]


@case_of
def friction_heat(case, v):
    """Oil sheared between a moving and a standing wall, both 300 K: T max - 300 = mu U^2 / (8 kappa), and the heat into the walls mu U^2/h."""
    B.block(case, (3, 40, 2), B.box(0.002, 0.002, 0.001), {'xmin': 'cyclic;\n        neighbourPatch  xmax', 'xmax': 'cyclic;\n        neighbourPatch  xmin'})
    mu, kappa, U = 1.0, 0.15, 2.0
    m = B.model(case, ('physics.flow', 'compressible'), ('physics.densityLaw', 'constant'), ('physics.turbulence', 'laminar'), ('physics.rho', 900.0), ('physics.mu', mu), ('physics.Cp', 2000.0),
                ('physics.Pr', mu * 2000.0 / kappa), ('initial.T', 300.0), *SLIP('zmin', 'zmax'), *roles(ymin='wall', ymax='wall'), ('boundaries.ymax.motion', 'moving'),
                ('boundaries.ymax.velocity', [U, 0, 0]), ('boundaries.ymin.thermal', 'temperature'), ('boundaries.ymin.T', 300.0), ('boundaries.ymax.thermal', 'temperature'), ('boundaries.ymax.T', 300.0),
                ('px.viscousheat.on', True), ('px.wallheat.on', True), ('physics.time', 'steady'), ('numerics.relaxEnergy', 0.95), iterations=3000, writeEvery=3000)
    code, log, _ = B.solve(case, m, v)
    if code:
        return [(False, log)]
    T = B.cells(case, 'T')
    q = {s['name']: s['y'][-1] for x in B.R.monitors(case, m)['custom'] if x['id'] == 'wallheat_q' for s in x['series']}
    n = 40                                                 # (the highest cell lies half a cell from the middle)
    want = mu * U * U / 8 / kappa * (1 - 1.0 / n ** 2)
    q = {s['name']: s['y'][-1] for x in B.R.monitors(case, m)['custom'] if x['id'] == 'wallheat_q' for s in x['series']}
    return [(near(max(T) - 300, want, 1), 'T max - 300 = %.4f K (mu U^2/(8 kappa) = %.4f)' % (max(T) - 300, want)),
            (near(q.get('ymin'), -mu * U * U / 2 / 0.002, 2), 'heat into the walls %s W/m2 (%.0f each)' % (q, mu * U * U / 2 / 0.002))]


@case_of
def skewed_block(case, v):
    """Fins that conduct 200 times better along than across, in thin slanted cells, with the energy not under-relaxed: the temperature settles.
    (The heat along the faces is explicit. At the corners of the fin block of a CPU cooler it made single cells swing by 300 K.)"""
    import random
    import re
    length, n = 0.1, 20
    B.block(case, (n, n, 2), B.box(length, 0.02, 0.002))
    f = case / 'constant/polyMesh/points'
    text, moved, rnd = f.read_text(), {}, random.Random(1)

    def shift(g):
        p = [float(x) for x in g.group(1).split()]
        if len(p) == 3 and 1e-6 < p[0] < length - 1e-6 and 1e-6 < p[1] < 0.02 - 1e-6:
            d = moved.setdefault((round(p[0], 7), round(p[1], 7)), (rnd.uniform(-0.4, 0.4) * length / n, rnd.uniform(-0.4, 0.4) * 0.02 / n))
            return '(%.9g %.9g %.9g)' % (p[0] + d[0], p[1] + d[1], p[2])
        return g.group(0)
    i = text.index('\n(') + 2
    f.write_text(text[:i] + re.sub(r'\(([^()]*)\)', shift, text[i:]))
    m = B.model(case, ('physics.flow', 'compressible'), ('physics.densityLaw', 'constant'), ('physics.fluid', 'water'), ('physics.turbulence', 'laminar'), ('initial.T', 305.0),
                *roles(xmin='wall', xmax='wall', ymin='wall', ymax='wall'), *SLIP('zmin', 'zmax'), ('boundaries.xmin.thermal', 'temperature'), ('boundaries.xmin.T', 310.0),
                ('boundaries.xmax.thermal', 'temperature'), ('boundaries.xmax.T', 300.0), ('physics.time', 'steady'), ('numerics.residualTarget', 1e-13), ('px.porous.on', True),
                ('+', ('porous', 'items', 'porous')), *row('r1', min=[length / 4, 0.005, -1], max=[length * 0.75, 0.015, 1], d=1.0e6, f=0.0, directed='plates', direction=[0, 1, 0], across=1000.0,
                                                           conducts='yes', kappa=[200.0, 1.0, 200.0]), iterations=120, writeEvery=1)
    code, log, _ = B.solve(case, m, v)
    if code:
        return [(False, log)]
    a, b = B.cells(case, 'T', '119'), B.cells(case, 'T', '120')
    step = max(abs(x - y) for x, y in zip(a, b))
    return [(len(moved) == (n - 1) ** 2 and step < 0.01, 'largest change of a cell in the last step %.2g K (0.01 allowed)' % step)]


@case_of
def energy_factor(case, v):
    """The relaxation factor of the energy in a steady run: 1 for a liquid by itself, that of the turbulence for a gas, the own value where there
    is one; low factors for the whole run and a factor in the list of all models hold. (With solids it is 1 too: tests/solver/run_matrix.py cht_.)"""
    import re
    B.block(case, (4, 4, 4), B.box(0.1, 0.1, 0.1))
    liquid, sst = [('physics.densityLaw', 'constant'), ('physics.fluid', 'water')], ('physics.turbulence', 'kOmegaSST')
    own = {'path': ['relaxationFactors', 'equations', '"(k|omega|e)"'], 'file': 'system/fvSolution', 'value': 0.6, 'on': True}
    out = []
    for name, more, extra, want in (('liquid', liquid, [], 1.0), ('gas', [], [], 0.7), ('gas, own value', [('numerics.relaxEnergy', 0.95)], [], 0.95),
                                    ('liquid, own value', liquid + [('numerics.relaxEnergy', 0.8)], [], 0.8),
                                    ('liquid, startup ramping', liquid + [('numerics.gentleStart', 'on')], [], 0.4), ('liquid, own line', liquid, [own], 0.7)):
        m = B.model(case, ('physics.flow', 'compressible'), sst, ('physics.time', 'steady'), *more, *roles(xmin='velocityInlet', xmax='pressureOutlet'), iterations=2, writeEvery=2)
        ctx = B.S.Ctx(case, dict(m, extras=extra))
        got = B.S.energy_relaxation(ctx, float(m['numerics']['gentleRelaxTurbulence' if B.S.gentle_start(m) else 'relaxTurbulence']))
        out.append((abs(got - want) < 1e-9, '%s: %g (%g)' % (name, got, want)))
    m = B.model(case, ('physics.flow', 'compressible'), ('physics.turbulence', 'laminar'), ('physics.time', 'steady'), ('numerics.relaxTurbulence', 0.9), iterations=2, writeEvery=2)
    return out + [(m['numerics']['relaxEnergy'] == 0.9, 'laminar, set under the name of earlier versions: %g (0.9)' % m['numerics']['relaxEnergy'])]


SIGMA = 5.670374e-8


@case_of
def radiation_enclosure(case, v):
    """A cube with a transparent, still gas: one wall at 600 K, emissivity 0.5, the others black at 300 K: every ray that leaves the hot wall is
    taken up, so q = 0.5 sigma (600^4 - 300^4)."""
    want = 0.5 * SIGMA * (600.0 ** 4 - 300.0 ** 4) * 0.01
    out = []
    for kind in ('fvDOM', 'viewFactor'):
        c = case / kind
        B.block(c, (8, 8, 8), B.box(0.1, 0.1, 0.1))
        names = ('xmin', 'xmax', 'ymin', 'ymax', 'zmin', 'zmax')
        m = B.model(c, ('physics.flow', 'buoyant'), ('physics.turbulence', 'laminar'), ('initial.T', 300.0), *roles(**{n: 'wall' for n in names}),
                    *[('boundaries.%s.thermal' % n, 'temperature') for n in names], *[('boundaries.%s.T' % n, 600.0 if n == 'xmin' else 300.0) for n in names],
                    ('px.radiation.on', True), ('px.radiation.model', kind), ('px.radiation.still', True), *([('px.radiation.a', 0.0)] if kind == 'fvDOM' else [('px.radiation.faces', 4)]),
                    *[('boundaries.%s.emissivity' % n, 0.5 if n == 'xmin' else 1.0) for n in names], iterations=60, writeEvery=60)
        code, log, _ = B.solve(c, m, v)
        if code:
            return out + [(False, '%s: %s' % (kind, log))]
        q = {s['name']: s['y'][-1] for x in B.R.monitors(c, m)['custom'] if x['id'] == 'radiation_q' for s in x['series']}
        out.append((near(q.get('xmin'), -want, 2) and near(sum(x for n, x in q.items() if n != 'xmin'), want, 2),
                    '%s: hot wall %.3f W, the others together %.3f W (exact -%.3f and %.3f)' % (kind, q.get('xmin', 0), sum(x for n, x in q.items() if n != 'xmin'), want, want)))
    return out


@case_of
def radiation_slab(case, v):
    """P1 in a still slab of gas that absorbs (optical thickness 2), next to no conduction: q = sigma (T1^4 - T2^4)/(3 tau/4 + 1/e1 + 1/e2 - 1)."""
    B.block(case, (40, 2, 2), B.box(0.2, 0.02, 0.02))
    m = B.model(case, ('physics.flow', 'compressible'), ('physics.turbulence', 'laminar'), ('initial.T', 800.0), *roles(xmin='wall', xmax='wall'), *SLIP('ymin', 'ymax', 'zmin', 'zmax'),
                ('boundaries.xmin.thermal', 'temperature'), ('boundaries.xmin.T', 1000.0), ('boundaries.xmax.thermal', 'temperature'), ('boundaries.xmax.T', 500.0),
                ('px.radiation.on', True), ('px.radiation.a', 10.0), ('px.radiation.still', True), ('physics.Pr', 71.0), ('boundaries.xmin.emissivity', 0.8), ('boundaries.xmax.emissivity', 0.6),
                ('physics.time', 'steady'), ('numerics.relaxEnergy', 0.9), iterations=2000, writeEvery=2000)
    code, log, _ = B.solve(case, m, v)
    if code:
        return [(False, log)]
    want = SIGMA * (1e12 - 500.0 ** 4) / (0.75 * 2 + 1 / 0.8 + 1 / 0.6 - 1) * 4e-4
    q = {s['name']: s['y'][-1] for x in B.R.monitors(case, m)['custom'] if x['id'] == 'radiation_q' for s in x['series']}
    return [(near(q.get('xmin'), -want, 2) and near(q.get('xmax'), want, 2), 'heat by radiation %.4f and %.4f W (formula %.4f; conduction between the walls %.4f)'
             % (q.get('xmin', 0), q.get('xmax', 0), want, 0.01 * KAPPA * 500 / 0.2 * 4e-4))]


def memory(samples):
    """Growth after the start of the run (None: too few steps to say)."""
    g = B.growth(samples)
    return g is None or g < 1.0, 'memory: %s' % ('too short a run to say' if g is None else '%.0f MB, %+.2f MB per 100 steps over %d steps' % (samples[-1][1], g, samples[-1][0]))


@case_of
def species_tube(case, v):
    """Two gases of equal properties in a closed tube, half and half: Y(0, t) = 1/2 + 4/pi^2 sum exp(-n^2 pi^2 D t/L^2)... at the end wall."""
    D, L, t = 2.0e-5, 0.1, 60.0
    B.block(case, (50, 2, 2), B.box(L, 0.004, 0.004))
    gas = lambda n: {'gas': 'own', 'name': n, 'W': 28.0, 'Cp': 1005.0, 'hf': 0.0, 'mu': 1.8e-5, 'D': D}        # noqa: E731
    m = B.model(case, ('physics.flow', 'species'), ('physics.turbulence', 'laminar'), ('physics.time', 'transient'), ('initial.T', 300.0),
                *roles(xmin='wall', xmax='wall'), *SLIP('ymin', 'ymax', 'zmin', 'zmax'), ('=', ('species', 'gases', {'r1': gas('A'), 'r2': gas('B'), 'r3': None})),
                ('px.species.main', 'B'), ('px.species.mix', 'B 1'), ('px.species.diffusion', 'fickian'),
                ('=', ('species', 'zones', {'r1': {'shape': 'box', 'min': [-1.0, -1.0, -1.0], 'max': [L / 2, 1.0, 1.0], 'mix': 'A 1', 'T': 300.0}})),
                endTime=t, deltaT=0.1, adjustTimeStep=False, writeInterval=t)
    code, log, peak = B.solve(case, m, v)
    if code:
        return [(False, log)]
    want = 0.5 + 2 / math.pi * sum((-1) ** k / (2 * k + 1) * math.exp(-((2 * k + 1) * math.pi / L) ** 2 * D * t) for k in range(50))
    got = B.cells(case, 'A')
    mean = [s for x in B.R.monitors(case, m)['custom'] if x['id'] == 'species_mean' for s in x['series'] if s['name'] == 'A']
    return [(near(got[0], want, 1), 'mass share at the end wall after 60 s: %.5f (exact %.5f)' % (got[0], want)),
            (bool(mean) and near(mean[0]['y'][-1], 0.5, 0.1), 'mean share stays %.6f' % (mean[0]['y'][-1] if mean else 0)), memory(peak)]


@case_of
def reactor(case, v):
    """A closed insulated vessel, one step A -> B: k = 1e6 exp(-12000/T), heat 1.2 MJ/kg, cv 1000: the end temperature and the time of the runaway."""
    B.block(case, (3, 3, 3), B.box(0.01, 0.01, 0.01))
    R = 8314.46 / 28.0
    gas = lambda n, hf: {'gas': 'own', 'name': n, 'W': 28.0, 'Cp': 1000.0 + R, 'hf': hf, 'mu': 1.8e-5}        # noqa: E731
    m = B.model(case, ('physics.flow', 'species'), ('physics.turbulence', 'laminar'), ('physics.time', 'transient'), ('initial.T', 900.0),
                *roles(**{n: 'wall' for n in ('xmin', 'xmax', 'ymin', 'ymax', 'zmin', 'zmax')}), ('=', ('species', 'gases', {'r1': gas('A', 1.2e6), 'r2': gas('B', 0.0), 'r3': None})),
                ('px.species.main', 'B'), ('px.species.mix', 'A 1'), ('px.species.chemistry', 'list'), ('px.species.relTol', 1e-4),
                ('=', ('species', 'reactions', {'r1': {'name': 'one step', 'equation': 'A = B', 'A': 1e6, 'beta': 0.0, 'Ta': 12000.0}})),
                endTime=0.06, deltaT=5e-5, adjustTimeStep=False, writeInterval=0.06)
    code, log, peak = B.solve(case, m, v)
    if code:
        return [(False, log)]
    T, t, dt = 900.0, 0.0, 1e-7
    while T < 1500.0:                       # (Y = 1 - (T - 900)/1200)
        T += dt * 1200.0 * 1e6 * math.exp(-12000.0 / T) * (1 - (T - 900.0) / 1200.0)
        t += dt
    series = [s for x in B.R.monitors(case, m)['custom'] if x['id'] == 'species_Tmax' for s in x['series']]
    y = series[0]['y'] if series else [0]
    lit = next((a for a, b in zip(series[0]['time'], y) if b >= 1500.0), 0) if series else 0
    p = B.cells(case, 'p')
    return [(near(y[-1], 2100.0, 0.5), 'end temperature %.1f K (exact 2100)' % y[-1]), (near(lit, t, 2), '1500 K after %.5f s (exact %.5f)' % (lit, t)),
            (near(p[0], 101325 * 2100 / 900.0, 0.5), 'end pressure %.0f Pa (exact %.0f)' % (p[0], 101325 * 2100 / 900.0)), memory(peak)]


@case_of
def counter_flow_flame(case, v):
    """OpenFOAM's counterFlowFlame2D: methane against air, 0.1 m/s, one-step reaction, started at 2000 K. The tutorial itself after 0.2 s: 2135 K (14), 2148 K (13)."""
    B.block(case, (100, 40, 1), B.box(0.02, 0.02, 0.001), {'zmin': 'empty', 'zmax': 'empty'})
    m = B.model(case, ('physics.flow', 'species'), ('physics.turbulence', 'laminar'), ('physics.time', 'transient'), ('initial.T', 2000.0), ('initial.p', 1e5),
                *roles(xmin='velocityInlet', xmax='velocityInlet', ymin='pressureOutlet', ymax='pressureOutlet'),
                *[('boundaries.%s.%s' % (n, k), x) for n, k, x in (('xmin', 'speed', 0.1), ('xmax', 'speed', 0.1), ('xmin', 'T', 293.0), ('xmax', 'T', 293.0), ('xmin', 'mix', 'CH4 1'),
                                                                   ('xmax', 'mix', 'O2 0.23, N2 0.77'), ('ymin', 'p', 1e5), ('ymax', 'p', 1e5), ('ymin', 'T', 293.0), ('ymax', 'T', 293.0))],
                ('=', ('species', 'gases', {'r%d' % (i + 1): dict(gas='%s' % g, name=g) for i, g in enumerate(('N2', 'O2', 'CH4', 'CO2', 'H2O'))})), ('px.species.mix', 'N2 1'),
                ('px.species.inletFlux', 'plane'), ('px.species.chemistry', 'list'), ('=', ('species', 'reactions', {'r1': {'name': 'methane', 'equation': 'CH4 + 2O2 = CO2 + 2H2O', 'A': 5.2e16, 'beta': 0.0, 'Ta': 14906.0}})),
                endTime=0.2, deltaT=1e-6, adjustTimeStep=True, maxCo=0.4, writeInterval=0.2)
    code, log, peak = B.solve(case, m, v, seconds=600)
    if code:
        return [(False, log)]
    curves = {x['id']: x['series'][0]['y'] for x in B.R.monitors(case, m)['custom']}
    y, q = curves.get('species_Tmax', [0]), curves.get('species_heat', [0])
    return [(near(y[-1], 2140, 3), 'highest temperature %.0f K (the tutorial 2135 and 2148)' % y[-1]), (q[-1] > 0, 'heat released %.3g W' % q[-1]), memory(peak)]


TUTORIALS = '/opt/openfoam%s/tutorials/multicomponentFluid/'
GASES5 = {'r%d' % (i + 1): dict(gas=g, name=g) for i, g in enumerate(('N2', 'O2', 'CH4', 'CO2', 'H2O'))}


@case_of
def reactor_gri(case, v):
    """Methane and air, 1600 K, closed: the 53 species and 325 reactions of GRI 3.0 from its CHEMKIN files."""
    B.block(case, (2, 2, 2), B.box(0.01, 0.01, 0.01))
    chem = (TUTORIALS % v) + 'SandiaD_LTS/chemkin/'
    m = B.model(case, ('physics.flow', 'species'), ('physics.turbulence', 'laminar'), ('physics.time', 'transient'), ('initial.T', 1600.0), ('px.species.chemistry', 'chemkin'),
                *roles(**{n: 'wall' for n in ('xmin', 'xmax', 'ymin', 'ymax', 'zmin', 'zmax')}), ('px.species.chemkin', chem + 'grimech30.dat'), ('px.species.chemkinThermo', chem + 'thermo30.dat'),
                ('px.species.basis', 'mole'), ('px.species.mix', 'CH4 1, air 9.52'), ('px.species.absTol', 1e-12), ('px.species.relTol', 1e-3), endTime=0.004, deltaT=1e-5, adjustTimeStep=False, writeInterval=0.004)
    code, log, _ = B.solve(case, m, v)
    if code:
        return [(False, log)]
    y = [x['series'][0]['y'] for x in B.R.monitors(case, m)['custom'] if x['id'] == 'species_Tmax'][0]
    return [(2850 < y[-1] < 3100, 'burnt at %.0f K (closed vessel, equilibrium of methane and air from 1600 K: about 3000)' % y[-1]),
            (len((B.last_time(case) / 'OH').read_text()) > 0, 'the radicals are in the results')]


@case_of
def pool_fire(case, v):
    """Methane from the floor of an open box, turbulent, mixed is burnt, gravity, radiation taken up by the burnt gas."""
    B.block(case, (24, 1, 24), B.box(1.0, 0.05, 1.0), {'ymin': 'empty', 'ymax': 'empty'})
    m = B.model(case, ('physics.flow', 'species'), ('px.species.gravityOn', True), ('physics.turbulence', 'kEpsilon'), ('physics.time', 'transient'), ('initial.T', 300.0),
                *roles(xmin='pressureOutlet', xmax='pressureOutlet', zmin='velocityInlet', zmax='pressureOutlet'), ('boundaries.zmin.speed', 0.01), ('boundaries.zmin.T', 300.0), ('boundaries.zmin.mix', 'CH4 1'),
                *[('boundaries.%s.T' % n, 300.0) for n in ('xmin', 'xmax', 'zmax')], ('=', ('species', 'gases', GASES5)), ('px.species.mix', 'air'), ('px.species.chemistry', 'list'),
                ('=', ('species', 'reactions', {'r1': {'name': 'methane', 'equation': 'CH4 + 2O2 = CO2 + 2H2O'}})), ('px.species.combustion', 'infinitelyFastChemistry'),
                ('px.radiation.on', True), ('px.radiation.absorption', 'gases'), endTime=4.0, deltaT=2e-3, adjustTimeStep=False, writeInterval=4.0)
    code, log, peak = B.solve(case, m, v)
    if code:
        return [(False, log)]
    curves = {x['id']: x['series'][0]['y'] for x in B.R.monitors(case, m)['custom']}
    fuel = 0.01 * 0.05 * 101325 * 16.043 / 8314.46 / 300.0 * 50.0e6
    q = curves['species_heat']
    # (with the same pressure at every height outside, the fire was pressed down: -0.19 m/s at the top, and 1260 K for want of air)
    top = [(u[2], T) for u, T in zip(B.cells(case, 'U')[-24:], B.cells(case, 'T')[-24:])]
    out = sum(u * 101325 * 28.5 / 8314.46 / T * 1130.0 * (T - 300) for u, T in top) / 24 * 0.05
    return [(0.5 < min(u for u, _ in top) and 600 < max(curves['species_Tmax'][-50:]) < 2700, 'it rises, %.2f m/s at the top, highest temperature %.0f K' % (sum(u for u, _ in top) / 24, max(curves['species_Tmax'][-50:]))),
            (0.7 * fuel < out < 1.2 * fuel, 'the hot gas carries %.0f W out at the top' % out),
            (0.7 * fuel < sum(q[-100:]) / 100 < 1.3 * fuel, 'heat released %.0f W, mean of 100 steps (all the methane coming in: %.0f)' % (sum(q[-100:]) / 100, fuel)), memory(peak)]


@case_of
def laminar_fire(case, v):
    """The small fire once more in laminar flow: mixed is burnt needs no turbulence model."""
    B.block(case, (24, 1, 24), B.box(0.1, 0.005, 0.1), {'ymin': 'empty', 'ymax': 'empty'})
    m = B.model(case, ('physics.flow', 'species'), ('px.species.gravityOn', True), ('physics.turbulence', 'laminar'), ('physics.time', 'transient'), ('initial.T', 300.0),
                *roles(xmin='pressureOutlet', xmax='pressureOutlet', zmin='velocityInlet', zmax='pressureOutlet'), ('boundaries.zmin.speed', 0.01), ('boundaries.zmin.T', 300.0), ('boundaries.zmin.mix', 'CH4 1'),
                *[('boundaries.%s.T' % n, 300.0) for n in ('xmin', 'xmax', 'zmax')], ('=', ('species', 'gases', GASES5)), ('px.species.mix', 'air'), ('px.species.chemistry', 'list'),
                ('=', ('species', 'reactions', {'r1': {'name': 'methane', 'equation': 'CH4 + 2O2 = CO2 + 2H2O'}})), ('px.species.combustion', 'infinitelyFastChemistry'),
                endTime=1.0, deltaT=5e-4, adjustTimeStep=False, writeInterval=1.0)
    code, log, peak = B.solve(case, m, v)
    if code:
        return [(False, log)]
    curves = {x['id']: x['series'][0]['y'] for x in B.R.monitors(case, m)['custom']}
    fuel = 0.01 * 0.005 * 0.1 * 101325 * 16.043 / 8314.46 / 300.0 * 50.0e6
    q = sum(curves['species_heat'][-400:]) / 400
    return [(1200 < max(curves['species_Tmax'][-50:]) < 2700, 'highest temperature %.0f K' % max(curves['species_Tmax'][-50:])),
            (0.3 * fuel < q < 1.6 * fuel, 'heat released %.1f W, mean of 400 steps (all the methane coming in: %.1f)' % (q, fuel)), memory(peak)]


@case_of
def turbulent_jet_flame(case, v):
    """Methane beside hot air in a turbulent duct, the reaction held back by the mixing: EDC, and PaSR (which hardly burns with one step)."""
    out = []
    for i, model in enumerate(('PaSR', 'EDC')):
        c = case / model
        B.block(c, (30, 1, 16), B.box(0.3, 0.01, 0.08), {'ymin': 'empty', 'ymax': 'empty'})
        m = B.model(c, ('physics.flow', 'species'), ('physics.turbulence', 'kEpsilon'), ('physics.time', 'transient'), ('initial.T', 1500.0), ('initial.U', [5.0, 0.0, 0.0]),
                    *roles(xmin='velocityInlet', xmax='pressureOutlet', zmin='velocityInlet', zmax='wall'), ('boundaries.xmin.speed', 5.0), ('boundaries.xmin.T', 1500.0), ('boundaries.zmin.speed', 0.2),
                    ('boundaries.zmin.T', 300.0), ('boundaries.zmin.mix', 'CH4 1'), ('=', ('species', 'gases', GASES5)), ('px.species.mix', 'air'), ('px.species.chemistry', 'list'),
                    ('+', ('species', 'reactions', 'CH4')), ('px.species.combustion', model), endTime=0.02, deltaT=5e-5, adjustTimeStep=False, writeInterval=0.02)
        code, log, peak = B.solve(c, m, v)
        if code:
            return out + [(False, model + ': ' + log)]
        T = max(B.cells(c, 'T'))
        out += [((1499 if model == 'PaSR' else 2000) < T < 3300, '%s: highest temperature %.0f K (air at 1500 K)' % (model, T)), memory(peak)]
    return out


@case_of
def warm_room(case, v):
    """A closed room, one wall warm, turbulent, natural convection and radiation together; floor and ceiling take up nothing."""
    out = []
    for model in ('P1', 'fvDOM'):
        c = case / model
        B.block(c, (20, 1, 20), B.box(2.0, 0.1, 2.0), {'ymin': 'empty', 'ymax': 'empty'})
        m = B.model(c, ('physics.flow', 'buoyant'), ('physics.turbulence', 'kEpsilon'), ('initial.T', 300.0), *roles(xmin='wall', xmax='wall', zmin='wall', zmax='wall'),
                    ('boundaries.xmin.thermal', 'temperature'), ('boundaries.xmin.T', 330.0), ('boundaries.xmax.thermal', 'temperature'), ('boundaries.xmax.T', 290.0),
                    ('px.radiation.on', True), ('px.radiation.model', model), ('px.radiation.a', 0.1), iterations=2500, writeEvery=2500)
        code, log, peak = B.solve(c, m, v)
        if code:
            return out + [(False, model + ': ' + log)]
        rows = [l.split() for l in sorted((c / 'postProcessing/wallHeatFlux').glob('*/wallHeatFlux.dat'))[-1].read_text().splitlines() if not l.startswith('#')][-4:]
        q = {r[1]: float(r[-2]) for r in rows}                                   # (W, radiation in it)
        out += [(q['xmin'] > 1 and abs(sum(q.values())) < 0.02 * q['xmin'] and abs(q['zmax']) < 0.03 * q['xmin'], '%s: heat into the room %s W' % (model, {k: round(x, 3) for k, x in q.items()})), memory(peak)]
    return out


@case_of
def mixing_duct(case, v):
    """Methane from the floor of a duct with air, steady, turbulent: what leaves is the mixture of what came in."""
    B.block(case, (40, 1, 16), B.box(0.4, 0.01, 0.08), {'ymin': 'empty', 'ymax': 'empty'})
    m = B.model(case, ('physics.flow', 'species'), ('physics.turbulence', 'kEpsilon'), ('initial.T', 300.0), *roles(xmin='velocityInlet', xmax='pressureOutlet', zmin='massFlowInlet', zmax='wall'),
                ('boundaries.xmin.speed', 1.0), ('boundaries.xmin.T', 300.0), ('boundaries.zmin.massFlow', 4.0e-5), ('boundaries.zmin.T', 400.0), ('boundaries.zmin.mix', 'CH4 1'), iterations=1500, writeEvery=1500)
    code, log, peak = B.solve(case, m, v)
    if code:
        return [(False, log)]
    end = [40 * k + 39 for k in range(16)]
    U, Y, T = B.cells(case, 'U'), B.cells(case, 'CH4'), B.cells(case, 'T')
    W = [1 / (Y[i] / 16.043 + (1 - Y[i]) / 28.85) for i in end]
    flow = [U[i][0] * w / T[i] for i, w in zip(end, W)]
    got = sum(f * Y[i] for f, i in zip(flow, end)) / sum(flow)
    fuel, air = 4.0e-5, 1.0 * 0.08 * 0.01 * 101325 * 28.85 / 8314.46 / 300.0
    return [(near(got, fuel / (fuel + air), 3), 'methane that leaves: %.5f of the mass (comes in: %.5f)' % (got, fuel / (fuel + air))), memory(peak)]


@case_of
def lock_exchange(case, v):
    """Heavy and light water behind each other in a tank: the front runs along the floor at 0.4 to 0.5 sqrt(g' H)."""
    H = 0.1
    B.block(case, (100, 1, 20), B.box(1.0, 0.01, H), {'ymin': 'empty', 'ymax': 'empty'})
    water = lambda n, rho: {'gas': 'own', 'name': n, 'W': 18.0, 'Cp': 4182.0, 'mu': 1e-3, 'Pr': 7.0, 'rho': rho, 'D': 1e-9}        # noqa: E731
    m = B.model(case, ('physics.flow', 'species'), ('px.species.phase', 'liquid'), ('px.species.gravityOn', True), ('physics.turbulence', 'laminar'), ('physics.time', 'transient'), ('initial.T', 293.0),
                *roles(xmin='wall', xmax='wall', zmin='wall', zmax='wall'), ('=', ('species', 'gases', {'r1': water('fresh', 1000.0), 'r2': water('salty', 1010.0), 'r3': None})),
                ('px.species.main', 'fresh'), ('px.species.mix', 'fresh 1'), ('px.species.diffusion', 'fickian'),
                ('=', ('species', 'zones', {'r1': {'shape': 'box', 'min': [-1.0, -1.0, -1.0], 'max': [0.5, 1.0, 1.0], 'mix': 'salty 1', 'T': 293.0}})),
                endTime=6.0, deltaT=0.01, adjustTimeStep=True, maxCo=0.5, writeInterval=3.0)
    code, log, peak = B.solve(case, m, v)
    if code:
        return [(False, log)]
    front = [max(i for i in range(100) if B.cells(case, 'salty', t)[i] > 0.5) * 0.01 for t in ('3', '6')]
    Fr = (front[1] - front[0]) / 3.0 / math.sqrt(9.81 * 0.01 * H)
    return [(0.36 < Fr < 0.52, 'front speed %.3f sqrt(g\' H)' % Fr), memory(peak)]


@case_of
def flame_in_a_duct(case, v):
    """A flat laminar flame from the closed end of a duct, constant properties: it runs at Su times the expansion."""
    B.block(case, (200, 1, 1), B.box(0.05, 0.001, 0.001), {'ymin': 'empty', 'ymax': 'empty', 'zmin': 'empty', 'zmax': 'empty'})
    m = B.model(case, ('physics.flow', 'flame'), ('physics.turbulence', 'laminar'), ('initial.T', 300.0), *roles(xmin='wall', xmax='pressureOutlet'), ('boundaries.xmin.motion', 'slip'),
                ('px.flame.fuel', 'own'), ('px.flame.Cpu', 1200.0), ('px.flame.Cpb', 1200.0), ('px.flame.q', 1200.0 * 300.0 * 6), ('px.flame.Su', 0.4), ('px.flame.light', 'part'),
                ('px.flame.shape', 'box'), ('px.flame.min', [-1.0, -1.0, -1.0]), ('px.flame.max', [0.01, 1.0, 1.0]), endTime=0.01, deltaT=1e-5, adjustTimeStep=False, writeInterval=0.01)
    code, log, peak = B.solve(case, m, v)
    if code:
        return [(False, log)]
    y = [x['series'][0] for x in B.R.monitors(case, m)['custom'] if x['id'] == 'flame_burnt'][0]
    i, j = [min(range(len(y['time'])), key=lambda k: abs(y['time'][k] - t)) for t in (0.002, 0.009)]
    speed = 0.05 * (y['y'][j] - y['y'][i]) / (y['time'][j] - y['time'][i])
    return [(near(speed, 0.4 * 7, 5), 'the front runs at %.3f m/s (burning speed x expansion = 2.8)' % speed), memory(peak)]


@case_of
def closed_flame(case, v):
    """A spark in the corner of a closed box of propane and air (an eighth of a vessel), turbulent, Gulder's speed and wrinkling."""
    B.block(case, (16, 16, 16), B.box(0.05, 0.05, 0.05))
    m = B.model(case, ('physics.flow', 'flame'), ('physics.turbulence', 'kEpsilon'), ('initial.T', 300.0), *SLIP('xmin', 'ymin', 'zmin'), *roles(xmax='wall', ymax='wall', zmax='wall'),
                ('px.flame.fuel', 'C3H8'), ('px.flame.speed', 'gulder'), ('px.flame.wrinkling', 'transport'), ('px.flame.radius', 0.006), ('px.flame.part', 0.125), ('px.flame.strength', 5.0),
                ('initial.U', [0.0, 0.0, 0.0]), endTime=0.05, deltaT=1e-4, adjustTimeStep=True, maxCo=0.3, writeInterval=0.05)
    code, log, peak = B.solve(case, m, v)
    if code:
        return [(False, log)]
    c = {x['id']: x['series'][0]['y'] for x in B.R.monitors(case, m)['custom']}
    return [(c['flame_burnt'][-1] > 0.05, 'burnt %.3f of the volume' % c['flame_burnt'][-1]), (c['flame_p'][-1] > 1.1 * 101325, 'pressure %.0f Pa' % c['flame_p'][-1]), memory(peak)]


@case_of
def tracer(case, v):
    """A tracer in still water spreads from one half of a closed tube (exact series), and one carried through a duct arrives as it went in."""
    D, L, t = 1.0e-5, 0.1, 100.0
    c = case / 'still'
    B.block(c, (50, 2, 2), B.box(L, 0.004, 0.004))
    m = B.model(c, ('physics.turbulence', 'laminar'), ('physics.time', 'transient'), *roles(xmin='wall', xmax='wall'), *SLIP('ymin', 'ymax', 'zmin', 'zmax'),
                ('px.scalars.on', True), ('px.scalars.items.r1.D', D), ('px.scalars.items.r1.part', True), ('px.scalars.items.r1.min', [-1.0, -1.0, -1.0]), ('px.scalars.items.r1.max', [L / 2, 1.0, 1.0]),
                endTime=t, deltaT=0.2, adjustTimeStep=False, writeInterval=t)
    code, log, peak = B.solve(c, m, v)
    if code:
        return [(False, log)]
    want = 0.5 + 2 / math.pi * sum((-1) ** k / (2 * k + 1) * math.exp(-((2 * k + 1) * math.pi / L) ** 2 * D * t) for k in range(50))
    out = [(near(B.cells(c, 'tracer')[0], want, 1), 'still: %.5f at the end wall (exact %.5f)' % (B.cells(c, 'tracer')[0], want)), memory(peak)]
    c = case / 'steady'
    B.block(c, (30, 4, 4), B.box(0.3, 0.1, 0.1))
    m = duct(c, 'compressible', ('px.scalars.on', True), ('boundaries.xmin.scalar_r1', 0.7), ('px.scalars.items.r1.given', 'Sc'), iterations=200, writeEvery=200)
    code, log, _ = B.solve(c, m, v)
    return out + [(False, log) if code else (near(B.cells(c, 'tracer')[-1], 0.7, 0.5), 'through a duct, steady: %.4f arrives (0.7 went in)' % B.cells(c, 'tracer')[-1])]


# ------------------------------------------------------------------- without OpenFOAM --
def written(root):
    c = root / 'files'
    B.block(c, (4, 2, 2), B.box(0.1, 0.1, 0.1), {'xmin': 'patch', 'xmax': 'patch'})
    m = B.model(c, ('physics.flow', 'compressible'), *roles(xmin='velocityInlet', xmax='pressureOutlet', ymin='wall', ymax='wall', zmin='wall', zmax='wall'))
    plain = S.generate(c, m)
    f = S.form(c, m)
    thermal = next(x for b in f['boundaries'] for x in b['fields'] if str(x.get('path')).endswith('ymin.thermal'))
    check([o[0] for o in thermal['options']] == ['adiabatic', 'temperature', 'flux', 'power', 'convection'], 'five kinds of heat at a wall')
    m = S.set_value(c, m, 'boundaries.ymin.thermal', 'convection')
    m = S.set_value(c, m, 'boundaries.ymin.layers', '0.01 0.05; 0.002 16')
    for v in ('13', '14'):
        os.environ['MESHER_OPENFOAM_VERSION'] = v
        t = S.generate(c, m)['0/T']
        check('thicknessLayers' in t and ('externalWallLayersHeatTransferCoefficient' in t) == (v == '14'), 'OpenFOAM %s: layers of a wall in its own words' % v)
    bad = S.set_value(c, m, 'boundaries.ymin.layers', '0.01')
    check(any('a layer is defined by two positive numbers' in p['message'] for p in S.problems(c, bad)), 'half a layer is pointed out')
    sup = S.set_value(c, m, 'physics.flow', 'supersonic')
    check('externalTemperature' not in S.generate(c, S.set_value(c, S.set_value(c, sup, 'boundaries.xmin.role', 'supersonicInlet'), 'boundaries.xmax.role', 'supersonicOutlet'))['0/T'],
          'the density-based solver keeps its own wall conditions')
    m = S.set_value(c, B.model(c, ('physics.flow', 'compressible'), *roles(xmin='velocityInlet', xmax='pressureOutlet', ymin='wall', ymax='wall', zmin='wall', zmax='wall')), 'px.porous.on', True)
    for k in ('porous', 'heat', 'force', 'fan', 'disk', 'limitT', 'fixedT'):
        m = S.px.row_edit(c, m, 'porous', 'items', 'add', kind=k)
    g = S.generate(c, m)
    check({'porosityForce', 'heatSource', 'semiImplicitSource', 'actuationDisk'} <= {w for w in g['constant/fvModels'].replace(';', ' ').split()} and 'fixedTemperature' in g['system/fvConstraints'],
          'a region of each kind is written')
    check('cylinder' in g['constant/zonesGenerator'] and 'porous_r1' in g['constant/zonesGenerator'], 'the shapes become cell zones')
    h = S.generate(c, S.set_value(c, S.set_value(c, m, 'px.porous.items.r1.conducts', 'yes'), 'px.porous.items.r1.kappa', [1.0, 2.0, 3.0]))
    check(set(h) - set(g) == {'constant/thermophysicalTransport'} and re.search(r'model\s+porous', h['constant/thermophysicalTransport']) and '(1.0 0 0 2.0 0 3.0)' in h['constant/thermophysicalTransport']
          and 'libporousConduction.so' in h['system/controlDict'], 'a block whose solid conducts: one file more, and the library that reads it')
    fins = S.set_value(c, S.set_value(c, m, 'px.porous.items.r1.directed', 'plates'), 'px.porous.items.r1.direction', [0, 0, 1])
    k = S.generate(c, fins)['constant/fvModels']
    check(re.search(r'\sd\s+\(-1000(\.0)? (\S+) \2\);', k) and re.search(r'e1\s+\(0(\.0)? 0(\.0)? 1(\.0)?\);', k), 'straight fins: open along two directions, blocked along the third')
    check(set(g) - set(plain) == {'constant/fvModels', 'constant/zonesGenerator'} and S.generate(c, S.set_value(c, m, 'px.porous.on', False)) == plain, 'switched off: the plain files again')
    outside(root / 'outside')
    every_choice(c)
    mixtures(c)
    os.environ.pop('MESHER_OPENFOAM_VERSION', None)


def outside(c):
    """The pressure outside an opening: per face, by itself where only OpenFOAM knows the density, and as before in an older setup."""
    import formulas
    m = flue(c, 10, 'buoyant', ('physics.mu', 1.81e-5))
    S.write(c, m)
    lines = formulas.apply(c, say=lambda q: None)
    t = (c / '0' / 'p_rgh').read_text()
    check(len(lines) == 2 and t.count('nonuniform') == 2 and formulas.apply(c, say=lambda q: None) == [], 'the pressure outside is put in for each face, once')
    m = S.set_value(c, m, 'initial.T', 310.0)
    check(S.bvalues(S.Ctx(c, m), next(q for q in S.Ctx(c, m).patches if q['name'] == 'zmax'))['T'] == 310.0, 'outside it is as warm as at the start until somebody says otherwise')
    old = json.loads(json.dumps(m))
    old['version'] = 1
    for b in old['boundaries'].values():
        b.pop('outside', None), b.pop('T', None), b.pop('T0', None)
    (c / S.SETUP_FILE).write_text(json.dumps(old))
    new = S.load(c)
    check(new['boundaries']['zmax']['outside'] == 'same' and new['boundaries']['zmax']['T'] == 288.15 and 'prghPressure' in S.generate(c, new)['0/p_rgh'], 'a setup saved before keeps its pressure and temperature')
    check(any('neglects the weight' in p['message'] for p in S.problems(c, new)) and not any('neglects the weight' in p['message'] for p in S.problems(c, m)), 'and it is said')
    liquid = S.set_value(c, S.set_value(c, m, 'px.buoyant.law', 'material'), 'px.properties.material', 'liquid')
    g = S.generate(c, liquid)['0/p_rgh']
    check('totalPressure;' in g and 'prgh' not in g.split('boundaryField')[1] and not B.X.prerun(c, liquid), 'a liquid of OpenFOAM: p_rgh held at one value')
    m['extras'] = [{'id': 'x1', 'vary': 'boundaries.zmin.p0', 'time': {'kind': 'table', 'rows': '0 101325\n1 101330'}}]
    g = S.generate(c, m)
    check('prghUniformTotalPressure' in g['0/p_rgh'] and 'uniformTotalPressure' not in g['0/p'], 'a total pressure over time goes to the pressure the solver uses')
    m['extras'] = [{'id': 'x1', 'table': 'fvPatchField', 'name': 'entrainmentPressure', 'field': 'p_rgh', 'patch': 'zmax', 'values': {'p0': '0'}}]
    check(re.search(r'p0\s+uniform 0;', S.generate(c, m)['0/p_rgh']) is not None, 'a number for a value per face gets the word uniform')


def every_choice(c):
    """Every entry of every list, every switch and every addition of these modules: the form is drawn, the files are written."""
    ends = roles(xmin='velocityInlet', xmax='pressureOutlet', ymin='wall', ymax='wall', zmin='wall', zmax='wall')
    done = 0
    for v in ('14', '13'):
        os.environ['MESHER_OPENFOAM_VERSION'] = v
        for flow, turb, additions in (('buoyant', 'laminar', 'radiation porous scalars viscousheat wallheat'), ('species', 'kOmegaSST', 'radiation porous scalars'), ('species', 'laminar', 'radiation'),
                                      ('flame', 'kEpsilon', 'porous scalars'), ('compressible', 'kOmegaSST', 'properties radiation porous scalars wallheat viscousheat'), ('incompressible', 'laminar', 'porous scalars')):
            m = B.model(c, ('physics.flow', flow), ('physics.turbulence', turb), *ends)
            for a in additions.split():
                m = S.set_value(c, m, 'px.%s.on' % a, True)
            for name, key, kinds in (('species', 'gases', ['CH4', 'own']), ('species', 'reactions', ['H2', 'typed']), ('species', 'zones', ['zone']), ('scalars', 'items', ['tracer']),
                                     ('porous', 'items', ['porous', 'fan', 'disk'] + (['heat', 'limitT', 'fixedT'] if flow not in ('incompressible', 'flame') else []))):
                if name == flow or name in additions.split():
                    for k in kinds:
                        m = S.px.row_edit(c, m, name, key, 'add', kind=k)
            queue, seen = [m], set()
            while queue:
                here = queue.pop()
                form = S.form(c, here)
                if not any(p['level'] == 'error' for p in S.problems(c, here)):       # (a choice that lacks something is said to, not written)
                    S.generate(c, here)
                done += 1
                fields = [x for sec in form['sections'] for x in sec['fields']] + [x for b in form['boundaries'] for x in b['fields']]
                for x in fields:
                    path = str(x.get('path') or x.get('key') or '')
                    own = path.startswith('px.') or (path.startswith('boundaries.') and x.get('label') in ('Thermal condition',) or '.scalar_' in path)
                    if not own or x['type'] not in ('choice', 'bool') or path.endswith('.on') and path.count('.') == 2:
                        continue
                    for value in ([o[0] for o in x['options']] if x['type'] == 'choice' else [True, False]):
                        what = (path.split('.')[-1] if path.startswith('bound') or 'shape' in path else path, value)       # (once for all patches, and for all places)
                        if what not in seen and value != x['value']:
                            seen.add(what)
                            queue.append(S.set_value(c, here, path, value))
    check(done > 300, 'every choice of these set-ups is drawn and written (%d set-ups, OpenFOAM 14 and 13)' % done)


def mixtures(c):
    from physics import _thermo, flame, species
    W = {n: _thermo.GASES[n]['W'] for n in ('N2', 'O2', 'CH4', 'CO2', 'H2O')}
    y = species.parse_mix('CH4 0.1, air 0.9', W, 'mole', 'N2')
    check(near(y['CH4'], 0.1 * 16.043 / (1.6043 + 0.9 * 28.85), 0.5) and near(sum(y.values()), 1, 1e-6), 'shares by moles become shares by mass')
    check(near(species.parse_mix('O2 0.2', W, 'mass', 'N2')['N2'], 0.8, 1e-6), 'the main species fills up to 1')
    for text in ('CH4', 'CH4 a', 'XY 1', 'CH4 0.1 0.2'):
        try:
            species.parse_mix(text + ', O2 1', W)
            check(False, 'a mixture that cannot be read: %s' % text)
        except ValueError:
            pass
    names, off = species.balance('CH4 + 2O2 = CO2 + 2H2O', W)
    check(names == ['CH4', 'O2', 'CO2', 'H2O'] and off < 1e-3 and species.balance('CH4 + O2 = CO2 + 2H2O', W)[1] > 0.1, 'the mass balance of a typed reaction')
    for what, eq, *_ in species.REACTIONS.values():
        check(species.balance(eq, {n: g['W'] for n, g in _thermo.GASES.items()})[1] < 1e-3, '%s: %s' % (what, eq))
    u, b, afr = flame.mixture(dict(flame.defaults(None), fuel='CH4', Phi=1.0))
    T = flame.burnt_temperature(u, b, 300.0)
    check(near(afr, 17.2, 1) and 2280 < T < 2380, 'methane and air: %.2f kg air per kg fuel, burnt at %.0f K (nothing broken up: 2330)' % (afr, T))
    os.environ['MESHER_OPENFOAM_VERSION'] = '14'
    m = B.model(c, ('physics.flow', 'species'), ('px.species.chemistry', 'list'))
    m = S.px.row_edit(c, m, 'species', 'reactions', 'add', kind='CH4')
    said = [p['message'] for p in S.problems(c, m)]
    have = {g['name']: r for r, g in S.px.rows(S.Ctx(c, m), 'species', 'gases')}
    check({'CO2', 'H2O'} <= set(have) and not any('not in the species list' in x for x in said), 'a reaction of the list brings the species it needs')
    for r in ('CO2', 'H2O'):
        m = S.px.row_edit(c, m, 'species', 'gases', 'remove', row=have[r])
    said = [p['message'] for p in S.problems(c, m)]
    check(any('CO2, H2O is not in the species list' in x for x in said) and any('there is no ignition source' in x for x in said), 'species a reaction lacks, and a mixture that nothing lights, are pointed out')


def main():
    args = sys.argv[1:]
    root = Path(tempfile.mkdtemp(prefix='physics_heat_'))
    try:
        if '--run' not in args:
            written(root)
        else:
            versions = [a for a in args if a in ('13', '14')] or ['14', '13']
            names = [a for a in args if a in CASES] or list(CASES)
            keep = '--keep' in args
            for v in versions:                                    # (the version is an environment variable: one after the other)
                os.environ['MESHER_OPENFOAM_VERSION'] = v
                got = B.together([(n, (lambda n=n: CASES[n](root / v / n, v))) for n in names])
                for n, rows in got.items():
                    for ok, what in ([(False, repr(rows))] if isinstance(rows, Exception) else rows):
                        check(ok, 'OpenFOAM %s, %s: %s' % (v, n, what))
            if keep:
                print('kept in %s' % root)
                return
    finally:
        if '--keep' not in args:
            shutil.rmtree(root, ignore_errors=True)
    print('%d failure%s' % (len(FAIL), '' if len(FAIL) == 1 else 's'))
    return 1 if FAIL else 0


if __name__ == '__main__':
    sys.exit(main())
