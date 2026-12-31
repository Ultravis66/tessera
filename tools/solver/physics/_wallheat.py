# SPDX-License-Identifier: GPL-3.0-or-later
"""Heat at the walls of a fluid with energy: a given heat flux or power, the exchange with the surroundings through layers
of a wall, radiation. setup.py asks fields() for the inputs of a wall and condition() for its temperature; the module
wallheat.py beside this file records the heat."""

OPTIONS = [['flux', 'Specified heat flux'], ['power', 'Specified total heat flow'], ['convection', 'External convection and radiation']]


def offered(ctx):
    return ctx.compressible and not ctx.density_based


def fields(F):  # noqa: N803
    """The inputs behind 'Heat' (F: setup.F)."""
    of = lambda kind: (lambda b: b.get('thermal') == kind)                      # noqa: E731
    return [
        F('q', 'Heat flux into the fluid', 'number', 100.0, 'W/m2', 'Per unit wall area; negative cools the fluid. Sunlight at noon: up to 1000; an electric '
          'floor heating: 100.', when=of('flux')),
        F('Q', 'Heat flow into the fluid', 'number', 1.0, 'W', 'Over the whole wall, uniformly distributed by area; negative cools the fluid.', when=of('power')),
        F('h', 'External heat transfer coefficient', 'number', 10.0, 'W/(m2 K)', 'Between the outer surface and the ambient. Still air: 5 to 10; wind: 20 to 50; '
          'flowing water: 500 to 5000.', when=of('convection'), min=0),
        F('Ta', 'Ambient temperature', 'number', 293.15, 'K', 'Free-stream temperature far from the outer surface.', when=of('convection'), min=0),
        F('layers', 'Wall layers (thermal resistance)', 'text', '', None, 'From the fluid outwards, each as thickness (m) and thermal conductivity (W/(m K)), separated by semicolons: '
          '"0.002 16; 0.05 0.04" is 2 mm of steel and 5 cm of insulation. Empty: no wall resistance.', when=of('convection')),
        F('emissivityOut', 'External emissivity', 'number', 0.0, '-', 'For radiation from the outer surface to the ambient temperature: 0 none, '
          '0.9 paint or oxidised metal, 0.05 polished metal.', when=of('convection'), min=0),
    ]


def layers(text):
    """([thickness], [conductivity]) from 'thickness conductivity; ...'."""
    t, k = [], []
    for part in str(text or '').replace('\n', ';').split(';'):
        if part.strip():
            n = [float(x) for x in part.replace(',', ' ').split()]
            if len(n) != 2 or min(n) <= 0:
                raise ValueError('a layer is defined by two positive numbers, thickness and conductivity: %s' % part.strip())
            t.append(n[0])
            k.append(n[1])
    return t, k


def condition(ctx, b, start):
    """The temperature of a wall with one of these, or with radiation; None: setup.py's own."""
    import setup as S
    if b.get('motion') == 'slip' and b.get('thermal') not in ('flux', 'power', 'convection'):
        return None
    kind, qr = b.get('thermal', 'adiabatic'), getattr(ctx, 'radiation', None)
    if not offered(ctx) or kind == 'temperature' or (kind == 'adiabatic' and not qr):
        return None
    out = {'type': 'externalTemperature'}
    if kind == 'flux':
        out['q'] = 'constant ' + S.num(float(b.get('q', 0)))
    elif kind == 'power':
        out['Q'] = 'constant ' + S.num(float(b.get('Q', 0)))
    elif kind == 'convection':
        try:
            t, k = layers(b.get('layers'))
        except ValueError:
            t, k = [], []
        h = float(b.get('h', 10.0))
        if int(S.openfoam_version()) >= 14:
            out['h'] = 'uniform ' + S.num(h) if not t else {'type': 'externalWallLayersHeatTransferCoefficient', 'h': h, 'thicknessLayers': S.vec(t), 'kappaLayers': S.vec(k)}
        else:
            out['h'] = 'constant ' + S.num(h)
            if t:
                out.update(thicknessLayers=S.vec(t), kappaLayers=S.vec(k))
        out['Ta'] = 'constant ' + S.num(float(b.get('Ta', 293.15)))
        if float(b.get('emissivityOut', 0) or 0) > 0:
            out['emissivity'] = float(b['emissivityOut'])
    else:
        out['q'] = 'constant 0'             # no heat through the wall: what it takes up by radiation it gives to the fluid
    if qr:
        out.update(qr='qr', qrRelaxation=radiation_share(ctx))
    out['value'] = S.uniform(start)
    return out


def radiation_share(ctx):
    """How much of a change of the radiation a wall takes up per step. The wall gets it as it was a step ago: a warmer wall then
    sends out 4 e s T^3 more per kelvin while conduction into the first cell takes only kappa / d. Where the first is the larger
    the temperature swings up (a room of 2 m, cells of 10 cm: 12 times; it ran away with a share of 0.5). Below
    2 / (1 + ratio) it settles; half of that is taken, with the conduction of the gas at rest and the mean cell."""
    import setup as S
    most = 0.5 if ctx.steady else 1.0
    n = S.mesh_cells(ctx.case)
    k = ctx.mu * ctx.Cp / ctx.Pr if ctx.Pr > 0 else 0
    if not n or k <= 0:
        return min(most, 0.1)
    T = max([float(ctx.m['initial']['T'])] + [float(b.get('T', 0)) for b in (S.bvalues(ctx, p) for p in ctx.patches) if b.get('role') == 'wall' and b.get('thermal') == 'temperature'])
    size = sorted(S.domain_size(ctx))
    flat = any(p['type'] in ('empty', 'wedge') for p in ctx.patches)
    cell = (size[1] * size[2] / n) ** 0.5 if flat else (size[0] * size[1] * size[2] / n) ** (1 / 3.0)
    ratio = 4 * 5.67e-8 * T ** 3 * (cell / 2) / k
    share = min(most, max(1 / (1 + ratio), 0.01))
    # (radiation worked out every n-th step is taken up n times over)
    return float('%.2g' % (1 - (1 - share) ** (1.0 / getattr(ctx, 'radiation_every', 1)))) if share < 1 else 1.0


def problems(ctx, add):
    import setup as S
    if not offered(ctx):
        return
    given = []
    for p in ctx.patches:
        b = S.bvalues(ctx, p)
        if b.get('role') != 'wall':
            continue
        given.append(b.get('thermal'))
        if b.get('thermal') == 'convection':
            try:
                layers(b.get('layers'))
            except ValueError as e:
                add('error', 'boundaries.%s.layers' % p['name'], '%s: %s' % (p['name'], e))
            if float(b.get('h', 0)) <= 0:
                add('error', 'boundaries.%s.h' % p['name'], '%s: the heat transfer coefficient must be above zero (for zero heat flow choose adiabatic)' % p['name'])
            if float(b.get('Ta', 0)) <= 0:
                add('error', 'boundaries.%s.Ta' % p['name'], '%s: the ambient temperature is absolute: it must be above 0 K' % p['name'])
    heated = [k for k in given if k in ('flux', 'power')]
    holds = any(k in ('temperature', 'convection') for k in given) or ctx.cht or any(ctx.role(p) in ctx.open_roles for p in ctx.patches)
    if heated and not holds and ctx.iterating:
        add('warning', 'boundaries', 'heat enters through a wall and cannot leave (no wall at a specified temperature, no outlet): no steady state exists and the temperature rises indefinitely'
                                     '')
