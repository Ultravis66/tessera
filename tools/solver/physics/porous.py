# SPDX-License-Identifier: GPL-3.0-or-later
"""Porous blocks and sources in part of the fluid: resistance (Darcy and Forchheimer), heat conducted by their solid, heat, force, a fan, a rotor disk by its
power and thrust coefficients, limits and fixed values of the temperature. A list; each entry has its place (_zones.py)."""
import math

import setup as S
from physics import _zones

ADDITION = ('porous', 'Porous media, heat sources and fans',
            'Fluid regions with a flow resistance (filter, packed bed, radiator core), a heat source, a momentum source, a fan or an actuator disk.')
KINDS = {'porous': 'Porous medium (flow resistance)', 'heat': 'Heat source', 'force': 'Momentum source (body force)', 'fan': 'Fan (pressure rise)',
         'disk': 'Actuator disk (Cp, Ct)', 'limitT': 'Temperature limits', 'fixedT': 'Fixed temperature'}
ENERGY = ('heat', 'limitT', 'fixedT')


def defaults(model):
    return {'on': False, 'items': {}}


def fits(ctx):
    return _zones.one_fluid(ctx)


def new_row(ctx, key, kind):
    if kind not in KINDS:
        raise S.SetupError('no such region: %s' % kind)
    v = dict(_zones.defaults('cylinder' if kind in ('fan', 'disk') else 'all' if kind == 'limitT' else 'box'), kind=kind,
             name={'porous': 'porous', 'heat': 'heater', 'force': 'force', 'fan': 'fan', 'disk': 'disk', 'limitT': 'limits', 'fixedT': 'hot spot'}[kind])
    if kind in ('fan', 'disk'):
        v.update(point2=[0.01, 0.0, 0.0], radius=0.05)
    v.update({
        'porous': dict(given='coefficients', d=1.0e7, f=0.0, v1=0.5, dp1=20.0, v2=1.0, dp2=60.0, thickness=0.05, directed='no', direction=[1.0, 0.0, 0.0], across=1000.0, speed=1.0, conducts='no', kappa=[10.0, 10.0, 10.0]),
        'heat': dict(per='total', Q=100.0, q=1.0e5), 'force': dict(per='total', F=[1.0, 0.0, 0.0]), 'fan': dict(dp=50.0, direction=[1.0, 0.0, 0.0]),
        'disk': dict(Cp=0.324, Ct=0.36, direction=[1.0, 0.0, 0.0], upstream=[-0.1, 0.0, 0.0]),
        'limitT': dict(Tmin=250.0, Tmax=3000.0), 'fixedT': dict(T=500.0)}[kind])
    return v


def items(ctx):
    base = {}
    out = []
    for row, v in S.px.rows(ctx, 'porous', 'items'):
        if v.get('kind') in KINDS:
            base = base if base.get('kind') == v['kind'] else new_row(ctx, 'items', v['kind'])
            out.append((row, S.merge(base, v)))
    return out


def resistance(ctx, v):
    """(d in 1/m2, f in 1/m) of dp/L = mu d u + rho f u^2/2, from the coefficients or two measured points."""
    if v['given'] != 'measured':
        return float(v['d']), float(v['f'])
    u1, p1, u2, p2, L = (float(v[k]) for k in ('v1', 'dp1', 'v2', 'dp2', 'thickness'))
    det = u1 * u2 * u2 - u2 * u1 * u1
    if L <= 0 or abs(det) < 1e-300:
        raise ValueError('two different velocities above zero and a thickness are required')
    a, b = (p1 * u2 * u2 - p2 * u1 * u1) / det, (u1 * p2 - u2 * p1) / det
    return a / (L * ctx.mu), 2 * b / (L * ctx.rho)


def coordinate_axes(direction):
    e1 = S.unit(direction)
    other = [0.0, 0.0, 1.0] if abs(e1[2]) < 0.9 else [1.0, 0.0, 0.0]
    d = sum(a * b for a, b in zip(e1, other))
    return e1, S.unit([o - d * a for a, o in zip(e1, other)])


def fv_models(ctx):
    out = {}
    scale = 1.0 if ctx.pascal else 1.0 / ctx.rho                     # the momentum equation of a fluid without energy is divided by the density
    for row, v in items(ctx):
        kind, name = v['kind'], '%s_%s' % (v['kind'], row)
        if kind in ('limitT', 'fixedT') or (kind == 'heat' and not ctx.compressible):
            continue
        zone = _zones.zone(ctx, name, v)
        if kind == 'porous':
            if zone == 'all':
                ctx.__dict__.setdefault('made_zones', {})[name] = _zones.shape(v)            # (the resistance wants a zone by name)
                zone = name
            try:
                d, f = resistance(ctx, v)
            except ValueError:
                d, f = 0.0, 0.0
            many = -float(v['across']) if v['directed'] != 'no' else 1.0                    # negative: a multiple of the largest
            across = lambda x: (x * many if many > 0 else many) if x else 0.0               # noqa: E731
            along = lambda x: [across(x), x, x] if v['directed'] == 'plates' else [x, across(x), across(x)]    # noqa: E731
            e1, e3 = coordinate_axes(v['direction']) if v['directed'] != 'no' else ([1.0, 0.0, 0.0], [0.0, 0.0, 1.0])
            own = 'porosityForce' if int(S.openfoam_version()) >= 14 else 'porosityForceCoeffs'
            out[name] = {'type': 'porosityForce', own: {
                'type': 'DarcyForchheimer', 'cellZone': zone, 'd': S.vec(along(d)), 'f': S.vec(along(f)),
                'coordinateSystem': {'type': 'cartesian', 'origin': '(0 0 0)', 'coordinateRotation': {'type': 'axesRotation', 'e1': S.vec(e1), 'e3': S.vec(e3)}}}}
        elif kind == 'heat':
            out[name] = {'type': 'heatSource', 'cellZone': zone, **({'Q': float(v['Q'])} if v['per'] == 'total' else {'q': float(v['q'])})}
        elif kind in ('force', 'fan'):
            F = [float(x) for x in v['F']] if kind == 'force' else [float(v['dp']) * _zones.area(v) * _zones.share(ctx, v) * x for x in S.unit(v['direction'])]
            per = 'absolute' if kind == 'fan' or v['per'] == 'total' else 'specific'
            out[name] = {'type': 'semiImplicitSource', 'cellZone': zone, 'volumeMode': per,
                         'sources': {'U': {'explicit': S.vec([scale * x for x in F]), 'implicit': 0}}}
        else:
            out[name] = {'type': 'actuationDisk', 'cellZone': zone, 'diskDir': S.vec(S.unit(v['direction'])), 'Cp': float(v['Cp']), 'Ct': float(v['Ct']),
                         'diskArea': _zones.area(v) * _zones.share(ctx, v), 'upstreamPoint': S.vec(v['upstream'])}
    return out


def conducting(ctx):
    """The porous regions whose solid conducts heat: [(name, values)]."""
    return [('porous_' + row, v) for row, v in items(ctx) if v['kind'] == 'porous' and v['conducts'] == 'yes'] if ctx.compressible else []


def addons(ctx):
    return ['libporousConduction.so'] if conducting(ctx) else []


def conduction(ctx):
    """constant/thermophysicalTransport with the conductivity of the solid in each region (tools/solver/openfoam/porousConduction)."""
    out = {}
    for name, v in conducting(ctx):
        zone = _zones.zone(ctx, name, v)
        if zone == 'all':
            ctx.__dict__.setdefault('made_zones', {})[name] = _zones.shape(v)
            zone = name
        x, y, z = (float(k) for k in v['kappa'])
        out[name] = {'cellZone': zone, 'kappa': '(%s 0 0 %s 0 %s)' % (S.num(x), S.num(y), S.num(z))}
    kind = 'laminar' if not ctx.turbulent else 'LES' if ctx.turb['kind'] == 'LES' else 'RAS'
    return {kind: {'model': 'porousFourier' if kind == 'laminar' else 'porousEddyDiffusivity'}, 'solidMatrix': out}


def fv_constraints(ctx):
    out = {}
    if ctx.compressible:
        for row, v in items(ctx):
            name = '%s_%s' % (v['kind'], row)
            if v['kind'] == 'limitT':
                out[name] = {'type': 'limitTemperature', 'cellZone': _zones.zone(ctx, name, v), 'min': float(v['Tmin']), 'max': float(v['Tmax'])}
            elif v['kind'] == 'fixedT':
                out[name] = {'type': 'fixedTemperature', 'cellZone': _zones.zone(ctx, name, v), 'mode': 'uniform', 'temperature': 'constant ' + S.num(float(v['T']))}
    return out


def files(ctx, files):
    fv_models(ctx), fv_constraints(ctx)                              # (enter their zones)
    if conducting(ctx) and 'constant/thermophysicalTransport' not in files:
        files['constant/thermophysicalTransport'] = S.foam_file('dictionary', 'constant', 'thermophysicalTransport', conduction(ctx))
    _zones.write(ctx, files)


def sections(ctx, sections):
    fields = []
    for row, v in items(ctx):
        path = 'px.porous.items.' + row
        f = lambda key, label, type, **kw: S._field('%s.%s' % (path, key), label, type, v[key], **kw)      # noqa: E731, B023
        kind = v['kind']
        fields += [S.px.row_head(S._field, 'porous', 'items', row, KINDS[kind]), f('name', 'Name', 'text', help='For reference only; the case files number the regions.')]
        fields += _zones.fields(ctx, path, v) if kind not in ('fan', 'disk') else _zones.fields(ctx, path, dict(v, shape='cylinder'))[1:]
        if kind == 'porous':
            fields.append(f('given', 'Resistance specified by', 'choice', options=[['coefficients', 'Darcy-Forchheimer coefficients'], ['measured', 'Pressure drop at two velocities']],
                            help='Pressure drop over a length L at the superficial velocity u: dp = L (viscosity x D x u + density x F x u^2/2).'))
            if v['given'] == 'measured':
                fields += [f('thickness', 'Thickness', 'number', unit='m', min=0, help='Of the sample for which the pressure drops were measured.'),
                           f('v1', 'Lower velocity', 'number', unit='m/s', min=0, help='Superficial velocity (over the full cross-section, not in the pores).'), f('dp1', 'Pressure drop at the lower velocity', 'number', unit='Pa', min=0, help='Measured at the lower velocity.'),
                           f('v2', 'Higher velocity', 'number', unit='m/s', min=0, help='Superficial velocity (over the full cross-section, not in the pores).'), f('dp2', 'Pressure drop at the higher velocity', 'number', unit='Pa', min=0, help='Measured at the higher velocity.')]
            else:
                fields += [f('d', 'Darcy coefficient D', 'number', unit='1/m2', min=0, help='Viscous resistance, 1/permeability: the term linear in velocity. Coarse foam 1e7, sand 1e10.'),
                           f('f', 'Forchheimer coefficient F', 'number', unit='1/m', min=0, help='Inertial resistance: the term quadratic in velocity. Perforated plate: loss coefficient over thickness.')]
            fields.append(f('directed', 'Anisotropic resistance', 'choice', options=[['no', 'No: isotropic'], ['yes', 'One open direction (honeycomb, tubes)'], ['plates', 'One blocked direction (straight fins, parallel plates)']],
                            help='Honeycomb: the coefficients apply along the direction below and are multiplied by a factor across it. Fins: they apply along the fins, lengthwise and in height, and are multiplied by the factor from fin to fin.'))
            if v['directed'] == 'yes':
                fields += [f('direction', 'Principal direction', 'vector', help='Direction of the channels; need not be normalised.'),
                           f('across', 'Transverse resistance multiplier', 'number', min=1, help='1000 practically blocks transverse flow.')]
            elif v['directed'] == 'plates':
                fields += [f('direction', 'Blocked direction', 'vector', help='From one fin to the next: normal to the plates; need not be normalised.'),
                           f('across', 'Resistance multiplier in the blocked direction', 'number', min=1, help='1000 practically blocks the flow through the plates.')]
            if ctx.compressible:
                fields.append(f('conducts', 'Solid conducts heat', 'choice', options=[['no', 'No'], ['yes', 'Yes (metal fins, foam, packed bed)']],
                                help='The solid in the region carries heat, also into a wall or a solid region it touches. The solid and the fluid have one temperature. For steady runs: the heat stored in the solid is left out.'))
                if v['conducts'] == 'yes':
                    fields.append(f('kappa', 'Conductivity of the solid', 'vector', unit='W/(m K)',
                                    help='Along x, y and z, for the region as a whole: the conductivity of the material times its share of the volume. Straight copper fins that fill 40 %: 160 along the fins, about 0 across them. It comes on top of the fluid.'))
            try:
                d, k = resistance(ctx, v)
                u, L = float(v['speed']), float(v['thickness'])
                fields += [f('speed', 'Check: pressure drop at velocity', 'number', unit='m/s', min=0, help='Used only for the check below; the velocity in the run is solved for.')]
                if v['given'] != 'measured':
                    fields.append(f('thickness', 'Check: thickness', 'number', unit='m', min=0, help='Used only for the check below.'))
                fields.append(S._field(None, 'Pressure drop', 'info', '%.4g Pa (D = %.4g 1/m2, F = %.4g 1/m)' % (L * (ctx.mu * d * u + 0.5 * ctx.rho * k * u * u), d, k)))
            except ValueError:
                pass
        elif kind == 'heat':
            fields.append(f('per', 'Specified as', 'choice', options=[['total', 'Total power'], ['volume', 'Power per volume']], help='W, or W/m3.'))
            fields.append(f('Q', 'Power', 'number', unit='W', help='Negative for cooling. Distributed uniformly over the volume.') if v['per'] == 'total' else
                          f('q', 'Power per volume', 'number', unit='W/m3', help='Negative for cooling.'))
        elif kind == 'force':
            fields.append(f('per', 'Specified as', 'choice', options=[['total', 'Total force'], ['volume', 'Force per volume']], help='N, or N/m3.'))
            fields.append(f('F', 'Force', 'vector', unit='N' if v['per'] == 'total' else 'N/m3', help='On the fluid, x y z.'))
        elif kind == 'fan':
            fields += [f('dp', 'Pressure rise', 'number', unit='Pa', help='Over the thickness of the disk. Desk fan 5, duct fan 50 to 500.'),
                       f('direction', 'Flow direction', 'vector', help='Normally along the disk axis; need not be normalised.')]
        elif kind == 'disk':
            fields += [f('Ct', 'Thrust coefficient', 'number', min=0, help='Thrust / (density x velocity^2 x area / 2). Wind turbine: 0.7 to 0.9.'),
                       f('Cp', 'Power coefficient', 'number', min=0, help='Power / (density x velocity^3 x area / 2), below the thrust coefficient and below 0.593. The axial induction factor is 1 - Cp/Ct.'),
                       f('direction', 'Flow direction', 'vector', help='Through the disk; the disk decelerates the flow in this direction. If reversed, it accelerates the flow.'),
                       f('upstream', 'Upstream reference point', 'vector', unit='m', help='Location where the free-stream velocity is sampled: inside the mesh, several diameters upstream of the disk.')]
            a = 1 - float(v['Cp']) / float(v['Ct']) if float(v['Ct']) > 0 else 0.0
            fields.append(S._field(None, 'Thrust', 'info', '%.4g x density x area x velocity^2 / 2 (induction factor %.3g)' % (4 * a * (1 - a), a)))
        if kind in ('fan', 'disk') and _zones.share(ctx, v) < 1:
            fields.append(S._field(None, 'Disk fraction in the mesh', 'info', '%.4g %% of the disk (sector, half or 2D model): the thrust is scaled accordingly' % (100 * _zones.share(ctx, v))))
        if kind == 'limitT':
            fields += [f('Tmin', 'Minimum temperature', 'number', unit='K', min=0, help='Lower cell values are clipped to this temperature.'), f('Tmax', 'Maximum temperature', 'number', unit='K', min=0, help='Higher cell values are clipped to this temperature.')]
        elif kind == 'fixedT':
            fields.append(f('T', 'Temperature', 'number', unit='K', min=0, help='Applied to every cell of the region at all times.'))
    kinds = [[k, KINDS[k]] for k in KINDS if ctx.compressible or k not in ENERGY]
    fields.append(S.px.list_fields(S._field, 'porous', 'items', 'Add region', kinds, help='Each region has its own location and settings.'))
    S.insert_section(sections, 'fluid', {'id': 'porous', 'title': 'Porous media and sources', 'fields': fields})


def problems(ctx, roles, add):
    have = items(ctx)
    if not have:
        add('warning', 'px.porous.on', 'porous media and sources are enabled but none is defined')
    for row, v in have:
        path, what, kind = 'px.porous.items.' + row, v.get('name') or KINDS[v['kind']], v['kind']
        _zones.problems(ctx, v if kind not in ('fan', 'disk') else dict(v, shape='cylinder'), path, what, add)
        if kind in ENERGY and not ctx.compressible:
            add('warning', path + '.name', '%s: this flow has no energy equation: ignored' % what)
        if kind == 'porous':
            try:
                d, f = resistance(ctx, v)
                if min(d, f) < 0:
                    add('warning', path + '.dp2', '%s: the two pressure drops give a negative coefficient (D = %.3g, F = %.3g): the pressure drop should increase at least linearly and at most quadratically with velocity' % (what, d, f))
            except ValueError as e:
                add('error', path + '.v2', '%s: %s' % (what, e))
        if kind == 'porous' and v['conducts'] == 'yes':
            if not ctx.compressible:
                add('warning', path + '.name', '%s: this flow has no energy equation: the conductivity of the solid is ignored' % what)
            elif min(float(k) for k in v['kappa']) < 0:
                add('error', path + '.kappa', '%s: a conductivity cannot be negative' % what)
            elif not ctx.steady:
                add('warning', path + '.conducts', '%s: the heat stored in the solid is left out, so the block warms up faster than the real one; the final state is right' % what)
        if kind in ('fan', 'disk') or (kind == 'porous' and v['directed'] != 'no'):
            if S.mag(v['direction']) == 0:
                add('error', path + '.direction', '%s: the direction has zero length' % what)
        if kind == 'disk':
            cp, ct = float(v['Cp']), float(v['Ct'])
            if min(cp, ct) <= 0 or cp >= ct:
                add('error', path + '.Cp', '%s: both coefficients must be above zero, with the power coefficient below the thrust coefficient' % what)
            elif abs(4 * (1 - cp / ct) * cp / ct - ct) > 0.05 * ct:
                add('warning', path + '.Ct', '%s: OpenFOAM calculates the thrust coefficient from Cp/Ct only, 4 a (1 - a) with a = 1 - Cp/Ct: here %.3g instead of the specified %.3g' % (what, 4 * (1 - cp / ct) * cp / ct, ct))
        if kind == 'limitT' and not 0 <= float(v['Tmin']) < float(v['Tmax']):
            add('error', path + '.Tmax', '%s: the maximum temperature must exceed the minimum' % what)
