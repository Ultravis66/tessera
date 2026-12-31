# SPDX-License-Identifier: GPL-3.0-or-later
"""Regions of the mesh given by a shape (box, ball, cylinder, everything) or by a cell zone it has, for the modules beside
this file: heat sources, porous blocks, sparks, start values.

The shapes become cell zones when OpenFOAM reads the mesh (constant/zonesGenerator, OpenFOAM 13 and 14): the mesh files
stay as they are, and every model names the zone."""
import math

import setup as S

ONE_FLUID = ('incompressible', 'compressible', 'buoyant', 'species', 'flame')      # the flows these additions go with
FAR = 1e6


def one_fluid(ctx):
    return ctx.m['physics'].get('flow') in ONE_FLUID


def with_energy(ctx):
    return one_fluid(ctx) and ctx.compressible and ctx.m['physics'].get('flow') != 'flame'       # (XiFluid has two gases, not one energy)


def defaults(shape='box'):
    return {'shape': shape, 'min': [0.0, 0.0, 0.0], 'max': [0.1, 0.1, 0.1], 'centre': [0.0, 0.0, 0.0], 'radius': 0.01,
            'point1': [0.0, 0.0, 0.0], 'point2': [0.0, 0.0, 0.1]}


def fields(ctx, path, v, all_=True):
    """The inputs that say where."""
    f = lambda key, label, type, **kw: S._field('%s.%s' % (path, key), label, type, v[key], **kw)       # noqa: E731
    options = ([['all', 'Entire domain']] if all_ else []) + [['box', 'Box'], ['sphere', 'Sphere'], ['cylinder', 'Cylinder']] \
        + [['zone_' + z, 'Cell zone ' + z] for z in ctx.zones]
    if v['shape'] not in [o[0] for o in options]:
        options.append([v['shape'], v['shape'] + ' (not in this mesh)'])
    out = [f('shape', 'Location', 'choice', options=options, help='Cells whose centre lies inside the shape, or an existing cell zone of the mesh.')]
    if v['shape'] == 'box':
        out += [f('min', 'Minimum corner', 'vector', unit='m', help='The corner with the smallest x, y and z.'),
                f('max', 'Maximum corner', 'vector', unit='m', help='The corner with the largest x, y and z.')]
    elif v['shape'] == 'sphere':
        out += [f('centre', 'Centre', 'vector', unit='m', help='Centre of the sphere.'),
                f('radius', 'Radius', 'number', unit='m', min=0, help='At least two cells; otherwise the shape may contain no cell centre.')]
    elif v['shape'] == 'cylinder':
        out += [f('point1', 'Axis start point', 'vector', unit='m', help='Centre of the first end face.'),
                f('point2', 'Axis end point', 'vector', unit='m', help='Centre of the second end face. For a disk: offset by the disk thickness, at least two cells.'),
                f('radius', 'Radius', 'number', unit='m', min=0, help='Radius of the cylinder.')]
    return out


def shape(v):
    """The generator OpenFOAM makes the zone with (None: a zone of the mesh)."""
    kind = v['shape']
    if kind == 'all':
        return {'type': 'box', 'zoneType': 'cell', 'min': S.vec([-FAR] * 3), 'max': S.vec([FAR] * 3)}
    if kind == 'box':
        return {'type': 'box', 'zoneType': 'cell', 'min': S.vec(v['min']), 'max': S.vec(v['max'])}
    if kind == 'sphere':
        return {'type': 'sphere', 'zoneType': 'cell', 'centre': S.vec(v['centre']), 'radius': float(v['radius'])}
    if kind == 'cylinder':
        return {'type': 'cylinder', 'zoneType': 'cell', 'point1': S.vec(v['point1']), 'point2': S.vec(v['point2']), 'radius': float(v['radius'])}
    return None


def zone(ctx, name, v):
    """The name of the zone for a place; a shape is entered in the list the case's zonesGenerator is written from."""
    if v['shape'] == 'all':
        return 'all'
    made = shape(v)
    if made is None:
        return v['shape'][len('zone_'):]
    if not hasattr(ctx, 'made_zones'):
        ctx.made_zones = {}
    ctx.made_zones[name] = made
    return name


def write(ctx, files):
    """constant/zonesGenerator, with the zones asked for so far (called by each module that makes some)."""
    if getattr(ctx, 'made_zones', None):
        files['constant/zonesGenerator'] = S.foam_file('dictionary', 'constant', 'zonesGenerator', ctx.made_zones)


def volume(v):
    """Of the shape, m3 (None: known only to the mesh)."""
    if v['shape'] == 'box':
        return math.prod(abs(float(b) - float(a)) for a, b in zip(v['min'], v['max']))
    if v['shape'] == 'sphere':
        return 4.0 / 3.0 * math.pi * float(v['radius']) ** 3
    if v['shape'] == 'cylinder':
        return area(v) * length(v)
    return None


def area(v):
    return math.pi * float(v['radius']) ** 2


def share(ctx, v):
    """The part of a disk (point1, point2, radius) that lies in the mesh, 0 to 1: a slice of a round shape, a half with a symmetry
    plane and a flat mesh hold only a part of it."""
    bounds, r = S.mesh_bounds(ctx), float(v['radius'])
    if not bounds or r <= 0 or length(v) <= 0:
        return 1.0
    lo, hi = bounds
    if any(q['type'] == 'wedge' for q in ctx.patches):
        # the slice lies about a coordinate plane through its axis: thin across, opening with the radius
        wide = [max(abs(a), abs(b)) for a, b in zip(lo, hi)]
        thin = min(range(3), key=lambda i: hi[i] - lo[i])
        along = max(range(3), key=lambda i: abs(float(v['point2'][i]) - float(v['point1'][i])))
        out = [i for i in range(3) if i not in (thin, along)]
        return min(1.0, 2 * math.atan2(wide[thin], wide[out[0]]) / (2 * math.pi)) if len(out) == 1 and wide[out[0]] > 0 else 1.0
    axis = S.unit([float(b) - float(a) for a, b in zip(v['point1'], v['point2'])])
    side = S.unit([1.0 if i == min(range(3), key=lambda k: abs(axis[k])) else 0.0 for i in range(3)])
    d = sum(a * b for a, b in zip(axis, side))
    e1 = S.unit([b - d * a for a, b in zip(axis, side)])
    e2 = [axis[1] * e1[2] - axis[2] * e1[1], axis[2] * e1[0] - axis[0] * e1[2], axis[0] * e1[1] - axis[1] * e1[0]]
    mid = [(float(a) + float(b)) / 2 for a, b in zip(v['point1'], v['point2'])]
    n = 720
    ring = [(r * math.cos(2 * math.pi * i / n), r * math.sin(2 * math.pi * i / n)) for i in range(n)]
    whole = surface(ring)
    for i in range(3):                                  # (cut by the six planes of the box round the mesh)
        for sign, at in ((1.0, lo[i]), (-1.0, hi[i])):
            inside = [sign * (mid[i] + a * e1[i] + b * e2[i] - at) for a, b in ring]
            new = []
            for k in range(len(ring)):
                p, q, dp, dq = ring[k - 1], ring[k], inside[k - 1], inside[k]
                if (dp < 0) != (dq < 0):
                    t = dp / (dp - dq)
                    new.append((p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])))
                if dq >= 0:
                    new.append(q)
            ring = new
    part = surface(ring) / whole
    return 1.0 if part > 0.999 else part


def surface(ring):
    return abs(sum(ring[k - 1][0] * ring[k][1] - ring[k][0] * ring[k - 1][1] for k in range(len(ring)))) / 2 if len(ring) > 2 else 0.0


def length(v):
    return math.sqrt(sum((float(b) - float(a)) ** 2 for a, b in zip(v['point1'], v['point2'])))


def problems(ctx, v, path, what, add):
    if v['shape'].startswith('zone_') and v['shape'][5:] not in ctx.zones:
        add('error', path + '.shape', '%s: this mesh has no cell zone %s' % (what, v['shape'][5:]))
    if v['shape'] == 'box' and any(float(a) >= float(b) for a, b in zip(v['min'], v['max'])):
        add('error', path + '.max', '%s: the maximum corner of the box must exceed the minimum corner in x, y and z' % what)
    if v['shape'] in ('sphere', 'cylinder') and float(v['radius']) <= 0:
        add('error', path + '.radius', '%s: the radius must be above zero' % what)
    if v['shape'] == 'cylinder' and length(v) <= 0:
        add('error', path + '.point2', '%s: the axis start and end points of the cylinder coincide' % what)
