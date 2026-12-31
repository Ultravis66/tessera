# SPDX-License-Identifier: GPL-3.0-or-later
"""Several bodies moved by the flow, joined by hinges and slides: OpenFOAM's rigidBodyMotion (Featherstone's method, any number
of bodies, each hanging on the world or on another body).

Only the dictionaries are made here; the form is tools/solver/physics/bodies.py. The single body of setup.py (sixDoF, with a new
mesh on the way) is another thing and stays as it is.

What a person gives is in the model's axes, everything where it is at the start. OpenFOAM wants a body's numbers relative to its
own frame, whose origin is its joint: `dictionary` does the subtraction."""
import math

# (key, label, how many ways it can move)
JOINTS = [['slide', 'Prismatic (translation along an axis)'], ['hinge', 'Hinge (rotation about an axis)'], ['slideTurn', 'Prismatic and hinge (translation along one axis, rotation about another)'],
          ['plane', 'Planar (two translations, one rotation)'], ['ball', 'Ball joint (rotation about a point)'], ['free', 'Free (6 DoF)']]
LINKS = [['spring', 'Linear spring to a fixed point'], ['damper', 'Translational damper'], ['turnSpring', 'Torsional spring about an axis'], ['turnDamper', 'Rotational damper'],
         ['force', 'External force'], ['stop', 'Soft stop (tension-only tether)']]
WORLD = 'world'
BODY = {'name': 'body', 'patches': [], 'parent': WORLD, 'joint': 'free', 'point': [0.0, 0.0, 0.0], 'axis': [0.0, 0.0, 1.0], 'turnAxis': [0.0, 1.0, 0.0],
        'density': 0.0, 'mass': 1.0, 'centre': [0.0, 0.0, 0.0], 'inertia': [1.0, 1.0, 1.0], 'products': [0.0, 0.0, 0.0], 'speed': 0.0, 'turnRate': 0.0,
        'velocity': [0.0, 0.0, 0.0], 'spin': [0.0, 0.0, 0.0], 'inner': 0.0, 'outer': 0.0}
LINK = {'kind': 'spring', 'body': '', 'anchor': [0.0, 0.0, 0.0], 'attach': [0.0, 0.0, 0.0], 'stiffness': 100.0, 'damping': 0.0, 'restLength': 0.0,
        'axis': [0.0, 0.0, 1.0], 'force': [0.0, 0.0, 0.0], 'forceTable': ''}


def _unit(a):
    n = math.sqrt(sum(float(x) ** 2 for x in a))
    return [float(x) / n for x in a] if n > 0 else [0.0, 0.0, 0.0]


def _across(n):
    """Two directions square to n and to each other: the model's own axes where n is one of them."""
    n = _unit(n)
    k = max(range(3), key=lambda i: abs(n[i]))
    a = [0.0, 0.0, 0.0]
    a[(k + 1) % 3] = 1.0
    d = sum(x * y for x, y in zip(a, n))
    a = _unit([x - d * y for x, y in zip(a, n)])
    return a, [n[1] * a[2] - n[2] * a[1], n[2] * a[0] - n[0] * a[2], n[0] * a[1] - n[1] * a[0]]


def origin(b):
    """Where the joint of a body is at the start: a body free to travel every way hangs at its centre of mass."""
    return [float(x) for x in (b['centre'] if b['joint'] in ('free', 'slide', 'plane') else b['point'])]


def order(bodies):
    """The rows with every body behind the one it hangs on (OpenFOAM wants that). A body in a ring of bodies is left out."""
    out, left = [], dict(bodies)
    names = {b['name'] for b in bodies.values()}
    while left:
        ready = [r for r, b in left.items() if b['parent'] == WORLD or b['parent'] not in names or any(x['name'] == b['parent'] for _, x in out)]
        if not ready:
            break
        for r in ready:
            out.append((r, left.pop(r)))
    return out


def joint(b, raw, vec):
    """(the joint's dictionary, its starting speeds)"""
    a, t = _unit(b['axis']), _unit(b['turnAxis'])
    axis = lambda kind, x: {'type': kind, 'axis': raw('axis            %s;' % vec(x))}                    # noqa: E731
    v, w = [float(x) for x in b['velocity']], [float(x) for x in b['spin']]
    along = lambda x, d: sum(p * q for p, q in zip(x, d))                                               # noqa: E731
    k = b['joint']
    if k == 'slide':
        return axis('Pa', a), [float(b['speed'])]
    if k == 'hinge':
        return axis('Ra', a), [float(b['turnRate'])]
    if k == 'ball':
        return {'type': 'Rs'}, w
    if k == 'free':
        return {'type': 'floating'}, v + w
    parts = [('Pa', a), ('Ra', t)] if k == 'slideTurn' else [('Pa', x) for x in _across(a)] + [('Ra', a)]
    start = [float(b['speed']), float(b['turnRate'])] if k == 'slideTurn' else [along(v, x) for x in _across(a)] + [float(b['turnRate'])]
    text = ' '.join('{ type %s; axis %s; }' % (n, vec(x)) for n, x in parts)
    return {'type': 'composite', 'joints': raw('joints          ( %s );' % text)}, start


def dictionary(bodies, links, options, raw, vec, num, version, over_time):
    """The mover. options: gravity, rho (a number, or None for the density field of the flow), relax, test, exterior."""
    out, speeds = {}, []
    place = {WORLD: [0.0, 0.0, 0.0]}
    for _, b in order(bodies):
        o = origin(b)
        place[b['name']] = o
        parent = b['parent'] if b['parent'] in place and b['parent'] != WORLD else None
        j, start = joint(b, raw, vec)
        speeds += start
        i, p = [float(x) for x in b['inertia']], [float(x) for x in b['products']]
        out[b['name']] = {
            'type': 'rigidBody', 'parent': parent or 'root', 'mass': float(b['mass']),
            'centreOfMass': raw('centreOfMass    %s;' % vec([_clean(x - y) for x, y in zip(b['centre'], o)])),
            'inertia': raw('inertia         (%s);' % ' '.join(num(x) for x in (i[0], p[0], p[1], i[1], p[2], i[2]))),
            'transform': raw('transform       (1 0 0 0 1 0 0 0 1) %s;' % vec([_clean(x - y) for x, y in zip(o, place[parent or WORLD])])),
            'joint': j, 'patches': list(b['patches']), 'innerDistance': float(b['inner']), 'outerDistance': float(b['outer'])}
    rest = {}
    for r, k in links.items():
        if k['body'] not in out:
            continue
        o = place[k['body']]
        d = {'body': k['body']}
        if k['kind'] in ('spring', 'stop'):
            d = {'type': 'linearSpring', 'body': k['body'], 'anchor': raw('anchor          %s;' % vec(k['anchor'])),
                 'refAttachmentPt': raw('refAttachmentPt %s;' % vec([_clean(x - y) for x, y in zip(k['attach'], o)])),
                 'stiffness': float(k['stiffness']), 'damping': float(k['damping']), 'restLength': float(k['restLength'])}
            if k['kind'] == 'stop':
                d['allowSlack'] = True
        elif k['kind'] == 'damper':
            d.update(type='linearDamper', coeff=float(k['damping']))
        elif k['kind'] == 'turnDamper':
            d.update(type='sphericalAngularDamper', coeff=float(k['damping']))
        elif k['kind'] == 'turnSpring':
            d.update(type='linearAxialAngularSpring', axis=raw('axis            %s;' % vec(_unit(k['axis']))), stiffness=float(k['stiffness']), damping=float(k['damping']))
        else:
            d.update(type='externalForce', location=raw('location        %s;' % vec(k['attach'])), force=over_time(k))
        rest[r + '_' + k['kind']] = d
    body = {'report': True, 'solver': {'type': 'Newmark'}, 'accelerationRelaxation': float(options['relax'])}
    if options['rho'] is not None:
        body.update(rho='rhoInf', rhoInf=float(options['rho']))
    if options.get('test'):
        body.update(test=True, nIter=max(1, int(options.get('rounds', 3))))
    if any(float(x) for x in options['gravity']):
        body['g'] = raw('g               %s;' % vec(options['gravity']))
    if any(speeds):
        body['qDot'] = raw('qDot            (%s);' % ' '.join(num(_clean(x)) for x in speeds))
    body['bodies'] = out
    if rest:
        body['restraints'] = rest
    libs = raw('libs            ("librigidBodyMeshMotion.so");')
    if version >= 14:
        return dict({'type': 'rigidBodyMotion', 'libs': libs}, **body)
    return {'type': 'motionSolver', 'libs': libs, 'motionSolver': 'rigidBodyMotion', 'rigidBodyMotionCoeffs': body}


def _clean(x):
    return 0.0 if abs(x) < 1e-15 else float('%.12g' % x)


def states(text):
    """{body: {'time': [...], 'centre': [[x, y, z]...], 'orientation': [[9]...], 'velocity': ..., 'spin': ...}} from the solver's log:
    the last report of each time step."""
    import re
    out, t, now = {}, None, {}

    def close():
        for n, d in now.items():
            s = out.setdefault(n, {'time': [], 'centre': [], 'orientation': [], 'velocity': [], 'spin': []})
            s['time'].append(t)
            for k in ('centre', 'orientation', 'velocity', 'spin'):
                s[k].append(d.get(k))
    body = None
    keys = {'Centre of rotation': 'centre', 'Orientation': 'orientation', 'Linear velocity': 'velocity', 'Angular velocity': 'spin'}
    for line in text.split('\n'):
        m = re.match(r'^Time = ([\d.eE+-]+)', line)
        if m:
            if now:
                close()
            t, now, body = float(m.group(1)), {}, None
            continue
        m = re.match(r'^Rigid-body motion of the (\S+)', line.strip())
        if m:
            body = now.setdefault(m.group(1), {})
            continue
        m = re.match(r'^\s*([A-Z][a-z ]+): \(([^()]*)\)', line)
        if m and body is not None and m.group(1) in keys:
            body[keys[m.group(1)]] = [float(x) for x in m.group(2).split()]
    if now:
        close()
    return out
