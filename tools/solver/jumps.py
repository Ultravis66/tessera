# SPDX-License-Identifier: GPL-3.0-or-later
"""The pressure step across a pair of cyclic patches: a fan disc or a thin porous sheet (perforated plate, gauze, filter),
made on the mesh by the step "Thin wall, fan or porous sheet" (meshsteps.py). OpenFOAM's fanPressureJump and
porousBafflePressure; the values stand at the pair's first patch and hold for both sides."""


def pair(ctx, patch):
    """(first patch, second patch) of the cyclic pair this patch belongs to, or None."""
    if patch.get('type') != 'cyclic':
        return None
    names = [p['name'] for p in ctx.patches]
    other = patch.get('neighbourPatch') or neighbour(ctx, patch['name'])
    if other not in names:
        return None
    return tuple(sorted((patch['name'], other), key=names.index))


def neighbour(ctx, name):
    import re
    from pathlib import Path
    try:
        text = (Path(ctx.case) / 'constant' / 'polyMesh' / 'boundary').read_bytes().decode('latin-1')
    except OSError:
        return None
    m = re.search(r'(?s)\n\s*%s\s*\{([^}]*)\}' % re.escape(name), text)
    q = re.search(r'neighbourPatch\s+([^;\s]+)', m.group(1)) if m else None
    return q.group(1) if q else None


def table(text):
    """Pairs (volume flow, pressure rise) from text, one pair per line."""
    out = []
    for line in str(text or '').replace(';', '\n').splitlines():
        q = line.replace(',', ' ').split()
        if len(q) >= 2:
            out.append((float(q[0]), float(q[1])))
    return sorted(out)


def form(ctx, patch, field):
    """The inputs under a cyclic patch. field: the page's maker of a field (setup._field)."""
    pr = pair(ctx, patch)
    if not pr:
        return [], {}
    if patch['name'] != pr[0]:
        return [], {'note': 'Periodic partner of %s: a pressure jump across the pair is set there.' % pr[0]}
    b = ctx.boundary(pr[0])
    at = 'boundaries.%s.' % pr[0]
    kind = b.get('jump') or 'none'
    out = [field(at + 'jump', 'Pressure jump', 'choice', kind, options=[['none', 'None'], ['fan', 'Fan'], ['porous', 'Porous jump']],
                 help='Pressure jump across this pair of patches. Fan: the pressure rises from %s to %s. Porous jump (gauze, perforated plate, filter): the pressure drops in the flow direction.' % pr)]
    if kind == 'fan':
        out += [field(at + 'fanRise', 'Pressure rise', 'number', b.get('fanRise', 10.0), unit='Pa', help='From %s to %s; negative values act in the opposite direction.' % pr),
                field(at + 'fanCurve', 'Fan curve (optional)', 'text', b.get('fanCurve', ''),
                      help='Volume flow in m3/s and pressure rise in Pa, pairs separated by ; as in 0 50; 0.1 40; 0.2 10. Empty: the constant pressure rise above.')]
    if kind == 'porous':
        out += [field(at + 'porousD', 'Darcy coefficient D', 'number', b.get('porousD', 0.0), unit='1/m2', min=0, help='Viscous loss: 1 / permeability. Pressure loss = (D mu U + I rho U^2 / 2) x thickness.'),
                field(at + 'porousI', 'Inertial coefficient I', 'number', b.get('porousI', 100.0), unit='1/m', min=0, help='Inertial loss, proportional to the square of the velocity: loss coefficient K divided by the thickness.'),
                field(at + 'porousL', 'Thickness', 'number', b.get('porousL', 0.01), unit='m', min=0)]
    return out, {}


def condition(ctx, field, patch):
    """The entry of the pressure (p or p_rgh) on a side of a pair with a pressure step, or None."""
    if field not in ('p', 'p_rgh') or patch.get('type') != 'cyclic':
        return None
    pr = pair(ctx, patch)
    b = ctx.boundary(pr[0]) if pr else {}
    kind = b.get('jump') or 'none'
    if kind == 'none':
        return None
    # the pressure of the incompressible solver is divided by the density
    per = 1.0 if (field == 'p_rgh' or ctx.compressible) else 1.0 / float(ctx.rho)
    if kind == 'fan':
        curve = table(b.get('fanCurve'))
        out = {'type': 'fanPressureJump', 'patchType': 'cyclic'}
        if curve:
            out['fanCurve'] = 'table (%s)' % ' '.join('(%.10g %.10g)' % (q, dp * per) for q, dp in curve)
        else:
            out['fanCurve'] = 'constant %.10g' % (float(b.get('fanRise', 10.0)) * per)
        return dict(out, jump='uniform 0', value='uniform 0')
    return {'type': 'porousBafflePressure', 'patchType': 'cyclic', 'D': '%.10g' % float(b.get('porousD', 0.0)), 'I': '%.10g' % float(b.get('porousI', 100.0)),
            'length': '%.10g' % float(b.get('porousL', 0.01)), 'relaxation': '0.5', 'jump': 'uniform 0', 'value': 'uniform 0'}
