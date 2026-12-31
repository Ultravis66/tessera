# SPDX-License-Identifier: GPL-3.0-or-later
"""Waves on a free surface (OpenFOAM's libwaves, 13 and 14): an inlet that makes them, a start with waves everywhere, and a
zone at the far end that takes them out or holds the surface to them.

constant/waveProperties holds the waves; the inlet's velocity and phase fraction (waveVelocity, waveAlpha) and the
utility setWaves read it. setWaves writes the velocity and the phase fraction of every cell, so the start regions are
put in again after it.
"""
import math

import numpy as np

import setup as S

from . import _fluids as fl
from . import vof_surface as vs

ADDITION = ('waves', 'Waves',
            'Wave generation at an inlet or as initial condition: regular (Airy, Stokes 2nd and 5th order), solitary or irregular waves, with optional current and a damping beach against reflections.'
            '')

ROLES = {'waveInlet': {'label': 'Wave inlet', 'colour': '#6366f1'}}

KINDS = [['Airy', 'Regular, Airy (small amplitude)'], ['Stokes2', 'Regular, Stokes 2nd order'], ['Stokes5', 'Regular, Stokes 5th order (steep waves)'],
         ['solitary', 'Solitary wave'], ['irregular', 'Irregular waves (spectrum)']]
KIND_HELP = ('Airy: linear waves, for heights below about 1 % of the wavelength. Stokes 2nd order: up to about 4 %. Stokes 5th order: steeper waves, in water deeper than a tenth of the wavelength. Solitary: a single travelling crest in shallow water. Irregular: superposition of components from a wave spectrum.'
             '')
SPECTRA = [['PiersonMoskowitz', 'Pierson-Moskowitz (fully developed sea, from wind speed)'], ['JONSWAP', 'JONSWAP (from wind speed and fetch)'],
           ['GodaJONSWAP', 'JONSWAP (from significant height and peak period)']]


def defaults(model):
    return {'waves': {'r1': new_row(None, 'waves', 'Airy')}, 'direction': [1.0, 0.0, 0.0], 'current': [0.0, 0.0, 0.0], 'depthFrom': 'mesh', 'depth': 1.0,
            'start': 'still', 'end': 'damping', 'endLength': 0.0, 'endStrength': 5.0}


def new_row(ctx, key, kind):
    return {'kind': kind or 'Airy', 'height': 0.04, 'given': 'period', 'period': 1.2, 'length': 2.0, 'phase': 0.0, 'angle': 0.0, 'offset': 0.0,
            'spectrum': 'GodaJONSWAP', 'Hs': 0.05, 'Tp': 1.5, 'gamma': 3.3, 'U19': 10.0, 'U10': 10.0, 'F': 1e5}


def fits(ctx):
    return vs.free_surface(ctx) and not getattr(ctx, 'fluids', None) and ctx.m['physics']['flow'] in ('vof', 'compressible_vof')


# ------------------------------------------------------------- wave theory --
def gravity(ctx):
    return S.mag(ctx.ph.get('gravity', [0, 0, -9.81])) or 9.81


def number_of(omega, d, g):
    """The wave number k of a period: omega^2 = g k tanh(k d)."""
    k = omega * omega / g if d is None else max(omega * omega / g, omega / math.sqrt(g * d))
    if d is None:
        return k
    for _ in range(100):
        t = math.tanh(k * d)
        f = g * k * t - omega * omega
        df = g * t + g * k * d * (1 - t * t)
        step = f / df
        k = max(k - step, 0.2 * k)
        if abs(step) < 1e-13 * k:
            break
    return k


def celerity(kind, k, a, d, g):
    """The speed of a regular wave (m/s): that of the linear theory, and what the height adds (as libwaves has it)."""
    t = math.tanh(k * d) if d is not None else 1.0
    c0 = math.sqrt(g / k * t)
    if kind == 'Airy' or a <= 0:
        return c0
    ka, x = k * a, (k * d if d is not None else 50.0)
    x = min(x, 50.0)
    # (Fenton 1985: C2/C0, C4/C0, with S = 1/cosh(2 k d))
    s = 1.0 / math.cosh(2 * x)
    c = 1 + ka ** 2 * (2 + 7 * s * s) / (4 * (1 - s) ** 2)
    if kind == 'Stokes5':
        c += ka ** 4 * (4 + 32 * s - 116 * s ** 2 - 400 * s ** 3 - 71 * s ** 4 + 146 * s ** 5) / (32 * (1 - s) ** 5)
    return c0 * c


def wave_numbers(ctx, w):
    """What a wave of the list is: {'length', 'period', 'speed', 'height', 'depth'}; None where it cannot be."""
    g, d = gravity(ctx), depth(ctx)
    kind, H = w['kind'], float(w['height'])
    if d is not None and d <= 0:
        return None
    if kind == 'solitary':
        if d is None or H >= 0.99 * d:
            return None
        # (one hump: its length as the width that holds 95 % of it)
        K = math.sqrt(3 * H / (4 * d ** 3))
        return {'length': 2 * 1.83 / max(K, 1e-12), 'period': None, 'speed': math.sqrt(g * d / (1 - H / d)), 'height': H, 'depth': d}
    if kind == 'irregular':
        if w['spectrum'] == 'GodaJONSWAP':
            H, T = float(w['Hs']), float(w['Tp'])
        elif w['spectrum'] == 'PiersonMoskowitz':
            U = float(w['U19'])
            H, T = 0.21 * U * U / g, 2 * math.pi * U / (0.877 * g)
        else:
            U, F = float(w['U10']), float(w['F'])
            x = g * F / U ** 2 if U > 0 else 1.0
            H, T = 1.6e-3 * U * U / g * math.sqrt(x), U / g / 3.5 * x ** 0.33
        if T <= 0:
            return None
        k = number_of(2 * math.pi / T, d, g)
        return {'length': 2 * math.pi / k, 'period': T, 'speed': 2 * math.pi / T / k, 'height': H, 'depth': d}
    if w['given'] == 'length':
        L = float(w['length'])
        if L <= 0:
            return None
        c = celerity(kind, 2 * math.pi / L, H / 2, d, g)
        return {'length': L, 'period': L / c, 'speed': c, 'height': H, 'depth': d}
    T = float(w['period'])
    if T <= 0:
        return None
    k = number_of(2 * math.pi / T, d, g)
    for _ in range(60):                             # (a steep wave is faster, so longer for the same period)
        c = celerity(kind, k, H / 2, d, g)
        new = 2 * math.pi / (T * c)
        if abs(new - k) < 1e-12 * k:
            break
        k = 0.5 * (k + new)
    return {'length': 2 * math.pi / k, 'period': T, 'speed': 2 * math.pi / (k * T), 'height': H, 'depth': d}


def direction(ctx):
    """The way the waves go: as given, made level."""
    n, up = np.array([float(x) for x in ctx.px('waves')['direction']]), np.array(S.vof_up(ctx))
    n = n - up * float(n @ up)
    size = float(np.linalg.norm(n))
    if size < 1e-9:
        n = np.array([1.0, 0, 0]) - up * up[0]
        size = float(np.linalg.norm(n)) or 1.0
    return [float('%.9g' % x) + 0.0 for x in n / size]


def extent(ctx, axis):
    """(lowest, highest) coordinate of the mesh along a direction, or None."""
    b = ctx.quality.get('bounds')
    if not b:
        return None
    lo = sum(min(a * l, a * h) for a, l, h in zip(axis, *b))
    hi = sum(max(a * l, a * h) for a, l, h in zip(axis, *b))
    return lo, hi


def level(ctx):
    return float(ctx.m['initial'].get('fillLevel', 0.0))


def depth(ctx):
    """The depth of the water under the waves (m); None: deep water."""
    v = ctx.px('waves')
    if v['depthFrom'] == 'deep':
        return None
    if v['depthFrom'] == 'given':
        return float(v['depth'])
    e = extent(ctx, S.vof_up(ctx))
    return level(ctx) - e[0] if e else 1.0


def rows(ctx):
    base = new_row(ctx, 'waves', 'Airy')
    return [(k, dict(base, **w)) for k, w in S.px.rows(ctx, 'waves', 'waves')]


def main_wave(ctx):
    """The numbers of the longest wave of the list (the end zone is made for it), or None."""
    got = [n for n in (wave_numbers(ctx, w) for _, w in rows(ctx)) if n]
    return max(got, key=lambda n: n['length']) if got else None


def end_zone(ctx):
    """(where the zone at the far end starts along the direction, its length, the damping rate 1/s, on a boundary), or None."""
    v, w = ctx.px('waves'), main_wave(ctx)
    e = extent(ctx, direction(ctx))
    if v['end'] == 'none' or not w or not e:
        return None
    n = float(v['endLength']) or min(1.5 * w['length'], 0.35 * (e[1] - e[0]))
    n = min(n, 0.95 * (e[1] - e[0]))
    # the wave is in the zone for length / speed; in that time its motion is to fall by exp(-strength)
    speed = w['speed'] + max(sum(float(a) * b for a, b in zip(v['current'], direction(ctx))), 0.0)
    return e[1] - n, n, float('%.4g' % (float(v['endStrength']) * speed / n))


# ------------------------------------------------------------------- files --
def wave_entry(ctx, w):
    d = depth(ctx)
    body = {} if d is None else {'depth': float('%.9g' % d)}
    angle = float('%.9g' % math.radians(float(w['angle'])))
    if w['kind'] == 'irregular':
        s, gamma = w['spectrum'], float(w['gamma'])
        # (libwaves takes Goda's spectrum by the significant period: Ts = Tp (1 - 0.132 (gamma + 0.2)^-0.559))
        Ts = float('%.6g' % (float(w['Tp']) * (1 - 0.132 * (gamma + 0.2) ** -0.559)))
        body.update(spectrum=s, **{s + ('' if int(S.openfoam_version()) >= 14 else 'Coeffs'): {
            'PiersonMoskowitz': {'U19_5': float(w['U19'])}, 'JONSWAP': {'U10': float(w['U10']), 'F': float(w['F']), 'gamma': float(w['gamma'])},
            'GodaJONSWAP': {'Hs': float(w['Hs']), 'Ts': Ts, 'gamma': gamma}}[s]}, n=100, span=S.Raw('span            (0.01 0.99);'))
        return {'irregular': dict(body, angle=angle)}
    body['amplitude'] = float(w['height']) / 2 if w['kind'] != 'solitary' else float(w['height'])
    if w['kind'] == 'solitary':
        body['offset'] = float(w['offset'])
    else:
        # (libwaves would find the same length for the period; written as a length it is the one the form shows)
        n = wave_numbers(ctx, w)
        body.update(length=float('%.9g' % (n['length'] if n else 1.0)), phase=float('%.9g' % math.radians(float(w['phase']))))
    body['angle'] = angle
    return {w['kind']: body}


def origin(ctx):
    """A point on the still surface at the start of the domain along the direction of the waves."""
    up, n = S.vof_up(ctx), direction(ctx)
    e = extent(ctx, n)
    a = e[0] if e else 0.0
    return [float('%.9g' % (a * x + level(ctx) * u)) + 0.0 for x, u in zip(n, up)]


def files(ctx, files):
    v = ctx.px('waves')
    waves = []
    for _, w in rows(ctx):
        (kind, body), = wave_entry(ctx, w).items()
        waves += S.fmt({kind: body}, 1)
    body = {'origin': S.vec(origin(ctx)), 'direction': S.vec(direction(ctx)),
            'waves': S.Raw('waves\n(\n%s\n);\n' % '\n'.join(waves)), 'UMean': S.Raw('UMean           %s;' % S.vec(v['current']))}
    files['constant/waveProperties'] = S.case_file(ctx, 'constant', 'waveProperties', body)
    if v['start'] == 'waves':
        files['system/setWavesDict'] = S.case_file(ctx, 'system', 'setWavesDict', {'alpha': ctx.alpha, 'U': 'U', 'liquid': ctx.rho1 >= ctx.rho2})
        text = files.get('system/setFieldsDict')
        zones = again(ctx)
        if text and zones:
            files['system/setRegionsDict'] = S.foam_file('dictionary', 'system', 'setRegionsDict', {'zones': zones})


def again(ctx):
    """The zones of setFieldsDict that hold after setWaves too: all but the fill level."""
    out = {}
    for i, r in enumerate(S.vof_regions(ctx), 1):
        out['region%d' % i] = dict(fl.region_zone(ctx, r), values={ctx.alpha: 0 if r.get('fluid') == 'phase2' else 1})
    out.update(vs.region_zones(ctx))
    return out


def commands(ctx):
    if ctx.px('waves')['start'] != 'waves':
        return []
    out = [('setWaves', 'initialising the waves')]
    if again(ctx):
        out.append(('setFields -dict system/setRegionsDict', 'initialising the initial regions'))
    return out


def fv_models(ctx):
    v, z = ctx.px('waves'), end_zone(ctx)
    if not z:
        return {}
    n, up = direction(ctx), S.vof_up(ctx)
    start, length, rate = z
    ramp = {'type': 'halfCosineRamp', 'start': 0, 'duration': float('%.6g' % length)}
    if v['end'] == 'damping':
        return {'waveDamping': {'type': 'isotropicDamping', 'libs': S.Raw('libs            ("libwaves.so");'), 'cellZone': 'all',
                                'origin': S.vec([start * a + level(ctx) * u for a, u in zip(n, up)]), 'direction': S.vec(n), 'scale': ramp,
                                'lambda': S.Raw('lambda          [0 0 -1 0 0 0 0] %s;' % S.num(rate)), 'value': S.Raw('value           [0 1 -1 0 0 0 0] %s;' % S.vec(v['current']))}}
    return {'waveForcing': {'type': 'waveForcing', 'libs': S.Raw('libs            ("libwaves.so");'), 'cellZone': 'all', 'liquidPhase': ctx.phase1 if ctx.rho1 >= ctx.rho2 else ctx.phase2,
                            'origin': S.vec([start * a + level(ctx) * u for a, u in zip(n, up)]), 'direction': S.vec(n), 'scale': ramp,
                            'lambda': S.Raw('lambda          [0 0 -1 0 0 0 0] %s;' % S.num(rate))}}


# -------------------------------------------------------------- boundaries --
def roles(ctx):
    return ['waveInlet']


def boundary_fields(ctx, role, fields):
    if role == 'waveInlet':
        return [S.F('waveNote', 'Waves', 'choice', 'section', options=[['section', 'As defined in section Waves']],
                    help='Water and air velocities at this boundary follow the wave theory. The waves, their direction and the current are defined in the section Waves.')] + vs._turbulence(ctx)
    return fields


def field_bc(ctx, field, patch, b, init):
    libs = S.Raw('libs            ("libwaves.so");')
    if b['role'] == 'waveInlet':
        if field == 'U':
            return {'type': 'waveVelocity', 'libs': libs, 'value': S.uniform([0, 0, 0])}
        if field == ctx.alpha:
            out = {'type': 'waveAlpha', 'libs': libs, 'U': 'U', 'value': S.uniform(0)}
            if ctx.rho1 < ctx.rho2:
                out['liquid'] = 'no'
            return out
        if field == 'p_rgh':
            return {'type': 'fixedFluxPressure', 'value': S.uniform(init['p_rgh'])}
        if field in ctx.tfields or field == 'nut':
            return vs._channel_turbulence(ctx, field, b, init)
    elif b['role'] == 'atmosphere' and field == 'U' and S.mag(ctx.px('waves')['current']) > 0:
        # (the outside air goes along with the current: without it the top drags on the flow)
        return {'type': 'pressureInletOutletVelocity', 'tangentialVelocity': S.uniform(ctx.px('waves')['current']), 'value': S.uniform([0, 0, 0])}
    return None


# -------------------------------------------------------------------- form --
def words(n):
    if not n:
        return 'no valid wave for these values'
    out = 'wavelength %.4g m, ' % n['length'] + ('period %.4g s, ' % n['period'] if n['period'] else '') + 'celerity %.4g m/s, steepness (height / length) %.3g' % (n['speed'], n['height'] / n['length'])
    if n['depth'] is not None:
        r = n['depth'] / n['length']
        out += ', depth %.3g of the wavelength (%s)' % (r, 'deep water' if r > 0.5 else 'shallow water' if r < 0.05 else 'intermediate depth')
    return out


def sections(ctx, sections):
    f, v = S._field, ctx.px('waves')
    base = 'px.waves.'
    fields = []
    for n, (k, w) in enumerate(rows(ctx), 1):
        b = base + 'waves.%s.' % k
        fields += [S.px.row_head(f, 'waves', 'waves', k, 'Wave %d' % n),
                   f(b + 'kind', 'Wave type', 'choice', w['kind'], options=KINDS, help=KIND_HELP)]
        if w['kind'] == 'irregular':
            fields.append(f(b + 'spectrum', 'Spectrum', 'choice', w['spectrum'], options=SPECTRA))
            if w['spectrum'] == 'GodaJONSWAP':
                fields += [f(b + 'Hs', 'Significant height', 'number', w['Hs'], unit='m', min=1e-9, help='Mean height of the highest third of the waves, trough to crest.'),
                           f(b + 'Tp', 'Peak period', 'number', w['Tp'], unit='s', min=1e-6, help='Period of maximum spectral energy.')]
            elif w['spectrum'] == 'JONSWAP':
                fields += [f(b + 'U10', 'Wind speed at 10 m', 'number', w['U10'], unit='m/s', min=1e-6), f(b + 'F', 'Fetch', 'number', w['F'], unit='m', min=1e-6, help='Distance over which the wind acts on the water.')]
            else:
                fields.append(f(b + 'U19', 'Wind speed at 19.5 m', 'number', w['U19'], unit='m/s', min=1e-6))
            if w['spectrum'] != 'PiersonMoskowitz':
                fields.append(f(b + 'gamma', 'Peak enhancement factor (gamma)', 'number', w['gamma'], unit='-', min=1, max=10, help='Sharpness of the spectral peak: 3.3 is the North Sea average.'))
        else:
            fields.append(f(b + 'height', 'Wave height', 'number', w['height'], unit='m', min=0, help='From trough to crest (twice the amplitude); for a solitary wave from the still water to its crest.'))
        if w['kind'] in ('Airy', 'Stokes2', 'Stokes5'):
            fields.append(f(b + 'given', 'Specified by', 'choice', w['given'], options=[['period', 'Period'], ['length', 'Wavelength']]))
            fields.append(f(b + 'period', 'Period', 'number', w['period'], unit='s', min=1e-6) if w['given'] == 'period' else f(b + 'length', 'Wavelength', 'number', w['length'], unit='m', min=1e-9))
            fields.append(f(b + 'phase', 'Phase', 'number', w['phase'], unit='deg', help='Phase shift: 0 places a crest at the start of the domain at time 0, 90 a zero crossing.'))
        elif w['kind'] == 'solitary':
            fields.append(f(b + 'offset', 'Initial crest position', 'number', w['offset'], unit='m', help='Distance of the crest from the start of the domain at time 0 (negative: outside the domain).'))
        fields.append(f(b + 'angle', 'Angle to the main direction', 'number', w['angle'], unit='deg', min=-180, max=180, help='About the vertical axis; for crossing waves.'))
        fields.append(f(None, 'Resulting wave', 'info', words(wave_numbers(ctx, w))))
    fields.append(S.px.list_fields(f, 'waves', 'waves', 'Add wave', KINDS, help='Waves are superimposed: crossing seas, swell combined with wind waves.'))
    d = depth(ctx)
    fields += [
        f(base + 'direction', 'Direction', 'vector', v['direction'], help='Propagation direction (horizontal; the vertical component is ignored).'),
        f(base + 'depthFrom', 'Water depth', 'choice', v['depthFrom'], options=[['mesh', 'From the fill level to the bottom of the mesh'], ['given', 'Specified'], ['deep', 'Deep water (infinite depth)']]),
    ]
    if v['depthFrom'] == 'given':
        fields.append(f(base + 'depth', 'Depth', 'number', v['depth'], unit='m', min=1e-9))
    elif v['depthFrom'] == 'mesh':
        fields.append(f(None, 'Depth', 'info', '%.4g m' % d))
    fields += [
        f(base + 'current', 'Current', 'vector', v['current'], unit='m/s', help='Uniform velocity of water and air superimposed on the waves (for a moving ship: the relative flow).'),
        f(base + 'start', 'Initial condition', 'choice', v['start'], options=[['still', 'Still water; waves enter at the inlet'], ['waves', 'Waves in the entire domain']],
          help='Waves in the entire domain avoids the time needed for the first wave to cross it. Still water corresponds to a wave tank.'),
        f(base + 'end', 'Outlet wave treatment', 'choice', v['end'], options=[['damping', 'Damping zone (numerical beach)'], ['forcing', 'Forcing zone (relaxation to the specified waves)'], ['none', 'None (waves are reflected)']],
          help='Damping zone: the motion decays in a zone upstream of the outlet. Forcing zone: the solution is relaxed to the undisturbed waves, for a body in a long wave train, so that only its own radiated waves are absorbed.'
               ''),
    ]
    if v['end'] != 'none':
        z = end_zone(ctx)
        fields += [f(base + 'endLength', 'Zone length', 'number', v['endLength'], unit='m', min=0, help='0: 1.5 wavelengths, at most a third of the domain.'),
                   f(base + 'endStrength', 'Damping strength', 'number', v['endStrength'], unit='-', min=0, max=100, help='Typical: 5, which damps a wave by e^-5 across the zone. Much higher values reflect the wave at the start of the zone, lower values let it pass.')]
        if z:
            fields.append(f(None, 'Zone', 'info', 'the last %.4g m along the direction, rate %.3g 1/s at its end' % (z[1], z[2])))
    S.insert_section(sections, 'fluid', {'id': 'waves', 'title': 'Waves', 'fields': fields})


def problems(ctx, roles_, add):
    v = ctx.px('waves')
    all_ = rows(ctx)
    if not all_:
        add('warning', 'px.waves.start', 'no wave is defined: the inlet provides the current only')
    if ctx.m['initial'].get('fill', 'level') != 'level':
        add('error', 'initial.fill', 'waves require a fill level (still water level)')
    d = depth(ctx)
    if d is not None and d <= 0:
        add('error', 'px.waves.depthFrom', 'the fill level (%.4g m) is below the bottom of the mesh: there is no water for the waves' % level(ctx))
    if S.mag(ctx.ph.get('gravity', [0, 0, 0])) == 0:
        add('error', 'physics.gravity', 'waves require gravity')
    for i, (k, w) in enumerate(all_, 1):
        n, where = wave_numbers(ctx, w), 'px.waves.waves.%s.' % k
        if not n:
            add('error', where + ('height' if w['kind'] == 'solitary' else 'kind'), 'wave %d: not a valid wave (zero period or wavelength, or a height above the water depth)' % i)
            continue
        L, H = n['length'], n['height']
        limit = 0.142 * L * (math.tanh(2 * math.pi * d / L) if d else 1.0) if w['kind'] != 'solitary' else 0.78 * d
        if H > limit:
            add('warning', where + ('Hs' if w['kind'] == 'irregular' else 'height'), 'wave %d: the height of %.3g m exceeds the breaking limit (%.3g m)' % (i, H, limit))
        elif w['kind'] == 'Airy' and H / L > 0.012 or w['kind'] == 'Stokes2' and H / L > 0.045:
            add('warning', where + 'kind', 'wave %d: at a height of %.2g %% of its wavelength the %s theory is no longer accurate: use Stokes %s order'
                % (i, 100 * H / L, 'linear (Airy)' if w['kind'] == 'Airy' else 'second-order', '2nd or 5th' if w['kind'] == 'Airy' else '5th'))
        if w['kind'] in ('Stokes2', 'Stokes5') and d and H * L * L / d ** 3 > 26:
            add('warning', where + 'kind', 'wave %d: long and high for this depth (Ursell number %.3g, above 26): Stokes theory is not valid; several solitary waves or a longer development length are more accurate' % (i, H * L * L / d ** 3))
        size = fl.cell_height(ctx, S.vof_up(ctx), level(ctx), H / 2)
        if size and H / size < 8:
            add('warning', where + ('Hs' if w['kind'] == 'irregular' else 'height'), 'wave %d: only %.2g cells over the wave height (cells of %.3g mm at the surface): use at least 10 to avoid numerical damping, and at least 80 per wavelength' % (i, H / size, 1000 * size))
    if 'waveInlet' not in roles_.values() and v['start'] != 'waves':
        add('warning', 'px.waves.start', 'there is no wave inlet and the initial condition is still water: no waves are generated')
    e, w = extent(ctx, direction(ctx)), main_wave(ctx)
    if e and w and w['length'] and all_ and all_[0][1]['kind'] != 'solitary' and e[1] - e[0] < 2 * w['length']:
        add('warning', 'px.waves.direction', 'the domain is %.3g m along the wave direction, %.2g wavelengths: at least three are recommended for the wave and the damping zone' % (e[1] - e[0], (e[1] - e[0]) / w['length']))
    if v['end'] == 'none' and not any(r == 'channelOutlet' for r in roles_.values()):
        add('warning', 'px.waves.end', 'there is no wave damping at the outlet: waves are reflected there')
    far = [q for q in ctx.patches if roles_[q['name']] == 'pressureOutlet']
    if far:
        add('warning', 'boundaries.%s.role' % far[0]['name'], '%s has a fixed hydrostatic pressure and reflects waves: a wall behind the damping zone, or an open channel outlet with the mean velocity of the current, is recommended' % far[0]['name'])
    if ctx.turbulent:
        add('warning', 'physics.turbulence', 'turbulence models damp non-breaking waves: laminar flow preserves the wave height')
