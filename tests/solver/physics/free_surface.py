#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Free surfaces (tools/solver/physics: vof_surface, cavitation, waves, compressible_vof, multiphase_vof): what the choices of
the form write, what is warned about, and the formulas behind the advice against published numbers. Files and form only,
for OpenFOAM 14 and 13; no OpenFOAM is needed.

    tests/solver/physics/free_surface.py"""
import math
import os
import re
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / 'tools' / 'solver'))
sys.path.insert(0, str(HERE))
import automatic  # noqa: E402
import setup as S  # noqa: E402
from modules import FAIL, check, entry, paths, setup_of  # noqa: E402
from physics import _fluids as fl  # noqa: E402
from physics import waves as W  # noqa: E402
from same_files import box  # noqa: E402

CLOSED = [('boundaries.%s.role' % p, 'wall') for p in ('inlet', 'outlet')]


def flat(text):
    return re.sub(r'\s+', ' ', text)


def warned(case, m, words):
    return any(words in p['message'] for p in S.problems(case, m))


def shares(case, tag):
    """The cells that a starting surface cuts take their share (fillshare.py); setFields is played by the cell centres."""
    import carry
    import fillshare as FS
    import study
    print('== %s: levels and drops at the start' % tag)
    rng = np.random.default_rng(3)
    X = rng.random((40, 4, 3))
    w = rng.exponential(size=(200000, 4))
    w /= w.sum(axis=1)[:, None]
    z = {'type': 'sphere', 'centre': '(9.5 0.5 0.5)', 'radius': '9'}
    told = FS.inside(z, [X[:, i] for i in range(4)])
    counted = np.array([(FS.distance(z, w @ x) < 0).mean() for x in X])
    check(np.abs(told - counted).max() < 0.012 and 0.05 < told.mean() < 0.95, 'the part of a tetrahedron in a large ball, against counted points: %.4f off at most' % np.abs(told - counted).max())
    n = 12
    for name, steps, exact, limit in (
            ('a level between two rows of cells', [('initial.fillLevel', 0.37)], 0.37, 1e-6),
            ('a level on the faces of the cells', [('initial.fillLevel', 0.5)], 0.5, 1e-9),
            ('a slanted level', [('initial.fillLevel', 0.6), ('physics.gravity', [-3.0, 0.0, -9.0])], 0.6 * 90 ** 0.5 / 9 - 1 / 6, 1e-6),
            ('a drop', [('initial.fill', 'none'), ('initial.regions', 1), ('initial.region1.shape', 'sphere'), ('initial.region1.centre', [.51, .493, .507]), ('initial.region1.radius', 0.3)],
             4 / 3 * math.pi * 0.027, 2e-3),
            ('an inlet that lets water in up to a height', [('initial.fillLevel', 0.37), ('physics.gravity', [-9.81, 0.0, 0.0]), ('boundaries.inlet.role', 'velocityInlet'),
                                                            ('boundaries.inlet.fluid', 'level'), ('boundaries.inlet.level', 0.37)], 0.37, 1e-6)):
        shutil.rmtree(case, ignore_errors=True)
        box(case, n)
        if 'on the faces' in name:                  # (points as a mesher writes them: a few millionths off)
            pts = case / 'constant/polyMesh/points'
            pts.write_text(re.sub(r'\((\S+) (\S+) 0\.5\)', lambda m: '(%s %s %.9f)' % (m.group(1), m.group(2), 0.5 + 1e-6 * math.sin(97 * float(m.group(1)) + 31 * float(m.group(2)))), pts.read_text()))
        files = S.generate(case, setup_of(case, ('physics.flow', 'vof'), *steps))
        for k in ('system/setFieldsDict', '0/alpha.water'):
            (case / k).parent.mkdir(parents=True, exist_ok=True)
            (case / k).write_text(files[k])
        _, cells, _ = FS.zones(files['system/setFieldsDict'])
        whole = (FS.distance(cells[0], carry.centres(case)) < 0).astype(float)
        f = case / '0/alpha.water'
        f.write_bytes(carry.put_internal(f.read_bytes(), whole))
        said = FS.apply(case, lambda x: None)
        v = study.internal_field(f, n ** 3)
        got = FS.boundary_value(f.read_bytes(), 'inlet')[2].mean() if 'inlet' in name else v.mean()
        check(abs(got / exact - 1) <= limit and v.min() >= 0 and v.max() <= 1, '%s: %.6f of it filled, exact %.6f (whole cells: %.6f)' % (name, got, exact, whole.mean()))
        if 'on the faces' in name:
            check(not said, 'and there no cell is touched')
    text = files['system/setFieldsDict'].replace('type            box;', 'type            insideSurface;')
    (case / 'system/setFieldsDict').write_text(text)
    was = f.read_bytes()
    check(FS.apply(case, lambda x: None) == [] and f.read_bytes() == was, 'a shape it does not know: the case stays as setFields left it')


def surface(case, tag):
    print('== %s: the options of the surface' % tag)
    m = setup_of(case, ('physics.flow', 'vof'), *CLOSED)
    plain = S.generate(case, m)
    check('px.surface.scheme' in paths(S.form(case, m)), 'the choices stand in the form of the usual two-fluid flow')
    one = setup_of(case)
    check('px.surface.scheme' not in paths(S.form(case, one)), 'and not in that of one fluid')
    q = S.set_value(case, m, 'px.surface.scheme', 'MPLIC')
    check('Gauss MPLIC;' in S.generate(case, q)['system/fvSchemes'], 'MPLIC reaches fvSchemes')
    check(S.generate(case, S.set_value(case, q, 'px.surface.scheme', 'compression')) == plain, 'back to the usual scheme: the plain files again')
    q = m
    for kind, given in (('sphere', {'centre': [.5, .5, .7], 'radius': .1}), ('box', {'min': [0, 0, 0], 'max': [.2, 1, 1]})):
        before = set(S.px.values(S.Ctx(case, q), 'surface')['regions'])
        q = S.px.row_edit(case, q, 'surface', 'regions', 'add', kind=kind)
        new = next(k for k in q['px']['surface']['regions'] if k not in before)
        for k, v in given.items():
            q = S.set_value(case, q, 'px.surface.regions.%s.%s' % (new, k), v)
    text = S.generate(case, q)['system/setFieldsDict']
    check('sphere' in text and 'box' in text, 'several start regions reach setFieldsDict')
    g = m
    for _ in range(2):
        g = S.px.row_edit(case, g, 'surface', 'gauges', 'add', kind='gauge')
    check([x['name'] for _, x in S.px.rows(S.Ctx(case, g), 'surface', 'gauges')] == ['Gauge 1', 'Gauge 2'], 'each gauge gets a name of its own')
    check('px.surface.sigmaLaw' not in paths(S.form(case, m)), 'a tension by temperature is not offered without a temperature')
    q = dict(m, scenes={'v': {'record': True, 'every': 'steps', 'steps': 5, 'layers': [{'kind': 'iso', 'of': 'alpha.air', 'value': 0.3, 'field': 'alpha.air'}]}})
    text = flat(S.generate(case, q)['system/controlDict'])
    check(re.search(r'isoField alpha.water; isoValue 0.7;', text) is not None, 'a recorded surface of fluid 2 is taken from the fraction of fluid 1')
    q = S.set_value(case, m, 'boundaries.fixedWalls.wetting', 'dynamic')
    check('type dynamic; theta0' in flat(S.generate(case, q)['0/alpha.water']), 'a contact angle that follows the speed is written')


def longest_step(case, tag):
    print('== %s: the longest time step, one setting for every flow with a free surface' % tag)
    held = lambda m: [float(x) for x in re.findall(r'^maxDeltaT +([^;]+);', S.generate(case, m)['system/controlDict'], re.M)]      # noqa: E731
    for flow in ('vof', 'compressible_vof', 'multiphase_vof'):
        m = setup_of(case, ('physics.flow', flow), *CLOSED)
        t = automatic.capillary_step(S.Ctx(case, m))
        check(t and len(held(m)) == 1 and abs(held(m)[0] / (0.5 * t) - 1) < 0.06, '%s: held to half of what surface tension allows' % flow)
        check([x.get('path') for s in S.form(case, m)['sections'] for x in s['fields']].count('run.surfaceStep') == 1, '%s: the choice stands in the form once' % flow)
        q = S.set_value(case, m, 'run.surfaceStep', 'free')
        check(held(q) == [] and warned(case, q, 'exceed the capillary time-step limit'), '%s: no limit, with a warning' % flow)
        q = S.set_value(case, S.set_value(case, m, 'run.surfaceStep', 'given'), 'run.maxDeltaT', t / 3)
        check(len(held(q)) == 1 and abs(held(q)[0] / (t / 3) - 1) < 1e-3 and not warned(case, q, 'exceed the capillary time-step limit'), '%s: a step of one\'s own' % flow)
    q = S.set_value(case, m, 'px.multiphase_vof.sigma_r1_r2', 5.0)
    check(automatic.capillary_step(S.Ctx(case, q)) < 0.3 * t, 'of several fluids the pair that allows least counts')


def cavitation(case, tag, v):
    print('== %s: cavitation' % tag)
    m = setup_of(case, ('physics.flow', 'vof'), ('boundaries.inlet.role', 'velocityInlet'), ('boundaries.outlet.role', 'pressureOutlet'), ('px.cavitation.on', True))
    for model in ('SchnerrSauer', 'Kunz', 'Merkle'):
        text = S.generate(case, S.set_value(case, m, 'px.cavitation.model', model))['constant/fvModels']
        check(model in text and 'VoFCavitation' in text and (model + 'Coeffs' in text) == (v == '13'), '%s: written as this version reads it' % model)
    q = S.set_value(case, m, 'boundaries.outlet.p', 1000.0)
    check(warned(case, q, 'below the vapour pressure'), 'an outlet below the vapour pressure is pointed out')


def waves(case, tag):
    print('== %s: waves' % tag)
    m = setup_of(case, ('physics.flow', 'vof'), ('px.waves.on', True), ('boundaries.inlet.role', 'waveInlet'), ('boundaries.outlet.role', 'channelOutlet'))
    f = S.generate(case, m)
    check('constant/waveProperties' in f and 'waveVelocity' in f['0/U'] and 'waveAlpha' in f['0/alpha.water'], 'the waves and their inlet are written')
    q = S.set_value(case, m, 'px.waves.start', 'waves')
    check(any('setWaves' in c[0] for c in S.px.gather_list(S.Ctx(case, q), 'commands')), 'a start with waves runs setWaves')
    infos = [x['label'] + ' ' + str(x.get('value')) for s in S.form(case, m)['sections'] if s['id'] == 'waves' for x in s['fields'] if x['type'] == 'info']
    check(any(re.search(r'\d m\b', x) for x in infos), 'the wave length is shown while typing')


def compressible(case, tag):
    print('== %s: two fluids that can be compressed' % tag)
    m = setup_of(case, ('physics.flow', 'compressible_vof'), *CLOSED)
    f = S.generate(case, m)
    check(m['initial']['p'] == 101325.0 and 'compressibleVoF' in f['system/controlDict'], 'absolute pressure and its solver')
    check({'0/T', '0/p', '0/p_rgh', '0/alpha.water', 'constant/physicalProperties.water', 'constant/physicalProperties.air'} <= set(f), 'its fields and a law for each fluid')
    q = S.set_value(case, m, 'px.surface.sigmaLaw', 'liquid')
    check(flat(S.generate(case, q)['constant/phaseProperties']) != flat(f['constant/phaseProperties']), 'a surface tension by temperature is written')
    q = S.set_value(case, m, 'px.compressible_vof.sound', 1.0)
    ctx = S.Ctx(case, q)
    h, c = fl.cell_size(ctx), max(fl.law_c(v, 293.15) for v in ctx.laws)
    from physics import compressible_vof as cv
    check(abs(cv.sound_step(ctx) / (h / c) - 1) < 0.05, 'the step in which sound crosses one cell (%.3g s)' % cv.sound_step(ctx))
    back = S.generate(case, S.set_value(case, m, 'physics.flow', 'incompressible'))
    check(not {'0/T', '0/alpha.water', '0/p_rgh', 'constant/phaseProperties', 'constant/physicalProperties.air'} & set(back), 'back to one fluid')


def several(case, tag):
    print('== %s: three and more fluids' % tag)
    m = setup_of(case, ('physics.flow', 'multiphase_vof'), *CLOSED)
    m = S.px.row_edit(case, m, 'multiphase_vof', 'phases', 'add', kind='mercury')
    m = S.set_value(case, m, 'px.multiphase_vof.sigma_r1_r2', 0.05)
    f = S.generate(case, m)
    S.write(case, m)
    check(S.review(case, m)['remove'] == [], 'nothing it needs is on the list of files to remove')
    gone = set(S.review(case, setup_of(case, ('physics.flow', 'vof'), *CLOSED))['remove'])
    check({'0/alpha.oil', '0/alpha.mercury', 'constant/physicalProperties.oil'} <= gone, 'back to two fluids: the files of the others go')
    check({'0/alpha.' + n for n in ('water', 'oil', 'air', 'mercury')} <= set(f) and 'constant/physicalProperties.oil' in f, 'a fraction and properties for each fluid')
    text = flat(f['constant/phaseProperties'])
    check(len(re.findall(r'\(\w+ \w+\) [\d.]+', text)) == 6 and '(water oil) 0.05' in text, 'a surface tension for each of the six pairs')
    text = f['system/setFieldsDict']
    check(all('alpha.' + n in text for n in ('water', 'oil', 'air', 'mercury')), 'every fluid has a start value everywhere')
    q = S.set_value(case, S.set_value(case, m, 'boundaries.fixedWalls.wetting', 'angle'), 'boundaries.fixedWalls.angle_r1_r2', 60.0)
    a, b = (entry(S.generate(case, q)['0/alpha.' + n], 'fixedWalls') for n in ('water', 'oil'))
    check(re.search(r'oil \{ theta0 60', a) is not None and re.search(r'water \{ theta0 120', b) is not None, 'the angle seen from the other fluid is 180 degrees minus it')
    q = S.set_value(case, m, 'px.multiphase_vof.sigma_r1_r3', 0.5)
    check(warned(case, q, 'spreads into a film'), 'a fluid that spreads between two others is pointed out')
    q = S.set_value(case, m, 'px.multiphase_vof.compressible', True)
    f = S.generate(case, q)
    check('compressibleMultiphaseVoF' in f['system/controlDict'] and 'thermoType' in f['constant/physicalProperties.oil'] and '0/T' in f, 'compressible: a law for each and a temperature')
    q = S.px.row_edit(case, m, 'multiphase_vof', 'phases', 'remove', row='r2')
    check('0/alpha.oil' not in S.generate(case, q), 'a fluid taken out is gone')


def formulas():
    print('== the formulas')
    check(abs(fl.saturation('H2O', 293.15) / 2339.0 - 1) < 0.01 and abs(fl.saturation('H2O', 373.15) / 101325.0 - 1) < 0.01, 'vapour pressure of water at 20 and 100 C (2339, 101325 Pa)')
    check(abs(fl.tension('H2O', 293.15) / 0.0728 - 1) < 0.03, 'surface tension of water at 20 C (0.0728 N/m)')
    A, B, C = fl.antoine('H2O', 293.15)
    check(all(abs(math.exp(A + B / (C + T)) / fl.saturation('H2O', T) - 1) < 0.002 for T in (275.0, 293.15, 320.0)), 'the Antoine fit follows it within 0.2 %')


def main():
    root = Path(tempfile.mkdtemp(prefix='free_surface_'))
    try:
        formulas()
        for v in ('14', '13'):
            os.environ['MESHER_OPENFOAM_VERSION'] = v
            case, tag = root / ('box' + v), 'OpenFOAM ' + v
            box(case)
            surface(case, tag)
            shares(root / ('share' + v), tag)
            longest_step(case, tag)
            cavitation(case, tag, v)
            waves(case, tag)
            compressible(case, tag)
            several(case, tag)
    finally:
        os.environ.pop('MESHER_OPENFOAM_VERSION', None)
        shutil.rmtree(root, ignore_errors=True)
    print('%d failure%s' % (len(FAIL), '' if len(FAIL) == 1 else 's'))
    return 1 if FAIL else 0


if __name__ == '__main__':
    sys.exit(main())
