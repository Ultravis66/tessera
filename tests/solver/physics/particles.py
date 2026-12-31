#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""tools/solver/physics/particles.py and dense.py: what the setup writes, what the Monitor counts and what the Results tab
gets of a cloud, without OpenFOAM (a second or two)."""
import re
import shutil
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path[:0] = [str(HERE), str(REPO / 'tools' / 'solver'), str(REPO / 'tools' / 'post')]
import setup as S  # noqa: E402
from modules import FAIL, check, entry, paths, setup_of  # noqa: E402
from physics import particles as P  # noqa: E402
from same_files import box  # noqa: E402

CLOUD = 'constant/cloudProperties'
OPEN = (('boundaries.inlet.role', 'velocityInlet'), ('boundaries.inlet.speed', 2.0), ('boundaries.outlet.role', 'pressureOutlet'))


def add(case, m, kind, **values):
    m = S.px.row_edit(case, m, 'particles', 'injectors', 'add', kind=kind)
    row = sorted(m['px']['particles']['injectors'], key=lambda r: int(r[1:]))[-1]
    for k, v in values.items():
        m = S.set_value(case, m, 'px.particles.injectors.%s.%s' % (row, k), v)
    return m


def said(case, m, words):
    return any(words in p['message'] for p in S.problems(case, m))


def clouds(case):
    print('== particles in a flow')
    m = setup_of(case, *OPEN)
    plain = S.generate(case, m)
    m = S.set_value(case, m, 'px.particles.on', True)
    check(said(case, m, 'no injection defined'), 'without a source: said')
    m = add(case, m, 'patch')
    f = S.generate(case, m)
    check(re.search(r'^type\s+cloud;', f[CLOUD], re.M) is not None, 'solid particles: OpenFOAM\'s "cloud" (momentumCloud is not known at run time)')
    check('sphereDrag' in f[CLOUD] and 'patchName         inlet' in f[CLOUD], 'the usual drag of a sphere; the inlet is taken as the source')
    check(S.generate(case, S.set_value(case, m, 'px.particles.on', False)) == plain, 'switched off: the plain files')
    check('constant/fvModels' not in S.px.gather_list(S.Ctx(case, m), 'x') and 'type            clouds;' in f['constant/fvModels'], 'it is an fvModel')

    t = add(case, m, 'table', rows='0.5 0.5 0.5  0 0 -1  1e-4 1e-6; 0.6 0.5 0.5  0 0 0  2e-4 3e-6')
    text = S.generate(case, t)[CLOUD]
    check(text.count('coneInjection') == 2 and 'LookupTable' not in text, 'a table: a nozzle per row (OpenFOAM\'s own table model crashes)')
    check('massFlowRate      3e-06' in text, 'with the mass flow of its row')
    check(said(case, S.set_value(case, t, 'px.particles.injectors.r2.rows', '1 2 3'), '8 numbers per row'), 'a short row is an error, not a crash')

    gas = S.set_value(case, m, 'physics.flow', 'compressible')
    hot = S.set_value(case, gas, 'px.particles.kind', 'thermo')
    f = S.generate(case, hot)
    check('singlePhaseMixture' in f[CLOUD] and re.search(r'solids\s*\{\s*ash', f['constant/physicalProperties']) is not None,
          'heated particles: a solid with its specific heat (without it OpenFOAM crashes)')
    wet = S.set_value(case, gas, 'px.particles.kind', 'droplets')
    f = S.generate(case, wet)
    check('multicomponentFluid' in f['system/controlDict'] and {'0/H2O', '0/air'} <= set(f), 'drops in one gas: the gas gets a vapour')
    check(re.search(r'^type\s+reactingCloud;', f[CLOUD], re.M) is not None and 'liquidEvaporation' in f[CLOUD], 'and they evaporate')

    steady = S.set_value(case, m, 'physics.time', 'steady')
    steady = S.set_value(case, steady, 'boundaries.fixedWalls.particles', 'stick')
    text = S.generate(case, steady)[CLOUD]
    U0 = [float(x) for x in re.search(r'U0\s+\(([^)]*)\)', text).group(1).split()]
    check(max(abs(a - b) for a, b in zip(U0, (0, 0, 2))) < 1e-9, 'steady: the inlet\'s velocity as numbers (OpenFOAM forgets the field\'s name)')
    check(entry(text.replace('\n        ', '\n'), 'fixedWalls').startswith('type escape'), 'steady: stuck ones are taken out')


def dense(case):
    print('== a dense bed')
    m = setup_of(case, ('physics.flow', 'dense'), *OPEN)
    m = add(case, m, 'box', min=[0.1] * 3, max=[0.4] * 3, spacing=0.05, d=0.01)
    f = S.generate(case, m)
    check('incompressibleDenseParticleFluid' in f['system/controlDict'] and {'0/U.air'} <= set(f) and '0/U' not in f, 'the solver, its fields with the phase\'s name')
    check('ErgunWenYuDrag' in f[CLOUD] and 'sphereDrag' not in f[CLOUD], 'nothing chosen: the drag of a bed, not that of one sphere')
    check(re.search(r'packingModel\s+explicit;', f[CLOUD]) is not None and re.search(r'alpha\.air\s*\{\s*max\s+0\.9;', f['system/fvSolution']) is not None,
          'explicit packing, at most 0.9 filled (implicit packing at the same step blew up)')
    inlet = entry(f['0/U.air'], 'inlet')
    check('flowRateInletVelocity' in inlet and 'meanVelocity 2.0' in inlet and 'alpha alpha.air' in inlet, 'the speed at the inlet is that over the whole section (%s)' % inlet)
    across = S.set_value(case, S.set_value(case, m, 'boundaries.inlet.specify', 'components'), 'boundaries.inlet.velocity', [0.5, 0, 2])
    check('interstitialInletVelocity' in entry(S.generate(case, across)['0/U.air'], 'inlet'), 'also with a velocity given as a vector')
    check('pressure_inlet' in f['system/controlDict'], 'the pressure below the bed is recorded')
    check(said(case, S.set_value(case, m, 'px.particles.drag', 'sphereDrag'), 'neighbouring particles are neglected'), 'the drag of one sphere in a bed: warned')


def recorded(case):
    print('== a recorded view with particles')
    m = add(case, S.set_value(case, setup_of(case, ('physics.time', 'transient'), *OPEN), 'px.particles.on', True), 'patch')
    layers = [{'kind': 'particles', 'field': 'pt:speed', 'size': 4}, {'kind': 'slice', 'field': 'U', 'origin': [.5, .5, .5], 'normal': [0, 0, 1]}]
    m = S.set_scene(case, m, 'film', {'layers': layers, 'steps': 5})
    there = (S.addon_dir() / 'libparticleRecord.so').exists()
    text = S.generate(case, m)['system/controlDict']
    check(('type            particleRecord' in text and 'libparticleRecord.so' in text) == there and (there or said(case, m, 'needs the add-on')),
          'written with its library, or (no library built) left out with the reason')
    off = S.set_value(case, m, 'px.particles.on', False)
    check('particleRecord' not in S.generate(case, off)['system/controlDict'] and said(case, off, 'no particles in this setup'), 'no particles: left out and said')
    check(S.scene_sampled(S.Ctx(case, m), 'cloud:alpha') == ['cloud:alpha'] and S.scene_sampled(S.Ctx(case, m), 'U:x') == ['U'], 'a colon in a field\'s name is not a component')


LOG = '''Time = 0.1s

Cloud: cloud
    Current number of parcels       = 7
    Current mass in system          = 7e-06
    injector1:
        number of parcels added     = 10
        mass introduced             = 1e-05
    Parcel fate (number, mass)      : patch outlet
      - escape                      = 3, 3e-06
      - stick                       = 0, 0
    Parcel fate (number, mass)      : patch fixedWalls
      - escape                      = 0, 0
      - stick                       = 2, 2e-06

'''


def counted(case):
    print('== the Monitor\'s balance')
    m = add(case, S.set_value(case, setup_of(case, ('physics.time', 'transient'), *OPEN), 'px.particles.on', True), 'patch')
    log = case / 'log.foamRun'
    log.write_text(LOG)
    now = {s['name']: s['y'][-1] for s in P.monitors(S.Ctx(case, m), case, lambda r: r)[0]['series']}
    check(now == {'injected': 10, 'in domain': 5, 'escaped at outlet': 3, 'trapped at fixedWalls': 2}, 'injected = in domain + escaped + trapped (%s)' % now)
    with open(log, 'a') as f:
        f.write(LOG.replace('0.1s', '0.2s').replace('= 10\n', '= 12\n').replace('= 7\n', '= 9\n'))
    now = {s['name']: s['y'] for s in P.monitors(S.Ctx(case, m), case, lambda r: r)[0]['series']}
    check(now['injected'] == [10, 12] and now['in domain'] == [5, 7], 'the new part of the log is added')


def shown():
    print('== particles in the Results tab')
    try:
        import numpy as np
        import parcels
    except ImportError as e:
        print('  skipped: %s' % e)
        return
    d = {'P': np.zeros((4, 3)), 'U': np.array([[3., 4, 0]] * 4), 'active': np.array([1., 1, 0, 1]), 'age': np.array([.2, .1, .1, .3]),
         'origId': np.array([1., 1, 2, 1]), 'origProcId': np.zeros(4)}
    check(list(parcels.value(d, 'pt:speed')) == [5, 5, 0, 5], 'the speed; a stuck particle stands still')
    check(parcels.segments(d).tolist() == [[1, 0], [0, 3]], 'the path of a particle in the order of its age')
    try:
        parcels.value(d, 'pt:T')
        check(False, 'a quantity it does not have')
    except parcels.fields.PostError:
        check(True, 'a quantity it does not have is said')


def main():
    root = Path(tempfile.mkdtemp(prefix='physics_particles_'))
    try:
        case = root / 'box'
        box(case)
        clouds(case)
        dense(case)
        recorded(case)
        counted(case)
        shown()
    finally:
        shutil.rmtree(root, ignore_errors=True)
    print('%d failure%s' % (len(FAIL), '' if len(FAIL) == 1 else 's'))
    return 1 if FAIL else 0


if __name__ == '__main__':
    sys.exit(main())
