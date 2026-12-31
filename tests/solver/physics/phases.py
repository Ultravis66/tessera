#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""tools/solver/physics/euler.py and driftflux.py: several phases, and settling with one velocity for the mixture.

    tests/solver/physics/phases.py                  files and form only (no OpenFOAM), seconds
    tests/solver/physics/phases.py --run            also a few steps of every choice of the form with OpenFOAM 14 and 13
    tests/solver/physics/phases.py --run --only bed the choices whose name holds "bed"
    tests/solver/physics/phases.py --run --cores 4  four of them at once (one by default)

The numbers behind the models (hold-up of a bubble column, weight of a bed, Ergun, Richardson-Zaki, merging drops) are
compared on real meshes in docs/GUIDE.md; here every choice has to start and take a few steps."""
import os
import re
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / 'tools' / 'solver'))
sys.path.insert(0, str(HERE))
import setup as S  # noqa: E402
from same_files import box  # noqa: E402

FAIL = []
E, D = 'px.euler.', 'px.driftflux.'
A, B, G = E + 'phases.r1.', E + 'phases.r2.', E + 'pairs.r1_r2.'
OPEN = [('boundaries.inlet.role', 'sparger'), ('boundaries.outlet.role', 'phaseOutlet'), ('boundaries.fixedWalls.role', 'wall'),
        ('boundaries.orificeRegion.role', 'wall'), ('boundaries.inlet.superficial', 0.05)]
CLOSED = [('boundaries.%s.role' % p, 'wall') for p in ('inlet', 'outlet', 'fixedWalls', 'orificeRegion')]


def check(ok, what):
    print('  %-4s %s' % ('ok' if ok else 'FAIL', what), flush=True)
    if not ok:
        FAIL.append(what)


def vessel(case, *steps):
    """A box of 0.1 m and the setup made as in the form: (path, value), ('preset', module, name) or ('row', module, list, kind)."""
    box(case)
    f = case / 'constant' / 'polyMesh' / 'points'
    head, points = f.read_text().split('\n(\n', 1)
    f.write_text(head + '\n(\n' + re.sub(r'[\d.]+', lambda m: '%.9g' % (0.1 * float(m.group())), points))
    m = S.load(case)
    for s in steps:
        if s[0] == 'preset':
            m = S.px.act(case, m, s[1], 'preset_' + s[2], {}, None)[0]
        elif s[0] == 'row':
            m = S.px.row_edit(case, m, s[1], s[2], 'add', kind=s[3])
        else:
            m = S.set_value(case, m, *s)
    return m


def euler(*steps):
    return [('physics.flow', 'euler')] + list(steps)


def options(m, case, path):
    return [o[0] for s in S.form(case, m)['sections'] for f in s['fields'] if f.get('path') == path for o in f['options']]


def written_twice(case, m, what):
    """Some files have the name of another flow's (constant/phaseProperties): they are not taken for that one's leftovers."""
    S.write(case, m)
    S.write(case, S.load(case))
    gone = [n for n in S.generate(case, m) if not (case / n).is_file()]
    stale = S.stale_files(case, m)
    check(not gone and not stale, '%s written twice: every file is still there %s' % (what, gone + stale or ''))


def forms(root):
    print('== several phases: form and files')
    case = root / 'column'
    m = vessel(case, *euler(('preset', 'euler', 'bubbles'), (E + 'level', 0.06), *OPEN))
    f = S.generate(case, m)
    errors = [p['message'] for p in S.problems(case, m) if p['level'] == 'error']
    check(not errors, 'the bubble column is ready to run %s' % (errors or ''))
    need = {'0/alpha.air', '0/U.air', '0/U.water', '0/p_rgh', 'constant/phaseProperties', 'constant/physicalProperties.air', 'constant/physicalProperties.water',
            'constant/momentumTransfer', 'constant/momentumTransport.air', 'constant/g', 'system/setFieldsDict'}
    check(need <= set(f), 'the files of each phase %s' % (sorted(need - set(f)) or ''))
    check(not {'0/U', 'constant/physicalProperties', 'constant/momentumTransport'} & set(f), 'and none of one fluid')
    low = S.set_value(case, m, E + 'level', -1.0)
    check(any('bottom of the vessel' in p['message'] for p in S.problems(case, low)), 'a level below the vessel is told')
    names = S.px.gather(S.Ctx(case, m), 'results')
    check(names['alpha.air'][0].lower().startswith('volume fraction') and 'U.water' in names, 'plain names for the results: %s, %s' % (names['alpha.air'][0], names['U.water'][0]))
    check('holdUp' in f['system/controlDict'], 'the hold-up is recorded')
    lost = lambda level: any('mass conservation error' in p['message'] for p in S.problems(case, S.set_value(case, S.set_value(case, m, 'boundaries.outlet.role', 'degassing'), E + 'level', level)))
    check(lost(0.1) and not lost(0.06), 'a full vessel under a degassing surface is told: it loses liquid')
    offered = next(x for s in S.form(case, m)['sections'] for x in s['fields'] if x.get('path') == 'sceneDraft.field')['options']
    check('U.air' in [o[0] for o in offered] and 'omega.air' not in [o[0] for o in offered], 'a snapshot offers the fields that there are')
    cut = S.snapshot_draft(S.Ctx(case, m))
    check(cut['cutOrigin'] == [0.05, 0.05, 0.05] and cut['cutNormal'][2] == 0, 'and is cut upright through the middle')
    three = S.px.row_edit(case, m, 'euler', 'phases', 'add', kind='solid')
    f3 = S.generate(case, three)
    solid = next(re.search(r'alpha\.(\w+)', n).group(1) for n in f3 if n.startswith('0/alpha.') and n not in f)
    check('0/U.' + solid in f3 and 'constant/momentumTransport.' + solid in f3, 'a third phase, %s' % solid)
    written_twice(case, m, 'several phases')
    back = S.set_value(case, m, 'physics.flow', 'incompressible')
    for p, r in (('inlet', 'velocityInlet'), ('outlet', 'pressureOutlet')):
        back = S.set_value(case, back, 'boundaries.%s.role' % p, r)
    S.write(case, back)
    left = [n for n in ('0/alpha.air', '0/U.water', 'constant/phaseProperties', 'constant/momentumTransfer', 'system/setFieldsDict') if (case / n).exists()]
    check(not left, 'nothing of it is left when one fluid is chosen again %s' % (left or ''))
    boil = vessel(root / 'boil', *euler(('preset', 'euler', 'boiling'), *OPEN))
    check('eddyDiffusivity' in S.generate(root / 'boil', boil).get('constant/thermophysicalTransport.liquid', ''), 'boiling: heat follows the temperature, as in the tutorial')
    g = S.generate(root / 'boil', boil)['system/fvConstraints']
    check(all(re.search(r'phase\s+%s;\s*min\s+325\.0325;' % n, g) for n in ('gas', 'liquid')) and re.search(r'max\s+3199680', g), 'boiling: every phase is kept inside the tables of the refrigerant')
    for name, old, new in (('momentumTransport.particles', 'kineticTheoryCoeffs', 'kineticTheory'),):
        for v in ('13', '14'):
            os.environ['MESHER_OPENFOAM_VERSION'] = v
            bed = vessel(root / ('bed' + v), *euler(('preset', 'euler', 'bed'), (E + 'level', 0.05), *OPEN))
            text = S.generate(root / ('bed' + v), bed)['constant/' + name]
            check(bool(re.search(r'\n\s+%s\s*\n' % (old if v == '13' else new), text)), 'OpenFOAM %s has its own name for the dictionary of a model' % v)
    os.environ.pop('MESHER_OPENFOAM_VERSION')

    print('== settling')
    case = root / 'tank'
    m = vessel(case, ('physics.flow', 'driftflux'), ('preset', 'driftflux', 'tank'), ('boundaries.inlet.role', 'velocityInlet'), ('boundaries.outlet.role', 'pressureOutlet'),
               ('boundaries.fixedWalls.role', 'wall'), ('boundaries.orificeRegion.role', 'wall'), ('boundaries.inlet.speed', 0.01))
    f = S.generate(case, m)
    check({'0/alpha.sludge', '0/p_rgh', '0/U', 'constant/physicalProperties.sludge', 'constant/physicalProperties.water', 'constant/phaseProperties'} <= set(f), 'the files of a settling tank')
    check('BinghamPlastic' in f['constant/physicalProperties.sludge'] and 'buoyantKEpsilon' in f['constant/momentumTransport'], 'as in the tutorial dahl')
    written_twice(case, m, 'settling')
    none = S.set_value(case, S.set_value(case, m, D + 'law', 'MichaelsBolger'), D + 'alphaMax', 1.0)
    check(any('maximum packing fraction' in p['message'] for p in S.problems(case, none)), 'a law that needs the densest packing asks for it')
    fast = S.set_value(case, m, D + 'a', 1.0)
    check(any('volume fraction of 100 %' in p['message'] for p in S.problems(case, fast)), 'a warning where nothing stops the solids from packing solid')


def variants(root):
    """Every choice of the form once: {name: steps}."""
    out = {}
    bubbles = euler(('preset', 'euler', 'bubbles'), (E + 'level', 0.06), *OPEN)
    bed = euler(('preset', 'euler', 'bed'), (E + 'level', 0.05), *OPEN)
    case = root / 'choices'
    m = vessel(case, *bubbles)
    for key in ('drag', 'lift', 'wallForce', 'dispersion', 'heat'):
        for o in options(m, case, G + key):
            # (the spreading by eddies needs eddies of the carrier alone)
            out['bubbles_%s_%s' % (key, o)] = bubbles + ([(B + 'turbulence', 'kEpsilon')] if key == 'dispersion' else []) + [(G + key, o)]
    for o in options(m, case, B + 'turbulence'):
        out['bubbles_turbulence_' + o] = bubbles + [(B + 'turbulence', o)]
    for o in options(m, case, A + 'turbulence'):
        out['bubbles_gas_turbulence_' + o] = bubbles + [(B + 'turbulence', 'kEpsilon'), (A + 'turbulence', o)]
    for o in options(m, case, A + 'size'):
        out['bubbles_size_' + o] = bubbles + [(A + 'size', o)]
    pop = bubbles + [(A + 'size', 'population'), (A + 'groups', 5)]
    m = S.set_value(case, m, A + 'size', 'population')
    for key in ('coalescence', 'breakup'):
        for o in options(m, case, A + key):
            out['sizes_%s_%s' % (key, o)] = pop + [(A + key, o)]
    out['bubbles_swarm'] = bubbles + [(G + 'swarm', 1.0)]
    out['bubbles_segregated'] = bubbles + [(G + 'segregated', True), (G + 'virtualMass', False)]
    out['bubbles_water_carries'] = bubbles + [(E + 'carrier', 'r2')]
    out['bubbles_robust_faces'] = bubbles + [(E + 'accuracy', 'robust'), (E + 'faceMomentum', True)]
    out['bubbles_degassing'] = bubbles + [('boundaries.outlet.role', 'degassing'), (E + 'level', 0.2)]
    out['bubbles_and_grains'] = bubbles + [('row', 'euler', 'phases', 'solid')]
    out['bubbles_and_oil'] = bubbles + [('row', 'euler', 'phases', 'liquid')]
    case = root / 'choices_bed'
    m = vessel(case, *bed)
    for key in ('drag', 'lift'):
        for o in options(m, case, G + key):
            out['bed_%s_%s' % (key, o)] = bed + [(G + key, o)]
    for key in ('turbulence', 'friction', 'viscosity', 'conductivity', 'pressure', 'radial'):
        for o in options(m, case, A + key):
            # (Schaeffer's pressure is one for grains that are nearly packed: the form warns)
            out['bed_%s_%s' % (key, o)] = bed + ([(A + 'alphaFriction', 0.6)] if o == 'Schaeffer' else []) + [(A + key, o)]
    out['bed_equilibrium'] = bed + [(A + 'equilibrium', True)]
    out['bed_held'] = bed + [(A + 'still', True)]
    out['bed_held_heat'] = bed + [(E + 'heat', True), (A + 'still', True)]
    out['bed_heat'] = bed + [(E + 'heat', True), ('boundaries.fixedWalls.thermal', 'temperature'), ('boundaries.fixedWalls.T', 350.0)]
    out['bed_no_plate'] = bed + [('boundaries.inlet.plate', False)]
    for o in ('partial', 'slip', 'noSlip'):
        out['bed_wall_' + o] = bed + [('boundaries.fixedWalls.particles', o)]
    out['settling'] = euler(('preset', 'euler', 'settling'), *CLOSED)
    # boiling: a heated wall in slowly moving water
    boil = euler(('preset', 'euler', 'boiling'), *OPEN, ('boundaries.inlet.role', 'phaseInlet'), ('boundaries.inlet.amount_r2', 1.75), ('initial.U', [0.0, 0.0, 1.75]), ('boundaries.fixedWalls.thermal', 'flux'), ('boundaries.fixedWalls.q', 5e4))
    out['boiling'] = boil
    out['boiling_bulk'] = boil + [(E + 'change', 'bulk'), ('boundaries.fixedWalls.q', 500.0)]
    case = root / 'choices_boil'
    m = vessel(case, *boil)
    for key in ('partition', 'sites', 'departure', 'frequency'):
        for o in options(m, case, E + key):
            out['boiling_%s_%s' % (key, o)] = boil + [(E + key, o)]
    tank = [('physics.flow', 'driftflux'), ('preset', 'driftflux', 'tank'), ('boundaries.inlet.role', 'velocityInlet'), ('boundaries.outlet.role', 'pressureOutlet'),
            ('boundaries.fixedWalls.role', 'wall'), ('boundaries.orificeRegion.role', 'wall'), ('boundaries.inlet.speed', 0.01)]
    column = [('physics.flow', 'driftflux'), ('preset', 'driftflux', 'column'), *CLOSED]
    case = root / 'choices_drift'
    m = vessel(case, *tank)
    for o in options(m, case, D + 'viscosity'):
        out['tank_viscosity_' + o] = tank + [(D + 'viscosity', o)]
    for o in options(m, case, D + 'law'):
        out['column_law_' + o] = column + [(D + 'law', o)]
    for o in options(m, case, D + 'packing'):
        out['column_packing_' + o] = column + [(D + 'packing', o)]
    for o in ('laminar', 'kEpsilon', 'kOmegaSST'):
        out['tank_turbulence_' + o] = tank + [('physics.turbulence', o)]
    out['tank_level'] = tank + [(D + 'fill', 'level'), (D + 'level', 0.03)]
    return out


def one(root, name, steps, v, few=8):
    """A few steps. -> what went wrong, or ''"""
    case = root / ('%s_%s' % (name, v))
    try:
        m = vessel(case, *steps)
        dt = 1e-3 if 'px.driftflux' not in str(steps) and 'driftflux' not in str(steps) else 0.05
        m['run'].update(endTime=few * dt, deltaT=dt, writeInterval=few * dt, adjustTimeStep=False, writeFormat='ascii')
        S.write(case, m)
        before = ''.join('%s > log.%s 2>&1 && ' % (c, c) for c, _ in S.px.gather_list(S.Ctx(case, m), 'commands'))
    except Exception as e:                      # noqa: BLE001  (one choice that can not be set is one failure)
        return '%s: %s' % (type(e).__name__, e)
    r = subprocess.run(['bash', '-c', 'source /opt/openfoam%s/etc/bashrc; cd "%s" && %s nice -n 10 timeout 100 foamRun > log 2>&1' % (v, case, before)])
    if r.returncode == 0:
        shutil.rmtree(case, ignore_errors=True)
        return ''
    text = '\n'.join(p.read_text(errors='replace') for p in sorted(case.glob('log*'), reverse=True))
    at = text.find('FOAM FATAL')
    if at < 0 and '\n#3 ' in text:
        at = text.index('\n#3 ')
    return ' '.join((text[at:at + 700] if at >= 0 else (case / 'log').read_text(errors='replace')[-700:] if (case / 'log').exists() else text[-300:]).split())


def runs(root, only, cores):
    for v in ('14', '13'):
        os.environ['MESHER_OPENFOAM_VERSION'] = v
        todo = {n: s for n, s in variants(root / v).items() if not only or only in n}
        print('== OpenFOAM %s: %d set-ups, 8 steps each' % (v, len(todo)), flush=True)
        with ThreadPoolExecutor(cores) as pool:
            for name, wrong in zip(todo, pool.map(lambda n: one(root / v, n, todo[n], v), todo)):
                check(not wrong, '%s %s' % (name, wrong))
    os.environ.pop('MESHER_OPENFOAM_VERSION')


def main():
    root = Path(tempfile.mkdtemp(prefix='physics_phases_'))
    try:
        forms(root)
        if '--run' in sys.argv:
            runs(root, sys.argv[sys.argv.index('--only') + 1] if '--only' in sys.argv else '',
                 int(sys.argv[sys.argv.index('--cores') + 1]) if '--cores' in sys.argv else 1)
    finally:
        shutil.rmtree(root, ignore_errors=True)
    print('%d failure%s' % (len(FAIL), '' if len(FAIL) == 1 else 's'))
    return 1 if FAIL else 0


if __name__ == '__main__':
    sys.exit(main())
