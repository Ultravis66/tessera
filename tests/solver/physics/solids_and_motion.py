#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Solids, stress in a solid, several bodies, prescribed motions and a mesh refined on the way (tools/solver/physics: solid,
solidstress, bodies, meshmotion, refine) on a small box of cells.

    tests/solver/physics/solids_and_motion.py            files and form only (no OpenFOAM)
    tests/solver/physics/solids_and_motion.py --run      also short runs with OpenFOAM 14 and 13 against exact values"""
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / 'tools' / 'solver'))
sys.path.insert(0, str(HERE))
import extras  # noqa: E402
import formulas  # noqa: E402
import setup as S  # noqa: E402
import bodies as B  # noqa: E402
from physics import refine as REFINE  # noqa: E402
from modules import FAIL, check, entry, paths  # noqa: E402
from same_files import box  # noqa: E402


def make(case, values, rows=(), **kw):
    """A box with these values, given in the order a person would."""
    shutil.rmtree(case, ignore_errors=True)
    box(case, **kw)
    m = S.load(case)
    for path, v in values:
        if path.startswith('+'):                                     # '+module.list', kind: a row more
            m = S.px.row_edit(case, m, *path[1:].split('.'), 'add', v)
        else:
            m = S.set_value(case, m, path, v)
    return m


SOLID = [('physics.flow', 'solid'), ('px.solid.material', 'steel'), ('boundaries.inlet.role', 'wall'), ('boundaries.outlet.role', 'wall'),
         ('boundaries.inlet.thermal', 'temperature'), ('boundaries.inlet.T', 400), ('boundaries.outlet.thermal', 'convection'), ('boundaries.outlet.h', 100), ('boundaries.outlet.Ta', 300)]
E, NU, LOAD = 2e11, 0.3, 1e6
STRESS = [('physics.flow', 'solidstress'), ('px.solidstress.E', E), ('px.solidstress.nu', NU), ('px.solidstress.rho', 7854), ('boundaries.inlet.role', 'symmetry'),
          ('boundaries.outlet.role', 'wall'), ('boundaries.outlet.load', 'traction'), ('boundaries.outlet.traction', [0, 0, LOAD]), ('boundaries.orificeRegion.role', 'symmetry')]
FLOW = [('physics.time', 'transient'), ('physics.turbulence', 'laminar')]
VOF = [('physics.flow', 'vof')]


def files(root):
    case = root / 'case'
    for v in ('14', '13'):
        os.environ['MESHER_OPENFOAM_VERSION'] = v
        print('OpenFOAM ' + v)
        m = make(case, SOLID)
        f = S.generate(case, m)
        check(re.search(r'\bsolver\s+solid;', f['system/controlDict']) and '0/T' in f and '0/U' not in f and '0/p' not in f, 'heat in a solid: the solid module, a temperature, no flow fields')
        check('externalTemperature' in entry(f['0/T'], 'outlet') and 'fixedValue' in entry(f['0/T'], 'inlet'), 'cooled by the air outside, and held at a temperature')
        check(not [p for p in S.problems(case, m) if p['level'] == 'error'], 'nothing is missing')
        m = make(case, STRESS)
        f = S.generate(case, m)
        check(re.search(r'\bsolver\s+solidDisplacement;', f['system/controlDict']) and 'tractionDisplacement' in entry(f['0/D'], 'outlet') and 'symmetry' in entry(f['0/D'], 'inlet'),
              'stress in a solid: the solidDisplacement module, a pull and a face of symmetry')
        check('leastSquares' in f['system/fvSchemes'] and 'limited corrected 0.33' not in f['system/fvSchemes'], 'its strain is corrected in full on slanted faces')
        check(any('not constrained' in p['message'] for p in S.problems(case, S.set_value(case, S.set_value(case, m, 'boundaries.inlet.role', 'wall'), 'boundaries.orificeRegion.role', 'wall'))),
              'a body that nothing holds: said beforehand')

        m = make(case, [('physics.flow', 'compressible'), ('physics.fluid', 'water'), ('physics.densityLaw', 'constant'), ('physics.turbulence', 'laminar'), ('px.regions.solid.kind', 'porous')], solid=True)
        s = S.defaults(case) and S.generate(case, m)
        check('porous' in s['constant/solid/fvModels'] and re.search(r'cellZone\s+solid;', s['constant/solid/fvModels']) and '0/solid/U' in s, 'a region that a second fluid seeps through')
        for q in ('inlet', 'outlet'):
            for p in ('boundaries.%s.role', 'px.regions.solid.fluid.boundaries.%s.role'):
                m = S.set_value(case, m, p % q, 'velocityInlet' if q == 'inlet' else 'pressureOutlet')
        S.write(case, m)
        check('solid' in (case / 'constant' / 'solid' / 'polyMesh' / 'cellZones').read_text() and '64' in (case / 'constant' / 'solid' / 'polyMesh' / 'cellZones').read_text(),
              'its mesh gets the zone of all its cells the porosity needs')

        for path, value in (('physics.flow', 'buoyant'), ('px.regions.solid.fluid.physics.flow', 'buoyant'), ('boundaries.inlet.role', 'totalPressureInlet'),
                            ('px.regions.solid.fluid.boundaries.inlet.role', 'totalPressureInlet')):
            m = S.set_value(case, m, path, value)
        S.write(case, m)
        put = formulas.apply(case, say=lambda q: None) if extras.prerun(case, m) else []
        check(len(put) == 4 and all((case / '0' / r / 'p_rgh').read_text().count('nonuniform') == 2 for r in ('', 'solid')), 'two fluids with openings: the pressure outside falls with height in both')

        a, b = 'px.bodies.bodies.r1.', 'px.bodies.bodies.r2.'
        two = FLOW + [('px.bodies.on', True), ('+bodies.bodies', 'hinge'), ('+bodies.bodies', 'hinge'), (a + 'patches', ['orificeRegion']), (a + 'outer', 0.3),
                      (b + 'patches', ['fixedWalls']), (b + 'outer', 0.3), (b + 'parent', 'body1'), ('+bodies.links', 'spring')]
        m = make(case, two)
        f = S.generate(case, m)
        d = f['constant/dynamicMeshDict']
        check('rigidBodyMotion' in d and d.index('body1') < d.index('body2') and re.search(r'body2\s*\{[^}]*parent\s+body1;', d) and 'linearSpring' in d, 'two linked bodies and a spring')
        check(('0/pointDisplacement' in f) == (v == '13'), 'the displacement of the points is a file with 13 only')
        check('movingWallVelocity' in entry(f['0/U'], 'orificeRegion'), 'their walls take the flow along')
        phi = lambda m: re.search(r'correctPhi\s+(\w+);', S.generate(case, m)['system/fvSolution']).group(1)                      # noqa: E731
        shut = make(case, [('physics.flow', 'compressible'), ('physics.densityLaw', 'constant'), ('boundaries.inlet.role', 'wall'), ('boundaries.outlet.role', 'wall')] + two)
        check(phi(m) == 'yes' and phi(shut) == 'no', 'a liquid in a closed box: no correction of the fluxes, which has no level there')
        errors = lambda m: ' '.join(p['message'] for p in S.problems(case, m) if p['level'] == 'error')                          # noqa: E731
        one = [('physics.bodyMotion', True), ('physics.bodyPatches', ['orificeRegion']), ('physics.bodyInner', 0.1), ('physics.bodyOuter', 0.4)]
        alone = make(case, [('physics.flow', 'compressible'), ('physics.densityLaw', 'constant')] + FLOW + one)
        check('Multiple flow-driven bodies' in errors(alone), 'the single body in a flow with energy: refused, with the name of what to use')
        dense = make(case, [('physics.flow', 'dense')] + one)
        check('dense particulate flow' in errors(dense), 'a body moved by a dense bed of particles: refused (the solver stopped at once)')
        turned = make(case, [('physics.flow', 'dense'), ('physics.rotation', True), ('physics.rotationMethod', 'walls'), ('physics.rotationPatches', ['orificeRegion']), ('physics.rotationRpm', 60.0)])
        there, S.ADDON_ROOT = S.ADDON_ROOT, root / 'addons'                  # (the add-on that moves the walls is only looked for)
        S.addon_dir().mkdir(parents=True, exist_ok=True)
        (S.addon_dir() / 'libprescribedBodyMotion.so').touch()
        check('0/pointMotionU' in S.generate(case, turned), 'walls moved in a dense bed: the motion of the points keeps its name')
        S.ADDON_ROOT = there
        m = S.set_value(case, m, a + 'parent', 'body2')
        check(any('closed loop' in p['message'] for p in S.problems(case, m)), 'bodies that hang on each other in a ring: refused')

        t = 'px.motion.motions.r1.'
        for kind, word in (('linear', 'linearMotion'), ('swing', 'oscillatingLinearMotion'), ('turn', 'rotatingMotion'), ('rock', 'oscillatingRotatingMotion'), ('table', 'sixDoFMotion'), ('ship', 'SDA')):
            m = make(case, FLOW + [('px.motion.on', True), ('+motion.motions', kind), (t + 'what', 'mesh')])
            f = S.generate(case, m)
            check(word in f['constant/dynamicMeshDict'], 'the whole mesh moved: ' + kind)
        m = make(case, FLOW + [('px.motion.on', True), ('+motion.motions', 'swing'), (t + 'patches', ['orificeRegion']), (t + 'amplitude', [0.02, 0, 0])])
        f = S.generate(case, m)
        check('displacementLaplacian' in f['constant/dynamicMeshDict'] and 'MotionDisplacement' in entry(f['0/pointDisplacement'], 'orificeRegion'), 'a wall moved, the mesh stretches')

        m = make(case, FLOW + [('px.frozen.on', True)])
        f = S.generate(case, m)['system/controlDict']
        check(re.search(r'solver\s+functions;', f) and re.search(r'subSolver\s+incompressibleFluid;', f) and any('contain no flow field' in p['message'] for p in S.problems(case, m)),
              'the flow kept as it is; without one in the start values: said')

        m = make(case, VOF + [('px.refine.on', True)])
        f = S.generate(case, m)
        check(re.search(r'type\s+(refiner|levelRefiner);', f['constant/dynamicMeshDict']) and 'refinementHistory' in f['system/decomposeParDict'], 'refined at the surface; the split cells of one family stay together')
        m = S.set_value(case, m, 'px.refine.balance', True)
        S.write(case, m)
        S.write(case, m)                                             # (a second time: not a second patch)
        pats = S.read_patches(case)
        check([p['name'] for p in pats if p['type'] == 'internal'] == ['internal'] and entry((case / '0' / 'U').read_text(), 'internal') == 'type internal;',
              'cells shared out again on the way: the mesh gets the empty patch OpenFOAM needs for it')
        ctx = S.Ctx(case, m)
        check(REFINE.split_cells(ctx) == (64, 64), 'all 64 cells of a box can be split')
    s = B.states('Time = 0.1s\nRigid-body motion of the arm\n    Centre of rotation: (1 2 3)\n    Orientation: (1 0 0 0 1 0 0 0 1)\nTime = 0.2s\nRigid-body motion of the arm\n'
                 '    Centre of rotation: (9 9 9)\nRigid-body motion of the arm\n    Centre of rotation: (1 2 4)\n')
    check(s['arm']['time'] == [0.1, 0.2] and s['arm']['centre'][1] == [1, 2, 4], 'the state of a body is read from the log: the last one of a time step')
    os.environ.pop('MESHER_OPENFOAM_VERSION')


def phases_that_move(root):
    """Several phases and settling with a moving or finer mesh: the form is drawn, each phase follows the wall."""
    case = root / 'phases'
    field = lambda m, path: next((f for s in S.form(case, m)['sections'] for f in s['fields'] if f.get('path') == path), None)      # noqa: E731
    walls = [('boundaries.%s.role' % n, 'wall') for n in ('inlet', 'outlet', 'fixedWalls', 'orificeRegion')]
    for flow, preset, names in (('euler', 'bed', ('U.air', 'U.particles')), ('driftflux', 'column', ('U',))):
        m = S.px.act(case, make(case, [('physics.flow', flow)]), flow, 'preset_' + preset, {}, None)[0]
        check((field(m, 'px.bodies.on') is not None) == (flow == 'driftflux'), '%s: bodies moved by the flow %s' % (flow, 'are offered' if flow == 'driftflux' else 'are not offered'))
        for path, x in walls + [('px.motion.on', True)]:
            m = S.set_value(case, m, path, x)
        m = S.px.row_edit(case, m, 'motion', 'motions', 'add', 'swing')
        for path, x in (('patches', ['orificeRegion']), ('amplitude', [0.05, 0, 0]), ('frequency', 1.0)):
            m = S.set_value(case, m, 'px.motion.motions.r1.' + path, x)
        out = S.generate(case, m)
        got = [re.search(r'\n    orificeRegion\s*\{\s*type\s+(\w+);', out['0/' + n]).group(1) for n in names]
        check(got[0] == 'movingWallVelocity' and got[-1] == ('movingWallSlipVelocity' if flow == 'euler' else got[0]), '%s: at a moved wall %s' % (flow, ', '.join('%s %s' % x for x in zip(names, got))))
        told = [q['message'] for q in S.problems(case, m) if q['where'] == 'boundaries.orificeRegion.particles']
        check(len(told) == (flow == 'euler'), '%s: %s' % (flow, 'the friction of the grains there is told' if told else 'nothing to tell'))
        m = S.set_value(case, S.set_value(case, m, 'px.motion.on', False), 'px.refine.on', True)
        ids = [o[0] for o in field(m, 'px.refine.field')['options']]
        known = set(S.Ctx(case, m).fields)
        wrong = [x for x in ids if x.replace('steep ', '') not in known or x.startswith('U')]
        check(ids and not wrong, '%s: the mesh can follow %d quantities, all of them there %s' % (flow, len(ids), wrong or ''))
    m = make(case, FLOW + [('boundaries.orificeRegion.motion', 'slip'), ('px.motion.on', True), ('+motion.motions', 'swing'), ('px.motion.motions.r1.patches', ['orificeRegion'])])
    check('movingWallSlipVelocity' in S.generate(case, m)['0/U'], 'a moved wall the flow slides along pushes it aside')


def solve(case, v, m, first='', **run):
    m['run'].update(writeFormat='ascii', **run)
    S.write(case, m)
    r = subprocess.run(['bash', '-c', 'source /opt/openfoam%s/etc/bashrc; cd "%s" && %stimeout 100 foamRun > log 2>&1' % (v, case, first)])
    last = max((d for d in case.iterdir() if re.match(r'^\d[\d.]*$', d.name) and d.name != '0'), key=lambda d: float(d.name), default=None)
    if r.returncode or last is None:
        print('\n'.join((case / 'log').read_text().splitlines()[-25:]))
        return None
    return last


def cells(folder, name):
    text = (folder / name).read_text()
    text = text[text.index('internalField'):text.index('boundaryField')]
    rows = re.findall(r'\(([-\d.e+ ]+)\)', text)
    return [[float(x) for x in r.split()] for r in rows] if rows else [float(x) for x in re.search(r'\(([^()]*)\)', text).group(1).split()]


def runs(root):
    case = root / 'run'
    for v in ('14', '13'):
        os.environ['MESHER_OPENFOAM_VERSION'] = v
        print('OpenFOAM ' + v)
        m = make(case, SOLID + [('px.solid.material', 'steel')])
        d = solve(case, v, m, iterations=200, writeEvery=200)
        k = float(re.search(r'\bkappa\s*\{[^}]*value\s+([\d.eE+-]+)', S.generate(case, m)['constant/physicalProperties']).group(1))
        want = 400 - 100 / (1 + k / 100) * 0.875                      # one metre of steel, cooled at the far end; the last cell is at 0.875 m
        got = cells(d, 'T')[-1] if d else 0
        check(abs(got - want) < 0.02, 'heat through a bar: %.3f K in the last cell, exact %.3f' % (got, want))
        d = solve(case, v, make(case, STRESS), iterations=300, writeEvery=300)
        u, s = (cells(d, 'D')[-1], cells(d, 'sigma')[-1]) if d else ([0] * 3, [0] * 6)
        check(abs(u[2] / (LOAD / E * 0.875) - 1) < 1e-3 and abs(u[0] / (-NU * LOAD / E * 0.875) - 1) < 1e-3 and abs(s[5] / LOAD - 1) < 1e-3,
              'a bar pulled: longer by %.4e m at the last cell (exact %.4e), stress %.5g Pa' % (u[2], LOAD / E * 0.875, s[5]))
        t = 'px.motion.motions.r1.'
        m = make(case, FLOW + [('px.motion.on', True), ('+motion.motions', 'swing'), ('px.motion.dry', True), (t + 'patches', ['orificeRegion']), (t + 'amplitude', [0.05, 0, 0]), (t + 'frequency', 1.0)])
        d = solve(case, v, m, endTime=0.25, deltaT=0.05, writeInterval=0.25, adjustTimeStep=False)
        # the points of that wall, in the order of box(): every fifth one; those on its rim belong to the other walls as well
        x = [p[0] for p in points(d / 'polyMesh' / 'points')][::5] if d else [0]
        check(abs(max(x) - 0.05) < 1e-6, 'a wall swung out by its amplitude after a quarter of the period, no flow solved (%.6f m)' % max(x))
        u = 'px.motion.motions.r2.'
        for what, extra, rows, want in (
                ('two motions of the whole mesh put together', [(t + 'what', 'mesh'), (t + 'velocity', [0.2, 0, 0]), (u + 'what', 'mesh'), (u + 'amplitude', [0, 0.05, 0]), (u + 'frequency', 1.0)],
                 ('linear', 'swing'), [0.05, 0.05, 0]),
                ('two motions of one wall put together', [(t + 'patches', ['orificeRegion']), (t + 'velocity', [0.2, 0, 0]), (u + 'patches', ['orificeRegion']), (u + 'amplitude', [0.01, 0, 0]),
                                                          (u + 'frequency', 1.0)], ('linear', 'swing'), [0.06, 0, 0]),
                ('a table: travel, and a quarter turn about z', [(t + 'what', 'mesh'), (t + 'table', '0 0 0 0 0 0 0, 0.25 0 0 0.1 0 0 90')], ('table',), 'turned'),
                ('a ship in waves', [(t + 'what', 'mesh'), (t + 'heave', 0.1), (t + 'period', 1.0), (t + 'naturalPeriod', 1.0)], ('ship',), None)):
            m = make(case, FLOW + [('px.motion.on', True)] + [('+motion.motions', k) for k in rows] + [('px.motion.dry', True)] + extra)
            d = solve(case, v, m, endTime=0.25, deltaT=0.05, writeInterval=0.25, adjustTimeStep=False)
            now = points(d / 'polyMesh' / 'points') if d and (d / 'polyMesh' / 'points').exists() else None
            then = points(case / 'constant' / 'polyMesh' / 'points')
            if now is None:
                check(False, what + ': the mesh did not move')
                continue
            top = [max(p[k] for p in then) for k in range(3)]                # (the rim of a wall belongs to the walls that stand still)
            pairs = [(p, q) for p, q in zip(then, now) if 'wall' not in what or p[0] == 0 and 0 < p[1] < top[1] and 0 < p[2] < top[2]]
            if want == 'turned':
                off = max(abs(q[0] + p[1]) + abs(q[1] - p[0]) + abs(q[2] - p[2] - 0.1) for p, q in pairs)
            elif want:
                off = max(abs(q[k] - p[k] - want[k]) for p, q in pairs for k in range(3))
            else:
                off = 0 if max(abs(q[k] - p[k]) for p, q in pairs for k in range(3)) > 1e-3 else 1
            check(off < 1e-6, '%s (points off by %.1e m)' % (what, off))
        m = make(case, FLOW + [('px.frozen.on', True), ('initial.U', [0, 0, 1]), ('boundaries.inlet.role', 'velocityInlet'), ('boundaries.inlet.speed', 1),
                              ('boundaries.outlet.role', 'pressureOutlet')])
        d = solve(case, v, m, endTime=1, deltaT=0.1, writeInterval=1, adjustTimeStep=False)
        check(d is not None and len(re.findall(r'^Time = ', (case / 'log').read_text(), re.M)) == 10 and 'Solving for' not in (case / 'log').read_text(),
              'the flow kept as it is: ten steps in time and nothing solved')
        m = make(case, VOF + [('px.refine.on', True), ('px.refine.every', 1), ('px.refine.lower', 0.5), ('px.refine.upper', 2), ('initial.fill', 'none'), ('initial.regions', 1), ('initial.region1.shape', 'box'), ('initial.region1.fluid', 'phase1'),
                              ('initial.region1.min', [-1, -1, -1]), ('initial.region1.max', [2, 2, 0.45])])
        d = solve(case, v, m, 'setFields > log.set 2>&1 && ', endTime=0.004, deltaT=0.001, writeInterval=0.004, adjustTimeStep=False)
        n = int(re.search(r'nCells:\s*(\d+)', (d / 'polyMesh' / 'owner').read_text()).group(1)) if d and (d / 'polyMesh' / 'owner').exists() else 0
        check(n == 400, 'refined where the water is while it runs: %d cells from 64 (48 of them split in eight: 400)' % n)
    os.environ.pop('MESHER_OPENFOAM_VERSION')


def points(f):
    return [[float(x) for x in r.split()] for r in re.findall(r'\(([-\d.e+]+ [-\d.e+]+ [-\d.e+]+)\)', f.read_text())]


def main():
    root = Path(tempfile.mkdtemp(prefix='solids_and_motion_'))
    try:
        files(root)
        phases_that_move(root)
        if '--run' in sys.argv:
            runs(root)
    finally:
        shutil.rmtree(root, ignore_errors=True)
    print('%d failure%s' % (len(FAIL), '' if len(FAIL) == 1 else 's'))
    return 1 if FAIL else 0


if __name__ == '__main__':
    sys.exit(main())
