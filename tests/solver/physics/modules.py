#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""tools/solver/physics: what a kind of physics can say, tried with two small ones made here (a flow with several phases,
an addition of particles with a film region) and with the buoyant flow that is there.

    tests/solver/physics/modules.py            files and form only (no OpenFOAM)
    tests/solver/physics/modules.py --run      also a few steps of the buoyant flow with OpenFOAM 14 and 13"""
import copy
import os
import re
import shutil
import subprocess
import sys
import tempfile
import types
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / 'tools' / 'solver'))
sys.path.insert(0, str(HERE))
import setup as S  # noqa: E402
from same_files import box  # noqa: E402

FAIL = []


def check(ok, what):
    print('  %-4s %s' % ('ok' if ok else 'FAIL', what))
    if not ok:
        FAIL.append(what)


def paths(form):
    return {f.get('path') for s in form['sections'] for f in s['fields']} | {f['path'] for b in form['boundaries'] for f in b['fields']}


def entry(text, patch):
    m = re.search(r'\n    %s\n    \{(.*?)\n    \}' % re.escape(patch), text, re.S)
    return re.sub(r'\s+', ' ', m.group(1)).strip() if m else ''


def phases():
    """A flow with a list of phases, as multiphaseEuler needs it: fields and files per phase, a boundary type of its own."""
    m = types.ModuleType('test_phases')
    m.FLOW = ('testPhases', 'Test: several phases', 'for the test only.')
    m.TIMES = ('transient',)
    m.ROLES = {'gasInlet': {'label': 'Gas inlet', 'colour': '#123456', 'patch': 'patch'}}
    m.defaults = lambda model: {'phases': {'r1': {'name': 'gas', 'd': 0.003}, 'r2': {'name': 'liquid', 'd': 0.0}}}
    names = lambda ctx: [v['name'] for _, v in S.px.rows(ctx, 'testPhases', 'phases')]     # noqa: E731

    def context(ctx):
        ctx.solver, ctx.pascal, ctx.driven = 'multiphaseEuler', True, True
        ctx.fields = ['p', 'p_rgh'] + ['%s.%s' % (f, n) for n in names(ctx) for f in ('alpha', 'U')]
        ctx.dims.update({'p_rgh': '[1 -1 -2 0 0 0 0]', **{'alpha.' + n: '[0 0 0 0 0 0 0]' for n in names(ctx)},
                         **{'U.' + n: '[0 1 -1 0 0 0 0]' for n in names(ctx)}})

    def start(ctx, init):
        init['p_rgh'] = init['p']
        for i, n in enumerate(names(ctx)):
            init['alpha.' + n], init['U.' + n] = float(i == 1), [0.0, 0.0, 0.0]

    def field_bc(ctx, field, patch, b, init):
        if field.startswith('U.') and b['role'] == 'gasInlet':
            return {'type': 'fixedValue', 'value': S.uniform([0, 0, float(b['gas'])])}
        return {'type': 'zeroGradient'}

    def files(ctx, files):
        for name in ('constant/physicalProperties', 'constant/momentumTransport'):
            for n in names(ctx):
                files['%s.%s' % (name, n)] = files[name]
            files.pop(name)

    def sections(ctx, sections):
        S.insert_section(sections, 'fluid', {'id': 'testPhases', 'title': 'Phases', 'fields': [
            f for k, v in S.px.rows(ctx, 'testPhases', 'phases')
            for f in (S.px.row_head(S._field, 'testPhases', 'phases', k, v['name']),
                      S._field('px.testPhases.phases.%s.d' % k, 'Diameter', 'number', v['d'], unit='m', min=0))]
            + [S.px.list_fields(S._field, 'testPhases', 'phases', 'Add a phase', [['gas', 'Gas']])]})

    def boundary_fields(ctx, role, fields):
        return [S.F('gas', 'Gas speed', 'number', 0.1, 'm/s')] if role == 'gasInlet' else fields

    m.context, m.start, m.field_bc, m.files, m.sections, m.boundary_fields = context, start, field_bc, files, sections, boundary_fields
    m.roles = lambda ctx: ['wall', 'gasInlet', 'pressureOutlet', 'symmetry']
    m.new_row = lambda ctx, key, kind: {'name': 'new', 'd': 0.001}
    m.commands = lambda ctx: [('setFields -region x', 'placing the phases')]
    m.results = lambda ctx: {'alpha.gas': ('Gas fraction', '-')}
    return m


def particles():
    """An addition to a flow that is there: a model in fvModels, a file of its own, a region beside the fluid."""
    m = types.ModuleType('test_particles')
    m.ADDITION = ('testParticles', 'Test: particles')
    m.fits = lambda ctx: not ctx.density_based
    m.defaults = lambda model: {'on': False, 'mass': 0.1}
    m.fv_models = lambda ctx: {'clouds': {'type': 'clouds', 'libs': S.Raw('libs            ("libfvModelsClouds.so");')}}

    def change(ctx, name, body):
        if name == 'system/fvSolution':
            body['solvers']['"film.*"'] = {'solver': 'diagonal'}
        elif name == '0/U':
            body['boundaryField']['fixedWalls'] = {'type': 'testFilmWall'}

    m.change = change
    m.files = lambda ctx, files: files.update({'constant/cloudProperties': S.foam_file('dictionary', 'constant', 'cloudProperties',
                                                                                       {'mass': float(ctx.px('testParticles')['mass'])})})
    m.context = lambda ctx: setattr(ctx, 'region_solvers', {'region0': ctx.solver, 'film': 'isothermalFilm'})
    m.region_files = lambda ctx, files: files.update({'0/film/p': files.get('0/p', files.get('0/p_rgh', ''))})
    m.sections = lambda ctx, sections: S.insert_section(sections, 'fluid', {'id': 'testParticles', 'title': 'Particles', 'fields': [
        S._field('px.testParticles.mass', 'Mass flow', 'number', ctx.px('testParticles')['mass'], unit='kg/s', min=0)]})

    def problems(ctx, roles, add):
        if float(ctx.px('testParticles')['mass']) > 1:
            add('warning', 'px.testParticles.mass', 'that is a lot of particles')
    m.problems = problems
    m.action = lambda case, model, action, body, bashrc: (model, 'did ' + action)
    return m


def setup_of(case, *settings):
    m = S.defaults(case)
    m['run']['cores'] = 1
    for p, v in settings:
        m = S.set_value(case, m, p, v)
    return m


def interface(root):
    print('== a flow and an addition of the test')
    case = root / 'box'
    box(case)
    check(not S.px.BROKEN, 'every module of tools/solver/physics loads %s' % (S.px.BROKEN or ''))
    S.px.register(phases())
    S.px.register(particles())
    m = setup_of(case, ('physics.flow', 'testPhases'))
    check(m['physics']['time'] == 'transient', 'choosing the flow sets the only time treatment it has')
    form = S.form(case, m)
    check([r[0] for r in form['roles']] == ['wall', 'pressureOutlet', 'symmetry', 'gasInlet'], 'its own boundary types are offered')
    check([o[0] for o in next(f for f in form['sections'][0]['fields'] if f['path'] == 'physics.time')['options']] == ['transient'], 'only transient is offered')
    ids = [s['id'] for s in form['sections']]
    check(ids.index('testPhases') == ids.index('fluid') + 1, 'its section stands behind the fluid')
    check(not form['ready'] and any('is not available here' in p['message'] for p in form['problems']), 'a boundary type it does not have is an error')
    m = S.set_value(case, m, 'boundaries.inlet.role', 'gasInlet')
    m = S.set_value(case, m, 'boundaries.inlet.gas', 0.25)
    m = S.set_value(case, m, 'boundaries.outlet.role', 'pressureOutlet')
    m = S.px.row_edit(case, m, 'testPhases', 'phases', 'add', kind='gas')
    m = S.set_value(case, m, 'px.testPhases.phases.r3.d', 0.002)
    files = S.generate(case, m)
    check({'0/alpha.gas', '0/U.liquid', '0/U.new', 'constant/physicalProperties.gas', 'constant/momentumTransport.liquid'} <= set(files)
          and '0/U' not in files and 'constant/physicalProperties' not in files, 'a file per phase, an added one too, none of one fluid')
    check('volVectorField' in files['0/U.gas'] and 'volScalarField' in files['0/alpha.gas'], 'the kind of field follows from its start value')
    check(entry(files['0/U.gas'], 'inlet') == 'type fixedValue; value uniform (0.0 0.0 0.25);', 'its boundary input reaches the file')
    m = S.px.row_edit(case, m, 'testPhases', 'phases', 'remove', row='r1')
    check('0/U.gas' not in S.generate(case, m) and 'px.testPhases.phases.r1.d' not in paths(S.form(case, m)), 'a row taken out is gone, also a default one')
    check(S.patch_type_changes(case, m) == {} and S.px.gather_list(S.Ctx(case, m), 'commands') == [('setFields -region x', 'placing the phases')],
          'commands before the first step')

    m = setup_of(case, ('boundaries.inlet.role', 'velocityInlet'), ('boundaries.outlet.role', 'pressureOutlet'))
    plain = S.generate(case, m)
    check('px' not in m, 'nothing of the modules is in the setup of a plain flow')
    m = S.set_value(case, m, 'px.testParticles.on', True)
    m = S.set_value(case, m, 'px.testParticles.mass', 2.5)
    files = S.generate(case, m)
    check(set(files) - set(plain) == {'constant/fvModels', 'constant/cloudProperties', '0/film/p'}, 'an addition brings its files beside those of the flow')
    check('type            clouds;' in files['constant/fvModels'] and '"film.*"' in files['system/fvSolution'] and 'testFilmWall' in files['0/U'],
          'it adds a model, a solver setting and a wall condition')
    check(re.search(r'regionSolvers\s*\{\s*region0\s+incompressibleFluid;\s*film\s+isothermalFilm;', files['system/controlDict']) is not None, 'a region with its own solver')
    check(any('a lot of particles' in p['message'] for p in S.problems(case, m)), 'its warnings are shown')
    check(S.px.act(case, m, 'testParticles', 'fill', {}, '')[1] == 'did fill', 'its button works')
    gas = S.set_value(case, m, 'physics.flow', 'compressible')
    check('type            clouds;' in S.generate(case, gas)['constant/fvModels'], 'the same addition in a gas')
    sup = S.set_value(case, m, 'physics.flow', 'supersonic')
    check('px.testParticles.on' not in paths(S.form(case, sup)) and any('not compatible with this flow model' in p['message'] for p in S.problems(case, sup)),
          'left out, and said so, where it does not fit')
    back = S.set_value(case, m, 'px.testParticles.on', False)
    check(S.generate(case, back) == plain, 'switched off: the plain files again')
    S.px.unregister('testPhases')
    S.px.unregister('testParticles')


def cavity(case, n=4, *more):
    """The box, 2 cm wide, as a closed cavity: x = 0 hot, z = 1 cold, the rest insulated. (Rayleigh number 2e4: a steady
    laminar flow exists. In a box of 1 m, 3e9, it does not, and a steady run gives nonsense without stopping.)"""
    box(case, n)
    f = case / 'constant' / 'polyMesh' / 'points'
    head, points = f.read_text().split('\n(\n', 1)
    f.write_text(head + '\n(\n' + re.sub(r'[\d.]+', lambda m: '%.9g' % (0.02 * float(m.group())), points))
    return setup_of(case, ('physics.flow', 'buoyant'), ('physics.turbulence', 'laminar'), ('initial.T', 300.0),
                    *[('boundaries.%s.role' % p, 'wall') for p in ('inlet', 'outlet')],
                    ('boundaries.orificeRegion.thermal', 'temperature'), ('boundaries.orificeRegion.T', 310.0),
                    ('boundaries.outlet.thermal', 'temperature'), ('boundaries.outlet.T', 290.0), *more)


def supersonic(root):
    print('== supersonic flow in real time')
    case = root / 'shock'
    box(case, 4)
    m = setup_of(case, ('physics.flow', 'supersonic'), ('physics.turbulence', 'WALE'))
    check(m['physics']['time'] == 'transient' and m['run']['maxCo'] == 0.2, 'explicit time steps: a Courant number of 0.2')
    check(S.set_value(case, m, 'physics.flow', 'incompressible')['run']['maxCo'] == 1.0, 'and the usual 1 again without it')
    mine = S.set_value(case, S.set_value(case, m, 'run.maxCo', 0.9), 'physics.turbulence', 'laminar')
    check(mine['run']['maxCo'] == 0.9 and any(p['where'] == 'run.maxCo' and p.get('risk') for p in S.problems(case, mine)), 'a larger one stays, with a warning')
    check('"().*"' not in S.generate(case, m)['system/fvSolution'], 'no solver for fields that a model without equations does not have')


def buoyant(root):
    print('== buoyant flow')
    case = root / 'cavity'
    m = cavity(case)
    check(m['initial']['p'] == 101325.0, 'a gas: absolute pressure')
    f = S.generate(case, m)
    check({'0/p', '0/p_rgh', '0/T', '0/U', 'constant/g'} <= set(f), 'the files: p, p_rgh, T, U, g')
    check(entry(f['0/p'], 'fixedWalls').startswith('type calculated') and entry(f['0/p_rgh'], 'fixedWalls').startswith('type fixedFluxPressure'), 'the pressures on a wall')
    check('perfectGas' in f['constant/physicalProperties'] and 'heRhoThermo' in f['constant/physicalProperties'], 'the density of a gas')
    check(re.search(r'\n    p\n', f['system/fvSolution']) is None and 'p_rghFinal' in f['system/fvSolution'], 'fvSolution solves p_rgh, not p')
    check('limitPressure' not in f['system/fvConstraints'], 'no limit on p')
    b = S.set_value(case, m, 'px.buoyant.law', 'boussinesq')
    fb = S.generate(case, b)
    check(b['initial']['p'] == 0.0 and 'Boussinesq' in fb['constant/physicalProperties'] and 'sensibleInternalEnergy' in fb['constant/physicalProperties'],
          'Boussinesq: the pressure a level, the energy as internal energy')
    check('"(U|e)"' in fb['system/fvSolution'], 'the energy equation is that of e')
    check(m['numerics']['relaxU'] == 0.3 and m['numerics']['relaxP'] == 0.7, 'the relaxation a buoyant flow needs')
    back = S.set_value(case, b, 'physics.flow', 'incompressible')
    check(back['numerics']['relaxU'] == 0.7 and back['numerics']['relaxP'] == 0.3, 'and the usual one again without it')
    check(m['physics']['time'] == 'pseudo' and back['physics']['time'] == 'steady', 'marched in pseudo-time unless somebody chooses otherwise, plain steady again without it')
    kept = S.set_value(case, S.set_value(case, m, 'physics.time', 'transient'), 'physics.flow', 'incompressible')
    check(kept['physics']['time'] == 'transient', 'a kind of run somebody chose stays')

    def said(*settings):
        q = m
        for path, v in settings:
            q = S.set_value(case, q, path, v)
        return {(p['where'], p['level']) for p in S.problems(case, q)}
    check(('physics.time', 'warning') in said(('physics.time', 'steady'), ('physics.turbulence', 'kOmegaSST')) and
          not {('physics.time', 'warning'), ('initial.T', 'warning')} & said(), 'a warning for a turbulent plain steady run, none otherwise')
    check(('initial.T', 'warning') in said(('initial.T', 280.0)), 'a warning when a closed box starts colder than its walls')
    check(('boundaries', 'warning') in said(('boundaries.orificeRegion.T', 300.0), ('boundaries.outlet.T', 300.0)) and ('boundaries', 'warning') not in said(),
          'a warning when every wall has the starting temperature')
    check('constant/g' not in S.generate(case, S.set_value(case, back, 'physics.fluid', 'air')), 'back to one fluid without gravity')


def runs(root):
    for v in ('14', '13'):
        os.environ['MESHER_OPENFOAM_VERSION'] = v
        for law in ('gas', 'boussinesq'):
            for time in ('transient', 'steady', 'pseudo'):
                case = root / ('run_%s_%s_%s' % (v, law, time))
                m = cavity(case, 16, ('px.buoyant.law', law), ('physics.time', time))
                m['px'].setdefault('buoyant', {}).update(T0=300.0)
                m['run'].update(iterations=600, writeEvery=600, endTime=6.0, deltaT=0.02, writeInterval=6.0, adjustTimeStep=False, writeFormat='ascii')
                S.write(case, m)
                r = subprocess.run(['bash', '-c', 'source /opt/openfoam%s/etc/bashrc; cd "%s" && timeout 100 foamRun > log 2>&1' % (v, case)])
                log = (case / 'log').read_text()
                last = max((d for d in case.iterdir() if re.match(r'^[1-9][\d.]*$', d.name)), key=lambda d: float(d.name), default=None)
                up = None
                if r.returncode == 0 and last:
                    text = (last / 'U').read_text()
                    U = re.findall(r'\(([-\d.e+]+) ([-\d.e+]+) ([-\d.e+]+)\)', text[text.index('internalField'):text.index('boundaryField')])
                    n = 16
                    up = sum(float(U[0 + n * (n // 2 + n * k)][2]) for k in range(4, 12)) / 8          # beside the hot wall
                check(up is not None and 0.0175 < up < 0.0200, 'OpenFOAM %s, %s, %s: the air beside the hot wall rises with 0.0175 to 0.0200 m/s (%s)' % (v, law, time, up and '%.4f' % up))
                if up is None:
                    print('\n'.join(log.splitlines()[-25:]))
    os.environ.pop('MESHER_OPENFOAM_VERSION')


def main():
    root = Path(tempfile.mkdtemp(prefix='physics_modules_'))
    try:
        interface(root)
        supersonic(root)
        buoyant(root)
        if '--run' in sys.argv:
            runs(root)
    finally:
        shutil.rmtree(root, ignore_errors=True)
    print('%d failure%s' % (len(FAIL), '' if len(FAIL) == 1 else 's'))
    return 1 if FAIL else 0


if __name__ == '__main__':
    sys.exit(main())
