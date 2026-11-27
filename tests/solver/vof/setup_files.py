#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Files-only test of two fluids with a free surface (physics.flow 'vof'): what tools/solver/setup.py writes, what
problems() refuses, what the form shows, for OpenFOAM 14 and 13; and that every other flow type writes the same files
as before. No solver runs (setFields, a pre-processing tool, runs on the written files to check where it puts the
fluids); blockMesh makes a small box mesh.

    tests/solver/vof/setup_files.py [--against REF] [--out DIR]

--against REF: the git revision whose tools/solver/setup.py the other flow types are compared with (default: where
this branch left cfmesh-v2, git merge-base HEAD cfmesh-v2): every variant of tests/solver/run_matrix.py but the conjugate heat transfer
ones, on the mesh of that test (SOLVER_TEST_MESH or work/regression/runs/singleOrifice), must give the same files
byte for byte. Skipped (and said so) where that mesh is missing. Exits 1 on a failure."""
import argparse, copy, importlib.util, json, os, re, shutil, subprocess, sys, tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
# the copy of the earlier setup code is loaded from a temporary folder: it finds the add-ons through this
os.environ.setdefault('MESHER_OF_MODELS', str(REPO / 'work' / 'of_models'))
sys.path.insert(0, str(REPO / 'tools' / 'solver'))
sys.path.insert(0, str(REPO / 'tools' / 'summary'))
import setup as S  # noqa: E402

FAIL = []


def check(cond, what):
    print('  %-4s %s' % ('ok' if cond else 'FAIL', what))
    if not cond:
        FAIL.append(what)
    return cond


def bashrc(v):
    return '/opt/openfoam%s/etc/bashrc' % v


def make_mesh(case, v, top='patch'):
    (case / 'system').mkdir(parents=True, exist_ok=True)
    head = 'FoamFile { format ascii; class dictionary; object %s; }\n'
    (case / 'system' / 'controlDict').write_text(head % 'controlDict' + 'application blockMesh;\nstartTime 0;\nendTime 1;\ndeltaT 1;\nwriteControl timeStep;\nwriteInterval 1;\n')
    (case / 'system' / 'blockMeshDict').write_text(head % 'blockMeshDict' + """convertToMeters 1;
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1));
blocks (hex (0 1 2 3 4 5 6 7) (4 4 4) simpleGrading (1 1 1));
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    top { type %s; faces ((4 5 6 7)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2) (0 3 2 1)); }
);
""" % top)
    r = subprocess.run(['bash', '-c', 'source %s >/dev/null 2>&1; cd "%s" && blockMesh > log.blockMesh 2>&1' % (bashrc(v), case)])
    if r.returncode:
        sys.exit('blockMesh failed in %s' % case)
    (case / 'system' / 'controlDict').unlink()


def fresh(case):
    (case / S.SETUP_FILE).unlink(missing_ok=True)
    return S.load(case)


def apply(case, m, settings):
    for p, v in settings:
        m = S.set_value(case, m, p, v)
    return m


def body(text):
    return text[text.find('FoamFile'):] if 'FoamFile' in text else text


def entry(text, patch):
    m = re.search(r'\n    %s\n    \{(.*?)\n    \}' % re.escape(patch), text, re.S)
    return re.sub(r'\s+', ' ', m.group(1)).strip() if m else ''


def internal(path):
    t = Path(path).read_text()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\d+\s*\((.*?)\)\s*;', t, re.S)
    if m:
        return [float(x) for x in m.group(1).split()]
    return float(re.search(r'internalField\s+uniform\s+([-\d.eE+]+)', t).group(1))


def patch_values(path, patch):
    t = Path(path).read_text()
    m = re.search(r'\n\s*%s\s*\{(.*?)\}' % re.escape(patch), t, re.S)
    blk = m.group(1)
    n = re.search(r'value\s+nonuniform\s+List<scalar>\s*\d+\s*\((.*?)\)', blk, re.S)
    if n:
        return [float(x) for x in n.group(1).split()]
    return [float(re.search(r'value\s+uniform\s+([-\d.eE+]+)', blk).group(1))]


VOF = [('physics.flow', 'vof'), ('boundaries.inlet.role', 'velocityInlet'), ('boundaries.outlet.role', 'pressureOutlet'),
       ('boundaries.top.role', 'atmosphere'), ('boundaries.walls.role', 'wall'), ('initial.fillLevel', 0.5)]


def vof_files(v, root):
    tag = 'OF%s' % v
    os.environ['MESHER_OPENFOAM_VERSION'] = v
    case = root / ('box' + v)
    shutil.rmtree(case, ignore_errors=True)
    make_mesh(case, v)
    print('== %s: the files of two fluids with a free surface' % tag)
    m = apply(case, fresh(case), VOF)
    errs = [p for p in S.problems(case, m) if p['level'] == 'error']
    check(not errs, '%s no error with inlet, outlet, atmosphere and walls (%s)' % (tag, '; '.join(p['message'] for p in errs)))
    check(m['physics']['time'] == 'transient' and m['physics']['turbulence'] == 'laminar' and m['numerics']['pressureCorrectors'] == 3,
          '%s choosing the flow type sets transient, laminar, 3 pressure correctors' % tag)
    S.write(case, m)
    files = S.generate(case, m)
    want = {'0/U', '0/p_rgh', '0/alpha.water', 'constant/momentumTransport', 'constant/phaseProperties',
            'constant/physicalProperties.water', 'constant/physicalProperties.air', 'constant/g', 'constant/hRef',
            'system/controlDict', 'system/fvSchemes', 'system/fvSolution', 'system/decomposeParDict', 'system/setFieldsDict'}
    check(set(files) == want, '%s exactly the files the solver needs: %s' % (tag, ', '.join(sorted(set(files) ^ want)) or 'as listed'))
    rd = lambda n: (case / n).read_text()  # noqa: E731
    check(re.search(r'^solver\s+incompressibleVoF;', rd('system/controlDict'), re.M) is not None, '%s solver incompressibleVoF' % tag)
    check(re.search(r'^maxAlphaCo\s+1(\.0)?;', rd('system/controlDict'), re.M) is not None and
          re.search(r'^adjustTimeStep\s+yes;', rd('system/controlDict'), re.M) is not None, '%s adjustable time step with maxCo and maxAlphaCo' % tag)
    check(re.search(r'phases\s+\(water air\);', rd('constant/phaseProperties')) and re.search(r'sigma\s+0.07;', rd('constant/phaseProperties')),
          '%s phaseProperties: (water air), sigma 0.07' % tag)
    w = rd('constant/physicalProperties.water')
    check(re.search(r'rho\s+998.2;', w) is not None and abs(float(re.search(r'\bnu\s+([\d.eE+-]+);', w).group(1)) - 1.002e-3 / 998.2) < 1e-12,
          '%s water: rho 998.2, nu = mu/rho' % tag)
    check('(0.0 0.0 -9.81)' in rd('constant/g') and re.search(r'value\s+0.5;', rd('constant/hRef')), '%s g (0 0 -9.81), hRef the fill level 0.5' % tag)
    sch, sol = rd('system/fvSchemes'), rd('system/fvSolution')
    check('div(phi,alpha)' in sch and 'Gauss interfaceCompression vanLeer 1' in sch and 'div(rhoPhi,U)' in sch
          and 'div(((rho*nuEff)*dev2(T(grad(U)))))' in sch and re.search(r'default\s+Euler;', sch), '%s fvSchemes: Euler, interface compression, rhoPhi' % tag)
    check('div(phi,U)' not in sch and 'nuEff*dev2' not in sch.replace('rho*nuEff', ''), '%s fvSchemes: nothing of the one-fluid solver' % tag)
    for k, val in (('nCorrectors', '2'), ('nSubCycles', '1'), ('MULESCorr', 'yes')):
        check(re.search(r'"alpha.water.\*"\s*\{[^}]*\b%s\s+%s;' % (k, val), sol, re.S) is not None, '%s alpha controls: %s %s' % (tag, k, val))
    check('"pcorr.*"' in sol and 'p_rghFinal' in sol and re.search(r'momentumPredictor\s+no;', sol), '%s fvSolution: pcorr, p_rgh, no momentum predictor' % tag)
    check('pRefPoint' not in sol and 'pRefCell' not in sol, '%s open case: no pressure reference' % tag)
    U, prgh, al = rd('0/U'), rd('0/p_rgh'), rd('0/alpha.water')
    check('dimensions      [1 -1 -2 0 0 0 0];' in prgh, '%s p_rgh in Pa' % tag)
    check('pressureInletOutletVelocity' in entry(U, 'top') and 'prghTotalPressure' in entry(prgh, 'top')
          and entry(al, 'top').startswith('type inletOutlet; inletValue uniform 0.0;'), '%s atmosphere: pressureInletOutletVelocity, prghTotalPressure, air flows in' % tag)
    check('fixedFluxPressure' in entry(prgh, 'walls') and 'noSlip' in entry(U, 'walls') and entry(al, 'walls') == 'type zeroGradient;',
          '%s wall: noSlip, fixedFluxPressure, no contact angle' % tag)
    check('fixedFluxPressure' in entry(prgh, 'inlet') and entry(al, 'inlet') == 'type fixedValue; value uniform 1.0;', '%s inlet: water comes in' % tag)
    check(entry(prgh, 'outlet') == 'type fixedValue; value uniform 0.0;' and 'inletOutlet' in entry(U, 'outlet') and entry(al, 'outlet') == 'type zeroGradient;',
          '%s outlet: p_rgh fixed (hydrostatic about the reference height)' % tag)
    cd = rd('system/controlDict')
    check('fluidVolume' in cd and 'volIntegrate' in cd and 'alpha.water' in cd, '%s the volume of water monitored' % tag)
    check(re.search(r'flow_inlet\s*\{[^}]*fields\s+\(rhoPhi\);', cd, re.S) is not None, '%s mass flow through the boundaries from rhoPhi' % tag)
    m2 = apply(case, m, [('monitors.forcePatches', ['walls'])])
    cd2 = S.generate(case, m2)['system/controlDict']
    check(re.search(r'forces\s*\{[^}]*\brho\s+rho;', cd2, re.S) is not None and 'rhoInf' not in cd2, '%s forces with the mixture density (rho rho)' % tag)

    # variants
    mm = apply(case, m, [('boundaries.walls.wetting', 'angle'), ('boundaries.walls.contactAngle', 45.0), ('boundaries.inlet.fluid', 'phase2')])
    f = S.generate(case, mm)
    check(entry(f['0/alpha.water'], 'walls') == 'type contactAngle; theta0 45.0; limit gradient; value uniform 0.0;', '%s contact angle 45' % tag)
    check(entry(f['0/alpha.water'], 'inlet') == 'type fixedValue; value uniform 0.0;', '%s inlet bringing air' % tag)
    mt = apply(case, m, [('physics.turbulence', 'kOmegaSST')])
    f = S.generate(case, mt)
    check({'0/k', '0/omega', '0/nut'} <= set(f) and 'div(phi,k)' in f['system/fvSchemes'] and 'wallDist' in f['system/fvSchemes'],
          '%s k-omega SST: k, omega, nut and their schemes' % tag)
    check('kqRWallFunction' in entry(f['0/k'], 'walls') and entry(f['0/k'], 'top').startswith('type inletOutlet;') and entry(f['0/nut'], 'top') == 'type calculated; value uniform 0.0;',
          '%s turbulence: wall functions, inletOutlet at the atmosphere' % tag)
    closed = apply(case, m, [('boundaries.top.role', 'wall'), ('boundaries.outlet.role', 'wall'), ('boundaries.inlet.role', 'wall'), ('initial.p', 100.0)])
    sol_c = S.generate(case, closed)['system/fvSolution']
    check(re.search(r'pRefPoint\s+\(0.125 0.125 0.875\);', sol_c) is not None and re.search(r'pRefValue\s+100(\.0)?;', sol_c) is not None,
          '%s closed box: p pinned at the highest cell centre to the starting pressure' % tag)
    check(not any(p['level'] in ('error', 'warning') and p['where'] == 'boundaries' for p in S.problems(case, closed)),
          '%s closed box: no "nothing drives the flow" or pressure-level warning (gravity drives it)' % tag)

    # setFields on the written files: where the fluids are
    ml = apply(case, m, [('boundaries.inlet.fluid', 'level'), ('boundaries.inlet.level', 0.3), ('initial.regions', 2),
                         ('initial.region1.shape', 'sphere'), ('initial.region1.fluid', 'phase2'), ('initial.region1.centre', [0.375, 0.375, 0.375]),
                         ('initial.region1.radius', 0.1), ('initial.region2.shape', 'cylinder'), ('initial.region2.point1', [0.875, 0.875, 0.6]),
                         ('initial.region2.point2', [0.875, 0.875, 1.2]), ('initial.region2.radius', 0.1)])
    ml['run']['writeFormat'] = 'ascii'              # (not in the form; to read what setFields writes)
    S.write(case, ml)
    sf = (case / 'system' / 'setFieldsDict').read_text()
    check(re.search(r'fillLevel\s*\{\s*type\s+box;\s*box\s+\(-100000.0 -100000.0 -100000.0\) \(100000.0 100000.0 0.5\);', sf) is not None,
          '%s setFieldsDict: water below z = 0.5 as a box' % tag)
    r = subprocess.run(['bash', '-c', 'source %s >/dev/null 2>&1; cd "%s" && setFields > log.setFields 2>&1' % (bashrc(v), case)])
    if check(r.returncode == 0, '%s setFields runs on it' % tag):
        a = internal(case / '0' / 'alpha.water')
        # cells: 4 x 4 x 4 of 0.25, index i + 4 j + 16 k, centres at 0.125 + 0.25 i
        cell = lambda i, j, k: a[i + 4 * j + 16 * k]  # noqa: E731
        check(all(cell(i, j, k) == (1.0 if k < 2 else 0.0) for i in range(4) for j in range(4) for k in range(4)
                  if (i, j, k) not in ((1, 1, 1), (3, 3, 2), (3, 3, 3))), '%s water below the fill level, air above' % tag)
        check(cell(1, 1, 1) == 0.0, '%s a sphere of air inside the water (region 1)' % tag)
        check(cell(3, 3, 2) == 1.0 and cell(3, 3, 3) == 1.0, '%s a cylinder of water in the air (region 2)' % tag)
        pv = patch_values(case / '0' / 'alpha.water', 'inlet')
        check(pv == [1.0] * 4 + [0.0] * 12 or sorted(pv) == [0.0] * 12 + [1.0] * 4, '%s inlet: water below 0.3 (4 faces of 16), air above (%s)' % (tag, pv))
        check(patch_values(case / '0' / 'alpha.water', 'top') == [0.0], '%s the other patches as they were' % tag)
    # gravity not along an axis: a cylinder along it
    mg = apply(case, m, [('physics.gravity', [0, -6.93672, -6.93672])])
    mg['run']['writeFormat'] = 'ascii'
    sf = S.generate(case, mg)['system/setFieldsDict']
    check(re.search(r'fillLevel\s*\{\s*type\s+cylinder;', sf) is not None, '%s gravity off the axes: the fill as a cylinder along it' % tag)
    S.write(case, mg)
    subprocess.run(['bash', '-c', 'source %s >/dev/null 2>&1; cd "%s" && setFields > log.setFields 2>&1' % (bashrc(v), case)])
    a = internal(case / '0' / 'alpha.water')
    ok = all(a[i + 4 * j + 16 * k] == (1.0 if ((0.125 + 0.25 * j) + (0.125 + 0.25 * k)) / 2 ** 0.5 < 0.5 else 0.0)
             for i in range(4) for j in range(4) for k in range(4))
    check(ok, '%s with gravity along -(y + z): water where (y + z)/sqrt(2) < 0.5' % tag)

    # stale files both ways
    S.write(case, m)
    one = apply(case, S.load(case), [('physics.flow', 'incompressible')])
    check(one['boundaries']['top']['role'] == 'farField', '%s back to one fluid: the atmosphere becomes a far field' % tag)
    st = S.stale_files(case, one)
    check(set(st) >= {'0/p_rgh', '0/alpha.water', 'constant/phaseProperties', 'constant/physicalProperties.water', 'constant/physicalProperties.air',
                      'constant/g', 'constant/hRef', 'system/setFieldsDict'}, '%s back to one fluid: the two-fluid files are removed (%s)' % (tag, ', '.join(st)))
    S.write(case, one)
    st = S.stale_files(case, apply(case, S.load(case), [('physics.flow', 'vof')]))
    check(set(st) == {'0/p', 'constant/physicalProperties'}, '%s and to two fluids again: the one-fluid files are removed (%s)' % (tag, ', '.join(st)))
    S.write(case, m)
    st = S.stale_files(case, apply(case, S.load(case), [('physics.phase1', 'oil')]))
    check(set(st) == {'0/alpha.water', 'constant/physicalProperties.water'}, '%s renamed fluid 1: its old files go (%s)' % (tag, ', '.join(st)))
    return case, m


def vof_problems(case, m, v):
    tag = 'OF%s' % v
    print('== %s: what is refused' % tag)

    def errors(mm):
        return [p for p in S.problems(case, mm) if p['level'] == 'error']

    for p, val, where, what in (
            ('physics.time', 'steady', 'physics.time', 'a steady run'), ('physics.time', 'pseudo', 'physics.time', 'pseudo-time marching')):
        mm = copy.deepcopy(m)
        mm['physics']['time'] = val
        check(any(e['where'] == where and 'transient' in e['message'].lower() for e in errors(mm)), '%s %s is an error' % (tag, what))
    for settings, where, what in (
            ([('physics.rotation', True), ('physics.rotationRpm', 100.0)], 'physics.rotation', 'a rotating frame'),
            ([('physics.rotation', True), ('physics.rotationMethod', 'slidingMesh')], 'physics.rotation', 'a sliding mesh'),
            ([('physics.bodyMotion', True)], 'physics.bodyMotion', 'a body moved by the flow'),
            ([('boundaries.top.role', 'farField')], 'boundaries.top', 'a far field'),
            ([('boundaries.inlet.role', 'massFlowInlet')], 'boundaries.inlet', 'a mass-flow inlet'),
            ([('boundaries.inlet.role', 'totalPressureInlet')], 'boundaries.inlet', 'a total-pressure inlet'),
            ([('physics.phase2', 'water')], 'physics.phase2', 'two fluids of one name'),
            ([('physics.phase1', '2 fluid')], 'physics.phase1', 'a name that is not a word'),
            ([('physics.rho2', 0.0)], 'physics.rho1', 'a density of 0'),
            ([('initial.regions', 1), ('initial.region1.shape', 'sphere')], 'initial.region1.radius', 'a sphere without a radius'),
            ([('initial.regions', 1), ('initial.region1.max', [0.5, 0.5, -1])], 'initial.region1.max', 'a box upside down')):
        mm = m
        try:
            mm = apply(case, m, settings)
        except S.SetupError as e:
            check(False, '%s %s: %s' % (tag, what, e))
            continue
        check(any(e['where'] == where for e in errors(mm)), '%s %s is an error (%s)' % (tag, what, '; '.join(e['message'] for e in errors(mm))[:160]))
    # a solid region beside the fluid (conjugate heat transfer)
    (case / 'constant' / 'solid').mkdir(exist_ok=True)
    shutil.copytree(case / 'constant' / 'polyMesh', case / 'constant' / 'solid' / 'polyMesh', dirs_exist_ok=True)
    check(any(e['where'] == 'physics.flow' and 'temperature' in e['message'] for e in errors(m)), '%s heat conduction in a solid region is an error' % tag)
    shutil.rmtree(case / 'constant' / 'solid')
    one = apply(case, fresh(case), [('boundaries.inlet.role', 'velocityInlet'), ('boundaries.outlet.role', 'pressureOutlet'),
                                    ('boundaries.walls.role', 'wall'), ('boundaries.top.role', 'atmosphere')])
    check(any(e['where'] == 'boundaries.top' for e in errors(one)), '%s "open to the atmosphere" without two fluids is an error' % tag)
    mm = apply(case, m, [('physics.gravity', [0, 0, 0])])
    check(any(p['where'] == 'physics.gravity' and p['level'] == 'warning' for p in S.problems(case, mm)), '%s no gravity: a warning' % tag)

    print('== %s: the form' % tag)

    def paths(mm):
        f = S.form(case, mm)
        return {fl['path'] for s in f['sections'] for fl in s['fields'] if fl.get('path')} | \
               {fl['path'] for b in f['boundaries'] for fl in b['fields']}, [r[0] for r in f['roles']]
    vof_only = {'physics.gravity', 'physics.phase1', 'physics.phase2', 'physics.phase1Fluid', 'physics.rho1', 'physics.mu1', 'physics.rho2',
                'physics.mu2', 'physics.sigma', 'initial.fill', 'initial.fillLevel', 'initial.regions', 'run.maxAlphaCo',
                'boundaries.walls.wetting', 'boundaries.inlet.fluid', 'boundaries.top.p0'}
    pv, rv = paths(m)
    check(vof_only <= pv, '%s two fluids: their fields are shown (%s missing)' % (tag, ', '.join(sorted(vof_only - pv)) or 'none'))
    check('atmosphere' in rv and 'farField' not in rv and 'massFlowInlet' not in rv, '%s two fluids: the roles offered are theirs' % tag)
    check(not ({'physics.fluid', 'physics.rho', 'physics.mu', 'initial.potentialFlow', 'numerics.timeScheme'} & pv),
          '%s two fluids: the one-fluid fields are not shown' % tag)
    mr = apply(case, m, [('initial.regions', 1), ('initial.region1.shape', 'cylinder')])
    check({'initial.region1.point1', 'initial.region1.point2', 'initial.region1.radius'} <= paths(mr)[0] and 'initial.region1.min' not in paths(mr)[0],
          '%s a cylinder region shows its axis and radius' % tag)
    for flow in ('incompressible', 'compressible', 'supersonic'):
        mo = apply(case, fresh(case), [('boundaries.inlet.role', 'velocityInlet'), ('boundaries.outlet.role', 'pressureOutlet'),
                                       ('boundaries.walls.role', 'wall'), ('boundaries.top.role', 'wall'), ('physics.flow', flow)])
        po, ro = paths(mo)
        check(not (po & vof_only) and not any(p.startswith('initial.region') for p in po) and 'atmosphere' not in ro,
              '%s %s: no two-fluid field or role shown' % (tag, flow))


def same_as_before(ref, root):
    """Every non-VoF variant of run_matrix.py gives the same files as the setup of revision ref."""
    print('== the other flow types write the same files as %s' % ref)
    src = Path(os.environ.get('SOLVER_TEST_MESH', str(REPO / 'work' / 'regression' / 'runs' / 'singleOrifice')))
    if not (src / 'constant' / 'polyMesh').is_dir():
        print('  SKIP the mesh of run_matrix.py is not there (%s); set SOLVER_TEST_MESH' % src)
        return
    old = root / 'old'
    shutil.rmtree(old, ignore_errors=True)
    (old / 'tools' / 'solver').mkdir(parents=True)
    text = subprocess.run(['git', '-C', str(REPO), 'show', '%s:tools/solver/setup.py' % ref], capture_output=True, text=True)
    if text.returncode:
        check(False, 'git show %s:tools/solver/setup.py (%s)' % (ref, text.stderr.strip()))
        return
    (old / 'tools' / 'solver' / 'setup.py').write_text(text.stdout)
    for d in ('summary', 'preprocess', 'mesher_mcp'):            # what setup.py finds beside itself
        os.symlink(REPO / 'tools' / d, old / 'tools' / d)
    spec = importlib.util.spec_from_file_location('setup_before', old / 'tools' / 'solver' / 'setup.py')
    B = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(B)
    for v in ('14', '13'):
        os.environ['MESHER_OPENFOAM_VERSION'] = v
        os.environ['OPENFOAM_BASHRC'] = bashrc(v)
        sys.modules.pop('run_matrix', None)
        sys.path.insert(0, str(REPO / 'tests' / 'solver'))
        import run_matrix as RM
        names = [n for n in RM.V if not n.startswith('cht_') and not n.startswith('vof')]
        diff = []
        for name in names:
            d = root / 'same' / name
            shutil.rmtree(d, ignore_errors=True)
            (d / 'constant').mkdir(parents=True)
            shutil.copytree(src / 'constant' / 'polyMesh', d / 'constant' / 'polyMesh')
            out = []
            for mod in (B, S):
                m = mod.load(d)
                for p, val in RM.base[:2] + RM.V[name]:
                    m = mod.set_value(d, m, p, val)
                for p, val in RM.base[2:]:
                    try:
                        m = mod.set_value(d, m, p, val)
                    except mod.SetupError as e:
                        if 'no setting' not in str(e):
                            raise
                out.append(mod.generate(d, m))
            if out[0] != out[1]:
                diff.append('%s (%s)' % (name, ', '.join(sorted(k for k in set(out[0]) | set(out[1]) if out[0].get(k) != out[1].get(k)))))
        check(not diff, 'OF%s: %d variants, the same files byte for byte%s' % (v, len(names), (': differ ' + '; '.join(diff)) if diff else ''))
    os.environ.pop('OPENFOAM_BASHRC', None)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--against', default=None)
    ap.add_argument('--out', default=None)
    a = ap.parse_args()
    root = Path(a.out) if a.out else Path(tempfile.mkdtemp(prefix='vof_setup_'))
    root.mkdir(parents=True, exist_ok=True)
    for v in ('14', '13'):
        case, m = vof_files(v, root)
        vof_problems(case, m, v)
    ref = a.against or subprocess.run(['git', '-C', str(REPO), 'merge-base', 'HEAD', 'cfmesh-v2'], capture_output=True, text=True).stdout.strip()[:12]
    same_as_before(ref, root)
    print('%d failure%s' % (len(FAIL), '' if len(FAIL) == 1 else 's'))
    for f in FAIL:
        print('  ' + f)
    sys.exit(1 if FAIL else 0)


if __name__ == '__main__':
    main()
