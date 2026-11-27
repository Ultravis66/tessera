#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Conjugate heat transfer test: water and stainless steel brought into contact.

    tests/solver/cht/run.py [--build DIR] [--threads N] [--work DIR]

A column of water at 300 K (20 mm) against a stainless steel wall at 350 K (60 mm), nothing
moving. For as long as the far ends do not feel it this is the textbook problem of two
semi-infinite bodies in sudden contact (Carslaw and Jaeger, Conduction of Heat in Solids,
2nd ed. 1959, section 2.15; Incropera and DeWitt, Fundamentals of Heat and Mass Transfer, the
contact temperature of two semi-infinite solids):

    the contact temperature jumps at once to  Ti = (es Ts + ef Tf) / (es + ef),  e = sqrt(k rho c),
    and stays there; on either side  T(x, t) = Ti + (T0 - Ti) erf(x / (2 sqrt(alpha t))).

Here Ti = 341.79 K. The test meshes the water with the snapped mesher (boundary layers on the
wall, on the water side), adds the steel with tools/solver/cht.py (face to face, cells of
equal thickness, no layers), runs the two-region solver for 20 s on one process and compares
the contact temperature and both profiles at 5, 10 and 20 s.

About a minute. The OpenFOAM version is that of the mesher build."""
import argparse
import math
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / 'tools' / 'preprocess'))
sys.path.insert(0, str(REPO / 'tools' / 'solver'))
import surface as G  # noqa: E402

LF, LS, W, H = 0.020, 0.060, 0.004, 0.001        # water, steel, width, cell size
TF, TS = 300.0, 350.0
TIMES = (5.0, 10.0, 20.0)
FAILED = []


def check(ok, what):
    print(('  ok    ' if ok else '  FAIL  ') + what)
    if not ok:
        FAILED.append(what)
    return ok


def fluid_case(d):
    (d / 'system').mkdir(parents=True)
    (d / 'constant').mkdir()
    m = G.Model(np.zeros((0, 3)), np.zeros((0, 3), int), np.zeros(0, int), [])
    m.op_add_box((0, 0, 0), (LF, W, W), faces=['interface', 'far', 'sides', 'sides', 'sides', 'sides'])
    for p in m.patches:
        p['type'] = 'wall' if p['name'] == 'interface' else 'patch'
    m.write(d / 'constant' / 'geom.fms', feature_angle=30)
    head = 'FoamFile { version 2.0; format ascii; class dictionary; object %s; }\n'
    (d / 'system' / 'meshDict').write_text(head % 'meshDict' + 'surfaceFile "constant/geom.fms";\nmaxCellSize %g;\n'
                                           'boundaryLayers\n{\n    patchBoundaryLayers\n    {\n'
                                           '        interface { nLayers 5; thicknessRatio 1.2; }\n    }\n}\n' % H)
    (d / 'system' / 'controlDict').write_text(head % 'controlDict' + 'application cartesianMesh; startFrom latestTime; startTime 0; '
                                              'stopAt endTime; endTime 1; deltaT 1; writeControl timeStep; writeInterval 1;\n')
    (d / 'system' / 'fvSchemes').write_text(head % 'fvSchemes' + 'gradSchemes { default Gauss linear; } divSchemes { default none; } '
                                            'laplacianSchemes { default Gauss linear corrected; }\n'
                                            'interpolationSchemes { default linear; } snGradSchemes { default corrected; }\n')
    (d / 'system' / 'fvSolution').write_text(head % 'fvSolution')


def internal(path, n):
    raw = Path(path).read_bytes()
    m = re.search(rb'internalField\s+nonuniform\s+List<\w+>\s*(\d+)\s*\(', raw)
    if not m:
        m = re.search(rb'internalField\s+uniform\s+\(?([^;)]+)\)?;', raw)
        return np.array([float(x) for x in m.group(1).split()])[None, :]
    count = int(m.group(1))
    if re.search(rb'format\s+binary', raw[:600]):
        return np.frombuffer(raw, np.float64, count * n, m.end()).reshape(count, n)
    body = raw[m.end():].decode(errors='replace')
    return np.array(re.findall(r'[-+0-9.eE]+', body[:body.index('\n)')]), float)[:count * n].reshape(count, n)


def patch_values(path, patch):
    """The values of a scalar field on one patch (binary or ascii)."""
    raw = Path(path).read_bytes()
    i = raw.find(patch.encode(), raw.find(b'boundaryField'))
    m = re.compile(rb'value\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(').search(raw, i)
    u = re.compile(rb'value\s+uniform\s+([-+0-9.eE]+)').search(raw, i)
    if u and (not m or u.start() < m.start()):
        return np.array([float(u.group(1))])
    count = int(m.group(1))
    if re.search(rb'format\s+binary', raw[:600]):
        return np.frombuffer(raw, np.float64, count, m.end())
    return np.array(re.findall(rb'[-+0-9.eE]+', raw[m.end():raw.index(b')', m.end())]), float)


def main():
    ap = argparse.ArgumentParser()
    default = REPO / 'build-of14' if (REPO / 'build-of14' / 'bin' / 'cartesianMesh').exists() else REPO / 'build'
    ap.add_argument('--build', type=Path, default=default)
    ap.add_argument('--threads', type=int, default=2)
    ap.add_argument('--work', type=Path, default=REPO / 'work' / 'solver_tests' / 'cht')
    args = ap.parse_args()
    args.build, args.work = args.build.resolve(), args.work.resolve()
    f = args.build / 'openfoam_bashrc'
    bashrc = f.read_text().strip() if f.exists() else '/opt/openfoam13/etc/bashrc'
    v = re.search(r'openfoam[-_]?(\d+)', bashrc, re.I)
    os.environ['MESHER_OPENFOAM_VERSION'] = v.group(1) if v else '13'
    print('OpenFOAM %s, mesher build %s' % (os.environ['MESHER_OPENFOAM_VERSION'], args.build))
    import setup as S
    import cht

    shutil.rmtree(args.work, ignore_errors=True)
    fluid, case = args.work / 'fluid', args.work / 'case'
    fluid_case(fluid)
    subprocess.run([str(REPO / 'tests' / 'tools' / 'run_mesher.sh'), str(fluid), str(args.build), str(args.threads), '10', '5'],
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, env=dict(os.environ, EXTENDED='0'))
    status = (fluid / 'STATUS').read_text().strip() if (fluid / 'STATUS').exists() else 'no STATUS'
    if not check(status.startswith('PASS'), 'the water is meshed (%s)' % status[:60]):
        return
    summary = (fluid / 'run_summary.json').read_text() if (fluid / 'run_summary.json').exists() else ''
    check('"interface"' in summary and '"layersMedian": 5' in summary, 'with 5 boundary layers on the wall, on the water side')

    try:
        r = cht.add_solid(fluid, case, ['interface'], LS, layers=60, material='steel', bashrc=bashrc)
    except (cht.ChtError, S.SetupError) as e:
        check(False, 'the steel is added (%s)' % e)
        return
    check(r['meshOK'] and r['cells'] == 60 * r['solidFaces'], 'the steel is added: %d cells, 60 of equal thickness on every wall face, checkMesh passes'
          % r['cells'])
    check(r['conformal'], 'the two meshes meet face to face (%d wall faces, %d solid faces)' % (r['fluidFaces'], r['solidFaces']))
    wall = r['coupled'][0]
    m = S.load(case)
    check(m['boundaries'][wall]['role'] == 'wall' and m['physics']['flow'] == 'compressible' and 'solid' in m['solids'],
          'the setup knows the shared wall, the solid and that the flow must carry temperature')
    errs = [p['message'] for p in S.problems(case, S.set_value(case, m, 'physics.flow', 'incompressible')) if p['level'] == 'error']
    check(any('carries no temperature' in e for e in errs), 'an incompressible flow is refused with the reason')
    try:
        S.set_value(case, m, 'boundaries.%s.role' % wall, 'velocityInlet')
        check(False, 'the shared wall cannot be made an inlet')
    except S.SetupError:
        check(True, 'the shared wall cannot be made an inlet')
    for path, value in [('physics.fluid', 'water'), ('physics.densityLaw', 'constant'), ('physics.time', 'transient'),
                        ('physics.turbulence', 'laminar'),
                        ('boundaries.far.role', 'wall'), ('boundaries.far.motion', 'slip'),
                        ('boundaries.sides.role', 'wall'), ('boundaries.sides.motion', 'slip'),
                        ('initial.T', TF), ('solids.solid.T', TS),
                        ('run.endTime', TIMES[-1]), ('run.deltaT', 0.02), ('run.writeInterval', 5.0), ('run.adjustTimeStep', False)]:
        m = S.set_value(case, m, path, value)
    S.save(case, m)
    try:
        S.write(case, m)
    except S.SetupError as e:
        check(False, 'the case files are written (%s)' % e)
        return
    types = {p['name']: p['type'] for p in S.read_patches(case)}
    T = (case / '0' / 'T').read_text()
    check(types[wall].startswith('mapped') and 'coupledTemperature' in T and (case / '0' / 'solid' / 'T').exists()
          and 'regionSolvers' in (case / 'system' / 'controlDict').read_text(),
          'written: the shared wall keeps its type and is coupled in both regions, one solver per region')

    subprocess.run(['bash', '-c', 'source "$1" >/dev/null 2>&1; cd "$2" && foamMultiRun > log.foamRun 2>&1 && '
                    'foamPostProcess -func writeCellCentres > log.centres 2>&1 && '
                    'foamPostProcess -region solid -func writeCellCentres > log.centres.solid 2>&1', 'bash', bashrc, str(case)])
    log = (case / 'log.foamRun').read_text(errors='replace')
    if not check(bool(re.search(r'^\s*End', log, re.M)) and 'nan' not in log.lower(), 'the solver finishes (%d steps)' % len(re.findall(r'^\s*Time = ', log, re.M))):
        fatal = re.search(r'FOAM FATAL[^\n]*\n(.*?)\n\s*\n', log, re.S)
        print('        ' + (fatal.group(1).replace('\n', ' | ')[:300] if fatal else log[-300:]))
        return

    ph, so = m['physics'], m['solids']['solid']
    kf = ph['mu'] * ph['Cp'] / ph['Pr']
    af, as_ = kf / (ph['rho'] * ph['Cp']), so['kappa'] / (so['rho'] * so['Cp'])
    ef, es = math.sqrt(kf * ph['rho'] * ph['Cp']), math.sqrt(so['kappa'] * so['rho'] * so['Cp'])
    Ti = (es * TS + ef * TF) / (es + ef)
    print('        exact: contact temperature %.2f K (effusivities %.0f and %.0f), diffusivities %.3g and %.3g m2/s' % (Ti, ef, es, af, as_))
    erf = np.vectorize(math.erf)
    worst = {'contact': 0.0, 'water': 0.0, 'steel': 0.0}
    for t in TIMES:
        name = ('%g' % t)
        xf = internal(case / name / 'C', 3)[:, 0]
        Tf = internal(case / name / 'T', 1)[:, 0]
        xs = -internal(case / name / 'solid' / 'C', 3)[:, 0]
        Tsol = internal(case / name / 'solid' / 'T', 1)[:, 0]
        contact = patch_values(case / name / 'solid' / 'T', 'solid_to_region0_interface').mean()
        ef_ = np.abs(Tf - (Ti + (TF - Ti) * erf(xf / (2 * math.sqrt(af * t))))).max()
        es_ = np.abs(Tsol - (Ti + (TS - Ti) * erf(xs / (2 * math.sqrt(as_ * t))))).max()
        print('        t = %4.0f s: contact %.2f K (%+.2f), largest error in the water %.2f K, in the steel %.2f K'
              % (t, contact, contact - Ti, ef_, es_))
        worst['contact'] = max(worst['contact'], abs(contact - Ti))
        worst['water'] = max(worst['water'], ef_)
        worst['steel'] = max(worst['steel'], es_)
    # the monitors: mean temperatures over time, and the heat through the wall against k (Ti - Tf) / sqrt(pi alpha t)
    import run as R
    mon = R.monitors(case, m)
    check('solid solid' in mon['temperatures'] and 'wall ' + wall in mon['temperatures'], 'the monitors record the mean temperature of the steel and of the wall')
    heat = mon['heat'].get(wall)
    if check(bool(heat) and len(heat['time']) > 100, 'and the heat through the wall at every step'):
        area = W * W
        off = 0.0
        for t in TIMES:
            i = min(range(len(heat['time'])), key=lambda k: abs(heat['time'][k] - t))
            exact = kf * (Ti - TF) / math.sqrt(math.pi * af * t) * area
            off = max(off, abs(heat['Q'][i] / exact - 1))
        check(off < 0.04, 'the heat into the water is the exact one within %.1f %% at 5, 10 and 20 s' % (100 * off))
    dT = TS - TF
    check(worst['contact'] < 0.01 * dT, 'the contact temperature stays at the exact value (within %.2f K, %.1f %% of the 50 K step)'
          % (worst['contact'], 100 * worst['contact'] / dT))
    check(worst['water'] < 0.02 * dT, 'the temperature profile in the water follows the error function (within %.2f K, %.1f %%)'
          % (worst['water'], 100 * worst['water'] / dT))
    check(worst['steel'] < 0.02 * dT, 'and in the steel (within %.2f K, %.1f %%)' % (worst['steel'], 100 * worst['steel'] / dT))
    print('%d checks failed' % len(FAILED) if FAILED else 'all checks passed')


if __name__ == '__main__':
    main()
    sys.exit(1 if FAILED else 0)
