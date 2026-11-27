#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Springs and dampers in the mesh mover of a real case: a dry run (the body moved by the acceleration on it and the
springs alone, no flow) with OpenFOAM's mesh-motion-only solver.

    tests/solver/body_motion/restraints_mesh.py [--build DIR]

Needs the flap case of tests/solver/remesh/body.py (work/solver_tests/remesh_body_of<version>, meshed); a copy is
used. The flap is free to travel along x only, pulled by an acceleration g along x and held by a spring of
stiffness k on its centre of mass: it swings about x = m g / k as x = (m g / k)(1 - cos w t), w = sqrt(k / m).
Checked: the mover reads the springs (the solver runs), the swing is the exact one, the mesh moves with the flap."""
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
sys.path.insert(0, str(REPO / 'tools' / 'solver'))
FAILED = []
HEAD = 'FoamFile { version 2.0; format ascii; class dictionary; object %s; }\n'


def check(ok, what):
    print(('  ok    ' if ok else '  FAIL  ') + what, flush=True)
    if not ok:
        FAILED.append(what)
    return ok


def main():
    ap = argparse.ArgumentParser()
    default = REPO / 'build-of14' if (REPO / 'build-of14' / 'bin' / 'cartesianMesh').exists() else REPO / 'build'
    ap.add_argument('--build', type=Path, default=default)
    a = ap.parse_args()
    f = a.build / 'openfoam_bashrc'
    bashrc = f.read_text().strip() if f.exists() else '/opt/openfoam13/etc/bashrc'
    v = re.search(r'openfoam[-_]?(\d+)', bashrc, re.I)
    version = v.group(1) if v else '13'
    os.environ['MESHER_OPENFOAM_VERSION'] = version
    import setup as S
    src = REPO / 'work' / 'solver_tests' / ('remesh_body_of' + version)
    if not (src / 'constant' / 'polyMesh' / 'owner').exists():
        sys.exit('no flap case at %s: run tests/solver/remesh/body.py first' % src)
    case = REPO / 'work' / 'solver_tests' / ('restraints_mesh_of' + version)
    shutil.rmtree(case, ignore_errors=True)
    case.mkdir(parents=True)
    for name in ('constant', 'system'):
        shutil.copytree(src / name, case / name)
    shutil.rmtree(case / 'constant' / 'meshes', ignore_errors=True)
    print('OpenFOAM %s' % version)
    mdl = S.load(case)
    mdl['physics']['bodyState'] = None
    mdl['physics']['bodyStateHistory'] = []
    S.save(case, mdl)
    mdl = S.load(case)
    mass = float(mdl['physics']['bodyMass'])
    g, k = 3.0, 100.0 * mass                           # w = 10 rad/s: about 30 steps a swing
    for path, value in [('physics.bodyFreeX', True), ('physics.bodyFreeY', False), ('physics.bodyFreeZ', False),
                        ('physics.bodyTurnX', False), ('physics.bodyTurnY', False), ('physics.bodyTurnZ', False),
                        ('physics.bodyAngularVelocity', [0.0, 0.0, 0.0]), ('physics.bodyVelocity', [0.0, 0.0, 0.0]),
                        ('physics.bodyGravity', [g, 0.0, 0.0]), ('physics.bodyTest', True), ('physics.bodyRemesh', False),
                        ('physics.bodyRestraints', True), ('physics.bodySpringStiffness', k),
                        ('numerics.outerCorrectors', 3), ('run.endTime', 0.4), ('run.deltaT', 0.002), ('run.adjustTimeStep', False),
                        ('run.writeInterval', 0.4), ('run.cores', 1)]:
        mdl = S.set_value(case, mdl, path, value)
    S.save(case, mdl)
    errs = [q['message'] for q in S.problems(case, mdl) if q['level'] == 'error']
    if not check(not errs, 'the setup is complete' + (': ' + '; '.join(errs)[:300] if errs else '')):
        return
    S.write(case, mdl)
    dyn = ' '.join((case / 'constant' / 'dynamicMeshDict').read_text().split())
    check('linearSpring' in dyn and re.search(r'test\s+yes;', dyn) is not None, 'the mover holds the spring, and the dry run is asked for')
    cd = (case / 'system' / 'controlDict').read_text()
    libs = [x for x in re.findall(r'^\s*libs\s[^;]*;', cd, re.M) if 'of_models' in x]
    (case / 'system' / 'controlDict').write_text(HEAD % 'controlDict' + 'application foamRun; solver movingMesh;\n%s\nstartFrom latestTime; startTime 0; stopAt endTime; '
                                                 'endTime 0.4; deltaT 0.002; writeControl runTime; writeInterval 0.4; writeFormat ascii; writePrecision 12; timePrecision 6;\n'
                                                 % '\n'.join(libs))
    subprocess.run(['bash', '-c', 'source "%s" >/dev/null 2>&1; cd "%s" && foamRun > log.foamRun 2>&1' % (bashrc, case)])
    log = (case / 'log.foamRun').read_text(errors='replace')
    if not check(log.rstrip().endswith('End'), 'the mesh-motion run reads the springs and finishes 0.4 s'):
        mm = re.search(r'FOAM FATAL[^\n]*\n(.*?)\n\s*\n', log, re.S)
        print('        ' + (mm.group(1).replace('\n', ' | ')[:500] if mm else log[-500:].replace('\n', ' | ')))
        return
    blocks = re.split(r'\n(?=Time = [\d.eE+-]+s?\n)', log)
    t, x = [], []
    c0 = None
    for b in blocks:
        mt = re.match(r'Time = ([\d.eE+-]+)', b)
        cm = re.findall(r'Centre of mass: \(([-\d.eE+]+) ([-\d.eE+]+) ([-\d.eE+]+)\)', b)
        if mt and cm:
            t.append(float(mt.group(1)))
            x.append(float(cm[-1][0]))
    c0 = float(mdl['physics']['bodyCentre'][0])
    t, x = np.array(t), np.array(x) - c0
    w = math.sqrt(k / mass)
    exact = mass * g / k * (1 - np.cos(w * t))
    amp = mass * g / k
    err = np.abs(x - exact).max()
    # (the time step: 0.002 s, 31 steps a swing; the mover's acceleration relaxation of 0.9 and its calls per step
    # make an error of this order, as on the rigid body by itself, tests/solver/body_motion/restraints.py)
    check(len(t) > 150 and err < 1e-2 * 2 * amp, 'the flap swings as (m g / k)(1 - cos w t): about x = %.4f m with w = %.2f rad/s (largest error %.2g m, %.2f %% of a swing of %.4f m)'
          % (amp, w, err, 100 * err / (2 * amp), 2 * amp))
    sys.path.insert(0, str(REPO / 'tools' / 'summary'))
    from layer_report import Mesh
    from layer_report import read_list
    mesh = Mesh(str(case))
    mesh.P = np.asarray(read_list(case / '0.4' / 'polyMesh' / 'points', 'points'), float)     # where the mover has put them
    q = next(p for p in mesh.patches if p['name'] == 'flap')
    ids = np.unique(np.concatenate([mesh.face_points(fi) for fi in range(q['start'], q['start'] + q['n'])]))
    m0 = Mesh(str(src))
    q0 = next(p for p in m0.patches if p['name'] == 'flap')
    ids0 = np.unique(np.concatenate([m0.face_points(fi) for fi in range(q0['start'], q0['start'] + q0['n'])]))
    shift = mesh.P[ids].mean(0) - m0.P[ids0].mean(0)
    check(abs(shift[0] - x[-1]) < 1e-6 + 1e-3 * abs(x[-1]) and np.abs(shift[1:]).max() < 1e-9,
          'the mesh moves with the flap: its walls have moved %.5f m along x (the mover says %.5f)' % (shift[0], x[-1]))


if __name__ == '__main__':
    main()
    print('%d checks failed' % len(FAILED) if FAILED else 'all checks passed')
    sys.exit(1 if FAILED else 0)
