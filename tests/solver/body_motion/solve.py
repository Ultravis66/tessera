#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""A body moved by the flow, run in the solver: a flap free to turn about one axis in a stream.

    tests/solver/body_motion/solve.py [--build DIR] [--cores N] [--steps N] [--work DIR] [--mesh-only]

First run on 2026-11-25 (OpenFOAM 14, 8 cores, 57 s): passes. On one mesh the run fails after about
55 degrees of turning (the mesh between the body and the rest gives out: non-orthogonality 45
degrees at the start, 61 after 35 degrees, 76 after 53); with the setup's default the mesh is made
anew every 25 degrees (twice in these 150 steps). --mesh-only makes the mesh and writes the
solver files only.

A flat plate (0.3 m chord, 0.04 m thick, 0.6 m span) stands at 30 degrees to a stream of 2 m/s
in a channel, held at its middle and free to turn about the spanwise axis (z) only; every other
direction is held. The lift of an inclined plate acts ahead of its middle, so the stream turns
the plate towards broadside: the rate of turning about z must come out positive (the incidence
grows) and nothing else may move.

Checked after the run: the solver finishes its steps; the mover's report shows a rate of turning
about z only, positive, and a centre of mass that has not moved; the mesh stays valid (the
solver did not stop; checkMesh on the last saved state)."""
import argparse
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
for d in ('tools/solver', 'tools/preprocess'):
    sys.path.insert(0, str(REPO / d))
import surface as G  # noqa: E402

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
    ap.add_argument('--cores', type=int, default=4)
    ap.add_argument('--threads', type=int, default=4)
    ap.add_argument('--steps', type=int, default=150)
    ap.add_argument('--work', type=Path, default=REPO / 'work' / 'solver_tests' / 'body_flap')
    ap.add_argument('--mesh-only', action='store_true')
    a = ap.parse_args()
    f = a.build / 'openfoam_bashrc'
    bashrc = f.read_text().strip() if f.exists() else '/opt/openfoam13/etc/bashrc'
    v = re.search(r'openfoam[-_]?(\d+)', bashrc, re.I)
    os.environ['MESHER_OPENFOAM_VERSION'] = v.group(1) if v else '13'
    os.environ['MESHER_BUILD'] = str(a.build.resolve())       # the build the run's own re-meshing uses (tools/solver/run.py mesher_build)
    print('OpenFOAM %s, mesher build %s' % (os.environ['MESHER_OPENFOAM_VERSION'], a.build))
    import setup as S
    import run as R

    case = a.work.resolve()
    shutil.rmtree(case, ignore_errors=True)
    (case / 'constant').mkdir(parents=True)
    (case / 'system').mkdir()
    m = G.Model(np.zeros((0, 3)), np.zeros((0, 3), int), np.zeros(0, int), [])
    m.op_add_box((-0.15, -0.02, -0.3), (0.15, 0.02, 0.3), name='flap', type='wall')
    m.op_rotate('z', 30.0)
    m.op_add_box((-1.0, -0.6, -0.6), (2.0, 0.6, 0.6), faces=['inlet', 'outlet', 'sides', 'sides', 'sides', 'sides'])
    m.write(case / 'constant' / 'geometry.fms', feature_angle=30)
    h = 0.06
    (case / 'system' / 'meshDict').write_text(HEAD % 'meshDict' + 'surfaceFile "constant/geometry.fms";\nmaxCellSize %g;\n'
                                               'localRefinement\n{\n    flap { cellSize %g; refinementThickness %g; }\n}\n' % (h, h / 4, 2 * h))
    (case / 'system' / 'controlDict').write_text(HEAD % 'controlDict' + 'application cartesianMesh; startFrom latestTime; startTime 0; stopAt endTime; '
                                                  'endTime 1; deltaT 1; writeControl timeStep; writeInterval 1;\n')
    (case / 'system' / 'fvSchemes').write_text(HEAD % 'fvSchemes' + 'gradSchemes { default Gauss linear; } divSchemes { default none; } '
                                                'laplacianSchemes { default Gauss linear corrected; }\n'
                                                'interpolationSchemes { default linear; } snGradSchemes { default corrected; }\n')
    (case / 'system' / 'fvSolution').write_text(HEAD % 'fvSolution')
    subprocess.run([str(REPO / 'tests' / 'tools' / 'run_mesher.sh'), str(case), str(a.build), str(a.threads), '20', '10'],
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, env=dict(os.environ, EXTENDED='0'))
    status = (case / 'STATUS').read_text().strip() if (case / 'STATUS').exists() else 'no STATUS'
    if not check(status.startswith('PASS'), 'the channel with the flap is meshed (%s)' % status[:70]):
        return
    dt = 2e-3
    mdl = S.load(case)
    for path, value in [('physics.time', 'transient'), ('physics.turbulence', 'laminar'), ('physics.fluid', 'air'),
                        ('boundaries.inlet.role', 'velocityInlet'), ('boundaries.inlet.speed', 2.0), ('boundaries.outlet.role', 'pressureOutlet'),
                        ('boundaries.sides.role', 'wall'), ('boundaries.sides.motion', 'slip'), ('initial.U', [2.0, 0.0, 0.0]),
                        ('physics.bodyMotion', True), ('physics.bodyPatches', ['flap']), ('physics.bodyDensity', 20.0),
                        ('physics.bodyFreeX', False), ('physics.bodyFreeY', False), ('physics.bodyFreeZ', False),
                        ('physics.bodyTurnX', False), ('physics.bodyTurnY', False), ('physics.bodyTurnZ', True),
                        ('physics.bodyInner', 0.08), ('physics.bodyOuter', 0.35),
                        ('numerics.outerCorrectors', 3), ('run.endTime', a.steps * dt), ('run.deltaT', dt), ('run.adjustTimeStep', False),
                        ('run.writeInterval', a.steps * dt), ('run.cores', a.cores), ('monitors.forcePatches', ['flap'])]:
        mdl = S.set_value(case, mdl, path, value)
    S.save(case, mdl)
    errs = [q['message'] for q in S.problems(case, mdl) if q['level'] == 'error']
    if not check(not errs, 'the setup is complete' + (': ' + '; '.join(errs)[:300] if errs else '')):
        return
    ph = mdl['physics']
    check(abs(ph['bodyMass'] / (20.0 * 0.3 * 0.04 * 0.6) - 1) < 1e-5 and max(abs(x) for x in ph['bodyCentre']) < 1e-6 and abs(ph['bodyInertiaProducts'][0]) > 1e-6,
          'the flap\'s mass properties come from its shape: %.4g kg at the origin, Izz %.4g kg m2, and a product Ixy (it stands at 30 degrees)'
          % (ph['bodyMass'], ph['bodyInertia'][2]))
    S.write(case, mdl)
    d = (case / 'constant' / 'dynamicMeshDict').read_text()
    check(sorted(re.findall(r'sixDoFRigidBodyMotionConstraint\s+(\w+)', d)) == ['axis', 'point'], 'held to turning about z through its middle (a point and an axis)')
    if a.mesh_only:
        print('        mesh and solver files only, as asked: the solver was not started')
        return
    R.start(case, mdl, bashrc, fresh=True)
    t0 = time.time()
    while R.running(case) and time.time() - t0 < 3600:
        time.sleep(3)
    st, pr = R.status(case), R.progress(case)
    log = (case / R.LOG).read_text(errors='replace')
    if not check(st['state'] == 'FINISHED' and pr['steps'] >= a.steps, 'the solver finishes its %d steps (%s, %d steps, %.0f s)' % (a.steps, st['text'][:80], pr['steps'], time.time() - t0)):
        mm = re.search(r'FOAM FATAL[^\n]*\n(.*?)\n\s*\n', log, re.S)
        print('        ' + (mm.group(1).replace('\n', ' | ')[:500] if mm else log[-500:]))
        return
    w = [[float(x) for x in g] for g in re.findall(r'Angular velocity: \(([-\d.eE+]+) ([-\d.eE+]+) ([-\d.eE+]+)\)', log)]
    c = [[float(x) for x in g] for g in re.findall(r'Centre of mass: \(([-\d.eE+]+) ([-\d.eE+]+) ([-\d.eE+]+)\)', log)]
    if check(len(w) > 10 and len(c) > 10, 'the mover reports the body\'s state each step'):
        w, c = np.array(w), np.array(c)
        check(np.abs(w[:, :2]).max() < 1e-6 * max(np.abs(w[:, 2]).max(), 1e-12) + 1e-9, 'it turns about z only (largest rate about x or y %.2g rad/s)' % np.abs(w[:, :2]).max())
        check(np.abs(c).max() < 1e-6, 'its centre of mass stays where it is held (moved %.2g m at most)' % np.abs(c).max())
        check(w[-1, 2] > 0 and w[len(w) // 2:, 2].min() > 0, 'the stream turns the flap towards broadside: %.3g rad/s about z after %d steps' % (w[-1, 2], pr['steps']))
    times = [t for t in R.time_dirs(case, parallel_too=False) if float(t) > 0]
    if check(bool(times), 'the last state is saved'):
        r = subprocess.run(['bash', '-c', 'source "%s" >/dev/null 2>&1; cd "%s" && checkMesh -latestTime > log.checkMesh.moved 2>&1' % (bashrc, case)])
        text = (case / 'log.checkMesh.moved').read_text(errors='replace')
        check('Mesh OK.' in text, 'the moved mesh passes the mesh check')


if __name__ == '__main__':
    main()
    print('%d checks failed' % len(FAILED) if FAILED else 'all checks passed')
    sys.exit(1 if FAILED else 0)
