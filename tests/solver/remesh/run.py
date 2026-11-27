#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Prescribed motion of a body given by its walls, with the mesh re-made on the way: the setup,
the meshes for the later places (tools/solver/remesh.py), and the motion itself run with
OpenFOAM's mesh-motion-only solver. No flow is solved.

    tests/solver/remesh/run.py [--build DIR] [--threads N] [--work DIR]

A flap (0.3 x 0.04 x 0.6 m, standing at 30 degrees) in a channel turns at 20 rpm about its
span and travels at 0.5 m/s along the channel for 0.3 s; the mesh is replaced every 0.1 s.

Checked:
  the setup refuses the case until the meshes for 0.1 s and 0.2 s exist, and says how to make them
  remesh.py makes them (the body turned by 12 and 24 degrees, moved by 0.05 and 0.1 m), each
    passing its mesh check, with the patches of the first mesh
  the body in the mesh for 0.2 s is where the motion puts it
  the files: the mover, the times of the mesh replacements, the motion of the wall points
  run without flow (solver movingMesh): the mesh is replaced at both times, and at the end the
    wall points of the body are where the rigid motion puts them, to rounding; the moved mesh
    passes its check."""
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
for d in ('tools/solver', 'tools/preprocess', 'tools/summary'):
    sys.path.insert(0, str(REPO / d))
import surface as G  # noqa: E402

FAILED = []
HEAD = 'FoamFile { version 2.0; format ascii; class dictionary; object %s; }\n'
HALF = np.array([0.15, 0.02, 0.3])            # the flap's half extents
START = math.radians(30.0)                    # it stands at 30 degrees about z


def check(ok, what):
    print(('  ok    ' if ok else '  FAIL  ') + what, flush=True)
    if not ok:
        FAILED.append(what)
    return ok


def off_the_flap(x, angle, travel):
    """Distance of points from the surface of the flap turned by angle (beyond its 30 degrees) and moved by travel."""
    a = START + angle
    rz = np.array([[math.cos(a), -math.sin(a), 0], [math.sin(a), math.cos(a), 0], [0, 0, 1]])
    b = (np.asarray(x) - np.asarray(travel)) @ rz           # into the flap's own axes
    outside = np.linalg.norm(np.maximum(np.abs(b) - HALF, 0), axis=1)
    inside = np.min(HALF - np.abs(b), axis=1)
    return np.where(outside > 0, outside, np.abs(inside))


def ascii_points(path):
    text = Path(path).read_text()
    body = text[text.index('\n(') + 2: text.rindex(')')]
    return np.array([[float(v) for v in p.split()] for p in re.findall(r'\(([^()]+)\)', body)])


def main():
    ap = argparse.ArgumentParser()
    default = REPO / 'build-of14' if (REPO / 'build-of14' / 'bin' / 'cartesianMesh').exists() else REPO / 'build'
    ap.add_argument('--build', type=Path, default=default)
    ap.add_argument('--threads', type=int, default=4)
    ap.add_argument('--work', type=Path, default=None)
    a = ap.parse_args()
    f = a.build / 'openfoam_bashrc'
    bashrc = f.read_text().strip() if f.exists() else '/opt/openfoam13/etc/bashrc'
    v = re.search(r'openfoam[-_]?(\d+)', bashrc, re.I)
    version = v.group(1) if v else '13'
    os.environ['MESHER_OPENFOAM_VERSION'] = version
    print('OpenFOAM %s, mesher build %s' % (version, a.build))
    import setup as S
    import remesh as RM
    from layer_report import Mesh

    case = (a.work or REPO / 'work' / 'solver_tests' / ('remesh_flap_of' + version)).resolve()
    shutil.rmtree(case, ignore_errors=True)
    (case / 'constant').mkdir(parents=True)
    (case / 'system').mkdir()
    m = G.Model(np.zeros((0, 3)), np.zeros((0, 3), int), np.zeros(0, int), [])
    m.op_add_box(tuple(-HALF), tuple(HALF), name='flap', type='wall')
    m.op_rotate('z', 30.0)
    m.op_add_box((-1.0, -0.6, -0.6), (2.0, 0.6, 0.6), faces=['inlet', 'outlet', 'sides', 'sides', 'sides', 'sides'])
    m.write(case / 'constant' / 'geometry.fms', feature_angle=30)
    h = 0.08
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

    print('the setup')
    dt, end, every, rpm, speed = 0.005, 0.3, 0.1, 20.0, 0.5
    w = rpm * math.pi / 30.0
    mdl = S.load(case)
    for path, value in [('physics.time', 'transient'), ('physics.turbulence', 'laminar'), ('physics.fluid', 'air'),
                        ('boundaries.inlet.role', 'velocityInlet'), ('boundaries.inlet.speed', 1.0), ('boundaries.outlet.role', 'pressureOutlet'),
                        ('boundaries.sides.role', 'wall'), ('boundaries.sides.motion', 'slip'), ('initial.U', [1.0, 0.0, 0.0]),
                        ('physics.rotation', True), ('physics.rotationMethod', 'walls'), ('physics.rotationPatches', ['flap']),
                        ('physics.rotationOrigin', [0.0, 0.0, 0.0]), ('physics.rotationAxis', [0.0, 0.0, 1.0]), ('physics.rotationRpm', rpm),
                        ('physics.rotationTravel', [speed, 0.0, 0.0]), ('physics.remeshInterval', every),
                        ('numerics.outerCorrectors', 2), ('run.endTime', end), ('run.deltaT', dt), ('run.adjustTimeStep', False),
                        ('run.writeInterval', end), ('run.cores', 1)]:
        mdl = S.set_value(case, mdl, path, value)
    S.save(case, mdl)
    fields = [x.get('path') for x in next(s_ for s_ in S.form(case, mdl)['sections'] if s_['id'] == 'rotation')['fields']]
    check(all(k in fields for k in ('physics.rotationPatches', 'physics.rotationTravel', 'physics.remeshInterval')) and 'physics.rotationZone' not in fields,
          'the form for a body given by its walls: its walls, the travel, how often the mesh is replaced; no zone')
    errs = [q['message'] for q in S.problems(case, mdl) if q['level'] == 'error']
    check(len(errs) == 1 and '2 of 2 missing' in errs[0] and 'remesh.py meshes' in errs[0], 'refused until the meshes for the later places exist, with the command that makes them')
    bad = [q['message'] for q in S.problems(case, S.set_value(case, mdl, 'physics.remeshInterval', 0.012)) if q['level'] == 'error']
    check(any('multiple of the time step' in x for x in bad), 'an interval that is no whole number of fixed time steps is refused')

    print('the meshes for the later places')
    p = RM.plan(case)
    check([q['name'] for q in p['times']] == ['0.1', '0.2'] and abs(p['times'][1]['angleDeg'] - 24.0) < 1e-9 and np.allclose(p['times'][1]['travel'], [0.1, 0, 0]),
          'the places: at 0.1 s and 0.2 s, the body turned by 12 and 24 degrees and moved by 0.05 and 0.1 m')
    try:
        done = RM.make_meshes(case, a.build, a.threads, say=lambda x: print('        ' + x[:150]))
    except RM.RemeshError as e:
        check(False, 'the meshes are made (%s)' % str(e)[:200])
        return
    check(len(done) == 2 and all(str(q['status']).startswith('PASS') for q in done) and all((case / 'constant' / 'meshes' / n / 'polyMesh' / 'owner').exists() for n in ('0.1', '0.2')),
          'two meshes, each passing its check, where the solver looks for them (constant/meshes/<time>)')
    mesh2 = Mesh(str(case / 'remeshing' / '0.2'))
    q2 = next(x for x in mesh2.patches if x['name'] == 'flap')
    ids2 = np.unique(np.concatenate([mesh2.face_points(f_) for f_ in range(q2['start'], q2['start'] + q2['n'])]))
    off = off_the_flap(mesh2.P[ids2], w * 0.2, [speed * 0.2, 0, 0])
    off0 = off_the_flap(mesh2.P[ids2], 0.0, [0, 0, 0])
    # (the first mesh's own wall points against the flap as it starts: what the mesher's rounding of the sharp edges is)
    mesh0 = Mesh(str(case))
    q0 = next(x for x in mesh0.patches if x['name'] == 'flap')
    ids0 = np.unique(np.concatenate([mesh0.face_points(f_) for f_ in range(q0['start'], q0['start'] + q0['n'])]))
    own = off_the_flap(mesh0.P[ids0], 0.0, [0, 0, 0]).max()
    cell = h / 4                                           # the cells at the flap; its sharp edges are rounded by a fraction of one
    check(np.median(off) < 1e-4 and off.max() < 0.3 * cell and off0.max() > 0.02,
          'the flap in the mesh for 0.2 s is where the motion puts it: of its %d wall points half lie within %.1g m of that surface and all within %.2g m (the first mesh, of its own: %.2g m; '
          'the sharp edges are rounded), and up to %.2g m from where the flap started' % (len(ids2), np.median(off), off.max(), own, off0.max()))
    errs = [q['message'] for q in S.problems(case, mdl) if q['level'] == 'error']
    check(not errs, 'the setup is complete now' + (': ' + '; '.join(errs)[:200] if errs else ''))
    again = RM.make_meshes(case, a.build, a.threads, say=lambda x: None)
    check(all(q['status'] == 'kept' for q in again), 'meshes that are there are kept when the tool is run again')

    print('the files')
    S.write(case, mdl)
    d = (case / 'constant' / 'dynamicMeshDict').read_text()
    flat = ' '.join(d.split())
    check(('type velocityLaplacian;' in flat if int(version) >= 14 else 'motionSolver velocityLaplacian;' in flat) and 'inverseDistance (flap)' in flat,
          'the mesh round the body follows it: a velocity Laplace equation, stiff near the flap')
    check('type meshToMesh;' in flat and 'times (0.1 0.2);' in flat, 'the mesh is replaced at 0.1 s and 0.2 s (OpenFOAM\'s mesh-to-mesh mapping)')
    pm = (case / '0' / 'pointMotionU').read_text()
    blk = pm[pm.index('flap'):]
    blk = ' '.join(blk[:blk.index('}')].split())
    check('type prescribedBodyVelocity;' in blk and re.search(r'omega\s+%s' % re.escape('%.6g' % w)[:6], blk) is not None and re.search(r'velocity \(0\.5 0(\.0)? 0(\.0)?\)', blk) is not None
          and len(re.findall(r'type\s+fixedValue;', pm)) >= 3, 'the wall points of the flap turn at %.4g rad/s and travel at 0.5 m/s; the other boundaries stand' % w)
    u = (case / '0' / 'U').read_text()
    cd = (case / 'system' / 'controlDict').read_text()
    fv = ' '.join((case / 'system' / 'fvSolution').read_text().split())
    check(re.search(r'flap\s*\{\s*type\s+movingWallVelocity', u[u.index('boundaryField'):]) is not None and 'libprescribedBodyMotion.so' in cd
          and 'cellMotionU' in fv and 'correctPhi yes' in fv, 'the flap\'s walls carry the fluid with them, the add-on is named, the mesh motion has its solver')

    types = lambda b: dict(re.findall(r'^\s*([A-Za-z_][\w.]*)\s*\{\s*type\s+(\w+);', Path(b).read_text(errors='replace'), re.M))   # noqa: E731
    own = types(case / 'constant' / 'polyMesh' / 'boundary')
    check(own.get('sides') == 'wall' and all(types(case / 'constant' / 'meshes' / n / 'polyMesh' / 'boundary') == own for n in ('0.1', '0.2')),
          'writing the case gives the meshes for the later places the patch types of its boundary conditions too (sides: %s)' % own.get('sides'))
    shutil.rmtree(case / 'constant' / 'meshes' / '0.2')
    RM.make_meshes(case, a.build, a.threads, say=lambda x: None)
    check(types(case / 'constant' / 'meshes' / '0.2' / 'polyMesh' / 'boundary') == own, 'a mesh made after the case was written takes them as well')

    print('the motion, run without flow')
    run = case.parent / (case.name + '_motion_only')
    shutil.rmtree(run, ignore_errors=True)
    (run / 'system').mkdir(parents=True)
    (run / '0').mkdir()
    shutil.copytree(case / 'constant', run / 'constant')
    shutil.copy(case / '0' / 'pointMotionU', run / '0' / 'pointMotionU')
    for n in ('fvSchemes', 'fvSolution'):
        shutil.copy(case / 'system' / n, run / 'system' / n)
    libs = next(x for x in re.findall(r'^\s*libs\s[^;]*;', cd, re.M) if 'libprescribedBodyMotion' in x)
    (run / 'system' / 'controlDict').write_text(HEAD % 'controlDict' + 'application foamRun; solver movingMesh;\n%s\nstartFrom startTime; startTime 0; stopAt endTime; '
                                                 'endTime %g; deltaT %g; writeControl runTime; writeInterval %g; writeFormat ascii; writePrecision 12; timePrecision 6;\n' % (libs, end, dt, end))
    subprocess.run(['bash', '-c', 'source "%s" >/dev/null 2>&1; cd "%s" && foamRun > log.foamRun 2>&1; checkMesh -latestTime > log.checkMesh 2>&1' % (bashrc, run)])
    log = (run / 'log.foamRun').read_text(errors='replace')
    if not check(log.rstrip().endswith('End') and 'Mapping to mesh time 0.1' in log and 'Mapping to mesh time 0.2' in log,
                 'the run ends, having replaced the mesh at 0.1 s and at 0.2 s'):
        mm = re.search(r'FOAM FATAL[^\n]*\n(.*?)\n\s*\n', log, re.S)
        print('        ' + (mm.group(1).replace('\n', ' | ')[:500] if mm else log[-400:].replace('\n', ' | ')))
        return
    last = run / ('%g' % end) / 'polyMesh' / 'points'
    if check(last.exists(), 'the moved mesh is written at the end'):
        p1 = ascii_points(last)
        if check(len(p1) == len(mesh2.P), 'it is the mesh for 0.2 s, moved on (%d points)' % len(p1)):
            # from 0.2 s to 0.3 s: turned by w x 0.1 about the axis through the travelled origin, moved on by 0.05 m
            o = np.array([speed * 0.2, 0.0, 0.0])
            exact = o + np.array([speed * 0.1, 0, 0]) + (mesh2.P[ids2] - o) @ RM.rotation([0, 0, 1], w * 0.1).T
            err = np.abs(p1[ids2] - exact).max()
            check(err < 1e-9, 'the flap\'s wall points are where the rigid motion puts them: %.2g m off after 20 steps of 0.6 degrees and 2.5 mm' % err)
            off3 = off_the_flap(p1[ids2], w * end, [speed * end, 0, 0])
            check(np.median(off3) < 1e-4 and off3.max() < 0.3 * cell, 'that is the flap turned by %.0f degrees and moved by %.2f m since the start' % (math.degrees(w * end), speed * end))
            rest = np.setdiff1d(np.unique(np.concatenate([mesh2.face_points(f_) for x in mesh2.patches if x['name'] != 'flap'
                                                          for f_ in range(x['start'], x['start'] + x['n'])])), ids2)
            check(np.abs(p1[rest] - mesh2.P[rest]).max() < 1e-9, 'the other boundaries have not moved')
    cm = (run / 'log.checkMesh').read_text(errors='replace')
    sk = re.search(r'Max skewness = ([\d.]+)', cm)
    no = re.search(r'non-orthogonality Max: ([\d.]+)', cm)
    check('Mesh OK' in cm, 'the moved mesh passes its check (max skewness %s, max non-orthogonality %s)' % (sk.group(1)[:5] if sk else '?', no.group(1)[:5] if no else '?'))


if __name__ == '__main__':
    main()
    print('%d checks failed' % len(FAILED) if FAILED else 'all checks passed')
    sys.exit(1 if FAILED else 0)
