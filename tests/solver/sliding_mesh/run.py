#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Sliding-mesh test: a duct whose middle (a cylinder about the flow axis) turns.

    tests/solver/sliding_mesh/run.py [--build DIR] [--threads N] [--work DIR] [stream paddle rocking turbine]

Two regions are meshed with the snapped mesher, joined by tools/solver/sliding.py and run with
the real solver on one process:

  stream   nothing in the turning region. The exact answer is the uniform stream whatever the
           rotation, so every deviation is the interface's: velocity within 0.5 % and pressure
           within 1 % of the dynamic pressure after a quarter turn, coverage of the interface 1.
  paddle   a flat paddle turns in the region: the run must finish, the interface stay covered
           and what flows in flow out; the results view shows the paddle where it has turned to.
  rocking  the same paddle rocks to and fro (20 degrees either way at 2 Hz) for a quarter of a
           period: it must stand at 20 degrees at the end.
  turbine  two blades tilted 45 degrees, free to turn, in a stream of 5 m/s, from rest: the
           wheel must speed up the way the flow's torque on it points, and the angular momentum
           it gains must be the torque summed over time (the monitor's moment on the blades).

About two minutes. The OpenFOAM version is that of the mesher build (default: build-of14 when
it exists, else build)."""
import argparse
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

H, X0, X1, R = 0.05, -0.25, 0.25, 0.35
FAILED = []


def check(ok, what):
    print(('  ok    ' if ok else '  FAIL  ') + what)
    if not ok:
        FAILED.append(what)
    return ok


CUT_ROTOR = False        # --cut-rotor: the turning region is meshed with cut cells (the rest snapped)


def write_case(d, model, patches, refine, cut=False):
    (d / 'system').mkdir(parents=True)
    (d / 'constant').mkdir()
    model.write(d / 'constant' / 'geom.fms', feature_angle=30)
    text = 'FoamFile { version 2.0; format ascii; class dictionary; object meshDict; }\n'
    text += 'surfaceFile "constant/geom.fms";\nmaxCellSize %g;\n' % H
    text += 'localRefinement\n{\n' + ''.join('    %s { cellSize %g; }\n' % (p, H / 2) for p in refine) + '}\n'
    text += 'renameBoundary\n{\n    newPatchNames\n    {\n' + ''.join(
        '        %s { newName %s; type %s; }\n' % (p, p, t) for p, t in patches) + '    }\n}\n'
    if cut:
        # (a cell's small faces on the interface united: narrow strips along the surface's facet edges and the
        # tilted pieces at the rim are covered badly by the other side's faces)
        text += 'cutCell { enabled true; uniteSmallFacesOn (%s); }\n' % ' '.join(p for p, _ in patches if 'nterface' in p)
    (d / 'system' / 'meshDict').write_text(text)
    head = 'FoamFile { version 2.0; format ascii; class dictionary; object %s; }\n'
    (d / 'system' / 'controlDict').write_text(head % 'controlDict' + 'application cartesianMesh; startFrom latestTime; startTime 0; '
                                              'stopAt endTime; endTime 1; deltaT 1; writeControl timeStep; writeInterval 1;\n')
    (d / 'system' / 'fvSchemes').write_text(head % 'fvSchemes' + 'gradSchemes { default Gauss linear; } divSchemes { default none; } '
                                            'laplacianSchemes { default Gauss linear corrected; }\n'
                                            'interpolationSchemes { default linear; } snGradSchemes { default corrected; }\n')
    (d / 'system' / 'fvSolution').write_text(head % 'fvSolution')


def empty():
    return G.Model(np.zeros((0, 3)), np.zeros((0, 3), int), np.zeros(0, int), [])


def regions(work, body):
    m = empty()
    m.op_add_box((-1.0, -0.6, -0.6), (2.0, 0.6, 0.6), faces=['inlet', 'outlet', 'sides', 'sides', 'sides', 'sides'])
    m.op_add_cylinder((X0, 0, 0), (X1, 0, 0), R, name='statorInterface', segments=128)
    write_case(work / 'stator', m, [('inlet', 'patch'), ('outlet', 'patch'), ('sides', 'patch'), ('statorInterface', 'patch')],
               ['statorInterface'])
    m = empty()
    m.op_add_cylinder((X0, 0, 0), (X1, 0, 0), R, name='rotorInterface', segments=128)
    patches, refine = [('rotorInterface', 'patch')], ['rotorInterface']
    if body == 'turbine':
        # two blades: a plate facing the stream, tilted 45 degrees about its own (radial) axis, and its
        # image half a turn round the axis
        m = empty()
        m.op_add_box((-0.012, 0.06, -0.06), (0.012, 0.22, 0.06), name='paddle', type='wall')
        m.op_rotate('y', 45.0)
        m.op_pattern(['paddle'], 2, axis='x')
        m.op_add_cylinder((X0, 0, 0), (X1, 0, 0), R, name='rotorInterface', segments=128)
        patches, refine = [('rotorInterface', 'patch'), ('paddle', 'wall')], ['rotorInterface', 'paddle']
    elif body:
        m.op_add_box((-0.04, -0.22, -0.03), (0.04, 0.22, 0.03), name='paddle', type='wall')
        patches.append(('paddle', 'wall'))
        refine.append('paddle')
    write_case(work / 'rotor', m, patches, refine, cut=CUT_ROTOR)


def field(case, time, name, n):
    raw = (case / time / name).read_bytes()
    m = re.search(rb'internalField\s+nonuniform\s+List<\w+>\s*(\d+)\s*\(', raw)
    count = int(m.group(1))
    if re.search(rb'format\s+binary', raw[:600]):
        return np.frombuffer(raw, np.float64, count * n, m.end()).reshape(count, n)
    body = raw[m.end():].decode(errors='replace')
    return np.array(re.findall(r'[-+0-9.eE]+', body[:body.index('\n)')]), float)[:count * n].reshape(count, n)


def results_view(case, time, end, angle=None):
    """The results back end on a sliding-mesh case: the velocity is there (VTK drops fields whose
    coupling patches carry values unless they are cleaned), and the paddle is where it has turned to."""
    sys.path.insert(0, str(REPO / 'tools' / 'post'))
    import fields as F
    info = F.info(str(case))
    ids = [f['id'] for f in info['fields']]
    if not check('U' in ids and 'p' in ids, 'the results view offers velocity and pressure (%s)' % ', '.join(ids[:6])):
        return
    paddle = F.patches(str(case), time, 'U', ['paddle'])
    paddle = (paddle['patches'] if isinstance(paddle, dict) else paddle)[0]
    lo, hi = np.array(paddle['bounds'])
    turn = 2 * np.pi * end if angle is None else np.radians(angle)     # 60 rpm, or the angle given
    y = 0.22 * abs(np.cos(turn)) + 0.03 * abs(np.sin(turn))
    z = 0.22 * abs(np.sin(turn)) + 0.03 * abs(np.cos(turn))
    check(abs(hi[1] - y) < 0.004 and abs(hi[2] - z) < 0.004 and abs(lo[1] + y) < 0.004,
          'the paddle is shown where it has turned to (%.0f degrees: y +-%.3f, z +-%.3f; shown %.3f, %.3f)' % (np.degrees(turn), y, z, hi[1], hi[2]))
    if angle is None:
        tip = 2 * np.pi * np.hypot(0.22, 0.03)
        check(0.9 * tip < paddle['range'][1] < 1.02 * tip, 'the speed on the paddle is the wall\'s own (up to %.3f, tip %.3f)' % (paddle['range'][1], tip))
    else:
        check(paddle['range'][1] < 0.05, 'at the end of its swing the paddle stands still (speed on it up to %.3f)' % paddle['range'][1])


def one(name, args, bashrc, body, end, dt, rock=None, free=None):
    import setup as S
    import sliding
    print(name)
    work = args.work / name
    shutil.rmtree(work, ignore_errors=True)
    regions(work, body)
    for c in ('stator', 'rotor'):
        subprocess.run([str(REPO / 'tests' / 'tools' / 'run_mesher.sh'), str(work / c), str(args.build), str(args.threads), '10', '5'],
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, env=dict(os.environ, EXTENDED='0', LAYER_REPORT='0'))
        status = (work / c / 'STATUS').read_text().strip() if (work / c / 'STATUS').exists() else 'no STATUS'
        if not check(status.startswith('PASS'), 'the %s region meshes (%s)' % (c, status[:60])):
            return
    try:
        r = sliding.assemble(work / 'stator', work / 'rotor', work / 'case', bashrc=bashrc, axis=[1, 0, 0], origin=[0, 0, 0], rpm=60)
    except sliding.SlidingError as e:
        check(False, 'the two regions are joined (%s)' % e)
        return
    case = work / 'case'
    types = {p['name']: p['type'] for p in S.read_patches(case)}
    check(r['meshOK'] and 'rotating' in r['zones'], 'joined: %s cells, checkMesh passes, cell zone "rotating"' % r['cells'])
    check(sum(t == 'nonConformalCyclic' for t in types.values()) == 2, 'the interface is a non-conformal couple')
    m = S.load(case)
    check(m['boundaries']['rotorInterface']['role'] == 'slidingInterface' and m['boundaries']['statorInterface']['role'] == 'slidingInterface',
          'the two interface patches are recognised as a sliding interface')
    speed = free['speed'] if free else 1.0
    for path, value in [('physics.turbulence', 'laminar'), ('boundaries.inlet.role', 'velocityInlet'), ('boundaries.inlet.speed', speed),
                        ('boundaries.outlet.role', 'pressureOutlet'), ('boundaries.sides.role', 'wall'), ('boundaries.sides.motion', 'slip'),
                        ('initial.U', [speed, 0, 0]), ('run.endTime', end), ('run.deltaT', dt), ('run.writeInterval', end),
                        ('run.adjustTimeStep', False)] + ([('boundaries.paddle.motion', 'frame')] if body else []) + (
                            [('physics.rotationMotion', 'oscillating'), ('physics.rotationAmplitude', rock[0]),
                             ('physics.rotationFrequency', rock[1])] if rock else []) + (
                            [('physics.rotationMotion', 'free'), ('physics.rotationInertia', free['inertia']), ('physics.rotationRpm', 0.0),
                             ('numerics.outerCorrectors', free.get('outer', 3)), ('monitors.forcePatches', ['paddle']),
                             ('monitors.forceOrigin', [0.0, 0.0, 0.0])] if free else []):
        m = S.set_value(case, m, path, value)
    try:
        S.write(case, m)
    except S.SetupError as e:
        check(False, 'the case files are written (%s)' % e)
        return
    U = (case / '0' / 'U').read_text()
    check('movingWallSlipVelocity' in U and (not body or 'movingWallVelocity' in U) and (case / 'constant' / 'dynamicMeshDict').exists(),
          'mesh motion and moving-wall conditions are written')
    subprocess.run(['bash', '-c', 'source "$1" >/dev/null 2>&1; cd "$2" && foamRun > log.foamRun 2>&1', 'bash', bashrc, str(case)])
    log = (case / 'log.foamRun').read_text(errors='replace')
    steps = len(re.findall(r'^Time = ', log, re.M))
    if not check(bool(re.search(r'^End', log, re.M)) and 'nan' not in log.lower(), 'the solver finishes (%d steps)' % steps):
        return
    cov = sliding.coverage(case)
    check(cov['fits'], 'the interface stays covered (lowest average %.6f, lowest minimum %.4f)'
          % (min(cov['source']['worstAverage'], cov['target']['worstAverage']), min(cov['source']['worstMin'], cov['target']['worstMin'])))
    times = sorted((d.name for d in case.iterdir() if d.is_dir() and re.fullmatch(r'[0-9.eE+-]+', d.name) and float(d.name) > 0), key=float)
    Uf, p = field(case, times[-1], 'U', 3), field(case, times[-1], 'p', 1)
    if free:
        import run as Rn
        check('sixDoFRigidBodyMotion' in (case / 'constant' / 'dynamicMeshDict').read_text(), 'the mesh motion is a rigid body driven by the flow')
        pr, mon = Rn.progress(case), Rn.monitors(case, m)
        spin = [(t, w[0]) for t, w in zip(pr['time'], pr['spin'] or []) if w]
        if check(len(spin) > 20 and mon['forces'] is not None, 'the monitor records the wheel\'s speed and the moment on its blades'):
            tw, w = np.array([a for a, _ in spin]), np.array([b for _, b in spin])
            tm, mx = np.array(mon['forces']['time']), np.array(mon['forces']['Mx'])
            torque = np.interp(tw, tm, mx)
            # (after the impulsive start: in its first steps the torque is a spike that step-end samples do not sum)
            k0 = int(np.searchsorted(tw, 0.1 * tw[-1]))
            gain = free['inertia'] * (w[-1] - w[k0])
            impulse = float(np.sum(0.5 * (torque[k0 + 1:] + torque[k0:-1]) * np.diff(tw[k0:])))
            late = slice(len(w) // 4, None)
            check(abs(w[-1]) > 5 * abs(w[0]) + 1e-3 and np.sign(w[-1]) == np.sign(np.mean(mx[len(mx) // 4:])),
                  'the wheel speeds up from rest the way the torque points: %.2f rad/s after %.2f s' % (w[-1], tw[-1]))
            check(bool(np.all(np.diff(np.abs(w[late])) > -1e-6 * abs(w[-1]))), 'steadily (its speed never falls back)')
            check(abs(gain / impulse - 1) < 0.03, 'the angular momentum gained after the start, %.4g kg m2/s, is the torque summed over that time, %.4g (%+.1f %%)'
                  % (gain, impulse, 100 * (gain / impulse - 1)))
            print('        for scale: with no load the wheel would run at about U / (r tan 45) = %.0f rad/s' % (speed / 0.14))
    if rock:
        check('oscillatingRotatingMotion' in (case / 'constant' / 'dynamicMeshDict').read_text(), 'the mesh motion is an oscillating rotation')
        results_view(case, times[-1], end, rock[0] * np.sin(2 * np.pi * rock[1] * end))
    elif body and not free:
        results_view(case, times[-1], end)
    if body:
        flows = []
        for f in ('flow_inlet', 'flow_outlet'):
            rows = [l.split() for l in (case / 'postProcessing' / f / '0' / 'surfaceFieldValue.dat').read_text().splitlines() if l and l[0] != '#']
            flows.append(float(rows[-1][1]))
        check(abs(flows[0] + flows[1]) < 1e-6 * abs(flows[0]), 'what flows in flows out (%.6g, %.6g)' % tuple(flows))
        check(np.abs(Uf).max() < 10 * speed, 'the velocities stay bounded (largest %.2f for a stream of %g)' % (np.abs(Uf).max(), speed))
    else:
        dev = np.linalg.norm(Uf - np.array([1.0, 0, 0]), axis=1)
        check(dev.max() < 0.005, 'the stream stays uniform through the turning region: largest velocity deviation %.3f %%' % (100 * dev.max()))
        check(np.abs(p).max() < 0.01 * 0.5, 'and the pressure: within %.2f %% of the dynamic pressure' % (100 * np.abs(p).max() / 0.5))


def main():
    ap = argparse.ArgumentParser()
    default = REPO / 'build-of14' if (REPO / 'build-of14' / 'bin' / 'cartesianMesh').exists() else REPO / 'build'
    ap.add_argument('--build', type=Path, default=default)
    ap.add_argument('--threads', type=int, default=3)
    ap.add_argument('--work', type=Path, default=REPO / 'work' / 'solver_tests' / 'sliding_mesh')
    ap.add_argument('--cut-rotor', action='store_true', help='mesh the turning region with cut cells (its rim then lies on the true circle: see the regression case cylinder_rim_cut_cells)')
    ap.add_argument('names', nargs='*', help='stream, paddle, rocking, turbine (default: all)')
    args = ap.parse_args()
    args.build, args.work = args.build.resolve(), args.work.resolve()
    global CUT_ROTOR
    CUT_ROTOR = args.cut_rotor
    if CUT_ROTOR and args.work.name == 'sliding_mesh':
        args.work = args.work.parent / 'sliding_mesh_cut'
    f = args.build / 'openfoam_bashrc'
    bashrc = f.read_text().strip() if f.exists() else '/opt/openfoam13/etc/bashrc'
    m = re.search(r'openfoam[-_]?(\d+)', bashrc, re.I)
    os.environ['MESHER_OPENFOAM_VERSION'] = m.group(1) if m else '13'
    print('OpenFOAM %s, mesher build %s' % (os.environ['MESHER_OPENFOAM_VERSION'], args.build))
    want = lambda n: not args.names or n in args.names
    if want('stream'):
        one('stream', args, bashrc, False, 0.25, 0.004)
    if want('paddle'):
        one('paddle', args, bashrc, True, 0.1, 0.002)
    if want('rocking'):
        one('rocking', args, bashrc, True, 0.125, 0.0025, rock=(20.0, 2.0))
    if want('turbine'):
        one('turbine', args, bashrc, 'turbine', 0.2, 0.002, free={'inertia': 5e-4, 'speed': 5.0, 'outer': int(os.environ.get('FREE_OUTER', 3))})
    print('%d checks failed' % len(FAILED) if FAILED else 'all checks passed')
    sys.exit(1 if FAILED else 0)


if __name__ == '__main__':
    main()
