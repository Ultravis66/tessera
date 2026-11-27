#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""The mesh round a body that is free about all three axes with tilted principal axes, moved by OpenFOAM 13's mover
add-on (placedSixDoFRigidBodyMotion) or OpenFOAM 14's: a dry run (no flow, the body moved by its start velocities
and an acceleration alone) with OpenFOAM's mesh-motion-only solver.

    tests/solver/body_motion/mover13.py [--build DIR] [--time T] [--addon-only]

Needs the flap case of tests/solver/remesh/body.py (work/solver_tests/remesh_body_of<version>, meshed); copies are
used. The flap (a plate turned 30 degrees about z, so its principal axes are not along x, y, z) is freed in all six
directions; the setup writes the start frame as the principal axes, Q0, which is neither the unit matrix nor a turn
about the axis the flap turns about. (OpenFOAM's Newmark solver keeps the angular momentum fixed in the body's frame,
so the body turns about a fixed axis in space rather than tumbling.)

First motion: turning at (0.5, 0.3, 3) rad/s, about no principal axis, with a velocity, pulled along x, for 0.2 s
(35 degrees, 74 mm), in a variant of that channel whose side walls are clear of the band (0.4 m from the flap's
tips: the mover gets the distances as given; in body.py's channel they are 0.3 m away and the setup draws the band
in). Run with the mover the setup writes and, for comparison, with OpenFOAM's own. Checked:
  1. the flap's wall points are where the body's state puts them: c + Q Q0^T (p0 - c0);
  2. checkMesh at every saved time: no cell of negative volume, the mesh passes, the band's quality sane;
  3. the mesh beyond outerDistance has not moved;
  4. OpenFOAM's own mover: OpenFOAM 13's folds the mesh, OpenFOAM 14's puts the body elsewhere than its state says;
  5. (OpenFOAM 13) the band moves exactly as OpenFOAM 14's mover moves it (its weights and its septernion average).
  2n. the same motion in body.py's channel, the band drawn in, taken to 1.4 times the angle limit in force there:
     no cell of negative volume, the mesh passes, the wall points exact, the mesh beyond the band still.
Then the motion of the flow run tests/solver/remesh/body_flow.py --free (turning about the span, carried across the
stream) taken (6) to the setup's re-mesh angle alone, to its re-mesh travel alone, and along that run's path to the
angle limit: no cell of negative volume, the mesh passes. With OpenFOAM 13's own weights (the add-on before
2026-11-26) the band folded on that path at 22 degrees and 0.107 m, and the flow run diverged there. The limits are
those the setup gives on the flow runs' mesh, whose band is drawn in (0.263 m: 16.9 degrees, 0.0915 m); the path
(6) goes to a share of 1.36 of them and (7) to 1.41, the margin the band must keep beyond them (the run's watcher
sees the limits a step or two late).
Needs the add-ons built (tools/solver/openfoam/build.sh; MESHER_OF_MODELS names another prefix)."""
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


def angle(r):
    return float(np.degrees(np.arccos(np.clip((np.trace(r) - 1) / 2, -1, 1))))


def checkmesh_times(bashrc, case):
    """checkMesh at every saved time after 0: {time: {'neg', 'ok', 'nonortho', 'skew', 'severe'}}"""
    subprocess.run(['bash', '-c', 'source "%s" >/dev/null 2>&1; cd "%s" && checkMesh -noZero > log.checkMesh.times 2>&1' % (bashrc, case)])
    log = (case / 'log.checkMesh.times').read_text(errors='replace')
    out = {}
    for b in re.split(r'\n(?=Time = )', log):
        m = re.match(r'Time = ([\d.eE+-]+)', b)
        if not m:
            continue
        neg = re.search(r'Number of negative volume cells: (\d+)', b)
        no = re.search(r'non-orthogonality Max: ([\d.]+)', b)
        sk = re.search(r'Max skewness = ([\d.eE+-]+)', b)
        sev = re.search(r'Number of severely non-orthogonal \(> \d+ degrees\) faces: (\d+)', b)
        out[float(m.group(1))] = {'neg': int(neg.group(1)) if neg else 0, 'ok': 'Mesh OK' in b,
                                  'nonortho': float(no.group(1)) if no else float('nan'), 'skew': float(sk.group(1)) if sk else float('nan'),
                                  'severe': int(sev.group(1)) if sev else 0}
    return out


def run_case(S, RM, bashrc, version, src, case, own, end, dt, write, untilted=False, motion=None, held=False):
    """Set up and run one dry run. own: OpenFOAM's own mover in place of the add-on's. untilted: the products of
    inertia left out (principal axes along x, y, z, start frame the unit matrix), and the add-on's mover named where
    the setup writes OpenFOAM's (own False). motion: (angular velocity, velocity, acceleration) at the start.
    held: free to travel along y and to turn about z only.
    -> dict of measured numbers, or None if it could not run."""
    w0, v0, g0 = motion or ([0.5, 0.3, 3.0], [0.0, 0.2, 0.1], [3.0, 0.0, 0.0])
    shutil.rmtree(case, ignore_errors=True)
    case.mkdir(parents=True)
    for name in ('constant', 'system'):
        shutil.copytree(src / name, case / name)
    shutil.rmtree(case / 'constant' / 'meshes', ignore_errors=True)
    mdl = S.load(case)
    mdl['physics']['bodyState'] = None
    mdl['physics']['bodyStateHistory'] = []
    S.save(case, mdl)
    mdl = S.load(case)
    for path, value in [('physics.bodyFreeX', not held), ('physics.bodyFreeY', True), ('physics.bodyFreeZ', not held),
                        ('physics.bodyTurnX', not held), ('physics.bodyTurnY', not held), ('physics.bodyTurnZ', True),
                        ('physics.bodyAngularVelocity', list(w0)), ('physics.bodyVelocity', list(v0)),
                        ('physics.bodyGravity', list(g0)), ('physics.bodyTest', True), ('physics.bodyRemesh', False),
                        ('physics.bodyRestraints', False)] + ([('physics.bodyInertiaProducts', [0.0, 0.0, 0.0])] if untilted else []) + [
                        ('numerics.outerCorrectors', 1), ('run.endTime', end), ('run.deltaT', dt), ('run.adjustTimeStep', False),
                        ('run.writeInterval', write), ('run.cores', 1)]:
        mdl = S.set_value(case, mdl, path, value)
    S.save(case, mdl)
    errs = [q['message'] for q in S.problems(case, mdl) if q['level'] == 'error']
    if not check(not errs, 'the setup is complete' + (': ' + '; '.join(errs)[:300] if errs else '')):
        return None
    S.write(case, mdl)
    dmd = case / 'constant' / 'dynamicMeshDict'
    dyn = dmd.read_text()
    flat = ' '.join(dyn.split())
    want = 'motionSolver placedSixDoFRigidBodyMotion;' if version == '13' else 'type placedSixDoFRigidBodyMotion;'
    check(want in flat, 'OpenFOAM %s, %s: the setup writes the add-on\'s mover (%s)'
          % (version, 'free along y and about z' if held else 'all six directions free, principal axes ' + ('along x, y, z' if untilted else 'tilted'), want))
    if own:
        dyn = re.sub(r'(^\s*motionSolver\s+)placedSixDoFRigidBodyMotion;', r'\1sixDoFRigidBodyMotion;', dyn, flags=re.M)
        dyn = re.sub(r'(^\s*type\s+)placedSixDoFRigidBodyMotion;', r'\1sixDoFRigidBodyMotion;', dyn, flags=re.M)
        dmd.write_text(dyn)
    c0, q0 = RM.mover_start(case)
    cd = (case / 'system' / 'controlDict').read_text()
    libs = [x for x in re.findall(r'^\s*libs\s[^;]*;', cd, re.M) if 'of_models' in x]
    (case / 'system' / 'controlDict').write_text(HEAD % 'controlDict' + 'application foamRun; solver movingMesh;\n%s\nstartFrom latestTime; startTime 0; stopAt endTime; '
                                                 'endTime %g; deltaT %g; writeControl runTime; writeInterval %g; writeFormat ascii; writePrecision 15; timePrecision 6;\n'
                                                 % ('\n'.join(libs), end, dt, write))
    subprocess.run(['bash', '-c', 'source "%s" >/dev/null 2>&1; cd "%s" && foamRun > log.foamRun 2>&1' % (bashrc, case)])
    log = (case / 'log.foamRun').read_text(errors='replace')
    if not log.rstrip().endswith('End'):
        mm = re.search(r'FOAM FATAL[^\n]*\n(.*?)\n\s*\n', log, re.S)
        check(False, 'the mesh-motion run finishes %g s' % end)
        print('        ' + (mm.group(1).replace('\n', ' | ')[:500] if mm else log[-500:].replace('\n', ' | ')))
        return None
    sys.path.insert(0, str(REPO / 'tools' / 'summary'))
    from layer_report import Mesh, read_list
    m0 = Mesh(str(src))
    p0 = np.asarray(m0.P, float)
    qf = next(p for p in m0.patches if p['name'] == 'flap')
    wall = np.unique(np.concatenate([m0.face_points(fi) for fi in range(qf['start'], qf['start'] + qf['n'])]))
    # the distances the mover was given (drawn in from the user's where another boundary is near: setup.body_band)
    inner, outer = (float(re.search(r'^\s*%sDistance\s+([^;\s]+);' % k, dmd.read_text(), re.M).group(1)) for k in ('inner', 'outer'))
    from scipy.spatial import cKDTree
    dist = cKDTree(p0[wall]).query(p0)[0]           # to the nearest wall point: at least the distance to the walls
    far = dist > outer * (1 + 1e-6) + 1e-9
    times = sorted(float(d.name) for d in case.iterdir() if d.is_dir() and re.match(r'^[\d.eE+-]+$', d.name) and float(d.name) > 0
                   and (d / 'polyMesh' / 'points').exists())
    cm = checkmesh_times(bashrc, case)
    rows = []
    for t in times:
        name = next(d.name for d in case.iterdir() if d.is_dir() and re.match(r'^[\d.eE+-]+$', d.name) and abs(float(d.name) - t) < 1e-12)
        st = RM.read_body_state(case, t)
        c, q = np.array(st['centre']), np.array(st['orientation']).reshape(3, 3)
        r = q @ q0.T
        p = np.asarray(read_list(case / name / 'polyMesh' / 'points', 'points'), float)
        exact = c + (p0[wall] - c0) @ r.T
        off = float(np.linalg.norm(p[wall] - exact, axis=1).max())
        moved_far = float(np.linalg.norm(p[far] - p0[far], axis=1).max()) if far.any() else 0.0
        info = cm.get(t, {'neg': -1, 'ok': False, 'nonortho': float('nan'), 'skew': float('nan'), 'severe': -1})
        rows.append({'t': t, 'turn': angle(r), 'travel': float(np.linalg.norm(c - c0)), 'off': off, 'far': moved_far, **info})
    # the rotation of the start frame, and how far the axis of the body's turning is from what OpenFOAM 13 turns the band about
    r_end = np.array(RM.read_body_state(case)['orientation']).reshape(3, 3) @ q0.T
    band13 = q0.T @ r_end @ q0                       # OpenFOAM 13's band rotation, Q0^T Q
    pts = np.asarray(read_list(case / name / 'polyMesh' / 'points', 'points'), float)
    # the band against OpenFOAM 14's mover (see band14), where OpenFOAM 13 wrote its weights (0/motionScale)
    band_off = None
    ms = case / '0' / 'motionScale'
    if ms.exists() and not own:
        mm = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(([^)]*)\)', ms.read_text(), re.S)
        sc = np.array(mm.group(2).split(), float)
        held = np.zeros(len(p0), bool)               # points of the other boundaries: OpenFOAM 13 holds them (fixedValue)
        for pq in m0.patches:
            if pq['name'] != 'flap':
                for fi in range(pq['start'], pq['start'] + pq['n']):
                    held[m0.face_points(fi)] = True
        st = RM.read_body_state(case)
        band = (sc > 1e-12) & (sc < 1 - 1e-12) & ~held
        r_ = np.array(st['orientation']).reshape(3, 3) @ q0.T
        band_off = float(np.linalg.norm(band14(p0[band], sc[band], c0, np.array(st['centre']), r_) - pts[band], axis=1).max())
    return {'rows': rows, 'points': pts, 'band_off': band_off, 'q0': q0, 'r_end': r_end, 'band13_vs_body': angle(band13 @ r_end.T), 'nfar': int(far.sum()), 'n': len(p0),
            'nwall': len(wall), 'inner': inner, 'outer': outer}


def band14(p0, s, c0, c, r):
    """Where OpenFOAM 14's mover (pointMeshMovers::multiRigidBody, with the body's transformation of the add-on
    for 14) puts points of the band with OpenFOAM's cosine weights s: the weight limited as s/(1 - s)^0.62 against
    the rest's 1 and normalised, and the weighted average of the body's septernion (t, q) (a point goes to
    q (p0 - t)) with no motion: t weighted, q weighted and normalised."""
    from scipy.spatial.transform import Rotation as Rot
    ws = s / np.maximum(1 - s, 1e-15) ** 0.62
    w = ws / (1 + ws)
    b = c - r @ c0                                   # where the origin goes
    t = -(r.T @ b)
    q = Rot.from_matrix(r).as_quat()                 # x y z w
    if q[3] < 0:
        q = -q
    qq = w[:, None] * q + (1 - w)[:, None] * np.array([0.0, 0.0, 0.0, 1.0])
    qq /= np.linalg.norm(qq, axis=1)[:, None]
    return Rot.from_quat(qq).apply(p0 - w[:, None] * t)


def table(res):
    print('        %6s %7s %7s %10s %10s %5s %8s %6s %6s %4s' % ('time', 'turned', 'travel', 'wall off', 'far moved', 'neg', 'nonorth', 'severe', 'skew', 'OK'))
    for x in res['rows']:
        print('        %6.3f %6.1fd %6.3fm %10.2g %10.2g %5d %8.1f %6d %6.2f %4s' % (x['t'], x['turn'], x['travel'], x['off'], x['far'], x['neg'],
                                                                            x['nonortho'], x['severe'], x['skew'], 'yes' if x['ok'] else 'no'))


def clear_channel(a, src, version):
    """The flap of tests/solver/remesh/body.py in a variant of its channel whose side walls are 0.7 m off its axis,
    0.4 m from the flap's tips: clear of the band (0.35 m), so the mover is given the distances as the user gave them.
    Meshed once with that test's settings; its solver setup is the one of src. -> the case or None."""
    case = a.work / ('mover13_clear_of' + version)
    if (case / 'constant' / 'polyMesh' / 'owner').exists() and (case / 'system' / 'solverSetup.json').exists():
        return case
    sys.path.insert(0, str(REPO / 'tools' / 'preprocess'))
    import surface as G
    shutil.rmtree(case, ignore_errors=True)
    (case / 'constant').mkdir(parents=True)
    (case / 'system').mkdir()
    m = G.Model(np.zeros((0, 3)), np.zeros((0, 3), int), np.zeros(0, int), [])
    m.op_add_box((-0.15, -0.02, -0.3), (0.15, 0.02, 0.3), name='flap', type='wall')
    m.op_rotate('z', 30.0)
    m.op_add_box((-1.0, -0.7, -0.7), (2.0, 0.7, 0.7), faces=['inlet', 'outlet', 'sides', 'sides', 'sides', 'sides'])
    m.write(case / 'constant' / 'geometry.fms', feature_angle=30)
    for name in ('meshDict', 'fvSchemes', 'fvSolution'):
        shutil.copy(src / 'system' / name, case / 'system' / name)
    (case / 'system' / 'controlDict').write_text(HEAD % 'controlDict' + 'application cartesianMesh; startFrom latestTime; startTime 0; stopAt endTime; '
                                                 'endTime 1; deltaT 1; writeControl timeStep; writeInterval 1;\n')
    subprocess.run([str(REPO / 'tests' / 'tools' / 'run_mesher.sh'), str(case), str(a.build), '4', '20', '10'],
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, env=dict(os.environ, EXTENDED='0'))
    status = (case / 'STATUS').read_text().strip() if (case / 'STATUS').exists() else 'no STATUS'
    if not check(status.startswith('PASS'), 'the flap in a channel clear of the band is meshed (%s)' % status[:60]):
        return None
    shutil.copy(src / 'system' / 'solverSetup.json', case / 'system' / 'solverSetup.json')
    return case


def main():
    ap = argparse.ArgumentParser()
    default = REPO / 'build-of14' if (REPO / 'build-of14' / 'bin' / 'cartesianMesh').exists() else REPO / 'build'
    ap.add_argument('--build', type=Path, default=default)
    ap.add_argument('--time', type=float, default=0.2, help='how long the body moves (s); 0.2 s turns it 35 degrees')
    ap.add_argument('--work', type=Path, default=REPO / 'work' / 'solver_tests')
    ap.add_argument('--addon-only', action='store_true', help='only the runs with the setup\'s mover')
    a = ap.parse_args()
    f = a.build / 'openfoam_bashrc'
    bashrc = f.read_text().strip() if f.exists() else '/opt/openfoam13/etc/bashrc'
    v = re.search(r'openfoam[-_]?(\d+)', bashrc, re.I)
    version = v.group(1) if v else '13'
    os.environ['MESHER_OPENFOAM_VERSION'] = version
    import setup as S
    import remesh as RM
    print('OpenFOAM %s (add-ons from %s)' % (version, S.ADDON_ROOT))
    src = a.work / ('remesh_body_of' + version)
    if not (src / 'constant' / 'polyMesh' / 'owner').exists():
        sys.exit('no flap case at %s: run tests/solver/remesh/body.py first' % src)
    dt, write = 0.002, a.time / 5
    # the re-mesh limits the setup writes for this case: the mover must carry the mesh up to both at once (the flow
    # run stops for a new mesh at the first of them)
    # (on the mesh of the flow runs, where they are taken: the channel's side walls are 0.29 m from the flap's tips, so
    # the setup draws the band in from 0.35 to 0.263 m and the travel limit with it, setup.body_band)
    flow = a.work / ('mover13_flowmesh_of' + version)
    if not (flow / 'constant' / 'polyMesh' / 'owner').exists():
        r_ = subprocess.run([sys.executable, str(REPO / 'tests' / 'solver' / 'body_motion' / 'solve.py'), '--mesh-only', '--build', str(a.build), '--work', str(flow)],
                            capture_output=True, text=True)
        if not check('all checks passed' in r_.stdout, 'the mesh of the flow runs is made (tests/solver/body_motion/solve.py --mesh-only)'):
            print('        ' + r_.stdout[-300:].replace('\n', ' | '))
            return
    mdl0 = S.load(src)
    mdl0['physics'].update(bodyFreeY=True, bodyFreeZ=True, bodyTurnX=True, bodyTurnY=True)
    ctx0 = S.Ctx(flow, mdl0)
    lim_angle, lim_travel = S.body_remesh_limits(ctx0.ph, S.body_band(ctx0))
    # the motion of the flow run tests/solver/remesh/body_flow.py --free (with OpenFOAM 13's weights the band folded
    # there at 22 degrees and 0.107 m): turning mostly about the span, carried across the stream. Taken to the angle
    # limit alone, to the travel limit alone, and along that run's path, which had travelled 0.88 of the travel limit
    # when it reached the angle limit (24.9 degrees, 0.119 m). (Both limits at once, 25 degrees and 0.135 m, the band
    # does not carry with either version's mover: 14 faces turned inside out; see the report of 2026-11-26.)
    axis = np.array([0.056, 0.068, 3.41]); axis /= np.linalg.norm(axis)
    heading = np.array([0.646, -0.643, -0.002]); heading /= np.linalg.norm(heading)
    t_lim = 0.2

    def lim_motion(fa, ft):
        # constant rate of turning, constant pull from rest: a little beyond the fractions (the solver's first half step)
        return (list(axis * np.radians(lim_angle * 1.01 * fa) / t_lim), [0.0, 0.0, 0.0], list(heading * 2 * lim_travel * 1.03 * ft / t_lim ** 2))
    limits = {'limit_angle': (1.0, 0.0), 'limit_travel': (0.0, 1.0), 'limit_path': (1.0, 0.88)}
    # (7) a flap held to one direction of travel and to turning about z (start frame the unit matrix), carried
    # face-on while it turns, as in the third mesh of body_flow.py --travel (the flap had turned about 50 degrees
    # and travelled along x, nearly along its normal): there OpenFOAM 13's own mover folded the band at 23 degrees and
    # 0.118 m, and the run diverged. Here the flap stands as it was meshed (30 degrees about z, normal (-0.5, 0.87, 0))
    # and travels along y.
    held_motion = ([0.0, 0.0, np.radians(lim_angle * 1.01) / t_lim], [0.0, 0.0, 0.0], [0.0, 2 * lim_travel * 1.03 * 0.95 / t_lim ** 2, 0.0])
    # (6) and (7) on the mesh of the flow runs themselves (tests/solver/body_motion/solve.py --mesh-only: the same flap,
    # meshed as body_flow.py meshes it)
    # (1) to (5) are about the mover itself, on the first motion (35 degrees and 74 mm in 0.2 s; OpenFOAM 13's own
    # mover folds the band at 7 degrees): taken where the band is as the user gave it, a variant of the channel clear
    # of it (clear_channel). In body.py's own channel the side walls are 0.3 m from the flap's tips and the band is
    # drawn in (0.27 m, limits 17.6 degrees and 0.095 m): there the same motion is taken to 1.4 times the angle limit
    # in force (2n), the margin the band must keep beyond the limits.
    clear = clear_channel(a, src, version)
    if clear is None:
        return
    ctx_c, ctx_n = S.Ctx(clear, S.load(clear)), S.Ctx(src, mdl0)
    band_c, band_n = S.body_band(ctx_c), S.body_band(ctx_n)
    near_angle = S.body_remesh_limits(ctx_n.ph, band_n)[0]
    check(not band_c['drawn'] and band_c['gap'] > 0.39 and band_n['drawn'] and near_angle < 25.0,
          'the clear channel\'s side walls are %.3g m from the flap: the band as given; in body.py\'s channel %.3g m: drawn in to %g m, angle limit %.3g degrees'
          % (band_c['gap'] or 0, band_n['gap'] or 0, band_n['outer'], near_angle))
    rate = 35.0 / 0.2                                # degrees a second, the first motion's (turning at (0.5, 0.3, 3) rad/s)
    near_end = dt * math.ceil(1.4 * near_angle / rate / dt)
    runs = [('addon', False, False, None, a.time, False, clear), ('addon_near', False, False, None, near_end, False, src)] \
        + [(k, False, False, lim_motion(*fr), t_lim, False, flow) for k, fr in limits.items()] \
        + [('held_path', False, False, held_motion, t_lim, True, flow)]
    if not a.addon_only:
        runs.append(('own', True, False, None, a.time, False, clear))
        if version == '13':
            # the same motion of a body whose principal axes are along x, y, z: there OpenFOAM 13's own mover turns the
            # band about the right axis
            runs += [('untilted_own', True, True, None, a.time, False, clear), ('held_path_own', True, False, held_motion, t_lim, True, flow)]
    res = {}
    for kind, own, untilted, motion, end, held, src_ in runs:
        print('%s mover%s' % ('OpenFOAM\'s own' if own else 'the add-on\'s', ', principal axes along x, y, z (start frame the unit matrix)' if untilted else
                              ', towards the re-mesh limits (%g degrees, %.3f m): %s' % (lim_angle, lim_travel, kind) if motion else ', principal axes tilted'))
        r = run_case(S, RM, bashrc, version, src_, a.work / ('mover13_of%s_%s' % (version, kind)), own, end, dt, end / 5, untilted, motion, held)
        if r is None:
            continue
        res[kind] = r
        table(r)
    if 'addon' in res:
        r = res['addon']
        q0, last = r['q0'], r['rows'][-1]
        print('the setup\'s mover:')
        check(float(np.abs(q0 - np.eye(3)).max()) > 0.1 and r['band13_vs_body'] > 5,
              'the start frame is tilted: Q0 is not the unit matrix, and Q0^T Q (OpenFOAM 13\'s turning of the band) differs from the body\'s turning '
              'Q Q0^T by %.1f degrees at the end' % r['band13_vs_body'])
        check(last['turn'] >= 30 and last['travel'] > 0.05, 'the flap turned %.1f degrees and travelled %.3f m' % (last['turn'], last['travel']))
        worst = max(x['off'] for x in r['rows'])
        check(worst < 1e-9, '(1) its %d wall points are where the state puts them, c + Q Q0^T (p0 - c0), at every saved time: within %.2g m' % (r['nwall'], worst))
        neg = max(x['neg'] for x in r['rows'])
        check(neg == 0 and all(x['ok'] for x in r['rows']), '(2) checkMesh at every saved time: %d cells of negative volume, the mesh passes' % neg)
        no, sev = max(x['nonortho'] for x in r['rows']), max(x['severe'] for x in r['rows'])
        ref = res.get('untilted_own')
        check(no < 90, '(2) the band\'s quality: largest non-orthogonality %.1f degrees (%.1f before the motion; no face turned over), %d faces beyond 70 degrees%s'
              % (no, 35.862, sev, ('; OpenFOAM 13\'s own mover, where it is right (start frame the unit matrix), on the same motion: %.1f degrees, %d faces'
                                   % (max(x['nonortho'] for x in ref['rows']), max(x['severe'] for x in ref['rows']))) if ref else ''))
        mf = max(x['far'] for x in r['rows'])
        check(mf < 1e-12, '(3) the %d points beyond outerDistance (%.2f m) of the walls have not moved (largest move %.2g m)' % (r['nfar'], r['outer'], mf))
        if version == '13':
            check(r['band_off'] is not None and r['band_off'] < 1e-9,
                  '(5) the band moves as OpenFOAM 14\'s mover moves it (its weights, s/(1 - s)^0.62 normalised, and its average of the body\'s '
                  'septernion with no motion): every point of it within %.2g m of that' % (r['band_off'] if r['band_off'] is not None else float('nan')))
    if 'addon_near' in res:
        r = res['addon_near']
        last = r['rows'][-1]
        neg = max(x['neg'] for x in r['rows'])
        check(last['turn'] >= 1.4 * near_angle and neg == 0 and all(x['ok'] for x in r['rows']) and max(x['nonortho'] for x in r['rows']) < 90
              and max(x['off'] for x in r['rows']) < 1e-9 and max(x['far'] for x in r['rows']) < 1e-12,
              '(2n) in body.py\'s channel, the band drawn in to %.3g m: the same motion to %.1f degrees and %.3f m, 1.4 times the angle limit in force (%.3g): '
              '%d cells of negative volume, the mesh passes at every saved time (largest non-orthogonality %.1f degrees), the wall points where the state puts them, '
              'the %d points beyond %.3g m still' % (r['outer'], last['turn'], last['travel'], near_angle, neg, max(x['nonortho'] for x in r['rows']), r['nfar'], r['outer']))
    for kind, (fa, ft) in limits.items():
        if kind not in res:
            continue
        r = res[kind]
        last = r['rows'][-1]
        neg = max(x['neg'] for x in r['rows'])
        check(last['turn'] >= fa * lim_angle and last['travel'] >= ft * lim_travel and neg == 0 and all(x['ok'] for x in r['rows']),
              '(6) %s: turned %.1f degrees and carried %.3f m across (the setup\'s limits before a new mesh: %g degrees, %.3f m): %d cells of negative volume, '
              'the mesh passes at every saved time (largest non-orthogonality %.1f degrees)' % (kind, last['turn'], last['travel'], lim_angle, lim_travel, neg,
                                                                                              max(x['nonortho'] for x in r['rows'])))
    for kind in ('held_path', 'held_path_own'):
        if kind not in res:
            continue
        r = res[kind]
        last = r['rows'][-1]
        neg = max(x['neg'] for x in r['rows'])
        bad = [x for x in r['rows'] if not x['ok']]
        if kind == 'held_path':
            check(last['turn'] >= lim_angle and neg == 0 and not bad,
                  '(7) held to travel along y and to turn about z, carried face-on: turned %.1f degrees and travelled %.3f m, %d cells of negative volume, '
                  'the mesh passes at every saved time (largest non-orthogonality %.1f degrees)' % (last['turn'], last['travel'], neg, max(x['nonortho'] for x in r['rows'])))
        else:
            check(bool(bad), '(7) OpenFOAM 13\'s own mover on the same path: the mesh fails its check%s' % (
                ' from %.3f s (%.1f degrees, %.3f m; %d negative cells at the end)' % (bad[0]['t'], bad[0]['turn'], bad[0]['travel'], neg) if bad else ': it does not'))
    if 'own' in res:
        r = res['own']
        neg = [(x['t'], x['turn'], x['neg']) for x in r['rows']]
        first = next(((t, tu, n) for t, tu, n in neg if n > 0), None)
        print('OpenFOAM\'s own mover, for comparison:')
        print('        negative-volume cells by time: ' + ', '.join('%.3f s (%.1f deg): %d' % x for x in neg))
        print('        wall points off the state: largest %.3g m; points beyond outerDistance moved: largest %.2g m'
              % (max(x['off'] for x in r['rows']), max(x['far'] for x in r['rows'])))
        if version == '13':
            check(first is not None, '(4) OpenFOAM 13\'s own mover folds the same mesh: %s' % (
                'first negative-volume cells (%d) at %.3f s, %.1f degrees; %d at the end' % (first[2], first[0], first[1], neg[-1][2]) if first else 'it did not fold'))
        else:
            check(max(x['off'] for x in r['rows']) > 1e-4, '(4) OpenFOAM 14\'s own mover puts the body elsewhere than its state says (%.3g m off at the end)'
                  % r['rows'][-1]['off'])


if __name__ == '__main__':
    main()
    print('%d checks failed' % len(FAILED) if FAILED else 'all checks passed')
    sys.exit(1 if FAILED else 0)
