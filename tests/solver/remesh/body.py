#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""A body moved by the flow that goes on, from where it has got to, on a mesh made for that place
(tools/solver/remesh.py continue). Run without a flow: the mover's dry run (the body moved by the
acceleration on it alone) with OpenFOAM's mesh-motion-only solver.

    tests/solver/remesh/body.py [--build DIR] [--threads N] [--free | --wall]

A flap in a channel, free to travel along x and to turn about z, starts turning at 2 rad/s and is
pulled along x at 3 m/s2. With --free it is free in all six directions (its principal axes, the
plate's, are not along x, y, z: the mover's start frame is tilted, and under OpenFOAM 13 the setup
writes the add-on's mover) and starts turning at (0.3, 0.2, 2) rad/s, about no principal axis.

  A  run from 0 to 0.2 s without a stop
  B  run to 0.1 s; "continue" makes a mesh with the flap where it is then, maps the saved fields
     onto it and sets the case to go on; run on to 0.2 s

Checked: the new mesh passes its check and holds the flap where the mover had put it; a field
saved at 0.1 s (the x coordinate of the cell centres) arrives on the new mesh as that mesh's own
x coordinates; the old mesh and the earlier times are set aside; B ends where A ends (place,
attitude, velocity, rate of turning), so nothing of the body's state is lost at the change; the
moved mesh at the end passes its check. The channel's side walls (z) are 0.3 m from the flap's
tips, nearer than the band's 0.35 m: the setup draws the band in to 0.27 m.

With --wall the flap starts 0.28 m off the channel's axis, 0.23 m from the side wall at y = 0.6
(its own patch, nearWall; the mesher gives the patches of the first surface in alphabetical
order and those of the moved one in the surface's order, which continue has to take: it matches
the patches by name), and is pulled towards it while it turns: to 0.08 s,
a new mesh, on to
0.12 s. Checked: the band is drawn in to 0.9 of the gap at each mesh and the limits with it
(what the watcher of a run takes at the start of each pass); the side wall's points do not move
(OpenFOAM 13 held them while the cells beside them moved, OpenFOAM 14 moved them: the wall
bulged); the mesh passes its check at the new mesh and at the end."""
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
HALF = np.array([0.15, 0.02, 0.3])
START = math.radians(30.0)
WALL_START = np.array([0.0, 0.28, 0.0])      # --wall: where the flap's centre starts


def check(ok, what):
    print(('  ok    ' if ok else '  FAIL  ') + what, flush=True)
    if not ok:
        FAILED.append(what)
    return ok


def off_the_start_flap(x):
    """Distance of points from the surface of the flap as it stands at the start."""
    rz = np.array([[math.cos(START), -math.sin(START), 0], [math.sin(START), math.cos(START), 0], [0, 0, 1]])
    b = np.asarray(x) @ rz
    outside = np.linalg.norm(np.maximum(np.abs(b) - HALF, 0), axis=1)
    return np.where(outside > 0, outside, np.abs(np.min(HALF - np.abs(b), axis=1)))


def distances(case):
    """The mover's inner and outer distances as written in constant/dynamicMeshDict."""
    text = (Path(case) / 'constant' / 'dynamicMeshDict').read_text()
    return tuple(float(re.search(r'^\s*%sDistance\s+([^;\s]+);' % k, text, re.M).group(1)) for k in ('inner', 'outer'))


def scalar_field(path):
    text = Path(path).read_text()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(', text)
    n = int(m.group(1))
    return np.array(text[m.end():].split(')')[0].split()[:n], float)


def run_motion(c, end, bashrc, dt, write=0.1):
    """Run the case's mesh motion alone, from its latest saved time to end."""
    cd = (c / 'system' / 'controlDict').read_text()
    libs = [x for x in re.findall(r'^\s*libs\s[^;]*;', cd, re.M) if 'of_models' in x]
    (c / 'system' / 'controlDict').write_text(HEAD % 'controlDict' + 'application foamRun; solver movingMesh;\n%s\nstartFrom latestTime; startTime 0; stopAt endTime; '
                                               'endTime %g; deltaT %g; writeControl runTime; writeInterval %g; writeFormat ascii; writePrecision 12; timePrecision 6;\n'
                                               % ('\n'.join(libs), end, dt, write))
    subprocess.run(['bash', '-c', 'source "%s" >/dev/null 2>&1; cd "%s" && foamRun > log.foamRun.%g 2>&1' % (bashrc, c, end)])
    log = (c / ('log.foamRun.%g' % end)).read_text(errors='replace')
    if not log.rstrip().endswith('End'):
        mm = re.search(r'FOAM FATAL[^\n]*\n(.*?)\n\s*\n', log, re.S)
        raise RuntimeError((mm.group(1).replace('\n', ' | ') if mm else log[-300:])[:500])


def near_wall(case, a, bashrc, version, h):
    """--wall: the flap pulled towards a side wall through a new mesh (see the head of this file)."""
    import setup as S
    import remesh as RM
    import run as RUN
    from layer_report import Mesh, read_list
    dt = 0.002
    mdl = S.load(case)
    for path, value in [('physics.time', 'transient'), ('physics.turbulence', 'laminar'), ('physics.fluid', 'air'),
                        ('boundaries.inlet.role', 'velocityInlet'), ('boundaries.inlet.speed', 1.0), ('boundaries.outlet.role', 'pressureOutlet'),
                        ('boundaries.sides.role', 'wall'), ('boundaries.sides.motion', 'slip'), ('boundaries.nearWall.role', 'wall'),
                        ('boundaries.nearWall.motion', 'slip'), ('initial.U', [1.0, 0.0, 0.0]),
                        ('physics.bodyMotion', True), ('physics.bodyPatches', ['flap']), ('physics.bodyDensity', 20.0),
                        ('physics.bodyFreeX', False), ('physics.bodyFreeY', True), ('physics.bodyFreeZ', False),
                        ('physics.bodyTurnX', False), ('physics.bodyTurnY', False), ('physics.bodyTurnZ', True),
                        ('physics.bodyAngularVelocity', [0.0, 0.0, 2.0]), ('physics.bodyVelocity', [0.0, 0.2, 0.0]), ('physics.bodyGravity', [0.0, 2.0, 0.0]),
                        ('physics.bodyTest', True), ('physics.bodyInner', 0.08), ('physics.bodyOuter', 0.35),
                        ('numerics.outerCorrectors', 2), ('run.endTime', 0.12), ('run.deltaT', dt), ('run.adjustTimeStep', False),
                        ('run.writeInterval', 0.04), ('run.cores', 1)]:
        mdl = S.set_value(case, mdl, path, value)
    S.save(case, mdl)
    errs = [q['message'] for q in S.problems(case, mdl) if q['level'] == 'error']
    if not check(not errs, 'the setup is complete' + (': ' + '; '.join(errs)[:300] if errs else '')):
        return
    ctx = S.Ctx(case, mdl)
    band = S.body_band(ctx)
    lim_a, lim_t = S.body_remesh_limits(ctx.ph, band)
    check(band['drawn'] and band['patch'] == 'nearWall' and 0.2 < band['gap'] < 0.24 and band['outer'] <= S.BAND_SHARE * band['gap'] < band['outer'] + 0.001
          and band['inner'] == 0.08 and abs(lim_t - 0.5 * (band['outer'] - band['inner'])) < 1e-12
          and abs(lim_a - 25.0 * (band['outer'] - band['inner']) / (0.35 - 0.08)) < 1e-9,
          'the side wall is %.3g m from the flap: the band is drawn in from 0.35 to %g m, the limits to %.3g degrees and %.3g m (25 and 0.135 without the wall)'
          % (band['gap'] or 0, band['outer'], lim_a, lim_t))
    info = [x['value'] for x in next(s_ for s_ in S.form(case, mdl)['sections'] if s_['id'] == 'rotation')['fields'] if x.get('label') == 'Reduced deforming region']
    check(len(info) == 1 and 'boundary nearWall is' in info[0], 'the form says so ("%s")' % (info[0] if info else ''))
    # the warning when the band is thinner than BAND_CELLS cells there (wired: the rule's number made huge, then 0)
    keep = S.BAND_CELLS
    try:
        S.BAND_CELLS = 1e6
        w_on = [q['message'] for q in S.problems(case, mdl) if q['level'] == 'warning' and q['where'] == 'physics.bodyOuter']
        S.BAND_CELLS = 0.0
        w_off = [q['message'] for q in S.problems(case, mdl) if 'mesh-motion distance is reduced' in q['message']]
    finally:
        S.BAND_CELLS = keep
    w_now = [q for q in S.problems(case, mdl) if 'mesh-motion distance is reduced' in q['message']]
    check(len(w_on) == 1 and not w_off and all(q['level'] == 'warning' for q in w_now)
          and bool(w_now) == (band['outer'] - band['inner'] < S.BAND_CELLS * band['cell']),
          'a band thinner than %g cells is warned of (here %.3g m against cells of %.3g m: %s): "%s"'
          % (S.BAND_CELLS, band['outer'] - band['inner'], band['cell'], 'warned' if w_now else 'not warned', (w_on[0] if w_on else '')[:150]))
    S.write(case, mdl)
    check(distances(case) == (band['inner'], band['outer']), 'the mover is given the distances drawn in (%s)' % (distances(case),))
    watch, _ = RUN.body_watch_commands(case, bashrc, mdl)
    mm = re.search(r'\$\$ (\S+) (\S+) >', watch)
    check(mm is not None and abs(float(mm.group(1)) - lim_a) < 1e-5 * lim_a and abs(float(mm.group(2)) - lim_t) < 1e-6 * lim_t
          and RUN.body_limits_now(case, 99.0, 99.0) == (lim_a, lim_t),
          'the run\'s watcher is started with %s degrees and %s m, and takes %.4g degrees and %.3g m from the case at the start of its pass'
          % (mm.group(1) if mm else '?', mm.group(2) if mm else '?', lim_a, lim_t))

    def wall_points(c):
        m = Mesh(str(c))
        q = next(x for x in m.patches if x['name'] == 'nearWall')
        return np.unique(np.concatenate([m.face_points(f_) for f_ in range(q['start'], q['start'] + q['n'])])), m.P

    def wall_moved(c, ids, p0):
        out = []
        for d in sorted((d for d in c.iterdir() if d.is_dir() and re.match(r'^[\d.]+$', d.name) and (d / 'polyMesh' / 'points').exists()), key=lambda d: float(d.name)):
            p = np.asarray(read_list(d / 'polyMesh' / 'points', 'points'), float)
            out.append((d.name, float(np.linalg.norm(p[ids] - p0[ids], axis=1).max()), float(np.linalg.norm(p - p0, axis=1).max())))
        return out

    def mesh_ok(c, tag):
        subprocess.run(['bash', '-c', 'source "%s" >/dev/null 2>&1; cd "%s" && checkMesh -latestTime > log.checkMesh.%s 2>&1' % (bashrc, c, tag)])
        cm = (c / ('log.checkMesh.%s' % tag)).read_text(errors='replace')
        no = re.search(r'non-orthogonality Max: ([\d.]+)', cm)
        sk = re.search(r'Max skewness = ([\d.]+)', cm)
        severe = re.search(r'Number of severely non-orthogonal \(> \d+ degrees\) faces: (\d+)', cm)
        # (and no face beyond checkMesh's own limit of non-orthogonality: OpenFOAM 13 held the wall's points while the
        # cells beside them moved with the band, 59 degrees at 0.08 s with the band as given, 36 drawn in)
        return 'Mesh OK' in cm and not severe, (no.group(1)[:5] if no else '?'), (sk.group(1)[:5] if sk else '?')

    print('to 0.08 s, towards the wall')
    ids, p0 = wall_points(case)
    c0, q0 = RM.mover_start(case)
    try:
        run_motion(case, 0.08, bashrc, dt, 0.04)
    except RuntimeError as e:
        check(False, 'the dry run runs (%s)' % e)
        return
    st = RM.read_body_state(case)
    turn = np.array(st['orientation']).reshape(3, 3) @ q0.T
    at = {'angle': math.degrees(math.acos(min(1.0, max(-1.0, (np.trace(turn) - 1) / 2)))), 'travel': float(np.linalg.norm(np.array(st['centre']) - c0))}
    check(RUN.body_remesh_share(at, lim_a, lim_t) < 1.0 and at['travel'] > 0.015,
          'the flap has turned by %.1f degrees and come %.3f m nearer the wall, within what the watcher allows on this mesh (share %.2f)'
          % (at['angle'], at['travel'], RUN.body_remesh_share(at, lim_a, lim_t)))
    moved = wall_moved(case, ids, p0)
    check(moved and max(x[1] for x in moved) < 1e-9 and max(x[2] for x in moved) > 0.02,
          'the side wall\'s %d points have not moved (at most %.1g m at %s s; the mesh elsewhere up to %.3f m)'
          % (len(ids), max(x[1] for x in moved) if moved else -1, ', '.join(x[0] for x in moved), max(x[2] for x in moved) if moved else -1))
    ok, no, sk = mesh_ok(case, '0.08')
    check(ok, 'the moved mesh at 0.08 s passes its check, no face severely non-orthogonal (max non-orthogonality %s, skewness %s)' % (no, sk))

    print('a new mesh at 0.08 s, on to 0.12 s')
    try:
        RM.continue_body(case, a.build, a.threads, say=lambda x: print('        ' + x[:230]))
    except (RM.RemeshError, S.SetupError) as e:
        check(False, 'the case is set to go on (%s)' % str(e)[:300])
        return
    mdl = S.load(case)
    ctx = S.Ctx(case, mdl)
    band2 = S.body_band(ctx)
    lim_a2, lim_t2 = S.body_remesh_limits(ctx.ph, band2)
    check(band2['drawn'] and band2['patch'] == 'nearWall' and band2['gap'] < band['gap'] - 0.02 and distances(case) == (band2['inner'], band2['outer'])
          and lim_t2 < lim_t and lim_a2 < lim_a and RUN.body_limits_now(case, lim_a, lim_t) == (lim_a2, lim_t2),
          'on the new mesh the wall is %.3g m from the flap: the band is drawn in to %g m (inner %g m), and the watcher of the next pass, '
          'though started with %.3g degrees and %.3g m, takes the stricter limits %.3g degrees and %.3g m'
          % (band2['gap'], band2['outer'], band2['inner'], lim_a, lim_t, lim_a2, lim_t2))
    ids, p0 = wall_points(case)
    c0, q0 = RM.mover_start(case)
    try:
        run_motion(case, 0.12, bashrc, dt, 0.04)
    except RuntimeError as e:
        check(False, 'the second part runs on the new mesh (%s)' % e)
        return
    st = RM.read_body_state(case)
    turn = np.array(st['orientation']).reshape(3, 3) @ q0.T
    at = {'angle': math.degrees(math.acos(min(1.0, max(-1.0, (np.trace(turn) - 1) / 2)))), 'travel': float(np.linalg.norm(np.array(st['centre']) - c0))}
    check(RUN.body_remesh_share(at, lim_a2, lim_t2) < 1.0 and at['travel'] > 0.01,
          'the flap has turned by %.1f degrees more and come %.3f m nearer, within what the watcher allows on this mesh (share %.2f)'
          % (at['angle'], at['travel'], RUN.body_remesh_share(at, lim_a2, lim_t2)))
    moved = [x for x in wall_moved(case, ids, p0) if float(x[0]) > 0.08 + 1e-9]
    check(moved and max(x[1] for x in moved) < 1e-9 and max(x[2] for x in moved) > 0.01,
          'the side wall\'s %d points have not moved on the new mesh either (at most %.1g m at %s s; the mesh elsewhere up to %.3f m)'
          % (len(ids), max(x[1] for x in moved) if moved else -1, ', '.join(x[0] for x in moved), max(x[2] for x in moved) if moved else -1))
    ok, no, sk = mesh_ok(case, 'end')
    check(ok, 'the moved mesh at the end passes its check, no face severely non-orthogonal (max non-orthogonality %s, skewness %s)' % (no, sk))


def main():
    ap = argparse.ArgumentParser()
    default = REPO / 'build-of14' if (REPO / 'build-of14' / 'bin' / 'cartesianMesh').exists() else REPO / 'build'
    ap.add_argument('--build', type=Path, default=default)
    ap.add_argument('--threads', type=int, default=4)
    ap.add_argument('--free', action='store_true', help='the flap free in all six directions, turning about no principal axis')
    ap.add_argument('--wall', action='store_true', help='the flap near a side wall, pulled towards it')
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

    root = REPO / 'work' / 'solver_tests'
    case = (root / ('remesh_body%s_of%s' % ('_free' if a.free else '_wall' if a.wall else '', version))).resolve()
    shutil.rmtree(case, ignore_errors=True)
    (case / 'constant').mkdir(parents=True)
    (case / 'system').mkdir()
    m = G.Model(np.zeros((0, 3)), np.zeros((0, 3), int), np.zeros(0, int), [])
    m.op_add_box(tuple(-HALF), tuple(HALF), name='flap', type='wall')
    m.op_rotate('z', 30.0)
    if a.wall:
        m.op_translate(tuple(WALL_START))
    m.op_add_box((-1.0, -0.6, -0.6), (2.0, 0.6, 0.6), faces=['inlet', 'outlet', 'sides', 'nearWall' if a.wall else 'sides', 'sides', 'sides'])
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
    if a.wall:
        return near_wall(case, a, bashrc, version, h)

    dt, pull, spin = 0.002, 3.0, 2.0
    mdl = S.load(case)
    for path, value in [('physics.time', 'transient'), ('physics.turbulence', 'laminar'), ('physics.fluid', 'air'),
                        ('boundaries.inlet.role', 'velocityInlet'), ('boundaries.inlet.speed', 1.0), ('boundaries.outlet.role', 'pressureOutlet'),
                        ('boundaries.sides.role', 'wall'), ('boundaries.sides.motion', 'slip'), ('initial.U', [1.0, 0.0, 0.0]),
                        ('physics.bodyMotion', True), ('physics.bodyPatches', ['flap']), ('physics.bodyDensity', 20.0),
                        ('physics.bodyFreeX', True), ('physics.bodyFreeY', a.free), ('physics.bodyFreeZ', a.free),
                        ('physics.bodyTurnX', a.free), ('physics.bodyTurnY', a.free), ('physics.bodyTurnZ', True),
                        ('physics.bodyAngularVelocity', [0.3, 0.2, spin] if a.free else [0.0, 0.0, spin]), ('physics.bodyGravity', [pull, 0.0, 0.0]), ('physics.bodyTest', True),
                        ('physics.bodyInner', 0.08), ('physics.bodyOuter', 0.35),
                        ('numerics.outerCorrectors', 2), ('run.endTime', 0.2), ('run.deltaT', dt), ('run.adjustTimeStep', False),
                        ('run.writeInterval', 0.1), ('run.cores', 1)]:
        mdl = S.set_value(case, mdl, path, value)
    S.save(case, mdl)
    errs = [q['message'] for q in S.problems(case, mdl) if q['level'] == 'error']
    if not check(not errs, 'the setup is complete' + (': ' + '; '.join(errs)[:300] if errs else '')):
        return
    # when a new mesh is due: either limit alone, or a share of each that comes to as much together
    import run as RUN
    band = S.body_band(S.Ctx(case, mdl))
    lim_a, lim_t = S.body_remesh_limits(S.Ctx(case, mdl).ph, band)
    check(band['drawn'] and band['patch'] == 'sides' and abs(band['gap'] - 0.3) < 0.01 and band['outer'] == 0.27 and band['inner'] == 0.08
          and abs(lim_t - 0.5 * (0.27 - 0.08)) < 1e-12,
          'the channel\'s side walls are %.3g m from the flap\'s tips, nearer than the band\'s 0.35 m: it is drawn in to %g m, the travel limit to %.3g m'
          % (band['gap'] or 0, band['outer'], lim_t))
    due = lambda ang, trv: RUN.body_remesh_share({'angle': ang, 'travel': trv}, lim_a, lim_t) > 1.0     # noqa: E731
    check(lim_a > 0 and lim_t > 0 and not due(0.99 * lim_a, 0) and due(1.01 * lim_a, 0) and not due(0, 0.99 * lim_t) and due(0, 1.01 * lim_t)
          and not due(0.70 * lim_a, 0.70 * lim_t) and due(0.72 * lim_a, 0.72 * lim_t) and due(0.9 * lim_a, 0.5 * lim_t)
          and RUN.body_remesh_share({'angle': 2 * lim_a, 'travel': 1.0}, lim_a, 0) == 2.0 and RUN.body_remesh_share({'angle': 90.0, 'travel': 1.0}, 0, 0) == 0.0,
          'a new mesh is due at %g degrees of turning alone, at %.3g m of travel alone, and at 0.71 of each together (a limit of 0 does not count)' % (lim_a, lim_t))
    S.write(case, mdl)
    check(re.search(r'^\s*test\s+yes;', (case / 'constant' / 'dynamicMeshDict').read_text(), re.M) is not None, 'a dry run is asked for: the mover is told to leave the fluid\'s force out')
    check(distances(case) == (0.08, 0.27), 'the mover is given the distances drawn in (%s)' % (distances(case),))
    if a.free:
        q_start = RM.mover_start(case)[1]
        dyn_ = ' '.join((case / 'constant' / 'dynamicMeshDict').read_text().split())
        check(np.abs(q_start - np.eye(3)).max() > 0.1 and 'placedSixDoFRigidBodyMotion' in dyn_,
              'free in all six directions: the mover starts in the principal frame, which is tilted, and is the add-on\'s')

    def motion_only(c, end):
        run_motion(c, end, bashrc, dt)

    print('A: from 0 to 0.2 s without a stop')
    ca = case.parent / (case.name + '_A')
    shutil.rmtree(ca, ignore_errors=True)
    shutil.copytree(case, ca)
    try:
        motion_only(ca, 0.2)
    except RuntimeError as e:
        check(False, 'the dry run runs (%s)' % e)
        return
    end_a = RM.read_body_state(ca)
    angle_a = math.atan2(end_a['orientation'][3], end_a['orientation'][0])
    c0, q0 = RM.mover_start(ca)
    turned = math.degrees(math.atan2((np.array(end_a['orientation']).reshape(3, 3) @ q0.T)[1, 0], (np.array(end_a['orientation']).reshape(3, 3) @ q0.T)[0, 0]))
    rate, tol = spin, 1e-6
    if a.free:
        # about the fixed axis (0.3, 0.2, 2): OpenFOAM's Newmark solver keeps the angular momentum in the body's frame; its
        # turning step by step about the principal axes one after another makes a small error with unequal moments
        r_a = np.array(end_a['orientation']).reshape(3, 3) @ q0.T
        turned = math.degrees(math.acos(min(1.0, max(-1.0, (np.trace(r_a) - 1) / 2))))
        rate, tol = float(np.linalg.norm([0.3, 0.2, spin])), 0.01
    check(abs(end_a['time'] - 0.2) < 1e-12 and abs(turned - math.degrees(rate * 0.2)) < tol and 0.055 < end_a['centre'][0] - c0[0] < 0.0605 and abs(end_a['centre'][1] - c0[1]) < 1e-12,
          'the flap has turned by %.3f degrees (%.3g rad/s x 0.2 s) and travelled %.4f m along x (3 m/s2: 0.06 m less the solver\'s first half step)' % (turned, rate, end_a['centre'][0] - c0[0]))

    # the mesh against the body's state: the flap's wall points where the saved place and attitude put them
    first = Mesh(str(ca))
    qa = next(x for x in first.patches if x['name'] == 'flap')
    ida = np.unique(np.concatenate([first.face_points(f_) for f_ in range(qa['start'], qa['start'] + qa['n'])]))
    text = (ca / '0.2' / 'polyMesh' / 'points').read_text()
    body_ = text[text.index('\n(') + 2: text.rindex(')')]
    moved_a = np.array([[float(x) for x in p_.split()] for p_ in re.findall(r'\(([^()]+)\)', body_)])
    ca_, qa_ = np.array(end_a['centre']), np.array(end_a['orientation']).reshape(3, 3)
    stated = ca_ + (first.P[ida] - c0) @ (qa_ @ q0.T).T
    gap = np.abs(moved_a[ida] - stated).max()
    check(gap < 1e-9, 'in the mesh the flap is where its state says it is: its %d wall points within %.1g m (OpenFOAM 14\'s own mover: 0.023 m aside here; the add-on\'s puts that right)' % (len(ida), gap))
    subprocess.run(['bash', '-c', 'source "%s" >/dev/null 2>&1; cd "%s" && checkMesh -latestTime > log.checkMesh.end 2>&1' % (bashrc, ca)])
    cma = (ca / 'log.checkMesh.end').read_text(errors='replace')
    ska = re.search(r'Max skewness = ([\d.]+)', cma)
    check('Mesh OK' in cma, 'and the stretched mesh round it passes its check after 23 degrees and 59 mm (max skewness %s; OpenFOAM 13 folded it while the body\'s frame was not the model\'s)' % (ska.group(1)[:5] if ska else '?'))

    print('B: to 0.1 s, a new mesh for the flap\'s place then, on to 0.2 s')
    cb = case.parent / (case.name + '_B')
    shutil.rmtree(cb, ignore_errors=True)
    shutil.copytree(case, cb)
    try:
        motion_only(cb, 0.1)
    except RuntimeError as e:
        check(False, 'the first half runs (%s)' % e)
        return
    # a field to carry over: the x coordinate of the cell centres of the moved mesh at 0.1 s
    subprocess.run(['bash', '-c', 'source "%s" >/dev/null 2>&1; cd "%s" && foamPostProcess -func writeCellCentres -time 0.1 > log.centres 2>&1' % (bashrc, cb)])
    have = (cb / '0.1' / 'Ccx').exists()
    if have:
        b = dict.fromkeys(['flap', 'inlet', 'outlet', 'sides'], 'zeroGradient')
        (cb / '0' / 'Ccx').write_text('FoamFile { version 2.0; format ascii; class volScalarField; object Ccx; }\ndimensions [0 1 0 0 0 0 0];\ninternalField uniform 0;\n'
                                     'boundaryField\n{\n%s}\n' % ''.join('    %s { type %s; }\n' % kv for kv in b.items()))
        for n in ('C', 'Ccy', 'Ccz'):
            if (cb / '0.1' / n).exists():
                (cb / '0.1' / n).unlink()
    half = RM.read_body_state(cb)
    old_points = len(Mesh(str(cb)).P)
    try:
        r = RM.continue_body(cb, a.build, a.threads, say=lambda x: print('        ' + x[:230]))
    except (RM.RemeshError, S.SetupError) as e:
        check(False, 'the case is set to go on (%s)' % str(e)[:300])
        return
    check(str(r['status']).startswith('PASS') and abs(r['time'] - 0.1) < 1e-12, 'a mesh is made for the flap\'s place at 0.1 s and passes its check (%s cells)' % r['cells'])
    new = Mesh(str(cb))
    q = next(x for x in new.patches if x['name'] == 'flap')
    ids = np.unique(np.concatenate([new.face_points(f_) for f_ in range(q['start'], q['start'] + q['n'])]))
    c, qq = np.array(half['centre']), np.array(half['orientation']).reshape(3, 3)
    back = c0 + (new.P[ids] - c) @ (qq @ q0.T)            # the new mesh's flap carried back to the start
    off = off_the_start_flap(back)
    moved = np.linalg.norm(new.P[ids] - back, axis=1).max()
    # (the largest gap is the mesher's: it cuts the plate's corners; a plate tilted against the grid about all three axes
    # (--free) has its corners cut by up to a cell of the finest size, one turned about z alone by under a third)
    edge = h / 4 if a.free else 0.3 * h / 4
    check(np.median(off) < 1e-4 and off.max() < edge and moved > 0.01,
          'the new mesh holds the flap where the mover had put it: carried back by the saved motion its wall points lie on the flap as it started (half within %.1g m, all within %.2g m; they are up to %.3f m from there)'
          % (np.median(off), off.max(), moved))
    if check(have and 'Ccx' in r['mapped'], 'the field saved at 0.1 s is mapped onto the new mesh'):
        got = scalar_field(cb / '0.1' / 'Ccx')
        own = new.cCentre[:, 0]
        if check(len(got) == new.nCells, 'it has the new mesh\'s size (%d cells)' % len(got)):
            err = np.abs(got - own)
            # (the mapping takes each old cell's value for the part of a new cell it covers: right to a fraction of a cell)
            check(np.median(err) < 0.25 * h / 4 and np.percentile(err, 99) < 0.5 * h and abs(float(np.mean(got - own))) < 0.05 * h / 4,
                  'and its values are the new mesh\'s own x coordinates to a fraction of a cell: off by %.2g m for half the cells, under %.2g m for 99 in 100, %.1g m on average (cells of %.3g to %.3g m)'
                  % (np.median(err), np.percentile(err, 99), abs(float(np.mean(got - own))), h / 4, h))
    before = Path(r['before'])
    check((before / 'constant' / 'polyMesh' / 'owner').exists() and (before / '0.1').is_dir() and not (cb / '0.1' / 'polyMesh').exists()
          and len(new.P) != old_points and (cb / 'constant' / 'geometry.fms.at_start').exists(),
          'the old mesh and its saved time are set aside (%s), the case has the new mesh, and the surface as it started is kept beside the moved one' % before.name)
    mdl_b = S.load(cb)
    start_c, start_q = RM.mover_start(cb)
    errs = [x['message'] for x in S.problems(cb, mdl_b) if x['level'] == 'error']
    fields = [x for x in next(s_ for s_ in S.form(cb, mdl_b)['sections'] if s_['id'] == 'rotation')['fields'] if x.get('label') == 'Continues from']
    turned_half = np.array(mdl_b['physics']['bodyState']['turned']).reshape(3, 3)
    frame = qq if a.free else np.eye(3)            # free about all three axes the frame carries on, else the model's axes again
    check(not errs and np.allclose(start_c, half['centre'], atol=1e-9) and np.allclose(start_q, frame, atol=1e-12)
          and np.allclose(turned_half, qq @ q0.T, atol=1e-9) and len(fields) == 1,
          'the mover now starts from the flap\'s place at 0.1 s, %s, the turning so far (%.2f degrees) kept beside; the form says so ("%s")'
          % ('its frame where it has got to' if a.free else 'in the model\'s axes again',
             math.degrees(math.acos(min(1.0, max(-1.0, (np.trace(turned_half) - 1) / 2)))), fields[0]['value'][:44] if fields else ''))
    try:
        motion_only(cb, 0.2)
    except RuntimeError as e:
        check(False, 'the second half runs on the new mesh (%s)' % e)
        return
    end_b = RM.read_body_state(cb)
    # in the model's axes: the turning since the very start, and the angular momentum (OpenFOAM keeps it in the body's frame)
    qb, qa2 = np.array(end_b['orientation']).reshape(3, 3), np.array(end_a['orientation']).reshape(3, 3)
    turn_b, turn_a = qb @ start_q.T @ turned_half, qa2 @ q0.T
    worst = max([np.abs(np.array(end_b[k]) - np.array(end_a[k])).max() for k in ('centre', 'velocity', 'acceleration')]
                + [np.abs(turn_b - turn_a).max(), np.abs(qb @ np.array(end_b['angularMomentum']) - qa2 @ np.array(end_a['angularMomentum'])).max()])
    check(abs(end_b['time'] - 0.2) < 1e-12 and worst < 1e-9, 'B ends where A ends: place, turning since the start, velocity, angular momentum and acceleration agree to %.1g' % worst)
    subprocess.run(['bash', '-c', 'source "%s" >/dev/null 2>&1; cd "%s" && checkMesh -latestTime > log.checkMesh.end 2>&1' % (bashrc, cb)])
    cm = (cb / 'log.checkMesh.end').read_text(errors='replace')
    sk = re.search(r'Max skewness = ([\d.]+)', cm)
    check('Mesh OK' in cm, 'the moved mesh at the end passes its check (max skewness %s)' % (sk.group(1)[:5] if sk else '?'))


if __name__ == '__main__':
    main()
    print('%d checks failed' % len(FAILED) if FAILED else 'all checks passed')
    sys.exit(1 if FAILED else 0)
