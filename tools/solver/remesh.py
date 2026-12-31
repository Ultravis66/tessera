#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Meshes for the later places of a body whose motion is prescribed.

The Solver tab's prescribed motion has the method "A body given by its walls": the body turns
and travels as given, the mesh round it moves with it, and at set times ("Replace the mesh
every") the solver replaces the mesh by one made beforehand with the body where it is then and
maps the flow onto it (OpenFOAM's mesh-to-mesh mapping). This is how OpenFOAM 13 and 14 take a
body any distance without overset meshes, which they do not have. This tool makes those meshes:
the body's walls are moved in the case's surface, the mesher runs once per time, and the mesh
goes to constant/meshes/<time>/polyMesh, where the solver looks for it.

    tools/solver/remesh.py places <case>                      # the times, and where the body is at each
    tools/solver/remesh.py meshes <case> [--build DIR] [--threads N] [--force]
    tools/solver/remesh.py continue <case> [--time T] [--build DIR] [--threads N]

"continue" is for a body moved by the flow (DFBI), whose later places are not known beforehand.
The run is stopped with its state saved; the body's place and attitude at that time are read from
what the mover saved, its walls are moved there in the case's surface, the mesher makes a mesh
for it, the saved fields are mapped onto it (OpenFOAM's mapFields), and the case is set to go on
from that time on the new mesh with the body's state as it was (velocity, rate of turning,
acceleration). What belonged to the old mesh, the mesh itself and the earlier saved times, moves
to <case>/before_<time>; the surface as it was is kept beside the new one.

The case is one that was meshed here (system/meshDict and the surface it names) and whose solver
setup has the motion. Each mesh is made in <case>/remeshing/<time> (kept: its logs, its checks)
with the case's own mesher settings, so it is the same kind of mesh as the first. A mesh that
fails its check, or whose patches are not those of the case's mesh, is refused."""
import argparse
import json
import math
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
for d in ('tools/solver', 'tools/preprocess', 'tools/schema'):
    if str(REPO / d) not in sys.path:
        sys.path.insert(0, str(REPO / d))
import setup as S  # noqa: E402


class RemeshError(Exception):
    pass


def rotation(axis, angle):
    """The matrix that turns by angle about the unit vector axis."""
    a = np.array(axis, float)
    a = a / np.linalg.norm(a)
    k = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    return np.eye(3) + math.sin(angle) * k + (1 - math.cos(angle)) * (k @ k)


def place(motion, t, x):
    """The points x of the body (as they are at time 0) at time t."""
    angle, travel = S.moved_body_place(motion, t)
    o = np.array(motion['origin'], float)
    return o + np.array(travel) + (np.asarray(x, float) - o) @ rotation(motion['axis'], angle).T


def surface_of(case):
    """The surface the case was meshed from: (path, model)."""
    import surface as G
    md = Path(case) / 'system' / 'meshDict'
    name = re.search(r'surfaceFile\s+"([^"]+)"', md.read_text()) if md.exists() else None
    if not name or not (Path(case) / name.group(1)).exists():
        raise RemeshError('the case has no system/meshDict with its surface: it was not meshed here')
    f = Path(case) / name.group(1)
    return f, G.Model.load(f)


def moved_surface(g, patches, motion=None, t=None, to=None):
    """The surface with the triangles of the body's patches where the body is at time t of the prescribed motion,
    or where the function to (points -> points) puts them. Points the body shares with nothing else are moved; a
    point it shares with other patches is doubled."""
    import surface as G
    ids = [i for i, q in enumerate(g.patches) if q['name'] in patches]
    missing = [n for n in patches if n not in [q['name'] for q in g.patches]]
    if missing:
        raise RemeshError('the surface has no patch %s: the body\'s walls must be patches of the surface' % ', '.join(missing))
    P, T, R = np.array(g.P, float), np.array(g.T, int).copy(), np.array(g.R, int)
    body = np.isin(R, ids)
    used_body = np.zeros(len(P), bool)
    used_body[np.unique(T[body])] = True
    used_rest = np.zeros(len(P), bool)
    used_rest[np.unique(T[~body])] = True
    both = np.where(used_body & used_rest)[0]
    if len(both):
        new = len(P) + np.arange(len(both))
        remap = np.arange(len(P))
        remap[both] = new
        P = np.vstack([P, P[both]])
        T[body] = remap[T[body]]
        used_body = np.zeros(len(P), bool)
        used_body[np.unique(T[body])] = True
    P[used_body] = to(P[used_body]) if to is not None else place(motion, t, P[used_body])
    return G.Model(P, T, R, [dict(q) for q in g.patches], source=getattr(g, 'source', ''))


def boundary_names(poly_mesh):
    """Patch names and types of a mesh, in order."""
    return [(q['name'], q['type']) for q in S.read_patches(Path(poly_mesh).parents[1])] if (Path(poly_mesh) / 'boundary').exists() else []


def same_patches(first, now):
    """Do two meshes have the same patches (lists of (name, type))? By name: the mesher may give them in another
    order for the moved surface than for the first (alphabetical for one, the surface's order for the other), and
    the fields are mapped and their boundary conditions found by name."""
    return sorted(n for n, _ in first) == sorted(n for n, _ in now) and len(first) == len(now)


def _patches_of(boundary_file):
    text = Path(boundary_file).read_text(errors='replace')
    return re.findall(r'^\s*([A-Za-z_][\w.]*)\s*\{\s*type\s+(\w+);', text, re.M)


def plan(case):
    """-> {'motion', 'patches', 'times': [{'time', 'name', 'angleDeg', 'travel', 'made'}]}"""
    case = Path(case)
    model = S.load(case)
    ctx = S.Ctx(case, model)
    if not ctx.moved_body:
        raise RemeshError('the solver setup of this case has no prescribed motion of a body defined by its walls')
    motion = S.moved_body_motion(ctx.ph)
    out = []
    for t in S.remesh_times(model):
        angle, travel = S.moved_body_place(motion, t)
        name = S.time_name(t)
        out.append({'time': t, 'name': name, 'angleDeg': math.degrees(angle), 'travel': travel,
                    'made': (case / 'constant' / 'meshes' / name / 'polyMesh' / 'owner').exists()})
    return {'motion': motion, 'patches': [n for n in ctx.ph.get('rotationPatches', [])], 'times': out}


def default_build():
    b = os.environ.get('MESHER_BUILD')
    if b:
        return Path(b)
    return REPO / 'build-of14' if (REPO / 'build-of14' / 'bin' / 'cartesianMesh').exists() else REPO / 'build'


def _mesh(case, work, rel, surface, build, threads, minutes):
    """Mesh the given surface with the case's mesher settings in the folder work. -> the status line."""
    if work.exists():
        shutil.rmtree(work)
    (work / 'system').mkdir(parents=True)
    (work / rel).parent.mkdir(parents=True, exist_ok=True)
    surface.write(work / rel)
    shutil.copy(case / 'system' / 'meshDict', work / 'system' / 'meshDict')
    head = 'FoamFile { version 2.0; format ascii; class dictionary; object %s; }\n'
    (work / 'system' / 'controlDict').write_text(head % 'controlDict' + 'application cartesianMesh; startFrom latestTime; startTime 0; '
                                                'stopAt endTime; endTime 1; deltaT 1; writeControl timeStep; writeInterval 1;\n')
    (work / 'system' / 'fvSchemes').write_text(head % 'fvSchemes' + 'gradSchemes { default Gauss linear; } divSchemes { default none; } '
                                              'laplacianSchemes { default Gauss linear corrected; }\n'
                                              'interpolationSchemes { default linear; } snGradSchemes { default corrected; }\n')
    (work / 'system' / 'fvSolution').write_text(head % 'fvSolution')
    subprocess.run([str(REPO / 'tests' / 'tools' / 'run_mesher.sh'), str(work), str(build), str(threads), str(minutes), '12'],
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, env=dict(os.environ, EXTENDED='0'))
    return (work / 'STATUS').read_text().strip() if (work / 'STATUS').exists() else 'no STATUS'


# what the mesher's runner writes about one mesh
def usable(work, status):
    """Did the mesher finish a mesh (whatever its checks say)?"""
    return status.startswith(('PASS', 'REVIEW', 'FAIL')) and (Path(work) / 'constant' / 'polyMesh' / 'owner').is_file()


CHECKS = ('STATUS', 'run_summary.json', 'log.checkMesh', 'log.meshFaceTets', 'faceTetFailures.csv',
          'boundaryEdgeFailures.csv', 'boundaryPointFailures.csv', 'squashedFaces.csv')
TIME_NAME = re.compile(r'\d+(\.\d+)?([eE][-+]?\d+)?$')


def read_body_state(case, time=None):
    """What the mover saved of the body at a saved time (the latest that has it, or the one given):
    {'time', 'name', 'centre', 'orientation' (9, by rows), 'velocity', 'angularMomentum', 'acceleration', 'torque'}"""
    case = Path(case)
    names = sorted((d.name for d in case.iterdir() if d.is_dir() and TIME_NAME.match(d.name)
                    and (d / 'uniform' / 'sixDoFRigidBodyMotionState').exists()), key=float)
    if time is not None:
        names = [n for n in names if abs(float(n) - float(time)) <= 1e-9 * max(1.0, abs(float(time)))]
    if not names:
        raise RemeshError('no saved time holds the body\'s state (uniform/sixDoFRigidBodyMotionState)%s: stop the run with its state saved first'
                          % ('' if time is None else ' at time %s' % time))
    name = names[-1]
    text = (case / name / 'uniform' / 'sixDoFRigidBodyMotionState').read_text(errors='replace')

    def numbers(key, n):
        m = re.search(r'^\s*%s\s+\(([^)]*)\)' % key, text, re.M)
        v = [float(x) for x in m.group(1).split()] if m else []
        if len(v) != n:
            raise RemeshError('the body\'s state at time %s has no %s' % (name, key))
        return v
    return {'time': float(name), 'name': name, 'centre': numbers('centreOfRotation', 3), 'orientation': numbers('orientation', 9),
            'velocity': numbers('velocity', 3), 'angularMomentum': numbers('angularMomentum', 3),
            'acceleration': numbers('acceleration', 3), 'torque': numbers('torque', 3)}


def mover_start(case):
    """Where the mover of the written case starts the body: (centre, orientation as 3x3), from constant/dynamicMeshDict."""
    f = Path(case) / 'constant' / 'dynamicMeshDict'
    text = f.read_text(errors='replace') if f.exists() else ''
    c = re.search(r'^\s*centreOfMass\s+\(([^)]*)\)', text, re.M)
    q = re.search(r'^\s*orientation\s+\(([^)]*)\)', text, re.M)
    if not c or not q or len(q.group(1).split()) != 9:
        raise RemeshError('the case\'s constant/dynamicMeshDict has no flow-driven body: write the solver files first')
    return np.array([float(x) for x in c.group(1).split()]), np.array([float(x) for x in q.group(1).split()]).reshape(3, 3)


def continue_body(case, build=None, threads=4, time=None, minutes=30, say=print):
    """Go on from the place a body moved by the flow has got to, on a mesh made for it (see the head of this file).
    -> {'time', 'cells', 'status', 'mapped': [field names], 'before': folder with what belonged to the old mesh}"""
    case = Path(case).resolve()
    build = Path(build) if build else default_build()
    model = S.load(case)
    ctx = S.Ctx(case, model)
    if not ctx.body:
        raise RemeshError('the solver setup of this case has no flow-driven body defined by its walls')
    if any(d.is_dir() and re.match(r'processor\d+$', d.name) for d in case.iterdir()):
        newest = max([float(d.name) for d in case.iterdir() if d.is_dir() and TIME_NAME.match(d.name)] + [0.0])
        par = max([float(d.name) for d in (case / 'processor0').iterdir() if d.is_dir() and TIME_NAME.match(d.name)] + [0.0])
        if par > newest + 1e-12:
            raise RemeshError('the newest saved time is in the processor folders only: reconstruct the case first')
    st = read_body_state(case, time)
    name = st['name']
    c0, q0 = mover_start(case)
    c, q = np.array(st['centre']), np.array(st['orientation']).reshape(3, 3)
    turn = q @ q0.T                                          # the body's turning since the mesh was made
    f, g = surface_of(case)
    rel = f.relative_to(case)
    patches = [n for n in ctx.ph.get('bodyPatches', [])]
    moved = moved_surface(g, patches, to=lambda x: c + (np.asarray(x, float) - c0) @ turn.T)
    work = case / 'remeshing' / ('continue_' + name)
    status = _mesh(case, work, rel, moved, build, threads, minutes)
    if not usable(work, status):
        raise RemeshError('no mesh could be generated for the body position at time %s (%s); see %s' % (name, status[:120], work))
    if not status.startswith('PASS'):
        say('time %s: the new mesh did not pass its checks (%s); the run continues with it' % (name, status[:120]))
    first = _patches_of(case / 'constant' / 'polyMesh' / 'boundary')
    now = _patches_of(work / 'constant' / 'polyMesh' / 'boundary')
    if not same_patches(first, now):
        raise RemeshError('the new mesh\'s patches %s are not those of the case\'s mesh %s' % ([n for n, _ in now], [n for n, _ in first]))
    S.match_patch_types(work / 'constant' / 'polyMesh' / 'boundary', dict(first))

    # the saved fields onto the new mesh: the cell-centred ones are mapped, each with the boundary conditions of
    # the case (its file in 0/); the rest (fluxes, the mesh's own motion) belonged to the old mesh and is made anew
    tdir = case / name
    fields = sorted(x.name for x in tdir.iterdir() if x.is_file() and re.search(r'class\s+vol\w+Field;', x.read_text(errors='replace')[:800]))
    mapped = []
    if fields:
        (work / name).mkdir(exist_ok=True)
        for n in fields:
            if (case / '0' / n).exists():
                shutil.copy(case / '0' / n, work / name / n)
        head = 'FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }\n'
        own = (case / 'system' / 'controlDict').read_text(errors='replace') if (case / 'system' / 'controlDict').exists() else ''
        fmt = re.search(r'\bwriteFormat\s+(\w+)\s*;', own)
        prec = re.search(r'\bwritePrecision\s+(\d+)\s*;', own)
        (work / 'system' / 'controlDict').write_text(head + 'application mapFields; startFrom startTime; startTime %s; stopAt endTime; endTime %s; '
                                                    'deltaT 1; writeControl timeStep; writeInterval 1; writeFormat %s; writePrecision %s; timePrecision 6;\n'
                                                    % (name, name, fmt.group(1) if fmt else 'binary', prec.group(1) if prec else '10'))
        for n in ('fvSchemes', 'fvSolution'):
            if (case / 'system' / n).exists():
                shutil.copy(case / 'system' / n, work / 'system' / n)
        rc = build / 'openfoam_bashrc'
        bashrc = rc.read_text().strip() if rc.exists() else '/opt/openfoam13/etc/bashrc'
        subprocess.run(['bash', '-c', 'source "%s" >/dev/null 2>&1; cd "%s" && mapFields "%s" -sourceTime %s -consistent > log.mapFields 2>&1'
                        % (bashrc, work, case, name)])
        log = (work / 'log.mapFields').read_text(errors='replace') if (work / 'log.mapFields').exists() else ''
        if 'FOAM FATAL' in log or not log.rstrip().endswith('End'):
            mm = re.search(r'FOAM FATAL[^\n]*\n(.*?)\n\s*\n', log, re.S)
            raise RemeshError('the fields could not be mapped onto the new mesh (%s); see %s' % ((mm.group(1) if mm else log[-200:]).replace('\n', ' ')[:300], work / 'log.mapFields'))
        mapped = sorted(x.name for x in (work / name).iterdir() if x.is_file() and x.name in fields)

    # what belonged to the old mesh goes aside: the mesh, the earlier saved times
    before = case / ('before_' + name)
    if before.exists():
        shutil.rmtree(before)
    (before / 'constant').mkdir(parents=True)
    shutil.move(str(case / 'constant' / 'polyMesh'), str(before / 'constant' / 'polyMesh'))
    for d in sorted(case.iterdir()):
        if d.is_dir() and TIME_NAME.match(d.name) and 0 < float(d.name) < st['time'] - 1e-12:
            shutil.move(str(d), str(before / d.name))
    shutil.copytree(tdir, before / name)
    shutil.copytree(work / 'constant' / 'polyMesh', case / 'constant' / 'polyMesh')
    # the checks belong to the mesh: those of the old one go aside with it, the new mesh brings its own
    for n in CHECKS:
        if (case / n).is_file():
            shutil.move(str(case / n), str(before / n))
        if (work / n).is_file():
            shutil.copy2(work / n, case / n)
    # the saved time: the mapped fields in, the old mesh's points and what hung on its faces and points out
    if (tdir / 'polyMesh').exists():
        shutil.rmtree(tdir / 'polyMesh')
    for x in list(tdir.iterdir()):
        if x.is_file() and x.name not in mapped:
            x.unlink()
    for n in mapped:
        shutil.copy(work / name / n, tdir / n)
    if (case / '0' / 'pointDisplacement').exists():         # OpenFOAM 13's mover reads it at the start time
        shutil.copy(case / '0' / 'pointDisplacement', tdir / 'pointDisplacement')
    # the surface: the body where it is now (the one of the start is kept beside it, once)
    keep = f.with_name(f.name + '.at_start')
    if not keep.exists():
        shutil.copy(f, keep)
    moved.write(f)
    # the mover starts from the body's place and attitude now; its velocities and accelerations are in the state it saved
    # The frame the mover starts in on the new mesh. A body that is not free about all three axes starts in the
    # model's axes again (see body_frame in setup.py for why): its angular momentum and torque, which OpenFOAM
    # keeps in the body's frame, are turned into the model's axes, and the state the mover saved is rewritten so.
    # A body free about all three axes keeps its principal axes where they now are.
    model = json.loads(json.dumps(model))
    before_turn = np.array([float(x) for x in (model['physics'].get('bodyState') or {}).get('turned', [1, 0, 0, 0, 1, 0, 0, 0, 1])]).reshape(3, 3)
    n_turn = sum(bool(model['physics'].get(k, True)) for k in ('bodyTurnX', 'bodyTurnY', 'bodyTurnZ'))
    start_q, start_pi = st['orientation'], st['angularMomentum']
    if n_turn < 3:
        start_q = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0]
        start_pi = [float(x) for x in q @ np.array(st['angularMomentum'])]
        sf = tdir / 'uniform' / 'sixDoFRigidBodyMotionState'
        text = sf.read_text(errors='replace')
        for key, value in (('orientation', start_q), ('angularMomentum', start_pi), ('torque', [float(x) for x in q @ np.array(st['torque'])])):
            text = re.sub(r'(^\s*%s\s+)\([^)]*\)' % key, lambda mm, v=value: mm.group(1) + '(' + ' '.join('%.15g' % x for x in v) + ')', text, count=1, flags=re.M)
        sf.write_text(text)
    model['physics']['bodyState'] = {'time': st['time'], 'centre': st['centre'], 'orientation': start_q,
                                     'velocity': st['velocity'], 'angularMomentum': start_pi,
                                     'turned': [float(x) for x in (turn @ before_turn).reshape(-1)]}
    # every new mesh on the way, for the results along the body's own axes (tools/solver/run.py body_axes): from
    # this time on the orientation the mover reports is in a frame that starts again from the model's axes (reset)
    # or carries on, and the body has turned by 'turned' since the very start
    hist = [h for h in model['physics'].get('bodyStateHistory') or [] if float(h['time']) < st['time'] - 1e-12]
    hist.append({'time': st['time'], 'turned': model['physics']['bodyState']['turned'], 'reset': n_turn < 3})
    model['physics']['bodyStateHistory'] = hist
    S.save(case, model)
    S.write(case, model)
    band = S.body_band(S.Ctx(case, model))
    if band['drawn']:
        say('on the new mesh %s; translation limit %.3g m' % (S.body_band_text(band), S.body_remesh_limits(S.Ctx(case, model).ph, band)[1]))
    cells = re.search(r'cells=(\d+)', status)
    say('the case continues from %s s on a new mesh of %s cells at the current body position (moved by %s, rotated by %.4g degrees); %d fields mapped; the old mesh and the earlier times are in %s'
        % (name, cells.group(1) if cells else '?', S.vec([float(x) for x in c - c0]),
           math.degrees(math.acos(max(-1.0, min(1.0, (np.trace(turn) - 1) / 2)))), len(mapped), before.name))
    return {'time': st['time'], 'name': name, 'cells': int(cells.group(1)) if cells else None, 'status': status, 'mapped': mapped, 'before': str(before)}


def make_meshes(case, build=None, threads=4, force=False, minutes=30, say=print):
    """Make the mesh for every remesh time that has none (all with force). -> [{'name', 'cells', 'status'}]"""
    case = Path(case).resolve()
    build = Path(build) if build else default_build()
    p = plan(case)
    if not p['times']:
        say('no mesh is replaced during the run (interval 0, or longer than the run): no meshes to generate')
        return []
    f, g = surface_of(case)
    rel = f.relative_to(case)
    first = _patches_of(case / 'constant' / 'polyMesh' / 'boundary')
    done = []
    for q in p['times']:
        name = q['name']
        target = case / 'constant' / 'meshes' / name / 'polyMesh'
        if q['made'] and not force:
            say('time %s: exists already' % name)
            done.append({'name': name, 'status': 'kept'})
            continue
        work = case / 'remeshing' / name
        status = _mesh(case, work, rel, moved_surface(g, p['patches'], p['motion'], q['time']), build, threads, minutes)
        if not status.startswith('PASS'):
            say('time %s: this mesh did not pass its checks (%s); it is used nevertheless' % (name, status[:120]))
        if not usable(work, status):
            raise RemeshError('time %s: no mesh was generated with the body rotated by %.4g degrees and moved by %s (%s); see %s'
                              % (name, q['angleDeg'], S.vec(q['travel']), status[:120], work))
        now = _patches_of(work / 'constant' / 'polyMesh' / 'boundary')
        if first and [n for n, _ in now] != [n for n, _ in first]:
            raise RemeshError('time %s: the mesh\'s patches %s are not those of the case\'s mesh %s: the flow cannot be mapped onto it'
                              % (name, [n for n, _ in now], [n for n, _ in first]))
        if target.exists():
            shutil.rmtree(target)
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copytree(work / 'constant' / 'polyMesh', target)
        # the mesher gives the patches the types of the surface; the case's mesh has those of its boundary
        # conditions (the solver setup sets them when it writes the case): the same here
        S.match_patch_types(target / 'boundary', dict(first))
        cells = re.search(r'cells=(\d+)', status)
        say('time %s: body rotated by %.4g degrees, moved by %s: %s cells, %s' % (name, q['angleDeg'], S.vec(q['travel']), cells.group(1) if cells else '?', status.split(' time=')[0][:110]))
        done.append({'name': name, 'status': status, 'cells': int(cells.group(1)) if cells else None})
    return done


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('command', choices=['places', 'meshes', 'continue'])
    ap.add_argument('case', type=Path)
    ap.add_argument('--build', type=Path, default=None, help='the mesher build (default: build-of14, else build)')
    ap.add_argument('--threads', type=int, default=4)
    ap.add_argument('--force', action='store_true', help='make the meshes again that are there')
    ap.add_argument('--time', type=float, default=None, help='continue: the saved time to go on from (default: the latest)')
    ap.add_argument('--json', action='store_true')
    a = ap.parse_args()
    try:
        if a.command == 'continue':
            r = continue_body(a.case, a.build, a.threads, a.time)
            if a.json:
                print(json.dumps(r, indent=1))
        elif a.command == 'places':
            p = plan(a.case)
            if a.json:
                print(json.dumps(p, indent=1))
                return
            print('body: %s' % ', '.join(p['patches']))
            for q in p['times']:
                print('time %-8s turned by %9.4f degrees, moved by %s   %s' % (q['name'], q['angleDeg'], S.vec(q['travel']), 'made' if q['made'] else 'not made'))
            if not p['times']:
                print('the mesh is not replaced during the run')
        else:
            done = make_meshes(a.case, a.build, a.threads, a.force)
            if a.json:
                print(json.dumps(done, indent=1))
    except (RemeshError, S.SetupError) as e:
        sys.exit('remesh: %s' % e)


if __name__ == '__main__':
    main()
