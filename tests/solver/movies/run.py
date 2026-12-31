#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Recorded views ("scenes", movies made during the run): the function objects the solver setup writes, real tiny runs
that record them, the reader, the stitching of frames into a video, and drawing frames without a browser.

    tests/solver/movies/run.py [--version 14|13|both] [--only files,transient,dambreak,splitpost,parallel,moving,meshlines,stitch,render]
                               [--work DIR]

files      For each version, no run: the function objects of a scene with a plane cut, an iso-surface of Q and a
           coloured wall, recorded every N steps and every given interval (adjustable step: adjustableRunTime; fixed
           step: runTime), for the incompressible, compressible, density-based and two-fluid flow types; nothing at
           all without a scene, with an empty list of scenes, or with a scene switched off (the case files equal);
           a quantity that cannot be recorded is refused by the setup's problems.
transient  A channel with a square obstacle (blockMesh, 8 cells deep, 18208 cells, laminar, Re 200), 0.3 s on one core: a plane
           cut coloured by speed and an iso-surface of the Q criterion every 10 steps, the obstacle's wall coloured by
           pressure every 0.05 s. The frames appear at the right times (every 10th time step of the log, from the
           start; 0, 0.05, ..., 0.3 exactly), the reader loads each (points, faces, a sensible range), the size of
           one frame measured before the run (on the start fields) is what the run writes; the sizes of a frame and
           of a saved time of the full fields are printed.
dambreak   The 2D dam break of tests/solver/vof/run.py (2800 cells), 0.1 s with a fixed step of 1 ms on one core: a
           plane cut coloured by the phase fraction and the free surface (iso-surface 0.5 coloured by speed) every 10
           steps: 11 frames, the phase fraction in [0, 1], the water's area on the cut at the start that of the column.
parallel   The same dam break on two processes (not in the default list: it takes two cores): one merged file per time, the same times as the serial run; at
           the start (the same fields on both) the cut's points and values equal the serial ones to float rounding;
           later the free surface's length within 2 % of the serial run's (the two runs differ by the solvers'
           tolerances, see tests/solver/vof/run.py).
splitpost  No flow run: the serial dam break's saved times (0, 0.05, 0.1 s), split in two by decomposePar, sampled
           again by the same function objects with foamPostProcess on two processes (seconds): one merged file per
           time, none per processor, equal to what the serial run wrote at those times (points matched, values to
           float rounding). The merging of the parallel surfaces without a parallel flow run.
moving     The obstacle as a body moved by its acceleration alone (a dry run of the 6-DoF mover, the flow solved
           around it), 0.05 s: the recorded wall is where the moved mesh's wall is (to float rounding) and has moved
           with the body; the plane cut keeps cutting the moving mesh.
meshlines  No flow run: the mesh lines of a plane cut (view.layers[i].meshLines) in a case whose mesh changes on the way
           (another mesh in 0.05/polyMesh, none in 0.1: the one of 0.05 still holds), the plane halfway through, in the
           faces of the mesh. At each time the lines of the recorded file and of the saved fields are those of the mesh of
           that time, counted by hand, and the cut has no holes; they are sent only when asked for; drawn with the view's
           key or with --mesh-lines (the same picture), not without.
stitch     tools/post/stitch.py on synthetic numbered frames: a GIF with as many frames as files and 1/fps each (to
           the hundredth of a second a GIF keeps); with a fake ffmpeg on the PATH (a script that records its
           arguments) the documented call; without one the plain line, exit 0, the GIF written.
render     tools/post/scene_frames.py on the dam break's recording: one picture per recorded time (VTK off-screen when
           an X display is set, else the plain refusal); the 2D drawing of its plane cut with matplotlib.

The runs are each well under a minute on one core (parallel: two). Exits 1 on a failure.
"""
import argparse
import importlib.util
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / 'tools' / 'solver'))
sys.path.insert(0, str(REPO / 'tools' / 'post'))
import setup as S  # noqa: E402
import run as R  # noqa: E402

FAILED = []
G = 9.81


def check(ok, what):
    print(('  ok    ' if ok else '  FAIL  ') + what)
    if not ok:
        FAILED.append(what)
    return ok


def vof_test():
    spec = importlib.util.spec_from_file_location('vof_test', REPO / 'tests' / 'solver' / 'vof' / 'run.py')
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


V = vof_test()


# ------------------------------------------------------------------ meshes --
XS, YS, NX, NY = [-0.1, -0.01, 0.01, 0.3], [-0.1, -0.01, 0.01, 0.1], [12, 6, 50], [14, 6, 14]


def obstacle_mesh(case, bashrc, nz=1, depth=0.01):
    """A channel with a square obstacle of side 0.02 m at the origin, eight blocks round it: 2D (one cell deep, front
    and back empty) or nz cells deep (front and back symmetry)."""
    (case / 'system').mkdir(parents=True)
    head = 'FoamFile { format ascii; class dictionary; object %s; }\n'
    (case / 'system' / 'controlDict').write_text(head % 'controlDict' + 'application blockMesh;\nstartTime 0;\nendTime 1;\ndeltaT 1;\n'
                                                 'writeControl timeStep;\nwriteInterval 1;\n')
    v = lambda i, j, k: k * 16 + j * 4 + i  # noqa: E731
    verts = ' '.join('(%g %g %g)' % (XS[i], YS[j], z) for z in (0, depth) for j in range(4) for i in range(4))
    blocks, front = [], []
    for j in range(3):
        for i in range(3):
            if (i, j) == (1, 1):
                continue
            blocks.append('hex (%d %d %d %d %d %d %d %d) (%d %d %d) simpleGrading (1 1 1)' % (
                v(i, j, 0), v(i + 1, j, 0), v(i + 1, j + 1, 0), v(i, j + 1, 0), v(i, j, 1), v(i + 1, j, 1), v(i + 1, j + 1, 1), v(i, j + 1, 1), NX[i], NY[j], nz))
            front += ['(%d %d %d %d)' % (v(i, j, 0), v(i, j + 1, 0), v(i + 1, j + 1, 0), v(i + 1, j, 0)),
                      '(%d %d %d %d)' % (v(i, j, 1), v(i + 1, j, 1), v(i + 1, j + 1, 1), v(i, j + 1, 1))]
    f = lambda *q: '(%d %d %d %d)' % q  # noqa: E731
    inlet = [f(v(0, j, 0), v(0, j, 1), v(0, j + 1, 1), v(0, j + 1, 0)) for j in range(3)]
    outlet = [f(v(3, j, 0), v(3, j + 1, 0), v(3, j + 1, 1), v(3, j, 1)) for j in range(3)]
    sides = [f(v(i, 0, 0), v(i + 1, 0, 0), v(i + 1, 0, 1), v(i, 0, 1)) for i in range(3)] + \
            [f(v(i, 3, 0), v(i, 3, 1), v(i + 1, 3, 1), v(i + 1, 3, 0)) for i in range(3)]
    obstacle = [f(v(1, 1, 0), v(1, 2, 0), v(1, 2, 1), v(1, 1, 1)), f(v(2, 1, 0), v(2, 1, 1), v(2, 2, 1), v(2, 2, 0)),
                f(v(1, 1, 0), v(1, 1, 1), v(2, 1, 1), v(2, 1, 0)), f(v(1, 2, 0), v(2, 2, 0), v(2, 2, 1), v(1, 2, 1))]
    (case / 'system' / 'blockMeshDict').write_text(head % 'blockMeshDict' + 'convertToMeters 1;\nvertices (%s);\nblocks (\n%s\n);\nboundary\n(\n'
        '    inlet { type patch; faces (%s); }\n    outlet { type patch; faces (%s); }\n    sides { type symmetry; faces (%s); }\n'
        '    obstacle { type wall; faces (%s); }\n    frontBack { type %s; faces (%s); }\n);\n'
        % (verts, '\n'.join(blocks), ' '.join(inlet), ' '.join(outlet), ' '.join(sides), ' '.join(obstacle), 'empty' if nz == 1 else 'symmetry', ' '.join(front)))
    r = subprocess.run(['bash', '-c', 'source "$1" >/dev/null 2>&1; cd "$2" && blockMesh > log.blockMesh 2>&1 && checkMesh > log.checkMesh 2>&1',
                        '_', bashrc, str(case)])
    if r.returncode:
        raise RuntimeError('blockMesh failed in %s' % case)
    (case / 'system' / 'controlDict').unlink()


def model_of(case, settings, write=True):
    m = S.load(case)
    for path, value in settings:
        m = S.set_value(case, m, path, value)
    errs = [q['message'] for q in S.problems(case, m) if q['level'] == 'error']
    if errs:
        raise RuntimeError('setup: ' + '; '.join(errs))
    if write:
        S.write(case, m)
    return m


CHANNEL = [('boundaries.inlet.role', 'velocityInlet'), ('boundaries.inlet.speed', 1.0), ('boundaries.outlet.role', 'pressureOutlet'),
           ('boundaries.obstacle.role', 'wall'), ('physics.time', 'transient'), ('physics.turbulence', 'laminar'),
           ('physics.fluid', 'custom'), ('physics.rho', 1.0), ('physics.mu', 1e-4), ('run.cores', 1)]
CUT = {'kind': 'slice', 'origin': [0.1, 0.0, 0.005], 'normal': [0.0, 0.0, 1.0], 'field': 'U', 'name': 'speed'}
QISO = {'kind': 'iso', 'of': 'Q', 'value': 500.0, 'field': 'U', 'name': 'vortices'}
WALL = {'kind': 'patches', 'patches': ['obstacle'], 'field': 'p', 'name': 'obstacle'}


def functions_of(case, m):
    """The functions dictionary of the controlDict the setup writes, as nested Python dicts of strings."""
    text = S.generate(case, m)['system/controlDict']
    tok = re.findall(r'\(|\)|\{|\}|;|"[^"]*"|[^\s(){};]+', text.split('// * * *', 1)[-1])
    if 'functions' not in tok:
        return {}
    pos = [tok.index('functions') + 2]

    def block():
        d = {}
        while pos[0] < len(tok):
            t = tok[pos[0]]
            if t == '}':
                pos[0] += 1
                return d
            key = t
            pos[0] += 1
            if tok[pos[0]] == '{':
                pos[0] += 1
                d[key] = block()
                continue
            vals, depth = [], 0
            while not (tok[pos[0]] == ';' and depth == 0):
                depth += {'(': 1, ')': -1}.get(tok[pos[0]], 0)
                vals.append(tok[pos[0]])
                pos[0] += 1
            pos[0] += 1
            d[key] = ' '.join(vals).replace('( ', '(').replace(' )', ')')
        return d
    return block()


# ------------------------------------------------------------------- files --
def files(work, bashrc, tag):
    print('== the function objects of a scene, no run (%s)' % tag)
    case = work / 'files_channel'
    shutil.rmtree(case, ignore_errors=True)
    obstacle_mesh(case, bashrc)
    base = model_of(case, CHANNEL, write=False)
    plain = S.generate(case, base)
    m = dict(base, scenes={})
    check(S.generate(case, m) == plain, 'an empty list of scenes writes the same files as none')
    off = S.set_scene(case, base, 'off', {'every': 'steps', 'steps': 5, 'layers': [CUT], 'record': False})
    check(S.generate(case, off) == plain, 'a scene switched off writes the same files as none')
    check('scene_' not in plain['system/controlDict'], 'without a scene the controlDict has no scene function object')
    # every N steps
    m = S.set_scene(case, base, 'wake', {'every': 'steps', 'steps': 10, 'layers': [CUT, QISO, WALL]})
    probs = [q for q in S.problems(case, m) if q['level'] == 'error']
    check(not probs, 'a scene with a plane cut, an iso-surface of Q and a coloured wall has no problems (%s)' % probs)
    fo = functions_of(case, m)
    q = fo.get('scene_Q', {})
    check(q.get('type') == 'Q' and q.get('executeControl') == 'timeStep' and q.get('executeInterval') == '10' and q.get('writeControl') == 'none',
          'Q is computed by its own function object every 10 steps and not written (%s)' % q)
    names = [k for k in fo if k.startswith('scene_')]
    check(names.index('scene_Q') < names.index('scene_wake_2'), 'Q is computed before the layer that shows it')
    l1, l2, l3 = fo.get('scene_wake_1', {}), fo.get('scene_wake_2', {}), fo.get('scene_wake_3', {})
    cut = l1.get('surfaces', {}).get('layer1', {})
    check(l1.get('type') == 'surfaces' and l1.get('writeControl') == 'timeStep' and l1.get('writeInterval') == '10' and l1.get('surfaceFormat') == 'vtk'
          and l1.get('writeFormat') == 'binary' and l1.get('interpolationScheme') == 'cellPoint' and l1.get('fields') == '(U)',
          'the plane cut: surfaces, vtk, binary, point values, every 10 steps, velocity only (%s)' % {k: v for k, v in l1.items() if k != 'surfaces'})
    check(cut.get('type') == 'cutPlane' and cut.get('planeType') == 'pointAndNormal' and cut.get('point') == '(0.1 0.0 0.005)'
          and cut.get('normal') == '(0.0 0.0 1.0)' and cut.get('interpolate') == 'yes', 'its plane by point and normal (%s)' % cut)
    iso = l2.get('surfaces', {}).get('layer2', {})
    check(iso.get('type') == 'isoSurface' and iso.get('isoField') == 'Q' and float(iso.get('isoValue', 0)) == 500.0 and l2.get('fields') == '(U)',
          'the iso-surface of Q at 500, coloured by velocity (%s, fields %s)' % (iso, l2.get('fields')))
    wall = l3.get('surfaces', {}).get('layer3', {})
    check(wall.get('type') == 'patch' and wall.get('patches') == '(obstacle)' and l3.get('fields') == '(p)', 'the wall coloured by pressure (%s)' % wall)
    # every dt: adjustable step -> adjustableRunTime; fixed step -> runTime
    m = S.set_scene(case, base, 'wake', {'every': 'time', 'interval': 0.02, 'layers': [CUT, QISO]})
    fo = functions_of(case, m)
    check(fo['scene_wake_1'].get('writeControl') == 'adjustableRunTime' and float(fo['scene_wake_1'].get('writeInterval')) == 0.02
          and fo['scene_Q'].get('executeControl') == 'adjustableRunTime', 'every 0.02 s with the step adjusted to the flow: adjustableRunTime, Q with it')
    m2 = S.set_value(case, m, 'run.adjustTimeStep', False)
    check(functions_of(case, m2)['scene_wake_1'].get('writeControl') == 'runTime', 'with a fixed step: runTime')
    # two scenes at different rates: Q every step
    m3 = S.set_scene(case, m, 'near', {'every': 'steps', 'steps': 3, 'layers': [QISO]})
    q3 = functions_of(case, m3)['scene_Q']
    check(q3.get('executeControl') == 'timeStep' and q3.get('executeInterval') == '1', 'Q shared by scenes at different rates: computed every step')
    # quantities: iso of a vector magnitude, vorticity, refused ones
    m4 = S.set_scene(case, base, 'mag', {'every': 'steps', 'steps': 4, 'layers': [
        {'kind': 'iso', 'of': 'U', 'value': 0.5, 'field': 'vorticity:z'}, {'kind': 'vectors', 'origin': [0, 0, 0.005], 'normal': [0, 0, 1], 'field': 'p'}]})
    fo4 = functions_of(case, m4)
    check(fo4.get('scene_mag_U', {}).get('result') == 'mag_U' and fo4['scene_mag_1']['surfaces']['layer1'].get('isoField') == 'mag_U'
          and 'scene_vorticity' in fo4 and fo4['scene_mag_2'].get('fields') == '(p U)',
          'an iso-surface of speed through a magnitude function object; vorticity computed; arrows sample U')
    m5 = S.set_scene(case, base, 'bad', {'every': 'steps', 'steps': 4, 'layers': [{'kind': 'iso', 'of': 'U:x', 'value': 0.5, 'field': 'p'},
                                                                                {'kind': 'slice', 'origin': [0, 0, 0], 'normal': [0, 0, 1], 'field': 'T'}]})
    m5 = S.set_scene(case, m5, 'good', {'every': 'steps', 'steps': 4, 'layers': [CUT]})
    said = [q for q in S.problems(case, m5) if q.get('risk')]
    msgs = [q['message'] for q in said]
    check(any('iso-surface of U:x' in x for x in msgs) and any('T is not computed' in x for x in msgs), 'a component as iso-surface and a field the setup lacks are named (%s)' % msgs)
    check(all(q['level'] == 'warning' and 'continues without this view' in q['message'] for q in said)
          and not any(q['level'] == 'error' for q in S.problems(case, m5)), 'they are warnings: the run goes on without that view')
    fo5 = functions_of(case, m5)
    check('scene_good_1' in fo5 and not any(k.startswith('scene_bad') for k in fo5), 'the view that cannot be recorded is left out, the other is written (%s)' % sorted(fo5))
    try:
        S.set_scene(case, base, 'lines', {'layers': [{'kind': 'streamlines', 'field': 'U'}]})
        check(False, 'streamlines are refused')
    except S.SetupError as e:
        check('cannot be recorded' in str(e), 'streamlines are refused: %s' % e)
    # flow types: compressible, density-based, two fluids, steady
    for label, extra, scene in (
            ('compressible', [('physics.flow', 'compressible')], [dict(CUT, field='Ma'), dict(QISO), dict(WALL, field='T')]),
            ('density-based', [('physics.flow', 'supersonic'), ('boundaries.inlet.role', 'supersonicInlet'), ('boundaries.inlet.velocity', [500.0, 0, 0]),
                               ('boundaries.outlet.role', 'supersonicOutlet'), ('initial.U', [500.0, 0, 0])], [dict(CUT, field='rho'), dict(QISO, field='Ma')]),
            ('two fluids', [('physics.flow', 'vof')], [dict(CUT, field='alpha.water'), {'kind': 'iso', 'of': 'alpha.water', 'value': 0.5, 'field': 'U'}, dict(WALL, field='p_rgh')]),
            ('steady, every N iterations', [('physics.time', 'steady')], [CUT, WALL])):
        try:
            mm = model_of(case, CHANNEL + extra, write=False)
            mm = S.set_scene(case, mm, 'v', {'every': 'steps', 'steps': 7, 'layers': scene})
            errs = [q['message'] for q in S.problems(case, mm) if q['level'] == 'error']
            fo = functions_of(case, mm)
            ok = not errs and all(fo.get('scene_v_%d' % i, {}).get('writeInterval') == '7' for i in range(1, len(scene) + 1))
            check(ok, '%s: the scene is written (%s; %s)' % (label, ', '.join(sorted(k for k in fo if k.startswith('scene_'))), errs or 'no problems'))
        except Exception as e:
            check(False, '%s: %s' % (label, e))
    # the form shows a scene's interval and the setter takes it (the Solver tab, the assistant's solver_set)
    m = S.set_scene(case, base, 'wake', {'every': 'steps', 'steps': 10, 'layers': [CUT]})
    paths = [f.get('path') for s in S.form(case, m)['sections'] if s['id'] == 'scenes' for f in s['fields']]
    m = S.set_value(case, m, 'scenes.wake.every', 'time')
    m = S.set_value(case, m, 'scenes.wake.interval', 0.025)
    check('scenes.wake.steps' in paths and m['scenes']['wake']['interval'] == 0.025 and functions_of(case, m)['scene_wake_1'].get('writeInterval') == '0.025',
          'the interval is a setting of the form (%s) and set through it' % ', '.join(p for p in paths if p))
    none = [f.get('path') for s in S.form(case, base)['sections'] if s['id'] == 'scenes' for f in s['fields'] if str(f.get('path')).startswith('scenes.')]
    check(not none, 'without scenes the form has no setting of one')


# ---------------------------------------------------------------- the runs --
def solve(case, m, bashrc, limit=240):
    st, took = V.run(case, m, bashrc, limit=limit)
    return st, took


def step_times(case):
    """The times of the run's steps, from its log: the start time first."""
    log = (case / R.LOG).read_text(errors='replace') if (case / R.LOG).exists() else (case / 'log.foamRun').read_text(errors='replace')
    return [0.0] + [float(x) for x in re.findall(r'^Time = ([-\d.eE+]+)s?\s*$', log, re.M)]


def frames_check(case, m, name, expect, what):
    """The times recorded for a scene against the expected ones; every layer read."""
    import scenes as SC
    got = SC.scene_times(case, m, name)
    check(len(got) == len(expect) and all(abs(float(a) - b) <= 1e-9 * max(1, abs(b)) for a, b in zip(got, expect)),
               '%s: %d frames at the expected times (%s ... %s)' % (what, len(got), ', '.join(got[:3]), ', '.join(got[-2:])))
    return got


def layer_stats(case, m, name, times):
    """Per layer: points and faces at each time, and the range of its colouring quantity."""
    import scenes as SC
    import fields as F
    phys = F.Physics(m, case)
    out = {}
    for i, L in enumerate(m['scenes'][name]['layers'], 1):
        rows = []
        for t in times:
            pd = SC.layer_surface(case, m, name, i, t)
            if pd is None:
                rows.append((t, 0, 0, None))
                continue
            v = np.asarray(F.values(pd.GetPointData(), L['field'], phys), float)
            rows.append((t, pd.GetNumberOfPoints(), pd.GetNumberOfCells(), (float(v.min()), float(v.max())) if len(v) else None))
        out[i] = rows
    return out


def bytes_of(case, m, name):
    import scenes as SC
    return SC.folder_bytes(case, m, name)


def saved_bytes(case):
    ts = [t for t in R.time_dirs(case, parallel_too=False) if float(t) > 0]
    d = case / ts[-1]
    return sum(f.stat().st_size for f in d.rglob('*') if f.is_file()), ts[-1]


def transient(work, bashrc, tag):
    print('== transient, one fluid: a channel with an obstacle, 8 cells deep (%s)' % tag)
    import scenes as SC
    case = work / 'channel'
    shutil.rmtree(case, ignore_errors=True)
    obstacle_mesh(case, bashrc, nz=8, depth=0.04)
    m = model_of(case, CHANNEL + [('run.endTime', 0.3), ('run.writeInterval', 0.1), ('run.maxCo', 0.9)], write=False)
    cut = dict(CUT, origin=[0.1, 0.0, 0.02])
    m = S.set_scene(case, m, 'wake', {'every': 'steps', 'steps': 10, 'layers': [cut, QISO]})
    m = S.set_scene(case, m, 'wall', {'every': 'time', 'interval': 0.05, 'layers': [WALL]})
    S.write(case, m)
    est = {n: SC.estimate(case, m, m['scenes'][n], '0') for n in ('wake', 'wall')}
    est_cut = SC.estimate(case, m, {'layers': [cut]}, '0')
    st, took = solve(case, m, bashrc)
    if not check(st['state'] == 'FINISHED', 'the run finishes (%s, %.0f s)' % (st['text'][:100], took)):
        return
    steps = step_times(case)
    frames_check(case, m, 'wake', steps[::10], 'every 10 steps (%d steps in the log)' % (len(steps) - 1))
    frames_check(case, m, 'wall', [0.05 * k for k in range(7)], 'every 0.05 s')
    times = SC.scene_times(case, m, 'wake')
    stats = layer_stats(case, m, 'wake', times)
    cut = stats[1]
    check(all(n > 1000 and f > 1000 for _, n, f, _ in cut), 'the plane cut at every frame: %d to %d points, %d faces' % (
        min(r[1] for r in cut), max(r[1] for r in cut), cut[-1][2]))
    lo, hi = cut[-1][3]
    check(0 <= lo < 0.05 and 1.2 < hi < 2.5, 'speed on the cut at the end: %.3g to %.3g m/s (inflow 1 m/s; faster beside the obstacle)' % (lo, hi))
    qs = stats[2]
    late = [r for r in qs if float(r[0]) > 0.05]
    check(all(r[2] > 0 for r in late), 'the iso-surface of Q exists once the flow is under way (%d of %d frames after 0.05 s; %d faces at the end)'
          % (sum(1 for r in late if r[2] > 0), len(late), qs[-1][2]))
    wall = layer_stats(case, m, 'wall', SC.scene_times(case, m, 'wall'))[1]
    check(all(r[1] > 0 for r in wall) and wall[-1][3][1] > 0.3, 'the wall coloured by pressure at every frame (at the end %.3g to %.3g Pa; dynamic pressure 0.5 Pa)' % wall[-1][3])
    # the reader as the Results tab uses it
    fr = SC.frame(case, m, 'wake', times[-1])
    check([len(x['parts']) for x in fr['layers']] == [1, 1] and fr['layers'][0]['parts'][0]['n'] > 0, 'the Results tab reads a frame from the small files alone')
    # disk: measured before the run against what the run writes
    nf = len(times)
    per_wake = bytes_of(case, m, 'wake') / nf
    cut_actual = sum((case / 'postProcessing' / 'scene_wake_1' / t / 'layer1.vtk').stat().st_size for t in times) / nf
    check(abs(est_cut - cut_actual) <= 0.02 * cut_actual, 'the size of a plane-cut frame measured before the run %d bytes, written %d bytes' % (est_cut, cut_actual))
    full, at = saved_bytes(case)
    print('      disk: wake %d bytes per frame (cut + Q), wall %d bytes per frame, a saved time of the full fields (%s, binary) %d bytes'
          % (per_wake, bytes_of(case, m, 'wall') / len(SC.scene_times(case, m, 'wall')), at, full))
    check(per_wake < full, 'a frame of the cut and the vortices takes %.1f %% of a saved time' % (100 * per_wake / full))
    est_ok = SC.estimate(case, m, m['scenes']['wall'], '0')
    wall_actual = bytes_of(case, m, 'wall') / len(SC.scene_times(case, m, 'wall'))
    check(abs(est_ok - wall_actual) <= 0.02 * wall_actual, 'the wall frame measured before the run %d bytes, written %d bytes' % (est_ok, wall_actual))
    return case, m


def dam(work, bashrc, name, cores):
    case, m, L, dx = V.dam_case(work, bashrc, name, cores, end=0.1)
    m = S.set_value(case, m, 'run.adjustTimeStep', False)
    m = S.set_value(case, m, 'run.deltaT', 1e-3)
    m = S.set_value(case, m, 'run.writeInterval', 0.05)       # (3 saved times against 11 recorded ones: the GUI self-test)
    m['run']['writeFormat'] = 'binary'
    m = S.set_scene(case, m, 'dam', {'every': 'steps', 'steps': 10, 'layers': [
        {'kind': 'slice', 'origin': [0.2, 0.1, 0.005], 'normal': [0, 0, 1], 'field': 'alpha.water', 'name': 'water'},
        {'kind': 'iso', 'of': 'alpha.water', 'value': 0.5, 'field': 'U', 'name': 'Free surface'}],
        'view': {'cmap': 'jet', 'camera': {'position': [0.2286, 0.1, 0.9], 'target': [0.2286, 0.1, 0.005], 'up': [0, 1, 0], 'fov': 35, 'aspect': 2.0},
                 'label': {'pos': 'top-left', 'title': 'Dam break'}, 'layers': [{'visible': True}, {'visible': True}]}})
    S.write(case, m)
    return case, m, dx


def cut_area_of_water(pd, dx):
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy
    tri = vtk.vtkTriangleFilter()
    tri.SetInputData(pd)
    tri.Update()
    t = tri.GetOutput()
    p = vtk_to_numpy(t.GetPoints().GetData()).astype(float)
    c = vtk_to_numpy(t.GetPolys().GetData()).reshape(-1, 4)[:, 1:]
    a = vtk_to_numpy(t.GetPointData().GetArray('alpha.water')).astype(float)
    area = 0.5 * np.linalg.norm(np.cross(p[c[:, 1]] - p[c[:, 0]], p[c[:, 2]] - p[c[:, 0]]), axis=1)
    return float((a[c].mean(1) * area).sum())


def dambreak(work, bashrc, tag):
    print('== dam break, two fluids, recorded every 10 steps (%s)' % tag)
    import scenes as SC
    case, m, dx = dam(work, bashrc, 'dambreak', 1)
    st, took = solve(case, m, bashrc)
    if not check(st['state'] == 'FINISHED', 'the run finishes (%s, %.0f s)' % (st['text'][:100], took)):
        return None
    times = frames_check(case, m, 'dam', [0.01 * k for k in range(11)], 'every 10 steps of 1 ms')
    stats = layer_stats(case, m, 'dam', times)
    rng = [r[3] for r in stats[1]]
    check(all(r and r[0] >= -1e-6 and r[1] <= 1 + 1e-6 for r in rng), 'the phase fraction on the cut stays in [0, 1] (%.3g to %.3g at the end)' % rng[-1])
    check(all(r[2] > 0 for r in stats[2]), 'the free surface at every frame (%d faces at the end)' % stats[2][-1][2])
    a0 = cut_area_of_water(SC.layer_surface(case, m, 'dam', 1, times[0]), dx)
    check(abs(a0 - V.A * V.HC) <= 0.02 * V.A * V.HC, 'the water on the cut at the start: %.5g m2, the column %.5g m2' % (a0, V.A * V.HC))
    per = bytes_of(case, m, 'dam') / len(times)
    full, at = saved_bytes(case)
    print('      disk: %d bytes per frame (cut of the phase fraction + free surface), a saved time of the full fields (%s, binary) %d bytes' % (per, at, full))
    return case, m, times


def parallel(work, bashrc, tag, serial):
    print('== the dam break on two processes (%s)' % tag)
    import scenes as SC
    from vtk.util.numpy_support import vtk_to_numpy
    if serial is None:
        check(False, 'the serial dam break ran')
        return
    c1, m1, t1 = serial
    case, m, dx = dam(work, bashrc, 'dambreak_par', 2)
    st, took = solve(case, m, bashrc)
    if not check(st['state'] == 'FINISHED', 'the run on 2 processes finishes (%s, %.0f s)' % (st['text'][:100], took)):
        return
    check((case / 'processor1').is_dir(), 'it ran split in two')
    times = SC.scene_times(case, m, 'dam')
    check(times == t1, 'the same recorded times as the serial run (%d)' % len(times))
    per_proc = list(case.glob('processor*/postProcessing')) + list((case / 'postProcessing').glob('*/*/processor*'))
    files = [f for f in (case / 'postProcessing' / 'scene_dam_1').glob('*/*.vtk')]
    check(not per_proc and len(files) == len(times), 'one merged file per time, none per processor (%d files)' % len(files))
    dd, dv, same = compare_surfaces(SC.layer_surface(c1, m1, 'dam', 1, t1[0]), SC.layer_surface(case, m, 'dam', 1, times[0]), 'alpha.water')
    check(same and dd <= 1e-7 and dv <= 1e-6, 'at the start the merged cut equals the serial one: the same faces and points, %.1g m apart at most, values %.1g' % (dd, dv))

    def length(pd):
        p = vtk_to_numpy(pd.GetPoints().GetData()).astype(float)
        import vtk
        tri = vtk.vtkTriangleFilter()
        tri.SetInputData(pd)
        tri.Update()
        t = tri.GetOutput()
        q = vtk_to_numpy(t.GetPoints().GetData()).astype(float)
        c = vtk_to_numpy(t.GetPolys().GetData()).reshape(-1, 4)[:, 1:]
        return float(0.5 * np.linalg.norm(np.cross(q[c[:, 1]] - q[c[:, 0]], q[c[:, 2]] - q[c[:, 0]]), axis=1).sum()) / 0.01 if len(p) else 0.0
    worst = 0.0
    for t in times[1:]:
        la, lb = length(SC.layer_surface(c1, m1, 'dam', 2, t)), length(SC.layer_surface(case, m, 'dam', 2, t))
        worst = max(worst, abs(la - lb) / la)
    check(worst <= 0.02, 'the free surface\'s length at every later frame within %.2g %% of the serial run\'s (limit 2 %%)' % (100 * worst))


def compare_surfaces(a, b, field):
    """The points of each matched to the nearest of the other: (largest distance, largest difference of the field, the
    same faces and the same distinct points). A surface written on one process can hold a point twice where the
    parallel one has merged it (OpenFOAM merges the processors' points within a tolerance): distinct points count."""
    from scipy.spatial import cKDTree
    from vtk.util.numpy_support import vtk_to_numpy
    pa, pb = vtk_to_numpy(a.GetPoints().GetData()).astype(float), vtk_to_numpy(b.GetPoints().GetData()).astype(float)
    d1, k1 = cKDTree(pa).query(pb)
    d2, k2 = cKDTree(pb).query(pa)
    va, vb = vtk_to_numpy(a.GetPointData().GetArray(field)).astype(float), vtk_to_numpy(b.GetPointData().GetArray(field)).astype(float)
    if va.ndim == 2:
        va, vb = np.linalg.norm(va, axis=1), np.linalg.norm(vb, axis=1)
    distinct = lambda p: len(np.unique(np.round(p / 1e-9).astype(np.int64), axis=0))  # noqa: E731
    same = a.GetNumberOfCells() == b.GetNumberOfCells() and distinct(pa) == distinct(pb)
    return float(max(d1.max(), d2.max())), float(max(np.abs(va[k1] - vb).max(), np.abs(vb[k2] - va).max())), same


def splitpost(work, bashrc, tag, serial):
    print('== the merged surfaces of a split case, sampled again on two processes (%s)' % tag)
    import scenes as SC
    if serial is None:
        check(False, 'the serial dam break ran')
        return
    c1, m1, t1 = serial
    case = work / 'dambreak_split'
    shutil.rmtree(case, ignore_errors=True)
    shutil.copytree(c1, case, ignore=shutil.ignore_patterns('postProcessing', 'processor*', 'images', '.solver', 'log.*'))
    (case / 'system' / 'decomposeParDict').write_text('FoamFile { format ascii; class dictionary; object decomposeParDict; }\n'
                                                      'numberOfSubdomains 2;\nmethod scotch;\n')
    root = '--allow-run-as-root ' if os.geteuid() == 0 else ''
    r = subprocess.run(['bash', '-c', 'source "$1" >/dev/null 2>&1; cd "$2" && decomposePar -force -time 0: > log.decomposePar 2>&1 && '
                        'mpirun %s-np 2 foamPostProcess -parallel -time 0: > log.foamPostProcess 2>&1' % root, '_', bashrc, str(case)])
    if not check(r.returncode == 0, 'decomposePar and foamPostProcess on two processes run (see %s)' % (case / 'log.foamPostProcess')):
        return
    saved = [t for t in R.time_dirs(c1, parallel_too=False)]
    got = SC.scene_times(case, m1, 'dam')
    check(got == saved, 'a frame for every saved time (%s)' % ', '.join(got))
    per_proc = [p for p in case.glob('processor*/postProcessing')]
    files = sorted((case / 'postProcessing').glob('scene_dam_*/*/*.vtk'))
    check(not per_proc and len(files) == 2 * len(saved), 'one merged file per layer and time, none per processor (%d files)' % len(files))
    for i, field in ((1, 'alpha.water'), (2, 'U')):
        worst = (0.0, 0.0, True)
        for t in saved:
            a, b = SC.layer_surface(c1, m1, 'dam', i, t), SC.layer_surface(case, m1, 'dam', i, t)
            if a is None or b is None:
                check(a is None and b is None, 'layer %d at %s: both empty or both there' % (i, t))
                continue
            dd, dv, same = compare_surfaces(a, b, field)
            worst = (max(worst[0], dd), max(worst[1], dv), worst[2] and same)
        check(worst[2] and worst[0] <= 1e-6 and worst[1] <= 1e-5, 'layer %d (%s): the same faces and distinct points as the serial run, %.1g m apart at most, '
              'values %.1g apart at most' % (i, field, worst[0], worst[1]))


def moving(work, bashrc, tag):
    print('== a moving mesh: the obstacle as a body moved by its acceleration alone (%s)' % tag)
    import scenes as SC
    from vtk.util.numpy_support import vtk_to_numpy
    case = work / 'moving'
    shutil.rmtree(case, ignore_errors=True)
    obstacle_mesh(case, bashrc)
    g = 4.0
    m = model_of(case, CHANNEL + [('run.endTime', 0.05), ('run.writeInterval', 0.05), ('run.adjustTimeStep', False), ('run.deltaT', 1e-3),
                                  ('physics.bodyMotion', True), ('physics.bodyPatches', ['obstacle']), ('physics.bodyInner', 0.012), ('physics.bodyOuter', 0.06),
                                  ('physics.bodyFreeX', False), ('physics.bodyFreeZ', False), ('physics.bodyTurnX', False), ('physics.bodyTurnY', False),
                                  ('physics.bodyTurnZ', False), ('physics.bodyGravity', [0, -g, 0]), ('physics.bodyTest', True), ('physics.bodyRemesh', False),
                                  ('physics.bodyCentre', [0, 0, 0.005]), ('numerics.outerCorrectors', 2)], write=False)
    m = S.set_scene(case, m, 'body', {'every': 'steps', 'steps': 10, 'layers': [WALL, dict(CUT, origin=[0.0, 0.0, 0.005])]})
    S.write(case, m)
    st, took = solve(case, m, bashrc)
    if not check(st['state'] == 'FINISHED', 'the run finishes (%s, %.0f s)' % (st['text'][:100], took)):
        return
    times = frames_check(case, m, 'body', [0.01 * k for k in range(6)], 'every 10 steps of 1 ms')
    ys = []
    for t in times:
        pd = SC.layer_surface(case, m, 'body', 1, t)
        ys.append(float(vtk_to_numpy(pd.GetPoints().GetData())[:, 1].mean()))
    # where the mesh's own wall is at the last saved time (its points as the run wrote them)
    import fields as F
    have = F.Data(case, times[-1])
    y_mesh = float(vtk_to_numpy(have.patches['obstacle'].GetPoints().GetData())[:, 1].mean())
    got = ys[-1] - ys[0]
    check(abs(ys[-1] - y_mesh) <= 1e-7, 'the recorded wall is where the moved mesh\'s wall is at %s s: centre y %.6f mm, the mesh %.6f mm' % (times[-1], 1e3 * ys[-1], 1e3 * y_mesh))
    # (the mover takes the acceleration of the step before: after n steps of dt the body has fallen g dt^2 n (n - 1) / 2,
    # one step short of g t^2 / 2)
    n = round(float(times[-1]) / 1e-3)
    want = -0.5 * g * 1e-6 * n * (n - 1)
    check(abs(got - want) <= 0.01 * abs(want), 'it moved with the body: down by %.4g mm (g dt^2 n (n-1) / 2 = %.4g mm; g t^2 / 2 = %.4g mm)'
          % (1e3 * got, 1e3 * want, -0.5e3 * g * float(times[-1]) ** 2))
    cut = SC.layer_surface(case, m, 'body', 2, times[-1])
    check(cut is not None and cut.GetNumberOfCells() > 1000, 'the plane cut of the moving mesh at the end: %d faces' % (cut.GetNumberOfCells() if cut else 0))


# -------------------------------------------------------------- mesh lines --
def mesh_lines(work, bashrc, tag):
    print('== the mesh lines of a plane cut, on a mesh that changes (%s)' % tag)
    import fields as F
    import scenes as SC
    from PIL import Image
    case, finer = work / 'mesh_lines', work / 'mesh_lines_finer'
    for d in (case, finer):
        shutil.rmtree(d, ignore_errors=True)
    obstacle_mesh(case, bashrc, nz=2)
    want = {'0': grid_count()}
    keep = NX[:], NY[:]
    NX[:], NY[:] = [2 * n for n in NX], [2 * n for n in NY]
    try:
        obstacle_mesh(finer, bashrc, nz=4)
        want['0.05'] = want['0.1'] = grid_count()
    finally:
        NX[:], NY[:] = keep
    m = model_of(case, CHANNEL, write=False)
    view = {'camera': {'position': [0.1, 0.0, 0.6], 'target': [0.1, 0.0, 0.005], 'up': [0, 1, 0], 'fov': 35, 'aspect': 2.0},
            'ranges': {'U': {'mode': 'fixed', 'min': 0.0, 'max': 2.0}}}
    m = S.set_scene(case, m, 'plain', {'every': 'steps', 'steps': 1, 'layers': [CUT], 'view': view})
    m = S.set_scene(case, m, 'lines', {'every': 'steps', 'steps': 1, 'layers': [CUT], 'view': dict(view, layers=[{'visible': True, 'opacity': 1, 'meshLines': True}])})
    check(m['scenes']['lines']['view']['layers'][0].get('meshLines') is True, 'the view keeps its mesh lines')
    m.setdefault('px', {})['refine'] = {'on': True}
    S.write(case, m)
    at = [float(x) for x in functions_of(case, m)['scene_lines_1']['surfaces']['layer1']['point'].strip('()').split()]
    check(0 < abs(at[2] - 0.005) < 1e-6 and at[:2] == [0.1, 0.0], 'cells split on the way: the recorded plane is moved out of the faces by %.2g m' % abs(at[2] - 0.005))
    control = case / 'system' / 'controlDict'               # (from the first time on, not from the last one saved)
    control.write_text(re.sub(r'startFrom\s+latestTime', 'startFrom startTime', control.read_text()))
    for t in ('0.05', '0.1'):
        shutil.copytree(case / '0', case / t)
    shutil.copytree(finer / 'constant' / 'polyMesh', case / '0.05' / 'polyMesh')
    r = subprocess.run(['bash', '-c', 'source "$1" >/dev/null 2>&1; cd "$2" && foamPostProcess -time 0: > log.foamPostProcess 2>&1', '_', bashrc, str(case)])
    times = SC.scene_times(case, m, 'lines')
    if not check(r.returncode == 0 and times == ['0', '0.05', '0.1'], 'recorded at %s (see %s)' % (', '.join(times), case / 'log.foamPostProcess')):
        return
    for t in times:
        pd = SC.layer_surface(case, m, 'lines', 1, t)
        got = (pd.GetNumberOfPolys(), len(F.mesh_edges(pd)[1]))
        fr = SC.frame(case, m, 'lines', t, mesh_lines=[1])['layers'][0]['parts'][0]
        check(got == want[t] and fr.get('lineCount') == want[t][1], 'recorded at %s: %d cells cut and %d mesh lines (%d and %d)' % ((t,) + got + want[t]))
        saved = F.plane_lines(case, t, 'U', CUT['origin'], CUT['normal'], m)
        check(saved['lineCount'] == want[t][1], 'saved fields at %s: %d mesh lines (%d)' % (t, saved['lineCount'], want[t][1]))
    check('lineCount' not in SC.frame(case, m, 'lines', '0.05')['layers'][0]['parts'][0]
          and 'lineCount' not in F.slice(case, '0.05', 'U', CUT['origin'], CUT['normal'], m), 'not sent unless asked for')
    # drawn: with matplotlib (no display needed), with VTK where there is a display
    script = REPO / 'tools' / 'post' / 'scene_frames.py'
    for way in [['--2d']] + ([[]] if os.environ.get('DISPLAY') else []):
        for source in ([], ['--from-results']):
            pic = {}
            for key, name, more in (('plain', 'plain', []), ('view', 'lines', []), ('switch', 'plain', ['--mesh-lines'])):
                out = case / 'images' / key
                r = subprocess.run([sys.executable, str(script), str(case), name, '--out', str(out), '--clear', '--size', '1280x960'] + way + source + more,
                                   capture_output=True, text=True)
                pics = sorted(out.glob('frame_*.png'))
                if not check(r.returncode == 0 and pics, '%s %s: %d pictures %s' % (key, ' '.join(way + source), len(pics), r.stderr.strip()[-200:])):
                    return
                pic[key] = [np.asarray(Image.open(p).convert('RGB'), int) for p in pics]
            changed = [int((np.abs(a - b).max(2) > 20).sum()) for a, b in zip(pic['plain'], pic['view'])]
            check(min(changed) > 5000, '%s: the mesh lines are seen on every frame (%s pixels)' % (' '.join(way + source) or 'VTK', ', '.join(map(str, changed))))
            check(all((a == b).all() for a, b in zip(pic['view'], pic['switch'])), 'the same picture with --mesh-lines')
            if not source:
                check(changed[1] > 1.3 * changed[0], 'more lines on the finer mesh')


def grid_count():
    """(cells, edges) of one layer of the obstacle's mesh in the plane: the grid less the block of the obstacle."""
    nx, ny = sum(NX), sum(NY)
    return nx * ny - NX[1] * NY[1], (nx + 1) * ny - (NX[1] - 1) * NY[1] + (ny + 1) * nx - (NY[1] - 1) * NX[1]


# ------------------------------------------------------------------ stitch --
def stitch_test(work):
    print('== stitching frames into a video (tools/post/stitch.py)')
    from PIL import Image, ImageDraw
    d = work / 'stitch'
    shutil.rmtree(d, ignore_errors=True)
    fr = d / 'frames'
    fr.mkdir(parents=True)
    n = 12
    for i in range(1, n + 1):
        im = Image.new('RGB', (321, 201), (255, 255, 255))
        ImageDraw.Draw(im).rectangle([i * 20, 50, i * 20 + 30, 120], fill=(200, 30, 30))
        im.save(fr / ('frame_%04d.png' % i))
    script = REPO / 'tools' / 'post' / 'stitch.py'
    # without ffmpeg: the PATH holds only an empty folder
    empty = d / 'empty'
    empty.mkdir()
    r = subprocess.run([sys.executable, str(script), str(fr), '--fps', '12.5'], capture_output=True, text=True, env=dict(os.environ, PATH=str(empty)))
    gif = d / 'frames.gif'
    check(r.returncode == 0 and 'MP4 needs the program ffmpeg, which is not on the PATH' in r.stdout and gif.exists(),
          'without ffmpeg: exit %d, the plain line, the GIF written' % r.returncode)
    im = Image.open(gif)
    durs = []
    for k in range(im.n_frames):
        im.seek(k)
        durs.append(im.info.get('duration'))
    check(im.n_frames == n and all(x == 80 for x in durs), 'the GIF: %d frames of %s ms (1/12.5 s = 80 ms)' % (im.n_frames, sorted(set(durs))))
    if (d / 'frames.webp').exists():
        check(Image.open(d / 'frames.webp').n_frames == n, 'the animated WebP: %d frames' % Image.open(d / 'frames.webp').n_frames)
    # with a fake ffmpeg that records its arguments
    fake = d / 'bin'
    fake.mkdir()
    rec = d / 'ffmpeg_args.json'
    (fake / 'ffmpeg').write_text('#!%s\nimport json, sys\njson.dump(sys.argv[1:], open(%r, "w"))\nopen(sys.argv[-1], "wb").write(b"mp4")\n' % (sys.executable, str(rec)))
    (fake / 'ffmpeg').chmod(0o755)
    r = subprocess.run([sys.executable, str(script), str(fr), '--fps', '24', '--formats', 'gif,mp4'], capture_output=True, text=True,
                       env=dict(os.environ, PATH=str(fake)))
    args = json.loads(rec.read_text()) if rec.exists() else []
    want = ['-framerate', '24', '-start_number', '1', '-i', str(fr / 'frame_%04d.png'), '-c:v', 'libx264', '-pix_fmt', 'yuv420p',
            '-vf', 'pad=ceil(iw/2)*2:ceil(ih/2)*2', '-movflags', '+faststart', str(d / 'frames.mp4')]
    have = ' '.join(args)
    check(r.returncode == 0 and all(' '.join(want[i:i + 2]) in have for i in range(0, len(want) - 1, 2)) and args[-1] == str(d / 'frames.mp4'),
          'with ffmpeg on the PATH it is called as documented: ffmpeg %s' % have.replace(str(d) + '/', ''))
    check((d / 'frames.mp4').exists() and 'MP4 written with ffmpeg' in r.stdout, 'and the MP4 is reported')
    (fr / 'frame_0005.png').unlink()
    subprocess.run([sys.executable, str(script), str(fr), '--formats', 'mp4'], capture_output=True, text=True, env=dict(os.environ, PATH=str(fake)))
    args = json.loads(rec.read_text())
    check('-pattern_type' in args and 'glob' in args, 'a gap in the numbers: the frames are taken by a glob pattern')


def render(work, tag, dam_case):
    print('== drawing a recorded view without a browser (tools/post/scene_frames.py, %s)' % tag)
    if dam_case is None:
        check(False, 'the dam break ran')
        return
    case, m, times = dam_case
    script = REPO / 'tools' / 'post' / 'scene_frames.py'
    out = case / 'images' / 'test3d'
    shutil.rmtree(out, ignore_errors=True)
    r = subprocess.run([sys.executable, str(script), str(case), 'dam', '--out', str(out), '--format', 'jpg'], capture_output=True, text=True)
    if os.environ.get('DISPLAY'):
        pics = sorted(out.glob('frame_*.jpg'))
        check(r.returncode == 0 and len(pics) == len(times), 'off-screen with VTK (DISPLAY set): %d pictures for %d times (%s)' % (len(pics), len(times), r.stdout.strip()[-80:]))
        if pics:
            from PIL import Image
            im = Image.open(pics[-1]).convert('RGB')
            a = np.asarray(im, float)
            check(im.size == (1280, 640) and (a.std(axis=(0, 1)) > 10).all(), 'the picture is 1280 x 640 (the view\'s shape) and not blank')
    else:
        check(r.returncode == 2 and 'off-screen drawing is not available here' in r.stdout, 'without a display: the plain refusal (%s)' % r.stdout.strip()[-120:])
    out2 = case / 'images' / 'test2d'
    shutil.rmtree(out2, ignore_errors=True)
    env = {k: v for k, v in os.environ.items() if k not in ('DISPLAY', 'WAYLAND_DISPLAY')}
    r = subprocess.run([sys.executable, str(script), str(case), 'dam', '--out', str(out2), '--2d'], capture_output=True, text=True, env=env)
    check(r.returncode == 2 and 'draws plane cuts only' in r.stdout, '--2d refuses the free surface (a 3D picture): %s' % r.stdout.strip()[-90:])
    m2 = json.loads((case / S.SETUP_FILE).read_text())
    m2['scenes']['dam']['view']['layers'][1]['visible'] = False
    (case / S.SETUP_FILE).write_text(json.dumps(m2, indent=1, sort_keys=True) + '\n')
    r = subprocess.run([sys.executable, str(script), str(case), 'dam', '--out', str(out2), '--2d'], capture_output=True, text=True, env=env)
    pics = sorted(out2.glob('frame_*.png'))
    check(r.returncode == 0 and len(pics) == len(times), '--2d with only the plane cut shown, no display: %d pictures' % len(pics))
    m2['scenes']['dam']['view']['layers'][1]['visible'] = True
    (case / S.SETUP_FILE).write_text(json.dumps(m2, indent=1, sort_keys=True) + '\n')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--version', default='both', choices=['14', '13', 'both'])
    ap.add_argument('--only', default='files,transient,dambreak,splitpost,moving,meshlines,stitch,render')
    ap.add_argument('--work', default=str(REPO / 'work' / 'solver_tests' / 'movies'))
    a = ap.parse_args()
    only = a.only.split(',')
    for v in (['14', '13'] if a.version == 'both' else [a.version]):
        bashrc = '/opt/openfoam%s/etc/bashrc' % v
        os.environ['MESHER_OPENFOAM_VERSION'] = v
        work = Path(a.work) / ('of' + v)
        work.mkdir(parents=True, exist_ok=True)
        tag = 'OpenFOAM %s' % v
        if 'files' in only:
            files(work, bashrc, tag)
        if 'transient' in only:
            transient(work, bashrc, tag)
        serial = None
        if 'dambreak' in only or 'parallel' in only or 'render' in only or 'splitpost' in only:
            serial = dambreak(work, bashrc, tag)
        if 'splitpost' in only:
            splitpost(work, bashrc, tag, serial)
        if 'parallel' in only:
            parallel(work, bashrc, tag, serial)
        if 'moving' in only:
            moving(work, bashrc, tag)
        if 'meshlines' in only:
            mesh_lines(work, bashrc, tag)
        if 'render' in only and v == (['14', '13'] if a.version == 'both' else [a.version])[0]:
            render(work, tag, serial)
    if 'stitch' in only:
        stitch_test(Path(a.work))
    print('%d failure%s' % (len(FAILED), '' if len(FAILED) == 1 else 's'))
    for f in FAILED:
        print('  ' + f)
    sys.exit(1 if FAILED else 0)


if __name__ == '__main__':
    main()
