#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Two fluids with a free surface (VOF, physics.flow 'vof'): three small runs of the real solver, for OpenFOAM 14 and 13.

    tests/solver/vof/run.py [--version 14|13|both] [--only hydrostatic,dambreak,parallel] [--work DIR]

The meshes are blockMesh boxes, 2D (one cell deep, front and back empty); the setup is made through
tools/solver/setup.py as the GUI makes it, and run through tools/solver/run.py start (so the fluids are placed by
setFields before the first step, and the mesh is split for the parallel run after that). Each run is well under a
minute on one core.

1. Hydrostatic rest. A closed box 0.1 m wide and 0.2 m high (10 x 20 cells), water up to 0.1 m, air above, 1 s.
   - It stays at rest: the largest velocity at the end below 1e-3 sqrt(g h) = 1 mm/s (h the water depth). Basis:
     OpenFOAM's VoF solver puts gravity into the face flux as -gh_f snGrad(rho), the same discrete operator as the
     gradient of p_rgh, so a flat surface along cell faces is in balance to rounding. The spurious currents of the
     surface-tension model scale with the error of the computed curvature (u ~ 1e-4 to 1e-2 sigma/mu for a curved
     surface, i.e. mm/s to dm/s for water and air); for a flat surface the curvature is zero and so are they. A
     velocity of 1 mm/s would mean the balance is broken.
   - The pressure in the bottom cells is the weight of the two columns above them, pinned to the starting pressure
     (0) in the highest cell: rho1 g (h - dy/2) + rho2 g (H - dy/2 - h), within half a cell of water,
     rho1 g dy/2 = 49 Pa (the interface is known to a cell: the mesh's resolution of it).
   - The force on the walls (forces monitor, which takes the mixture's density) is the bottom's: -p(0) times the
     bottom's area, within the same half cell of water over that area.
   - The volume of water stays constant to 1e-6 of itself: MULES moves the phase fraction by face fluxes
     (conservative) and the bounds hold it in [0, 1] without clipping; what is left is the tolerance of the solves.
2. Dam break, 2D. The column of Martin and Moyce (1952), 57.15 mm wide and 114.3 mm high (their 2.25 in column with
   n^2 = 2), at the end wall of a tank 8 widths long and 3.5 high, cells of a tenth of the width (2800 cells), the
   top open to the atmosphere, laminar, 0.3 s.
   - The front: the 0.5 crossing of the phase fraction along the bottom row of cells. Its mean speed over
     t* = t sqrt(g/H) > 1, until it has crossed 85 % of the tank, against the measured mean speed of Martin and Moyce
     for that column, 1.69 sqrt(g H), as tabulated by Lobovsky et al. (2014, J. Fluids Struct. 48, Table 1:
     "the non-dimensional average velocity v/sqrt(gH) of the downstream wave front ... for t* > 1"; arXiv 1308.0115).
     The table of Martin and Moyce itself (front position against time) could not be read (a scanned paper), so
     the position against time is not compared point by point. Tolerance 15 %: the same table gives 1.30 to 1.74
     for the other experiments of the kind (Dressler 1954, Koshizuka 1996, the authors' own), about +-15 % about
     their middle, and a coarse 2D laminar run carries no gate and no bed roughness.
   - An upper bound that holds without any measurement: the front of the shallow-water (Ritter) solution travels at
     2 sqrt(g H), the fastest a dam-break front can go (inviscid, no vertical acceleration); the mean speed must be
     below it.
   - The volume of water stays constant to 1e-5 of itself (as above, over some 300 more lively steps).
3. Parallel, and going on from saved results. The dam break once more on 2 processes: the volume history the same
   as on one to 1e-6 of the volume, and the front at every saved time within one cell of the serial run's (the two
   differ by the solvers' tolerances, as the decomposition changes the multigrid levels and the order of sums;
   before the front reaches the far wall the flow is smooth and does not amplify that). Then the serial run is
   redone in two parts, stopped at 0.15 s, the case written again, and continued: setFields must not run again
   (the water stays where it got to), the volume as in one go and the water's centre at the end within half a cell
   of the run in one go (OpenFOAM's VoF solver does not continue bit for bit; see the comment at the check).

Exits 1 on a failure."""
import argparse
import math
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / 'tools' / 'solver'))
sys.path.insert(0, str(REPO / 'tools' / 'summary'))
import setup as S  # noqa: E402
import run as R  # noqa: E402
from layer_report import Mesh  # noqa: E402

FAILED = []
G = 9.81
A, HC = 0.05715, 0.1143                  # Martin and Moyce's column: width, height
V_MM = 1.69                              # their mean front speed over sqrt(g H) for t* > 1 (Lobovsky et al. 2014, Table 1)


def check(ok, what):
    print(('  ok    ' if ok else '  FAIL  ') + what)
    if not ok:
        FAILED.append(what)
    return ok


def block_mesh(case, bashrc, L, H, nx, ny, top):
    (case / 'system').mkdir(parents=True)
    head = 'FoamFile { format ascii; class dictionary; object %s; }\n'
    (case / 'system' / 'controlDict').write_text(head % 'controlDict' + 'application blockMesh;\nstartTime 0;\nendTime 1;\ndeltaT 1;\n'
                                                 'writeControl timeStep;\nwriteInterval 1;\n')
    (case / 'system' / 'blockMeshDict').write_text(head % 'blockMeshDict' + """convertToMeters 1;
vertices ((0 0 0) (%(L)g 0 0) (%(L)g %(H)g 0) (0 %(H)g 0) (0 0 0.01) (%(L)g 0 0.01) (%(L)g %(H)g 0.01) (0 %(H)g 0.01));
blocks (hex (0 1 2 3 4 5 6 7) (%(nx)d %(ny)d 1) simpleGrading (1 1 1));
boundary
(
    walls { type wall; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4)); }
    top { type %(top)s; faces ((3 7 6 2)); }
    frontBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
""" % dict(L=L, H=H, nx=nx, ny=ny, top=top))
    r = subprocess.run(['bash', '-c', 'source "$1" >/dev/null 2>&1; cd "$2" && blockMesh > log.blockMesh 2>&1 && checkMesh > log.checkMesh 2>&1',
                        '_', bashrc, str(case)])
    if r.returncode:
        raise RuntimeError('blockMesh failed in %s' % case)
    (case / 'system' / 'controlDict').unlink()


def setup_case(case, settings):
    m = S.load(case)
    for path, value in settings:
        if path == 'run.writeFormat':
            m['run']['writeFormat'] = value          # (not in the form; ASCII to read the fields here)
        else:
            m = S.set_value(case, m, path, value)
    errs = [q['message'] for q in S.problems(case, m) if q['level'] == 'error']
    if errs:
        raise RuntimeError('setup: ' + '; '.join(errs))
    S.write(case, m)
    return m


def run(case, model, bashrc, fresh=True, limit=300):
    R.start(case, model, bashrc, fresh=fresh)
    t0 = time.time()
    while R.running(case) and time.time() - t0 < limit:
        time.sleep(0.5)
    st = R.status(case)
    return st, time.time() - t0


def read_field(path):
    """The internal field of an ASCII field file: an array (n,) or (n, 3); a uniform value as one row."""
    text = Path(path).read_text()
    m = re.search(r'internalField\s+nonuniform\s+List<(scalar|vector)>\s*(\d+)\s*\((.*?)\)\s*;', text, re.S)
    if m:
        body = m.group(3).replace('(', ' ').replace(')', ' ')
        a = np.array(body.split(), float)
        return a.reshape(-1, 3) if m.group(1) == 'vector' else a
    m = re.search(r'internalField\s+uniform\s+(\([^)]*\)|[-\d.eE+]+)\s*;', text)
    v = np.array(m.group(1).strip('()').split(), float)
    return v.reshape(1, -1) if v.size == 3 else v


def front(case, t, mesh, dx, alpha):
    """The 0.5 crossing of the phase fraction along the bottom row, from the column's wall (x = 0) on."""
    a = read_field(case / t / alpha)
    c = mesh.cCentre
    row = np.where(c[:, 1] < 0.5 * dx * 1.0001 + 1e-12)[0]
    row = row[np.argsort(c[row, 0])]
    x, v = c[row, 0], a[row]
    i = 0
    while i + 1 < len(v) and v[i + 1] >= 0.5:
        i += 1
    if v[0] < 0.5:
        return 0.0
    if i + 1 >= len(v):
        return float(x[-1])
    return float(x[i] + (v[i] - 0.5) / max(v[i] - v[i + 1], 1e-12) * (x[i + 1] - x[i]))


def times(case):
    return [t for t in R.time_dirs(case, parallel_too=False) if float(t) > 0]


def hydrostatic(work, bashrc, tag):
    print('== hydrostatic rest (%s)' % tag)
    W, H, n, h = 0.1, 0.2, 20, 0.1
    dy = H / n
    case = work / 'hydrostatic'
    shutil.rmtree(case, ignore_errors=True)
    block_mesh(case, bashrc, W, H, 10, n, 'wall')
    m = setup_case(case, [('physics.flow', 'vof'), ('boundaries.walls.role', 'wall'), ('boundaries.top.role', 'wall'),
                          ('physics.gravity', [0, -G, 0]), ('initial.fill', 'level'), ('initial.fillLevel', h),
                          ('monitors.forcePatches', ['walls']), ('run.endTime', 1.0), ('run.writeInterval', 0.25),
                          ('run.writeFormat', 'ascii'), ('run.cores', 1)])
    st, took = run(case, m, bashrc)
    if not check(st['state'] == 'FINISHED', 'the run finishes (%s, %.0f s)' % (st['text'][:120], took)):
        return
    t = times(case)[-1]
    rho1, rho2 = m['physics']['rho1'], m['physics']['rho2']
    U = read_field(case / t / 'U')
    umax = float(np.linalg.norm(U, axis=1).max())
    check(umax < 1e-3 * math.sqrt(G * h), 'at rest at %s s: largest velocity %.3g m/s (limit %.3g)' % (t, umax, 1e-3 * math.sqrt(G * h)))
    mesh = Mesh(str(case))
    p = read_field(case / t / 'p')
    bottom = mesh.cCentre[:, 1] < dy
    want = rho1 * G * (h - dy / 2) + rho2 * G * (H - dy / 2 - h)
    got = float(p[bottom].mean())
    check(abs(got - want) <= rho1 * G * dy / 2, 'pressure in the bottom cells %.2f Pa, the two columns above them %.2f Pa (within %.0f Pa)'
          % (got, want, rho1 * G * dy / 2))
    mon = R.monitors(case, m)
    f = mon.get('forces')
    want_f = -(rho1 * G * h + rho2 * G * (H - dy / 2 - h)) * W * 0.01
    if check(bool(f), 'the forces monitor writes'):
        check(abs(f['Fy'][-1] - want_f) <= rho1 * G * dy / 2 * W * 0.01,
              'force on the walls %.5f N (bottom: -p(0) x area = %.5f N, within %.5f)' % (f['Fy'][-1], want_f, rho1 * G * dy / 2 * W * 0.01))
        check(abs(f['Fx'][-1]) <= 1e-6 * abs(want_f), 'no sideways force (%.3g N)' % f['Fx'][-1])
    v = mon.get('volume')
    if check(bool(v) and len(v['volume']) > 2, 'the volume of water is monitored (%d values)' % (len(v['volume']) if v else 0)):
        v0 = W * 0.01 * h
        check(abs(v['volume'][0] - v0) <= 1e-9 * v0, 'it starts at the filled volume %.6g m3 (%.6g)' % (v['volume'][0], v0))
        dv = max(abs(x - v['volume'][0]) for x in v['volume']) / v0
        check(dv <= 1e-6, 'and stays constant: largest change %.2g of itself (limit 1e-6)' % dv)
    pr = R.progress(case)
    check(pr.get('interfaceCourant') is not None, 'the interface Courant number is read from the log')


def dam_case(work, bashrc, name, cores, end=0.3):
    L, Hd, nx, ny = 8 * A, 3.5 * A, 80, 35
    case = work / name
    shutil.rmtree(case, ignore_errors=True)
    block_mesh(case, bashrc, L, Hd, nx, ny, 'patch')
    m = setup_case(case, [('physics.flow', 'vof'), ('boundaries.walls.role', 'wall'), ('boundaries.top.role', 'atmosphere'),
                          ('physics.gravity', [0, -G, 0]), ('initial.fill', 'none'), ('initial.regions', 1),
                          ('initial.region1.shape', 'box'), ('initial.region1.min', [-1, -1, -1]), ('initial.region1.max', [A, HC, 1]),
                          ('run.endTime', end), ('run.writeInterval', 0.01), ('run.writeFormat', 'ascii'), ('run.cores', cores)])
    return case, m, L, L / nx


def front_history(case, m, dx):
    mesh = Mesh(str(case))
    alpha = 'alpha.' + m['physics']['phase1']
    return [(float(t), front(case, t, mesh, dx, alpha)) for t in times(case)]


def dambreak(work, bashrc, tag):
    print('== dam break, 2D (%s)' % tag)
    case, m, L, dx = dam_case(work, bashrc, 'dambreak', 1)
    st, took = run(case, m, bashrc)
    if not check(st['state'] == 'FINISHED', 'the run finishes (%s, %.0f s)' % (st['text'][:120], took)):
        return None
    check((case / 'log.setFields').exists(), 'setFields placed the column before the first step')
    hist = front_history(case, m, dx)
    ts = math.sqrt(HC / G)
    use = [(t, x) for t, x in hist if t / ts >= 1.0 and x <= 0.85 * L]
    print('      t* and front x/a: ' + ', '.join('%.2f %.2f' % (t / ts, x / A) for t, x in hist if x <= 0.9 * L))
    if check(len(use) >= 4, 'enough saved times with t* >= 1 before the front reaches 85 %% of the tank (%d)' % len(use)):
        k = np.polyfit([t for t, _ in use], [x for _, x in use], 1)[0]
        vs = k / math.sqrt(G * HC)
        check(abs(vs / V_MM - 1) <= 0.15, 'mean front speed for t* > 1: %.3f sqrt(gH), Martin and Moyce %.2f (%+.1f %%, limit 15 %%)'
              % (vs, V_MM, 100 * (vs / V_MM - 1)))
        check(vs < 2.0, 'below the shallow-water (Ritter) front speed 2 sqrt(gH)')
    v = R.monitors(case, m).get('volume')
    if check(bool(v), 'the volume of water is monitored'):
        v0 = A * HC * 0.01
        check(abs(v['volume'][0] - v0) <= 1e-9 * v0, 'it starts at the column\'s volume %.6g m3 (%.6g)' % (v['volume'][0], v0))
        dv = max(abs(x - v['volume'][0]) for x in v['volume']) / v0
        check(dv <= 1e-5, 'and stays constant: largest change %.2g of itself (limit 1e-5)' % dv)
    return case, m, hist, v


def parallel(work, bashrc, tag, serial):
    print('== parallel, and going on from saved results (%s)' % tag)
    if serial is None:
        check(False, 'the serial dam break ran')
        return
    _, m1, hist1, v1 = serial
    case, m, L, dx = dam_case(work, bashrc, 'dambreak_par', 2)
    st, took = run(case, m, bashrc)
    if not check(st['state'] == 'FINISHED', 'the run on 2 processes finishes (%s, %.0f s)' % (st['text'][:120], took)):
        return
    check((case / 'processor1').is_dir() and 'Decomposing' in (case / 'log.decomposePar').read_text(errors='replace'),
          'it ran split in two (decomposePar after setFields)')
    hist = front_history(case, m, dx)
    v = R.monitors(case, m).get('volume')
    v0 = A * HC * 0.01
    if check(bool(v) and len(v['time']) > 2, 'its volume is monitored'):
        f1 = np.interp(v['time'], v1['time'], v1['volume'])
        dv = float(np.max(np.abs(np.array(v['volume']) - f1))) / v0
        check(abs(v['volume'][0] - v1['volume'][0]) <= 1e-12 * v0 and dv <= 1e-6,
              'the volume history as on one process: largest difference %.2g of the volume (limit 1e-6)' % dv)
    pairs = [(a[1], b[1]) for a, b in zip(hist1, hist) if abs(a[0] - b[0]) < 1e-9 and a[1] <= 0.85 * L]
    worst = max([abs(a - b) for a, b in pairs] + [0.0])
    check(len(pairs) >= 10 and worst <= dx, 'the front at %d saved times within one cell of the serial run (worst %.2f mm, cell %.2f mm)'
          % (len(pairs), 1e3 * worst, 1e3 * dx))
    # in two parts: stopped at 0.15 s, written again, continued
    case2, m2, L, dx = dam_case(work, bashrc, 'dambreak_parts', 1, end=0.15)
    st, _ = run(case2, m2, bashrc)
    stamp = (case2 / 'log.setFields').stat().st_mtime
    m2 = S.set_value(case2, m2, 'run.endTime', 0.3)
    S.write(case2, m2)
    st, _ = run(case2, m2, bashrc, fresh=False)
    if check(st['state'] == 'FINISHED', 'the run in two parts finishes (%s)' % st['text'][:120]):
        check((case2 / 'log.setFields').stat().st_mtime == stamp, 'setFields did not run again for the second part')
        # OpenFOAM's VoF solver does not continue bit for bit: the first step after a restart differs from the step an
        # uninterrupted run takes (also its own damBreakLaminar tutorial, OpenFOAM 14: Courant number mean 0.1406
        # against 0.1370 in that step, the phase fraction up to 0.19 apart 0.05 s later). The thin tip of the front
        # along the bed is the most sensitive measure of it (here a few cells ahead after a restart at 0.15 s); the
        # water as a whole is not: its centre within half a cell of the run in one go (chosen after the first
        # measurement, 1.1 mm; a reset or a lost field moves it by tens of mm), its volume to 1e-6.
        mesh = Mesh(str(case2))
        alpha = 'alpha.' + m2['physics']['phase1']
        tl = times(case2)[-1]
        a1, a2 = read_field(work / 'dambreak' / tl / alpha), read_field(case2 / tl / alpha)
        x = mesh.cCentre[:, 0]
        c1, c2 = float((a1 * x).sum() / a1.sum()), float((a2 * x).sum() / a2.sum())
        check(abs(c1 - c2) <= 0.5 * dx, 'at %s s the water\'s centre within half a cell of the run in one go (%.2f and %.2f mm)' % (tl, 1e3 * c2, 1e3 * c1))
        v2 = R.monitors(case2, m2).get('volume')
        check(bool(v2) and abs(v2['volume'][-1] - v1['volume'][-1]) <= 1e-6 * v0, 'and the volume of water as in one go')
        h1, h2 = dict(hist1), dict(front_history(case2, m2, dx))
        tf = max(t for t in h1 if h1[t] <= 0.85 * L)
        print('      (the tip of the front at %g s: %.1f mm after the restart, %.1f mm in one go)' % (tf, 1e3 * h2.get(tf, -1), 1e3 * h1[tf]))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--version', default='both', choices=['14', '13', 'both'])
    ap.add_argument('--only', default='hydrostatic,dambreak,parallel')
    ap.add_argument('--work', default=str(REPO / 'work' / 'solver_tests' / 'vof'))
    a = ap.parse_args()
    only = a.only.split(',')
    for v in (['14', '13'] if a.version == 'both' else [a.version]):
        bashrc = '/opt/openfoam%s/etc/bashrc' % v
        os.environ['MESHER_OPENFOAM_VERSION'] = v
        work = Path(a.work) / ('of' + v)
        work.mkdir(parents=True, exist_ok=True)
        tag = 'OpenFOAM %s' % v
        if 'hydrostatic' in only:
            hydrostatic(work, bashrc, tag)
        serial = None
        if 'dambreak' in only or 'parallel' in only:
            serial = dambreak(work, bashrc, tag)
        if 'parallel' in only:
            parallel(work, bashrc, tag, serial)
    print('%d failure%s' % (len(FAILED), '' if len(FAILED) == 1 else 's'))
    for f in FAILED:
        print('  ' + f)
    sys.exit(1 if FAILED else 0)


if __name__ == '__main__':
    main()
