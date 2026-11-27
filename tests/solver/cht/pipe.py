#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Conjugate heat transfer with flow: laminar pipe flow heated through its wall.

    tests/solver/cht/pipe.py [--build DIR] [--cores N] [--threads N] [--work DIR]

A pipe (D = 20 mm, L = 25 D) with a gas of constant properties (those of air, Pr = 0.71) at
Re = 100, and a wall 1 mm thick with a uniform heat flux on its outer surface. Once the flow and
the temperature profile are developed (well before 15 D here), the textbook result for a
uniform wall heat flux holds (Shah and London, Laminar Flow Forced Convection in Ducts, 1978;
any heat transfer text):

    Nu = q D / (k (Tw - Tb)) = 48/11 = 4.364,

and the bulk temperature rises along the pipe at dTb/dx = 4 q / (rho U D cp), q being the flux
at the inner surface (the outer one times ro/ri).

The pipe is meshed with the snapped mesher (boundary layers on the wall, in the fluid), the
wall is added with tools/solver/cht.py, the case is started the way the Solver tab starts it
(steady, in parallel) and the Nusselt number is measured at 15, 17.5 and 20 D, the bulk
temperature gradient between 15 and 20 D, and the heat balance over the whole pipe.

Some minutes on 16 cores. The OpenFOAM version is that of the mesher build."""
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
for d in ('tools/validation', 'tools/solver', 'tools/post'):
    sys.path.insert(0, str(REPO / d))
import geom  # noqa: E402

D, L, TW = 0.02, 0.5, 0.001                       # diameter, length, wall thickness
RHO, MU, CP, PR = 1.225, 1.81e-5, 1005.0, 0.71
RE = 100.0
U = RE * MU / (RHO * D)
K = MU * CP / PR
QO = 50.0                                         # heat flux on the outer surface, W/m2
QI = QO * (D / 2 + TW) / (D / 2)                  # at the inner surface
T0 = 300.0
STATIONS = (15 * D, 17.5 * D, 20 * D)
FAILED = []


def check(ok, what):
    print(('  ok    ' if ok else '  FAIL  ') + what, flush=True)
    if not ok:
        FAILED.append(what)
    return ok


def main():
    ap = argparse.ArgumentParser()
    default = REPO / 'build-of14' if (REPO / 'build-of14' / 'bin' / 'cartesianMesh').exists() else REPO / 'build'
    ap.add_argument('--build', type=Path, default=default)
    ap.add_argument('--cores', type=int, default=16)
    ap.add_argument('--threads', type=int, default=8)
    ap.add_argument('--cells', type=int, default=16, help='cells across the diameter')
    ap.add_argument('--work', type=Path, default=REPO / 'work' / 'solver_tests' / 'cht_pipe')
    args = ap.parse_args()
    args.build, args.work = args.build.resolve(), args.work.resolve()
    f = args.build / 'openfoam_bashrc'
    bashrc = f.read_text().strip() if f.exists() else '/opt/openfoam13/etc/bashrc'
    v = re.search(r'openfoam[-_]?(\d+)', bashrc, re.I)
    os.environ['MESHER_OPENFOAM_VERSION'] = v.group(1) if v else '13'
    print('OpenFOAM %s, mesher build %s' % (os.environ['MESHER_OPENFOAM_VERSION'], args.build))
    import setup as S
    import cht
    import run as R
    import fields as F

    shutil.rmtree(args.work, ignore_errors=True)
    fluid, case = args.work / 'fluid', args.work / 'case'
    (fluid / 'system').mkdir(parents=True)
    (fluid / 'constant').mkdir()
    x = np.linspace(0, L, 51)
    geom.write(geom.revolve(x, np.full_like(x, D / 2), 96), fluid / 'constant' / 'geometry.fms')
    head = 'FoamFile { version 2.0; format ascii; class dictionary; object %s; }\n'
    (fluid / 'system' / 'meshDict').write_text(head % 'meshDict' + 'surfaceFile "constant/geometry.fms";\nmaxCellSize %g;\n'
                                               'boundaryLayers\n{\n    patchBoundaryLayers\n    {\n'
                                               '        wall { nLayers 3; thicknessRatio 1.2; }\n    }\n}\n' % (D / args.cells))
    (fluid / 'system' / 'controlDict').write_text(head % 'controlDict' + 'application cartesianMesh; startFrom latestTime; startTime 0; '
                                                  'stopAt endTime; endTime 1; deltaT 1; writeControl timeStep; writeInterval 1;\n')
    (fluid / 'system' / 'fvSchemes').write_text(head % 'fvSchemes' + 'gradSchemes { default Gauss linear; } divSchemes { default none; } '
                                                'laplacianSchemes { default Gauss linear corrected; }\n'
                                                'interpolationSchemes { default linear; } snGradSchemes { default corrected; }\n')
    (fluid / 'system' / 'fvSolution').write_text(head % 'fvSolution')
    subprocess.run([str(REPO / 'tests' / 'tools' / 'run_mesher.sh'), str(fluid), str(args.build), str(args.threads), '20', '10'],
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, env=dict(os.environ, EXTENDED='0'))
    status = (fluid / 'STATUS').read_text().strip() if (fluid / 'STATUS').exists() else 'no STATUS'
    if not check(status.startswith('PASS'), 'the pipe is meshed (%s)' % status[:70]):
        return
    try:
        r = cht.add_solid(fluid, case, ['wall'], TW, layers=3, material='glass', bashrc=bashrc)
    except (cht.ChtError, S.SetupError) as e:
        check(False, 'the pipe wall is added (%s)' % e)
        return
    check(r['meshOK'] and r['conformal'], 'the pipe wall is added face to face: %d cells on %d wall faces' % (r['cells'], r['fluidFaces']))
    wall = r['coupled'][0]
    m = S.load(case)
    for path, value in [('physics.flow', 'compressible'), ('physics.fluid', 'air'), ('physics.densityLaw', 'constant'),
                        ('physics.time', 'steady'), ('physics.turbulence', 'laminar'),
                        ('boundaries.inlet.role', 'velocityInlet'), ('boundaries.inlet.speed', U), ('boundaries.inlet.T', T0),
                        ('boundaries.outlet.role', 'pressureOutlet'),
                        ('initial.T', T0), ('initial.U', [U, 0, 0]), ('solids.solid.T', T0),
                        ('solids.solid.boundaries.wall_top.thermal', 'flux'), ('solids.solid.boundaries.wall_top.q', QO),
                        ('numerics.residualTarget', 1e-7), ('run.iterations', 3000), ('run.writeEvery', 3000), ('run.cores', args.cores)]:
        try:
            m = S.set_value(case, m, path, value)
        except S.SetupError as e:
            if 'no setting' not in str(e):
                raise
    S.save(case, m)
    probs = [p['message'] for p in S.problems(case, m) if p['level'] == 'error']
    if not check(not probs, 'the setup is complete' + (': ' + '; '.join(probs)[:200] if probs else '')):
        return
    S.write(case, m)
    R.start(case, m, bashrc, fresh=True)
    t0 = time.time()
    while R.running(case) and time.time() - t0 < 3000:
        time.sleep(5)
    st = R.status(case)
    pr = R.progress(case)
    check(st.get('state') in ('FINISHED', 'CONVERGED'), 'the run ends (%s, %d iterations, %.0f s)' % (st.get('state'), pr['steps'], time.time() - t0))
    times = [t for t in R.time_dirs(case, parallel_too=False) if float(t) > 0]
    if not check(bool(times), 'results are saved'):
        return
    last = times[-1]

    import vtk
    from vtk.util.numpy_support import vtk_to_numpy
    d = F._data(str(case), last)

    def bulk(xs):
        """Bulk temperature at a station: the flow-weighted mean over the cross-section."""
        cut = vtk.vtkCutter()
        cut.SetInputData(d.grid)
        cut.SetCutFunction(F.plane_of([xs, 0, 0], [1, 0, 0]))
        cut.Update()
        c = cut.GetOutput()
        sizes = vtk.vtkCellSizeFilter()
        sizes.SetInputData(c)
        sizes.Update()
        o = sizes.GetOutput()
        area = vtk_to_numpy(o.GetCellData().GetArray('Area'))
        u = vtk_to_numpy(o.GetCellData().GetArray('U'))[:, 0]
        T = vtk_to_numpy(o.GetCellData().GetArray('T'))
        return float((area * u * T).sum() / (area * u).sum()), float((area * u).sum()), float(area.sum())

    def wall_T(xs, half):
        """Mean temperature of the fluid's side of the shared wall in a band about the station."""
        p = d.patches[wall]
        cc = vtk.vtkCellCenters()
        cc.SetInputData(p)
        cc.Update()
        xc = vtk_to_numpy(cc.GetOutput().GetPoints().GetData())[:, 0]
        sizes = vtk.vtkCellSizeFilter()
        sizes.SetInputData(p)
        sizes.Update()
        area = vtk_to_numpy(sizes.GetOutput().GetCellData().GetArray('Area'))
        T = vtk_to_numpy(p.GetCellData().GetArray('T'))
        sel = np.abs(xc - xs) < half
        return float((area[sel] * T[sel]).sum() / area[sel].sum())

    print('        exact: Nu = %.3f; inner heat flux %.1f W/m2, k = %.4f W/(m K), bulk speed %.4f m/s' % (48 / 11, QI, K, U))
    rows = []
    for xs in STATIONS:
        Tb, flow, area = bulk(xs)
        Tw = wall_T(xs, 1.5 * D / args.cells)
        nu = QI * D / (K * (Tw - Tb))
        rows.append((xs, Tb, Tw, nu))
        print('        x = %4.1f D: bulk %.2f K, wall %.2f K, Nu = %.3f (%+.1f %%)' % (xs / D, Tb, Tw, nu, 100 * (nu / (48 / 11) - 1)))
    worst = max(abs(nu / (48 / 11) - 1) for _, _, _, nu in rows)
    check(worst < 0.04, 'the Nusselt number at 15, 17.5 and 20 D is 4.364 within %.1f %%' % (100 * worst))
    slope = (rows[-1][1] - rows[0][1]) / (rows[-1][0] - rows[0][0])
    exact = 4 * QI / (RHO * U * D * CP)
    check(abs(slope / exact - 1) < 0.03, 'the bulk temperature rises at %.1f K/m (exact %.1f, %+.1f %%)' % (slope, exact, 100 * (slope / exact - 1)))
    mon = R.monitors(case, m)
    heat = mon['heat'].get(wall)
    if check(bool(heat), 'the monitor records the heat through the wall'):
        q_in = QO * math.pi * (D + 2 * TW) * L
        # the mesh's wall is a polygon of chords: its own outer area is what the flux acts on
        check(abs(heat['Q'][-1] / q_in - 1) < 0.03, 'heat into the fluid %.3f W against %.3f W put on the outer surface (%+.1f %%)'
              % (heat['Q'][-1], q_in, 100 * (heat['Q'][-1] / q_in - 1)))
    print('%d checks failed' % len(FAILED) if FAILED else 'all checks passed')


if __name__ == '__main__':
    main()
    sys.exit(1 if FAILED else 0)
