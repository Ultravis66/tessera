#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Thin wall layers round a blunt corner: the steady pressure-based solver must not diverge there.

    tests/solver/wall_layers_corner/run.py [--build DIR ...] [--out DIR] [--iterations N]

A NACA 0012 at 8 degrees with its standard blunt trailing edge (a flat base 0.25 % of the chord thick), meshed by
the 2D mesher (one thread) with wall-resolved layers on both sides and the base (20 asked, ratio 1.3, first cell at
most 1e-5 of a 1 m chord; made: 19 layers, first cell 9.8e-6, stack 4.8 mm), at Re 6 million with k-omega SST,
set up by the solver setup with its defaults and run on one core. Small: surface cells c/32, nose c/64, the domain
-4..6 x +-4 chords, 3 867 cells, about 10 s per build.

The layers of the sides and of the base meet at the base's two corners. A cell there is microns thick and millimetres
long, and its only neighbours along the wall are a cell of the same layer upstream and one round the corner in the
base's stack. Until 2026-11-26 the setup wrote least-squares gradients for every field of an incompressible flow,
the pressure included; the explicit non-orthogonal part of the pressure equation takes the pressure's cell gradient,
and least squares in those corner cells made it unstable: the continuity error passed 1 at iteration 39 here (48 245
cells and the full resolution of the validation variant a08_twod_res: iteration 45 to 70) and the run ended with a
floating-point exception. The pressure's gradient is Gauss linear (2026-11-27 to 29: cell-limited least squares,
which was taken out when it broke the forces of other cases).

Checks, per build: the mesh passes its check; the setup writes grad(p) Gauss linear (and least squares for U); the
run ends normally after its iterations; the continuity error ("sum local") stays below 0.1 in every iteration (it
starts at 0.07); the last pressure residual is below 1e-2; lift and drag are finite and positive. Exits 1 on a
failure.
"""
import argparse
import math
import os
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
ap = argparse.ArgumentParser()
ap.add_argument('--build', nargs='+', default=[str(REPO / 'build-of14')],
                help='mesher builds (each with its openfoam_bashrc: the OpenFOAM version it runs with)')
ap.add_argument('--out', default=str(REPO / 'work' / 'solver_tests' / 'wall_layers_corner'))
ap.add_argument('--iterations', type=int, default=300)
a = ap.parse_args()

FAILED = []


def check(ok, what):
    print(('  ok    ' if ok else '  FAIL  ') + what, flush=True)
    if not ok:
        FAILED.append(what)
    return ok


sys.path.insert(0, str(REPO / 'tools' / 'validation'))
import runner  # noqa: E402


def run(build):
    # the runner reads its build when imported: set it (and the OpenFOAM version the setup writes for) per build
    runner.BUILD = Path(build)
    bashrc = Path(build) / 'openfoam_bashrc'
    runner.BASHRC = bashrc.read_text().strip() if bashrc.exists() else '/opt/openfoam13/etc/bashrc'
    ver = re.search(r'openfoam[-_]?(\d+)', runner.BASHRC, re.I)
    os.environ['MESHER_OPENFOAM_VERSION'] = ver.group(1) if ver else '13'
    mod = runner.load_case('naca0012_sweep')
    m = mod.mesh2d(fine=False)
    for p in ('upper', 'lower'):
        m['localRefinement'][p]['cellSize'] = 1.0 / 32
    m['objectRefinements']['nose']['cellSize'] = 1.0 / 64
    m['objectRefinements']['wake']['cellSize'] = 0.05
    del m['objectRefinements']['slab']
    v = {'name': 'blunt_resolved', 'alpha': 8.0, 'twoD': True, 'blunt': True, 'X0': -4, 'X1': 6, 'H': 4,
         'mesh': m, 'solveMinutes': 5, 'meshMinutes': 5,
         'setup': dict(mod.TWOD_SETUP, **{'run.iterations': a.iterations, 'run.writeEvery': a.iterations,
                                         'run.steadyStop': False})}
    tag = Path(build).name
    r = runner.run_variant(mod, v, str(Path(a.out) / tag), 1, True)
    d = Path(a.out) / tag / 'naca0012_sweep' / 'blunt_resolved'
    print('%s: %s, %s cells, %s iterations, solver exit %s' % (tag, r.get('mesh'), r.get('cells'), r.get('steps'), r.get('solverExit')))
    check(str(r.get('mesh', '')).startswith('PASS'), '%s: the mesh passes its check' % tag)
    sch = (d / 'system' / 'fvSchemes').read_text() if (d / 'system' / 'fvSchemes').exists() else ''
    check(re.search(r'grad\(p\)\s+Gauss linear;', sch) is not None and re.search(r'limited\s+cellLimited leastSquares', sch) is not None,
          '%s: fvSchemes has grad(p) Gauss linear, the limited gradients (U, k, omega) least squares' % tag)
    log = (d / 'log.foamRun').read_text(errors='replace') if (d / 'log.foamRun').exists() else ''
    cont = [float(x) for x in re.findall(r'sum local = ([\deE.+-]+)', log)]
    check(r.get('solverExit') == 0 and r.get('steps') == a.iterations,
          '%s: the run ends normally after its %d iterations (exit %s, %s iterations)' % (tag, a.iterations, r.get('solverExit'), r.get('steps')))
    worst = max(cont) if cont else float('nan')
    first_over = next((i + 1 for i, c in enumerate(cont) if c > 0.1), None)
    check(len(cont) >= a.iterations and worst < 0.1,
          '%s: continuity error below 0.1 in every iteration (largest %.3g%s)' % (tag, worst, ', first over 0.1 at iteration %d' % first_over if first_over else ''))
    pres = [float(x) for x in re.findall(r'Solving for p, Initial residual = ([\deE.+-]+)', log)]
    check(bool(pres) and pres[-1] < 1e-2, '%s: last pressure residual %s (below 1e-2)' % (tag, pres[-1] if pres else None))
    res = r.get('results') or {}
    cl, cd = res.get('Cl'), res.get('Cd')
    check(cl is not None and cd is not None and math.isfinite(cl) and math.isfinite(cd) and cl > 0 and cd > 0,
          '%s: lift %s and drag %s finite and positive (a short run: not compared with the reference)' % (tag, cl, cd))


for b in a.build:
    run(b)
print('\n%d failed' % len(FAILED) + (': ' + '; '.join(FAILED) if FAILED else ''))
sys.exit(1 if FAILED else 0)
