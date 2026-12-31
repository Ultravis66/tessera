#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Checks of validation case definitions and solver files that need no solver run (2026-11-25).

    tests/validation/setup_checks.py [--build DIR] [--work DIR] [--sections 1,2,...]

  1. cylinder_re40, 2D variants marched in time: the written fvSolution has one non-orthogonal corrector
     with its one outer corrector (without it a spurious pressure spot in the wall layers held Cd at 31),
     and the first time step is small. Meshes a small 2D case with the 2D mesher (one thread, a second).
     Arithmetic: Cd from a raw force of the failed run with the ribbon's reference area D x T = 1 m2 gives
     the reported 31, so the area was right and the force itself was wrong.
  2. nozzle_subsonic: the viscous estimate of the venturi with no-slip walls (quasi-1D core plus a turbulent
     momentum integral) and its bracket over the shape factor; the variants with no-slip walls carry no
     verdict (2026-11-26: status INFO with a reason, numbers against the inviscid flow and the estimate),
     the others are judged as before; the saved runs of 2026-11-24 against both references; the report's
     counts and tables on made-up saved results (a saved PASS or MISS of such a variant shown as INFO).
  3. Walls resolved to the wall (k-based turbulence models): 'wallTreatment' 'resolved' writes
     nutLowReWallFunction (eddy viscosity 0 at the wall, y+ from the wall shear); the default stays the
     k-based wall function; models without k keep the Spalding wall function and get no such choice.
  4. sajben_diffuser (2026-11-26): the geometry against the numbers the NPARC archive states, the measures on
     the measured data itself and on synthetic curves, the archive's own RANS results inside the tolerances,
     and every variant's solver setup without errors (each on a coarse throwaway mesh, one thread).
  5. Non-orthogonal correctors chosen from the mesh (2026-11-26): a run marched in time (transient,
     pseudo-time) gets at least one; steady runs keep 0 / 1 / 2 below 60 / to 75 / above 75 degrees; a
     number given is used as given; the density-based solver writes none; the form says why.
  6. dam_break (two fluids with a free surface, 2026-11-26): every variant meshed with the 2D mesher (one thread)
     and set up without errors; the solver files are those of incompressibleVoF; setFields (run here: it is a
     pre-processing tool) puts the column's volume of water into the mesh to within a cell row along its two
     inner sides; the reference and the tolerances as stated.
  7. rotor37 (2026-11-26): the measured speed line read from the NASA spreadsheet, the tolerances and their basis,
     the surface's checksum and the facts the case relies on (hub leading edge, sector, the swapped patch
     names); the runner's stages (boundary entries replaced in a field file, ASCII and binary, the internal field
     kept byte for byte); the periodic couple's dictionary; the speed-line comparison on made-up points; then a
     throwaway mesh (the coarse layered variant's sizes, 4 threads) through the runner with the solver not run.
     An incomplete periodic pair must stop before writing the solver files. With full coverage the test also
     checks the densityFluid setup, last stage's pressure and speed, and the starting mass flow. With
     ROTOR37_OLD_RUN=<an old run> also the old station numbers at its time 12000 on a fully covered mesh.
  8. Least-squares gradients (2026-11-26, 27): the pressure's gradient is written cell-limited least squares (steady, transient,
     pseudo-time; automatic or chosen, with or without the limiter; compressible with least squares chosen), U and
     the turbulence keep least squares; with Gauss linear chosen, and compressible flow on automatic, no grad(p)
     entry is written (files as before). Least squares for p diverged in the wall-resolved layers round the blunt
     trailing edge of the 2D NACA 0012 (tests/solver/wall_layers_corner/run.py is the run). Uses the mesh of check 1.
  9. lid_cavity (2026-11-26): the reference files against the checksums in SOURCES.txt; the two reproductions of
     Ghia's tables agree but for the one value the case names; the measures on the tables themselves give 0; the
     point the source flags is left out; Ghia against Erturk et al. inside half the tolerances; the vortex-centre
     measure on a made-up vortex; every variant meshed (one thread) and set up without errors, with the lid
     moving and the pressure pinned in one cell (a closed box).
 10. backward_step (2026-11-26): the TMR files against SOURCES.txt; the geometry read from the TMR's grid and map
     files; Re_H and the inflow turbulence; the measures on CFL3D's and the measured data themselves (0), on
     made-up Cf curves, CFL3D's reattachment against the TMR text and CFL3D SST against the measurements inside
     the tolerances; every variant meshed (one thread) and set up without errors, wall treatment as named.
 11. tmr_flat_plate (2026-11-26): the reference files against the checksums of their SOURCES.txt; the domain against
     the TMR's grid file; Re and the inflow turbulence against the page's numbers; the measures on the reference
     itself (zero difference); the tolerances and their basis recomputed from the TMR's files; every variant meshed
     (2D mesher, two threads) and set up without errors, with the TMR's inflow k and omega in the written files and
     the wall treatment each variant names.
 12. tmr_bump (2026-11-26): the same for the bump; the bump formula against the TMR grid's wall line.
 13. naca0012_sweep, the 2D study at 10 degrees (2026-11-26): the TMR data files against the checksums in their
     SOURCES.txt, the CFL3D SST cp integrated on the TMR section gives its file's lift, the SA grid-study split;
     the case's section (standard NACA 0012, base 0.252 % of the chord) and the TMR's (closes at x/c = 1,
     11.894 % thick); then every study variant meshed with the 2D mesher (one thread) and set up without errors,
     its domain as named, its velocity conditions (channel or free stream), stopped by the steady forces.
"""
import argparse
import importlib.util
import math
import os
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
FAILED = []


def check(ok, what):
    print(('  ok    ' if ok else '  FAIL  ') + what, flush=True)
    if not ok:
        FAILED.append(what)
    return ok


def load_case(name):
    sys.path.insert(0, str(REPO / 'tools' / 'validation'))
    spec = importlib.util.spec_from_file_location('vcase_' + name, REPO / 'tests' / 'validation' / 'cases' / (name + '.py'))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def block(text, name):
    """The body of a top-level dictionary of an OpenFOAM file."""
    m = re.search(r'^%s\s*\{(.*?)^\}' % name, text, re.S | re.M)
    return m.group(1) if m else ''


def entry(text, key):
    m = re.search(r'\b%s\s+([^;]+);' % key, text)
    return m.group(1).strip() if m else None


def patch_type(path, patch):
    t = Path(path).read_text()
    m = re.search(r'\b%s\s*\{[^}]*?\btype\s+([\w:]+);' % patch, t, re.S)
    return m.group(1) if m else None


def cylinder_checks(runner, work):
    print('1. cylinder_re40: 2D variants marched in time')
    cyl = load_case('cylinder_re40')
    D, U = cyl.D, cyl.U
    march = [v for v in cyl.VARIANTS if v.get('setup') is cyl.MARCH]
    check(len(march) == 3, '%d variants march in time (twod_d64, twod_d64_far, twod_d128_far)' % len(march))
    check(cyl.MARCH.get('numerics.nonOrthCorrectors', 0) >= 1 and cyl.MARCH['numerics.outerCorrectors'] == 1,
          'MARCH: one outer corrector with %s non-orthogonal corrector(s)' % cyl.MARCH.get('numerics.nonOrthCorrectors'))
    check(cyl.MARCH['run.deltaT'] <= 0.0005 * D / U, 'first step %.3g D/U (the runs of 2026-11-25 started at 0.002 D/U: Courant 1.6 on D/64, 7.2 on D/128)'
          % (cyl.MARCH['run.deltaT'] * U / D))
    # a small 2D case with the variant's own setup: the files the solver gets
    base = next(v for v in cyl.VARIANTS if v['name'] == 'twod_d64')
    v = dict(base, name='twod_small', X0=-5, X1=10, H=5, cores=1,
             mesh=dict(cyl.mesh2d(D / 16, 3), objectRefinements={}))
    res = runner.run_variant(cyl, v, str(work), 1, True)
    d = work / 'cylinder_re40' / 'twod_small'
    check(str(res.get('mesh', '')).startswith('PASS'), '2D mesh: %s' % str(res.get('mesh', ''))[:60])
    fvs = (d / 'system' / 'fvSolution').read_text() if (d / 'system' / 'fvSolution').exists() else ''
    pimple = block(fvs, 'PIMPLE')
    check(entry(pimple, 'nOuterCorrectors') == '1' and entry(pimple, 'nNonOrthogonalCorrectors') == '1',
          'fvSolution PIMPLE: nOuterCorrectors %s, nNonOrthogonalCorrectors %s' % (entry(pimple, 'nOuterCorrectors'), entry(pimple, 'nNonOrthogonalCorrectors')))
    cd = (d / 'system' / 'controlDict').read_text() if (d / 'system' / 'controlDict').exists() else ''
    dt = float(entry(cd, 'deltaT') or 'nan')
    check(abs(dt - cyl.MARCH['run.deltaT']) < 1e-9 * dt, 'controlDict deltaT %.4g s' % dt)
    # the reference area of the ribbon: its thickness is T, the setup's area D x T
    zs = cyl.geometry(dict(base))[0][:, 2]
    check(abs(zs.max() - zs.min() - cyl.T) < 1e-9, 'ribbon thickness %.3g m = T' % (zs.max() - zs.min()))
    check(cyl.BASE_SETUP['monitors.referenceArea'] == D * cyl.T == 1.0, 'reference area D x T = %g m2' % (D * cyl.T))
    # one line of the failed twod_d64 run's forces (pressure and viscous x components at t = 241928 s)
    fx = 6.35828971e-06 + 3.30415297e-07
    cd31 = fx / (0.5 * 1.225 * U ** 2 * D * cyl.T)
    check(abs(cd31 - 31.26) < 0.01, 'Cd from the raw force of twod_d64 with area 1 m2: %.2f (the run reported 30.8 averaged over its swinging end)' % cd31)


def nozzle_checks(runner, work):
    print('2. nozzle_subsonic: the variants with no-slip walls are shown without a verdict (2026-11-26)')
    import json
    import shutil
    nz = load_case('nozzle_subsonic')
    est = {H: nz.viscous_estimate(H) for H in (1.4, 1.6, 1.8)}
    md = {H: est[H][0] / nz.MDOT - 1 for H in est}
    check(-0.145 < md[1.6] < -0.115, 'viscous estimate, mass flow with H 1.6: %+.2f %% of the inviscid %.4f kg/s' % (100 * md[1.6], nz.MDOT))
    check(md[1.4] > md[1.6] > md[1.8], 'bracket: H 1.4 %+.1f %%, 1.8 %+.1f %%' % (100 * md[1.4], 100 * md[1.8]))
    check(0.007 < est[1.6][3] < 0.012, 'exit displacement thickness %.1f mm (from the saved fields: 8.9 and 9.5 mm)' % (1e3 * est[1.6][3]))
    ref = nz.VISCOUS_REFERENCE
    check(ref['expected'] is nz.EXPECTED_VISCOUS and abs(nz.MDOT_V - est[1.6][0]) < 1e-9
          and ref['bracket']['mass_flow'] == (est[1.4][0], est[1.8][0]),
          'second reference: the estimate with H 1.6, its bracket H 1.4 to 1.8 (%.3f to %.3f kg/s)' % ref['bracket']['mass_flow'])
    # which variants carry the mark: those with no-slip walls, each with a reason, compared first with the inviscid flow
    for v in nz.VARIANTS:
        noslip = v.get('setup', {}).get('boundaries.wall.motion', nz.BASE_SETUP['boundaries.wall.motion']) != 'slip'
        reason = runner.verdict_reason(v)
        check(noslip == bool(reason) and (v.get('secondReference') is ref) == noslip and 'expected' not in v,
              '%s: walls %s, %s' % (v['name'], 'no-slip' if noslip else 'slip',
                                    'no verdict ("%s"), also against the viscous estimate' % (reason or '')[:50] if reason else 'judged against the inviscid flow'))
    try:
        runner.verdict_reason({'name': 'x', 'verdict': False})
        check(False, 'a variant without a verdict and without a reason is refused')
    except ValueError:
        check(True, 'a variant without a verdict and without a reason is refused')
    # the saved runs of 2026-11-24 (mass flow, throat Mach, throat p/p0) and made-up numbers
    keys = ('mass_flow', 'throat_mach', 'throat_p_over_p0')
    saved = {'h010_bl': (7.2991691658, 0.30570200198434255, 0.9361772169994301),
             'h0075_bl': (7.242065087600001, 0.30267367239802306, 0.9374223388711024)}
    var = {v['name']: v for v in nz.VARIANTS}
    for name, vals in saved.items():
        j = runner.judge(nz, var[name], dict(zip(keys, vals)))
        inv = [c['error'] for c in j['comparison']]
        vis = [c['error'] for c in j['secondComparison']['rows']]
        check(j['status'] == 'INFO' and [c['quantity'] for c in j['comparison']] == list(keys)
              and all(c['expected'] == nz.EXPECTED[c['quantity']][0] for c in j['comparison']) and inv[0] < -0.13,
              '%s, saved numbers: INFO; against the inviscid flow %s' % (name, ', '.join('%+.1f %%' % (100 * e) for e in inv)))
        check(j['secondComparison']['label'] == 'viscous estimate' and abs(vis[0]) < 0.02 and abs(vis[2]) < 0.005
              and j['secondComparison']['bracket']['mass_flow'] == list(ref['bracket']['mass_flow']),
              '%s against the viscous estimate: %s (bracket kept with the result)' % (name, ', '.join('%+.2f %%' % (100 * e) for e in vis)))
    exact = {k: nz.EXPECTED[k][0] for k in keys}
    far = {k: 0.5 * nz.EXPECTED[k][0] for k in keys}
    check(runner.judge(nz, var['h010_bl'], exact)['status'] == 'INFO' and runner.judge(nz, var['h010_bl'], far)['status'] == 'INFO',
          'no-slip variant: INFO with the inviscid numbers exactly and with numbers half of them')
    check(runner.judge(nz, var['h010'], exact)['status'] == 'PASS' and runner.judge(nz, var['h010'], far)['status'] == 'MISS'
          and 'secondComparison' not in runner.judge(nz, var['h010'], exact),
          'slip variant: judged as before (PASS with the inviscid numbers, MISS with half of them), no second reference')
    check(runner.as_defined(nz, var['h010'], {'variant': 'h010', 'status': 'INFO', 'results': exact})['status'] == 'PASS'
          and runner.as_defined(nz, var['h010_cut'], {'variant': 'h010_cut', 'status': 'ERROR'})['status'] == 'ERROR'
          and runner.as_defined(nz, var['h010_bl'], {'variant': 'h010_bl', 'status': 'ERROR'})['status'] == 'ERROR',
          'report: a saved INFO of a variant judged now is judged from its numbers; an ERROR stays an ERROR')
    # the report on made-up saved results: statuses saved before the mark are shown as INFO, files untouched
    root = work / 'report_root'
    shutil.rmtree(root, ignore_errors=True)
    made = {'h020': ('MISS', far), 'h010': ('PASS', exact), 'h010_bl': ('PASS', exact), 'h0075_bl': ('MISS', dict(zip(keys, saved['h0075_bl']))),
            'h010_cut': ('ERROR', None)}
    for name, (status, res) in made.items():
        (root / 'nozzle_subsonic' / name).mkdir(parents=True)
        r = {'variant': name, 'status': status, 'note': ''}
        if res:
            r.update(results=res, comparison=runner.compare(nz, res))
        else:
            r['error'] = 'made up'
        (root / 'nozzle_subsonic' / name / 'result.json').write_text(json.dumps(r, default=float))   # as the runner writes it
    before = {n: (root / 'nozzle_subsonic' / n / 'result.json').read_text() for n in made}
    runner.summary(root)
    table = (root / 'RESULTS.md').read_text()
    row = next((l for l in table.splitlines() if 'nozzle_subsonic/README.md' in l), '')
    counts = [c.strip() for c in row.split('|')[2:7]]
    check('| Pass | Miss | Error | Info |' in table and counts == ['5', '1', '1', '1', '2'],
          'RESULTS.md counts variants, pass, miss, error, info: %s' % ' '.join(counts))
    check(table.count(nz.NO_VERDICT) == 2 and 'h010_bl:' not in row, 'RESULTS.md lists the two with their reason; the best result is a judged variant')
    readme = (root / 'nozzle_subsonic' / 'README.md').read_text()
    rows = {l.split('|')[1].strip(): l for l in readme.splitlines() if l.startswith('| ')}
    check(rows.get('h010_bl', '').split('|')[2].strip().startswith('INFO, no verdict: ' + nz.NO_VERDICT[:30]) and '✗' not in rows.get('h0075_bl', 'x')
          and '(-14.5%)' in rows.get('h0075_bl', '') and '(-1.6%)' in rows.get('h0075_bl against the viscous estimate', ''),
          'README: INFO with the reason, numbers against both references, no tolerance marks')
    check('H 1.4 to 1.8: 7.462 to 7.268' in rows.get('*viscous estimate*', '') and 'saved as MISS' in readme,
          'README: the estimate with its bracket; the saved status named')
    check(all((root / 'nozzle_subsonic' / n / 'result.json').read_text() == before[n] for n in made), 'the saved result files are not changed')


def wall_checks(work):
    print('3. resolved walls: the eddy-viscosity wall condition and the y+ it reports')
    import setup as SETUP
    d = work / 'cylinder_re40' / 'twod_small'
    if not (d / 'constant' / 'polyMesh' / 'owner').exists():
        check(False, 'no mesh from check 1')
        return
    model = SETUP.load(d)
    for path, value in (('physics.time', 'steady'), ('physics.turbulence', 'kOmegaSST')):
        model = SETUP.set_value(d, model, path, value)
    files = SETUP.generate(d, model)
    nut = files.get('0/nut', '')
    check(re.search(r'cylinder\s*\{[^}]*nutkWallFunction', nut) is not None, 'k-omega SST, default: cylinder nut nutkWallFunction')
    form = SETUP.form(d, model) if hasattr(SETUP, 'form') else None
    if form:
        keys = [f['path'] for b in form['boundaries'] if b['patch'] == 'cylinder' for f in b['fields']]
        check('boundaries.cylinder.wallTreatment' in keys, 'the wall offers "Near-wall treatment"')
    model = SETUP.set_value(d, model, 'boundaries.cylinder.wallTreatment', 'resolved')
    nut = SETUP.generate(d, model).get('0/nut', '')
    check(re.search(r'cylinder\s*\{[^}]*nutLowReWallFunction', nut) is not None, 'resolved: cylinder nut nutLowReWallFunction')
    om = SETUP.generate(d, model).get('0/omega', '')
    check(re.search(r'cylinder\s*\{[^}]*omegaWallFunction', om) is not None, 'resolved: omega keeps omegaWallFunction')
    model = SETUP.set_value(d, model, 'physics.turbulence', 'SpalartAllmaras')
    nut = SETUP.generate(d, model).get('0/nut', '')
    check(re.search(r'cylinder\s*\{[^}]*nutUSpaldingWallFunction', nut) is not None, 'Spalart-Allmaras: Spalding wall function (its y+ is from the shear already)')
    if form:
        keys = [f['path'] for b in SETUP.form(d, model)['boundaries'] if b['patch'] == 'cylinder' for f in b['fields']]
        check('boundaries.cylinder.wallTreatment' not in keys, 'Spalart-Allmaras: no "Near-wall treatment" choice')


def sajben_checks(runner, work):
    print('4. sajben_diffuser: geometry, measures, tolerances, variant setups')
    import numpy as np
    import setup as SETUP
    sj = load_case('sajben_diffuser')
    g = sj.geometry_checks()
    # the archive: inlet x/h* -4.04 (lower.pts: -6.99809 in), exit 8.65 (Study #5; data headers 8.649), throat
    # height 1.7322 in at x = 0, inlet and exit heights 1.4 and 1.5 throat heights (Study #2), flat bottom wall
    check(abs(g['x_inlet'] + 4.04) < 0.001 and abs(g['x_exit'] - 8.65) < 0.001, 'inlet x/h* %.4f, exit %.4f (archive: -4.04, 8.65)' % (g['x_inlet'], g['x_exit']))
    check(abs(g['h_min'] - 1.0) < 1e-4 and abs(g['x_h_min']) < 0.03 and abs(g['throat_m'] - 0.044) < 1e-4,
          'smallest height %.5f h* at x/h* %.3f, h* = %.2f mm (archive: 1.7322 in = 44 mm at x = 0)' % (g['h_min'], g['x_h_min'], 1e3 * g['throat_m']))
    check(abs(g['h_inlet'] - 1.4114) < 1e-3 and abs(g['h_exit'] - 1.5) < 1e-3,
          'inlet height %.4f h*, exit %.4f h* (archive: area ratios 1.4 and 1.5; upper.pts 2.44483 and 2.59830 in)' % (g['h_inlet'], g['h_exit']))
    check(g['bottom_flat'] == 0.0, 'bottom wall flat (lower.pts y = 0)')
    check(abs(sj.R_WEAK - 0.82) < 0.001 and abs(sj.R_STRONG - 0.72) < 0.001, 'R = %.4f and %.4f (16.05 and 14.10 over 19.58 psia)' % (sj.R_WEAK, sj.R_STRONG))
    for case in ('weak', 'strong'):
        data = sj.measured(case)
        for wall in ('bottom', 'top'):
            x, p = data[wall]
            xs = sj.shock_position(x, p)
            check(sj.rms_difference(x, p, x, p) == 0.0 and xs == sj.shock_position(x.copy(), p.copy()),
                  '%s %s: %d taps, measured shock at x/h* %.4f, RMS of the data against itself 0' % (case, wall, len(x), xs))
    x = np.linspace(-4.0, 8.6, 1261)
    p = 0.5 - 0.01 * x + 0.1 * (1 + np.tanh((x - 1.70) / 0.05))
    check(abs(sj.shock_position(x, p) - 1.70) <= 0.0051, 'synthetic step at 1.70: shock at %.4f' % sj.shock_position(x, p))
    xm, pm = sj.measured('weak')['bottom']
    check(abs(sj.rms_difference(xm, pm + 0.02, xm, pm) - 0.02) < 1e-12, 'data + 0.02: RMS 0.02')
    check(abs(sj.shock_position(xm + 0.3, pm) - sj.shock_position(xm, pm) - 0.3) < 1e-9, 'data moved 0.3 h* downstream: shock moves 0.3 h*')
    for (model, wall), (shift, rms) in sj.archive_rans().items():
        check(abs(shift) <= 0.25 and rms <= 0.03, 'archive RANS (WIND %s, weak) %s: shock %+.3f h*, RMS %.4f, inside 0.25 h* and 0.03' % (model, wall, shift, rms))
    for name, exp in (('weak', sj.EXPECTED), ('strong', sj.EXPECTED_STRONG)):
        ok = all(abs(exp[k][0] * exp[k][1] - 0.25) < 1e-12 for k in ('shock_x_bottom', 'shock_x_top')) and \
            all(exp[k][0] == 0.0 and exp[k][1] == 0.03 for k in ('p_rms_bottom', 'p_rms_top'))
        check(ok, '%s: shock within 0.25 h* of the measured position, RMS of p/p0 at most 0.03' % name)
    strong = [v['name'] for v in sj.VARIANTS if v.get('expected') is sj.EXPECTED_STRONG]
    check(strong == [v['name'] for v in sj.VARIANTS if v.get('setup', {}).get('boundaries.outlet.p') == sj.PB_STRONG],
          'compared with the strong-shock data: %s (exactly the variants at R = 0.72)' % ', '.join(strong))
    # each variant's own setup on a coarse throwaway mesh (6 mm cells, one thread): no setup errors
    for v in sj.VARIANTS:
        small = dict(v, name='setup_' + v['name'], t=0.012, mesh=dict(v['mesh'], maxCellSize=0.006,
                                                                      boundaryLayers=sj.wall_layers(5e-4, 1.3, 4)))
        res = runner.run_variant(sj, small, str(work), 1, True)
        d = work / 'sajben_diffuser' / small['name']
        errs = []
        if res.get('error') and 'saved no results' not in res['error']:
            errs.append(res['error'])
        elif (d / 'constant' / 'polyMesh' / 'owner').exists():
            errs += [p['message'] for p in SETUP.problems(d, SETUP.load(d)) if p['level'] == 'error']
        check(str(res.get('mesh', '')).startswith('PASS') and not errs, '%s: setup without errors%s' % (v['name'], ('; ' + '; '.join(errs)[:200]) if errs else ''))
def correctors_checks(work):
    print('5. non-orthogonal correctors chosen from the mesh: a run marched in time gets at least one')
    import shutil
    import setup as SETUP
    src = work / 'cylinder_re40' / 'twod_small'
    if not (src / 'constant' / 'polyMesh' / 'owner').exists():
        check(False, 'no mesh from check 1')
        return
    d = work / 'correctors'
    shutil.rmtree(d, ignore_errors=True)
    shutil.copytree(src, d, symlinks=True)

    def files_at(angle, changes):
        """The fvSolution, fvSchemes and the form's information line with a mesh of the given maximum
        non-orthogonality (a checkMesh log line is all the setup reads)."""
        (d / 'log.checkMesh').write_text('    Mesh non-orthogonality Max: %g average: 5\n' % angle)
        model = SETUP.load(d)
        for path, value in [('numerics.nonOrthCorrectors', -1)] + changes:
            model = SETUP.set_value(d, model, path, value)
        f = SETUP.generate(d, model)
        info = [x for s in SETUP.form(d, model)['sections'] if s['id'] == 'numerics' for x in s['fields']]
        line = next((x['value'] for x in info if x.get('label') == 'Automatic (mesh-based)'), '')
        helptext = next((x.get('help', '') for x in info if x.get('path') == 'numerics.nonOrthCorrectors'), '')
        return f['system/fvSolution'], f['system/fvSchemes'], line, helptext

    def ncorr(fvs, algo='PIMPLE'):
        return entry(block(fvs, algo), 'nNonOrthogonalCorrectors')

    tr, st, ps = [('physics.time', 'transient')], [('physics.time', 'steady')], [('physics.time', 'pseudo')]
    fvs, sch, line, helptext = files_at(41, tr)
    check(ncorr(fvs) == '1', 'transient, mesh 41 degrees: %s corrector(s) (before 2026-11-26: 0)' % ncorr(fvs))
    check('1 corrector (at least one for a time-marching run)' in line, 'the form says why: "%s"' % line)
    check('time-marching run' in helptext, 'the field\'s help names the rule')
    check(entry(block(sch, 'laplacianSchemes'), 'default') == 'Gauss linear corrected', 'the Laplacian stays the mesh\'s choice (corrected)')
    fvs_s, sch_s, line, _ = files_at(41, st)
    check(ncorr(fvs_s, 'SIMPLE') == '0', 'steady, the same mesh: %s corrector(s), as before' % ncorr(fvs_s, 'SIMPLE'))
    check('0 correctors (none below 60 degrees for a steady run)' in line, 'the form: "%s"' % line)
    fvs, _, line, _ = files_at(41, ps)
    check(ncorr(fvs) == '1', 'pseudo-time marching, mesh 41 degrees: %s corrector(s) (one outer corrector per step; before: 0)' % ncorr(fvs))
    fvs, _, line, _ = files_at(41, tr + [('numerics.nonOrthCorrectors', 0)])
    check(ncorr(fvs) == '0' and '(user-defined)' in line, 'transient with the user\'s 0: %s, "%s"' % (ncorr(fvs), line))
    fvs, _, _, _ = files_at(41, st + [('numerics.nonOrthCorrectors', 3)])
    check(ncorr(fvs, 'SIMPLE') == '3', 'steady with the user\'s 3: %s' % ncorr(fvs, 'SIMPLE'))
    fvs, _, line, _ = files_at(70, tr)
    check(ncorr(fvs) == '1' and '(one from 60 to 75 degrees)' in line, 'transient, mesh 70 degrees: %s as before, "%s"' % (ncorr(fvs), line))
    fvs, _, line, _ = files_at(80, tr)
    check(ncorr(fvs) == '2' and '(two above 75 degrees)' in line, 'transient, mesh 80 degrees: %s as before' % ncorr(fvs))
    fvs, _, _, _ = files_at(80, st)
    check(ncorr(fvs, 'SIMPLE') == '2', 'steady, mesh 80 degrees: %s as before' % ncorr(fvs, 'SIMPLE'))
    # the density-based solver has no pressure equation: no number written, whatever the choice
    sup = [('physics.flow', 'supersonic'), ('physics.inviscid', True)]
    for time in ('transient', 'steady'):
        a = files_at(41, sup + [('physics.time', time)])
        b = files_at(41, sup + [('physics.time', time), ('numerics.nonOrthCorrectors', 2)])
        check('nNonOrthogonalCorrectors' not in a[0] and a[:2] == b[:2] and '(' not in a[2].split(':', 1)[1].split(',')[0],
              'density-based, %s: no corrector written, the same files with 2 given, the form gives no reason ("%s")' % (time, a[2]))


def dam_break_checks(runner, work):
    print('6. dam_break: meshes, setups, the column placed')
    import numpy as np
    import setup as SETUP
    sys.path.insert(0, str(REPO / 'tools' / 'summary'))
    from layer_report import Mesh
    db = load_case('dam_break')
    check(db.EXPECTED['front_speed'] == (1.69, 0.15, 'sqrt(gH)') and db.EXPECTED['volume_change'][1] == 1e-5,
          'front speed 1.69 sqrt(gH) +-15 %, volume to 1e-5')
    check(abs(db.A - 2.25 * 0.0254) < 1e-6 and abs(db.H - 2 * db.A) < 1e-4, 'column a = 2.25 in = %.5f m, H = 2a (n^2 = 2)' % db.A)
    for v in db.VARIANTS:
        res = runner.run_variant(db, v, str(work), 1, True)
        d = work / 'dam_break' / v['name']
        errs = []
        if res.get('error') and 'saved no results' not in res['error']:
            errs.append(res['error'])
        model = SETUP.load(d) if (d / 'constant' / 'polyMesh' / 'owner').exists() else None
        if model:
            errs += [p['message'] for p in SETUP.problems(d, model) if p['level'] == 'error']
        check(str(res.get('mesh', '')).startswith('PASS') and not errs, '%s: mesh %s, setup without errors%s'
              % (v['name'], str(res.get('mesh', ''))[:70], ('; ' + '; '.join(errs)[:200]) if errs else ''))
        if not model:
            continue
        cd = (d / 'system' / 'controlDict').read_text()
        check(re.search(r'^solver\s+incompressibleVoF;', cd, re.M) is not None and (d / 'system' / 'setFieldsDict').exists()
              and (d / '0' / 'alpha.water').exists() and not (d / '0' / 'p').exists(), '%s: the files of incompressibleVoF' % v['name'])
        r = runner.subprocess.run(['bash', '-c', 'source "%s" >/dev/null 2>&1; cd "%s" && foamDictionary -entry writeFormat -set ascii system/controlDict > /dev/null '
                                   '&& setFields > log.setFields 2>&1' % (runner.BASHRC, d)])
        m = Mesh(str(d))
        t = (d / '0' / 'alpha.water').read_text()
        a = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\d+\s*\((.*?)\)\s*;', t, re.S)
        if check(r.returncode == 0 and a is not None, '%s: setFields runs' % v['name']):
            vol = float((np.array(a.group(1).split(), float) * m.cVol).sum())
            want, h = db.A * db.H * db.T, v['mesh']['maxCellSize']
            check(abs(vol - want) <= h * (db.A + db.H) * db.T, '%s: %d cells, the column %.4g m3 (%.4g, within a cell row along its two inner sides)'
                  % (v['name'], m.nCells, vol, want))


def rotor37_checks(runner, work):
    print('7. rotor37: reference data, stages, couple, speed-line comparison, a throwaway mesh through the runner')
    import hashlib
    import lzma
    import numpy as np
    import setup as SETUP
    import fields as FIELDS
    import sliding
    r7 = load_case('rotor37')
    rows = r7.measured_speedline()
    csv = [line.split(',') for line in (r7.DATA / 'speedline_100pct.csv').read_text().splitlines() if line and not line.startswith(('#', 'mass'))]
    check(len(rows) == 13 and all(abs(float(c[1]) - r[1]) == 0 and float(c[2]) == r[2] and float(c[4]) == r[4] for c, r in zip(csv, rows)),
          'measured speed line: 13 points from the spreadsheet, the same as speedline_100pct.csv')
    notes = {r[5]: r for r in rows if r[5]}
    check(set(notes) == {'choked', 'peak eff.', 'near stall'} and notes['choked'][1] == 46.032 and notes['peak eff.'][4] == 0.879,
          'choked 46.032 lbm/s (%.3f kg/s), peak efficiency 0.879 at %.3f kg/s, near stall %.3f kg/s' % (
              notes['choked'][0], notes['peak eff.'][0], notes['near stall'][0]))
    pr98, tr98, eta98 = r7.measured_at(0.98)
    check(abs(pr98 - 2.0844) < 1e-4 and abs(eta98 - 0.8788) < 1e-4 and r7.measured_at(0.90) is None,
          'measured at 98 %% of 20.93 kg/s: pressure ratio %.4f, efficiency %.4f; nothing below the near-stall point' % (pr98, eta98))
    e = r7.EXPECTED
    check(e['chokeMassFlow'] == (20.93, 0.015, 'kg/s') and e['PR98'][1] == 0.05 and abs(e['eta98'][0] * e['eta98'][1] - 0.03) < 1e-4,
          'tolerances: choking flow 1.5 %, pressure ratio 5 %, efficiency 3 points')
    dpr, dtr, deta = r7.uncertainty()
    check(dpr / 2.08 < 0.0015 and deta < 0.012 and 0.3 / 20.93 < 0.015,
          'measurement uncertainty inside the tolerances: pressure ratio %.4f, efficiency %.3f, mass flow 1.4 %%' % (dpr, deta))
    raw = lzma.open(r7.STL).read()
    check(hashlib.sha256(raw).hexdigest() == '4a46e0fa3373bea573e7959d78177c4222d90b285c804d0381be162b10046d8f',
          'the surface is the user\'s Rotor37_cfmesh_gap.stl byte for byte')
    S = r7.read_stl(r7.STL)
    blades = np.concatenate([S[k] for k in S if k.startswith('blade_') and k != 'blade_tip']).reshape(-1, 3)
    r = np.hypot(blades[:, 0], blades[:, 1])
    zle = blades[r < r.min() + 0.002, 2].min()
    th = {k: np.degrees(np.arctan2(S[k][:, :, 1], S[k][:, :, 0])) for k in ('periodic_1', 'periodic_2')}
    # (the old runs, and the case, put it at 0.5 mm; the surface's lowest blade point at the hub is 0.501 mm: the
    # stations are given to 0.1 mm)
    check(abs(zle - r7.Z_HUB_LE) < 1e-5 and abs(th['periodic_1'].mean() - 10) < 1e-3 and abs(th['periodic_2'].mean() + 10) < 1e-3,
          'hub leading edge at z = %.6f m (case: %.4f), periodic sides at %+.4f and %+.4f degrees' % (zle, r7.Z_HUB_LE, th['periodic_1'].mean(), th['periodic_2'].mean()))
    zin, zout = S['inlet'][:, :, 2].mean(), S['outlet'][:, :, 2].mean()
    check(abs(zout + 0.08) < 1e-9 and abs(zin - 0.13) < 1e-9 and r7.BASE_SETUP['boundaries.outlet.role'] == 'totalPressureInlet'
          and r7.BASE_SETUP['boundaries.inlet.role'] == 'pressureOutlet' and r7.BASE_SETUP['physics.rotationAxis'] == [0.0, 0.0, -1.0],
          'swapped names: the inflow (total pressure) on "outlet" at z = %.2f, the back pressure on "inlet" at z = %.2f; rotation about -z' % (zout, zin))
    # stages: a boundary entry replaced in a field file, ASCII and binary, nothing else touched
    head = 'FoamFile\n{\n    format      %s;\n    class       volScalarField;\n    object      p;\n}\ndimensions [1 -1 -2 0 0 0 0];\n'
    vals = np.array([1.0e5, 1.1e5, 1.2e5])
    for fmt in ('ascii', 'binary'):
        body = vals.tobytes() if fmt == 'binary' else ('\n'.join('%g' % x for x in vals)).encode()
        f = (head % fmt).encode() + b'internalField nonuniform List<scalar> 3(' + body + b');\nboundaryField\n{\n    inlet\n    {\n' \
            b'        type fixedValue;\n        value uniform 100000;\n    }\n    outlet\n    {\n        type totalPressure;\n        value nonuniform List<scalar> 2(' + \
            (vals[:2].tobytes() if fmt == 'binary' else b'1 2') + b');\n        p0 uniform 101325;\n    }\n}\n'
        new, done = FIELDS.replace_patch_entries(f, {'inlet': '    inlet\n    {\n        type            fixedValue;\n        value           uniform 128000;\n    }'})
        i = f.index(b'boundaryField')
        check(done == ['inlet'] and new[:i] == f[:i] and b'uniform 128000' in new and new.endswith(f[f.index(b'    outlet'):]),
              '%s field: the back pressure entry replaced, the internal field and the other entry kept byte for byte' % fmt)
    before = {'0/p': head % 'ascii' + 'internalField uniform 1;\nboundaryField\n{\n    inlet\n    {\n        type fixedValue;\n        value uniform 100000;\n    }\n    outlet\n    {\n        type zeroGradient;\n    }\n}\n'}
    after = {'0/p': before['0/p'].replace('100000', '120000'), 'system/x': 'x\n'}
    tmp = work / 'rotor37_restage'
    (tmp / '0').mkdir(parents=True, exist_ok=True)
    (tmp / '200').mkdir(exist_ok=True)
    (tmp / '200' / 'p').write_text(before['0/p'].replace('uniform 1;', 'uniform 7;'))
    changed = runner.restage(tmp, before, after)
    t = (tmp / '200' / 'p').read_text()
    check(changed == {'p': ['inlet']} and 'uniform 120000' in t and 'internalField uniform 7;' in t and (tmp / 'system' / 'x').exists(),
          'a stage: the changed entry put into the latest time (200), its internal field kept, the system files written')
    # the periodic couple
    dct = sliding.periodic_dict('periodic_1', 'periodic_2', 20.0, (0, 0, 2), (0, 0, 0))
    check('patches         (periodic_1 periodic_2);' in dct and 'rotationAxis    (0 0 1);' in dct and 'rotationAngle   20;' in dct
          and 'transform       rotational;' in dct, 'periodic couple dictionary: rotational, axis made unit, angle 20')
    cov = sliding.couple_coverage('    Source min/average/max coverage = 0/0.99964447/28.805541\n    Target min/average/max coverage = 0/0.99938175/3.6645732\n')
    check(cov == {'source': (0.0, 0.99964447, 28.805541), 'target': (0.0, 0.99938175, 3.6645732)}, 'coverage read from the log')
    # the speed-line comparison on made-up points: the measured line itself, scaled to another choking flow
    scale = 20.66 / 20.93
    recs = {}
    for k, (pb, m) in enumerate(zip((100e3, 104e3, 110e3, 116e3, 120e3, 124e3, 128e3), (20.93, 20.93, 20.83, 20.66, 20.52, 20.23, 19.9))):
        pr, tr, eta = r7.measured_at(m / 20.93) if m < 20.88 else (1.995, 1.2451, 0.890)
        recs['p%03d' % round(pb / 1e3)] = {'steady': True, 'setup': {'boundaries.inlet.p': pb},
                                           'results': {'massFlow': m * scale, 'imbalance': 0.001, 'PR': pr, 'TR': tr, 'eta': eta}}
    recs['p130'] = {'steady': False, 'setup': {'boundaries.inlet.p': 130e3}, 'results': {'massFlow': 18.0, 'imbalance': 0.2, 'PR': 2.3, 'TR': 1.3, 'eta': 0.8}}
    pts = r7.speedline(recs)
    a = r7.at_share(pts, 0.98)
    check(len(pts) == 7 and a is not None and abs(a[0] - pr98) < 2e-3 and abs(a[2] - eta98) < 2e-3,
          'made-up line (the measured one at a choking flow of 20.66 kg/s): at 98 %% of its own choking flow pressure ratio %.4f, '
          'efficiency %.4f (measured %.4f, %.4f); the unsettled point left out' % (a[0], a[2], pr98, eta98))
    check(r7.at_share(pts[:3], 0.98) is None, 'a line that does not reach 98 % of its choking flow gives no value (a miss, not a guess)')
    # a throwaway mesh through the runner, solver not run
    # (offset layers: the cut-cell meshes of 2026-11-26 put part of the periodic sides on the walls, which the case's
    # geometry check refuses before the setup)
    # (8 mm, the coarse variant's sizes: with 16 mm cells the layered mesh misses periodic_1's area by 0.7 %)
    v = dict(r7.VARIANTS[2], name='setup_layers', mesh=r7.mesh(0.008, True), cores=4)
    res = runner.run_variant(r7, v, str(work), 4, True)
    d = work / 'rotor37' / v['name']
    log = d / 'log.createNonConformalCouples'
    types = {q['name']: q['type'] for q in SETUP.read_patches(d)}
    cov = sliding.couple_coverage(log.read_text(errors='replace'), ('periodic_1', 'periodic_2')) if log.is_file() else {}
    if log.is_file():
        try:
            sliding.check_periodic_coverage(cov, 'periodic_1', 'periodic_2', 20.0, log.resolve(), False)
        except sliding.SlidingError as error:
            check(res.get('status') == 'ERROR' and res.get('error') == str(error)
                  and 'nonConformalCyclic' not in types.values() and not (d / 'constant/fvMesh').exists()
                  and not (d / '0/U').exists() and not (d / 'system/solverSetup.json').exists(),
                  'incomplete periodic pair rejected before solver setup (source and target coverage %s)' % cov)
            return
    errs = []
    if res.get('error') and 'saved no results' not in res['error']:
        errs.append(res['error'])
    model = SETUP.load(d) if (d / 'constant' / 'polyMesh' / 'owner').exists() else None
    if model:
        errs += [p['message'] for p in SETUP.problems(d, model) if p['level'] == 'error']
    check(str(res.get('mesh', '')).startswith('PASS') and not errs, 'throwaway mesh %s, setup without errors%s'
          % (str(res.get('mesh', ''))[:60], ('; ' + '; '.join(errs)[:300]) if errs else ''))
    if not model or not (d / '0' / 'U').exists():
        return
    g = r7.geometry_check(d, write=False)
    check(not g['problems'] and abs(g['volume'] / g['surfaceVolume'] - 1) < r7.VOLUME_LIMIT,
          'geometry check: volume %+.3f %%, periodic sides %+.3f / %+.3f %% of the surface\'s, no wall faces in their planes' % (
              100 * (g['volume'] / g['surfaceVolume'] - 1), *(100 * (g['areas'][k][0] / g['areas'][k][1] - 1) for k in ('periodic_1', 'periodic_2'))))
    check(types.get('periodic_on_periodic_1') == types.get('periodic_on_periodic_2') == 'nonConformalCyclic'
          and set(cov) == {'source', 'target'}
          and all(abs(x - 1) <= sliding.NCC_TOLERANCE for row in cov.values() for x in row),
          'periodic sides coupled, source and target coverage %s' % cov)
    U, p, T = ((d / '0' / f).read_text() for f in ('U', 'p', 'T'))
    check(patch_type(d / '0' / 'U', 'outlet') == 'totalConditionsInletVelocity' and patch_type(d / '0' / 'p', 'outlet') == 'totalPressure'
          and patch_type(d / '0' / 'T', 'outlet') == 'totalTemperature', 'inflow on "outlet": total-conditions velocity, total pressure, total temperature')
    check(patch_type(d / '0' / 'U', 'shroud') == 'MRFstationaryWall' and all(patch_type(d / '0' / 'U', w) == 'MRFnoSlip' for w in r7.BLADES)
          and patch_type(d / '0' / 'U', 'periodic_1') == 'MRFnoSlip' and patch_type(d / '0' / 'U', 'periodic_2') == 'MRFnoSlip',
          'casing MRFstationaryWall; hub, blades and the uncovered periodic faces turn with the frame (MRFnoSlip)')
    pin = re.search(r'\binlet\s*\{[^}]*\}', p[p.index('boundaryField'):]).group(0)
    check(patch_type(d / '0' / 'p', 'inlet') == 'fixedValue' and float(entry(pin, 'value').split()[1]) == 140000.0,
          'back pressure on "inlet": the last stage\'s 140 kPa is in the field file the run would continue from')
    mrf = (d / 'constant' / 'MRFProperties').read_text()
    check(abs(float(entry(mrf, 'omega')) - 17188.7 * math.pi / 30) < 1e-6 and entry(mrf, 'axis') == '(0.0 0.0 -1.0)',
          'the last stage\'s speed in MRFProperties: omega %s rad/s about -z' % entry(mrf, 'omega'))
    cd, sch, sol = ((d / 'system' / f).read_text() for f in ('controlDict', 'fvSchemes', 'fvSolution'))
    check(re.search(r'^solver\s+densityFluid;', cd, re.M) is not None and all(lib in cd for lib in ('libdensityFluid.so', 'libshockFluidMRF.so', 'librotatingFrameWork.so')),
          'densityFluid with the total-conditions inlet and the stationary wall loaded')
    check(entry(sch, 'fluxScheme') == 'HLLC' and entry(sch, 'reconstruction') == 'Venkatakrishnan' and entry(sol, 'implicit') == 'yes'
          and (entry(sol, 'cflStart'), entry(sol, 'cflMin'), entry(sol, 'cflMax')) == ('2.0', '1.0', '20.0') and entry(sol, 'rDeltaTSmoothingCoeff') == '0.5',
          'HLLC, Venkatakrishnan, implicit with the automatic Courant number 2 / 1 / 20, rDeltaTSmoothingCoeff 0.5')
    recs = res.get('records') or {}
    want = ['p%03d' % round(x / 1e3) for x in r7.BACK_PRESSURES]
    rho = r7.P0 / (287.0 * r7.T0)
    hub = S['hub'].reshape(-1, 3)
    cas = S['shroud'].reshape(-1, 3)

    def radius(P, z):
        k = np.abs(P[:, 2] - z) < 0.003
        return np.hypot(P[k, 0], P[k, 1]).mean()
    area = math.pi * (radius(cas, r7.Z_STATION_1) ** 2 - radius(hub, r7.Z_STATION_1) ** 2)
    m_ref = rho * 150.0 * area
    check(sorted(recs) == sorted(want) and all(recs[k]['setup'].get('boundaries.inlet.p') == x for k, x in zip(want, r7.BACK_PRESSURES)),
          'a record per back pressure (%d), each with its stage\'s settings' % len(recs))
    st = r7.stations(d, '0')
    check(abs(st['massFlow'] / m_ref - 1) < 0.01 and abs(st['PR'] - 1) < 1e-12 and abs(st['TR'] - 1) < 1e-12,
          'stations on the starting field (150 m/s everywhere): station 1 %.3f kg/s against %.3f through the annulus there; ratios 1'
          % (st['massFlow'], m_ref))
    old = os.environ.get('ROTOR37_OLD_RUN')
    if old and (Path(old) / '12000' / 'p').exists():
        st = r7.stations(old, '12000')
        check(abs(st['massFlow'] - 20.423) < 5e-4 and abs(st['PR'] - 2.1795) < 5e-5 and abs(st['TR'] - 1.2996) < 5e-5 and abs(st['eta'] - 0.8321) < 5e-5,
              'old run, time 12000: %.3f kg/s, pressure ratio %.4f, temperature ratio %.4f, efficiency %.4f (old script: 20.423, 2.1795, 1.2996, 0.8321)'
              % (st['massFlow'], st['PR'], st['TR'], st['eta']))
    else:
        print('  skip  the old run\'s station numbers (ROTOR37_OLD_RUN not given)')


def sources_match(folder):
    """Every file named in a data folder's SOURCES.txt sha256 list is there with that checksum: [(file, ok)]."""
    import hashlib
    text = (folder / 'SOURCES.txt').read_text()
    rows = re.findall(r'^\s+([0-9a-f]{64})\s+(\S+)\s*$', text.split('sha256:')[-1], re.M)
    return [(name, (folder / name).exists() and hashlib.sha256((folder / name).read_bytes()).hexdigest() == h) for h, name in rows]


def variant_setups(runner, mod, work, variants):
    """Each variant meshed (as defined, one thread) and set up with the solver not run: [(name, mesh status, errors)]."""
    import setup as SETUP
    out = []
    for v in variants:
        res = runner.run_variant(mod, v, str(work), 1, True)
        d = work / mod.__name__.replace('vcase_', '') / v['name']
        errs = []
        if res.get('error') and 'saved no results' not in res['error']:
            errs.append(res['error'])
        elif (d / 'constant' / 'polyMesh' / 'owner').exists():
            errs += [p['message'] for p in SETUP.problems(d, SETUP.load(d)) if p['level'] == 'error']
        out.append((v['name'], str(res.get('mesh', '')), errs, d))
    return out


def lid_cavity_checks(runner, work):
    print('9. lid_cavity: Ghia\'s tables, the measures on them, tolerances, variant meshes and setups')
    import numpy as np
    lc = load_case('lid_cavity')
    files = sources_match(lc.DATA)
    check(len(files) == 4 and all(ok for _, ok in files), 'reference files present with their checksums: %s'
          % ', '.join('%s %s' % (n, 'ok' if ok else 'MISSING OR CHANGED') for n, ok in files))
    diff = lc.reproductions_agree()
    check(diff == [('v', 1000, 0.9063, -0.515, -0.5155)],
          'the two reproductions of Ghia\'s tables differ only at Table II, Re 1000, x 0.9063 (-0.51500 / -0.51550): %s' % diff)
    for re_ in (100, 400, 1000):
        for line in ('u', 'v'):
            x, v = lc.graded_points(re_, line)
            xa, va = lc.ghia(re_)[line]
            check(lc.differences(xa, va, x, v) == (0.0, 0.0) and len(xa) == 17,
                  'Re %d, %s: the measures applied to the table itself give 0 (%d points graded of 17)' % (re_, line, len(x)))
    check(len(lc.graded_points(400, 'v')[0]) == 14 and any('0.9063,-0.23827' in s for s in lc.flagged_notes()),
          'Re 400, v at x 0.9063 left out: the source says "%s"' % '; '.join(lc.flagged_notes()))
    xa, va = lc.ghia(100)['u']
    check(abs(lc.differences(xa, va + 0.01, xa[1:-1], va[1:-1])[0] - 0.01) < 1e-12, 'table + 0.01: RMS 0.01')
    n, rms, mx = lc.published_difference()
    check(n == 9 and rms < lc.TOL_RMS / 2 and mx < lc.TOL_MAX / 2,
          'Ghia against Erturk et al. at Re 1000: %d points, RMS %.4f, largest %.4f (tolerances %.2f and %.2f)' % (n, rms, mx, lc.TOL_RMS, lc.TOL_MAX))
    g = np.linspace(0, 1, 201)
    X, Y = np.meshgrid(g, g)
    u = np.gradient(-np.exp(-((X - 0.6) ** 2 + (Y - 0.7) ** 2) / 0.02), g, axis=0)
    xv, yv, _ = lc.vortex_centre(g, g, u)
    check(abs(xv - 0.6) < 2e-3 and abs(yv - 0.7) < 2e-3, 'vortex centre of a made-up vortex at (0.6, 0.7): (%.4f, %.4f)' % (xv, yv))
    check(all(lc.EXPECTED[k] == (0.0, lc.TOL_RMS if 'rms' in k else lc.TOL_MAX, 'U') for k in ('u_rms', 'u_max', 'v_rms', 'v_max')),
          'tolerances: RMS 0.01 U, largest 0.02 U on both centrelines')
    for name, mesh, errs, d in variant_setups(runner, lc, work, lc.VARIANTS):
        ok = mesh.startswith('PASS') and not errs
        if ok:
            fvs = (d / 'system' / 'fvSolution').read_text()
            u0 = (d / '0' / 'U').read_text()
            ok = 'pRefCell' in fvs and re.search(r'lid\s*\{\s*type\s+fixedValue;\s*value\s+uniform\s+\(1(\.0)? 0(\.0)? 0(\.0)?\)', u0) is not None
        check(ok, '%s: mesh %s, setup without errors, lid moving at (1 0 0), pressure pinned%s'
              % (name, mesh[:60], ('; ' + '; '.join(errs)[:200]) if errs else ''))


def backward_step_checks(runner, work):
    print('10. backward_step: TMR files, geometry from its grid, the measures on its data, tolerances, variant meshes and setups')
    import numpy as np
    bs = load_case('backward_step')
    files = sources_match(bs.DATA)
    check(len(files) == 12 and all(ok for _, ok in files), 'reference files present with their checksums (%d): %s'
          % (len(files), ', '.join(n for n, ok in files if not ok) or 'all match'))
    g = bs.geometry_checks()
    check((g['x_in'], g['x_out'], g['y_top'], g['y_bottom'], g['upstream_floor'], g['upstream_floor_max'], g['x_symmetry_end'], g['step_x'])
          == (bs.X_IN, bs.X_OUT, bs.Y_TOP, 0.0, 1.0, 1.0, bs.X_SYM, 0.0),
          'TMR grid: inflow x %g, outflow %g, top wall %g, floor 1 upstream and 0 behind the step at x %g, symmetry to x %s'
          % (g['x_in'], g['x_out'], g['y_top'], g['step_x'], g['x_symmetry_end']))
    check(abs(bs.U_IN * bs.H / bs.NU - 36000) < 1e-6, 'Re_H = %.0f' % (bs.U_IN * bs.H / bs.NU))
    k = 1.5 * (bs.U_IN * bs.TU) ** 2
    nut = 0.09 ** 0.25 * bs.L_MIX * np.sqrt(k)
    check(abs(nut / bs.NU - 0.009) < 1e-9, 'inflow: intensity 0.061 %%, mixing length %.3g m gives nut/nu %.4f (TMR: 0.009)' % (bs.L_MIX, nut / bs.NU))
    m = bs.measured()
    for model in ('sst', 'sa'):
        c = bs.cfl3d(model)
        check(bs.rms_at(*c['cf'], m['cf'][0], np.interp(m['cf'][0], *c['cf'])) == 0.0 and bs.rms_at(*c['cp'], m['cp'][0], np.interp(m['cp'][0], *c['cp'])) == 0.0,
              'CFL3D %s against itself: RMS Cf and Cp 0' % model.upper())
    check(bs.rms_at(m['cf'][0], m['cf'][1], m['cf'][0], m['cf'][1]) == 0.0 and abs(bs.reattachment(m['cf'][0], m['cf'][1]) - 6.28) < 0.01,
          'measured Cf against itself 0; its own zero crossing at %.2f H (interpolated between taps 5.88 and 7.09; the oil-flow value 6.26)'
          % bs.reattachment(m['cf'][0], m['cf'][1]))
    xs = np.linspace(0, 20, 2001)
    check(abs(bs.reattachment(xs, np.tanh(xs - 6.3) * (xs > 0.5) - 0.2 * (xs < 0.5)) - 6.3) < 1e-6, 'made-up Cf crossing at 6.3: found at 6.3')
    xs2 = np.linspace(0, 20, 2001)
    cf2 = np.where(xs2 < 1.2, 0.001, np.tanh(xs2 - 6.3))
    check(abs(bs.reattachment(xs2, cf2) - 6.3) < 1e-6, 'with a corner eddy at the step\'s foot (positive Cf before 1.2): the last crossing, 6.3')
    sst, sa = bs.cfl3d_against_measurements('sst'), bs.cfl3d_against_measurements('sa')
    check(abs(sst['reattach_x'] - 6.54) < 0.01 and abs(sa['reattach_x'] - 6.07) < 0.01,
          'CFL3D reattachment: SST %.3f, SA %.3f (TMR text: near 6.50 and 6.1)' % (sst['reattach_x'], sa['reattach_x']))
    check(sst['cf_rms_exp'] <= 2.5e-4 and sst['cp_rms_exp'] <= 0.02,
          'CFL3D SST against the measurements: RMS Cf %.2e, Cp %.4f: inside the tolerances 2.5e-4 and 0.02' % (sst['cf_rms_exp'], sst['cp_rms_exp']))
    e = bs.EXPECTED
    check(abs(e['reattach_x'][0] * e['reattach_x'][1] - 0.35) < 1e-12 and e['cf_rms'] == (0.0, 2.5e-4, '-') and e['cp_rms'] == (0.0, 0.02, '-'),
          'tolerances: reattachment 0.35 H, RMS Cf 2.5e-4, RMS Cp 0.02 against CFL3D SST')
    check([v['name'] for v in bs.VARIANTS if v.get('expected') is bs.EXPECTED_SA] ==
          [v['name'] for v in bs.VARIANTS if v.get('setup', {}).get('physics.turbulence') == 'SpalartAllmaras'],
          'the Spalart-Allmaras variants (and only they) are graded against CFL3D SA')
    check(bs.BASE_SETUP.get('initial.potentialFlow') is True,
          'every variant starts from potential flow (from the uniform stream the wall-resolved coarse mesh fell into a spurious circulation)')
    for name, mesh, errs, d in variant_setups(runner, bs, work, bs.VARIANTS):
        ok = mesh.startswith('PASS') and not errs
        if ok:
            nut = (d / '0' / 'nut').read_text()
            resolved = 'res_' in name and 'sa' not in name
            ok = ('nutLowReWallFunction' in nut) == resolved
        check(ok, '%s: mesh %s, setup without errors, wall treatment as named%s' % (name, mesh[:60], ('; ' + '; '.join(errs)[:200]) if errs else ''))


def gradient_checks(work):
    print('8. least-squares gradients: the pressure\'s is cell-limited')
    import shutil
    import setup as SETUP
    src = work / 'cylinder_re40' / 'twod_small'
    if not (src / 'constant' / 'polyMesh' / 'owner').exists():
        check(False, 'no mesh from check 1')
        return
    d = work / 'gradients'
    shutil.rmtree(d, ignore_errors=True)
    shutil.copytree(src, d, symlinks=True)

    def grads(changes):
        model = SETUP.load(d)
        for path, value in [('physics.time', 'steady')] + changes:
            model = SETUP.set_value(d, model, path, value)
        g = block(SETUP.generate(d, model)['system/fvSchemes'], 'gradSchemes')
        return {k: v.strip() for k, v in re.findall(r'^\s*(\S+)\s+([^;]+);', g, re.M)}

    g = grads([])
    check(g.get('default') == 'leastSquares' and g.get('limited') == 'cellLimited leastSquares 1' and g.get('grad(U)') == '$limited',
          'incompressible, automatic: least squares, U limited (%s)' % g)
    check(g.get('grad(p)') == 'Gauss linear', 'incompressible, automatic: grad(p) Gauss linear (2026-11-27 to 29: cell-limited least squares, which broke the cylinder, the propeller and the laminar airfoil)')
    g = grads([('physics.turbulence', 'kOmegaSST')])
    check(g.get('grad(p)') == 'Gauss linear' and g.get('grad(k)') == '$limited' and g.get('grad(omega)') == '$limited',
          'k-omega SST: grad(p) Gauss linear, k and omega least squares, limited')
    for time in ('transient', 'pseudo'):
        g = grads([('physics.time', time)])
        check(g.get('grad(p)') == 'Gauss linear' and g.get('default') == 'leastSquares', '%s: grad(p) Gauss linear' % time)
    try:
        grads([('numerics.pressureGradient', 'leastSquaresLimited')])
        check(False, 'the limited pressure gradient cannot be set through the form')
    except SETUP.SetupError:
        check(True, 'the limited pressure gradient cannot be set through the form')
    g = grads([('numerics.gradient', 'gaussLinear')])
    check('grad(p)' not in g and g.get('default') == 'Gauss linear', 'Gauss linear chosen: no grad(p) entry, as before')
    g = grads([('physics.flow', 'compressible')])
    check('grad(p)' not in g and g.get('default') == 'Gauss linear', 'compressible, automatic (Gauss linear): no grad(p) entry, as before')
    g = grads([('physics.flow', 'compressible'), ('numerics.gradient', 'leastSquares')])
    check(g.get('grad(p)') == 'Gauss linear', 'compressible with least squares chosen: grad(p) Gauss linear')
    # a far field by speed and angle of attack: the velocity vector and the force directions follow
    model = SETUP.load(d)
    ff = None
    for q in SETUP.read_patches(d):
        try:
            model = SETUP.set_value(d, model, 'boundaries.%s.role' % q['name'], 'farField')
            ff = q['name']
            break
        except SETUP.SetupError:
            continue
    if check(ff is not None, 'a patch can be made a far field'):
        for path, value in (('given', 'angle'), ('speed', 50.0), ('alpha', 10.0)):
            model = SETUP.set_value(d, model, 'boundaries.%s.%s' % (ff, path), value)
        v, dr, li = model['boundaries'][ff]['velocity'], model['monitors']['dragDirection'], model['monitors']['liftDirection']
        check(abs(v[0] - 49.2404) < 1e-3 and abs(v[1] - 8.6824) < 1e-3 and v[2] == 0, 'speed 50 at 10 degrees: velocity %s' % [round(x, 4) for x in v])
        check(abs(dr[0] - 0.9848) < 1e-3 and abs(dr[1] - 0.1736) < 1e-3 and abs(li[0] + 0.1736) < 1e-3 and abs(li[1] - 0.9848) < 1e-3,
              'drag along the stream, lift across it: %s %s' % ([round(x, 4) for x in dr], [round(x, 4) for x in li]))
        u = SETUP.generate(d, model)['0/U']
        check('freestreamVelocity' in u and '49.24' in u and '8.68' in u, 'the velocity file carries the turned free stream')
        model = SETUP.set_value(d, model, 'boundaries.%s.alphaPlane' % ff, 'xz')
        v = model['boundaries'][ff]['velocity']
        check(v[1] == 0 and abs(v[2] - 8.6824) < 1e-3, 'in the x-z plane: %s' % [round(x, 4) for x in v])
        model = SETUP.set_value(d, model, 'boundaries.%s.forcesFollow' % ff, 'no')
        model = SETUP.set_value(d, model, 'boundaries.%s.alpha' % ff, 4.0)
        check(abs(model['monitors']['dragDirection'][2] - 0.1736) < 1e-3 and abs(model['boundaries'][ff]['velocity'][2] - 3.4878) < 1e-3,
              'with "follow" off the force directions stay and the velocity still turns')
    model = SETUP.load(d)
    info = [x for s in SETUP.form(d, model)['sections'] if s['id'] == 'numerics' for x in s['fields']]
    helptext = next((x.get('help', '') for x in info if x.get('path') == 'numerics.gradient'), '')
    check('always Gauss linear' in helptext, 'the gradient field\'s help says the pressure gradient is always Gauss linear')
    check(not any(x.get('path') == 'numerics.pressureGradient' for x in info), 'the limited pressure gradient is no field of the form')


def sources_checks(data):
    """Every file SOURCES.txt lists with a sha256 is present and has that checksum."""
    import hashlib
    rows = re.findall(r'^\s+([0-9a-f]{64})\s+(\S+)\s*$', (data / 'SOURCES.txt').read_text(), re.M)
    bad = [n for h, n in rows if not (data / n).exists() or hashlib.sha256((data / n).read_bytes()).hexdigest() != h]
    check(len(rows) > 0 and not bad, '%s: %d reference files present with the checksums of SOURCES.txt%s'
          % (data.name, len(rows), ('; differ or missing: ' + ', '.join(bad)) if bad else ''))


def tmr_variant_checks(runner, mod, work, wall):
    """Each variant meshed (2D mesher, two threads) and set up without errors (solver not run); the TMR's inflow
    turbulence in the written files; the wall treatment as the variant says."""
    import setup as SETUP
    for v in mod.VARIANTS:
        res = runner.run_variant(mod, v, str(work), 2, True)
        d = work / mod.__name__.replace('vcase_', '') / v['name']
        errs = []
        if res.get('error') and 'saved no results' not in res['error']:
            errs.append(res['error'])
        model = SETUP.load(d) if (d / 'constant' / 'polyMesh' / 'owner').exists() else None
        if model:
            errs += [p['message'] for p in SETUP.problems(d, model) if p['level'] == 'error']
        check(str(res.get('mesh', '')).startswith('PASS') and not errs, '%s: mesh %s, setup without errors%s'
              % (v['name'], str(res.get('mesh', ''))[:60], ('; ' + '; '.join(errs)[:200]) if errs else ''))
        if not model:
            continue
        k_in = block((d / '0' / 'k').read_text(), 'boundaryField')
        om = block((d / '0' / 'omega').read_text(), 'boundaryField')
        I = float(re.search(r'inlet\s*\{[^}]*intensity\s+([^;]+);', k_in).group(1))
        L = float(re.search(r'inlet\s*\{[^}]*mixingLength\s+([^;]+);', om).group(1))
        k = 1.5 * (mod.U * I) ** 2
        omega = math.sqrt(k) / (0.09 ** 0.25 * L)
        check(abs(k / mod.K_IN - 1) < 1e-6 and abs(omega / mod.OMEGA_IN - 1) < 1e-6,
              '%s: inflow k %.4g m2/s2 (9e-9 a^2), omega %.4g 1/s (1e-6 a^2/nu): eddy viscosity %.4f of the molecular one'
              % (v['name'], k, omega, k / omega / mod.NU))
        nut = block((d / '0' / 'nut').read_text(), 'boundaryField')
        want = 'nutLowReWallFunction' if v.get('setup', {}).get('boundaries.%s.wallTreatment' % wall) == 'resolved' else 'nutkWallFunction'
        check(re.search(r'\b%s\s*\{[^}]*%s' % (wall, want), nut) is not None, '%s: wall %s' % (v['name'], want))


def tmr_flat_plate_checks(runner, work):
    print('11. tmr_flat_plate: reference files, geometry, measures, tolerances, variant setups')
    import numpy as np
    fp = load_case('tmr_flat_plate')
    sources_checks(fp.DATA)
    g = fp.geometry_checks()
    check(g['x_inlet'] == -0.33333 and g['x_outlet'] == 2.0 and g['top'] == 1.0 and g['plate_start'] == 0.0 and fp.X_IN == g['x_inlet'],
          'TMR grid: run-in from x = %g, plate 0 to %g, top %g (the case\'s domain)' % (g['x_inlet'], g['x_outlet'], g['top']))
    check(abs(g['Re_x1'] - 5e6) < 1 and abs(g['k_over_U2_Re'] - 1.125) < 1e-9 and abs(g['omega_L_over_U'] - 125) < 1e-9,
          'Re_x 5 million at x = 1; inflow k = %.4g U^2/Re_L, omega = %.4g U/L (page: 1.125 and 125)' % (g['k_over_U2_Re'], g['omega_L_over_U']))
    check(abs(g['Tu'] - 0.00039) < 0.000005 and abs(g['nut_ratio'] - 0.009) < 1e-12, 'inflow intensity %.4f %%, eddy viscosity %.4f of the molecular one (page: 0.039 %%, 0.009)' % (100 * g['Tu'], g['nut_ratio']))
    xr, cr = fp.reference_cf()
    check(abs(fp.at(xr, cr, fp.X_CF) / fp.CF_REF - 1) < 1e-4, 'the Cf curve at x = 0.97: %.6g; the convergence file\'s finest CFL3D value %.6g' % (fp.at(xr, cr, fp.X_CF), fp.CF_REF))
    yr, ur = fp.reference_uplus()
    check(fp.rms_relative(xr, cr, xr, cr, fp.CF_WINDOW) == 0.0 and fp.uplus_rms(yr, ur, fp.UPLUS_WINDOW_RES) == 0.0
          and fp.uplus_rms(yr, ur, fp.UPLUS_WINDOW_WF) == 0.0, 'the measures on the reference itself: Cf RMS 0, u+ RMS 0 (both y+ windows)')
    check(abs(fp.rms_relative(xr, cr * 1.02, xr, cr, fp.CF_WINDOW) - 0.02) < 1e-12, 'reference + 2 %: Cf RMS 0.02')
    # the tolerances' basis, from the files
    cv, inc = fp.convergence(), fp.convergence('cf_incomp_results_sstv.dat')
    off = [z[0, 3] / fp.CF_REF - 1 for z in inc.values()]
    g3 = [cv[c][2, 3] / cv[c][0, 3] - 1 for c in ('CFL3D', 'FUN3D')]
    c2c = fp.rms_relative(*fp.reference_cf('FUN3D'), xr, cr, fp.CF_WINDOW)
    dB = math.log(9.8 * 30.0) / 0.41 - float(np.interp(np.log10(30.0), np.log10(yr), ur))
    wf = 2 * dB / math.sqrt(2 / fp.CF_REF)
    check(0.006 < min(off) and max(off) < 0.012 and -0.013 < min(g3) and max(g3) < -0.009 and c2c < 0.002 and 0.09 < wf < 0.10,
          'basis: incompressible +%.2f..+%.2f %%, third grid %.2f / %.2f %%, CFL3D-FUN3D RMS %.2f %%, wall-function shift at y+ 30 %.1f %%'
          % (100 * min(off), 100 * max(off), 100 * g3[0], 100 * g3[1], 100 * c2c, 100 * wf))
    e, w = fp.EXPECTED, fp.EXPECTED_WF
    check(e['Cf_x097'] == (fp.CF_REF, 0.03, '-') and e['Cf_rms'][1] == 0.03 and e['uplus_rms_x097'][1] == 0.02
          and w['Cf_x097'][1] == 0.12 and w['Cf_rms'][1] == 0.12 and w['uplus_rms_x097'][1] == 0.06,
          'tolerances: resolved Cf 3 %, RMS 3 %, u+ 2 %; wall functions 12 %, 12 %, 6 %')
    check(all(('expected' in v) == ('wallTreatment' not in str(v.get('setup', {}))) for v in fp.VARIANTS),
          'the wall-function variants (and only they) carry the wider tolerances')
    tmr_variant_checks(runner, fp, work, 'plate')


def tmr_bump_checks(runner, work):
    print('12. tmr_bump: reference files, geometry, measures, tolerances, variant setups')
    import numpy as np
    bp = load_case('tmr_bump')
    sources_checks(bp.DATA)
    g = bp.geometry_checks()
    check(g['x_inlet'] == bp.X_IN == -25.0 and g['x_outlet'] == bp.X_OUT == 26.5 and g['top'] == bp.H == 5.0,
          'TMR grid: inflow x = %g, outflow %g, top %g (the case\'s domain)' % (g['x_inlet'], g['x_outlet'], g['top']))
    check(g['grid_wall_vs_formula'] < 2e-7 and abs(g['bump_height'] - 0.05) < 1e-12 and abs(g['x_bump_top'] - 0.75) < 1e-4,
          'the bump formula against the TMR grid\'s wall: %.2g; height %.4f at x = %.4f' % (g['grid_wall_vs_formula'], g['bump_height'], g['x_bump_top']))
    check(abs(g['Tu'] - 0.00039) < 0.000005 and abs(g['nut_ratio'] - 0.009) < 1e-12 and abs(bp.U * 1.0 / bp.NU - 3e6) < 1,
          'Re 3 million per m, inflow %.4f %%, eddy viscosity ratio %.4f' % (100 * g['Tu'], g['nut_ratio']))
    pts = np.array(bp.wall_points(0.002))
    check(abs(pts[:, 1].max() - 0.05) < 1e-9 and pts[0, 0] == 0.0 and pts[-1, 0] == 1.5 and np.all(np.diff(pts[:, 0]) > 0),
          'the ribbon\'s wall: 0 to 1.5, top 0.05')
    for s in bp.STATIONS:
        xr, cr = bp.reference('cf')
        check(abs(np.interp(s, xr, cr) / bp.CF_REF[s] - 1) < 0.005, 'x = %.4f: the Cf curve %.5g, the convergence file %.5g' % (s, np.interp(s, xr, cr), bp.CF_REF[s]))
    xr, cr = bp.reference('cf')
    xq, cq = bp.reference('cp')
    check(bp.FP.rms_relative(xr, cr, xr, cr, bp.CF_WINDOW) == 0.0, 'Cf RMS of the reference against itself 0')
    z = bp.FP.zones(bp.DATA / 'cp_bump_sst2003.dat')['CFL3D']
    check(abs(z[0, 1]) < 0.002 and abs(z[-1, 1]) < 0.001 and abs(bp.CP_REF[0.75] + 0.66987) < 1e-5,
          'Cp against the free stream: %.5f at the inflow, %.5f at the outflow; %.5f at x = 0.75' % (z[0, 1], z[-1, 1], bp.CP_REF[0.75]))
    cv = bp.convergence()
    g3 = [cv['%s sst-2003, x=%s' % (c, s)][3, 3] / cv['CFL3D sst-2003, x=%s' % s][0, 3] - 1 for c in ('CFL3D', 'FUN3D') for s in bp.STATIONS]
    f = bp.reference('cf', code='FUN3D')
    c2c = bp.FP.rms_relative(*f, xr, cr, bp.CF_WINDOW)
    check(max(abs(v) for v in g3) < 0.05 and c2c < 0.01 and abs(bp.PG - 1.0206) < 1e-4,
          'basis: third-grid Cf errors %s %%, CFL3D-FUN3D RMS %.2f %%, Prandtl-Glauert %.4f'
          % (' '.join('%+.1f' % (100 * v) for v in g3), 100 * c2c, bp.PG))
    e, w = bp.EXPECTED, bp.EXPECTED_WF
    check(all(e['Cf_x%.4f' % s][1] == 0.06 and w['Cf_x%.4f' % s][1] == 0.15 for s in bp.STATIONS) and e['Cf_rms'][1] == 0.07
          and w['Cf_rms'][1] == 0.16 and e['Cp_x0.7500'][1] == w['Cp_x0.7500'][1] == 0.05 and e['Cp_rms'] == w['Cp_rms'] == (0.0, 0.01, 'Cp'),
          'tolerances: Cf 6 % (wall functions 15 %), Cf RMS 7 % (16 %), Cp at 0.75 5 %, Cp RMS 0.01')
    tmr_variant_checks(runner, bp, work, 'bump')
def naca_checks(runner, work):
    print('13. naca0012_sweep, the 2D study variants (2026-11-26): the TMR data, the sections, every variant meshed and set up')
    import hashlib
    import numpy as np
    import setup as SETUP
    sys.path.insert(0, str(REPO / 'tools' / 'validation'))
    import geom
    import naca0012_surface as NS
    data = REPO / 'tests' / 'validation' / 'data' / 'naca0012'
    src = (data / 'SOURCES.txt').read_text()
    for f in sorted(data.glob('*.dat')):
        h = hashlib.sha256(f.read_bytes()).hexdigest()
        check(h in src, '%s: sha256 as SOURCES.txt states' % f.name)
    ref = NS.reference(10)
    L, D = NS.ref_pressure_forces(ref['cp_upper'], ref['cp_lower'], 10)
    check(abs(L / 1.0778 - 1) < 0.003 and 0.0055 < D < 0.0068,
          'CFL3D SST cp at 10 degrees integrated on the TMR section: Cl %.4f (its file: 1.0778), Cd_p %.5f (Cd 0.01236 less a friction of about 0.0062)' % (L, D))
    check(len(ref['cf_upper']) == 255 and ref['cf_upper'][:, 0].max() > 0.99 and 'gregory_upper' in ref and 'ladson' in ref,
          'cf (upper side, %d points), Gregory and Ladson cp at 10 degrees read' % len(ref['cf_upper']))
    fam = NS.tecplot_zones(data / 'cfl3d_results_sa_withN.dat')['CFL3D, Family II, SA model, 10 deg']
    check(abs(fam[0, 4] - 0.0060119) < 1e-6 and abs(fam[0, 5] - 0.0062008) < 1e-6,
          'SA family II, finest grid: CDp %.6f, CDv %.6f (the split the case quotes, point vortex on)' % (fam[0, 4], fam[0, 5]))
    # the sections: the case's (standard NACA, blunt) and the TMR's (scaled, sharp)
    pts, le = geom.naca4(0.12, 160, 1.0, 0.0, True)
    te = pts[0, 1] - pts[-1, 1]
    check(abs(te - 0.6 * 2 * (0.2969 - 0.1260 - 0.3516 + 0.2843 - 0.1015)) < 1e-12 and abs(te - 0.00252) < 1e-5,
          'case section: blunt base %.5f chord thick at x/c = 1 (standard NACA 0012, its chord 1 is the reference length)' % te)
    check(abs(pts[:, 0].min()) < 1e-12 and abs(pts[:, 0].max() - 1) < 1e-12 and abs(2 * pts[:, 1].max() - 0.12) < 2e-4,
          'case section: x from 0 to 1, thickness %.4f' % (2 * pts[:, 1].max()))
    x = np.linspace(0, 1, 200001)
    check(abs(NS.tmr_y(1.0)) < 1e-8 and abs(2 * NS.tmr_y(x).max() - 0.11894) < 5e-5 and abs(NS.SCALE - 1.008930411365) < 1e-12,
          'TMR section: closes at x/c = 1 (y %.1e), thickness %.5f (TMR: approximately 0.11894), the NACA formula on 0..%.6f' % (NS.tmr_y(1.0), 2 * NS.tmr_y(x).max(), NS.SCALE))
    # every 2D study variant: meshed (one thread), set up without errors, the domain and the far-field conditions as named
    nc = load_case('naca0012_sweep')
    # A display stride of two would hide half of this native alternating load.
    force_case = work / 'naca_force_history'
    force_file = force_case / 'postProcessing/forces/0/forces.dat'
    force_file.parent.mkdir(parents=True, exist_ok=True)
    force_file.write_text(''.join(f'{step} ({2 + step % 2} 0 0) (0 0 0)\n' for step in range(3000)))
    force_model = SETUP.defaults(force_case)
    force_model['physics']['rho'] = 2
    force_model['initial']['referenceSpeed'] = 2
    force_model['monitors'].update(referenceArea=0.5, dragDirection=[1, 0, 0])
    force_ctx = runner.Ctx(force_case, force_model, '0')
    check(len(force_ctx.monitor()['forces']['time']) == 3000, 'numerical validation retains all 3000 native force records')
    check(abs(nc.post(force_ctx)['Cd'] - 1.25) < 1e-12, 'NACA final-window drag includes both alternating load levels')
    for v in [v for v in nc.VARIANTS if v['name'] in {s['name'] for s in nc.STUDY}]:
        res = runner.run_variant(nc, v, str(work), 1, True)
        d = work / 'naca0012_sweep' / v['name']
        errs = [res['error']] if res.get('error') and 'saved no results' not in res['error'] else []
        model = SETUP.load(d) if (d / 'constant' / 'polyMesh' / 'owner').exists() else None
        if model:
            errs += [q['message'] for q in SETUP.problems(d, model) if q['level'] == 'error']
        if not check(str(res.get('mesh', '')).startswith('PASS') and not errs, '%s: mesh %s, setup without errors%s'
                     % (v['name'], str(res.get('mesh', ''))[:40], ('; ' + '; '.join(errs)[:200]) if errs else '')):
            continue
        b = re.search(r'bounding box\s*\(([^)]*)\)\s*\(([^)]*)\)', (d / 'log.checkMesh').read_text())
        lo, hi = [list(map(float, g.split())) for g in b.groups()]
        check(abs(lo[0] - v['X0']) < 1e-6 and abs(hi[0] - v['X1']) < 1e-6 and abs(lo[1] + v['H']) < 1e-6 and abs(hi[1] - v['H']) < 1e-6,
              '%s: domain x %g..%g, y +-%g chords' % (v['name'], lo[0], hi[0], hi[1]))
        files = SETUP.generate(d, model)
        ff = v.get('setup', {}).get('boundaries.top.role') == 'farField'
        want = {'inlet': 'freestreamVelocity' if ff else 'surfaceNormalFixedValue', 'outlet': 'freestreamVelocity' if ff else 'inletOutlet',
                'top': 'freestreamVelocity' if ff else 'symmetry', 'bottom': 'freestreamVelocity' if ff else 'symmetry'}
        got = {q: entry(re.search(r'\b%s\s*\{[^}]*\}' % q, files['0/U']).group(0), 'type') for q in want}
        check(got == want, '%s: velocity conditions %s' % (v['name'], got))
        check(abs(float(model['numerics']['residualTarget']) - 1e-9) < 1e-15 and model['run'].get('steadyStop', True),
              '%s: stopped by the steady forces, not by the residuals (target 1e-9)' % v['name'])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--build', default=str(REPO / 'build-of14'))
    ap.add_argument('--work', default=str(REPO / 'work' / 'setup_checks'))
    ap.add_argument('--sections', default='1,2,3,4,5,6,7,8,9,10,11,12,13', help='which sections to run (numbers, comma-separated)')
    a = ap.parse_args()
    on = set(a.sections.split(','))
    os.environ['VALIDATION_BUILD'] = a.build
    work = Path(a.work)
    work.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(REPO / 'tools' / 'validation'))
    import runner
    # write the case and its solver files, but do not solve
    runner.sh = lambda cmd, cwd, log, timeout, **kw: (Path(log).write_text('not solved (setup_checks)\n') and 0) if 'foamRun' in cmd else 0
    for k, f in (('1', lambda: cylinder_checks(runner, work)), ('2', lambda: nozzle_checks(runner, work)), ('3', lambda: wall_checks(work)),
                 ('4', lambda: sajben_checks(runner, work)), ('5', lambda: correctors_checks(work)), ('6', lambda: dam_break_checks(runner, work)),
                 ('7', lambda: rotor37_checks(runner, work)), ('8', lambda: gradient_checks(work)),
                 ('9', lambda: lid_cavity_checks(runner, work)), ('10', lambda: backward_step_checks(runner, work)),
                 ('11', lambda: tmr_flat_plate_checks(runner, work)), ('12', lambda: tmr_bump_checks(runner, work)),
                 ('13', lambda: naca_checks(runner, work))):
        if k in on:
            f()
    print('\n%d failed' % len(FAILED) + (': ' + '; '.join(FAILED) if FAILED else ''))
    sys.exit(1 if FAILED else 0)


if __name__ == '__main__':
    main()
