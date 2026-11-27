#!/usr/bin/env python3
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
     throwaway mesh (the coarse layered variant's sizes, 4 threads) through the runner with the solver not run: periodic sides coupled,
     setup without errors, the files of densityFluid in a rotating frame, the last stage's back pressure and
     speed in the files, a record per back pressure with the station mass flow of the starting field against
     the annulus area. The case's geometry check (volume, flat patch areas, wall faces in a periodic plane) on
     the throwaway mesh. With ROTOR37_OLD_RUN=<an old run> also the old station numbers at its time 12000.
  8. Least-squares gradients (2026-11-26): the pressure's gradient is written Gauss linear (steady, transient,
     pseudo-time; automatic or chosen, with or without the limiter; compressible with least squares chosen), U and
     the turbulence keep least squares; with Gauss linear chosen, and compressible flow on automatic, no grad(p)
     entry is written (files as before). Least squares for p diverged in the wall-resolved layers round the blunt
     trailing edge of the 2D NACA 0012 (tests/solver/wall_layers_corner/run.py is the run). Uses the mesh of check 1.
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
        check('boundaries.cylinder.wallTreatment' in keys, 'the wall offers "Near-wall cells"')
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
        check('boundaries.cylinder.wallTreatment' not in keys, 'Spalart-Allmaras: no "Near-wall cells" choice')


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
        line = next((x['value'] for x in info if x.get('label') == 'From the mesh'), '')
        helptext = next((x.get('help', '') for x in info if x.get('path') == 'numerics.nonOrthCorrectors'), '')
        return f['system/fvSolution'], f['system/fvSchemes'], line, helptext

    def ncorr(fvs, algo='PIMPLE'):
        return entry(block(fvs, algo), 'nNonOrthogonalCorrectors')

    tr, st, ps = [('physics.time', 'transient')], [('physics.time', 'steady')], [('physics.time', 'pseudo')]
    fvs, sch, line, helptext = files_at(41, tr)
    check(ncorr(fvs) == '1', 'transient, mesh 41 degrees: %s corrector(s) (before 2026-11-26: 0)' % ncorr(fvs))
    check('1 corrector (a run marched in time gets at least one)' in line, 'the form says why: "%s"' % line)
    check('marched in time' in helptext, 'the field\'s help names the rule')
    check(entry(block(sch, 'laplacianSchemes'), 'default') == 'Gauss linear corrected', 'the Laplacian stays the mesh\'s choice (corrected)')
    fvs_s, sch_s, line, _ = files_at(41, st)
    check(ncorr(fvs_s, 'SIMPLE') == '0', 'steady, the same mesh: %s corrector(s), as before' % ncorr(fvs_s, 'SIMPLE'))
    check('0 correctors (none below 60 degrees in a steady run)' in line, 'the form: "%s"' % line)
    fvs, _, line, _ = files_at(41, ps)
    check(ncorr(fvs) == '1', 'pseudo-time marching, mesh 41 degrees: %s corrector(s) (one outer corrector per step; before: 0)' % ncorr(fvs))
    fvs, _, line, _ = files_at(41, tr + [('numerics.nonOrthCorrectors', 0)])
    check(ncorr(fvs) == '0' and '(as given)' in line, 'transient with the user\'s 0: %s, "%s"' % (ncorr(fvs), line))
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
    log = (d / 'log.createNonConformalCouples').read_text(errors='replace') if (d / 'log.createNonConformalCouples').exists() else ''
    cov = sliding.couple_coverage(log)
    types = {q['name']: q['type'] for q in SETUP.read_patches(d)}
    check(types.get('periodic_on_periodic_1') == 'nonConformalCyclic' and cov and min(c[1] for c in cov.values()) > 0.99,
          'periodic sides coupled, average coverage %s' % '/'.join('%.5f' % c[1] for c in cov.values()))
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


def gradient_checks(work):
    print('8. least-squares gradients: the pressure\'s stays Gauss linear')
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
    check(g.get('grad(p)') == 'Gauss linear', 'incompressible, automatic: grad(p) Gauss linear (before 2026-11-26: least squares, the default)')
    g = grads([('physics.turbulence', 'kOmegaSST')])
    check(g.get('grad(p)') == 'Gauss linear' and g.get('grad(k)') == '$limited' and g.get('grad(omega)') == '$limited',
          'k-omega SST: grad(p) Gauss linear, k and omega least squares, limited')
    for time in ('transient', 'pseudo'):
        g = grads([('physics.time', time)])
        check(g.get('grad(p)') == 'Gauss linear' and g.get('default') == 'leastSquares', '%s: grad(p) Gauss linear' % time)
    g = grads([('numerics.gradient', 'leastSquares'), ('numerics.gradientLimiter', 0)])
    check(g.get('grad(p)') == 'Gauss linear' and g.get('limited') == 'leastSquares', 'least squares chosen, no limiter: grad(p) Gauss linear')
    g = grads([('numerics.gradient', 'gaussLinear')])
    check('grad(p)' not in g and g.get('default') == 'Gauss linear', 'Gauss linear chosen: no grad(p) entry, as before')
    g = grads([('physics.flow', 'compressible')])
    check('grad(p)' not in g and g.get('default') == 'Gauss linear', 'compressible, automatic (Gauss linear): no grad(p) entry, as before')
    g = grads([('physics.flow', 'compressible'), ('numerics.gradient', 'leastSquares')])
    check(g.get('grad(p)') == 'Gauss linear', 'compressible with least squares chosen: grad(p) Gauss linear')
    model = SETUP.load(d)
    info = [x for s in SETUP.form(d, model)['sections'] if s['id'] == 'numerics' for x in s['fields']]
    helptext = next((x.get('help', '') for x in info if x.get('path') == 'numerics.gradient'), '')
    check('pressure gradient stays Gauss linear' in helptext, 'the gradient field\'s help says so')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--build', default=str(REPO / 'build-of14'))
    ap.add_argument('--work', default=str(REPO / 'work' / 'setup_checks'))
    ap.add_argument('--sections', default='1,2,3,4,5,6,7,8', help='which sections to run (numbers, comma-separated)')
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
                 ('7', lambda: rotor37_checks(runner, work)), ('8', lambda: gradient_checks(work))):
        if k in on:
            f()
    print('\n%d failed' % len(FAILED) + (': ' + '; '.join(FAILED) if FAILED else ''))
    sys.exit(1 if FAILED else 0)


if __name__ == '__main__':
    main()
