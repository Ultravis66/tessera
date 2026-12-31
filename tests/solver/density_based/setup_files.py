#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Files-only test of the setup's options for the density-based solver: the face flux (numerics.densityFlux) and
the stepping (numerics.densityStepping with cflStart, cflMin, cflMax): what tools/solver/setup.py writes for
central, ausm, hllc and roe, explicit and implicit, stationary and in a rotating frame, for OpenFOAM 13 and 14. No
solver runs; blockMesh makes a small box mesh (OpenFOAM 14's, or 13's where 14 is missing).

    tests/solver/density_based/setup_files.py [--out DIR]

Checks: central writes the same files as a model without the option (today's files: shockFluid or
shockFluidMRF, Kurganov, no library for a stationary case); ausm, hllc and roe write the solver densityFluid, its
library line, their flux and (ausm) the reference Mach number, and two stages per step; problems() reports the
missing library; the option is not offered where the density-based solver is not used.
Stepping: explicit writes the same files as a model without the option; implicit writes densityFluid (also for
the central flux), its library, PIMPLE implicit yes with cflStart/cflMin/cflMax and maxCo = cflMin, one stage per
step, and the Venkatakrishnan reconstruction with its gradient (not for the first-order accuracy); problems()
checks min <= target <= max, min > 0 and the library; the three numbers are shown only for implicit, the choice
only for a steady density-based run. Open boundaries (numerics.densityOpenBoundaries): see open_boundaries().
Exits 1 on a failure.
"""
import argparse, copy, os, re, shutil, subprocess, sys, tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / 'tools' / 'solver'))
import setup as S

FAIL = []


def check(cond, what):
    print('  %-4s %s' % ('ok' if cond else 'FAIL', what))
    if not cond:
        FAIL.append(what)


def make_mesh(case):
    rc = next((r for r in ('/opt/openfoam14/etc/bashrc', '/opt/openfoam13/etc/bashrc') if Path(r).exists()), None)
    if rc is None:
        sys.exit('no OpenFOAM found for blockMesh')
    (case / 'system').mkdir(parents=True, exist_ok=True)
    (case / 'system' / 'controlDict').write_text(
        'FoamFile { format ascii; class dictionary; object controlDict; }\napplication blockMesh;\nstartTime 0;\nendTime 1;\ndeltaT 1;\nwriteControl timeStep;\nwriteInterval 1;\n')
    (case / 'system' / 'blockMeshDict').write_text("""FoamFile { format ascii; class dictionary; object blockMeshDict; }
convertToMeters 1;
vertices ((-1 -1 -1) (1 -1 -1) (1 1 -1) (-1 1 -1) (-1 -1 1) (1 -1 1) (1 1 1) (-1 1 1));
blocks (hex (0 1 2 3 4 5 6 7) (4 4 4) simpleGrading (1 1 1));
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }
);
""")
    r = subprocess.run(['bash', '-c', 'source %s >/dev/null 2>&1; cd "%s" && blockMesh > log.blockMesh 2>&1' % (rc, case)])
    if r.returncode != 0:
        sys.exit('blockMesh failed: %s' % (case / 'log.blockMesh'))


def fresh(case):
    """The defaults: a write saves the model in the case, which load() would otherwise return."""
    (case / S.SETUP_FILE).unlink(missing_ok=True)
    return S.load(case)


def files(case, model):
    for f in ('controlDict', 'fvSchemes', 'fvSolution'):
        (case / 'system' / f).unlink(missing_ok=True)
    S.write(case, model)
    return {f: (case / 'system' / f).read_text() for f in ('controlDict', 'fvSchemes', 'fvSolution')}


def body(text):
    """A file without its banner (which names the writer and its version)."""
    return text[text.find('FoamFile'):] if 'FoamFile' in text else text


def patch_entry(case, field, patch):
    """The boundary entry of a patch in the written 0/<field> as text."""
    txt = (case / '0' / field).read_text()
    m = re.search(r'\n\s*%s\s*\{(.*?)\n\s*\}' % patch, txt, re.S)
    return m.group(1) if m else ''


def open_boundaries(case, ofv):
    """numerics.densityOpenBoundaries: characteristic (a choice; the default is fixed) writes densityFluid's condition
    'characteristic' on p and U of pressure outlets, velocity inlets and total-pressure inlets, with the value each
    role imposes, the relaxation length (the box: 2 m) and sigma 1 (0.1 at a velocity inlet); fixed, the central flux (shockFluid) and a
    rotating frame write the usual conditions; the form shows the choice for densityFluid only."""
    tag = 'OF%s open boundaries' % ofv
    sub = [('physics.flow', 'supersonic'), ('physics.inviscid', True), ('numerics.densityFlux', 'hllc'),
           ('boundaries.inlet.role', 'totalPressureInlet'), ('boundaries.inlet.p0', 120000.0), ('boundaries.inlet.T0', 320.0),
           ('boundaries.outlet.role', 'pressureOutlet'), ('boundaries.outlet.p', 100000.0), ('boundaries.walls.role', 'wall'),
           ('initial.T', 300.0)]
    m = fresh(case)
    for p, v in sub:
        m = S.set_value(case, m, p, v)
    check(str(m['numerics'].get('densityOpenBoundaries')) == 'fixed', '%s: the default is fixed (2026-11-27)' % tag)
    m = S.set_value(case, m, 'numerics.densityOpenBoundaries', 'characteristic')
    files(case, m)
    for patch, imp, vals in (('outlet', 'pressure', ('pInf 100000.0',)), ('inlet', 'totalPressure', ('p0 120000.0', 'T0 320.0'))):
        for fld in ('p', 'U'):
            e = patch_entry(case, fld, patch)
            ok = 'type             characteristic;' in e or re.search(r'type\s+characteristic;', e) is not None
            ok = ok and re.search(r'impose\s+%s;' % imp, e) is not None and all(re.search(r'%s\s+%s;' % tuple(v.split()), e) for v in vals)
            # (sigma 1 at pressure outlets and total-pressure inlets since 2026-11-27, 0.1 before)
            ok = ok and re.search(r'relaxationLength\s+2(\.0)?;', e) is not None and re.search(r'sigma\s+1(\.0)?;', e) is not None
            check(ok, '%s: %s of %s is characteristic, impose %s, %s, relaxationLength 2, sigma 1' % (tag, fld, patch, imp, ', '.join(vals)))
    check(re.search(r'type\s+totalTemperature;', patch_entry(case, 'T', 'inlet')) is not None, '%s: T of the total-pressure inlet totalTemperature' % tag)
    mv = S.set_value(case, S.set_value(case, m, 'boundaries.inlet.role', 'velocityInlet'), 'boundaries.inlet.specify', 'components')
    mv = S.set_value(case, mv, 'boundaries.inlet.velocity', [50.0, 0, 0])
    files(case, mv)
    e = patch_entry(case, 'U', 'inlet')
    check(re.search(r'impose\s+velocity;', e) is not None and re.search(r'UInf\s+\(50(\.0)? 0(\.0)? 0(\.0)?\);', e) is not None,
          '%s: a velocity inlet imposes its velocity (UInf (50 0 0))' % tag)
    check(re.search(r'sigma\s+0\.1;', e) is not None, '%s: a velocity inlet keeps sigma 0.1' % tag)
    files(case, S.set_value(case, m, 'physics.time', 'transient'))
    check(re.search(r'sigma\s+0\.1;', patch_entry(case, 'p', 'outlet')) is not None,
          '%s: a time-accurate run: sigma 0.1 at the pressure outlet' % tag)
    files(case, S.set_value(case, m, 'numerics.densityOpenBoundaries', 'fixed'))
    check(re.search(r'type\s+totalPressure;', patch_entry(case, 'p', 'inlet')) is not None
          and re.search(r'type\s+fixedValue;', patch_entry(case, 'p', 'outlet')) is not None,
          '%s: fixed writes totalPressure and a fixed outlet pressure' % tag)
    # (2026-11-27: inletOutlet on the outlet's U ran away with returning flow in densityFluid; run.py case backflow)
    check(re.search(r'type\s+pressureInletOutletVelocity;', patch_entry(case, 'U', 'outlet')) is not None,
          '%s: fixed, densityFluid: U of the pressure outlet pressureInletOutletVelocity (backflow prevent)' % tag)
    check(re.search(r'type\s+pressureInletOutletVelocity;', patch_entry(case, 'U', 'inlet')) is not None,
          '%s: fixed, densityFluid, stationary: U of the total-pressure inlet pressureInletOutletVelocity' % tag)
    files(case, S.set_value(case, m, 'numerics.densityFlux', 'central'))
    check('characteristic' not in (case / '0' / 'p').read_text() and 'characteristic' not in (case / '0' / 'U').read_text(),
          '%s: central flux (shockFluid): the usual conditions' % tag)
    check(re.search(r'type\s+inletOutlet;', patch_entry(case, 'U', 'outlet')) is not None,
          '%s: central flux (shockFluid): U of the pressure outlet inletOutlet as before' % tag)
    files(case, S.set_value(case, S.set_value(case, m, 'physics.rotation', True), 'physics.rotationRpm', 3000.0))
    check('characteristic' not in (case / '0' / 'p').read_text(), '%s: rotating frame: the usual conditions' % tag)
    if hasattr(S, 'form'):
        paths = [f['path'] for sec in S.form(case, m)['sections'] for f in sec['fields'] if f.get('path')]
        check('numerics.densityOpenBoundaries' in paths, '%s: the form shows the choice for densityFluid' % tag)
        paths = [f['path'] for sec in S.form(case, S.set_value(case, m, 'numerics.densityFlux', 'central'))['sections']
                 for f in sec['fields'] if f.get('path')]
        check('numerics.densityOpenBoundaries' not in paths, '%s: not for the central flux (shockFluid)' % tag)


def stepping(case, m, f_old, lib, tag, rot):
    """numerics.densityStepping: explicit as before; implicit with each flux."""
    f_e = files(case, S.set_value(case, m, 'numerics.densityStepping', 'explicit'))
    for k in f_old:
        check(body(f_e[k]) == body(f_old[k]), '%s explicit: %s as without the option' % (tag, k))
    for flux in ('central', 'ausm', 'hllc', 'roe'):
        mm = S.set_value(case, S.set_value(case, m, 'numerics.densityFlux', flux), 'numerics.densityStepping', 'implicit')
        (lib / 'libdensityFluid.so').unlink(missing_ok=True)
        errs = [p for p in S.problems(case, mm) if p['level'] == 'error']
        want_where = 'physics.rotation' if rot else ('numerics.densityFlux' if flux != 'central' else 'numerics.densityStepping')
        check(any('libdensityFluid.so' in p['message'] and p['where'] == want_where for p in errs),
              '%s implicit %s: problems() names the missing libdensityFluid.so (at %s)' % (tag, flux, want_where))
        (lib / 'libdensityFluid.so').touch()
        errs = [p for p in S.problems(case, mm) if p['level'] == 'error']
        check(not errs, '%s implicit %s: no error with the defaults (%s)' % (tag, flux, '; '.join(p['message'] for p in errs)))
        f = files(case, mm)
        check(re.search(r'^solver\s+densityFluid;', f['controlDict'], re.M) is not None, '%s implicit %s: solver densityFluid' % (tag, flux))
        check('lib-of$WM_PROJECT_VERSION/libdensityFluid.so' in f['controlDict'], '%s implicit %s: libdensityFluid.so in libs' % (tag, flux))
        pim = re.search(r'PIMPLE\s*\{([^}]*)\}', f['fvSolution'])
        pim = pim.group(1) if pim else ''
        for k, v in (('implicit', 'yes'), ('cflStart', '5'), ('cflMin', '1'), ('cflMax', '100'), ('maxUpdate', '0.2'), ('maxCo', '1')):
            check(re.search(r'\b%s\s+%s(\.0)?;' % (k, v), pim) is not None, '%s implicit %s: PIMPLE %s %s' % (tag, flux, k, v))
        check('nOuterCorrectors' not in pim, '%s implicit %s: one stage per step' % (tag, flux))
        name = S.DENSITY_FLUX_SCHEMES[flux]
        check(re.search(r'^fluxScheme\s+%s;' % name, f['fvSchemes'], re.M) is not None, '%s implicit %s: fluxScheme %s' % (tag, flux, name))
        check(re.search(r'^reconstruction\s+Venkatakrishnan;', f['fvSchemes'], re.M) is not None,
              '%s implicit %s: reconstruction Venkatakrishnan' % (tag, flux))
        check(re.search(r'VenkatakrishnanCoeffs\s*\{\s*rangeFraction\s+0.01;', f['fvSchemes']) is not None,
              '%s implicit %s: rangeFraction 0.01' % (tag, flux))
        check(re.search(r'grad\(reconstruction\)\s+leastSquares;', f['fvSchemes']) is not None,
              '%s implicit %s: grad(reconstruction) leastSquares' % (tag, flux))
    # the numbers as given; problems() with numbers out of order
    mm = S.set_value(case, m, 'numerics.densityStepping', 'implicit')
    for k, v in (('numerics.cflMin', 2), ('numerics.cflStart', 30), ('numerics.cflMax', 50)):
        mm = S.set_value(case, mm, k, v)
    pim = re.search(r'PIMPLE\s*\{([^}]*)\}', files(case, mm)['fvSolution']).group(1)
    check(all(re.search(r'\b%s\s+%s(\.0)?;' % kv, pim) for kv in (('cflMin', 2), ('cflStart', 30), ('cflMax', 50), ('maxCo', 2))),
          '%s implicit: cflStart 30, cflMin 2, cflMax 50, maxCo 2 as given' % tag)
    check('cflTarget' not in pim, '%s implicit: no cflTarget written (the solver no longer has one)' % tag)
    # numbers in the wrong order are a warning: the solver puts them in order itself (setRDeltaT.C); 0 is an error
    for k, v, where, level in (('numerics.cflMin', 40, 'numerics.cflStart', 'warning'), ('numerics.cflMax', 25, 'numerics.cflMax', 'warning'),
                               ('numerics.cflMin', 0, 'numerics.cflMin', 'error')):
        bad = S.set_value(case, mm, k, v)
        said = [p for p in S.problems(case, bad) if p['level'] == level]
        check(any(p['where'] == where for p in said), '%s implicit: %s %g gives "%s" at %s' % (tag, k, v, level, where))
    # the largest change in one iteration: written as given; above 0.99 is refused
    pim = re.search(r'PIMPLE\s*\{([^}]*)\}', files(case, S.set_value(case, mm, 'numerics.cflMaxUpdate', 0.1))['fvSolution']).group(1)
    check(re.search(r'\bmaxUpdate\s+0\.1;', pim) is not None, '%s implicit: maxUpdate 0.1 as given' % tag)
    try:
        S.set_value(case, mm, 'numerics.cflMaxUpdate', 1.5)
        refused = False
    except S.SetupError:
        refused = True
    check(refused, '%s implicit: a largest change of 1.5 is refused' % tag)
    # first order keeps first-order states
    f = files(case, S.set_value(case, mm, 'numerics.accuracy', 'robust'))
    check('reconstruction' not in f['fvSchemes'].replace('reconstruct(', ''), '%s implicit robust: no Venkatakrishnan reconstruction' % tag)
    check(re.search(r'\bimplicit\s+yes;', f['fvSolution']) is not None, '%s implicit robust: still implicit' % tag)
    # the form: the three numbers only for implicit; the pseudo-time Courant number not then
    def paths(model):
        return [fl['path'] for sec in S.form(case, model)['sections'] for fl in sec['fields'] if fl.get('path')]
    pe, pi = paths(m), paths(mm)
    check('numerics.densityStepping' in pe and not any(x in pe for x in ('numerics.cflStart', 'numerics.cflMin', 'numerics.cflMax')),
          '%s form, explicit: the choice shown, the three numbers not' % tag)
    check(all(x in pi for x in ('numerics.cflStart', 'numerics.cflMin', 'numerics.cflMax', 'numerics.cflMaxUpdate')) and 'numerics.cflTarget' not in pi and 'numerics.pseudoCo' not in pi,
          '%s form, implicit: the three numbers shown, the pseudo-time Courant number not' % tag)
    # transient: not offered; an implicit left in the model is a warning and the files are explicit
    mt = S.set_value(case, mm, 'physics.time', 'transient')
    check('numerics.densityStepping' not in paths(mt), '%s transient: the choice is not offered' % tag)
    check(any(p['where'] == 'numerics.densityStepping' and p['level'] == 'warning' for p in S.problems(case, mt)),
          '%s transient with implicit in the model: a warning' % tag)
    check(re.search(r'\bimplicit\s+yes;', files(case, mt)['fvSolution']) is None, '%s transient: not implicit' % tag)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--out', default=None, help='where the case goes (default: a temporary directory)')
    a = ap.parse_args()
    root = Path(a.out) if a.out else Path(tempfile.mkdtemp(prefix='density_setup_'))
    case = root / 'box'
    shutil.rmtree(case, ignore_errors=True)
    make_mesh(case)
    built = Path(tempfile.mkdtemp(prefix='addons_'))   # a stand-in for the add-on directory, with or without the library
    S.ADDON_ROOT = built
    sup = [('physics.flow', 'supersonic'), ('physics.inviscid', True),
           ('boundaries.inlet.role', 'supersonicInlet'), ('boundaries.inlet.velocity', [500.0, 0, 0]),
           ('boundaries.inlet.T', 300.0), ('boundaries.outlet.role', 'supersonicOutlet'), ('boundaries.walls.role', 'wall'),
           ('initial.U', [500.0, 0, 0]), ('initial.T', 300.0)]
    for ofv in ('14', '13'):
        os.environ['MESHER_OPENFOAM_VERSION'] = ofv
        lib = built / ('lib-of' + ofv)
        lib.mkdir(parents=True, exist_ok=True)
        for f in ('libshockFluidMRF.so', 'librotatingFrameWork.so'):
            (lib / f).touch()
        for rot in (False, True):
            tag = 'OF%s %s' % (ofv, 'rotating frame' if rot else 'stationary')
            print('== %s' % tag)
            m = fresh(case)
            for p, v in sup + ([('physics.rotation', True), ('physics.rotationRpm', 3000.0)] if rot else []):
                m = S.set_value(case, m, p, v)
            # the model as it was before the options existed
            old = copy.deepcopy(m)
            for k in ('densityFlux', 'densityMachRef', 'densityStepping', 'cflStart', 'cflMin', 'cflMax', 'cflMaxUpdate',
                      'densityOpenBoundaries'):
                old['numerics'].pop(k, None)
            f_old = files(case, old)
            f_c = files(case, S.set_value(case, m, 'numerics.densityFlux', 'central'))
            for k in f_old:
                check(body(f_c[k]) == body(f_old[k]), '%s central: %s as without the option' % (tag, k))
            check(re.search(r'^solver\s+%s;' % ('shockFluidMRF' if rot else 'shockFluid'), f_c['controlDict'], re.M) is not None,
                  '%s central: solver %s' % (tag, 'shockFluidMRF' if rot else 'shockFluid'))
            check('libdensityFluid' not in f_c['controlDict'], '%s central: no densityFluid library' % tag)
            check(re.search(r'^fluxScheme\s+Kurganov;', f_c['fvSchemes'], re.M) is not None, '%s central: fluxScheme Kurganov' % tag)
            check('AUSMPlusUpCoeffs' not in f_c['fvSchemes'], '%s central: no AUSM+-up coefficients' % tag)
            for flux, name in (('ausm', 'AUSMPlusUp'), ('hllc', 'HLLC'), ('roe', 'Roe')):
                mm = S.set_value(case, m, 'numerics.densityFlux', flux)
                (lib / 'libdensityFluid.so').unlink(missing_ok=True)
                errs = [p for p in S.problems(case, mm) if p['level'] == 'error']
                check(any('libdensityFluid.so' in p['message'] and p['where'] == ('physics.rotation' if rot else 'numerics.densityFlux')
                          for p in errs), '%s %s: problems() names the missing libdensityFluid.so' % (tag, flux))
                (lib / 'libdensityFluid.so').touch()
                errs = [p for p in S.problems(case, mm) if p['level'] == 'error']
                check(not any('add-on' in p['message'] for p in errs), '%s %s: no add-on error once built' % (tag, flux))
                f = files(case, mm)
                check(re.search(r'^solver\s+densityFluid;', f['controlDict'], re.M) is not None, '%s %s: solver densityFluid' % (tag, flux))
                libs = re.search(r'^libs\s+\((.*)\);', f['controlDict'], re.M)
                want = ['libdensityFluid.so'] + (['libshockFluidMRF.so', 'librotatingFrameWork.so'] if rot else [])
                check(libs is not None and all('lib-of$WM_PROJECT_VERSION/%s' % w in libs.group(1) for w in want),
                      '%s %s: libs line with %s' % (tag, flux, ', '.join(want)))
                check(re.search(r'^fluxScheme\s+%s;' % name, f['fvSchemes'], re.M) is not None, '%s %s: fluxScheme %s' % (tag, flux, name))
                mi = re.search(r'AUSMPlusUpCoeffs\s*\{\s*MachInf\s+([0-9.eE+-]+);', f['fvSchemes'])
                if flux == 'ausm':
                    # 500 m/s at 300 K (gamma and R of air from the setup); in the frame at least the frame's speed
                    # at the box's corner (radius sqrt(2) about the z axis at 3000 rpm: 444 m/s, below 500)
                    c = (S.Ctx(case, mm).gamma * S.Ctx(case, mm).Rgas * 300.0) ** 0.5
                    check(mi is not None and abs(float(mi.group(1)) - 500.0 / c) < 1e-3 * 500.0 / c,
                          '%s ausm: MachInf %s (500 m/s / %.1f m/s = %.4g)' % (tag, mi.group(1) if mi else None, c, 500.0 / c))
                    m2 = S.set_value(case, mm, 'numerics.densityMachRef', 0.2)
                    mi2 = re.search(r'MachInf\s+([0-9.eE+-]+);', files(case, m2)['fvSchemes'])
                    check(mi2 is not None and float(mi2.group(1)) == 0.2, '%s ausm: MachInf as given (0.2)' % tag)
                else:
                    check(mi is None, '%s %s: no AUSM+-up coefficients' % (tag, flux))
                # Roe runs with the solver's defaults (entropy fix 0.1, carbuncle fix on): no coefficients written
                check('RoeCoeffs' not in f['fvSchemes'], '%s %s: no Roe coefficients (the solver\'s defaults)' % (tag, flux))
                check(re.search(r'nOuterCorrectors\s+2;', f['fvSolution']) is not None, '%s %s: two stages per step' % (tag, flux))
                check(re.search(r'maxCo\s+0.5;', f['fvSolution']) is not None, '%s %s: local time step at the Courant number set' % (tag, flux))
            stepping(case, m, f_old, lib, tag, rot)
        open_boundaries(case, ofv)
        # the option belongs to the density-based solver only
        m = S.set_value(case, fresh(case), 'physics.flow', 'compressible')
        try:
            S.set_value(case, m, 'numerics.densityFlux', 'ausm')
            offered = True
        except S.SetupError:
            offered = False
        check(not offered, 'OF%s compressible (pressure-based): numerics.densityFlux is not offered' % ofv)
        fields = [f['path'] for sec in S.form(case, S.set_value(case, fresh(case), 'physics.flow', 'supersonic'))['sections']
                  for f in sec['fields'] if f.get('path')] if hasattr(S, 'form') else None
        if fields is not None:
            check('numerics.densityFlux' in fields, 'OF%s supersonic: the form shows numerics.densityFlux' % ofv)
            ms = S.set_value(case, fresh(case), 'physics.flow', 'supersonic')
            opts = [o[0] for sec in S.form(case, ms)['sections'] for f in sec['fields']
                    if f.get('path') == 'numerics.densityFlux' for o in f.get('options', [])]
            check(opts == ['central', 'ausm', 'hllc', 'roe'], 'OF%s supersonic: the face flux choices central, ausm, hllc, roe (%s)'
                  % (ofv, ', '.join(opts)))
        bad = S.set_value(case, S.set_value(case, fresh(case), 'physics.flow', 'supersonic'), 'numerics.densityFlux', 'roe')
        bad['numerics']['densityFlux'] = 'osher'
        errs = [p for p in S.problems(case, bad) if p['level'] == 'error' and p['where'] == 'numerics.densityFlux']
        check(any('roe' in p['message'] for p in errs), 'OF%s an unknown face flux is an error that names roe' % ofv)
    shutil.rmtree(built, ignore_errors=True)
    print('%d failed' % len(FAIL))
    sys.exit(1 if FAIL else 0)


if __name__ == '__main__':
    main()
