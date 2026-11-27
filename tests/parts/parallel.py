#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""A case joined from parts with a wall that conducts heat between the fluid and a solid part, run in parallel.

    tests/parts/parallel.py [joined case] [--cores N] [--steps N] [--bashrc FILE] [--files-only]

OpenFOAM's decomposePar cannot split such a case while the fluid is the unnamed region ("region0 not found in
table"); the solver setup now runs the fluid of such a case as the region "fluid" (tools/solver/setup.py
FLUID_REGION). Checked:

  files     the setup takes more than one core; the fluid's files are in 0/fluid, constant/fluid, system/fluid;
            constant/fluid/polyMesh is a link to the case's own mesh (what the mesher and the GUI read); the solid's
            couple names the region "fluid"; the controlDict's region solvers and the fluid's function objects too;
            nothing of an earlier write is left at the top
  split     decomposePar -allRegions splits it
  run       (not with --files-only) the solver runs on N cores and on one, the same number of steps from the same
            start: the block's mean temperature and the heat through its wall agree; the results view reads the
            fluid's velocity and the solid's temperature at the end

Default case: a copy of work/parts_test/assembled (tests/parts/run.py makes it), in work/parts_parallel."""
import argparse
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / 'tools' / 'solver'))
sys.path.insert(0, str(REPO / 'tools' / 'post'))
import setup as S  # noqa: E402
import run as R  # noqa: E402

FAILED = []


def check(ok, what):
    print(('  ok    ' if ok else '  FAIL  ') + what, flush=True)
    if not ok:
        FAILED.append(what)
    return ok


def prepare(src, case, cores, steps, dt=2e-3):
    shutil.rmtree(case, ignore_errors=True)
    case.mkdir(parents=True)
    for name in ('constant', 'system'):
        shutil.copytree(src / name, case / name, symlinks=True)
    for f in src.glob('*.fms'):
        shutil.copy(f, case / f.name)
    m = S.load(case)
    for path, value in [('physics.flow', 'compressible'), ('physics.time', 'transient'), ('physics.turbulence', 'laminar'),
                        ('boundaries.inlet.role', 'velocityInlet'), ('boundaries.inlet.speed', 1.0), ('boundaries.inlet.T', 350.0),
                        ('boundaries.outlet.role', 'pressureOutlet'), ('boundaries.sides.role', 'wall'),
                        ('initial.U', [1.0, 0.0, 0.0]), ('initial.T', 350.0), ('solids.block.T', 300.0),
                        ('run.endTime', steps * dt), ('run.deltaT', dt), ('run.adjustTimeStep', False), ('run.writeInterval', steps * dt),
                        ('run.cores', cores)]:
        try:
            m = S.set_value(case, m, path, value)
        except S.SetupError as e:
            print('        (not set: %s: %s)' % (path, str(e)[:80]))
    S.save(case, m)
    return m


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('case', nargs='?', type=Path, default=REPO / 'work' / 'parts_test' / 'assembled')
    ap.add_argument('--cores', type=int, default=2)
    ap.add_argument('--steps', type=int, default=100)
    ap.add_argument('--bashrc', default='/opt/openfoam14/etc/bashrc')
    ap.add_argument('--files-only', action='store_true')
    a = ap.parse_args()
    v = re.search(r'openfoam[-_]?(\d+)', a.bashrc, re.I)
    os.environ['MESHER_OPENFOAM_VERSION'] = v.group(1) if v else '14'
    src = a.case.resolve()
    if not (src / 'constant' / 'polyMesh' / 'boundary').exists():
        sys.exit('no joined case at %s: run tests/parts/run.py first' % src)
    work = REPO / 'work' / 'parts_parallel' / ('of' + os.environ['MESHER_OPENFOAM_VERSION'])
    par = work / 'parallel'
    m = prepare(src, par, a.cores, a.steps)

    print('the files (OpenFOAM %s, %d cores)' % (os.environ['MESHER_OPENFOAM_VERSION'], a.cores))
    errs = [q['message'] for q in S.problems(par, m) if q['level'] == 'error']
    if not check(not errs, 'the setup takes %d cores for a case with a wall that conducts heat between parts' % a.cores + (': ' + '; '.join(errs)[:200] if errs else '')):
        return
    # an earlier write for the unnamed region leaves its files at the top: they must go
    (par / '0').mkdir(exist_ok=True)
    (par / '0' / 'U').write_text('stale\n')
    S.write(par, m)
    link = par / 'constant' / 'fluid' / 'polyMesh'
    check(link.is_symlink() and link.resolve() == (par / 'constant' / 'polyMesh').resolve(),
          'constant/fluid/polyMesh is a link to the case\'s own mesh (the mesher and the GUI keep reading constant/polyMesh)')
    check(all((par / x).exists() for x in ('0/fluid/U', '0/fluid/p', '0/fluid/T', 'constant/fluid/physicalProperties', 'constant/fluid/momentumTransport',
                                           'system/fluid/fvSchemes', 'system/fluid/fvSolution', 'system/fluid/decomposeParDict', '0/block/T'))
          and not (par / '0' / 'U').exists(), 'the fluid\'s files are in 0/fluid, constant/fluid and system/fluid; the stale 0/U of an earlier write is gone')
    b = (par / 'constant' / 'block' / 'polyMesh' / 'boundary').read_text()
    check('neighbourRegion fluid;' in ' '.join(b.split()) and 'region0' not in b, 'the solid\'s couple names the region "fluid" as its neighbour')
    ctl = ' '.join((par / 'system' / 'controlDict').read_text().split())
    check(re.search(r'regionSolvers \{ fluid fluid; block solid; \}', ctl) is not None, 'the region solvers: fluid for the region "fluid", solid for the block')
    funcs = re.findall(r'(wallHeatFlux|Twall_\w+|flow_\w+) \{([^{}]*)\}', ctl)
    check(funcs and all('region fluid;' in body for _, body in funcs), 'the fluid\'s function objects name the region (%s)' % ', '.join(n for n, _ in funcs))
    check(S.read_regions(par) == ['block'] and S.Ctx(par, m).fluid_region == 'fluid', 'the solid regions are the block alone; the fluid is the region "fluid"')

    print('the split')
    r = subprocess.run(['bash', '-c', 'source "%s" >/dev/null 2>&1; cd "%s" && decomposePar -force -allRegions > log.decomposePar 2>&1' % (a.bashrc, par)])
    log = (par / 'log.decomposePar').read_text(errors='replace')
    check(r.returncode == 0 and 'FATAL' not in log and (par / 'processor0' / 'constant' / 'fluid' / 'polyMesh').is_dir()
          and (par / ('processor%d' % (a.cores - 1)) / '0' / 'block' / 'T').exists(),
          'decomposePar -allRegions splits it (processor folders with the regions fluid and block)')
    shutil.rmtree(par / 'processor0', ignore_errors=True)
    for d in par.glob('processor*'):
        shutil.rmtree(d, ignore_errors=True)
    if a.files_only:
        return

    print('the runs (%d steps)' % a.steps)
    ser = work / 'serial'
    ms = prepare(src, ser, 1, a.steps)
    results = {}
    for case, model, label in ((par, m, '%d cores' % a.cores), (ser, ms, '1 core')):
        S.write(case, model)
        R.start(case, model, a.bashrc, fresh=True)
        t0 = time.time()
        while R.running(case) and time.time() - t0 < 3600:
            time.sleep(3)
        st, pr = R.status(case), R.progress(case)
        if not check(st['state'] == 'FINISHED' and pr['steps'] >= a.steps, '%s: the solver finishes its %d steps (%s, %d steps, %.0f s)' % (label, a.steps, st['text'][:70], pr['steps'], time.time() - t0)):
            lg = (case / R.LOG).read_text(errors='replace')
            mm = re.search(r'FOAM FATAL[^\n]*\n(.*?)\n\s*\n', lg, re.S)
            print('        ' + (mm.group(1).replace('\n', ' | ')[:500] if mm else lg[-500:].replace('\n', ' | ')))
            return
        mon = R.monitors(case, model)
        temps, heat = mon.get('temperatures') or {}, mon.get('heat') or {}
        tb = temps.get('solid block', {}).get('T') or [None]
        q = [v['Q'][-1] for v in heat.values() if v.get('Q')]
        results[label] = (tb[-1], sum(q) if q else None, pr['steps'])
        print('        %s: block mean T %s K, heat through its wall %s W' % (label, tb[-1], sum(q) if q else None))
    (tp, qp, _), (ts, qs, _) = results['%d cores' % a.cores], results['1 core']
    check(None not in (tp, ts, qp, qs) and abs(tp - ts) < 0.01 * max(abs(ts - 300.0), 1e-3) + 1e-6 and abs(qp - qs) < 0.02 * max(abs(qs), 1e-9),
          'parallel and serial agree: block %.5f and %.5f K (it warmed by %.4f K), heat %.5g and %.5g W' % (tp or 0, ts or 0, (ts or 300) - 300, qp or 0, qs or 0))
    import fields as F
    t = F.time_dirs(par)[-1]
    d = F._data(par, t)
    u = d.grid.GetCellData().GetArray('U')
    check(u is not None and u.GetNumberOfTuples() == d.grid.GetNumberOfCells() and 'block' in d.regions,
          'the results view reads the fluid\'s velocity (%d cells) and the block region at %s s' % (d.grid.GetNumberOfCells(), t))


if __name__ == '__main__':
    main()
    print('%d checks failed' % len(FAILED) if FAILED else 'all checks passed')
    sys.exit(1 if FAILED else 0)
