#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""File-level checks of tools/validation/package.py on a small made-up results root (2026-11-26).

    tests/validation/package_check.py [--build DIR] [--work DIR] [--bashrc FILE]

Meshes one small regression case (sphere_box_snapped, one thread, a few seconds) with the installed mesher
(--build), copies that mesh into the variants of two made-up cases with hand-written result.json files
(PASS, MISS, INFO, ERROR) and uniform fields, and runs the packaging tool on them. Checked:
  1. the repository tree: README files, definition.py, rebuild.sh, the dictionaries of every variant with a
     result but not of the ERROR one, no mesh and no result fields in the repository;
  2. the selection: the best PASS of each mesher path gets a download, MISS and INFO only when selected
     (selection file), ERROR never (asked for, it is refused with a note); every variant is in the tables;
  3. the manifest: each zip listed with its size and its sha256;
  4. the privacy scan: a clean run passes; a local path in a copied log is cleaned on the way; an e-mail
     address in a variant's note fails the run (exit 3); the scan alone fails on a file with a local path;
  5. the download: `package.py verify` unzips it and the project's results reader loads every variant with
     the cell count of its result.json (and checkMesh passes, when OpenFOAM is there); an archive without
     any case variants fails verification;
  6. one zip per variant above --split-mb; --standalone writes one case as a repository of its own;
     --finished-markers skips a case without a marker.
"""
import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TOOL = REPO / 'tools' / 'validation' / 'package.py'
FAILED = []


def check(ok, what):
    print(('  ok    ' if ok else '  FAIL  ') + what, flush=True)
    if not ok:
        FAILED.append(what)


FIELD = '''FoamFile {{ format ascii; class {cls}; object {name}; }}
dimensions [{dims}];
internalField uniform {value};
boundaryField {{ ".*" {{ type calculated; value uniform {value}; }} }}
'''

CASE_A = '''"""Made-up case A for the packaging check."""
import geom
TITLE = 'Made-up case A (packaging check)'
ABOUT = """A sphere in a box, only to check the packaging tool."""
REFERENCE = 'Made-up numbers: Cd = 1.0.'
NOTES = """The case notes: a_layers is the one to look at."""
EXPECTED = {'Cd': (1.0, 0.05, '-')}
BASE_SETUP = {}
VARIANTS = [
    {'name': 'a_plain', 'mesh': {}, 'note': 'snapped, no layers'},
    {'name': 'a_layers', 'mesh': {'boundaryLayers': {'patchBoundaryLayers': {'sphere': {'nLayers': 3}}}}, 'note': 'snapped, 3 layers'},
    {'name': 'a_layers_worse', 'mesh': {'boundaryLayers': {'patchBoundaryLayers': {'sphere': {'nLayers': 2}}}}, 'note': 'snapped, 2 layers'},
    {'name': 'a_miss', 'mesh': {'cutCell': {'enabled': True}}, 'note': 'cut cells, a miss'},
    {'name': 'a_err', 'mesh': {}, 'note': 'a run that failed'},
]
def geometry():
    return None
def post(ctx):
    return {}
'''

CASE_B = '''"""Made-up case B for the packaging check."""
import geom
TITLE = 'Made-up case B (packaging check)'
ABOUT = """Another sphere in a box."""
REFERENCE = 'Made-up numbers: Cd = 2.0, L = 0.5.'
EXPECTED = {'Cd': (2.0, 0.05, '-'), 'L': (0.5, 0.1, 'm')}
BASE_SETUP = {}
VARIANTS = [
    {'name': 'b_offset', 'mesh': {'boundaryLayers': {'boundaryLayerArchitecture': 'offsetLayers',
                                                     'patchBoundaryLayers': {'sphere': {'nLayers': 5}}}}, 'note': 'offset layers'},
    {'name': 'b_info', 'mesh': {}, 'verdict': False, 'verdictReason': 'no independent reference for this one', 'note': 'shown without a verdict'},
]
def geometry():
    return None
def post(ctx):
    return {}
'''


def result(variant, status, cells, values, expected, error=None):
    comp = []
    for q, v in values.items():
        ref, tol, unit = expected[q]
        e = (v - ref) / ref
        comp.append({'quantity': q, 'value': v, 'expected': ref, 'unit': unit, 'error': e, 'tolerance': tol, 'ok': abs(e) <= tol})
    r = {'variant': variant, 'note': '', 'started': '2026-11-26 10:00:00', 'cores': 1, 'cells': cells,
         'mesh': 'PASS cells=%d maxSkew=1.1 skewFaces=0 maxNonOrtho=27.8 severe70=0 qualityPasses=1 time=0:01 memKB=1' % cells,
         'time': '50', 'steps': 50, 'converged': True, 'results': values, 'comparison': comp, 'status': status, 'seconds': 1}
    if status == 'ERROR':
        r = {'variant': variant, 'note': '', 'started': '2026-11-26 10:00:00', 'status': 'ERROR',
             'error': 'solver failed: made up', 'trace': 'Traceback (made up)'}
    return r


def make_variant(d, mesh_case, res, solver_setup):
    d.mkdir(parents=True)
    for top in ('system', 'constant'):
        shutil.copytree(mesh_case / top, d / top)
    (d / 'system' / 'controlDict').write_text(
        'FoamFile { format ascii; class dictionary; object controlDict; }\nsolver incompressibleFluid;\n'
        'startFrom latestTime; startTime 0; stopAt endTime; endTime 50; deltaT 1; writeControl timeStep;\n'
        'writeInterval 50; writeFormat ascii; writePrecision 8; writeCompression off; timeFormat general;\n'
        'libs ("%s/work/of_models/lib-of$WM_PROJECT_VERSION/libdensityFluid.so");\n' % REPO)
    shutil.copy(solver_setup, d / 'system' / 'solverSetup.json')
    (d / 'constant' / 'physicalProperties').write_text(
        'FoamFile { format ascii; class dictionary; object physicalProperties; }\nviscosityModel constant;\nnu 1e-05;\n')
    for t in ('0', '50'):
        (d / t).mkdir()
        (d / t / 'p').write_text(FIELD.format(cls='volScalarField', name='p', dims='0 2 -2 0 0 0 0', value='0'))
        (d / t / 'U').write_text(FIELD.format(cls='volVectorField', name='U', dims='0 1 -1 0 0 0 0', value='(1 0 0)'))
    for log in ('log.cartesianMesh', 'log.checkMesh'):
        if (mesh_case / log).exists():
            shutil.copy(mesh_case / log, d / log)
    (d / 'log.foamRun').write_text('Case   : %s\nHost   : "made-up-host"\n' % d + 'Time = 1\n' * 20)  # privacy-scan: allow
    (d / 'result.json').write_text(json.dumps(res, indent=1))


def run(args, **kw):
    p = subprocess.run([sys.executable, str(TOOL)] + [str(a) for a in args], capture_output=True, text=True, **kw)
    return p.returncode, p.stdout + p.stderr


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--build', default=str(REPO / 'build-of14'))
    ap.add_argument('--work', default=str(REPO / 'work' / 'package_check'))
    ap.add_argument('--bashrc', default='')
    a = ap.parse_args()
    work = Path(a.work).resolve()
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    build = Path(a.build).resolve()
    bashrc = a.bashrc or ((build / 'openfoam_bashrc').read_text().strip() if (build / 'openfoam_bashrc').exists() else '')

    # what a variant is called in the tables: offset layers are on cut cells unless the switch says no
    sys.path.insert(0, str(TOOL.parent))
    from package import mesher_path
    from types import SimpleNamespace

    def called(method, **cut):
        layers = {'boundaryLayerArchitecture': method, 'patchBoundaryLayers': {'sphere': {'nLayers': 5}}}
        return mesher_path(SimpleNamespace(), {'name': 'v', 'mesh': dict({'boundaryLayers': layers}, **({'cutCell': cut} if cut else {}))})
    names = [called('offsetLayers'), called('offsetLayers', enabled=False),
             called('legacyEnhanced'), called('legacyEnhanced', enabled=False)]
    check(names == ['offset layers', 'snapped with offset layers', 'snapped with layers', 'snapped with layers'],
          'the mesher paths: ' + ', '.join(names))

    print('mesh: sphere_box_snapped (regression case), one thread', flush=True)
    mesh_case = work / 'mesh'
    shutil.copytree(REPO / 'tests' / 'regression' / 'cases' / 'sphere_box_snapped', mesh_case)
    subprocess.run([str(REPO / 'tests/tools/run_mesher.sh'), str(mesh_case), str(build), '1', '5', '2'],
                   stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT)
    status = (mesh_case / 'STATUS').read_text().strip() if (mesh_case / 'STATUS').exists() else 'NO STATUS'
    m = re.search(r'cells=(\d+)', status)
    check(status.startswith('PASS') and m, 'the small mesh is made: ' + status[:60])
    if not m:
        return 1
    cells = int(m.group(1))
    # the solver setup of a sphere in a box: written by the project's setup, as a real run's is
    sys.path.insert(0, str(REPO / 'tools' / 'solver'))
    import setup as SETUP
    model = SETUP.load(mesh_case)
    SETUP.save(mesh_case, model)
    solver_setup = mesh_case / 'system' / 'solverSetup.json'
    check(solver_setup.exists(), 'the solver setup file is written')

    cases = work / 'cases'
    cases.mkdir()
    (cases / 'fake_a.py').write_text(CASE_A)
    (cases / 'fake_b.py').write_text(CASE_B)
    (work / 'data' / 'fake_b').mkdir(parents=True)
    (work / 'data' / 'fake_b' / 'SOURCES.txt').write_text('Made-up measured data; source statement kept with them.\n')
    root = work / 'results'
    ea = {'Cd': (1.0, 0.05, '-')}
    eb = {'Cd': (2.0, 0.05, '-'), 'L': (0.5, 0.1, 'm')}
    make_variant(root / 'fake_a' / 'a_plain', mesh_case, result('a_plain', 'PASS', cells, {'Cd': 1.01}, ea), solver_setup)
    make_variant(root / 'fake_a' / 'a_layers', mesh_case, result('a_layers', 'PASS', cells, {'Cd': 1.002}, ea), solver_setup)
    make_variant(root / 'fake_a' / 'a_layers_worse', mesh_case, result('a_layers_worse', 'PASS', cells, {'Cd': 1.03}, ea), solver_setup)
    make_variant(root / 'fake_a' / 'a_miss', mesh_case, result('a_miss', 'MISS', cells, {'Cd': 1.2}, ea), solver_setup)
    make_variant(root / 'fake_a' / 'a_err', mesh_case, result('a_err', 'ERROR', cells, {}, ea), solver_setup)
    make_variant(root / 'fake_b' / 'b_offset', mesh_case, result('b_offset', 'PASS', cells, {'Cd': 2.02, 'L': 0.51}, eb), solver_setup)
    make_variant(root / 'fake_b' / 'b_info', mesh_case, result('b_info', 'INFO', cells, {'Cd': 2.5, 'L': 0.3}, eb), solver_setup)
    # a local path in a copied log, to be cleaned on the way
    log = root / 'fake_a' / 'a_layers' / 'log.cartesianMesh'
    log.write_text((log.read_text() if log.exists() else '') + '\nwritten to /root/some/private/folder/x\n')  # privacy-scan: allow
    sel = work / 'select.json'
    sel.write_text(json.dumps({'_about': 'test', 'fake_b': {'add': ['b_info']}, 'fake_a': {'add': ['a_err']}}))

    print('1-4. a full run', flush=True)
    out = work / 'out'
    rc, txt = run(['--root', root, '--out', out, '--cases-dir', cases, '--select', sel, '--settle-minutes', '0',
                   '--build', build, '--release-base', 'https://example.org/releases/v1'])
    check(rc == 0, 'the run ends with status 0 (got %d): %s' % (rc, txt.strip().splitlines()[-1] if txt.strip() else ''))
    repo = out / 'repo'
    for f in ('README.md', 'COPYING', 'cases/fake_a/README.md', 'cases/fake_a/definition.py', 'cases/fake_a/rebuild.sh',
              'cases/fake_b/reference_data/SOURCES.txt', 'cases/fake_a/variants/a_miss/system/meshDict',
              'cases/fake_a/variants/a_miss/variant.json', 'cases/fake_b/variants/b_info/0/U', 'cases/fake_a/images/comparison.png'):
        check((repo / f).exists(), 'repository has %s' % f)
    check(not (repo / 'cases/fake_a/variants/a_err').exists(), 'no files of the ERROR variant in the repository')
    check(not list(repo.rglob('polyMesh')) and not list(repo.rglob('50')), 'no mesh and no result fields in the repository')
    check(os.access(repo / 'cases/fake_a/rebuild.sh', os.X_OK), 'rebuild.sh is executable')
    za = zipfile.ZipFile(out / 'downloads' / 'fake_a.zip')
    names = za.namelist()
    va = sorted({n.split('/')[1] for n in names if n.count('/') >= 2})
    check(va == ['a_layers', 'a_plain'], 'fake_a download: best PASS per path, the worse PASS, the MISS and the ERROR left out (%s)' % va)
    vb = sorted({n.split('/')[1] for n in zipfile.ZipFile(out / 'downloads' / 'fake_b.zip').namelist() if n.count('/') >= 2})
    check(vb == ['b_info', 'b_offset'], 'fake_b download: the PASS and the INFO variant the selection file adds (%s)' % vb)
    check('fake_a/VIEW.md' in names and 'fake_a/a_plain/a_plain.foam' in names and 'fake_a/a_plain/result.json' in names,
          'the zip has VIEW.md, the .foam file and result.json')
    check('fake_a/a_plain/constant/polyMesh/faces' in names and 'fake_a/a_plain/50/U' in names, 'the zip has the mesh and the final time')
    readme = (repo / 'cases/fake_a/README.md').read_text()
    for v in ('a_plain', 'a_layers', 'a_layers_worse', 'a_miss', 'a_err'):
        check('**%s**' % v in readme, 'README notes list %s' % v)
    check('| a_miss | cut cells | %d | MISS |' % cells in readme, 'README table shows the miss with its mesher path')
    check('https://example.org/releases/v1/fake_a.zip' in readme, 'README links the download under --release-base')
    todo = (out / 'TODO.md').read_text()
    check('fake_a/a_err: status ERROR is never packaged' in todo, 'selecting the ERROR variant is refused with a note')
    check('no independent reference' in (repo / 'cases/fake_b/README.md').read_text(), 'the INFO reason is in the README')
    man = (out / 'MANIFEST.md').read_text()
    for z in sorted((out / 'downloads').glob('*.zip')):
        h = hashlib.sha256(z.read_bytes()).hexdigest()
        check(('downloads/%s' % z.name) in man and h in man, 'manifest lists %s with its sha256' % z.name)
    check('repo/cases/fake_a/README.md' in man, 'manifest lists the repository files')
    logtxt = za.read('fake_a/a_layers/log.cartesianMesh').decode()
    check('/root/some' not in logtxt and '<local>' in logtxt, 'the local path in the copied log was cleaned')  # privacy-scan: allow
    cd = za.read('fake_a/a_plain/system/controlDict').decode()
    check('libs ("libdensityFluid.so")' in cd, 'the add-on library is named without its local folder')
    flog = za.read('fake_a/a_plain/log.foamRun').decode()
    check('made-up-host' not in flog and '<host>' in flog, 'the host name in the solver log was cleaned')

    print('5. the download opens as a case', flush=True)
    args = ['verify', out / 'downloads' / 'fake_a.zip', '--scratch', work / 'unzipped']
    if bashrc:
        args += ['--checkmesh', '--bashrc', bashrc]
    rc, txt = run(args)
    check(rc == 0 and sum(1 for ln in txt.splitlines() if ln.startswith('OK')) == 2, 'verify: both variants load with the cell count of result.json%s\n%s' % (
        ' and pass checkMesh' if bashrc else '', txt.strip()))

    empty = work / 'without_variants.zip'
    with zipfile.ZipFile(empty, 'w') as z:
        z.writestr('fake_a/VIEW.md', 'This archive contains no case variants.\n')
    marker = work / 'unzipped' / 'retain.txt'
    marker.write_text('existing scratch content')
    rc, txt = run(['verify', empty, '--scratch', work / 'unzipped'])
    check(marker.read_text() == 'existing scratch content', 'reused verification folder retains earlier files')
    check(rc == 1 and 'no case variants' in txt, 'verify rejects an archive without case variants')

    print('4b. privacy: an e-mail address in a variant note fails the run; the scan alone finds a local path', flush=True)
    r = json.loads((root / 'fake_b' / 'b_offset' / 'result.json').read_text())
    r['note'] = 'ask someone@example.com'  # privacy-scan: allow
    (root / 'fake_b' / 'b_offset' / 'result.json').write_text(json.dumps(r))
    rc, txt = run(['--root', root, '--out', work / 'out_mail', '--cases-dir', cases, '--settle-minutes', '0', '--no-pictures'])
    check(rc == 3 and 'e-mail address' in txt, 'the run with an e-mail address fails the privacy scan (status %d)' % rc)
    r['note'] = ''
    (root / 'fake_b' / 'b_offset' / 'result.json').write_text(json.dumps(r))
    leak = work / 'leak'
    leak.mkdir()
    (leak / 'README.md').write_text('see /home/someone/results/case\n')  # privacy-scan: allow
    rc, txt = run(['scan', leak])
    check(rc == 3 and 'local path' in txt, 'the scan alone fails on a local path (status %d)' % rc)
    (leak / 'README.md').write_text('nothing private here\n')
    rc, txt = run(['scan', leak])
    check(rc == 0, 'the scan passes once it is gone')

    print('6. split, standalone, markers', flush=True)
    rc, txt = run(['--root', root, '--out', work / 'out_split', '--cases-dir', cases, '--settle-minutes', '0', '--no-pictures',
                   '--split-mb', '0.001', '--cases', 'fake_a'])
    zs = sorted(p.name for p in (work / 'out_split' / 'downloads').glob('*.zip'))
    check(rc == 0 and zs == ['fake_a-a_layers.zip', 'fake_a-a_plain.zip'], 'one zip per variant above --split-mb (%s)' % zs)
    rc, txt = run(['--root', root, '--out', work / 'out_alone', '--cases-dir', cases, '--settle-minutes', '0', '--no-pictures',
                   '--standalone', 'fake_b'])
    alone = work / 'out_alone' / 'repo'
    check(rc == 0 and (alone / 'variants' / 'b_offset' / 'system' / 'meshDict').exists() and (alone / 'rebuild.sh').exists()
          and 'About this repository' in (alone / 'README.md').read_text(), 'standalone: one case as a repository of its own')
    marks = work / 'markers'
    marks.mkdir()
    (marks / 'fake_a').write_text('')
    rc, txt = run(['--root', root, '--out', work / 'out_marks', '--cases-dir', cases, '--settle-minutes', '0', '--no-pictures',
                   '--no-zips', '--finished-markers', marks])
    check(rc == 0 and (work / 'out_marks/repo/cases/fake_a').exists() and not (work / 'out_marks/repo/cases/fake_b').exists()
          and 'fake_b: still queued' in (work / 'out_marks' / 'TODO.md').read_text(), 'a case without a finished marker is skipped and listed')

    print('\n%s' % ('all checks passed' if not FAILED else '%d FAILED' % len(FAILED)))
    return 1 if FAILED else 0


if __name__ == '__main__':
    sys.exit(main())
