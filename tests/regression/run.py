#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Regression test for the cartesianMesh mesher.

    tests/regression/run.py [--build] [--update-golden] [case ...]

Builds the library and cartesianMesh into an isolated prefix (never into the user's
$FOAM_USER_LIBBIN), meshes every case single-threaded, runs checkMesh and compares a hash
of the written polyMesh with golden.json.

Single-threaded runs are required: the OpenMP loops do not produce bit-identical meshes
across thread counts.

Environment:
  CFMESH_TEST_WORK   work directory for builds and runs (default <repo>/work/regression)
  CFMESH_TUTORIALS   another directory to look for cases that are not in
                     tests/regression/cases (all golden cases are there); a case that is
                     in neither place ends the run with an error
  OPENFOAM_VERSION   13 (default) or 14: picks the environment, the golden file
                     (golden.json / golden-of14.json) and the work directory
  OPENFOAM_BASHRC    OpenFOAM environment (default /opt/openfoam<version>/etc/bashrc)
  CFMESH_TEST_JOBS   cases run in parallel (default 9)

A refactoring change must leave every hash unchanged. A deliberate behaviour change
updates golden.json with --update-golden in the same commit and explains the change.

The golden file also keeps each mesh's total volume and the area of every patch. checkMesh
does not see a mesh that has lost part of its domain or handed a patch's faces to another
patch (2026-11-22: a change passed checkMesh with 11.5 % of a domain cut away), so
--update-golden refuses a mesh whose volume moved by more than 0.1 % or a patch area by more
than 1 % (or a patch that lost all its faces), unless --accept-geometry is given too, and a
DIFF line says how volume and areas moved. --fill-geometry adds these numbers to golden
entries that lack them, from the runs on disk whose hash matches.

And it keeps what the mesher itself says about the walls (run_summary.json): a patch that is
missing from the mesh, the number of wall faces off the input surface, and of places where the
mesh does not have the shape of its input. checkMesh sees neither
(2026-12-23: a sheet that had vanished from its mesh was taken into the reference). A difference
there is a DIFF, and a case with such a wall is listed in every run.
"""
import argparse, hashlib, json, os, re, shutil, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
OFV = os.environ.get('OPENFOAM_VERSION', '13')
WORK = Path(os.environ.get('CFMESH_TEST_WORK', str(Path(__file__).resolve().parents[2] / 'work' /
                                                   ('regression' if OFV == '13' else 'regression-of' + OFV))))
TUTORIALS = Path(os.environ.get('CFMESH_TUTORIALS', str(HERE / 'cases')))
BASHRC = os.environ.get('OPENFOAM_BASHRC', '/opt/openfoam%s/etc/bashrc' % OFV)
# meshes differ between OpenFOAM versions: one golden file per version
GOLDEN = HERE / ('golden.json' if OFV == '13' else 'golden-of%s.json' % OFV)
TIMEOUT = 3600


def shell(cmd, cwd, log, extra_env=None):
    # The OpenFOAM bashrc resets FOAM_USER_LIBBIN/APPBIN, so isolation variables must be
    # exported *after* sourcing it. Getting this wrong installs into the user's tree.
    env = dict(os.environ, OMP_NUM_THREADS='1')
    exports = ''.join('export %s=%s; ' % (k, v) for k, v in (extra_env or {}).items())
    with open(log, 'w') as out:
        try:
            return subprocess.run(['bash', '-c', 'source %s >/dev/null 2>&1; %s%s' % (BASHRC, exports, cmd)],
                                  cwd=cwd, env=env, stdout=out, stderr=subprocess.STDOUT,
                                  timeout=TIMEOUT).returncode
        except subprocess.TimeoutExpired:
            return 'TIMEOUT'


def build():
    """Incremental isolated build; objects of deleted sources are dropped."""
    src, prefix = WORK / 'src', WORK / 'build'
    (prefix / 'lib').mkdir(parents=True, exist_ok=True)
    (prefix / 'bin').mkdir(exist_ok=True)
    subprocess.run(['rsync', '-a', '--delete', '--exclude', 'lnInclude', '--exclude', 'Make/linux64*',
                    str(REPO / 'source') + '/', str(src) + '/'], check=True)
    for obj in src.glob('**/Make/linux64*/**/*.o'):
        base = str(obj).split('/Make/')[0]
        rel = str(obj).split('/Make/linux64')[1].split('/', 1)[1]
        if not Path(base, rel[:-2] + '.C').exists():
            obj.unlink()
    for link in (src / 'meshLibrary/lnInclude').glob('*') if (src / 'meshLibrary/lnInclude').exists() else []:
        if link.is_symlink() and not link.exists():
            link.unlink()
    for f in (prefix / 'lib/libmeshLibrary.so', prefix / 'bin/cartesianMesh'):
        f.unlink(missing_ok=True)
    env = dict(FOAM_USER_LIBBIN=str(prefix / 'lib'), FOAM_USER_APPBIN=str(prefix / 'bin'),
               WM_NCOMPPROCS=os.environ.get('WM_NCOMPPROCS') or str(os.cpu_count() or 8))
    guard = ('[ "$FOAM_USER_LIBBIN" = "%s" ] && [ "$FOAM_USER_APPBIN" = "%s" ] || '
             '{ echo "refusing to build: isolation variables not set"; exit 3; }; '
             % (prefix / 'lib', prefix / 'bin'))
    code = shell(guard + 'wmakeLnInclude -u meshLibrary && wmake libso meshLibrary && wmake executables/cartesianMesh && wmake executables/meshQualityFields && wmake executables/meshDebug'
                 # (run_mesher.sh asks these two for its verdict, see combinations.py)
                 ' && wmake executables/meshFaceTets && wmake executables/meshLayerWalk', src,
                 prefix / 'build.log', env)
    if code != 0:
        errors = sorted({l for l in (prefix / 'build.log').read_text(errors='replace').split('\n')
                         if ' error:' in l})
        sys.exit('build failed:\n' + '\n'.join(errors[:30]))


def normalise_control_dict(case):
    path = case / 'system/controlDict'
    text = path.read_text()
    for key, value in (('writeFormat', 'ascii'), ('writeCompression', 'off'), ('writePrecision', '17')):
        pattern = re.compile(r'^(\s*%s\s+)[^;]*;' % key, re.M)
        text = pattern.sub(r'\g<1>%s;' % value, text) if pattern.search(text) else \
            text.rstrip() + '\n%s %s;\n' % (key, value)
    path.write_text(text)


def mesh_hash(case):
    digest = hashlib.sha256()
    for name in ('points', 'faces', 'owner', 'neighbour', 'boundary'):
        file = case / 'constant/polyMesh' / name
        if not file.exists():
            return None
        lines = file.read_text().split('\n')
        digest.update('\n'.join(l for l in lines if not l.startswith(('|', '\\', '/*'))).encode())
    return digest.hexdigest()


def geometry(case):
    """Total volume and area per patch of the mesh written in a case (None if there is none)."""
    sys.path.insert(0, str(REPO / 'tools' / 'summary'))
    try:
        import numpy as np
        from layer_report import Mesh
        m = Mesh(str(case))
        # (faces squashed to a line: no mesh may have one. By their area alone: no shape here has layers so thin that
        # meshFaceTets would take the sides of their cells out of the count)
        corners = m.P[m.fIdx]
        size = np.maximum.reduceat(corners, m.fOff[:-1]) - np.minimum.reduceat(corners, m.fOff[:-1])
        return dict(volume=float(np.abs(m.cVol).sum()),
                    squashed=int((m.fMag <= 1e-6*(size**2).sum(1)).sum()),
                    patch_areas={q['name']: float(m.fMag[q['start']:q['start'] + q['n']].sum()) for q in m.patches})
    except Exception:
        return dict(volume=None, patch_areas=None)


VOLUME_TOL, AREA_TOL = 1e-3, 1e-2


def geometry_changes(old, new):
    """What moved between two geometry records, as text lines; [] when within the tolerances."""
    out = []
    if not old or old.get('volume') is None or not new or new.get('volume') is None:
        return out
    dv = new['volume'] / old['volume'] - 1
    if abs(dv) > VOLUME_TOL:
        out.append('volume %.6g -> %.6g (%+.2f %%)' % (old['volume'], new['volume'], 100 * dv))
    oa, na = old.get('patch_areas') or {}, new.get('patch_areas') or {}
    for name in sorted(set(oa) | set(na)):
        a, b = oa.get(name), na.get(name)
        if a is None or b is None:
            out.append('patch %s %s' % (name, 'is new' if a is None else 'is gone'))
        elif a > 0 and b == 0:
            out.append('patch %s lost all its faces (area was %.6g)' % (name, a))
        elif a > 0 and abs(b / a - 1) > AREA_TOL:
            out.append('patch %s area %.6g -> %.6g (%+.2f %%)' % (name, a, b, 100 * (b / a - 1)))
    return out


def checkmesh(log):
    text = Path(log).read_text(errors='replace')
    grab = lambda p: (re.findall(p, text, re.M) or [None])[-1]
    return dict(cells=grab(r'^\s*cells:\s+(\d+)'),
                failed=grab(r'Failed (\d+) mesh checks') or ('0' if 'Mesh OK.' in text else None),
                max_non_ortho=grab(r'Mesh non-orthogonality Max: ([\d.eE+-]+)'),
                max_skew=grab(r'Max skewness = ([\d.eE+-]+)'))


def walls(case):
    """What the mesher says about the walls of the mesh it wrote; None without a summary."""
    try:
        s = json.loads((case / 'run_summary.json').read_text())
    except (OSError, ValueError):
        return None
    out = dict(missingPatch=s.get('wallMissingPatch'),
               damagedFaces=(s.get('wallDamagedFaces') or 0) + (s.get('snappedWallDamagedFaces') or 0),
               stepFaces=s.get('wallStepFaces') or 0)
    # (places where the mesh does not have the shape of its input: REVIEW(shape))
    off = (s.get('wallShape') or {}).get('places')
    return dict(out, offShape=off) if off else out


def run_case(name):
    source = HERE / 'cases' / name if (HERE / 'cases' / name).exists() else TUTORIALS / name
    case = WORK / 'runs' / name
    shutil.rmtree(case, ignore_errors=True)
    shutil.copytree(source, case)
    normalise_control_dict(case)
    lib = WORK / 'build/lib'
    start = time.time()
    # (mesher.env: environment variables of the mesher for this case, one NAME=value per line)
    env_file = case / 'mesher.env'
    extra = dict(l.strip().split('=', 1) for l in env_file.read_text().split('\n') if '=' in l) if env_file.exists() else None
    code = shell('export LD_LIBRARY_PATH=%s:$LD_LIBRARY_PATH; %s' % (lib, WORK / 'build/bin/cartesianMesh'),
                 case, case / 'log.cartesianMesh', extra)
    result = dict(exit=code, seconds=round(time.time() - start, 1), hash=None)
    if code == 0:
        shell('checkMesh -constant', case, case / 'log.checkMesh')
        result.update(checkmesh(case / 'log.checkMesh'), hash=mesh_hash(case))
        if result['hash']:
            result.update(geometry(case))
        result['walls'] = walls(case)
    return name, result


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--build', action='store_true', help='rebuild before running')
    ap.add_argument('--update-golden', action='store_true', help='write results to golden.json')
    ap.add_argument('--accept-geometry', action='store_true',
                    help='with --update-golden: accept a mesh whose volume or patch areas moved beyond the tolerances')
    ap.add_argument('--fill-geometry', action='store_true',
                    help='add volume and patch areas to golden entries that lack them, from the runs on disk (no meshing)')
    ap.add_argument('cases', nargs='*')
    args = ap.parse_args()
    golden = json.loads(GOLDEN.read_text()) if GOLDEN.exists() else {}
    if args.fill_geometry:
        n = 0
        for name in sorted(golden):
            case = WORK / 'runs' / name
            if golden[name].get('volume') is not None or not golden[name].get('hash'):
                continue
            if mesh_hash(case) != golden[name]['hash']:
                print('%-18s the run on disk is not the golden mesh: run it first' % name)
                continue
            golden[name].update(geometry(case))
            n += 1
        GOLDEN.write_text(json.dumps(golden, indent=1, sort_keys=True) + '\n')
        print('%s: volume and patch areas added to %d entries' % (GOLDEN.name, n))
        return
    if not golden and not args.cases:
        ap.error('%s does not exist yet: name the cases (e.g. rotor37_coarse) and use '
                 '--update-golden once the meshes are checked' % GOLDEN.name)
    cases = list(dict.fromkeys(args.cases or sorted(golden)))
    # A case that is not there (a wrong name, an incomplete copy) is an error, never left out: with
    # all of the named cases left out, the run used to end with "all cases identical" (2026-12-31)
    missing = [n for n in cases if not ((HERE / 'cases' / n).exists() or (TUTORIALS / n).exists())]
    if missing:
        sys.exit('no case was run: %d of %d not found in %s (or in CFMESH_TUTORIALS): %s' % (
            len(missing), len(cases), HERE / 'cases', ' '.join(missing)))
    WORK.mkdir(parents=True, exist_ok=True)
    if args.build or not (WORK / 'build/bin/cartesianMesh').exists():
        build()
    with ThreadPoolExecutor(int(os.environ.get('CFMESH_TEST_JOBS', '9'))) as pool:
        results = dict(pool.map(run_case, cases))
    differences = 0
    geometry_moved = []
    for name in cases:
        g, r = golden.get(name, {}), results[name]
        same = g.get('hash') == r['hash'] and g.get('exit') == r['exit']
        w = r.get('walls') or {}
        if g.get('walls') is not None and g['walls'] != r.get('walls'):
            same = False
            print('    WALLS: %s was %s in the reference' % (r.get('walls'), g['walls']))
        differences += not same
        print('%-18s %-4s exit=%-3s cells=%-8s failedChecks=%-4s %6.1fs' % (
            name, 'ok' if same else 'DIFF', r['exit'], r.get('cells'), r.get('failed'), r['seconds']))
        if w.get('missingPatch') or w.get('damagedFaces'):
            print('    WALLS: not a sound mesh: %s%d wall faces off the surface' % (
                'patch %s is missing, ' % w['missingPatch'] if w.get('missingPatch') else '', w.get('damagedFaces') or 0))
        if w.get('offShape'):
            print('    WALLS: not the shape of the input in %d place%s' % (w['offShape'], '' if w['offShape'] == 1 else 's'))
        moved = [] if same else geometry_changes(g, r)
        if r.get('squashed'):
            differences += same
            moved.append('%d faces squashed to a line' % r['squashed'])
        for line in moved:
            print('    GEOMETRY: ' + line)
        if not same and g.get('volume') is not None and r.get('volume') is not None and not moved:
            print('    volume and patch areas within %.1f %% and %.0f %% of golden' % (100 * VOLUME_TOL, 100 * AREA_TOL))
        geometry_moved.extend((name, line) for line in moved)
    if args.update_golden:
        if geometry_moved and not args.accept_geometry:
            print('golden NOT updated: %d volume or patch-area changes beyond the tolerances (above). A mesh can '
                  'pass checkMesh with part of its domain missing; if the change is meant, add --accept-geometry '
                  'and say why in the commit.' % len(geometry_moved))
            sys.exit(1)
        for name in cases:
            golden[name] = {k: results[name].get(k) for k in
                            ('exit', 'hash', 'cells', 'failed', 'max_non_ortho', 'max_skew', 'volume', 'patch_areas',
                             'walls')}
        GOLDEN.write_text(json.dumps(golden, indent=1, sort_keys=True) + '\n')
        print('%s updated' % GOLDEN.name)
    elif differences:
        print('%d of %d case(s) differ from %s' % (differences, len(cases), GOLDEN.name))
        sys.exit(1)
    else:
        print('%d of %d cases run, all identical to %s (%d cases there)' % (
            len(results), len(cases), GOLDEN.name, len(golden)))


if __name__ == '__main__':
    main()
