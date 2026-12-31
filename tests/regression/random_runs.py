#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""The regression shapes with random cell sizes and layers: a search for meshes that go wrong.

    tests/regression/random_runs.py SEED [--build-dir DIR] [--against DIR] [--combos a,b] [--part K/N] [--jobs N]
                                    [--threads N] [--minutes M] [--limit S] [--work DIR] [shape ...]

combinations.py meshes every shape with the sizes it was made for. Here the cells are 0.95 to 1.7 times as large and the
walls get another number of layers, ratio and first height, drawn from the seed: the same seed gives the same meshes. There
is no expected result. Listed are the runs that leave a face squashed to a line, and those that end other than with PASS
or REVIEW. With --against (the build of an older version) each of these is meshed with that as well: worse than there, or
as it was? The exit code is 1 if a squashed face is left, or a run is worse than the older version.

--part 0/4 ... 3/4: a share of the runs each, for several machines. --limit: no new run after so many seconds.
All results go to <work>/seed<SEED>.json (with --part: seed<SEED>-<K>of<N>.json); only cases that went wrong are kept, without their mesh.
The build is the one that `run.py --build` makes, or --build-dir with lib/ and bin/.
"""
import argparse, collections, json, os, random, re, shutil, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import combinations as K

NUMBER = r'([0-9][0-9.eE+-]*)'


def change(text, r):
    """A meshDict with other cell sizes and layers, and what was changed in words."""
    size, first = r.uniform(.95, 1.7), r.choice([.3, .6, 1, 1, 2])
    layers, ratio = r.choice([0, 0, 1, 2, 3, 5, 8, 12]), r.choice([0, 0, 1.1, 1.2, 1.3, 1.5])
    def times(names, by):
        return re.sub(r'\b(%s)(\s+)%s(\s*;)' % (names, NUMBER), lambda m: '%s%s%.6g%s' % (m[1], m[2], float(m[3])*by, m[4]), text)
    text = times(r'maxCellSize|boundaryCellSize|cellSize|minCellSize|refinementThickness|minGap\w*', size)
    text = times(r'maxFirstLayerThickness|targetLayerThickness', size*first)
    if layers:
        text = re.sub(r'\bnLayers(\s+)\d+', lambda m: 'nLayers%s%d' % (m[1], layers), text)
    if ratio:
        text = re.sub(r'\bthicknessRatio(\s+)' + NUMBER, lambda m: 'thicknessRatio%s%g' % (m[1], ratio), text)
    return text, 'cells x%.2f, first layer x%g, layers %s, ratio %s' % (size, first, layers or 'as they are', ratio or 'as it is')


def rows(path):
    try:
        with open(path) as f:
            return max(0, sum(1 for _ in f) - 1)
    except OSError:
        return 0


def mesh(args, combo, name, build, where):
    case = where / combo / name
    shutil.rmtree(case, ignore_errors=True)
    shutil.copytree(HERE / 'cases' / name, case)
    text, how = change(K.settings(name, combo), random.Random('%d %s %s' % (args.seed, combo, name)))
    (case / 'system/meshDict').write_text(text)
    env = dict(os.environ, OMP_NUM_THREADS=str(args.threads), LAYER_REPORT='0', CFMESH_TRACE_FLAT='1')
    extra = case / 'mesher.env'
    if extra.exists():
        env.update(l.strip().split('=', 1) for l in extra.read_text().split('\n') if '=' in l)
    start = time.time()
    subprocess.run(['nice', '-n', '10', 'bash', str(K.REPO / 'tests/tools/run_mesher.sh'), str(case), str(build), str(args.threads),
                    str(args.minutes), str(args.minutes)], env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    seconds = round(time.time() - start, 1)
    try:
        status = (case / 'STATUS').read_text().strip()
    except OSError:
        status = 'ERROR no STATUS'
    if status.startswith('FAIL') and not (case / 'squashedFaces.csv').exists():
        # (run_mesher.sh does not look for them on a mesh that fails checkMesh)
        subprocess.run(['bash', '-c', 'source "$(cat "$0/openfoam_bashrc")"; export LD_LIBRARY_PATH="$0/lib:$LD_LIBRARY_PATH"; exec "$0/bin/meshFaceTets"',
                        str(build)], cwd=case, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    try:
        log = (case / 'log.cartesianMesh').read_text(errors='replace')
    except OSError:
        log = ''
    found = dict(status=status, squashed=rows(case / 'squashedFaces.csv'), faceTets=rows(case / 'faceTetFailures.csv'), seconds=seconds, settings=how,
                 folded=sum(int(n) for n in re.findall(r'^Squashed faces after [^:]*: \d+, (\d+) folded away', log, re.M)),
                 left=re.findall(r'^  squashed face left .*$', log, re.M)[-4:])
    shutil.rmtree(case / 'constant/polyMesh', ignore_errors=True)
    if good(found):
        shutil.rmtree(case, ignore_errors=True)
    return found


def rank(found):
    return K.RANK[K.verdict(found['status'])[0]]


def good(found):
    return not found['squashed'] and rank(found) < K.RANK['FAIL']


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('seed', type=int)
    ap.add_argument('--build-dir', type=Path, default=K.WORK / 'build', help='directory with lib/ and bin/ (default: the build of run.py)')
    ap.add_argument('--against', type=Path, help='the build of an older version')
    ap.add_argument('--combos', default=','.join(K.COMBOS))
    ap.add_argument('--part', default='0/1')
    ap.add_argument('--jobs', type=int, default=max(1, (os.cpu_count() or 8)//3))
    ap.add_argument('--threads', type=int, default=2)
    ap.add_argument('--minutes', type=int, default=6, help='longest time for a run')
    ap.add_argument('--limit', type=float, default=1e9, help='seconds after which no new run starts')
    ap.add_argument('--work', type=Path, default=K.WORK / 'random')
    ap.add_argument('shape', nargs='*')
    args = ap.parse_intermixed_args()
    for build in filter(None, (args.build_dir, args.against)):
        for need in ('bin/cartesianMesh', 'bin/meshFaceTets', 'openfoam_bashrc'):
            if not (build / need).exists():
                sys.exit('no %s in %s: run tests/regression/run.py --build first' % (need, build))
    combos = args.combos.split(',')
    shapes = args.shape or sorted(p.name for p in (HERE / 'cases').iterdir() if p.is_dir())
    unknown = [c for c in combos if c not in K.COMBOS] + [n for n in shapes if not (HERE / 'cases' / n).is_dir()]
    if unknown:
        sys.exit('unknown: ' + ' '.join(unknown))
    k, n = map(int, args.part.split('/'))
    jobs = [(c, s) for s in shapes for c in combos]
    random.Random(args.seed).shuffle(jobs)
    jobs = jobs[k::n]
    name = 'seed%d' % args.seed + ('' if n == 1 else '-%dof%d' % (k, n))
    work = args.work / name
    start = time.time()
    done = []

    def one(job):
        if time.time() - start > args.limit:
            return None
        found = mesh(args, job[0], job[1], args.build_dir, work / 'new')
        if args.against and not good(found):
            found['before'] = mesh(args, job[0], job[1], args.against, work / 'before')
        done.append(job)
        if not good(found) or len(done) % 25 == 0:
            print('%d of %d after %.0f s%s' % (len(done), len(jobs), time.time() - start, '' if good(found) else '; to look at: ' + '/'.join(job)),
                  file=sys.stderr, flush=True)
        return found

    with ThreadPoolExecutor(args.jobs) as pool:
        found = {'/'.join(j): r for j, r in zip(jobs, pool.map(one, jobs)) if r}
    args.work.mkdir(parents=True, exist_ok=True)
    (args.work / (name + '.json')).write_text(json.dumps(found, indent=1, sort_keys=True) + '\n')
    print('%d of %d runs in %.0f s' % (len(found), len(jobs), time.time() - start))
    for c in combos:
        of = [r for key, r in found.items() if key.startswith(c + '/')]
        if of:
            kinds = collections.Counter(K.verdict(r['status'])[0] for r in of)
            print('%-13s %3d runs: %s; squashed faces folded away %d, left %d in %d runs; %.0f s each, longest %.0f' % (c, len(of),
                  ', '.join('%s %d' % (w, kinds[w]) for w in K.RANK if w in kinds), sum(r['folded'] for r in of), sum(r['squashed'] for r in of),
                  sum(r['squashed'] > 0 for r in of), sum(r['seconds'] for r in of)/len(of), max(r['seconds'] for r in of)))
    worse = 0
    for key, r in sorted(found.items()):
        if good(r):
            continue
        old = r.get('before')
        word = '' if not old else 'WORSE ' if rank(r) > rank(old) or r['squashed'] > old['squashed'] else 'better ' if rank(r) < rank(old) or r['squashed'] < old['squashed'] else 'as before '
        worse += word == 'WORSE ' or r['squashed'] > 0
        print('%s%s: %s%s [%s]' % (word, key, '%d SQUASHED, ' % r['squashed'] if r['squashed'] else '', r['status'][:150], r['settings']))
        if old:
            print('    before: %s%s' % ('%d squashed, ' % old['squashed'] if old['squashed'] else '', old['status'][:150]))
        for line in r['left']:
            print('    ' + line.strip()[:240])
    return 1 if worse else 0


if __name__ == '__main__':
    sys.exit(main())
