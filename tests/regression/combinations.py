#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Every regression shape with every wall treatment and layer method that can go together.

    tests/regression/combinations.py [--build-dir DIR] [--combos a,b] [--jobs N] [--threads N] [--update] [case ...]

run.py meshes each case the way its meshDict asks, and compares the mesh to the last bit. This one takes the same
shapes through all seven combinations (cut cells with no layers, offset layers, the constraint planner, legacyEnhanced;
snapped with no layers, the planner, legacyEnhanced) and compares the verdict: checkMesh, the mesher's own check of the
walls, missing patches and layers, as run_mesher.sh writes them to STATUS. The meshes may differ from the last time as
long as they are as good.

Expected verdicts are in combinations.json. A run that is worse, or that takes more than twice as long (and 30 s more),
is listed, and so is one that leaves a face squashed to a line (checkMesh says nothing of those); the exit code is 1. --update writes the verdicts found. Shapes that have no layers of their own get three
on their walls, offset layers with a first one a tenth of a cell high. Some verdicts are not PASS: a sheet that must be refused, angles too small for snapped cells, thin rims
that sheet layers cannot follow. The reason is in STATUS and in the log of the run.

Environment: as run.py. The build is the one that `run.py --build` makes, or --build-dir with lib/ and bin/.
"""
import argparse, json, os, re, shutil, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
OFV = os.environ.get('OPENFOAM_VERSION', '13')
WORK = Path(os.environ.get('CFMESH_TEST_WORK', str(REPO / 'work' / ('regression' if OFV == '13' else 'regression-of' + OFV))))
EXPECTED = HERE / 'combinations.json'
COMBOS = {
    'cut_none': (True, None), 'cut_offset': (True, 'offsetLayers'),
    'cut_planner': (True, 'constraintPlanner'), 'cut_legacyE': (True, 'legacyEnhanced'),
    'snap_none': (False, None), 'snap_planner': (False, 'constraintPlanner'), 'snap_legacyE': (False, 'legacyEnhanced'),
    'snap_offset': (False, 'offsetLayers')}
# walls that get layers in shapes whose own case has none
WALLS = {
    'asmoOctree': ['"defaultFaces.*"'], 'blade_on_slab_seam_cut_cells': ['blade'],
    'block_joined_to_boundary_snapped': ['floor', 'blk0', 'blk1'], 'slot_beside_boundary_cut_cells': ['floor', 'blk0'], 'bunnyOctree': ['VOLUME_SURFACE'],
    'crossing_bodies_snapped': ['block', 'bar', 'post'], 'cylinder_rim_cut_cells': ['".*"'], 'cylinder_rim_off_plane': ['wall'], 'gap_clamp_long_shaft': ['clamp', 'shaft'],
    'gap_sheet_kept': ['sheet'], 'intakePortOctree': ['"patch.*"'], 'propeller_cut_cells': ['rotor'],
    'sawOctree': ['"patch.*"'], 'seal_channel': ['duct'], 'seal_clamp_snapped': ['clamp', 'shaft'],
    'seal_corner': ['ell', 'nest'], 'seal_hole': ['block'], 'seal_lid_snapped': ['cup', 'lid'],
    'seal_spheres': ['ballA', 'ballB'], 'shards_touching_along_a_line': ['b0', 'b1'],
    'spheres_packed_in_box': ['spheres'], 'thin_disc_rim_along_grid': ['blade']}
# from good to bad
RANK = {'PASS': 0, 'REVIEW': 1, 'FAIL': 2, 'ERROR': 3, 'TIMEOUT': 4}


def first_height(text):
    """A first layer of a tenth of the smallest cell asked for. Offset layers have no height of their own choice: without
    this the mesher warns, builds none, and the run says nothing about them."""
    sizes = [float(x) for x in re.findall(r'^[^/\n]*?\b(?:cellSize|boundaryCellSize)\s+([0-9.eE+-]+)\s*;', text, re.M)]
    return 0.1*min(sizes or [float(re.search(r'\bmaxCellSize\s+([0-9.eE+-]+)', text).group(1))])


def settings(name, combo):
    """The meshDict of a case with the wall treatment and the layer method of a combination."""
    cut, layers = COMBOS[combo]
    text = (HERE / 'cases' / name / 'system/meshDict').read_text()
    has = re.search(r'^boundaryLayers', text, re.M)
    text += '\n// -- %s\ncutCell { enabled %s; }\n' % (combo, 'yes' if cut else 'no')
    if layers is None:
        return text + ('#remove boundaryLayers\n' if has else '')
    first = 'maxFirstLayerThickness %.4g; ' % first_height(text) if layers == 'offsetLayers' else ''
    if has:
        own = re.search(r'\bpatchBoundaryLayers\s*\{(.*)', text, re.S)
        bare = [w for w, body in re.findall(r'(\S+)\s*\{([^{}]*\bnLayers\b[^{}]*)\}', own.group(1) if own else '')
                if 'maxFirstLayerThickness' not in body]
        more = 'patchBoundaryLayers { %s } ' % ' '.join('%s { %s}' % (w, first) for w in bare) if first and bare else ''
        return text + 'boundaryLayers { boundaryLayerArchitecture %s; %s}\n' % (layers, more)
    walls = ' '.join('%s { nLayers 3; thicknessRatio 1.2; %s}' % (w, first) for w in WALLS.get(name, ['body']))
    return text + 'boundaryLayers { boundaryLayerArchitecture %s; patchBoundaryLayers { %s } }\n' % (layers, walls)


def verdict(status):
    """'REVIEW(layers) cells=...' -> ('REVIEW', 'REVIEW(layers)')"""
    first = status.split()[0].rstrip(':') if status.split() else 'ERROR'
    kind = first.split('(')[0]
    return (kind if kind in RANK else 'ERROR'), first


def run(combo, name, args):
    case = WORK / 'combinations' / combo / name
    shutil.rmtree(case, ignore_errors=True)
    shutil.copytree(HERE / 'cases' / name, case)
    (case / 'system/meshDict').write_text(settings(name, combo))
    env = dict(os.environ, OMP_NUM_THREADS=str(args.threads))
    extra = case / 'mesher.env'
    if extra.exists():
        env.update(l.strip().split('=', 1) for l in extra.read_text().split('\n') if '=' in l)
    start = time.time()
    subprocess.run(['bash', str(REPO / 'tests/tools/run_mesher.sh'), str(case), str(args.build_dir), str(args.threads),
                    str(args.minutes), '10'], env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    try:
        status = (case / 'STATUS').read_text().strip()
    except OSError:
        status = 'ERROR'
    try:
        with open(case / 'squashedFaces.csv') as rows:
            squashed = sum(1 for _ in rows) - 1
    except OSError:
        squashed = 0
    if not args.keep:
        shutil.rmtree(case / 'constant/polyMesh', ignore_errors=True)
    return squashed, dict(verdict=verdict(status)[1], seconds=round(time.time() - start, 1))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--build-dir', type=Path, default=WORK / 'build', help='directory with lib/ and bin/ (default: the build of run.py)')
    ap.add_argument('--combos', default=','.join(COMBOS))
    ap.add_argument('--jobs', type=int, default=max(1, (os.cpu_count() or 8) // 3))
    ap.add_argument('--threads', type=int, default=2)
    ap.add_argument('--minutes', type=int, default=20)
    ap.add_argument('--keep', action='store_true', help='keep the meshes')
    ap.add_argument('--update', action='store_true', help='write the verdicts to combinations.json')
    ap.add_argument('case', nargs='*')
    args = ap.parse_args()
    if not (args.build_dir / 'bin/cartesianMesh').exists():
        sys.exit('no mesher in %s: run tests/regression/run.py --build first' % args.build_dir)
    # (without it every sound mesh came out as REVIEW(incomplete), and was written as the verdict expected)
    if not (args.build_dir / 'bin/meshFaceTets').exists():
        sys.exit('no meshFaceTets in %s, which the verdict needs: build it, or run tests/regression/run.py --build' % args.build_dir)
    # (run_mesher.sh reads there which OpenFOAM the build is for)
    if not (args.build_dir / 'openfoam_bashrc').exists():
        (args.build_dir / 'openfoam_bashrc').write_text(os.environ.get('OPENFOAM_BASHRC', '/opt/openfoam%s/etc/bashrc' % OFV) + '\n')
    names = args.case or sorted(p.name for p in (HERE / 'cases').iterdir() if p.is_dir())
    combos = args.combos.split(',')
    unknown = [c for c in combos if c not in COMBOS] + [n for n in names if not (HERE / 'cases' / n).is_dir()]
    if unknown:
        sys.exit('unknown: ' + ' '.join(unknown))
    expected = json.loads(EXPECTED.read_text()) if EXPECTED.exists() else {}
    jobs = [(c, n) for c in combos for n in names]
    worse = 0
    found = {}
    with ThreadPoolExecutor(args.jobs) as pool:
        for (combo, name), (squashed, r) in zip(jobs, pool.map(lambda j: run(j[0], j[1], args), jobs)):
            key = combo + '/' + name
            found[key] = r
            old = expected.get(key)
            rank = RANK[verdict(r['verdict'])[0]]
            if squashed > 0:
                worse += 1
                print('%-12s %-60s %d faces squashed to a line' % ('SQUASHED', key, squashed), flush=True)
            if old is None:
                word = 'new'
            elif rank > RANK[verdict(old['verdict'])[0]]:
                word = 'WORSE'
            elif r['seconds'] > 2 * old['seconds'] and r['seconds'] > old['seconds'] + 30:
                word = 'SLOWER'
            elif r['verdict'] != old['verdict']:
                word = 'better' if rank < RANK[verdict(old['verdict'])[0]] else 'other reason'
            else:
                continue
            worse += word in ('WORSE', 'SLOWER')
            print('%-12s %-60s %s, %.0f s%s' % (word, key, r['verdict'], r['seconds'],
                  ' (was %s, %.0f s)' % (old['verdict'], old['seconds']) if old else ''), flush=True)
    for combo in combos:
        kinds = [verdict(found[combo + '/' + n]['verdict'])[0] for n in names]
        print('%-12s %s' % (combo, ', '.join('%s %d' % (k, kinds.count(k)) for k in RANK if k in kinds)))
    if args.update:
        expected.update(found)
        EXPECTED.write_text('{\n' + ',\n'.join('%s: %s' % (json.dumps(k), json.dumps(expected[k])) for k in sorted(expected)) + '\n}\n')
        print('wrote', EXPECTED)
    return 1 if worse else 0


if __name__ == '__main__':
    sys.exit(main())
