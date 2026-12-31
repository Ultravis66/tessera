#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""The levels of the cells of a mesh (physics/_levels.py) and the refiner that uses them (openfoam/levelRefiner): against the levels
OpenFOAM itself writes when it halves cells, on a 2D mesh, and in a short run across the border between two cell sizes; and the
refinement by the change from cell to cell (openfoam/levelRefiner/jumps.C) round a hot blob of gas.

    tests/solver/physics/refine_levels.py            needs OpenFOAM 14 (small meshes, half a minute)
    tests/solver/physics/refine_levels.py --run      also the run (needs the add-ons: tools/solver/openfoam/build.sh)"""
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / 'tools' / 'solver'))
sys.path.insert(0, str(REPO / 'tools' / 'summary'))
sys.path.insert(0, str(HERE))
os.environ['MESHER_OPENFOAM_VERSION'] = '14'
import numpy as np  # noqa: E402
import automatic  # noqa: E402
import setup as S  # noqa: E402
from layer_report import read_labels  # noqa: E402
from modules import FAIL, check  # noqa: E402
from physics import _levels as L  # noqa: E402
from physics import refine as REFINE  # noqa: E402

HEAD = 'FoamFile { format ascii; class dictionary; object %s; }\n'


def sh(case, commands):
    r = subprocess.run(['bash', '-c', 'source /opt/openfoam14/etc/bashrc; cd "%s" && ( %s ) >> log 2>&1' % (case, commands)])
    if r.returncode:
        print('\n'.join((case / 'log').read_text().splitlines()[-20:]))
    return r.returncode == 0


def block(case, n, sides='wall', turned=False):
    """A box of 1 m with n x n x n cells (sides: the type of its two z faces); turned: its cells pushed out of square."""
    shutil.rmtree(case, ignore_errors=True)
    (case / 'system').mkdir(parents=True)
    top = [(0, 0), (1, 0), (1.2, 0.9) if turned else (1, 1), (0.1, 1.1) if turned else (0, 1)]
    dz = 1.0 if n[2] > 1 else 1.0 / n[0]
    points = ' '.join('(%g %g %g)' % (x, y, z) for z in (0, dz) for x, y in top)
    (case / 'system' / 'blockMeshDict').write_text(HEAD % 'blockMeshDict' + '''
vertices ( %s );
blocks ( hex (0 1 2 3 4 5 6 7) (%d %d %d) simpleGrading (1 1 1) );
boundary ( left { type wall; faces ((0 4 7 3)); } right { type wall; faces ((2 6 5 1)); } bottom { type wall; faces ((1 5 4 0)); }
 top { type patch; faces ((3 7 6 2)); } back { type %s; faces ((0 3 2 1)); } front { type %s; faces ((4 5 6 7)); } );
''' % (points, *n, sides, sides))
    (case / 'system' / 'controlDict').write_text(HEAD % 'controlDict' + 'application foamRun; startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1; writeControl timeStep; writeInterval 1; writeFormat ascii;\n')
    (case / 'system' / 'fvSchemes').write_text(HEAD % 'fvSchemes' + 'ddtSchemes {} gradSchemes {} divSchemes {} laplacianSchemes {} interpolationSchemes {} snGradSchemes {}\n')
    (case / 'system' / 'fvSolution').write_text(HEAD % 'fvSolution')
    return sh(case, 'blockMesh')


def finer(case, *boxes):
    """OpenFOAM's own mesher halves the cells in the first box once, in the second twice, and writes the levels."""
    (case / 'system' / 'snappyHexMeshDict').write_text(HEAD % 'snappyHexMeshDict' + '''
castellatedMesh true; snap false; addLayers false; mergeTolerance 1e-6; debug 0;
geometry { %s }
castellatedMeshControls { maxLocalCells 100000; maxGlobalCells 200000; minRefinementCells 0; nCellsBetweenLevels 1; resolveFeatureAngle 30; features (); refinementSurfaces {}
 refinementRegions { %s } insidePoint (0.61 0.62 0.63); allowFreeStandingZoneFaces true; }
snapControls { nSmoothPatch 3; tolerance 2; nSolveIter 30; nRelaxIter 5; }
addLayersControls { relativeSizes true; layers {} expansionRatio 1; finalLayerThickness 0.3; minThickness 0.1; nGrow 0; featureAngle 30; nRelaxIter 3; nSmoothSurfaceNormals 1; nSmoothNormals 3; nSmoothThickness 10;
 maxFaceThicknessRatio 0.5; maxThicknessToMedialRatio 0.3; minMedianAxisAngle 90; nBufferCellsNoExtrude 0; nLayerIter 50; }
meshQualityControls { maxNonOrtho 180; maxBoundarySkewness -1; maxInternalSkewness -1; maxConcave 180; minVol -1e30; minTetQuality -1e30; minArea -1; minTwist -1; minDeterminant -1; minFaceWeight -1; minVolRatio -1; minTriangleTwist -1; nSmoothScale 4; errorReduction 0.75; }
''' % (' '.join('box%d { type box; min %s; max %s; }' % (i, lo, hi) for i, (lo, hi) in enumerate(boxes)),
       ' '.join('box%d { mode inside; level %d; }' % (i, i + 1) for i in range(len(boxes)))))
    return sh(case, 'snappyHexMesh -overwrite')


def number(case, name):
    return np.asarray(read_labels(case / 'constant' / 'polyMesh' / name))


def against_openfoam(root):
    for turned in (False, True):
        case = root / 'levels'
        what = 'cells out of square' if turned else 'cubes'
        made = block(case, (6, 6, 6), turned=turned) and finer(case, ('(-1 -1 -1)', '(0.5 2 2)'), ('(-1 -1 -1)', '(0.25 0.5 2)'))
        check(made, '%s: OpenFOAM halves a part of a box, and a part of that' % what)
        if not made:
            continue
        cell, point = number(case, 'cellLevel'), number(case, 'pointLevel')
        found = L.levels(*L.read(case))
        check(found is not None and np.array_equal(found[0], cell), '%s: the same level for each of the %d cells (%s)' % (what, len(cell), np.bincount(cell).tolist()))
        check(found is not None and found[2].all(), '%s: all of them can be split, also those beside smaller ones' % what)
        # (a point has the level OpenFOAM gave it, or an older one where the lattice of the box says so: what counts is which are corners)
        own, nei = number(case, 'owner'), number(case, 'neighbour')
        check(found is not None and L.splits(cell, point, *L.read(case)[1:]).all() and np.abs(found[0][own[:len(nei)]] - found[0][nei]).max() == 1, '%s: OpenFOAM\'s own levels pass the same test' % what)
        plain = L.splits(np.zeros(len(cell), int), np.zeros(len(point), int), *L.read(case)[1:])
        check(0 < (~plain).sum() < len(cell), '%s: without levels %d cells could not be split' % (what, (~plain).sum()))
    case = root / 'even'
    check(block(case, (4, 4, 4)) and L.levels(*L.read(case)) is None, 'cells of one size: no levels are written')


def two_d(root):
    case = root / 'flat'
    check(block(case, (8, 8, 1), 'empty'), 'a 2D mesh')
    before = (case / 'constant' / 'polyMesh' / 'boundary').read_text()
    m = S.load(case)
    for path, v in [('physics.flow', 'vof'), ('physics.sigma', 0.07), ('boundaries.top.role', 'atmosphere')]:
        m = S.set_value(case, m, path, v)
    step = automatic.capillary_step(S.Ctx(case, m))
    m = S.set_value(case, S.set_value(case, m, 'px.refine.on', True), 'px.refine.levels', 2)
    ctx = S.Ctx(case, m)
    check(not [p for p in S.problems(case, m) if p['level'] == 'error' and 'refine' in p['where']], 'a 2D mesh can be refined')
    check(abs(automatic.capillary_step(ctx) / step - 0.125) < 0.01, 'the time step for the surface tension is that of the refined cells: %.2g s, not %.2g' % (automatic.capillary_step(ctx), step))
    S.write(case, m)
    mesh = (case / 'constant' / 'polyMesh' / 'boundary').read_text()
    check(mesh.count('symmetry;') == 2 and not re.search(r'type\s+empty', mesh) and re.search(r'front\s*\{\s*type\s+symmetry;', (case / '0' / 'U').read_text()), 'its two sides are symmetry planes then')
    S.write(case, m)
    check((case / 'constant' / 'polyMesh' / 'boundary').read_text() == mesh, 'written again: nothing changes')
    S.write(case, S.set_value(case, m, 'px.refine.on', False))
    check((case / 'constant' / 'polyMesh' / 'boundary').read_text() == before and re.search(r'front\s*\{\s*type\s+empty;', (case / '0' / 'U').read_text()), 'switched off: the 2D mesh as it was')


def water(case):
    """Water in the lower left corner of the box, falling over the border between two cell sizes."""
    m = S.load(case)
    for path, v in [('physics.flow', 'vof'), ('physics.turbulence', 'laminar'), ('physics.sigma', 0), ('boundaries.top.role', 'atmosphere'), ('initial.fill', 'none'), ('initial.regions', 1),
                    ('initial.region1.shape', 'box'), ('initial.region1.fluid', 'phase1'), ('initial.region1.min', [-1, -1, -1]), ('initial.region1.max', [0.4, 0.6, 2]), ('px.refine.on', True),
                    ('px.refine.levels', 2), ('px.refine.every', 2)]:
        m = S.set_value(case, m, path, v)
    return m


def files(root):
    case = root / 'water'
    block(case, (6, 6, 6)), finer(case, ('(-1 -1 -1)', '(0.5 2 2)'))
    for f in L.FILES + ('level0Edge', 'refinementHistory'):
        (case / 'constant' / 'polyMesh' / f).unlink(missing_ok=True)
    m = water(case)
    if not REFINE.leveled(S.Ctx(case, m)):
        print('  the refiner is not built (tools/solver/openfoam/build.sh): the rest is left out')
        return None
    S.write(case, m)
    d = (case / 'constant' / 'dynamicMeshDict').read_text()
    check('levelRefiner' in d and len(number(case, 'cellLevel')) == len(np.unique(number(case, 'owner'))) and number(case, 'cellLevel').max() == 1, 'the levels are written beside the mesh, and the refiner that knows them is used')
    g = REFINE.grid(S.Ctx(case, m))
    check(g['splits'] == g['cells'] and abs(g['size'] - 1 / 6) < 1e-3 and REFINE.finest(S.Ctx(case, m)) < 0.042, 'the form: %d cells in levels %s, 167 mm at level 0, 42 mm at level 2' % (g['cells'], g['levels']))
    kept = (case / 'constant' / 'polyMesh' / 'cellLevel').stat().st_mtime_ns
    S.write(case, m)
    check((case / 'constant' / 'polyMesh' / 'cellLevel').stat().st_mtime_ns == kept, 'written again: they are not worked out twice')
    S.write(case, S.set_value(case, m, 'px.refine.on', False))
    check(not any(f.exists() for f in L.paths(case)), 'switched off: they are gone')
    S.write(case, m)
    return case, m


def run(case, m):
    m['run'].update(writeFormat='ascii', endTime=0.2, writeInterval=0.1, deltaT=1e-3, cores=1)
    S.write(case, m)
    (case / 'log').unlink(missing_ok=True)
    ok = sh(case, 'setFields && timeout 100 foamRun')
    log = (case / 'log').read_text()
    share = [float(x) for x in re.findall(r'Phase-1 volume fraction = ([\d.e+-]+)', log)]
    check(ok and share and abs(share[-1] / share[0] - 1) < 1e-3, 'water over the border: the run goes through, the water is kept (%s)' % (['%.6g' % x for x in (share[0], share[-1])] if share else 'nothing'))
    last = max((d for d in case.iterdir() if re.match(r'^0\.\d+$', d.name)), key=lambda d: float(d.name), default=None)
    if last is None or not (last / 'polyMesh' / 'faces').exists():
        return check(False, 'the refined mesh is saved')
    other = case.parent / 'last'
    shutil.rmtree(other, ignore_errors=True)
    shutil.copytree(last / 'polyMesh', other / 'constant' / 'polyMesh')
    points, off, con, own, nei = L.read(other)
    if not (last / 'polyMesh' / 'points').exists():
        return check(False, 'the refined mesh is complete')
    level = number(other, 'cellLevel')
    size = L.longest(np.arange(len(level)), points, off, con, own, nei)
    ratio = np.maximum(size[own[:len(nei)]] / size[nei], size[nei] / size[own[:len(nei)]]).max()
    check(ratio < 2.01 and level.max() == 2 and abs(size.min() - 1 / 24) < 1e-3, '%d cells, the smallest %.0f mm, no cell more than %.1f times its neighbour' % (len(level), 1000 * size.min(), ratio))


def blob(root, cores, box=False):
    """Gas of 900 K in a square in the middle of gas of 300 K, both at rest: fine cells at its rim only, and they stay as they are.
    With a box round its left half: fine cells there only."""
    case = root / ('blob%d%s' % (cores, '_box' if box else ''))
    n = 32
    block(case, (n, n, 1), 'empty')
    m = S.load(case)
    for path, v in [('physics.flow', 'compressible'), ('physics.turbulence', 'laminar'), ('physics.time', 'transient'), ('boundaries.top.role', 'pressureOutlet'), ('boundaries.top.p', 1e5),
                    ('initial.p', 1e5), ('initial.T', 300.0), ('initial.U', [0, 0, 0]), ('px.refine.on', True), ('px.refine.levels', 2), ('px.refine.every', 2)]:
        m = S.set_value(case, m, path, v)
    ctx = S.Ctx(case, m)
    if not REFINE.jumps(ctx):
        return check(False, 'the refiner is there but knows no changes from cell to cell: build it again (tools/solver/openfoam/build.sh)')
    paths = lambda model: [f['path'] for s in S.form(case, model)['sections'] if s['id'] == 'refine' for f in s['fields']]      # noqa: E731
    steep = S.set_value(case, m, 'px.refine.field', 'steep rho')
    if cores == 1:
        check(REFINE.values(ctx)['field'] == 'jump rho U' and 'px.refine.jump' in paths(m) and 'px.refine.lower' not in paths(m), 'a gas: refined by the change of density and velocity, one limit to set')
        check('px.refine.jump' not in paths(steep) and 'px.refine.lower' in paths(steep), 'by a gradient: two limits')
    if box:
        check('px.refine.boxMin' not in paths(m) and 'px.refine.box' not in paths(steep), 'the corners of the box are there with the box only')
        m = S.set_value(case, m, 'px.refine.box', True)
        low, high = REFINE.corners(S.Ctx(case, m))
        check('px.refine.boxMin' in paths(m) and low[:2] == [0, 0] and high[:2] == [1, 1], 'a box: the whole mesh until its corners are set')
        m = S.set_value(case, m, 'px.refine.boxMax', [0.5, 1.0, high[2]])
    m = S.set_value(case, m, 'px.refine.field', 'jump rho')         # (nothing moves yet: the density alone says where)
    m['run'].update(writeFormat='ascii', endTime=0.002, writeInterval=0.002, deltaT=1e-5, cores=cores)
    S.write(case, m)
    middle = [(i + 0.5) / n for i in range(n)]
    hot = ' '.join('900' if 0.3 < x < 0.7 and 0.3 < y < 0.7 else '300' for y in middle for x in middle)
    f = case / '0' / 'T'
    f.write_text(re.sub(r'internalField\s+uniform\s+\S+;', lambda _: 'internalField nonuniform List<scalar> %d ( %s );' % (n * n, hot), f.read_text()))
    ok = sh(case, 'timeout 100 foamRun' if cores == 1 else 'decomposePar && timeout 100 mpirun --allow-run-as-root --oversubscribe -np %d foamRun -parallel && reconstructPar' % cores)
    log = (case / 'log').read_text()
    counts = [int(x) for x in re.findall(r'(?:Refined|Unrefined) from \d+ to (\d+) cells', log)]
    last = case / '0.002' / 'polyMesh'
    done = bool(ok and (last / 'faces').exists() and counts)
    check(done, 'a hot blob, %d process%s: the run goes through' % (cores, '' if cores == 1 else 'es'))
    if not done:
        return None
    other = case.parent / 'blob_last'
    shutil.rmtree(other, ignore_errors=True)
    shutil.copytree(last, other / 'constant' / 'polyMesh')
    level = number(other, 'cellLevel')
    points, off, con, own, nei = L.read(other)
    where = np.zeros((len(level), 3))
    for ids in (own, nei):
        for k in range(3):
            np.add.at(where[:, k], ids, np.add.reduceat(points[con][:, k], off[:-1])[:len(ids)] / np.diff(off)[:len(ids)])
    faces = np.bincount(own, minlength=len(level)) + np.bincount(nei, minlength=len(level))
    x, y = (where[:, :2] / faces[:, None]).T
    rim = np.maximum(abs(x - 0.5), abs(y - 0.5))
    if box:
        at = abs(rim - 0.1875) < 0.012
        check(level[at & (x < 0.45)].min() == 2 and level[x > 0.6].max() == 0, '... fine cells at the rim inside the box, none outside (%d cells)' % len(level))
        return len(level)
    check(level[abs(rim - 0.1875) < 0.012].min() == 2 and level[rim < 0.06].max() == 0 and level[rim > 0.42].max() == 0, '... fine cells at the rim, none in the middle of the blob or far from it (%s)' % np.bincount(level).tolist())
    looked = len(re.findall(r'cells for refinement out of', log))
    check(len(counts) <= 4 and looked > 10, '... and they stay: %d changes (%s cells), the mesh looked at %d times' % (len(counts), counts, looked))
    return len(level)


def blown(root):
    """Hot gas blown in at the bottom, the load balanced between processes (OpenFOAM stopped when it moved an inlet with a speed normal to its faces)."""
    case = root / 'blown'
    block(case, (24, 24, 1), 'empty')
    m = S.load(case)
    for path, v in [('physics.flow', 'compressible'), ('physics.turbulence', 'laminar'), ('physics.time', 'transient'), ('boundaries.top.role', 'pressureOutlet'), ('boundaries.top.p', 1e5),
                    ('boundaries.bottom.role', 'velocityInlet'), ('boundaries.bottom.speed', 2.0), ('boundaries.bottom.T', 600.0), ('initial.p', 1e5), ('initial.T', 300.0), ('initial.U', [0, 0, 0]),
                    ('px.refine.on', True), ('px.refine.levels', 1), ('px.refine.every', 2), ('px.refine.balance', True), ('px.refine.balanceEvery', 3)]:
        m = S.set_value(case, m, path, v)
    if not REFINE.jumps(S.Ctx(case, m)):
        return
    m['run'].update(endTime=0.01, writeInterval=0.01, deltaT=5e-4, cores=4)
    S.write(case, m)
    ok = sh(case, 'decomposePar && timeout 100 mpirun --allow-run-as-root --oversubscribe -np 4 foamRun -parallel')
    text = (case / 'log').read_text()
    moved = len(re.findall(r'Redistributing mesh', text))
    check(ok and moved > 0, 'gas blown in, 4 processes: goes through, cells moved between the processes %d times' % moved)
    # after a move the fluxes through the faces must be made anew, also where no cell was split in that step
    after = [t for t in re.split(r'^ExecutionTime', text, flags=re.M) if 'Redistributing mesh' in t]
    alone = [t for t in after if not re.search(r'^(Refined|Unrefined) from', t, re.M)]
    check(alone and all('Solving for pcorr' in t for t in after), '... the face fluxes are corrected after each of them, %d times without a split cell' % len(alone))


def main():
    root = Path(tempfile.mkdtemp(prefix='refine_levels_'))
    try:
        against_openfoam(root)
        two_d(root)
        made = files(root)
        if made and '--run' in sys.argv:
            run(*made)
            one, two = (blob(root, n) for n in (1, 2))
            blown(root)
            blob(root, 1, box=True)
            check(one and one == two, 'the same mesh on one and on two processes (%s and %s cells)' % (one, two))
    finally:
        shutil.rmtree(root, ignore_errors=True)
    print('%d failure%s' % (len(FAIL), '' if len(FAIL) == 1 else 's'))
    return 1 if FAIL else 0


if __name__ == '__main__':
    sys.exit(main())
