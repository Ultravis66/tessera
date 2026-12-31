# SPDX-License-Identifier: GPL-3.0-or-later
"""Extract two VP1304 blade-foot pieces from the retained OpenFOAM 14 run 4 mesh."""

import hashlib
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

REPO = Path(__file__).resolve().parents[3]
for folder in ('summary', 'post', 'solver'):
    sys.path.insert(0, str(REPO / 'tools' / folder))

from layer_report import Mesh  # noqa: E402
from turbo import internal_field  # noqa: E402

PEAK = np.array([-0.018910512, -0.028465706, -0.024132005])
# Bounds on cell centres in mm. Chosen for cut topology and skewness before solving.
BOXES = {
    'inner': (-29.5, -8.4, -38.6, -18.0, -34.7, -15.0),
    'outer': (-32.6, -2.8, -41.7, -14.0, -39.3, -9.8),
}
MESH_FILES = ('boundary', 'points', 'owner', 'neighbour', 'faces')
SOURCE = {
    'boundary': '024f6c64b1b4e458ac54131716e6445c6cb38647fb5ac4491746aa62cbc1b515',
    'points': 'cbb17296baf380107c29a4191af1544b0c06ed5123a3e550de20bf3e5795ab66',
    'owner': 'c06d86c9f74720b87878c2b66e40cddb0e90874f40d6312c6a17b59255818c6e',
    'neighbour': '5eb24fcfdf2387f5bd660e3674bbbb5e9e36f834b843216b2b532849d58a9f96',
    'faces': '0f3217c90a6d8df4febdeaa1b5c63c4850b45e52c53121366ae18142eeba6717',
}
CONTROL = """FoamFile { format ascii; class dictionary; object controlDict; }
startFrom startTime;
startTime 0;
stopAt endTime;
endTime 150;
deltaT 1;
writeInterval 150;
writePrecision 15;
writeFormat binary;
"""


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda: f.read(1048576), b''):
            h.update(b)
    return h.hexdigest()


def execute(case, log, *cmd):
    with (case / log).open('w') as f:
        subprocess.run(cmd, cwd=case, stdout=f, stderr=subprocess.STDOUT, check=True)


def dictionaries(source, case):
    system = case / 'system'
    system.mkdir()
    for name in ('fvSolution', 'fvSchemes'):
        shutil.copyfile(source / 'system' / name, system / name)
    (system / 'controlDict').write_text(CONTROL)


def subset(source, work):
    """Let OpenFOAM read the large grid once. Only the new time holds a subset."""
    pm = work / 'constant/polyMesh'
    pm.mkdir(parents=True)
    for key, checksum in SOURCE.items():
        original = source / 'constant/polyMesh' / key
        if digest(original) != checksum:
            raise ValueError(f'{original} differs from the VP1304 run 4 grid')
        (pm / key).symlink_to(original)
    dictionaries(source, work)
    (work / 'system/subsetMeshDict').write_text("""
FoamFile { format ascii; class dictionary; object subsetMeshDict; }
zone { type box; box (-0.036 -0.046 -0.042) (0 -0.010 -0.006); }
""")
    execute(work, 'log.subset', 'subsetMesh', '-noFields', '-resultTime', '1')
    for key in SOURCE:
        (pm / key).unlink()
    pm.rmdir()
    (work / '1/polyMesh').rename(pm)
    (work / '1').rmdir()
    execute(work, 'log.centres', 'foamPostProcess', '-func', 'writeCellCentres')
    mesh = Mesh(work, area_centres=True)
    return mesh, internal_field(work / 'constant/C', mesh.nCells)


def write_list(path, kind, *arrays):
    # OpenFOAM 14, double precision and 32-bit labels.
    with path.open('wb') as out:
        out.write(f'FoamFile\n{{\n format binary;\n class {kind};\n object {path.name};\n}}\n'.encode())
        for v in arrays:
            out.write(f'\n{len(v)}\n('.encode())
            out.write(v.astype('<f8' if path.name == 'points' else '<i4').tobytes())
            out.write(b')\n')


def crop(pm, m, centres, box):
    """Keep whole cells connected to the old peak. Open the cut without moving vertices."""
    lo, hi = np.asarray(box[::2]) * 1e-3, np.asarray(box[1::2]) * 1e-3
    keep = np.all((centres > lo) & (centres < hi), axis=1)
    a, b = m.own[:m.nInt], m.nei
    both = keep[a] & keep[b]
    graph = coo_matrix((np.ones(both.sum()), (a[both], b[both])), shape=(m.nCells, m.nCells))
    _, component = connected_components(graph, directed=False)
    d = np.linalg.norm(centres - PEAK, axis=1)
    if d.min() > 1e-9 or not keep[d.argmin()]:
        raise ValueError('Missing original spike cell')
    keep = component == component[d.argmin()]
    if keep[m.own[m.patch('oldInternalFaces')['start']:]].any():
        raise ValueError('Cut reached the edge of the intermediate subset')
    cells = np.flatnonzero(keep)
    internal = np.flatnonzero(keep[a] & keep[b])
    cut = np.flatnonzero(keep[a] != keep[b])
    flip = np.zeros(m.nFaces, bool)
    flip[cut] = ~keep[a[cut]]
    fc = m.fCentre[cut]
    nx = m.fArea[cut, 0] / m.fMag[cut] * np.where(flip[cut], -1., 1.)
    inlet = (fc[:, 0] > hi[0] - .002) & (nx > .99999)
    outlet = (fc[:, 0] < lo[0] + .002) & (nx < -.99999)
    openings = {'inlet': cut[inlet], 'outlet': cut[outlet], 'farfield': cut[~(inlet | outlet)]}
    groups, patches = [internal], []
    start = len(internal)
    for p in m.patches:
        name = p['name']
        if name == 'oldInternalFaces':
            continue
        if p['type'] == 'wall':
            faces = np.arange(p['start'], p['start'] + p['n'])
            idx = faces[keep[m.own[faces]]]
        else:
            idx = openings[name]
        groups.append(idx)
        patches.append(f"{name}\n{{\n    type {p['type']};\n    nFaces {len(idx)};\n    startFace {start};\n}}")
        start += len(idx)

    # Retain internal ordering. Exposed neighbour faces reverse winding around vertex zero.
    faces = np.concatenate(groups)
    owner = m.own.copy()
    owner[flip] = b[flip[:m.nInt]]
    offsets = np.r_[0, np.cumsum(m.fSize[faces])]
    orig = np.repeat(faces, m.fSize[faces])
    k = np.arange(offsets[-1]) - np.repeat(offsets[:-1], m.fSize[faces])
    k = np.where(flip[orig], (-k) % m.fSize[orig], k)
    pts, links = np.unique(m.fIdx[m.fOff[orig] + k], return_inverse=True)
    write_list(pm / 'points', 'vectorField', m.P[pts])
    write_list(pm / 'faces', 'faceCompactList', offsets, links)
    write_list(pm / 'owner', 'labelList', np.searchsorted(cells, owner[faces]))
    write_list(pm / 'neighbour', 'labelList', np.searchsorted(cells, b[internal]))
    (pm / 'boundary').write_text('FoamFile { format ascii; class polyBoundaryMesh; object boundary; }\n'
                                 + str(len(patches)) + '\n(\n' + '\n'.join(patches) + '\n)\n')
    return centres[cells]


def prepare(source, out, names):
    with tempfile.TemporaryDirectory(dir=out) as scratch:
        m, centres = subset(source, Path(scratch))
        for name in names:
            case = out / name
            pm = case / 'constant/polyMesh'
            pm.mkdir(parents=True)
            expected = crop(pm, m, centres, BOXES[name])
            dictionaries(source, case)
            execute(case, 'log.check', 'checkMesh')
            check = (case / 'log.check').read_text()
            if 'Mesh OK.' not in check or 'Number of regions: 1 (OK)' not in check or 'shared edge' in check:
                raise ValueError(f'Invalid cut, see {case}/log.check')
            execute(case, 'log.all', 'checkMesh', '-allTopology', '-allGeometry', '-writeSets')
            execute(case, 'log.centres', 'foamPostProcess', '-func', 'writeCellCentres')
            actual = internal_field(case / 'constant/C', len(expected))
            np.testing.assert_allclose(actual, expected, atol=1e-13, rtol=0)
            print(name, len(actual), 'cells. Ordinary check passed.', flush=True)
