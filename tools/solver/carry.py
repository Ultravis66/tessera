#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""A result on another mesh of the same domain as the start of a run (Starting values, "Initialise from the result of").

    carry.py <case> <source case> [time]

Each cell of <case> takes the values of the source cell whose centre is nearest, for every field of 0/ the source has
(turbulence fields turned into the ones of this case's model, setup.turbulence_source); the boundary conditions stay the
case's own. Called by the run script before the mesh is split (run.py). 14 million cells onto 14 million: about two minutes.

Near a wall the nearest centre lies in the neighbouring column of cells at about the same height, so a boundary layer comes over
as a boundary layer. The domain of <case> may be the larger one, round the same walls: its cells beyond the source take the values
at the source's edge. The face fluxes are not taken: the solver makes them from the velocity, and the first pressure solves put
the continuity right."""
import re
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / 'summary')]


def wall_box(case, P, off, idx):
    """(lowest, highest corner) of the walls of a case, by the role its setup gives the patches; None without walls."""
    import numpy as np
    import setup as S
    roles = {k for k, v in S.load(case)['boundaries'].items() if v.get('role') == 'wall'}
    lo, hi = np.full(3, np.inf), np.full(3, -np.inf)
    text = (Path(case) / 'constant' / 'polyMesh' / 'boundary').read_text()
    for name, body in re.findall(r'\n\s*([^\s{}();]+)\s*\{([^}]*)\}', text):
        q = {k: re.search(r'\b%s\s+(\d+);' % k, body) for k in ('startFace', 'nFaces')}
        if name in roles and all(q.values()) and int(q['nFaces'].group(1)):
            a = int(q['startFace'].group(1))
            p = P[idx[off[a]:off[a + int(q['nFaces'].group(1))]]]
            lo, hi = np.minimum(lo, p.min(0)), np.maximum(hi, p.max(0))
    return (lo, hi) if np.isfinite(lo).all() else None


def centres(case, box=None):
    """The cell centres of a mesh as OpenFOAM works them out (primitiveMesh: faces from their triangles, cells from the
    pyramids over their faces), read without it: nothing is written into the source. An estimate would not do: in the
    thin cells at a wall a small error is a whole layer. The list box gets the extent of the walls (wall_box)."""
    import numpy as np
    from layer_report import read_labels
    from surface_fidelity import read_faces_flat, read_list
    pm = Path(case) / 'constant' / 'polyMesh'
    P = np.asarray(read_list(pm / 'points', 'points'), float)
    off, idx = read_faces_flat(pm / 'faces')
    if box is not None:
        box.append(wall_box(case, P, off, idx))
    own, nei = read_labels(pm / 'owner'), read_labels(pm / 'neighbour')
    if len(nei) and nei.min() < 0:                  # written for every face, -1 on the boundary
        nei = nei[:int(np.argmax(nei < 0))]
    n, part = len(off) - 1, 1000000
    fc, area = np.empty((n, 3)), np.empty((n, 3))
    for a in range(0, n, part):
        o = off[a:min(a + part, n) + 1]
        size, first, q = np.diff(o), o[:-1] - o[0], P[idx[o[0]:o[-1]]]
        mean = np.add.reduceat(q, first, axis=0) / size[:, None]
        q -= np.repeat(mean, size, axis=0)          # (relative to the mean point: no digits lost far from the origin)
        after = np.arange(1, len(q) + 1)
        after[first + size - 1] = first
        w = q[after]
        tri = np.stack([q[:, i] * w[:, j] - q[:, j] * w[:, i] for i, j in ((1, 2), (2, 0), (0, 1))], axis=1)
        s = np.add.reduceat(tri, first, axis=0)
        unit = s / np.maximum(np.linalg.norm(s, axis=1), 1e-300)[:, None]
        weight = (tri * np.repeat(unit, size, axis=0)).sum(axis=1)
        total = np.add.reduceat(weight, first)
        shift = np.add.reduceat((q + w) * weight[:, None], first, axis=0) / np.maximum(total, 1e-300)[:, None] / 3
        fc[a:a + len(s)] = mean + np.where((total > 1e-300)[:, None], shift, 0)
        area[a:a + len(s)] = s / 2
    del P, idx, off
    cells = int(max(own.max(), nei.max() if len(nei) else 0)) + 1
    count = np.bincount(own, minlength=cells) + np.bincount(nei, minlength=cells)
    about = np.empty((cells, 3))
    for k in range(3):
        about[:, k] = (np.bincount(own, fc[:, k], cells) + np.bincount(nei, fc[:len(nei), k], cells)) / count
    volume, moment = np.zeros(cells), np.zeros((cells, 3))
    for side, sign in ((own, 1.0), (nei, -1.0)):
        for a in range(0, len(side), 8 * part):
            c = side[a:a + 8 * part]
            arm = fc[a:a + len(c)] - about[c]
            pyramid = sign * (area[a:a + len(c)] * arm).sum(axis=1)
            volume += np.bincount(c, pyramid, cells)
            for k in range(3):
                moment[:, k] += np.bincount(c, pyramid * arm[:, k], cells)
    good = volume > 1e-300
    about[good] += 0.75 * moment[good] / volume[good][:, None]
    return about


def nearest(a, b, walls=(None, None)):
    """For each point of b the index of the nearest point of a. Where b reaches beyond a, refused unless both lie round the
    same walls (walls: their extents, wall_box): then the points out there take what is at the edge of a."""
    import numpy as np
    from scipy.spatial import cKDTree
    lo, hi = a.min(0), a.max(0)
    span = np.linalg.norm(hi - lo)
    over = max(float((lo - b.min(0)).max()), float((b.max(0) - hi).max()), 0.0)
    if over > 0.05 * span:
        u, v = walls
        if u is None or v is None or max(np.abs(u[0] - v[0]).max(), np.abs(u[1] - v[1]).max()) > 0.05 * np.linalg.norm(u[1] - u[0]):
            raise ValueError('the source covers another domain: this mesh extends %.3g m beyond it, and its walls are at different locations' % over)
        out = int(((b < lo) | (b > hi)).any(axis=1).sum())
        print('the same walls in a larger domain, up to %.3g m beyond the source: the %d cells outside it (%.1f %%) take the values at its boundary' % (over, out, 100 * out / len(b)), flush=True)
    return cKDTree(a, balanced_tree=False, compact_nodes=False).query(b, workers=-1)[1]


def dimensions(raw):
    m = re.search(rb'\n\s*dimensions\s+\[([^\]]*)\]', raw[:4000])
    return m.group(1).split() if m else None


def put_internal(raw, v):
    """A field file as the setup writes it (ascii, uniform inside) with the values v inside, binary."""
    import numpy as np
    m = re.search(rb'internalField\s+uniform\s+[^;]+;', raw)
    if m is None or re.search(rb'\bnonuniform\b', raw):
        raise ValueError('not an initial field as written by the setup')
    head = re.sub(rb'format\s+ascii;', b'format      binary;\n    arch        "LSB;label=32;scalar=64";', raw[:m.start()], count=1)
    kind = b'vector' if v.ndim == 2 else b'scalar'
    return head + b'internalField   nonuniform List<' + kind + b'> \n%d\n(' % len(v) + np.ascontiguousarray(v, dtype='<f8').tobytes() + b')\n;' + raw[m.end():]


def carry(case, source, when=None):
    """-> {field: where it came from}"""
    import setup as S
    import study
    case, source = Path(case), Path(source)
    model = S.load(case)
    ctx = S.Ctx(case, model)
    when = when or S.saved_times(source)[-1]
    latest = source / when
    t = time.time()
    walls = []
    a, b = centres(source, walls), centres(case, walls)
    print('cell centres of %s (%d) and of this case (%d): %.0f s' % (source.name, len(a), len(b), time.time() - t), flush=True)
    t = time.time()
    near = nearest(a, b, walls)
    print('nearest cells: %.0f s' % (time.time() - t), flush=True)
    del b
    files = {f.name: f.read_bytes() for f in sorted((case / '0').iterdir()) if f.is_file() and f.name in ctx.fields}
    new, taken = {}, {}
    for f, raw in files.items():
        name, factor = S.turbulence_source(f, latest, ctx.model_name)
        src = latest / name
        if not src.is_file():
            print('%s: not in the source, the initial value of the setup' % f)
            continue
        with open(src, 'rb') as g:
            if dimensions(g.read(4000)) != dimensions(raw):
                raise ValueError('%s has different dimensions in %s: a different flow type' % (f, source.name))
        v = study.internal_field(src, len(a))[near]
        new[f] = put_internal(raw, v * factor if factor != 1.0 else v)
        taken[f] = name if factor == 1.0 else '%s x %.3g' % (name, factor)
        print('%s from %s: %.5g to %.5g' % (f, taken[f], v.min() * factor, v.max() * factor), flush=True)
    if 'U' not in new:
        raise ValueError('%s has no velocity at time %s' % (source.name, when))
    for f, raw in new.items():
        (case / '0' / f).write_bytes(raw)
    (case / '0' / 'phi').unlink(missing_ok=True)    # (left by an earlier potential-flow start: not this flow's)
    return taken


if __name__ == '__main__':
    try:
        print('mapped: ' + ', '.join('%s from %s' % q for q in carry(*sys.argv[1:4]).items()))
    except (ValueError, OSError, ImportError, IndexError) as e:
        sys.exit('ERROR: %s' % e)
