# SPDX-License-Identifier: GPL-3.0-or-later
"""How often each cell of a mesh has already been halved, for OpenFOAM's refiner (constant/polyMesh/cellLevel and pointLevel).

The mesher makes the cells beside a wall, or in a refinement region, smaller by halving them, and says nothing about it in the mesh
files. OpenFOAM then takes all cells for level 0, with two results: a cell of 6 mm beside one of 25 mm counts as its equal and is
halved on, to 1.5 mm (water that ran over such a border blew up: neighbours 8 times each other's size), and a coarse cell beside
finer ones, which has more than eight corners, is never refined.

The levels follow from how the cells touch, not from their sizes (cells at a wall are stretched and squashed): a cell with a whole
side in common with its neighbour has the level of the neighbour, one that covers a quarter of a side is one level finer."""
import re

import numpy as np

SHARP = 0.1                                         # (smallest eigenvalue of the sum of n n over the faces at a corner: 1 for a cube, 0 for a point on an edge or in a side)


def points_of(f):
    b = f.read_bytes()
    m = re.search(rb'\n\s*(\d+)\s*\(', b)
    n = int(m[1])
    if re.search(rb'format\s+binary', b[:1200]):
        return np.frombuffer(b, '<f8', 3 * n, m.end()).reshape(-1, 3)
    return np.array(b[m.end():].replace(b'(', b' ').replace(b')', b' ').split()[:3 * n], float).reshape(-1, 3)


def one_label(n, a, b):
    """For each of n things a label, the same for all that the pairs (a, b) join."""
    label = np.arange(n)
    while len(a):
        x, y = label[a], label[b]
        go = x != y
        a, b, x, y = a[go], b[go], x[go], y[go]
        label[np.maximum(x, y)] = np.minimum(x, y)  # (the greater one goes under a smaller one, whichever: no circles)
        while True:
            shorter = label[label]
            if np.array_equal(shorter, label):
                break
            label = shorter
    return label


def lowest(out, at, value):
    """out[at] = the least of its values and what was there; for whole numbers of which there are few (np.minimum.at takes minutes)."""
    for v in range(int(value.max()), int(value.min()) - 1, -1) if len(value) else ():
        i = at[value == v]
        out[i] = np.minimum(out[i], v)


def highest(out, at, value):
    for v in range(int(value.min()), int(value.max()) + 1) if len(value) else ():
        i = at[value == v]
        out[i] = np.maximum(out[i], v)


def longest(cells, points, off, con, own, nei):
    """The longest side of the boxes round these cells."""
    row = np.full(int(max(own.max(), nei.max() if len(nei) else 0)) + 1, -1)
    row[cells] = np.arange(len(cells))
    low, high = np.full((len(cells), 3), np.inf), np.full((len(cells), 3), -np.inf)
    for q, m in ((own, len(own)), (nei, len(nei))):
        f = np.where(row[q[:m]] >= 0)[0]
        size = np.diff(off)[f]
        at = np.repeat(row[q[f]], size)
        x = points[con[np.repeat(off[f], size) + np.arange(len(at)) - np.repeat(np.cumsum(size) - size, size)]]
        np.minimum.at(low, at, x), np.maximum.at(high, at, x)
    return (high - low).max(1)


class Shape:
    """What the cells look like: which are hexahedra, also with sides divided by finer neighbours, and how they touch."""

    def __init__(self, points, off, con, own, nei):
        self.n = n = int(max(own.max(), nei.max() if len(nei) else 0)) + 1
        ni, size = len(nei), np.diff(off)
        self.own, self.nei, self.off, self.con, self.size, self.points = own, nei, off, con, size, points
        cell = np.r_[own, nei]                      # (each side of a cell: its cell and its face)
        face = np.r_[np.arange(len(own)), np.arange(ni)]
        faces = np.bincount(cell, minlength=n)
        quads = np.bincount(cell[size[face] == 4], minlength=n)
        self.plain = (faces == 6) & (quads == 6)
        # the others: their corners, by the directions of the faces that meet there
        order = np.argsort(cell, kind='stable')
        cell, face = cell[order], face[order]
        rest = ~self.plain[cell]
        c, f = cell[rest], face[rest]
        self.hexa = self.plain.copy()
        # which part of a side a face is, for its owner and for its neighbour: 4 = the whole side, 1 = a quarter
        self.part = np.full((len(own), 2), 4, np.int8)
        self.part[ni:, 1] = 0
        self.sharp_cell = self.sharp_point = self.flat_cell = self.flat_point = np.zeros(0, int)
        if not len(c):
            return
        used, f_ = np.unique(f, return_inverse=True)
        normal = np.zeros((len(used), 3))
        for k in np.unique(size[used]):
            w = np.where(size[used] == k)[0]
            x = points[con[off[used[w]][:, None] + np.arange(k)]]
            x = x - x.mean(1)[:, None]
            normal[w] = np.cross(x, np.roll(x, -1, 1)).sum(1)
        normal /= np.maximum(np.linalg.norm(normal, axis=1), 1e-300)[:, None]
        times = size[f]
        at = np.repeat(np.arange(len(f)), times)
        p = con[np.repeat(off[f], times) + np.arange(len(at)) - np.repeat(np.cumsum(times) - times, times)]
        key, where = np.unique(c[at].astype(np.int64) * len(points) + p, return_inverse=True)
        nn = normal[f_]
        nn = (nn[:, :, None] * nn[:, None, :]).reshape(-1, 9)
        m = np.stack([np.bincount(where, nn[at, k], minlength=len(key)) for k in range(9)], 1).reshape(-1, 3, 3)
        sharp = np.linalg.eigvalsh(m)[:, 0]
        kc, kp = key // len(points), key % len(points)
        # the eight sharpest points of a cell are its corners, if they stand out from the others
        order = np.lexsort((-sharp, kc))
        first = np.r_[True, kc[order][1:] != kc[order][:-1]]
        rank = np.arange(len(order)) - np.repeat(np.where(first)[0], np.diff(np.r_[np.where(first)[0], len(order)]))
        r = np.empty(len(order), int)
        r[order] = rank
        eighth, ninth = np.zeros(n), np.zeros(n)
        eighth[kc[r == 7]], ninth[kc[r == 8]] = sharp[r == 7], sharp[r == 8]
        good = (eighth > SHARP) & (ninth < 0.4 * eighth)
        corner = r < 8
        # six sides, each whole (four corners of the cell) or in four quarters (one corner each)
        count = np.bincount(np.arange(len(f))[at], corner[where], minlength=len(f)).astype(int)
        whole, quarter = np.bincount(c[count == 4], minlength=n), np.bincount(c[(count == 1) & (times >= 4)], minlength=n)
        good &= (whole + quarter == np.bincount(c, minlength=n)) & (4 * whole + quarter == 24)
        self.hexa |= good
        side = (own[f] != c).astype(int)
        self.part[f, side] = np.where(good[c], count, 0)
        keep = good[kc]
        self.sharp_cell, self.sharp_point = kc[keep & corner], kp[keep & corner]
        self.flat_cell, self.flat_point = kc[keep & ~corner], kp[keep & ~corner]


def levels(points, off, con, own, nei):
    """(level of each cell, level of each point, which cells can be split, size of a cell of level 0), or None where all cells are of one level or the levels
    contradict each other (OpenFOAM is left to take them for equal then, as it does by itself)."""
    s = Shape(points, off, con, own, nei)
    n, ni = s.n, len(nei)
    if not len(s.sharp_cell):
        return None
    a, b, pa, pb = own[:ni], nei, s.part[:ni, 0], s.part[:ni, 1]
    both = s.hexa[a] & s.hexa[b]
    group = one_label(n, a[both & (pa == 4) & (pb == 4)], b[both & (pa == 4) & (pb == 4)])
    # from group to group, one level at a time
    up = both & (pa == 1) & (pb == 4)               # (the neighbour is the finer one)
    down = both & (pa == 4) & (pb == 1)
    steps = np.unique(np.r_[np.c_[group[a[up]], group[b[up]]], np.c_[group[b[down]], group[a[down]]]], axis=0)
    ids = np.unique(group[s.hexa])
    where = {int(g): i for i, g in enumerate(ids)}
    finer = [[] for _ in ids]
    for coarse, fine in steps:
        finer[where[int(coarse)]].append((where[int(fine)], 1))
        finer[where[int(fine)]].append((where[int(coarse)], -1))
    lev, piece = np.zeros(len(ids), int), np.full(len(ids), -1)
    k = 0
    for i in range(len(ids)):
        if piece[i] >= 0:
            continue
        piece[i], todo = k, [i]
        while todo:
            j = todo.pop()
            for q, d in finer[j]:
                if piece[q] < 0:
                    piece[q], lev[q] = k, lev[j] + d
                    todo.append(q)
                elif lev[q] != lev[j] + d:
                    return None
        k += 1
    index = np.searchsorted(ids, group[s.hexa])
    level = np.zeros(n, int)
    level[s.hexa] = lev[index]
    # parts of the mesh that no hexahedra join: by the size of their cells
    hexa = np.where(s.hexa)[0]
    if k > 2000:
        return None
    base = np.empty(k)
    order = np.argsort(piece[index], kind='stable')
    start = np.searchsorted(piece[index][order], np.arange(k + 1))
    for q in range(k):
        some = hexa[order[start[q]:start[q + 1]]]
        some = some[::max(1, len(some) // 500)]
        base[q] = np.median(longest(some, points, off, con, own, nei) * 2.0 ** level[some])
    main = np.argmax(np.diff(start))
    level[hexa] += np.rint(np.log2(base[main] / base)).astype(int)[piece[index]]
    size0 = base[main]
    long = np.zeros(n)
    long[~s.hexa] = longest(np.where(~s.hexa)[0], points, off, con, own, nei)
    # the other cells (cut by a wall, prisms): the level of the neighbours they share a whole side with, one less where they are the larger ones
    other = ~s.hexa
    big = 10 ** 6
    known = np.full(n, big)
    for x_, y_, px in ((a, b, pa), (b, a, pb)):     # (x a hexahedron, y not)
        w = s.hexa[x_] & other[y_]
        want = np.where(px[w] == 1, level[x_[w]] + 1, level[x_[w]] - (long[y_[w]] > 1.5 * size0 / 2.0 ** level[x_[w]]))
        lowest(known, y_[w], want)
    alone = known == big
    level[other & ~alone] = known[other & ~alone]
    level[other & alone] = np.rint(np.log2(size0 / np.maximum(long[other & alone], 1e-300))).astype(int)
    for _ in range(50):                             # no more than one level from cell to cell (of these: the hexahedra keep theirs)
        top, bottom = np.full(n, -big), np.full(n, big)
        for x_, y_ in ((a, b), (b, a)):
            w = other[y_]
            highest(top, y_[w], level[x_[w]]), lowest(bottom, y_[w], level[x_[w]])
        new = np.where(other, np.minimum(np.maximum(level, top - 1), bottom + 1), level)
        if np.array_equal(new, level):
            break
        level = new
    if len(a) and np.abs(level[a] - level[b]).max() > 1:
        return None
    size0 /= 2.0 ** level[s.hexa].min()
    level = np.maximum(level - level[s.hexa].min(), 0)
    if level.max() == 0:
        return None
    # the points: a corner belongs to the coarsest cell it is a corner of; one on an edge or in a side of a cell is newer than the cell
    point = np.full(len(points), big)
    plain = s.plain[own], s.plain[nei]
    for q, w in ((own, plain[0]), (nei, plain[1])):
        w = np.where(w)[0]
        p = con[off[w][:, None] + np.arange(4)]
        lowest(point, p.ravel(), np.repeat(level[q[w]], 4))
    lowest(point, s.sharp_point, level[s.sharp_cell])
    loose = np.full(len(points), -1)
    highest(loose, s.flat_point, level[s.flat_cell] + 1)
    free = point == big
    point[free] = loose[free]
    free = point < 0
    if free.any():
        for q, m in ((own, len(own)), (nei, ni)):
            highest(loose, con[:off[m]], np.repeat(level[q[:m]], s.size[:m]))
        point[free] = np.maximum(loose[free], 0)
    return level, point, splits(level, point, off, con, own, nei), size0


def splits(level, point, off, con, own, nei):
    """Which cells OpenFOAM can split with these levels: eight corners, and each of the six sides whole (four of the corners) or in
    the quarters of a neighbour one level finer (one corner each). The same test as in openfoam/levelRefiner/protected.C."""
    n, ni, size = len(level), len(nei), np.diff(off)
    face = np.repeat(np.arange(len(own)), size)
    p = point[con]
    follows = np.arange(len(con)) + 1
    follows[off[1:] - 1] = off[:-1]
    other = np.r_[level[nei], np.full(len(own) - ni, -1)]
    good, sides = np.ones(n, bool), np.zeros(n, int)
    corner_of = []
    odd = np.bincount(own, minlength=n) + np.bincount(nei, minlength=n) != 6
    for cell, beyond, m in ((own, other, len(own)), (nei, level[own[:ni]], ni)):
        w = slice(0, off[m])
        f, mine = face[w], level[cell[:m]]
        at = mine[f]
        n0, n1 = np.bincount(f, p[w] <= at, minlength=m).astype(int), np.bincount(f, p[w] <= at + 1, minlength=m).astype(int)
        # (two new points side by side on an edge: not halved the way OpenFOAM does it)
        twice = np.bincount(f, (p[w] > np.maximum(at, beyond[:m][f])) & (p[w] == p[follows[w]]), minlength=m) > 0
        whole, quarter = (beyond[:m] <= mine) & (n0 == 4), (beyond[:m] == mine + 1) & (n0 == 1) & (n1 == 4)
        good[cell[:m][~(whole | quarter) | twice]] = False
        sides += np.bincount(cell[:m], np.where(whole, 4, 1), minlength=n).astype(int)
        some = np.where((p[w] <= at) & odd[cell[:m]][f])[0]
        corner_of.append(cell[:m][f[some]].astype(np.int64) * len(point) + con[some])
    # (six whole sides with four corners each have eight between them; with divided sides they are counted)
    corners = np.bincount(np.unique(np.concatenate(corner_of)) // len(point), minlength=n)
    return good & (sides == 24) & (~odd | (corners == 8))


def read(case):
    """(points, off, con, own, nei) of the mesh of a case."""
    from pathlib import Path

    from layer_report import read_faces_flat, read_labels
    f = Path(case) / 'constant' / 'polyMesh'
    off, con = (np.asarray(q) for q in read_faces_flat(f / 'faces'))
    own, nei = np.asarray(read_labels(f / 'owner')), np.asarray(read_labels(f / 'neighbour'))
    return points_of(f / 'points'), off, con, own, nei[nei >= 0]


FILES = 'cellLevel', 'pointLevel'
MARK = '// written by Tessera for the mesh '         # (and the state of its files: another mesh needs others)


def paths(case):
    from pathlib import Path
    return [Path(case) / 'constant' / 'polyMesh' / n for n in FILES]


def state(case):
    from pathlib import Path
    return ' '.join('%d %d' % (s.st_mtime_ns, s.st_size) for s in ((Path(case) / 'constant' / 'polyMesh' / n).stat() for n in ('points', 'faces', 'owner')))


def ours(f):
    try:
        with open(f, 'rb') as g:
            return g.read(400).decode('latin1').partition(MARK)[2].partition('\n')[0] or None
    except OSError:
        return None


def clear(case):
    """Take the files away again (no refinement, or another mesh: OpenFOAM stops at levels that do not fit the mesh)."""
    for f in paths(case):
        if ours(f):
            f.unlink()


def put(case):
    """Write the levels of the mesh into constant/polyMesh, where it has cells of more than one level."""
    if all(ours(f) == state(case) for f in paths(case)):
        return
    clear(case)
    found = levels(*read(case))
    if found is None:
        return
    for f, name, value in zip(paths(case), FILES, found):
        if f.exists():                              # (a mesh from elsewhere that brings its own)
            return
        f.write_text('FoamFile { format ascii; class labelList; location "constant/polyMesh"; object %s; }\n%s%s\n\n%d\n(\n%s\n)\n'
                     % (name, MARK, state(case), len(value), '\n'.join(map(str, value.tolist()))))
