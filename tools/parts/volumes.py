# SPDX-License-Identifier: GPL-3.0-or-later
"""The closed volumes a surface makes: which patches bound which body.

A surface in which touching bodies share their triangles (a CAD file with several bodies comes in that way, see
tools/preprocess/cad.py) is taken apart by its sides: round every edge the triangles are put in order, and the side of
one is joined with the facing side of the next. Every group of sides is the skin of one region of space. Groups that
bound a region from outside in (a body standing free in a fluid) belong to the smallest region round them; the
unbounded region is left out.

    find(P, T)              -> [{'volume', 'front': rows, 'back': rows}], the region lying on that side of those triangles
    parts(model)            -> (model, {name: {'kind', 'patches'}}, notes): the parts of a surface; a patch that lies on
                               more than one pair of parts is taken apart in the model returned
    outward(P, T)           -> T turned so that every triangle's normal leaves the one volume it bounds
"""
import re

import numpy as np

FLUID = re.compile(r'water|fluid|liquid|coolant|(^|_)(air|gas|oil|flow|domain|channel|porous|inlet|outlet)', re.I)


def _groups(n, a, b):
    """Connected groups of 0..n-1 joined by the pairs a-b: one label each."""
    label = np.arange(n)
    while True:
        low = np.minimum(label[a], label[b])
        new = label.copy()
        np.minimum.at(new, label[a], low)
        np.minimum.at(new, label[b], low)
        while True:
            up = new[new]
            if np.array_equal(up, new):
                break
            new = up
        new = new[label]
        if np.array_equal(new, label):
            return np.unique(label, return_inverse=True)[1].ravel()
        label = new


def _sides(P, T):
    """A label for each side of each triangle (n x 2: front = where its normal points, back): sides with one label see each other."""
    n = len(T)
    e = np.vstack([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]])
    other = np.concatenate([T[:, 2], T[:, 0], T[:, 1]])
    row = np.tile(np.arange(n), 3)
    ahead = e[:, 0] < e[:, 1]                                    # the triangle runs along the edge from its lower to its higher point
    lo, hi = np.minimum(e[:, 0], e[:, 1]), np.maximum(e[:, 0], e[:, 1])
    edge = np.unique(lo.astype(np.int64) * (int(T.max()) + 1) + hi, return_inverse=True)[1].ravel()
    d = P[hi] - P[lo]
    d /= np.maximum(np.linalg.norm(d, axis=1), 1e-300)[:, None]
    # a direction across each edge that all its triangles agree on, and the angle of each triangle from it
    pick = np.argmin(np.abs(d), 1)
    u = np.eye(3)[pick]
    u = u - (u * d).sum(1)[:, None] * d
    u /= np.linalg.norm(u, axis=1)[:, None]
    w = np.cross(d, u)
    q = P[other] - P[lo]
    angle = np.arctan2((q * w).sum(1), (q * u).sum(1))
    order = np.lexsort((angle, edge))
    edge, row, ahead = edge[order], row[order], ahead[order]
    first = np.r_[True, edge[1:] != edge[:-1]]
    start = np.flatnonzero(first)
    after = np.arange(1, len(edge) + 1)
    last = np.r_[start[1:] - 1, len(edge) - 1]
    after[last] = start                                          # the last one round the edge meets the first
    # with rising angle a triangle that runs ahead shows its front, one that runs back its back side
    rising = 2 * row + np.where(ahead, 0, 1)
    falling = 2 * row + np.where(ahead, 1, 0)
    return _groups(2 * n, rising, falling[after]).reshape(n, 2)


def _inside(p, A, B, C):
    """Is the point p inside the closed triangles (A, B, C)? By the crossings of a slanted ray."""
    d = np.array([0.8317, 0.4129, 0.3713])
    e1, e2 = B - A, C - A
    h = np.cross(d, e2)
    det = (e1 * h).sum(1)
    ok = np.abs(det) > 1e-300
    f = np.where(ok, 1.0 / np.where(ok, det, 1), 0)
    s = p - A
    u = f * (s * h).sum(1)
    q = np.cross(s, e1)
    v = f * (q @ d)
    t = f * (e2 * q).sum(1)
    return bool(np.count_nonzero(ok & (u >= 0) & (v >= 0) & (u + v < 1) & (t > 0)) % 2)


def find(P, T):
    P, T = np.asarray(P, float), np.asarray(T)[:, :3]
    if not len(T):
        return []
    side = _sides(P, T)
    c = P.mean(0)
    A, B, C = P[T[:, 0]] - c, P[T[:, 1]] - c, P[T[:, 2]] - c
    six = (A * np.cross(B, C)).sum(1) / 6
    n = int(side.max()) + 1
    # the region on the back side of a triangle has the triangle's normal as its way out
    volume = np.bincount(side[:, 1], six, n) - np.bincount(side[:, 0], six, n)
    size = float(np.abs(P[T].reshape(-1, 3) - c).max())**3
    bodies = [{'volume': float(volume[k]), 'front': np.flatnonzero(side[:, 0] == k), 'back': np.flatnonzero(side[:, 1] == k), 'groups': [int(k)]}
              for k in np.flatnonzero(volume > 1e-12 * size)]
    bodies.sort(key=lambda b: b['volume'])
    for k in np.flatnonzero(volume < -1e-12 * size):             # the outside of a free-standing shell: whose inside is it?
        rows = np.flatnonzero((side == k).any(1))
        p = (A[rows[0]] + B[rows[0]] + C[rows[0]]) / 3
        for b in bodies:
            skin = np.concatenate([b['front'], b['back']]) if len(b['groups']) == 1 else b['skin']
            if np.isin(rows[0], skin).item():
                continue
            if _inside(p, A[skin], B[skin], C[skin]):
                b.setdefault('skin', skin)
                b['groups'].append(int(k))
                b['volume'] += float(volume[k])
                b['front'] = np.concatenate([b['front'], np.flatnonzero(side[:, 0] == k)])
                b['back'] = np.concatenate([b['back'], np.flatnonzero(side[:, 1] == k)])
                break
    for b in bodies:
        b.pop('skin', None)
        b.pop('groups')
    return bodies


def outward(P, T):
    """The triangles turned so that their normals leave the volume they bound (rows between two volumes, or on none, stay)."""
    T = np.array(T)
    bodies = find(P, T)
    if len(bodies) != 1:
        return T
    f = np.setdiff1d(bodies[0]['front'], bodies[0]['back'])
    T[f, 1], T[f, 2] = T[f, 2].copy(), T[f, 1].copy()
    return T


def mixed(T):
    """Do neighbouring triangles disagree about which side is out?"""
    T = np.asarray(T)[:, :3]
    e = np.vstack([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]]).astype(np.int64)
    key = e[:, 0] * (int(T.max()) + 1) + e[:, 1]
    return len(np.unique(key)) < len(key)


def _name(patches, taken, number):
    """The name of a body from the names its patches were given when the CAD file was read: CPU_outer, CPU_to_Plate -> CPU."""
    said = []
    for p in patches:
        if '_to_' in p:
            said.append(set(p.split('_to_')))
        elif p.endswith('_outer'):
            said.append({p[:-6]})
    common = set.intersection(*said) if said else set()
    name = common.pop() if len(common) == 1 else 'part%d' % number
    name = re.sub(r'\W', '_', name)
    name = name if re.match(r'[A-Za-z_]', name) else 'part_' + name
    while name in taken:
        name += '_2'
    return name


def parts(model):
    """(model, parts, notes): one part for every closed volume, largest first."""
    m = model.copy()
    bodies = find(m.P, m.T)
    if not bodies:
        return m, {}, ['the surface closes no volume: there are open edges']
    bodies.sort(key=lambda b: -b['volume'])
    n = len(m.T)
    on = np.full((n, 2), -1)                                     # the bodies on the front and the back of each triangle
    for i, b in enumerate(bodies):
        on[b['front'], 0] = i
        on[b['back'], 1] = i
    R, own = np.asarray(m.R).copy(), [p['name'] for p in m.patches]
    names, out, notes = [], {}, []
    for i, b in enumerate(bodies):
        rows = np.concatenate([b['front'], b['back']])
        names.append(_name([own[r] for r in np.unique(R[rows])], names, i + 1))
    pair = np.sort(on, 1)
    for r, patch in enumerate(own):
        rows = np.flatnonzero(R == r)
        if not len(rows):
            continue
        kinds, which, count = np.unique(pair[rows], axis=0, return_inverse=True, return_counts=True)
        if len(kinds) < 2:
            continue
        keep = int(np.argmax(count))                             # the largest piece keeps the name
        for k, (a, b) in enumerate(kinds):
            if k == keep:
                continue
            said = '%s_to_%s' % (names[a], names[b]) if a >= 0 and a != b else '%s_%s' % (patch, names[b]) if b >= 0 else patch + '_loose'
            old = next((j for j, p in enumerate(m.patches) if p['name'] == said), None)
            i = old if old is not None and a >= 0 and a != b else m._new_patch(m._unique_name(said) if old is not None else said, m.patches[r].get('type'))
            R[rows[which.ravel() == k]] = i
        notes.append('patch %s lay on more than one pair of parts and was taken apart' % patch)
    m.R = R
    patch_names = [p['name'] for p in m.patches]
    for i, name in enumerate(names):
        mine = [patch_names[r] for r in np.unique(R[(on == i).any(1)])]
        fluid = bool(FLUID.search(name)) or any(re.search(r'inlet|outlet|farfield', p, re.I) for p in mine)
        out[name] = {'kind': 'fluid' if fluid else 'solid', 'patches': mine}
    loose = np.count_nonzero((on < 0).all(1))
    if loose:
        notes.append('%d triangles bound no volume (open or double surface)' % loose)
    if not any(p['kind'] == 'fluid' for p in out.values()):
        notes.append('no part looks like a fluid by its name: say which one is')
    return m, out, notes
