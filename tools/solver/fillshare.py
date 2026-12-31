# SPDX-License-Identifier: GPL-3.0-or-later
"""The cells that the surface of a liquid cuts at the start take their share of it, not all or nothing.

    python3 fillshare.py CASE        (after setFields: tools/solver/run.py and the modules of tools/solver/physics run it)

setFields gives a cell the fluid its centre lies in. A level through the middle of a row of cells was then half a cell too
high or too low (2.1 mm in a channel 0.4 m deep), and a drop started as a pile of cells: its surface tension saw the steps.
Here the cells whose corners lie on both sides of a surface of system/setFieldsDict get, for each fraction alpha.*, what
the shapes leave in them, and so do the faces of an inlet that lets fluid in up to a height. A level is exact; a sphere or
cylinder is taken as flat within each tetrahedron of a cell. Cells that no surface cuts keep what setFields gave them, and
so do speed, pressure and temperature. A case with a start surface from a file is left as it is."""
import re
import sys
from pathlib import Path

TOOLS = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(TOOLS / 'solver'), str(TOOLS / 'schema'), str(TOOLS / 'summary')]


def numbers(text):
    return [float(q) for q in re.findall(r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?', text)]


def share(phi):
    """The part of a tetrahedron (n x 4 values at the corners) or a triangle (n x 3) where a linear function is below 0."""
    import numpy as np
    phi = np.sort(np.asarray(phi, float), axis=1)
    k = phi.shape[1]
    size = np.maximum(np.abs(phi).max(axis=1), 1e-300)
    # (corners at the same value: moved apart by a part in a million, which the sum below needs)
    phi = phi / size[:, None] + 1e-6 * (np.arange(k) - (k - 1) / 2)
    out = np.zeros(len(phi))
    # (the smaller side is summed: no small difference of large numbers)
    below = (phi < 0).sum(axis=1)
    flip = below > k / 2
    phi[flip] = -phi[flip][:, ::-1]
    for i in range(k):
        rest = [j for j in range(k) if j != i]
        out += np.where(phi[:, i] < 0, np.maximum(-phi[:, i], 0) ** (k - 1) / np.prod(phi[:, rest] - phi[:, i][:, None], axis=1), 0)
    out = np.clip(out, 0, 1)
    out[flip] = 1 - out[flip]
    out[(below == 0) | (out < 1e-5)], out[(below == k) | (out > 1 - 1e-5)] = 0, 1
    return out


def whole_or_part(part):
    """Shares within a thousandth of nothing or all are that: a level on the faces of the cells stays there, though the
    points of a mesh are rounded."""
    import numpy as np
    return np.where(part < 1e-3, 0.0, np.where(part > 1 - 1e-3, 1.0, part))


def inside(z, X):
    """The part of tetrahedra or triangles (a list of 4 or 3 arrays of corners) that lies inside the shape of a zone."""
    import numpy as np
    phi = np.stack([distance(z, x) for x in X], axis=1)
    # a round surface bulges between the corners: the mean of the distance over the piece is met, not that of its corners
    # (exact for a quadratic function; without it a drop of 4 cells over the radius lost 1.2 % of its volume)
    bulge = phi.mean(axis=1) - distance(z, sum(X) / len(X))
    return share(phi - (0.8 if len(X) == 4 else 0.75) * bulge[:, None])


def distance(z, X):
    """How far points lie outside the shape of a zone (negative: inside), or None for a shape this does not know."""
    import numpy as np
    kind = z.get('type')
    if kind == 'box':
        q = numbers(z['box']) if 'box' in z else numbers(z['min']) + numbers(z['max'])
        lo, hi = np.array(q[:3]), np.array(q[3:6])
        return np.maximum(lo - X, X - hi).max(axis=1)
    if kind == 'sphere':
        return np.linalg.norm(X - np.array(numbers(z['centre'])), axis=1) - float(z['radius'])
    if kind == 'cylinder':
        a, b = np.array(numbers(z['point1'])), np.array(numbers(z['point2']))
        n = (b - a) / np.linalg.norm(b - a)
        s = (X - b) @ n
        r = np.linalg.norm((X - b) - np.outer(s, n), axis=1)
        return np.maximum(np.maximum(r - float(z['radius']), s), -s - np.linalg.norm(b - a))
    return None


def zones(text):
    """(the defaults, [the zones of cells], [the zones of faces]) of a setFieldsDict, each a dict of texts."""
    import foamtext as FT

    def entries(path):
        return {k: FT.get(text, path + [k]) for k, kind in FT.keys(text, path) if kind == 'value'}
    first = entries(['defaultValues'])
    cells, faces = [], []
    for name, kind in FT.keys(text, ['zones']):
        if kind != 'dict':
            continue
        z = entries(['zones', name])
        z['values'] = entries(['zones', name, 'values'])
        if z.get('zoneType') == 'face':
            z['zone'] = entries(['zones', name, 'zone'])
            faces.append(z)
        else:
            cells.append(z)
    return first, cells, faces


def boundary_value(raw, patch):
    """(from, to, values) of the entry "value" of a patch in a field file (bytes); values: a number or an array."""
    import numpy as np
    at = raw.index(b'boundaryField', raw.index(b'internalField'))
    if b'List<' in raw[at - 40 if at > 40 else 0:at]:
        raise ValueError('the field file cannot be read')
    a = re.compile(rb'\n\s*"?%s"?\s*\{' % re.escape(patch.encode())).search(raw, at)
    v = a and re.compile(rb'\bvalue\s+').search(raw, a.end())
    if not v:
        return None
    m = re.compile(rb'uniform\s+([^;\s]+)\s*;').match(raw, v.end())
    if m:
        return v.end(), m.end() - 1, float(m.group(1))
    m = re.compile(rb'nonuniform\s+List<scalar>\s*(\d+)\s*\(').match(raw, v.end())
    if not m:
        return None
    n = int(m.group(1))
    if re.search(rb'format\s+binary', raw[:1000]):
        return v.end(), m.end() + 8 * n + 1, np.frombuffer(raw, '<f8', count=n, offset=m.end()).copy()
    end = raw.index(b')', m.end())
    return v.end(), end + 1, np.array(raw[m.end():end].split(), float)


def in_cells(case, cells, first, fractions):
    """-> (which cells a surface cuts, {fraction: the values of all cells}), or None when none is cut."""
    import carry
    import formulas
    import numpy as np
    from layer_report import read_labels
    M = formulas.mesh(case)
    P, off, idx = M['P'], M['off'], M['idx']
    pm = Path(case) / 'constant' / 'polyMesh'
    own, nei = read_labels(pm / 'owner'), read_labels(pm / 'neighbour')
    if len(nei) and nei.min() < 0:                  # written for every face, -1 on the boundary
        nei = nei[:int(np.argmax(nei < 0))]
    C = carry.centres(case)
    n, size = len(C), np.diff(off)
    low, high = np.zeros((len(cells), n), bool), np.zeros((len(cells), n), bool)
    for i, z in enumerate(cells):
        d = distance(z, P)
        for flag, hit in ((low[i], d < 0), (high[i], d > 0)):
            f = np.logical_or.reduceat(hit[idx], off[:-1])
            flag[own[f]] = True
            flag[nei[f[:len(nei)]]] = True
    cut = (low & high).any(axis=0)
    if not cut.any():
        return None
    # the tetrahedra of the cut cells: over each edge of each face, up to the middle of the face and the centre of the cell
    need = np.nonzero(cut[own] | np.concatenate([cut[nei], np.zeros(len(own) - len(nei), bool)]))[0]
    edges = np.repeat(off[need], size[need]) + (np.arange(size[need].sum()) - np.repeat(np.cumsum(size[need]) - size[need], size[need]))
    face = np.repeat(np.arange(len(need)), size[need])
    last = edges == off[need[face] + 1] - 1
    a, b = idx[edges], idx[np.where(last, off[need[face]], edges + 1)]
    middle = np.stack([np.bincount(face, weights=P[a, k], minlength=len(need)) for k in range(3)], axis=1) / size[need][:, None]
    parts = []
    for owner in (own[need], np.concatenate([nei, np.full(len(own) - len(nei), -1)])[need]):
        e = np.nonzero((owner >= 0) & cut[owner])[0]
        t = np.isin(face, e, assume_unique=False)
        parts.append((a[t], b[t], face[t], owner[face[t]]))
    a, b, face, cell = (np.concatenate(q) for q in zip(*parts))
    volume = np.abs(np.einsum('ij,ij->i', np.cross(P[a] - C[cell], P[b] - C[cell]), middle[face] - C[cell]))
    whole = np.maximum(np.bincount(cell, weights=volume, minlength=n), 1e-300)
    value = {f: np.full(n, float(first[f])) for f in fractions}
    for z, lo, hi in zip(cells, low, high):
        part, both = np.where(lo & ~hi, 1.0, 0.0), lo & hi
        use = both[cell]
        q = inside(z, [P[a[use]], P[b[use]], middle[face[use]], C[cell[use]]])
        part[both] = whole_or_part((np.bincount(cell[use], weights=volume[use] * q, minlength=n) / whole)[both])
        for f in fractions:
            if f in z['values']:
                value[f] += part * (float(z['values'][f]) - value[f])
    return cut, value


def in_faces(case, z, patch):
    """The part of each face of a patch that lies inside the shape of a zone."""
    import formulas
    import numpy as np
    M = formulas.mesh(case)
    q = M['patches'][patch]
    off = M['off'][q['start']:q['start'] + q['n'] + 1]
    idx, size = M['idx'][off[0]:off[-1]], np.diff(off)
    face = np.repeat(np.arange(len(size)), size)
    after = np.arange(1, len(idx) + 1)
    after[off[1:] - off[0] - 1] = off[:-1] - off[0]
    A, B = M['P'][idx], M['P'][idx[after]]
    middle = np.stack([np.bincount(face, weights=A[:, k]) for k in range(3)], axis=1) / size[:, None]
    area = np.linalg.norm(np.cross(A - middle[face], B - middle[face]), axis=1)
    part = inside(z, [A, B, middle[face]])
    return whole_or_part(np.bincount(face, weights=area * part) / np.maximum(np.bincount(face, weights=area), 1e-300))


def apply(case, say=print):
    """-> the lines of what was done."""
    import formulas
    import numpy as np
    import study
    case = Path(case)
    first, cells, faces = zones((case / 'system' / 'setFieldsDict').read_text())
    fractions = [f for f in first if f.startswith('alpha.') and (case / '0' / f).is_file()]
    if not fractions or any(z.get('type') not in ('box', 'sphere', 'cylinder') for z in cells):
        return []
    done = []
    got = in_cells(case, cells, first, fractions) if cells else None
    for f in fractions:
        file = case / '0' / f
        raw = file.read_bytes()
        changed = 0
        if got:
            cut, value = got
            old = study.internal_field(file, len(cut))
            new = np.where(cut, np.clip(value[f], 0, 1), old)
            changed = int((np.abs(new - old) > 1e-12).sum())
        for z in faces:
            patch = z['zone'].get('patch', '')
            if z['zone'].get('type') != 'patch' or f not in z['values'] or z.get('type') not in ('box', 'sphere', 'cylinder'):
                continue
            here = boundary_value(raw, patch)
            if here is None:
                continue
            part = in_faces(case, z, patch)
            mixed = (part > 0) & (part < 1)
            if not mixed.any():
                continue
            v = np.where(part > 0, float(first[f]) + part * (float(z['values'][f]) - float(first[f])), here[2])
            raw = raw[:here[0]] + formulas.listing(v, re.search(rb'format\s+binary', raw[:1000]) is not None) + raw[here[1]:]
            done.append('%s: %d faces of %s set to their volume fraction' % (f, int(mixed.sum()), patch))
        if changed:
            m = re.search(rb'internalField\s+', raw)
            end = raw.index(b'boundaryField', m.end() + (8 * len(new) if re.search(rb'format\s+binary', raw[:1000]) and b'nonuniform' in raw[m.end():m.end() + 12] else 0))
            if not re.search(rb'format\s+binary', raw[:1000]):
                raw = formulas.head_binary(raw) if len(new) > 20000 and b'nonuniform' not in raw[end:] else raw
                m = re.search(rb'internalField\s+', raw)
                end = raw.index(b'boundaryField', m.end())
            raw = raw[:m.end()] + formulas.listing(new, re.search(rb'format\s+binary', raw[:1000]) is not None) + b';\n\n' + raw[end:]
            done.append('%s: %d cells intersected by the interface set to their volume fraction' % (f, changed))
        file.write_bytes(raw)
    for line in done:
        say(line)
    return done


if __name__ == '__main__':
    try:
        apply(sys.argv[1])
    except Exception as e:                           # noqa: BLE001  (one line for the page: what went wrong)
        sys.exit('ERROR: %s' % e)
