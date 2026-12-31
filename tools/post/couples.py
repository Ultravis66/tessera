# SPDX-License-Identifier: GPL-3.0-or-later
"""Point values on the two sides of a sliding or joined interface (non-conformal couple).

The stored mesh holds each side of the couple as an ordinary patch (interface_rotor, interface_stator): the couple exists
only while the solver runs. VTK gives the points of a boundary the values stored on the patch, and on such a side these are
the values of the wall without friction that is left where the other side does not cover it: nothing the flow has there.
Pictures then showed dark spots on the ring of a sliding mesh, and probes were up to 0.09 m/s wrong (2026-12-29).

Here those points get the value between the cells on this side and the cells on the other side, each taken with its
distance. The sides are never mixed by point number: their points do not lie on each other. Where the two sides lie apart
(the periodic sides of a sector) the cells of the own side alone give the value."""
import re
import sys
from pathlib import Path

import numpy as np


def sides(text):
    """The pairs of patches joined by a non-conformal couple between parts of the fluid, from the text of a boundary
    file: [(patch, patch)]. (Couples towards a solid region are left alone: there the patch value is the wall's.)"""
    made = {}
    for m in re.finditer(r'([A-Za-z_][\w.+-]*)\s*\{([^{}]*)\}', text):
        if re.search(r'\btype\s+nonConformalCyclic\s*;', m.group(2)):
            own = re.search(r'\boriginalPatch\s+([\w.+-]+)\s*;', m.group(2))
            other = re.search(r'\bneighbourPatch\s+([\w.+-]+)\s*;', m.group(2))
            if own and other:
                made[m.group(1)] = (own.group(1), other.group(1))
    return sorted({tuple(sorted((own, made[other][0]))) for own, other in made.values() if other in made})


def _cells_at(grid, points):
    """The pairs (index into points, cell) of all cells of the grid that have one of the points as a corner."""
    from vtk.util.numpy_support import vtk_to_numpy
    offsets = vtk_to_numpy(grid.GetCells().GetOffsetsArray())
    corners = vtk_to_numpy(grid.GetCells().GetConnectivityArray())
    place = np.full(grid.GetNumberOfPoints(), -1, np.int64)
    place[points] = np.arange(len(points))
    hit = np.flatnonzero(place[corners] >= 0)
    cell = np.searchsorted(offsets, hit, side='right') - 1
    pair = np.unique(np.stack([place[corners[hit]], cell], 1), axis=0)
    return pair[:, 0], pair[:, 1]


def _middles(grid, P, cells):
    """The middle of the corners of each of these cells."""
    from vtk.util.numpy_support import vtk_to_numpy
    offsets = vtk_to_numpy(grid.GetCells().GetOffsetsArray())
    corners = vtk_to_numpy(grid.GetCells().GetConnectivityArray())
    one, back = np.unique(cells, return_inverse=True)
    n = offsets[one + 1] - offsets[one]
    at = np.concatenate([[0], np.cumsum(n)[:-1]])
    where = np.repeat(offsets[one] - at, n) + np.arange(n.sum())
    return (np.add.reduceat(P[corners[where]], at) / n[:, None])[back]


def _side(grid, P, points, arrays):
    """What the cells round each of the points hold: {'P', 'C': mean of their middles, 'V': {name: mean value}}."""
    at, cell = _cells_at(grid, points)
    n = np.maximum(np.bincount(at, minlength=len(points)), 1)

    def mean(v):
        v = v.reshape(len(cell), -1)
        return np.stack([np.bincount(at, v[:, k], len(points)) for k in range(v.shape[1])], 1) / n[:, None]
    return {'points': points, 'P': P[points], 'C': mean(_middles(grid, P, cell)), 'V': {k: mean(v[cell]) for k, v in arrays.items()},
            'found': np.bincount(at, minlength=len(points)) > 0}


def mend(grid, patches, folder):
    """Put the right values on the points of every couple of the mesh in <folder>/constant/polyMesh, in the volume grid and
    in the surfaces of the two sides ({name: surface}). -> how many points were set."""
    mesh = Path(folder) / 'constant' / 'polyMesh'
    f = mesh / 'boundary'
    text = f.read_text(errors='replace') if f.exists() else ''
    if 'nonConformalCyclic' not in text:
        return 0
    pairs = sides(text)
    if not pairs:
        return 0
    from scipy.spatial import cKDTree
    from vtk.util.numpy_support import vtk_to_numpy
    here = str(Path(__file__).resolve().parents[1] / 'summary')
    if here not in sys.path:
        sys.path.insert(0, here)
    from surface_fidelity import read_faces_flat
    offsets, labels = read_faces_flat(mesh / 'faces')
    if not len(labels) or int(labels.max()) >= grid.GetNumberOfPoints():
        return 0                                     # (not the points of this mesh)
    corners, fixed = {}, []
    for m in re.finditer(r'([A-Za-z_][\w.+-]*)\s*\{([^{}]*)\}', text):
        g = {k: re.search(r'\b%s\s+(\w+)\s*;' % k, m.group(2)) for k in ('type', 'nFaces', 'startFace')}
        if all(g.values()) and int(g['nFaces'].group(1)):
            a = int(g['startFace'].group(1))
            corners[m.group(1)] = np.unique(labels[offsets[a]:offsets[a + int(g['nFaces'].group(1))]])
            if m.group(1) not in {n for p in pairs for n in p} and g['type'].group(1) in ('wall', 'patch', 'mappedWall'):
                fixed.append(corners[m.group(1)])
    fixed = np.unique(np.concatenate(fixed)) if fixed else np.zeros(0, np.int64)       # a wall or an inlet keeps its value
    P = vtk_to_numpy(grid.GetPoints().GetData()).astype(float)
    cells, points = grid.GetCellData(), grid.GetPointData()
    arrays, target = {}, {}
    for i in range(points.GetNumberOfArrays()):
        name = points.GetArrayName(i)
        if cells.GetArray(name) is not None:
            arrays[name], target[name] = vtk_to_numpy(cells.GetArray(name)).astype(float), vtk_to_numpy(points.GetArray(i))
    done = 0
    for pair in pairs:
        if any(n not in corners for n in pair):
            continue
        both = [_side(grid, P, corners[n], arrays) for n in pair]
        for name, own, other in ((pair[0], both[0], both[1]), (pair[1], both[1], both[0])):
            value = dict(own['V'])
            near, who = cKDTree(other['P']).query(own['P'], k=min(3, len(other['P'])))
            near, who = near.reshape(len(own['P']), -1), who.reshape(len(own['P']), -1)
            reach = 4 * np.linalg.norm(own['P'] - own['C'], axis=1) + 4 * np.linalg.norm(other['P'] - other['C'], axis=1)[who[:, 0]]
            joined = near[:, 0] < reach
            if joined.mean() > 0.5:
                w = 1.0 / np.maximum(near, 1e-9 * reach[:, None])
                w /= w.sum(1)[:, None]
                there = (other['C'][who] * w[:, :, None]).sum(1)
                way = there - own['C']
                s = np.clip(((own['P'] - own['C']) * way).sum(1) / np.maximum((way * way).sum(1), 1e-300), 0, 1) * joined
                for k in value:
                    value[k] = own['V'][k] + s[:, None] * ((other['V'][k][who] * w[:, :, None]).sum(1) - own['V'][k])
            set_ = own['found'] & ~np.isin(own['points'], fixed)
            for k, v in value.items():
                target[k][own['points'][set_]] = v[set_].reshape((-1,) + target[k].shape[1:])
            done += int(set_.sum())
            surface = patches.get(name)
            if surface is not None and surface.GetNumberOfPoints():
                far, i = cKDTree(own['P']).query(vtk_to_numpy(surface.GetPoints().GetData()).astype(float))
                for k in value:
                    a = surface.GetPointData().GetArray(k)
                    if a is not None:
                        vtk_to_numpy(a)[:] = target[k][own['points'][i]]
                        a.Modified()
    for k in target:
        points.GetArray(k).Modified()
    return done
