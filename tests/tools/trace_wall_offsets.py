#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Independently trace inward offsets on failing boundary faces of a written mesh.

Run after meshFaceTets on a serial case. The production warning compares the
normal component of the nearest source point with volume divided by wall area.
Here a second measurement intersects an actual normal ray with the mapped
input triangles and walks through the owner/neighbour graph. A crossing can
be a side face, so the number of crossings is not a layer count.
"""
import argparse
from collections import defaultdict
import csv
from pathlib import Path
import sys

import numpy as np
import vtk

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tools/summary'))
from boundary_audit import (Locator, indexed_polydata, load, load_surface,
                            patch_mapping, read_mesh)
from layer_report import polygon_geometry, read_labels, read_patches

FIELDS = ('face', 'patch', 'owner', 'depth_m', 'projected_m', 'over_depth',
          'ray_m', 'status', 'crossings', 'last_cell', 'internal_faces', 'distances_m')


def hits(triangles, start, direction):
    """Ray-plane distances for triangles containing the intersection."""
    a, b, c = (triangles - start).transpose(1, 0, 2)
    n = np.cross(b-a, c-a)
    den = n @ direction
    good = np.abs(den) > 1e-12 * np.linalg.norm(n, axis=1)
    t = np.einsum('ij,ij->i', n, a) / np.where(good, den, 1.)
    p = t[:, None] * direction
    floor = -1e-10 * np.einsum('ij,ij->i', n, n)
    for v, w in ((a, b), (b, c), (c, a)):
        good &= np.einsum('ij,ij->i', np.cross(w-v, p-v), n) >= floor
    return t[good]


def source_hit(surface, triangles, start, direction, width):
    candidates = vtk.vtkIdList()
    surface.locator.FindCellsAlongLine(start, start+width*direction, width*1e-10, candidates)
    indices = [candidates.GetId(i) for i in range(candidates.GetNumberOfIds())]
    if not indices:
        return None
    t = hits(triangles[indices], start, direction)
    t = t[(t > width*1e-10) & (t <= width)]
    return float(t.min()) if len(t) else None


class Cells:
    """Gather just the cells reached by this round of rays in one label scan."""

    def __init__(self, case):
        self.points, self.offsets, self.labels, self.patches = read_mesh(case)
        pm = case/'constant/polyMesh'
        self.owner = read_labels(pm/'owner')
        self.neighbour = read_labels(pm/'neighbour')[:min(s for _, s, n in self.patches if n)]
        self.count = 1 + max(self.owner.max(), self.neighbour.max(initial=-1))
        self.shell = {}
        self.geometry = {}
        self.volumes = {}

    def collect(self, requested):
        missing = set(requested) - self.shell.keys()
        if not missing:
            return
        marked = np.zeros(self.count, dtype=bool)
        marked[list(missing)] = True
        keep = marked[self.owner]
        keep[:len(self.neighbour)] |= marked[self.neighbour]
        selected = np.flatnonzero(keep)
        sizes = self.offsets[selected+1] - self.offsets[selected]
        bounds = np.r_[0, np.cumsum(sizes)]
        local = np.repeat(self.offsets[selected]-bounds[:-1], sizes) + np.arange(bounds[-1])
        ids = self.labels[local]
        fc, area = polygon_geometry(self.points, bounds, ids, 0, len(selected), area_centres=True)
        for cell in missing:
            self.shell[cell] = []
        for j, f in enumerate(selected):
            ring = self.points[ids[bounds[j]:bounds[j+1]]]
            self.geometry[f] = (fc[j], area[j], ring)
            a = self.owner[f]
            b = self.neighbour[f] if f < len(self.neighbour) else -1
            if a in missing:
                self.shell[a].append((f, b, 1))
            if b in missing:
                self.shell[b].append((f, a, -1))
        for cell in missing:
            faces = self.shell[cell]
            ref = np.mean([self.geometry[f][0] for f, _, _ in faces], axis=0)
            self.volumes[cell] = sum(s * (self.geometry[f][0]-ref) @ self.geometry[f][1]
                                     for f, _, s in faces) / 3

    def advance(self, row):
        cell = row['cell']
        start, unit, eps = row['start'], row['unit'], row['width'] * 1e-9
        skip = row['path'][-1][0]
        last = row['path'][-1][1]
        exits = []
        for face, other, sign in self.shell[cell]:
            if face == skip:
                continue
            centre, area, ring = self.geometry[face]
            tri = np.stack((ring, np.roll(ring, -1, axis=0), np.broadcast_to(centre, ring.shape)), axis=1)
            t = hits(tri, start, unit)
            t = t[t > last + eps]
            if len(t):
                if np.ptp(t) > eps:
                    return 'folded interface'
                exits.append((t[0], face, other, sign * (area @ unit)))
        exits.sort()
        if not exits:
            return 'no exit'
        t, f, other, outward = exits[0]
        if t > row['ray_m'] + eps:
            return 'reached source'
        if abs(t-row['ray_m']) <= eps or (len(exits) > 1 and exits[1][0]-t <= eps):
            return 'ambiguous crossing'
        if outward <= 0 or other in row['visited']:
            return 'inconsistent crossing'
        if other < 0:
            return 'intervening boundary'
        row['path'].append((f, t))
        row['visited'].add(other)
        row['cell'] = other
        return 'walking'


# Mirror only the geometric tests on the wall in stackRepair::wallVolume.
# No attempted cell is committed. The input is the independently written
# face, so a viable ring here still needs a legal stack and a volume fit.
RING_FIELDS = ('face', 'patch', 'vertices', 'scale', 'projection_ratio',
               'area_change_pct', 'min_area_ratio', 'min_cosine',
               'worst_ratio', 'worst_distance_m', 'worst_limit_m', 'panel',
               'sample', 'fixed_edges_over_limit', 'passes_wall_geometry')


def wall_rings(geometry, locator):
    """Test each proposed inset and locate its worst wall-distance sample."""
    centre, area, corners = geometry
    n = len(corners)
    size = np.linalg.norm(area)
    if n < 3 or n > 12 or size <= 0:
        return
    # A quad per original edge, plus the central polygon. The quad's
    # first edge is immutable in this template. All other edges can move.
    i = np.arange(n)
    j = np.roll(i, -1)
    labels = np.r_[np.stack((i, j, n+j, n+i), axis=1).ravel(), n+i]
    offsets = np.r_[np.arange(n+1)*4, 5*n]
    for scale in (0.5, 0.3, 0.7):
        initial = centre + scale*(corners-centre)
        dist, ring, _ = locator.closest(initial)
        projection = float(dist.max()/(0.05*np.sqrt(size)))
        points = np.vstack((corners, ring))
        centres, normals = polygon_geometry(points, offsets, labels, 0, n+1, area_centres=True)
        areas = np.linalg.norm(normals, axis=1)
        if not np.all(np.isfinite(centres)) or areas.min() <= 0:
            yield dict(vertices=n, scale=scale, projection_ratio=projection, passes_wall_geometry=False)
            continue
        tilt = float(np.min((normals @ area)/(size*areas)))
        changed = float(areas.sum()/size - 1.)
        smallest = float(areas.min()/size)
        following = np.arange(1, len(labels)+1)
        following[offsets[1:]-1] = offsets[:-1]
        midpoints = 0.5*(points[labels] + points[labels[following]])
        distance, _, _ = locator.closest(np.vstack((centres, midpoints)))
        panel = np.r_[np.arange(n+1), np.repeat(np.arange(n+1), np.diff(offsets))]
        limits = 0.05*np.sqrt(areas[panel])
        ratios = distance/limits
        worst = int(np.argmax(ratios))
        k = int(panel[worst])
        edge = worst - (n+1) - offsets[k]
        sample = ('centre' if worst <= n else 'original edge' if edge == 0 and k < n else
                  'inset edge' if k == n or edge == 2 else 'radial edge')
        fixed = int(np.count_nonzero(ratios[n+1+offsets[:n]] > 1.))
        yield dict(vertices=n, scale=scale, projection_ratio=projection,
                   area_change_pct=changed*100, min_area_ratio=smallest, min_cosine=tilt,
                   worst_ratio=float(ratios[worst]), worst_distance_m=float(distance[worst]),
                   worst_limit_m=float(limits[worst]), panel=k, sample=sample,
                   fixed_edges_over_limit=fixed,
                   passes_wall_geometry=bool(projection <= 1 and abs(changed) <= 0.02
                                             and smallest > 1e-4 and tilt > 0.8 and ratios[worst] <= 1))


def trace(case, limit=24, rings=None):
    settings = load(case/'system/meshDict')
    source = case/str(settings['surfaceFile']).strip('"')
    patches = read_patches(case/'constant/polyMesh/boundary')
    work = defaultdict(list)
    with (case/'faceTetFailures.csv').open() as stream:
        for row in csv.DictReader(stream):
            if int(row['neighbour']) < 0:
                work[row['patch']].append(row)
    if not work:
        return
    mesh = Cells(case)
    names, points, triangles, regions = load_surface(source)
    mapping, _, _ = patch_mapping(names, mesh.patches, settings, {})
    mapped = np.asarray([mapping[name] for name in names])[regions]
    # Reject stale labels before using any of them as array indices.
    for patch, rows in work.items():
        for r in rows:
            f = int(r['face'])
            if not (len(mesh.neighbour) <= f < len(mesh.owner)
                    and int(r['owner']) == mesh.owner[f]
                    and any(p['name'] == patch and p['start'] <= f < p['start']+p['n']
                            for p in patches)):
                raise ValueError('Failure labels disagree with written face %d' % f)
    mesh.collect(int(r['owner']) for rows in work.values() for r in rows)
    result = []
    for patch, rows in work.items():
        target = triangles[mapped == patch]
        if not len(target):
            for r in rows:
                yield dict(face=r['face'], patch=patch, owner=r['owner'], status='unmapped source')
            continue
        locator = Locator(indexed_polydata(points, target))
        data = points[target]
        centres = np.array([mesh.geometry[int(r['face'])][0] for r in rows])
        _, nearest, _ = locator.closest(centres)
        for r, start, near in zip(rows, centres, nearest):
            f, c = int(r['face']), int(r['owner'])
            p = next(p for p in patches if p['start'] <= f < p['start']+p['n'])
            if not np.allclose(
                    start, [float(r[k]) for k in 'xyz'], rtol=0, atol=1e-9):
                raise ValueError('Failure data disagree with written face %d' % f)
            if p['type'] not in ('wall', 'patch'):
                continue
            area = mesh.geometry[f][1]
            size = np.linalg.norm(area)
            if size <= 0 or mesh.volumes[c] <= 0:
                raise ValueError('Nonpositive face area or cell volume')
            if rings is not None:
                for sample in wall_rings(mesh.geometry[f], locator):
                    rings.writerow(dict(face=f, patch=patch, **sample))
            unit = -area/size
            width = np.sqrt(size)
            signed = float((near-start) @ unit)
            depth = mesh.volumes[c]/size
            ray = source_hit(locator, data, start, unit, width) if signed > depth else None
            status = ('walking' if ray is not None else
                      'no local intersection' if signed > depth else 'within depth')
            result.append(dict(face=f, patch=patch, owner=c, depth_m=depth,
                               projected_m=signed, over_depth=bool(signed > depth), ray_m=ray,
                               status=status, cell=c, visited={c}, path=[(f, 0.)],
                               start=start, unit=unit, width=width))
    for step in range(limit+1):
        active = [r for r in result if r['status'] == 'walking']
        if not active:
            break
        mesh.collect(r['cell'] for r in active)
        for row in active:
            row['status'] = mesh.advance(row)
            if len(row['path']) > limit+1:
                row['status'] = 'limit reached'
    for row in result:
        if row['status'] == 'walking':
            row['status'] = 'limit reached'
        path = row['path'][1:]
        if row['status'] == 'reached source':
            row.update(crossings=len(path), last_cell=row['cell'])
        row.update(internal_faces=' '.join(str(f) for f, _ in path),
                   distances_m=' '.join(str(t) for _, t in path))
        yield {key: row.get(key) for key in FIELDS}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', type=Path)
    parser.add_argument('--rings', type=Path,
                        help='Write mapped wall inset diagnostics to a new CSV file')
    args = parser.parse_args()
    vtk.vtkSMPTools.Initialize(1)
    writer = csv.DictWriter(sys.stdout, fieldnames=FIELDS, lineterminator='\n')
    writer.writeheader()
    if args.rings is None:
        writer.writerows(trace(args.case))
    else:
        with args.rings.open('x') as stream:
            output = csv.DictWriter(stream, fieldnames=RING_FIELDS, lineterminator='\n')
            output.writeheader()
            writer.writerows(trace(args.case, rings=output))
