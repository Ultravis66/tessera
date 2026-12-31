# SPDX-License-Identifier: GPL-3.0-or-later
"""Find clustered wall-to-interior failures on a checked, serial mesh."""
import csv
import json
import math
import re
from collections import defaultdict
from pathlib import Path

from mesh_verdict import same_mesh


def _cell_groups(case, count):
    """Group failed faces that share owner or neighbour cells, transitively."""
    parent = {}

    def root(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    faces = []
    with (case / 'faceTetFailures.csv').open() as stream:
        previous = -1
        for i, row in enumerate(csv.DictReader(stream)):
            a, b = int(row['owner']), int(row['neighbour'])
            point = tuple(float(row[k]) for k in 'xyz')
            area = float(row['area'])
            number = int(row['face'])
            if (number <= previous or a == b or row['centreFailure'] not in ('0', '1')
                    or row['baseFailure'] not in ('0', '1') or area < 0 or a < 0 or b < -1
                    or i >= count or not math.isfinite(area)
                    or not all(math.isfinite(x) for x in point)):
                raise ValueError("Invalid face report")
            previous = number
            if b >= 0:
                parent[root(b)] = root(a)
            faces.append((a, b, number, point, area, row['patch'],
                          row['centreFailure'] == row['baseFailure'] == '1'))
    if len(faces) != count:
        raise ValueError("Incomplete face report")
    clusters = defaultdict(list)
    for f in faces:
        clusters[root(f[0])].append(f)
    return list(clusters.values())


def failure_profile(case, count):
    """Read a saved diagnostic. This can never certify a current mesh."""
    groups = _cell_groups(Path(case), count)
    profile = dict(failed=count, internal=0, boundary=0, bothTests=0, groups=len(groups),
                   singletons=0, largest=0, internalOnly=0, boundaryOnly=0, mixed=0,
                   mixedInternal=0)
    for group in groups:
        inside = sum(face[1] >= 0 for face in group)
        n = len(group)
        profile['internal'] += inside
        profile['boundary'] += n-inside
        profile['bothTests'] += sum(face[6] for face in group)
        profile['largest'] = max(n, profile['largest'])
        profile['singletons'] += n == 1
        if inside == n:
            profile['internalOnly'] += n
        elif not inside:
            profile['boundaryOnly'] += n
        else:
            profile['mixed'] += n
            profile['mixedInternal'] += inside
    return profile


# a mesh with such faces passes with a note; the runner once gave it a verdict of its own
WITH_FACE_TETS = ('PASS', 'REVIEW(face-tets)')


def wall_stacks(case, acceptance):
    """Return connected groups by shared cell. Face numbering is local to this mesh."""
    case = Path(case)
    if not acceptance or acceptance.get('verdict') not in WITH_FACE_TETS:
        return []
    count = acceptance.get('faceTets', 0)
    # The GUI must stay responsive even if a mesh has millions of errors.
    if not 3 <= count <= 100000 or 'meshFiles' not in acceptance or not same_mesh(case, acceptance):
        return []
    try:
        clusters = _cell_groups(case, count)
    except ValueError:
        return []
    sites = []
    for group in clusters:
        # Several failed layers must share cells with an actual boundary
        # defect. This excludes isolated tiny slivers and pure core failures.
        wall = [r for r in group if r[1] < 0 and r[4] > 0]
        inside = [r for r in group if r[1] >= 0]
        if not wall or len(inside) < 2:
            continue
        hits = sum(r[6] for r in inside)
        if not hits:
            continue
        face = max(wall, key=lambda r: (r[4], -r[2]))
        span = max(math.dist(face[3], r[3]) for r in group)
        length = math.sqrt(face[4])
        if span > 2*length:
            continue
        # Use an adjacent failed cap as a viewing direction only. It shares
        # the boundary cell, so the camera can approach from the mesh side.
        adjacent = [r[3] for r in inside if face[0] in r[:2] and r[3] != face[3]]
        view = min(adjacent, key=lambda p: math.dist(p, face[3]), default=None)
        sites.append(dict(face=face[2], centre=face[3], patch=face[5],
                          length=length, span=span, faces=len(group), both=hits,
                          adjacentCentre=view))
    return sorted(sites, key=lambda p: (-p['both'], -p['faces'], -p['length'], p['face']))


def refinement_plans(case, summary, settings):
    """Suggest bounded spacing changes. A face area estimates the footprint,
    not the original octree level. The user can inspect the sphere before applying it.
    """
    if not isinstance(summary, dict) or summary.get('status') not in WITH_FACE_TETS:
        return []
    try:
        sites = wall_stacks(case, summary.get('acceptance'))
        if not sites:
            return []
        coarse = float(settings['maxCellSize'])
        boundary = float(settings.get('boundaryCellSize') or coarse)
        local = settings.get('localRefinement', {})
        objects = settings.get('objectRefinements', {})
        sizes = [float(row['cellSize']) for d in (local, objects) for row in d.values()
                 if isinstance(row, dict) and 'cellSize' in row]
        sizes.extend((coarse, boundary))
        if not all(math.isfinite(h) and h > 0 for h in sizes):
            return []
        quality = settings.get('meshQuality', {})
        floor = float(quality.get('minRefinementCellSize', min(coarse/256, min(sizes)/4)))
        if not math.isfinite(floor) or floor < 0:
            return []
        layers = settings.get('boundaryLayers', {})
        per_patch = layers.get('patchBoundaryLayers', {})
        plan = []
        for site in sites:
            patch = site['patch']
            name = 'repairFace%d' % site['face']
            if name in objects:
                continue
            # Round to an octree level. Use the patch's specified size as
            # an upper bound, including when the wall face is an agglomerate.
            size = min(boundary, coarse, float(local.get(patch, {}).get('cellSize', coarse)))
            level = max(0, math.ceil(math.log2(coarse/size)-1e-9),
                        round(math.log2(coarse/site['length'])))
            h = math.ldexp(coarse, -level)
            th = float(per_patch.get(patch, {}).get('targetLayerThickness',
                                                     layers.get('targetLayerThickness', 0)))
            # Cover the footprint and the beginning of its transition to the core.
            radius = max(2.5*h, 2*site['length']+site['span'], h+1.25*th)
            if not math.isfinite(radius) or radius <= 0 or h <= 0:
                continue
            cell = h/4 if site['both'] >= 3 else h/2
            # Avoid asking for an unbounded fine region. Keep the requested
            # minimum as a hard floor after rounding, too.
            while cell < h and (cell < floor or radius > 12*cell):
                cell *= 2
            if cell >= h:
                continue
            choice = dict(site, name=name, cellSize=cell, radius=radius)
            # A previous repair can change the number of bad layers at a
            # site. Allow the same two-level trial if the limits still fit.
            finer = cell / 2
            if finer >= max(floor, h/4) and radius <= 12*finer:
                choice['finerCellSize'] = finer
            plan.append(choice)
        return plan
    except (OSError, ValueError, KeyError, TypeError, AttributeError, OverflowError, csv.Error):
        # A missing or stale diagnostic may never generate edit suggestions.
        return []


def repair_sphere(change):
    """Identify a single reviewed sphere in the saved change, in metres."""
    try:
        edits = change['edits']
        if len(edits) != 4:
            return None
        base = next(iter(edits)).rsplit('/', 1)[0]
        if not re.fullmatch(r'objectRefinements/repairFace[0-9]+', base):
            return None
        if edits[base + '/type'] != 'sphere':
            return None
        centre = tuple(map(float, edits[base + '/centre']))
        radius = float(edits[base + '/radius'])
        spacing = float(edits[base + '/cellSize'])
        if (len(centre) != 3 or not all(map(math.isfinite, centre + (radius, spacing)))
                or radius <= 0 or spacing <= 0):
            return None
        return centre, radius
    except (KeyError, TypeError, ValueError, OverflowError, AttributeError):
        return None


def compare_refinement(source, result, sphere):
    """Compare the current checked meshes at the same physical location.
    Face IDs and cell IDs do not survive a remesh.
    """
    centre, radius = sphere

    def measure(folder):
        if (folder / '.checking').exists():
            raise ValueError('Checks still running')
        info = json.loads((folder / 'run_summary.json').read_text())
        gate = info['acceptance']
        status = (folder / 'STATUS').read_text().split()[0]
        if (status not in ('PASS', 'REVIEW(face-tets)', 'REVIEW(layers)')
                or gate['verdict'] != status or info['status'] != status
                or not same_mesh(folder, gate)
                or not 0 <= gate['faceTets'] <= 100000):
            raise ValueError('Missing or stale result')
        inside = near = total = 0
        last = -1
        with (folder / 'faceTetFailures.csv').open() as stream:
            rows = csv.DictReader(stream)
            if not {'face', 'x', 'y', 'z'}.issubset(rows.fieldnames or []):
                raise ValueError('Missing face report')
            for row in rows:
                face = int(row['face'])
                distance = math.dist(centre, tuple(float(row[k]) for k in 'xyz'))
                if face <= last or total >= gate['faceTets'] or not math.isfinite(distance):
                    raise ValueError('Invalid face report')
                last = face
                inside += distance <= radius
                near += distance <= 2*radius
                total += 1
        if total != gate['faceTets'] or not same_mesh(folder, gate):
            raise ValueError('Incomplete face report')
        return dict(inside=inside, nearby=near, total=total)

    try:
        return dict(source=measure(source), result=measure(result), radius=radius)
    except (OSError, TypeError, ValueError, KeyError, IndexError, OverflowError, csv.Error):
        return None
