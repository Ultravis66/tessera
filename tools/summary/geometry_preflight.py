#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Advisory geometry checks on the source selected in the pending meshDict.

No mesh or solver files are read. Distances are in the input coordinates.
"""
import argparse
import json
import math
import re
import sys
from pathlib import Path

import numpy as np

TOOLS = Path(__file__).resolve().parents[1]
for directory in ('summary', 'mesher_mcp', 'schema'):
    path = str(TOOLS / directory)
    if path not in sys.path:
        sys.path.append(path)
import layer_plan
from foamdict import load
from geometry import read_any

MAX_BYTES = 48 * 1024 * 1024
MAX_TRIANGLES = 600000
MAX_SAMPLES = 2048
MAX_FINDINGS = 32
MAX_CROSSINGS = 24
MAX_QUERIES = 32768
REL_TOL = 1e-8


def _num(value, default=0.0):
    try:
        x = float(value)
        if math.isfinite(x) and x > 0:
            return x
    except (ValueError, TypeError, OverflowError):
        pass
    return default


def _point(p):
    return [float(x) for x in p]


def _yes(value):
    return str(value).lower() in ('1', 'on', 'yes', 'true')


def _target(md, name):
    """Same nominal octree rounding as GUI patch_sizes for a standalone run."""
    base = _num(md.get('maxCellSize'))
    local = md.get('localRefinement') or {}
    patch = local.get(name)
    if patch is None:
        patch = next((item for key, item in local.items() if str(key).startswith('"')
                      and layer_plan.patch_matches(key, name)), {})
    requested = _num(patch.get('cellSize')) if isinstance(patch, dict) else 0
    if isinstance(patch, dict) and 'additionalRefinementLevels' in patch:
        requested = base / 2**min(40, int(_num(patch.get('additionalRefinementLevels'))))
    want = min(base, _num(md.get('boundaryCellSize'), base), requested or base)
    size = base
    for _ in range(40):
        if size <= (1 + 1e-9) * want:
            break
        size /= 2
    return size


def _settings(md, names, patches, mesher):
    specs = {name: {'size': _num(patches.get(name, {}).get('size')) or _target(md, name),
                    'type': patches.get(name, {}).get('type')} for name in names}
    if not all(item['size'] for item in specs.values()):
        raise ValueError('A positive maxCellSize or wall cell size is required.')
    glob, local, exclude = layer_plan.request(md)
    for name in names:
        n = layer_plan.request_for(name, glob, local, exclude, mesher)['nLayers']
        if n < 0 or n > 512:
            raise ValueError('Layer count outside the preflight range of 0 to 512.')
    plan = layer_plan.plan(md, specs, mesher=mesher)
    sizes = np.array([specs[name]['size'] for name in names])
    stacks = np.array([_num(plan['patches'].get(name, {}).get('stack')) for name in names])
    cut_cells = layer_plan.uses_cut_cells(md, mesher)
    gaps = {}
    for key, spec in (md.get('gapFill') or {}).items():
        if not isinstance(spec, dict):
            continue
        pair = spec.get('patches')
        if not isinstance(pair, list) or len(pair) != 2:
            raise ValueError(f'gapFill {key} needs two patch names.')
        key_pair = tuple(sorted(str(p).strip('"') for p in pair))
        cells = _num(spec.get('cellsAcrossGap', 6))
        if cells < 3 or not cells.is_integer():
            raise ValueError(f'gapFill {key} needs an integer cellsAcrossGap of at least 3.')
        gaps[key_pair] = (str(key), int(cells), _num(spec.get('maxGap')))
    return sizes, stacks, cut_cells, gaps


def _gap_names(name):
    # Match gapFill::triangleGaps, including FMS pieces named patch_<number>.
    base = re.sub(r'_[0-9]+$', '', name)
    return (name, base) if name != base else (name,)


def _features(path, n_points):
    """Read the fourth FMS list only. A CAD triangulation edge is not a feature."""
    if path.suffix.lower() != '.fms':
        return np.empty((0, 2), dtype=np.int64)
    data = path.read_bytes()
    # The source reader accepts the standard ((a b c) patch) face format.
    # Skip patch/point/face lists and stop before any named subsets.
    header = re.search(rb'\)\s*\d+\s*\)\s*\)\s*(\d+)\s*\(', data)
    if not header or int(header.group(1)) == 0:
        return np.empty((0, 2), dtype=np.int64)
    pos = header.end()
    end = re.compile(rb'\)\s*\)').search(data, pos)
    if not end:
        raise ValueError('Incomplete FMS feature edge list.')
    rows = np.asarray(re.findall(rb'\(\s*(\d+)\s+(\d+)\s*\)', data[pos:end.end()]), dtype=np.int64)
    if len(rows) != int(header.group(1)) or np.any(rows >= n_points):
        raise ValueError('Invalid FMS feature edges.')
    return rows


def _topology(points, faces, regions, names, features, summary, warn):
    """Count all incidences. Winding disagreement alone is not an open shell."""
    n_points = len(points)
    left = faces.ravel()
    right = np.roll(faces, -1, axis=1).ravel()
    keys = np.minimum(left, right) * n_points + np.maximum(left, right)
    order = np.argsort(keys, kind='stable')
    sorted_keys = keys[order]
    start = np.r_[0, np.flatnonzero(np.diff(sorted_keys)) + 1]
    counts = np.diff(np.r_[start, len(order)])
    pairs = start[counts == 2]
    winding = left < right
    flipped = pairs[winding[order[pairs]] == winding[order[pairs + 1]]]
    for key, which, desc in (
        ('nonManifoldEdges', start[counts > 2], 'edges with more than two incident triangles'),
        ('openEdges', start[counts == 1], 'open edges'),
        ('inconsistentEdges', flipped, 'edges with inconsistent winding'),
    ):
        summary[key] = len(which)
        if len(which):
            k = order[which[0]]
            p = (points[left[k]] + points[right[k]]) / 2
            warn(key, f'{len(which)} {desc}. Check the surface before relying on inside/outside classification.',
                 [names[regions[k // 3]]], p, count=len(which))
    # Prioritise authored features for a geometry probe.
    near = np.zeros(len(faces), dtype=bool)
    if len(features):
        fkeys = features.min(1)*n_points + features.max(1)
        near = np.isin(keys, fkeys).reshape(-1, 3).any(axis=1)
    summary['featureEdges'] = len(features)
    # Reuse this adjacency for sharp layered ridges, separately from the
    # opposed-wall test (which must never count a common edge as a gap).
    return near, order[pairs] // 3, order[pairs+1] // 3


def _narrow_patches(md, points, faces, regions, names, area2, sizes, summary, warn):
    """A patch can vanish without two walls facing each other across a gap.

    Screen all named patches, including non-wall boundary types. The axis
    span is only a width estimate. The native planner separately checks
    connectivity and the actual refinement budget before assigning a size.
    """
    counts = np.bincount(regions, minlength=len(names))
    area = .5*np.bincount(regions, weights=area2, minlength=len(names))
    span = np.zeros(len(names))
    for axis in range(3):
        x = points[faces, axis]
        low, high = np.full(len(names), np.inf), np.full(len(names), -np.inf)
        np.minimum.at(low, regions, x.min(axis=1))
        np.maximum.at(high, regions, x.max(axis=1))
        span = np.maximum(span, high-low)
    narrow = np.flatnonzero((counts > 0) & (area > 0) & (span >= 4*sizes) & (area < .75*sizes*span))
    summary['narrowPatches'] = len(narrow)
    if not len(narrow):
        return
    first = np.full(len(names), len(regions))
    np.minimum.at(first, regions, np.arange(len(regions)))
    auto = _yes(md.get('protectNarrowPatches', True))
    for i in narrow:
        w = area[i]/span[i]
        advice = ('Automatic protection can refine eligible connected strips by up to two levels.'
                  if auto else 'Automatic narrow-patch protection is off.')
        warn('narrowPatch', f'Estimated width {w:.4g} m is smaller than the {sizes[i]:.4g} m '
             f'patch size. {advice} Check the area and ends after snapping.',
             [names[i]], points[faces[first[i]]].mean(axis=0), width=float(w),
             cellsAcross=float(w/sizes[i]))


def _sharp_layers(points, faces, regions, names, normals, neighbours, near, stacks, summary, warn):
    summary['sharpLayerEdges'] = 0
    if not summary['closed'] or summary['inconsistentEdges'] or not stacks.any():
        return
    # On a consistently wound surface, a near reversal at a common edge
    # represents a thin wedge or a deep groove. Do not infer which side.
    left, right = neighbours
    worst = {}
    for first in range(0, len(left), 65536):
        a, b = left[first:first+65536], right[first:first+65536]
        dot = np.einsum('ij,ij->i', normals[a], normals[b])
        hits = (dot < -.96) & (stacks[regions[a]] > 0) & (stacks[regions[b]] > 0)
        summary['sharpLayerEdges'] += int(hits.sum())
        for k in np.flatnonzero(hits):
            i, j = int(a[k]), int(b[k])
            key = tuple(sorted((names[regions[i]], names[regions[j]])))
            if key not in worst or dot[k] < worst[key][0]:
                worst[key] = (dot[k], i, j)
    for key, (cosine, i, j) in worst.items():
        edge = sorted(set(faces[i]).intersection(faces[j]))
        x = points[edge].mean(axis=0)
        angle = math.degrees(math.acos(min(1., -cosine)))
        warn('sharpLayerEdge', f'The crease between layered walls measures {angle:.2g}°. '
             'Check edge fidelity and local layer thinning.', list(key), x,
             openingDegrees=angle, nearFeature=bool(near[i] or near[j]),
             sourceTriangles=[i, j])


def _take(ids, n):
    if n >= len(ids):
        return ids
    return ids[(np.arange(n)*len(ids) + len(ids)//2)//n] if n else []


def _samples(regions, valid, near, area, preferred, budget):
    """Deterministic, stratified sampling without a quadratic patch-pair loop."""
    ids = np.flatnonzero(valid)
    if len(ids) <= budget:
        return ids
    selected = {}

    def add(group, n):
        for k in _take(group, min(n, budget-len(selected))):
            selected[int(k)] = None

    # Give each patch a chance. A small named tip should not lose its
    # probe because the surrounding case is dominated by the far field.
    _, first = np.unique(regions[ids], return_index=True)
    preferred_ids = ids[preferred[regions[ids]]]
    add(preferred_ids, budget//5)
    add(ids[first], budget)
    add(ids[near[ids]], budget//5)
    # Combine area-weighted sites with uniform triangle-index coverage.
    sums = np.cumsum(area[ids])
    probes = (np.arange(budget) + 0.5) * sums[-1]/budget
    add(ids[np.searchsorted(sums, probes)], budget//5)
    add(ids, budget)
    if len(selected) < budget:
        add(ids[~np.isin(ids, list(selected))], budget)
    return np.asarray(list(selected), dtype=np.int64)


class _Rays:
    """First hits only. Do not look through a nearer wall to find a target."""

    def __init__(self, points, faces, span):
        import vtk
        from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray
        xyz = vtk.vtkPoints()
        xyz.SetData(numpy_to_vtk(np.ascontiguousarray(points), deep=True))
        polys = vtk.vtkCellArray()
        polys.SetData(numpy_to_vtkIdTypeArray(np.arange(len(faces)+1, dtype=np.int64)*3, deep=True),
                      numpy_to_vtkIdTypeArray(faces.ravel(), deep=True))
        data = vtk.vtkPolyData()
        data.SetPoints(xyz)
        data.SetPolys(polys)
        self.locator = vtk.vtkStaticCellLocator()
        self.locator.SetDataSet(data)
        self.locator.BuildLocator()
        self.step = max(1e-10*span, 32*np.spacing(np.max(np.abs(points))))
        self.span = span*1.05
        self.cell = vtk.vtkGenericCell()
        self.t, self.sub, self.face = vtk.reference(0.), vtk.reference(0), vtk.reference(0)
        self.x, self.param = [0.]*3, [0.]*3
        self.calls = 0

    def hit(self, x, direction, reach):
        if self.calls >= MAX_QUERIES:
            raise ValueError('The interactive scan exhausted its ray budget.')
        self.calls += 1
        if self.locator.IntersectWithLine(x + self.step*direction, x + reach*direction,
                                          self.step*0.01, self.t, self.x, self.param,
                                          self.sub, self.face, self.cell):
            return int(self.face.get()), np.array(self.x)
        return None

    def inside(self, point, normals):
        # Opposed surfaces can be two sides of one solid. Count intersections
        # to free space instead of trusting outward normals on nested shells.
        # Two independent off-axis rays must agree. Near-edge crossings,
        # grazing contacts and very deep stacks are inconclusive.
        votes = []
        for v in ((1., .317, -.421), (-.527, 1., .193), (.249, -.613, 1.)):
            d = np.array(v)/np.linalg.norm(v)
            x = point
            for n in range(MAX_CROSSINGS):
                hit = self.hit(x, d, self.span)
                if not hit:
                    votes.append(bool(n % 2))
                    break
                i, q = hit
                a, b, _ = self.param
                if (min(a, b, 1-a-b) < 1e-7 or abs(normals[i] @ d) < 1e-5
                        or np.linalg.norm(q-x) < 2*self.step):
                    break
                x = q
            if len(votes) == 2:
                return votes[0] if votes[0] == votes[1] else None
        return None


def _scan(path, md, patches, mesher, budget, summary, caveats, warn):
    size = path.stat().st_size
    if size > MAX_BYTES:
        raise ValueError(f'The source exceeds the {MAX_BYTES//1048576} MiB interactive scan limit.')
    names, points, raw = read_any(path)
    points = np.asarray(points, dtype=np.float64)
    raw = np.asarray(raw, dtype=np.int64)
    if (points.ndim != 2 or points.shape[1] != 3 or not len(points) or
            raw.ndim != 2 or raw.shape[1] != 4 or not len(raw) or not names):
        raise ValueError('The source contains no usable triangulated surface.')
    if len(points) > 2000000 or len(names) > 16384:
        raise ValueError('Too many points or patches for an interactive source scan.')
    if len(raw) > MAX_TRIANGLES:
        raise ValueError(f'The source exceeds the {MAX_TRIANGLES} triangle interactive scan limit.')
    if (not np.isfinite(points).all() or np.min(raw) < 0 or
            np.max(raw[:, :3]) >= len(points) or np.max(raw[:, 3]) >= len(names)):
        raise ValueError('Invalid surface coordinates, vertex or patch indices.')
    if len(set(names)) != len(names):
        raise ValueError('Duplicate source patch names make refinement assignments ambiguous.')
    span = float(np.linalg.norm(np.ptp(points, axis=0)))
    if not math.isfinite(span) or span <= 0:
        raise ValueError('The source has no finite extent.')
    faces, regions = np.ascontiguousarray(raw[:, :3]), raw[:, 3]
    summary.update(triangles=len(faces), points=len(points), patches=len(names))
    features = _features(path, len(points))
    near, left, right = _topology(points, faces, regions, names, features, summary, warn)
    p, q, r = (points[faces[:, j]] for j in range(3))
    normals = np.cross(q-p, r-p)
    centroids = (p+q+r)/3
    del p, q, r
    area2 = np.linalg.norm(normals, axis=1)
    valid = area2 > (span*1e-12)**2
    normals[valid] /= area2[valid, None]
    summary['degenerateTriangles'] = int((~valid).sum())
    if not valid.all():
        i = np.flatnonzero(~valid)[0]
        warn('degenerateTriangles', 'Zero-area triangles make inside/outside classification unreliable.',
             [names[regions[i]]], centroids[i], count=summary['degenerateTriangles'])
    ordered = np.sort(faces, axis=1)
    keys = (ordered[:, 0]*len(points) + ordered[:, 1])*len(points) + ordered[:, 2]
    order = np.argsort(keys, kind='stable')
    duplicates = order[1:][np.diff(keys[order]) == 0]
    summary['duplicateTriangles'] = len(duplicates)
    if len(duplicates):
        i = duplicates[0]
        warn('duplicateTriangles', 'Repeated triangles can make the surface side ambiguous.',
             [names[regions[i]]], centroids[i], count=len(duplicates))
    closed = not any(summary[k] for k in ('nonManifoldEdges', 'openEdges', 'degenerateTriangles',
                                          'duplicateTriangles'))
    summary['closed'] = closed
    if not valid.any():
        raise ValueError('All source triangles have zero area.')
    types = layer_plan.surface_patch_types(path, md, names)
    patches = {n: dict(patches.get(n, {}), type=patches.get(n, {}).get('type') or types[n])
               for n in names}
    openings = [str(patches[n]['type']).lower() in
                ('symmetryplane', 'symmetry', 'empty', 'wedge', 'cyclic', 'cyclicami', 'patch')
                for n in names]
    sizes, stacks, cut, gaps = _settings(md, names, patches, mesher)
    if not cut:
        _narrow_patches(md, points, faces, regions, names, area2, sizes, summary, warn)
    _sharp_layers(points, faces, regions, names, normals, (left, right), near, stacks, summary, warn)
    del left, right
    minimum = 3 if cut else 5
    summary.update(path='cutCell' if cut else 'snapped', gapCellScreen=minimum)
    gap_names = {name for pair in gaps for name in pair}
    aliases = [_gap_names(name) for name in names]
    preferred = np.array([any(p in gap_names for p in names_) for names_ in aliases]) | (stacks > 0)
    ids = _samples(regions, valid, near, area2, preferred, budget)
    summary['sampledTriangles'] = len(ids)
    summary['sampledFeatureTriangles'] = int(near[ids].sum())
    summary['sampledPatches'] = len(np.unique(regions[ids]))
    rays = _Rays(points, faces, span)
    if rays.step >= 0.01*np.min(sizes):
        raise ValueError('Source coordinate precision is too low relative to the requested cell size.')
    caveats.append('Widths use first normal hits on sampled source triangles. They are not global minima or a mesh validity test.')
    caveats.append('Sizes and layer heights are nominal. Local refinement, gap filling and layer retraction can change the written mesh.')
    if closed:
        caveats.append('Odd crossing parity denotes the enclosed mesh region. An excluded interval can be a thin part or space between disconnected domains.')
    else:
        caveats.append('Open or conflicting surface topology prevents distinguishing a fluid gap from solid material.')
    if summary['sampledPatches'] < len(names):
        caveats.append('Some patches had no valid sampled triangle.')
    if md.get('objectRefinements') or md.get('anisotropicSources'):
        caveats.append('Object refinements and anisotropic scaling are not included in these patch sizes.')
    summary['rayOffset'] = float(rays.step)
    observed = set()
    reach = min(rays.span, max(minimum*np.max(sizes), 2*np.max(stacks)))
    if gaps:
        reach = rays.span
    for i in ids:
        a = int(regions[i])
        x = centroids[i]
        for direction in (normals[i], -normals[i]):
            result = rays.hit(x, direction, reach)
            if not result:
                continue
            j, y = result
            # Ignore adjoining faces, including a folded edge or an acute
            # crease. A transverse side cannot substantiate a gap either.
            if (i == j or not valid[j] or abs(normals[i] @ normals[j]) < 0.90
                    or any(u == v for u in faces[i] for v in faces[j])):
                continue
            width = float(np.linalg.norm(y-x))
            if width <= 2*rays.step:
                continue
            b = int(regions[j])
            summary['opposedSamples'] += 1
            cell = float(min(sizes[a], sizes[b]))
            stack = float(stacks[a])+float(stacks[b])
            if not math.isfinite(stack):
                raise ValueError('Combined layer thickness is not finite.')
            across = width/cell
            pair = None
            if gaps:
                pairs = (tuple(sorted((u, v))) for u in aliases[a] for v in aliases[b])
                pair = next((p for p in pairs if p in gaps and
                             (not gaps[p][2] or width <= (1+REL_TOL)*gaps[p][2])), None)
            rule = gaps.get(pair)
            # A deliberately thin section bounded by two symmetry planes
            # is not a wall clearance. Keep explicit layers and named gaps.
            if openings[a] and openings[b] and not rule and not stack:
                continue
            insufficient = across < minimum*(1-REL_TOL)
            overlap = stack >= width*(1-REL_TOL)
            if not insufficient and not overlap and not rule:
                continue
            fluid = rays.inside((x+y)/2, normals) if closed else None
            if fluid is False and across >= 1-REL_TOL:
                continue
            names_here = [names[a], names[b]]
            info = dict(opposite=_point(y), distance=width, targetCellSize=cell,
                        cellsAcross=across, stackThickness=stack,
                        nearFeature=bool(near[i] or near[j]),
                        sourceTriangles=[int(i), int(j)])
            if fluid is False:
                summary['thinSamples'] += 1
                warn('thinPart', f'An excluded thickness of {width:.4g} spans only {across:.2g} nominal cells. '
                     'Check both wall sheets and refine locally.', names_here, x, **info)
                continue
            if fluid is None:
                summary['ambiguousSamples'] += 1
                warn('ambiguousSide', f'Opposed sheets are {width:.4g} apart. The fluid side is uncertain. '
                     'Check closure and surface intersections.', names_here, x, **info)
                continue
            if rule:
                observed.add(pair)
                summary['protectedGapSamples'] += 1
                info.update(gapFill=rule[0], requestedCellsAcross=rule[1])
            if insufficient and (not rule or rule[1] < minimum):
                extra = f' gapFill requests {rule[1]:g}.' if rule else ''
                warn('gapCells', f'Gap {width:.4g} spans {across:.2g} nominal cells before gap refinement.'
                     f'{extra} Check for at least {minimum} cells across the written gap.',
                     names_here, x, **info)
            if overlap:
                extra = ' gapFill may cap the layers.' if rule else ''
                warn('layerFit', f'The nominal stacks total {stack:.4g} in a gap of {width:.4g}. '
                     f'Check first height and remaining core space.{extra}', names_here, x, **info)
            if rule:
                warn('protectedGap', f'gapFill requests {rule[1]:g} cells across this pair. Verify the actual count after meshing.',
                     names_here, x, severity='info', **info)
    summary['rayQueries'] = rays.calls
    missed = sorted(set(gaps)-observed)
    if missed:
        labels = ', '.join(' / '.join(pair) for pair in missed[:5])
        caveats.append(f'No eligible sample for {len(missed)} gapFill pairs ({labels}). '
                       'Confirm patch names, maxGap and coverage.')
    return not missed


def preflight(case, md=None, patches=None, mesher='cartesianMesh', *, sample_limit=MAX_SAMPLES):
    """Return JSON-ready advice without changing the case or the supplied settings."""
    summary = dict(triangles=0, sampledTriangles=0, featureEdges=0, openEdges=0,
                   nonManifoldEdges=0, opposedSamples=0, thinSamples=0,
                   protectedGapSamples=0, ambiguousSamples=0)
    caveats = []
    groups = {}

    def warn(code, message, names, where, severity='warning', **detail):
        key = (code, tuple(sorted(names)))
        previous = groups.get(key, {})
        count = previous.get('samples', 0) + 1
        if not previous or detail.get('distance', 0) < previous.get('distance', 0):
            groups[key] = dict(code=code, severity=severity, message=message, patches=names,
                               location=_point(where), **detail)
        groups[key]['samples'] = count

    status = 'unknown'
    try:
        root = Path(case)
        if md is None:
            md = load(root/'system'/'meshDict')
        path = root / str(md.get('surfaceFile', '')).strip('"')
        if not path.is_file():
            raise ValueError('No readable source surface selected in meshDict.')
        if mesher != 'cartesianMesh':
            raise ValueError('This source scan currently supports three-dimensional cartesianMesh cases.')
        budget = max(1, min(MAX_SAMPLES, int(sample_limit)))
        complete = _scan(path, md, patches or {}, mesher, budget, summary, caveats, warn)
        if any(item['severity'] == 'warning' for item in groups.values()):
            status = 'review'
        elif complete and summary['sampledPatches'] == summary['patches']:
            status = 'clear'
    except (OSError, ValueError, TypeError, AttributeError, ArithmeticError, RuntimeError,
            ImportError, IndexError, KeyError, re.error) as exc:
        caveats.append(f'Source scan incomplete. {exc}')
    findings = sorted(groups.values(), key=lambda g: (g['severity'] == 'info',
                      g.get('cellsAcross', -1), g['code'], g['patches']))
    summary['findingGroups'] = len(findings)
    if len(findings) > MAX_FINDINGS:
        caveats.append(f'Showing {MAX_FINDINGS} of {len(findings)} finding groups.')
    return dict(schemaVersion=1, status=status, findings=findings[:MAX_FINDINGS],
                caveats=caveats, summary=summary)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', type=Path)
    parser.add_argument('--samples', type=int, default=MAX_SAMPLES)
    args = parser.parse_args()
    print(json.dumps(preflight(args.case, sample_limit=args.samples), allow_nan=False, indent=2))
