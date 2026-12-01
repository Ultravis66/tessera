#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare complete planar opening footprints and rims against the input tessellation."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from boundary_audit import load, load_surface, patch_mapping, read_mesh


def footprint(faces):
    from shapely.geometry import Polygon
    from shapely.ops import unary_union
    from shapely.validation import make_valid

    polygons = []
    invalid = 0
    winding = [0, 0]
    for vertices in faces:
        if len(vertices) < 3:
            invalid += 1
            continue
        face = Polygon(vertices)
        if face.is_valid and face.area > 0:
            polygons.append(face)
            winding[int(face.exterior.is_ccw)] += 1
            continue
        # Keep the report measurable, but never accept an invalid face. A
        # repaired polygon can also return lines from collapsed portions.
        invalid += 1
        pieces = [make_valid(face)]
        while pieces:
            part = pieces.pop()
            if part.geom_type == 'Polygon' and part.area > 0:
                polygons.append(part)
            elif hasattr(part, 'geoms'):
                pieces.extend(part.geoms)
    if not polygons:
        raise ValueError('patch contains no faces with positive projected area')
    union = unary_union(polygons)
    return union, invalid, max(0., math.fsum(p.area for p in polygons) - union.area), min(winding)


def measure(source_points, triangles, mesh_points, offsets, labels, start, count, metres, area_pct):
    source = source_points[np.unique(triangles)]
    origin = source.mean(axis=0)
    _, _, axes = np.linalg.svd(source - origin, full_matrices=False)
    if len(axes) < 3:
        raise ValueError('reference patch has fewer than three independent point labels')
    size = np.ptp(source, axis=0).max()
    source_residual = np.max(np.abs((source - origin) @ axes[2]))
    if not size or source_residual > min(metres, 1e-6 * size):
        raise ValueError(f'reference patch has no single plane within tolerance (residual {source_residual:g} m)')
    local_offsets = offsets[start:start + count + 1]
    ids, local = np.unique(labels[local_offsets[0]:local_offsets[-1]], return_inverse=True)
    local_offsets = local_offsets - local_offsets[0]
    mesh = mesh_points[ids] - origin
    if not np.isfinite(mesh).all():
        raise ValueError("mesh patch has nonfinite coordinates")
    off_plane = np.abs(mesh @ axes[2])
    src_ids, local_tri = np.unique(triangles, return_inverse=True)
    projected = (source_points[src_ids] - origin) @ axes[:2].T
    ref, bad_ref, ref_overlap, source_reversed = footprint(projected[local_tri.reshape(-1, 3)])
    projected = mesh @ axes[:2].T
    written, bad_mesh, mesh_overlap, mesh_reversed = footprint(
        projected[local[a:b]] for a, b in zip(local_offsets[:-1], local_offsets[1:]))
    pct = 100 / ref.area
    missing = ref.difference(written).area * pct
    excess = written.difference(ref).area * pct
    # Both complete boundary lines include every hole. A polygonal GEOS
    # buffer is inscribed in the ideal circular buffer at convex corners,
    # so this containment check is conservative close to the threshold.
    ref_rim, mesh_rim = ref.boundary, written.boundary
    rim_ok = (ref_rim.buffer(metres).covers(mesh_rim)
              and mesh_rim.buffer(metres).covers(ref_rim))
    failures = []
    if bad_ref or bad_mesh:
        failures.append('invalid projected face')
    if mesh_reversed:
        failures.append('inconsistent mesh face winding')
    if max(ref_overlap, mesh_overlap) * pct > area_pct:
        failures.append('overlapping faces')
    if max(missing, excess) > area_pct:
        failures.append('opening footprint')
    if not rim_ok:
        failures.append('rim displacement')
    if off_plane.max() > metres:
        failures.append('plane displacement')
    return dict(passed=not failures, failures=failures, referenceAreaM2=ref.area,
                missingPct=missing, excessPct=excess, maximumPlaneDistanceM=float(off_plane.max()),
                worstPlanePoint=mesh_points[ids[off_plane.argmax()]].tolist(),
                referencePlaneResidualM=float(source_residual), rimsWithinTolerance=bool(rim_ok),
                referenceInvalidFaces=bad_ref, meshInvalidFaces=bad_mesh,
                referenceMinorityWindingFaces=source_reversed, meshMinorityWindingFaces=mesh_reversed,
                referenceOverlapPct=ref_overlap * pct, meshOverlapPct=mesh_overlap * pct)


def check(case, names, metres, area_pct):
    settings = load(case / 'system/meshDict')
    regions, points, triangles, ids = load_surface(case / str(settings['surfaceFile']).strip('"'))
    mesh_points, offsets, labels, patches = read_mesh(case)
    targets, _, _ = patch_mapping(regions, patches, settings, {})
    boundaries = {name: (start, count) for name, start, count in patches if count}
    report = {}
    for name in names:
        tri = triangles[np.isin(ids, [i for i, r in enumerate(regions) if targets[r] == name])]
        try:
            if name not in boundaries or not len(tri):
                raise ValueError('missing mesh patch or corresponding reference surface')
            report[name] = measure(points, tri, mesh_points, offsets, labels, *boundaries[name], metres, area_pct)
        except ValueError as exc:
            report[name] = dict(passed=False, failures=[str(exc)])
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', type=Path)
    parser.add_argument('patch', nargs='+', help='written patch name')
    parser.add_argument('--distance-m', required=True, type=float, help='maximum plane and in-plane rim error in metres')
    parser.add_argument('--area-pct', required=True, type=float, help='maximum missing, excess or overlapping area as percent of reference')
    args = parser.parse_args()
    if not (math.isfinite(args.distance_m) and args.distance_m > 0 and math.isfinite(args.area_pct)
            and 0 <= args.area_pct <= 100):
        parser.error('supply a positive finite distance and an area percentage between 0 and 100')
    try:
        report = check(args.case, args.patch, args.distance_m, args.area_pct)
    except ImportError as exc:
        parser.exit(2, f'Opening footprint analysis requires Shapely 1.8 or later ({exc}).\n')
    except (OSError, ValueError) as exc:
        parser.exit(2, f'Could not measure opening: {exc}\n')
    print(json.dumps(report, indent=2, allow_nan=False))
    return 0 if all(r['passed'] for r in report.values()) else 1


if __name__ == '__main__':
    raise SystemExit(main())
