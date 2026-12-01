#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check finished wing-in-sphere meshes directly against their input surface."""
import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
import vtk
from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray

from fixture import REPO, VARIANTS, WALLS

sys.path[:0] = [str(REPO / "tools/summary"), str(REPO / "tools/preprocess")]
from layer_coverage import read_boundary_types  # noqa: E402
from surface import Model  # noqa: E402
from surface_fidelity import load, read_faces_flat, read_list  # noqa: E402

# A discrepancy above 20 mm is a detached wall or a missing offset column.
LOCAL_LIMIT = 0.020
# Compare face-centre depth and total area affected by pits. The area measure
# uses a fraction of each face's size and a floor for small faces.
PIT_LIMITS = {
    "A0_cut_nolayers": (0.0055, 0.00025),
    "A_cut_cp": (0.0075, 0.00035),
}
SPIKE_LIMITS = {"B0_snap_nolayers": 0.005, "B_snap_cp": 0.004}
FULL_LAYER_AREA_MIN = {"A_cut_cp": {"tip": 60}, "C_offset": dict.fromkeys(WALLS, 85)}


def poly_data(points, offsets, point_ids):
    vertices = vtk.vtkPoints()
    vertices.SetData(numpy_to_vtk(points, deep=True))
    cells = vtk.vtkCellArray()
    cells.SetData(
        numpy_to_vtkIdTypeArray(offsets, deep=True),
        numpy_to_vtkIdTypeArray(point_ids, deep=True),
    )
    data = vtk.vtkPolyData()
    data.SetPoints(vertices)
    data.SetPolys(cells)
    return data


def distances(locator, points):
    closest = [0.0, 0.0, 0.0]
    cell, sub_id, distance_sq = vtk.reference(0), vtk.reference(0), vtk.reference(0.0)
    out = np.empty(len(points))
    for i, point in enumerate(points):
        locator.FindClosestPoint(point, closest, cell, sub_id, distance_sq)
        out[i] = math.sqrt(distance_sq)
    return out


def boundary_geometry(case):
    pm = case / "constant/polyMesh"
    patches = {
        name: (start, count)
        for name, kind, start, count in read_boundary_types(pm / "boundary")
        if kind == "wall" and count > 0
    }
    if set(patches) != set(WALLS):
        raise ValueError(f"expected the three non-empty wing walls, found {sorted(patches)}")

    points = read_list(pm / "points", "points")
    offsets, labels = read_faces_flat(pm / "faces")
    ranges = [slice(start, start + count) for start, count in patches.values()]
    face_sizes = np.diff(offsets)
    sizes = np.concatenate([face_sizes[faces] for faces in ranges])
    labels = np.concatenate([labels[offsets[faces.start]:offsets[faces.stop]] for faces in ranges])
    offsets = np.concatenate(([0], np.cumsum(sizes)))
    unique, ids = np.unique(labels, return_inverse=True)
    wall_points = points[unique]

    coords = wall_points[ids]
    starts = offsets[:-1]
    centres = np.add.reduceat(coords, starts, axis=0) / sizes[:, None]
    # The area vector is half the sum of cross products of consecutive
    # polygon vertices measured from the centre.
    coords -= np.repeat(centres, sizes, axis=0)
    following = np.arange(1, len(coords) + 1)
    following[offsets[1:] - 1] = starts
    area_vectors = 0.5 * np.add.reduceat(np.cross(coords, coords[following]), starts, axis=0)
    areas = np.linalg.norm(area_vectors, axis=1)

    connectivity = vtk.vtkPolyDataConnectivityFilter()
    connectivity.SetInputData(poly_data(wall_points, offsets, ids))
    connectivity.SetExtractionModeToAllRegions()
    connectivity.Update()
    return patches, wall_points, centres, areas, connectivity.GetNumberOfExtractedRegions()


def wing_geometry(case):
    settings = load(case / "system/meshDict")
    surface = Model.load(case / str(settings["surfaceFile"]).strip('"'))
    regions = [i for i, patch in enumerate(surface.patches) if patch["type"] == "wall"]
    if {surface.patches[i]["name"] for i in regions} != set(WALLS):
        raise ValueError("input surface must contain the three wing walls")
    triangles = surface.T[np.isin(surface.R, regions)]
    unique, ids = np.unique(triangles.ravel(), return_inverse=True)
    locator = vtk.vtkStaticCellLocator()
    locator.SetDataSet(poly_data(surface.P[unique], np.arange(len(triangles) + 1) * 3, ids))
    locator.BuildLocator()

    tri = surface.P[triangles]
    area = 0.5 * np.linalg.norm(np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]), axis=1).sum()
    return locator, area


def inspect_layers(summary, variant, patches):
    _, _, layers = VARIANTS[variant]
    if not layers:
        return {}, []

    evidence = {}
    failures = []
    report = summary.get("layerReport", {})
    for name, (_, count) in patches.items():
        layer = report.get(name, {})
        if layer.get("faces") != count:
            failures.append(f"{name} layer report does not match the wall face count")
            continue
        coverage = layer["areaWithLayersPct"]
        full_coverage = layer["areaWithAllLayersPct"]
        stack = layer["stack"]
        evidence[name] = {
            "covered_pct": coverage,
            "full_pct": full_coverage,
            "median_layers": layer["layersMedian"],
            "median_stack_mm": 1000 * stack,
        }
        min_full = FULL_LAYER_AREA_MIN.get(variant, {}).get(name, 90)
        min_coverage = 97 if variant == "C_offset" else 98
        if coverage < min_coverage or full_coverage < min_full or layer["layersMedian"] != layers:
            failures.append(f"{name} layer count or wall area coverage below the requested limits")
        if variant == "C_offset":
            min_stack = 0.005 if name == "tip" else 0.028
            if not min_stack <= stack <= 0.040:
                failures.append(f"{name} median layer stack height outside the expected range")
    return evidence, failures


def check(case, variant):
    patches, points, centres, areas, components = boundary_geometry(case)
    locator, exact_area = wing_geometry(case)
    vertex_dist = distances(locator, points)
    centre_dist = distances(locator, centres)
    local = centre_dist <= LOCAL_LIMIT
    pits = local & (centre_dist > np.maximum(0.6 * np.sqrt(areas), 0.0005))
    rim = (np.abs(points[:, 2]) >= 0.58) & (points[:, 0] < 0.95)
    area_error = 100 * (areas.sum() / exact_area - 1)
    local_depth = float(centre_dist[local].max(initial=0))
    pit_area = float(areas[pits].sum())
    max_vertex = float(vertex_dist.max())
    rim_vertex = float(vertex_dist[rim].max(initial=0))
    evidence = {
        "wall_components": components,
        "wall_area_error_pct": area_error,
        "distant_wall_faces": int((~local).sum()),
        "peak_face_centre_error_mm": 1000 * float(centre_dist.max()),
        "local_peak_face_centre_error_mm": 1000 * local_depth,
        "area_of_off_surface_faces_cm2": 10000 * pit_area,
        "peak_vertex_error_mm": 1000 * max_vertex,
        "peak_rim_vertex_error_mm": 1000 * rim_vertex,
        "vertices_over_1mm": int((vertex_dist > 0.001).sum()),
    }

    failures = []
    if components != 1 or not local.all() or max_vertex > LOCAL_LIMIT:
        failures.append("detached wing wall or wall farther than 20 mm from the input")
    if abs(area_error) > 2:
        failures.append("wing wall area differs from the input by more than 2%")
    if variant in PIT_LIMITS:
        depth_limit, area_limit = PIT_LIMITS[variant]
        if local_depth > depth_limit or pit_area > area_limit:
            failures.append("wing wall pit depth or area above limit")
    if variant in SPIKE_LIMITS and (max_vertex > SPIKE_LIMITS[variant] or rim_vertex > 0.0025):
        failures.append("snap left a wing wall vertex above its distance limit")
    if variant == "C_offset" and (max_vertex > 0.010 or pit_area > 0.0006):
        failures.append("offset wall fidelity below limit")

    summary_file = case / "run_summary.json"
    summary = json.loads(summary_file.read_text()) if summary_file.is_file() else {}
    if summary.get("status") != "PASS" or not summary.get("checkMesh", {}).get("regular", {}).get("ok"):
        failures.append("run_mesher.sh must finish and regular checkMesh must pass")
    layer_evidence, layer_failures = inspect_layers(summary, variant, patches)
    if layer_evidence:
        evidence["layers"] = layer_evidence
    return evidence, failures + layer_failures


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path, help="root containing the five variants, or one case with --variant")
    parser.add_argument("--variant", choices=VARIANTS, help="check one case using this variant's thresholds")
    args = parser.parse_args()
    cases = {args.variant: args.path} if args.variant else {name: args.path / name for name in VARIANTS}
    ok = True
    for variant, case in cases.items():
        try:
            evidence, failures = check(case, variant)
        except (OSError, ValueError, KeyError) as exc:
            evidence, failures = {}, [str(exc)]
        print(json.dumps({"variant": variant, "case": str(case), "measurements": evidence, "failures": failures}), flush=True)
        ok &= not failures
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
