#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Measure the wetted part of the bar crossing the spherical domain.

Pass one or more boundary_audit.py report.json files for the
bar_leaning_through_curved_boundary regression or either thick-layer
variant of the same surface. No mesh is needed.
The ordinary audit retains its comparison against the entire input.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np


CASE = "bar_leaning_through_curved_boundary"
STL = Path(__file__).resolve().parents[1] / "regression/cases" / CASE / "constant/geom.stl"


def triangles(text, patch):
    """Read a named solid in the ASCII fixture."""
    region = text.split("solid " + patch + "\n", 1)[1].split("endsolid " + patch, 1)[0]
    points = [line.split()[1:] for line in region.splitlines()
              if line.strip().startswith("vertex ")]
    if not points or len(points) % 3:
        raise ValueError(f"Invalid triangles on {patch}")
    return np.array(points, dtype=float).reshape(-1, 3, 3)


def cross_vectors(faces):
    return np.cross(faces[:, 1] - faces[:, 0], faces[:, 2] - faces[:, 0])


def area(faces):
    return 0.5 * np.linalg.norm(cross_vectors(faces), axis=1).sum()


def trim(polygon, normal, height):
    """Clip an ordered polygon by a single plane, keeping the inside."""
    result = []
    for a, b in zip(polygon, polygon[1:] + polygon[:1]):
        u = a @ normal - height
        v = b @ normal - height
        if u <= 0:
            result.append(a)
        if (u < 0 < v) or (v < 0 < u):
            result.append(a + (b - a) * (u / (u - v)))
    return result


def wetted_area(body, far):
    """Intersect each body triangle with the convex triangulated outer wall."""
    normal = cross_vectors(far)
    lengths = np.linalg.norm(normal, axis=1)
    if not np.all(lengths > 0):
        raise ValueError("Degenerate outer wall")
    normal /= lengths[:, None]
    height = (normal * far[:, 0]).sum(axis=1)
    # The sphere in this fixture encloses the origin.
    normal[height < 0] *= -1
    height = np.abs(height)
    vertices = np.unique(far.reshape(-1, 3), axis=0)
    if not np.all(vertices @ normal.T <= height + 1e-10):
        raise ValueError("The outer wall must be convex and enclose the origin")

    total = 0.0
    for triangle in body:
        distances = triangle @ normal.T - height
        if np.any(distances.min(axis=0) > 0):
            continue
        polygon = list(triangle)
        # A convex combination cannot leave a half-space containing
        # all three original corners. Only visit the remaining planes.
        for k in np.flatnonzero(distances.max(axis=0) > 0):
            polygon = trim(polygon, normal[k], height[k])
            if len(polygon) < 3:
                break
        if len(polygon) >= 3:
            fan = [[polygon[0], polygon[i], polygon[i + 1]]
                   for i in range(1, len(polygon) - 1)]
            total += area(np.array(fan))
    return total


def compare(reports):
    source = STL.read_bytes()
    digest = hashlib.sha256(source).hexdigest()
    text = source.decode("ascii")
    body = triangles(text, "body")
    full = area(body)
    wetted = wetted_area(body, triangles(text, "far"))
    if not 0 < wetted < full:
        raise ValueError("Expected the bar to cross the domain boundary")
    for path in reports:
        report = json.loads(path.read_text())
        if report["surfaceSha256"] != digest:
            raise ValueError(f"{path} does not match the bar fixture")
        patch = report["patches"]["body"]
        if not math.isclose(patch["referenceArea"], full):
            raise ValueError(f"{path} does not match the bar fixture")
        measured = patch["meshArea"]
        if not math.isfinite(measured) or measured <= 0 or patch["nonTriangulatedOrDegenerateFaces"]:
            raise ValueError(f"Incomplete area measurement in {path}")
        yield dict(report=str(path), fullArea=full, wettedArea=wetted, meshArea=measured,
                   wettedErrorPct=100 * (measured / wetted - 1))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path, nargs="+")
    for row in compare(parser.parse_args().report):
        print(json.dumps(row, allow_nan=False))
