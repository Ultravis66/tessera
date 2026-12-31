#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Replay a proposed wall subdivision against the original named surface.

This read-only test covers the wall geometry of a larger connected repair.
It does not create layer cells, certify a mesh or change the GUI verdict.
"""
import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path

import numpy as np

from trace_wall_offsets import Locator, indexed_polydata, load_surface, polygon_geometry


def require(condition, message):
    if not condition:
        raise ValueError(message)


def edges(ring):
    require(len(set(ring)) == len(ring) >= 3, 'Invalid polygon')
    return list(zip(ring, ring[1:] + ring[:1]))


def outline(polygons):
    directed = [e for polygon in polygons for e in edges(polygon)]
    unique = set(directed)
    require(len(directed) == len(unique), 'Duplicate oriented edge')
    return {(u, v) for u, v in unique if (v, u) not in unique}


def geometry(vertices):
    n = len(vertices)
    centres, vectors = polygon_geometry(
        vertices, np.array([0, n]), np.arange(n), 0, 1, area_centres=True)
    area = np.linalg.norm(vectors[0])
    require(np.isfinite(area) and area > 0, 'Zero or invalid area')
    return centres[0], vectors[0] / area, area


def check(plan, locator):
    points = list(np.asarray(plan['points'], dtype=float))
    n = len(points)
    parents = [w['parent'] for w in plan['walls']]
    owners = {}
    for ring in parents:
        require(min(ring) >= 0 and max(ring) < n, 'Invalid parent vertex')
        _, _, area = geometry(np.array([points[i] for i in ring]))
        for e in edges(ring):
            require(e not in owners, 'Inconsistent parent winding')
            owners[e] = area

    splits = defaultdict(list)
    for q in plan['projections']:
        u, v = q['edge']
        t, index = q['fraction'], q['vertex']
        require((u, v) in owners and (v, u) in owners, 'Attempt to split a perimeter edge')
        require(0 < t < 1 and index == len(points), 'Invalid projection')
        base = (1 - t) * points[u] + t * points[v]
        distance, projected, _ = locator.closest(base[None, :])
        limit = 0.05 * np.sqrt(min(owners[u, v], owners[v, u]))
        require(distance[0] <= limit, f'Projection exceeds shift limit on edge {u}, {v}')
        points.append(projected[0])
        splits[u, v].append((t, index))
        splits[v, u].append((1 - t, index))

    points = np.asarray(points)
    children = []
    worst_error = 0
    for wall in plan['walls']:
        face, ring, parts = wall['face'], wall['parent'], wall['children']
        _, normal, size = geometry(points[ring])
        rim = []
        for u, v in edges(ring):
            rim.append(u)
            rim.extend(i for _, i in sorted(splits.get((u, v), [])))
        require(outline(parts) == set(edges(rim)), f'Mismatched rim on face {face}')
        require(all(set(g) <= set(rim) for g in parts), f'Foreign vertex on face {face}')
        require(sum(len(g) - 2 for g in parts) == len(rim) - 2,
                f'Invalid subdivision on face {face}')
        total = 0
        for g in parts:
            vertices = points[g]
            centre, axis, area = geometry(vertices)
            require(area > 0.08 * size and axis @ normal > 0.9, f'Invalid child on face {face}')
            following = np.roll(vertices, -1, axis=0)
            cross = np.cross(vertices - centre, following - centre)
            require(np.all(cross @ axis > 0), f'Inverted centre fan on face {face}')
            samples = np.vstack((centre, 0.5 * (vertices + following)))
            distance, _, _ = locator.closest(samples)
            require(np.max(distance) <= 0.05 * np.sqrt(area), f'Off-surface child on face {face}')
            total += area
        error = abs(total / size - 1)
        require(error <= 0.02, f'Area change exceeds 2% on face {face}')
        worst_error = max(worst_error, error)
        children.extend(parts)
    border = outline(parents)
    require(outline(children) == border, 'External perimeter changed')
    return (f'{len(parents)} parents, {len(children)} children, {len(points)-n} projections, '
            f'{len(border)} unchanged exterior edges, max area change {worst_error:.4%}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('surface', type=Path, help='Original vp1304_mrf.fms')
    parser.add_argument('--plan', type=Path,
                        default=Path(__file__).parent / 'refill' / 'connected_wall.json')
    args = parser.parse_args()
    plan = json.loads(args.plan.read_text())
    digest = hashlib.sha256(args.surface.read_bytes()).hexdigest()
    require(digest == plan['sourceSHA256'], 'Wrong source file for this fixture')
    names, points, triangles, zones = load_surface(args.surface)
    selection = np.asarray(names)[zones] == plan['zone']
    require(selection.any(), 'Missing surface zone')
    locator = Locator(indexed_polydata(points, triangles[selection]))
    print('Surface only,', check(plan, locator))


if __name__ == '__main__':
    main()
