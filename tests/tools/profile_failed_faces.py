#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Combine archived face, fixed-panel and join reports from one mesh.

Use the CSV reports from diagnose_cavity.py and screen_cell_joins.py.
A boundary on a pair of cells is independent of whether a boundary
face also failed. Compare labels only within the same written mesh.
"""
import argparse
import csv
from collections import Counter
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tools/summary'))
from mesh_repair import _cell_groups  # noqa: E402


def profile(case, panels, joins):
    with panels.open() as f:
        fixed = {}
        for row in csv.DictReader(f):
            face = int(row['face'])
            if face in fixed:
                raise ValueError(f'Duplicate panel result for face {face}')
            fixed[face] = row
    with joins.open() as f:
        boundaries = {}
        for row in csv.DictReader(f):
            faces = [int(x) for x in row['faces'].split()]
            if len(faces) != int(row['removed_failures']):
                raise ValueError('Incomplete list of joined faces')
            for face in faces:
                if face in boundaries:
                    raise ValueError(f'Duplicate cell pair for face {face}')
                boundaries[face] = (int(row['a']), int(row['b']), int(row['wall']))
    rows = Counter()
    for group in _cell_groups(case, len(fixed)):
        mixed = any(face[1] >= 0 for face in group) and any(face[1] < 0 for face in group)
        for a, b, face, _, _, patch, _ in group:
            screen = fixed.pop(face)
            if patch != screen['patch']:
                raise ValueError(f'Patch mismatch at face {face}')
            if b < 0:
                site = 'boundary face'
            else:
                u, v, count = boundaries.pop(face)
                if (u, v) != tuple(sorted((a, b))) or count < 0:
                    raise ValueError(f'Cell pair mismatch at face {face}')
                site = 'internal touching boundary' if count else 'internal away from boundary'
            rows[site, 'mixed' if mixed else 'one kind', screen['fixed_panels'], screen['wall_alone']] += 1
    if boundaries or fixed:
        raise ValueError('Reports are from different meshes')
    return rows


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', type=Path)
    parser.add_argument('panels', type=Path)
    parser.add_argument('joins', type=Path)
    args = parser.parse_args()
    table = profile(args.case, args.panels, args.joins)
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow(['site', 'group', 'fixed_panels', 'wall_alone', 'faces'])
    for key, count in sorted(table.items()):
        writer.writerow([*key, count])
