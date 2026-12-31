#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Group native failed faces by polygon shape using the saved VTK and CSV.

This is a read-only screen. A straight geometric run can contain vertices
essential to the adjacent layer cells. It does not authorise their removal.
"""
import argparse
from collections import Counter
import csv
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tools/summary'))
from layer_report import polygon_geometry  # noqa: E402


def polygons(case):
    with (case/'faceTetFailures.csv').open() as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        return
    vtk = case/'postProcessing/checkMesh/constant/tesseraFaceTets.vtk'
    with vtk.open() as stream:
        header = [stream.readline().strip() for _ in range(5)]
        if header[1:4] != ['Tessera face tetrahedra', 'ASCII', 'DATASET POLYDATA']:
            raise ValueError('Expected the ASCII meshFaceTets diagnostic')
        n = int(header[4].split()[1])
        xyz = np.array([stream.readline().split() for _ in range(n)], dtype=float)
        if xyz.shape != (n, 3) or not np.isfinite(xyz).all():
            raise ValueError('Invalid point list')
        record = stream.readline().split()
        if record != ['POLYGONS', str(len(rows)), str(n + len(rows))]:
            raise ValueError('CSV and VTK face counts disagree')
        offsets = [0]
        for row in rows:
            parts = list(map(int, stream.readline().split()))
            if not parts or parts[0] < 3 or parts[0] != len(parts)-1:
                raise ValueError('Invalid polygon')
            start = offsets[-1]
            stop = start + parts[0]
            if stop > n or parts[1:] != list(range(start, stop)):
                raise ValueError('Unexpected meshFaceTets vertex order')
            offsets.append(stop)
        if offsets[-1] != n or stream.read().strip():
            raise ValueError('Inconsistent VTK length')
    fc, area = polygon_geometry(xyz, np.array(offsets), np.arange(n), 0, len(rows),
                                area_centres=True)
    sizes = np.linalg.norm(area, axis=1)
    for i, row in enumerate(rows):
        centre = np.array([float(row[k]) for k in 'xyz'])
        if (not np.isclose(sizes[i], float(row['area']), rtol=1e-7, atol=1e-23)
                or (sizes[i] > 1e-25 and not np.allclose(centre, fc[i], rtol=0, atol=1e-9))):
            raise ValueError(f"Check that both reports are from one mesh at face {row['face']}")
        yield row, xyz[offsets[i]:offsets[i+1]]


def shape(points):
    segment = np.roll(points, -1, axis=0) - points
    length = np.linalg.norm(segment, axis=1)
    if (length == 0).any():
        return 'coincident endpoints'
    unit = segment / length[:, None]
    dot = np.sum(unit * np.roll(unit, 1, axis=0), axis=1)
    corners = np.flatnonzero(dot < 1 - 1e-11)
    if len(corners) == 4 and len(points) > 4:
        runs = (np.roll(corners, -1) - corners) % len(points)
        for start in range(2):
            a, b, c, d = np.roll(runs, -start)
            if a == c == 1 and b == d and b > 1:
                return f'two opposite runs of {b}'
    return 'other'


def profile(case):
    counts = Counter()
    kind = {('1', '1'): 'both', ('0', '1'): 'base only', ('1', '0'): 'centre only'}
    for row, pts in polygons(case):
        mode = kind[row['centreFailure'], row['baseFailure']]
        counts[row['patch'], len(pts), shape(pts), mode] += 1
    return counts


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', type=Path, nargs='+')
    cases = parser.parse_args().case
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow(['case', 'patch', 'vertices', 'outline', 'failed_test', 'faces'])
    for case in cases:
        for key, count in sorted(profile(case).items()):
            writer.writerow([case.name, *key, count])
