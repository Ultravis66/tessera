#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Where a mesh's checkMesh problems are: every face in the checkMesh sets
(constant/polyMesh/sets, from checkMesh -writeSets) and every face with
skewness above 3.5 is labelled by the surface patches within --radius of it
(e.g. "hub+outlet", "blade_2+hub"); counts and the worst value per label.

    tools/summary/bad_face_regions.py <case> <meshDebug> [--radius 0.002] [--json]

Runs meshDebug -catalog (OpenFOAM's own quality functions) on the case and
reads the surfaceFile (ASCII STL with named solids) from system/meshDict.
"""
import argparse
import json
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import vtk

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'schema'))
from foamdict import load  # noqa: E402


def stl_solids(path):
    text = Path(path).read_text(errors='replace')
    out = []
    for name, body in re.findall(r'solid[ \t]*(\S*)(.*?)endsolid', text, re.S):
        v = np.array(re.findall(r'vertex\s+(\S+)\s+(\S+)\s+(\S+)', body), float)
        pts = vtk.vtkPoints()
        cells = vtk.vtkCellArray()
        for i, p in enumerate(v):
            pts.InsertNextPoint(*p)
        for t in range(len(v) // 3):
            cells.InsertNextCell(3, [3 * t, 3 * t + 1, 3 * t + 2])
        pd = vtk.vtkPolyData()
        pd.SetPoints(pts)
        pd.SetPolys(cells)
        loc = vtk.vtkCellLocator()
        loc.SetDataSet(pd)
        loc.BuildLocator()
        out.append((name, loc))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('case')
    ap.add_argument('meshDebug')
    ap.add_argument('--radius', type=float, default=0.002)
    ap.add_argument('--json', action='store_true')
    a = ap.parse_args()
    case = Path(a.case).resolve()
    cat = case / 'catalog.json'
    subprocess.run([a.meshDebug, '-case', str(case), '-catalog', str(cat), '-limit', '100000'],
                   capture_output=True, check=True)
    d = json.loads(cat.read_text())
    md = load(str(case / 'system' / 'meshDict'))
    solids = stl_solids(case / md['surfaceFile'].strip('"'))

    def label(at):
        near = []
        for name, loc in solids:
            cp = [0.0, 0.0, 0.0]
            cid = vtk.reference(0)
            sid = vtk.reference(0)
            d2 = vtk.reference(0.0)
            loc.FindClosestPoint(at, cp, cid, sid, d2)
            if d2.get() ** 0.5 <= a.radius:
                near.append(name)
        return '+'.join(sorted(near)) or 'interior'

    res = {}
    for e in d['entries']:
        if e['kind'] != 'face':
            continue
        if e['name'] in ('upperTriangularFace', 'faceTetFailures'):
            continue
        by = defaultdict(lambda: [0, 0.0])
        for it in e['items']:
            k = label(it['at'])
            by[k][0] += 1
            by[k][1] = max(by[k][1], float(it.get('value') or 0))
        res[e['name']] = {k: {'count': v[0], 'worst': v[1]} for k, v in sorted(by.items(), key=lambda x: -x[1][0])}
    if a.json:
        print(json.dumps(res, indent=1))
        return
    for name, by in res.items():
        tot = sum(v['count'] for v in by.values())
        print(f'{name}: {tot}')
        for k, v in by.items():
            print(f'    {k:30s} {v["count"]:6d}   worst {v["worst"]:.4g}')


if __name__ == '__main__':
    main()
