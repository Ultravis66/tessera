#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Assign tier and tab to schema entries that still have the generated guess.

Stock cfMesh settings are basic or advanced; the fork's core features
(patch roles, boundary-layer method, quality targets) too; every other fork
setting is experimental and goes on the Experimental tab. Hand-edited
entries (summary no longer 'TODO') are not touched.

    tools/schema/classify.py
"""
from pathlib import Path

import yaml

SCHEMA = Path('schema/meshDict.schema.yaml')

BASIC = {
    ('/', 'surfaceFile'), ('/', 'maxCellSize'), ('/', 'minCellSize'),
    ('/', 'boundaryCellSize'), ('/', 'localRefinement'), ('/', 'objectRefinements'),
    ('/', 'boundaryLayers'), ('/', 'renameBoundary'), ('/', 'meshQuality'),
    ('/boundaryLayers', 'nLayers'), ('/boundaryLayers', 'thicknessRatio'),
    ('/boundaryLayers', 'maxFirstLayerThickness'), ('/boundaryLayers', 'patchBoundaryLayers'),
    ('/boundaryLayers', 'boundaryLayerArchitecture'), ('/boundaryLayers', 'patchRoles'),
    ('/meshQuality', 'targetMaxSkewness'), ('/meshQuality', 'maxRefinementPasses'),
}
STOCK_ROOT = {
    'boundaryCellSizeRefinementThickness', 'keepCellsIntersectingBoundary',
    'checkForGluedMesh', 'enforceGeometryConstraints', 'nonManifoldMeshing',
    'allowDisconnectedDomains', 'surfaceMeshRefinement', 'edgeMeshRefinement',
    'anisotropicSources', 'meshQualitySettings', 'workflowControls',
    'decomposePolyhedraIntoTetsAndPyrs', 'patchCellSize', 'subsetCellSize',
    'keepCellsIntersectingPatches', 'removeCellsIntersectingPatches',
}
STOCK_PREFIXES = (
    '/localRefinement/', '/objectRefinements/', '/surfaceMeshRefinement/',
    '/edgeMeshRefinement/', '/anisotropicSources/', '/renameBoundary',
    '/patchCellSize/', '/subsetCellSize/', '/boundaryLayers/optimisationParameters',
    '/boundaryLayers/patchBoundaryLayers/', '/workflowControls',
)
STOCK_BL = {'allowDiscontinuity', 'symmetryPlaneLayerTopology', 'optimiseLayer',
            'untangleLayers', 'optimisationParameters'}
CORE_FORK = {
    ('/boundaryLayers', 'terminationPatches'), ('/boundaryLayers/patchRoles', 'wall'),
    ('/boundaryLayers/patchRoles', 'blade'), ('/boundaryLayers/patchRoles', 'hub'),
    ('/boundaryLayers/patchRoles', 'shroud'), ('/boundaryLayers/patchRoles', 'periodic'),
    ('/boundaryLayers/patchRoles', 'inletOutlet'), ('/meshQuality', 'refinementSpheres'),
}

TAB_BY_PREFIX = [
    ('/boundaryLayers', 'Boundary layers'),
    ('/meshQuality', 'Quality'),
    ('/renameBoundary', 'Patches'),
    ('/localRefinement', 'Refinement'), ('/objectRefinements', 'Refinement'),
    ('/surfaceMeshRefinement', 'Refinement'), ('/edgeMeshRefinement', 'Refinement'),
    ('/patchCellSize', 'Refinement'), ('/subsetCellSize', 'Refinement'),
    ('/anisotropicSources', 'Refinement'),
    ('/workflowControls', 'Workflow'),
]
ROOT_TABS = {'surfaceFile': 'Geometry', 'maxCellSize': 'Mesh size', 'minCellSize': 'Mesh size',
             'boundaryCellSize': 'Mesh size', 'boundaryCellSizeRefinementThickness': 'Mesh size',
             'renameBoundary': 'Patches', 'boundaryLayers': 'Boundary layers',
             'meshQuality': 'Quality', 'workflowControls': 'Workflow'}


def classify(e):
    path, key = e['path'], e['key']
    stock = (
        (path == '/' and key in STOCK_ROOT)
        or path.startswith(STOCK_PREFIXES)
        or (path == '/boundaryLayers' and key in STOCK_BL)
    )
    if (path, key) in BASIC:
        tier = 'basic'
    elif stock or (path, key) in CORE_FORK:
        tier = 'advanced'
    else:
        tier = 'experimental'
    if tier == 'experimental':
        tab = 'Experimental'
    elif path == '/':
        tab = ROOT_TABS.get(key, 'Refinement' if 'Refinement' in key else 'Mesh size')
    else:
        tab = next((t for p, t in TAB_BY_PREFIX if path.startswith(p)), 'Geometry')
    return tier, tab


def main():
    entries = yaml.safe_load(SCHEMA.read_text())
    header = ''.join(l for l in SCHEMA.read_text().splitlines(True) if l.startswith('#'))
    for e in entries:
        if e.get('summary') != 'TODO':
            continue
        e['tier'], e['tab'] = classify(e)
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from make_skeleton import ORDER
    entries = [{k: e[k] for k in ORDER if k in e} for e in entries]
    SCHEMA.write_text(header + yaml.safe_dump(entries, sort_keys=False, width=88))
    from collections import Counter
    print(Counter(e['tier'] for e in entries), Counter(e['tab'] for e in entries))


if __name__ == '__main__':
    main()
