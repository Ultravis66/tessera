#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Write a small source-only GUI case. The measured slot should be 1/16 wide."""
import argparse
from pathlib import Path

import numpy as np


def surface(path):
    # floor touches a return of lid at x=1/32. From one return triangle
    # the tangential distance to floor is only 1/96. Counting that as a gap
    # would shrink the automatic cutoff to 1/32 and miss the real clearance.
    length, width, height, lip = .5, .25, .0625, .03125
    outline = [(0, 0), (lip, 0), (length, 0), (length, height), (0, height)]
    points = np.array([(x, y, z) for y in (0, width) for x, z in outline])
    side = [(0, 1, 4), (1, 2, 3), (1, 3, 4)]
    surfaces = {'floor': [], 'lid': [], 'sides': side + [
        (a+5, c+5, b+5) for a, b, c in side]}
    for i, name in enumerate(('lid', 'floor', 'sides', 'lid', 'sides')):
        j = (i+1) % 5
        surfaces[name].extend([(i, i+5, j+5), (i, j+5, j)])

    def xyz(p):
        return ' '.join(f'{v:.12g}' for v in p)

    with path.open('w') as stream:
        for name, tris in surfaces.items():
            print('solid', name, file=stream)
            for a, b, c in tris:
                normal = np.cross(points[b]-points[a], points[c]-points[a])
                print(' facet normal', xyz(normal/np.linalg.norm(normal)), file=stream)
                print('  outer loop', file=stream)
                for k in (a, b, c):
                    print('   vertex', xyz(points[k]), file=stream)
                print('  endloop\n endfacet', file=stream)
            print('endsolid', name, file=stream)


def create(root, cut, split=False):
    if cut and split:
        raise ValueError('The split control is for snapped sheets.')
    root.mkdir(parents=True)
    (root/'constant').mkdir()
    system = root/'system'
    system.mkdir()
    surface(root/'constant'/'slot.stl')

    def write(name, body):
        header = 'FoamFile { version 2.0; format ascii; class dictionary; object ' + name + '; }\n'
        (system/name).write_text(header + body)

    mesh = '''surfaceFile "constant/slot.stl";
maxCellSize 0.125;
gapFill
{
    slot { patches (floor lid); cellsAcrossGap 6; }
}
renameBoundary
{
    newPatchNames
    {
        floor { newName floor; type wall; }
        lid   { newName lid; type wall; }
        sides { newName sides; type patch; }
    }
}
''' + ('cutCell { enabled true; }\n' if cut else '')
    if split:
        mesh = mesh.replace('cellsAcrossGap 6;', 'cellsAcrossGap 6; layersInGap true;')
        mesh += '''boundaryLayers
{
    boundaryLayerArchitecture legacyEnhanced;
    patchBoundaryLayers
    {
        floor { nLayers 4; }
        lid { nLayers 4; }
        sides { nLayers 0; }
    }
}
'''
    write('meshDict', mesh)
    write('controlDict', '''application cartesianMesh;
startFrom latestTime; startTime 0; stopAt endTime; endTime 1;
deltaT 1; writeControl timeStep; writeInterval 1;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 8; runTimeModifiable true;
''')
    write('fvSchemes', '''ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
''')
    write('fvSolution', '')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', type=Path)
    choice = parser.add_mutually_exclusive_group()
    choice.add_argument('--cut', action='store_true')
    choice.add_argument('--split', action='store_true')
    args = parser.parse_args()
    create(args.case, args.cut, args.split)
