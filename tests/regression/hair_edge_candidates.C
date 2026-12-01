/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/

#include "Time.H"
#include "boundaryLayerOptimisation.H"
#include "polyMeshGen.H"

#include <iostream>

int main()
{
    using namespace Foam;
    const Time time(".", ".", false);
    const pointField points(List<point>
    {
        {0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {0.5, 0.5, 1}
    });
    const faceList faces
    {
        face(labelList{1, 4, 0}),
        face(labelList{1, 2, 4}),
        face(labelList{2, 3, 4}),
        face(labelList{3, 0, 4}),
        face(labelList{0, 3, 2, 1})
    };
    const cellList cells{cell(labelList{0, 1, 2, 3, 4})};
    const wordList patches{"wall"};
    const labelList start{0}, count{5};
    polyMeshGen mesh(time, points, faces, cells, patches, start, count);
    const boundaryLayerOptimisation optimizer(mesh);

    // At the first face's apex the two neighbouring side faces meet only
    // at the point. They do not define an outgoing hair. The base corners
    // do define one each, oriented away from the triangular face.
    DynList<edge> hairs;
    optimizer.hairEdgesAtBndFace(0, 0, hairs);
    if( hairs.size() != 2 )
    {
        std::cerr << "Found " << hairs.size() << " hair candidates, expected two\n";
        return 1;
    }
    if
    (
        hairs[0].start() != 1 || hairs[0].end() != 2
     || hairs[1].start() != 0 || hairs[1].end() != 3
    )
    {
        std::cerr << "Expected the two outgoing hairs at the base corners\n";
        return 1;
    }
    std::cout << "A triangular face returned both valid hairs and none at the apex\n";
    return 0;
}
