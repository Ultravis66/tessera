/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software distributed under the terms of the
  GNU General Public License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "OFstream.H"
#include "OSspecific.H"
#include "polyMeshGen.H"

#include <cmath>

using namespace Foam;

template<class ListType>
void writeList
(
    const fileName& directory,
    const word& name,
    const word& type,
    const ListType& contents
)
{
    OFstream stream(directory/name);
    stream << "FoamFile { version 2.0; format ascii; class "
        << type << "; object " << name << "; }\n" << contents << nl;
}

int main(int argc, char *argv[])
{
    argList::noParallel();
#   include "setRootCase.H"
#   include "createTime.H"

    // Two stacked prisms share one cap. Each cell has 260 sides and two caps.
    constexpr label sides = 260;
    pointField points(3*sides);
    const scalar tau = 2*std::acos(-1.0);
    for( label layer = 0; layer < 3; ++layer )
        for( label i = 0; i < sides; ++i )
        {
            const scalar angle = tau*i/sides;
            points[layer*sides + i] = point(std::cos(angle), std::sin(angle), layer);
        }

    faceList faces(2*sides + 3);
    labelList owners(faces.size(), 0);
    const labelList neighbours(1, 1);
    faces[0].setSize(sides);
    faces[1].setSize(sides);
    faces[sides + 2].setSize(sides);
    owners[sides + 2] = 1;
    for( label i = 0; i < sides; ++i )
    {
        faces[0][i] = sides + i;
        faces[1][i] = sides - 1 - i;
        faces[sides + 2][i] = 2*sides + i;
        const label next = (i + 1) % sides;
        for( label layer = 0; layer < 2; ++layer )
        {
            const label faceI = 2 + layer*(sides + 1) + i;
            const label offset = layer*sides;
            face& side = faces[faceI];
            side.setSize(4);
            side[0] = offset + i;
            side[1] = offset + next;
            side[2] = offset + next + sides;
            side[3] = offset + i + sides;
            owners[faceI] = layer;
        }
    }

    const fileName directory = runTime.path()/runTime.constant()/"polyMesh";
    mkDir(directory);
    writeList(directory, "points", "vectorField", points);
    writeList(directory, "faces", "faceList", faces);
    writeList(directory, "owner", "labelList", owners);
    writeList(directory, "neighbour", "labelList", neighbours);
    {
        OFstream boundary(directory/"boundary");
        boundary << "FoamFile { version 2.0; format ascii; class polyBoundaryMesh; object boundary; }\n"
            << "1\n(\nouter { type patch; nFaces " << faces.size() - 1
            << "; startFace 1; }\n)\n";
    }

    polyMeshGen mesh(runTime);
    mesh.read();
    if( mesh.cells().size() != 2 )
    {
        Info<< "Expected two cells, read " << mesh.cells().size() << endl;
        return 1;
    }
    forAll(mesh.cells(), cellI)
    {
        const cell& cellFaces = mesh.cells()[cellI];
        if( cellFaces.size() != sides + 2 || cellFaces[0] != 0 )
        {
            Info<< "Cell " << cellI << " did not retain its " << sides + 2
                << " faces and shared face address" << endl;
            return 1;
        }
        for( label i = 1; i < cellFaces.size(); ++i )
            if( cellFaces[i] != cellI*(sides + 1) + i )
            {
                Info<< "Cell " << cellI << " has a wrong face address at position " << i << endl;
                return 1;
            }
    }
    Info<< "Read two cells with all " << sides + 2 << " face addresses each" << endl;
    return 0;
}
