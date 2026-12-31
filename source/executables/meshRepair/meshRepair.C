/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
-------------------------------------------------------------------------------
License
    This file is part of Tessera.

    Tessera is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version.

    Tessera is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with Tessera.  If not, see <http://www.gnu.org/licenses/>.
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
Application
    meshRepair

Description
    Runs the cut-cell final repair (cutCellMesher::finalRepair) on an
    existing mesh in constant/polyMesh and writes it back: faces that would
    fail checkMesh are removed by merging cells, moving interior points or
    absorbing wall cells. Settings come from the cutCell dictionary of
    system/meshDict (if present). For testing the repair without re-meshing.
\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "Time.H"
#include "IOdictionary.H"
#include "polyMeshGen.H"
#include "cutCellMesher.H"
#include "flatFaces.H"
#include "sourceSymmetryPlanes.H"
#include "triSurf.H"


using namespace Foam;

int main(int argc, char *argv[])
{
    argList::noParallel();
#   include "setRootCase.H"
#   include "createTime.H"

    dictionary settings;
    if( isFile(runTime.path()/"system"/"meshDict") )
    {
        IOdictionary meshDict
        (
            IOobject("meshDict", runTime.system(), runTime, IOobject::MUST_READ, IOobject::NO_WRITE)
        );
        if( meshDict.isDict("cutCell") ) settings = meshDict.subDict("cutCell");
    }
    polyMeshGen pmg(runTime);
    pmg.read();
    Info<< "Read " << pmg.cells().size() << " cells" << endl;
    // (its symmetry planes as they were read: OpenFOAM refuses one with a point off it by a hair)
    sourceSymmetryPlanes planes;
    bool single = true;
    {
        wordList names(pmg.boundaries().size());
        LongList<labelledTri> triangles;
        forAll(names, p)
        {
            const auto& patch = pmg.boundaries()[p];
            if( patch.patchType() != "symmetryPlane" ) continue;
            names[p] = patch.patchName();
            for( label f = patch.patchStart(); f < patch.patchStart() + patch.patchSize(); ++f )
            {
                const face& g = pmg.faces()[f];
                for( label i = 1; i < g.size() - 1; ++i ) triangles.append(labelledTri(g[0], g[i], g[i + 1], p));
            }
        }
        planes.fit(triSurf(triangles, geometricSurfacePatchList(names.size()), edgeLongList(), pmg.points()), names);
        forAll(names, p) if( names[p].size() && pmg.boundaries()[p].patchSize() && !planes.single(names[p]) ) single = false;
    }
    cutCellMesher::finalRepair(pmg, settings);
    flatFaces::fold(pmg, "the final repair");
    if( single ) planes.apply(pmg, true);
    pmg.write();
    Info<< "Wrote " << pmg.cells().size() << " cells\nEnd" << endl;
    return 0;
}
