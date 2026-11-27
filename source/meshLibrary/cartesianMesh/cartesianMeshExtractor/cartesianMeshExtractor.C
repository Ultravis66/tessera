/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | cfMesh: A library for mesh generation
   \\    /   O peration     |
    \\  /    A nd           | Author: Franjo Juretic (franjo.juretic@c-fields.com)
     \\/     M anipulation  | Copyright (C) Creative Fields, Ltd.
-------------------------------------------------------------------------------
License
    This file is part of cfMesh.

    cfMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version.

    cfMesh is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with cfMesh.  If not, see <http://www.gnu.org/licenses/>.

Description

\*---------------------------------------------------------------------------*/

#include "cartesianMeshExtractor.H"
#include "meshOctree.H"
#include <cstdlib>
#include <cstring>
#include <stdexcept>

// #define DEBUGSearch

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace
{
// Finite-facet construction consumes intersected native leaves. Legacy
// extraction keeps its original dictionary-controlled addressing. Invalid
// flags still reach createMesh's existing diagnostic/refusal handler.
bool privateFiniteInputSelected() noexcept
{
    const char* flag = std::getenv("CFMITCH_FINITE_EXTRACTION");
    return flag && !std::strcmp(flag, "1");
}

bool privateFiniteDataInput(const dictionary& settings)
{
    if( !privateFiniteInputSelected() ) return false;
    dictionary owned(settings);
    // Preserve the existing native precedence for non-manifold addressing.
    if( owned.found("nonManifoldMeshing")
     && readBool(owned.lookup("nonManifoldMeshing")) ) return true;
    if( owned.found("keepCellsIntersectingBoundary")
     && !readBool(owned.lookup("keepCellsIntersectingBoundary")) )
    {
        // Refuse before the extractor's raw-pointer member is allocated.
        const char* reason = "REFUSE_FINITE_DATA_INPUT_DISABLED";

        throw std::runtime_error(reason);
    }
    return true;
}
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

void cartesianMeshExtractor::clearOut()
{
    deleteDemandDrivenData(leafCellLabelPtr_);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

// Construct from octree and mesh data
cartesianMeshExtractor::cartesianMeshExtractor
(
    meshOctree& octree,
    const IOdictionary& meshDict,
    polyMeshGen& mesh
)
:
    octreeCheck_(octree, meshDict, privateFiniteDataInput(meshDict)),
    mesh_(mesh),
    decomposeSplitHexes_(false),
    leafCellLabelPtr_(new labelList(octree.numberOfLeaves(), -1))
{
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

cartesianMeshExtractor::~cartesianMeshExtractor()
{
    clearOut();
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

void cartesianMeshExtractor::decomposeSplitHexes()
{
    decomposeSplitHexes_ = true;
}

void cartesianMeshExtractor::createMesh()
{
    Info << "Extracting polyMesh" << endl;


    //- create points and pointLeaves addressing
    createPointsAndAddressing();

    //- create the mesh
    createPolyMesh();


    //- decompose split-hex cells into tetrahedra and pyramids
    decomposeSplitHexesIntoTetsAndPyramids();

    //- remove unused vertices
    polyMeshGenModifier(mesh_).removeUnusedVertices();

    Info << "Mesh has :" << nl
        << mesh_.points().size() << " vertices " << nl
        << mesh_.faces().size() << " faces" << nl
        << mesh_.cells().size() << " cells" << endl;

    if( Pstream::parRun() )
    {
        label nCells = mesh_.cells().size();
        reduce(nCells, sumOp<label>());
        Info << "Total number of cells " << nCells << endl;
    }
    if( mesh_.cells().size() == 0 )
    {
        FatalErrorIn
        (
            "void cartesianMeshExtractor::createMesh()"
        ) << "There are no cells in the mesh!"
        << nl << "The reasons for this can be twofold:"
        << nl << "1. The cells are too large for the geometry: maxCellSize must be"
        << " well below the narrowest width of the flow domain (a tenth of it or less)."
        << nl << "2. maxCellSize is an exact fraction of the domain's length, so that"
        << " grid planes coincide with the boundary. Change it a little,"
        << " e.g. 2.49999 instead of 2.5." << exit(FatalError);
    }

    Info << "Finished extracting polyMesh" << endl;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
