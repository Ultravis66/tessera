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

#include "triSurfacePatchManipulator.H"
#include "parallelLists.H"
#include "helperFunctions.H"
#include "demandDrivenData.H"

# ifdef USE_OMP
#include <omp.h>
# endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

void triSurfacePatchManipulator::allocateFeatureEdges()
{
    const edgeLongList& edges = surf_.edges();
    const VRWGraph& pEdges = surf_.pointEdges();

    //- allocate featureEdges list
    featureEdges_.setSize(edges.size());
    featureEdges_ = direction(0);

    const edgeLongList& featureEdges = surf_.featureEdges();

    forAll(featureEdges, feI)
    {
        const edge& e = featureEdges[feI];

        forAllRow(pEdges, e.start(), peI)
        {
            const label eI = pEdges(e.start(), peI);

            if( edges[eI] == e )
                featureEdges_[eI] |= 1;
        }
    }
}

void triSurfacePatchManipulator::createPatches()
{
    facetInPatch_.setSize(surf_.size());

    const VRWGraph& edgeFaces = surf_.edgeFacets();
    const label nTri = surf_.size(), nEdges = edgeFaces.size();

    //- triangles of the same region that share an edge which is no feature edge, and no other triangle has
    joinedSets sets(nTri);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(nEdges)) schedule(static)
    # endif
    for( label edgeI = 0; edgeI < nEdges; ++edgeI )
    {
        if( featureEdges_[edgeI] || edgeFaces.sizeOfRow(edgeI) != 2 )
            continue;

        const label a = edgeFaces(edgeI, 0), b = edgeFaces(edgeI, 1);
        if( surf_[a].region() == surf_[b].region() )
            sets.join(a, b);
    }

    //- a patch is named by its first triangle, and they are numbered in that order
    const rawList<label>& first = sets.roots();
    rawList<label> number;
    nPatches_ = numberInOrder(number, nTri, [&](const label triI) { return first[triI] == triI; });
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(nTri)) schedule(static)
    # endif
    for( label triI = 0; triI < nTri; ++triI )
        facetInPatch_[triI] = number[first[triI]];

    Info << "Created " << nPatches_ << " surface patches" << endl;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
