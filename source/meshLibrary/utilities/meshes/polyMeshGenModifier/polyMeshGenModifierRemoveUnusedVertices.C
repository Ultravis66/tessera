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

#include "scopeTimer.H"
#include "polyMeshGenModifier.H"
#include "demandDrivenData.H"
#include "labelList.H"
#include "parallelLists.H"

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

void polyMeshGenModifier::removeUnusedVertices()
{
    scopeTimer timer_("polyMeshGenModifier::removeUnusedVertices");



    faceListPMG& faces = mesh_.faces_;
    pointFieldPMG& points = mesh_.points_;

    // (marks: every face writes the same value)
    rawList<char> usePoint;
    fillList(usePoint, points.size(), char(0));
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(faces.size())) \
        schedule(static, 4096)
    # endif
    for(label faceI = 0; faceI < faces.size(); ++faceI)
    {
        const face& f = faces[faceI];

        forAll(f, pI)
        {
            char& used = usePoint[f[pI]];
            if( !__atomic_load_n(&used, __ATOMIC_RELAXED) )
                __atomic_store_n(&used, char(1), __ATOMIC_RELAXED);
        }
    }

    rawList<label> newLabel;
    const label nPoints = numberInOrder
    (
        newLabel, points.size(),
        [&](const label pI) { return usePoint[pI] != 0; }
    );

    // (with every point used each keeps its label)
    if( nPoints < points.size() )
    {
        //- remove unused points from the list
        // (by way of a second list: in place a thread could write over a
        // point that another has still to read)
        rawList<point> kept(nPoints);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(listThreads(points.size())) \
            schedule(static)
        # endif
        for(label pI = 0; pI < points.size(); ++pI)
            if( newLabel[pI] != -1 )
                kept[newLabel[pI]] = points[pI];

        points.setSize(nPoints);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(listThreads(nPoints)) \
            schedule(static)
        # endif
        for(label pI = 0; pI < nPoints; ++pI)
            points[pI] = kept[pI];

        # ifdef USE_OMP
        # pragma omp parallel for num_threads(listThreads(faces.size())) \
            schedule(static, 4096)
        # endif
        for(label faceI = 0; faceI < faces.size(); ++faceI)
        {
            face& f = faces[faceI];

            forAll(f, pI)
                f[pI] = newLabel[f[pI]];
        }

        mesh_.updatePointSubsets(newLabel);
    }

    mesh_.clearOut();
    this->clearOut();


}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
