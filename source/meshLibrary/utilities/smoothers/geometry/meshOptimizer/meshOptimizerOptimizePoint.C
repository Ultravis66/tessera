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

#include "demandDrivenData.H"
#include "parallelLists.H"
#include "scopeTimer.H"
#include "helperFunctions.H"
#include "meshOptimizer.H"
#include "polyMeshGenAddressing.H"
#include "meshSurfaceEngine.H"

# ifdef USE_OMP
#include <omp.h>
# endif

//#define DEBUGSmooth

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace
{
    //- the points inside the mesh, in their order
    void pointsInside
    (
        const List<direction>& vertexLocation,
        const direction isInside,
        labelLongList& inside
    )
    {
        std::vector<label> found;
        gatherInOrder<label>(vertexLocation.size(), found, [&](const label pointI, std::vector<label>& mine)
        {
            if( vertexLocation[pointI] & isInside )
                mine.push_back(pointI);
        });

        const label n = found.size();
        inside.setSize(n);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(listThreads(n)) schedule(static)
        # endif
        for( label i = 0; i < n; ++i ) inside[i] = found[i];
    }
}

void meshOptimizer::laplaceSmoother::laplacian
(
    const labelLongList& smoothPoints,
    const label nIterations
)
{
    const VRWGraph& pPoints = mesh_.addressingData().pointPoints();
    pointFieldPMG& points = mesh_.points();

    for(label iterationI=0;iterationI<nIterations;++iterationI)
    {
        labelLongList procPoints;

        forAll(smoothPoints, i)
        {
            const label pointI = smoothPoints[i];

            if( vertexLocation_[pointI] & LOCKED )
                continue;

            if( vertexLocation_[pointI] & PARALLELBOUNDARY )
            {
                procPoints.append(pointI);

                continue;
            }

            vector newP(vector::zero);

            const label nPointPoints = pPoints.sizeOfRow(pointI);

            if( nPointPoints == 0 )
                continue;

            for(label pI=0;pI<nPointPoints;++pI)
                newP += points[pPoints(pointI, pI)];

            newP /= pPoints.sizeOfRow(pointI);
            if( !help::isnan(newP) && !help::isinf(newP) )
                points[pointI] = newP;
        }

        laplacianParallel(procPoints, false);
    }

    updateMeshGeometry(smoothPoints);
}

void meshOptimizer::laplaceSmoother::laplacianSurface
(
    const labelLongList& smoothPoints,
    const label nIterations
)
{
    const VRWGraph& pPoints = mesh_.addressingData().pointPoints();
    pointFieldPMG& points = mesh_.points();

    for(label iterationI=0;iterationI<nIterations;++iterationI)
    {
        labelLongList procPoints;

        forAll(smoothPoints, i)
        {
            const label pointI = smoothPoints[i];

            if( vertexLocation_[pointI] & LOCKED )
                continue;

            if( vertexLocation_[pointI] & PARALLELBOUNDARY )
            {
                procPoints.append(pointI);

                continue;
            }

            vector newP(vector::zero);

            label counter(0);
            forAllRow(pPoints, pointI, pI)
            {
                const label pLabel = pPoints(pointI, pI);
                if( vertexLocation_[pLabel] & INSIDE )
                    continue;

                newP += points[pLabel];
                ++counter;
            }

            if( counter != 0 )
            {
                newP /= counter;
                if( !help::isnan(newP) && !help::isinf(newP) )
                    points[pointI] = newP;
            }
        }

        laplacianParallel(smoothPoints, true);
    }

    updateMeshGeometry(smoothPoints);
}

void meshOptimizer::laplaceSmoother::laplacianPC
(
    const labelLongList& smoothPoints,
    const label nIterations
)
{
    const VRWGraph& pointCells = mesh_.addressingData().pointCells();
    const vectorField& centres = mesh_.addressingData().cellCentres();
    pointFieldPMG& points = mesh_.points();

    for(label iterationI=0;iterationI<nIterations;++iterationI)
    {
        labelLongList procPoints;

        # ifdef USE_OMP
        # pragma omp parallel for schedule(static)
        # endif
        forAll(smoothPoints, i)
        {
            const label pointI = smoothPoints[i];

            if( vertexLocation_[pointI] & LOCKED )
                continue;

            if( pointCells.sizeOfRow(pointI) == 0 )
                continue;

            if( vertexLocation_[pointI] & PARALLELBOUNDARY )
            {
                # ifdef USE_OMP
                # pragma omp critical
                # endif
                procPoints.append(pointI);

                continue;
            }

            point newP(vector::zero);
            forAllRow(pointCells, pointI, pcI)
                newP += centres[pointCells(pointI, pcI)];

            newP /= pointCells.sizeOfRow(pointI);
            if( !help::isnan(newP) && !help::isinf(newP) )
                points[pointI] = newP;
        }

        laplacianPCParallel(procPoints);

        updateMeshGeometry(smoothPoints);
    }
}

void meshOptimizer::laplaceSmoother::laplacianWPC
(
    const labelLongList& smoothPoints,
    const label nIterations
)
{
    const VRWGraph& pointCells = mesh_.addressingData().pointCells();
    const vectorField& centres = mesh_.addressingData().cellCentres();
    const scalarField& volumes = mesh_.addressingData().cellVolumes();

    pointFieldPMG& points = mesh_.points();

    for(label iterationI=0;iterationI<nIterations;++iterationI)
    {
        labelLongList procPoints;

        # ifdef USE_OMP
        # pragma omp parallel for schedule(dynamic, 20)
        # endif
        forAll(smoothPoints, i)
        {
            const label pointI = smoothPoints[i];

            if( vertexLocation_[pointI] & LOCKED )
                continue;

            if( pointCells.sizeOfRow(pointI) == 0 )
                continue;

            if( vertexLocation_[pointI] & PARALLELBOUNDARY )
            {
                # ifdef USE_OMP
                # pragma omp critical
                # endif
                procPoints.append(pointI);

                continue;
            }

            // Volume-sign guard: never move a vertex shared by a negVol cell.
            // The quality smoother repositioning toward valid neighbours inverts them.
            // untangleMeshFV owns negVol vertices; laplacianWPC must not touch them.
            bool adjNegVol = false;
            forAllRow(pointCells, pointI, pcI)
            {
                if( volumes[pointCells(pointI, pcI)] < scalar(0) )
                {
                    adjNegVol = true;
                    break;
                }
            }
            if( adjNegVol ) continue;

            point newP(vector::zero);
            scalar sumWeights(0.0);
            forAllRow(pointCells, pointI, pcI)
            {
                const label cellI = pointCells(pointI, pcI);
                const scalar w = Foam::max(volumes[cellI], VSMALL);
                newP += w * centres[cellI];
                sumWeights += w;
            }

            newP /= sumWeights;
            if( !help::isnan(newP) && !help::isinf(newP) )
                points[pointI] = newP;
        }

        laplacianWPCParallel(procPoints);

        updateMeshGeometry(smoothPoints);
    }
}

void meshOptimizer::laplaceSmoother::updateMeshGeometry
(
    const labelLongList& smoothPoints
)
{
    const cellListPMG& cells = mesh_.cells();
    const VRWGraph& pointCells = mesh_.addressingData().pointCells();

    boolList chF(mesh_.faces().size(), false);

    // Points share faces: a mark is only ever set, by any thread that gets
    // there, and read after all are done. (It is looked at first: writing
    // takes the memory from the other threads.)
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(smoothPoints.size())) \
    schedule(static)
    # endif
    forAll(smoothPoints, i)
    {
        const label pointI = smoothPoints[i];

        if( vertexLocation_[pointI] & LOCKED )
            continue;

        forAllRow(pointCells, pointI, pcI)
        {
            const cell& c = cells[pointCells(pointI, pcI)];

            forAll(c, fI)
            {
                bool& marked = chF[c[fI]];
                if( !__atomic_load_n(&marked, __ATOMIC_RELAXED) )
                    __atomic_store_n(&marked, true, __ATOMIC_RELAXED);
            }
        }
    }

    //- make sure that neighbouring processors get the same information
    const PtrList<processorBoundaryPatch>& pBnd = mesh_.procBoundaries();
    forAll(pBnd, patchI)
    {
        const label start = pBnd[patchI].patchStart();
        const label size = pBnd[patchI].patchSize();

        labelLongList sendData;
        for(label faceI=0;faceI<size;++faceI)
        {
            if( chF[start+faceI] )
                sendData.append(faceI);
        }

        OPstream toOtherProc
        (
            Pstream::commsTypes::blocking,
            pBnd[patchI].neiProcNo(),
            sendData.byteSize()
        );

        toOtherProc << sendData;
    }

    forAll(pBnd, patchI)
    {
        labelList receivedData;

        IPstream fromOtherProc
        (
            Pstream::commsTypes::blocking,
            pBnd[patchI].neiProcNo()
        );

        fromOtherProc >> receivedData;

        const label start = pBnd[patchI].patchStart();
        const label patchSize = pBnd[patchI].patchSize();

        // CFMitch CodeAudit Safety9:
        // Processor messages contain face offsets relative to this patch.
        // Validate the patch span and every received offset before using
        // them to index the changed-face array.
        if
        (
            start < 0
         || patchSize < 0
         || start + patchSize > label(chF.size())
        )
        {
            FatalErrorIn
            (
                "meshOptimizer::laplaceSmoother::updateMeshGeometry"
            )
                << "Invalid processor patch span on patch " << patchI
                << ": start=" << start
                << " size=" << patchSize
                << " nFaces=" << chF.size()
                << exit(FatalError);
        }

        forAll(receivedData, i)
        {
            const label fIdx = receivedData[i];

            if( fIdx < 0 || fIdx >= patchSize )
            {
                FatalErrorIn
                (
                    "meshOptimizer::laplaceSmoother::updateMeshGeometry"
                )
                    << "Received invalid processor-patch face index "
                    << fIdx << " on patch " << patchI
                    << "; patchSize=" << patchSize
                    << exit(FatalError);
            }

            chF[start+fIdx] = true;
        }
    }

    //- update geometry information
    const_cast<polyMeshGenAddressing&>
    (
        mesh_.addressingData()
    ).updateGeometry(chF);
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
// Constructor of laplaceSmoother

meshOptimizer::laplaceSmoother::laplaceSmoother
(
    polyMeshGen& mesh,
    const List<direction>& vertexLocation
)
:
    mesh_(mesh),
    vertexLocation_(vertexLocation)
{}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

meshOptimizer::laplaceSmoother::~laplaceSmoother()
{}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
// Member Functions

void meshOptimizer::laplaceSmoother::optimizeLaplacian(const label nIterations)
{
    labelLongList smoothPoints;
    pointsInside(vertexLocation_, INSIDE, smoothPoints);

    laplacian(smoothPoints, nIterations);
}

void meshOptimizer::laplaceSmoother::optimizeLaplacian
(
    const labelHashSet& /*badFaces*/,
    const label /*nIterations*/
)
{
    FatalError << "Not implemented " << exit(FatalError);
}

void meshOptimizer::laplaceSmoother::optimizeSurfaceLaplacian
(
    const labelHashSet& /*badFaces*/,
    const label /*nIterations*/
)
{
    FatalError << "Not implemented " << exit(FatalError);
}

void meshOptimizer::laplaceSmoother::optimizeLaplacianPC
(
    const label nIterations
)
{


    scopeTimer timer_("meshOptimizer::optimizeLaplacianPC");

    labelLongList smoothPoints;
    pointsInside(vertexLocation_, INSIDE, smoothPoints);

    laplacianPC(smoothPoints, nIterations);

}

void meshOptimizer::laplaceSmoother::optimizeLaplacianPC
(
    const labelHashSet& /*badFaces*/,
    const label /*nIterations*/
)
{
    FatalError << "Not implemented " << exit(FatalError);
}

void meshOptimizer::laplaceSmoother::optimizeLaplacianWPC
(
    const label nIterations
)
{
    labelLongList smoothPoints;
    pointsInside(vertexLocation_, INSIDE, smoothPoints);

    laplacianWPC(smoothPoints, nIterations);
}

void meshOptimizer::laplaceSmoother::optimizeLaplacianWPC
(
    const labelHashSet& /*badFaces*/,
    const label /*nIterations*/
)
{
    FatalError << "Not implemented " << exit(FatalError);
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
