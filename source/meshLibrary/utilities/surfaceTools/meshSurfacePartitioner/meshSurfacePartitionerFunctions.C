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

#include "diagnosticLog.H"
#include "meshSurfacePartitioner.H"
#include "helperFunctionsPar.H"
#include "parallelLists.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

void meshSurfacePartitioner::calculateCornersEdgesAndAddressing()
{
    const labelList& bPoints = meshSurface_.boundaryPoints();
    const labelList& bp = meshSurface_.bp();
    const edgeList& edges = meshSurface_.edges();
    const VRWGraph& edgeFaces = meshSurface_.edgeFaces();
    const VRWGraph& pointFaces = meshSurface_.pointFaces();

    corners_.clear();
    edgePoints_.clear();

    //- count the number of patches
    label nPatches(0);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(facePatch_.size())) schedule(static) reduction(max: nPatches)
    # endif
    forAll(facePatch_, bfI)
        nPatches = Foam::max(nPatches, facePatch_[bfI]);
    ++nPatches;

    //- set the size and starting creating addressing
    patchPatches_.setSize(nPatches);

    nEdgesAtPoint_.clear();
    nEdgesAtPoint_.setSize(bPoints.size());
    nEdgesAtPoint_ = 0;

    featureEdges_.clear();

    // (few of the edges lie between two patches: these are found first, by all threads)
    std::vector<label> between;
    gatherInOrder<label>(edgeFaces.size(), between, [&](const label edgeI, std::vector<label>& mine)
    {
        if( edgeFaces.sizeOfRow(edgeI) == 2 && facePatch_[edgeFaces(edgeI, 0)] != facePatch_[edgeFaces(edgeI, 1)] )
            mine.push_back(edgeI);
    });
    for( const label edgeI : between )
    {
        const label patch0 = facePatch_[edgeFaces(edgeI, 0)];
        const label patch1 = facePatch_[edgeFaces(edgeI, 1)];
        const edge& e = edges[edgeI];
        ++nEdgesAtPoint_[bp[e.start()]];
        ++nEdgesAtPoint_[bp[e.end()]];

        patchPatches_[patch0].insert(patch1);
        patchPatches_[patch1].insert(patch0);

        featureEdges_.insert(edgeI);
    }

    if( Pstream::parRun() )
    {
        const Map<label>& otherFaceAtProc = meshSurface_.otherEdgeFaceAtProc();

        //- find patches on other procs sharing surface edges
        Map<label> otherFacePatch;

        const DynList<label>& beNeiProcs = meshSurface_.beNeiProcs();
        const Map<label>& globalToLocalEdges =
            meshSurface_.globalToLocalBndEdgeAddressing();

        std::map<label, labelLongList> exchangeData;
        forAll(beNeiProcs, i)
            exchangeData.insert(std::make_pair(beNeiProcs[i], labelLongList()));

        forAllConstIter(Map<label>, globalToLocalEdges, it)
        {
            const label beI = it();

            if( edgeFaces.sizeOfRow(beI) == 1 )
            {
                labelLongList& data = exchangeData[otherFaceAtProc[beI]];

                data.append(it.key());
                data.append(facePatch_[edgeFaces(beI, 0)]);
            }
        }

        labelLongList receivedData;
        help::exchangeMap(exchangeData, receivedData);

        // CFMitch CodeAudit Safety29:
        // Fixed-width processor record:
        //
        //   globalBoundaryEdge, remoteFacePatch
        //
        // The historical unknown-edge branch consumed an EXTRA label after
        // the complete pair had already been read, desynchronizing all
        // following records.
        if( receivedData.size() % 2 != 0 )
        {
            FatalErrorIn
            (
                "void meshSurfacePartitioner::"
                "calculateCornersEdgesAndAddressing()"
            )
                << "Malformed boundary-edge patch stream: received "
                << receivedData.size()
                << " labels, expected a multiple of 2"
                << abort(FatalError);
        }

        for(label i=0; i<receivedData.size(); )
        {
            const label geI = receivedData[i++];
            const label patchI = receivedData[i++];

            if( patchI < 0 || patchI >= nPatches )
            {
                FatalErrorIn
                (
                    "void meshSurfacePartitioner::"
                    "calculateCornersEdgesAndAddressing()"
                )
                    << "Invalid remote face patch " << patchI
                    << " for global boundary edge " << geI
                    << ", number of surface patches=" << nPatches
                    << abort(FatalError);
            }

            if( !globalToLocalEdges.found(geI) )
                continue;

            const label beI = globalToLocalEdges[geI];

            if( beI < 0 || beI >= edgeFaces.size() )
            {
                FatalErrorIn
                (
                    "void meshSurfacePartitioner::"
                    "calculateCornersEdgesAndAddressing()"
                )
                    << "Invalid local boundary-edge index " << beI
                    << " for global boundary edge " << geI
                    << ", edgeFaces size=" << edgeFaces.size()
                    << abort(FatalError);
            }

            otherFacePatch.insert(beI, patchI);
        }

        //- take into account feature edges at processor boundaries
        forAllConstIter(Map<label>, otherFaceAtProc, it)
        {
            const label beI = it.key();

            if( it() <= Pstream::myProcNo() )
                continue;
            if( otherFacePatch[beI] != facePatch_[edgeFaces(beI, 0)] )
            {
                const edge& e = edges[beI];
                ++nEdgesAtPoint_[bp[e.start()]];
                ++nEdgesAtPoint_[bp[e.end()]];
            }
        }

        //- gather data on all processors
        exchangeData.clear();
        const DynList<label>& bpNeiProcs = meshSurface_.bpNeiProcs();
        forAll(bpNeiProcs, i)
            exchangeData.insert(std::make_pair(bpNeiProcs[i], labelLongList()));

        const Map<label>& globalToLocal =
            meshSurface_.globalToLocalBndPointAddressing();
        const VRWGraph& bpAtProcs = meshSurface_.bpAtProcs();
        forAllConstIter(Map<label>, globalToLocal, it)
        {
            const label bpI = it();

            forAllRow(bpAtProcs, bpI, i)
            {
                const label procI = bpAtProcs(bpI, i);

                if( procI == Pstream::myProcNo() )
                    continue;

                labelLongList& dts = exchangeData[procI];

                //- exchange data as follows:
                //- 1. global point label
                //- 2. number of feature edges connected to the vertex
                dts.append(it.key());
                dts.append(nEdgesAtPoint_[bpI]);
            }
        }

        //- exchange information
        receivedData.clear();
        help::exchangeMap(exchangeData, receivedData);

        //- add the edges from other processors to the points
        //
        // Safety29 fixed-width processor record:
        //
        //   globalBoundaryPoint, nFeatureEdges
        //
        // The historical unknown-point path incorrectly interpreted
        // nFeatureEdges as a variable payload length and advanced the cursor
        // by nFeatureEdges+1 labels.  The sender emits exactly TWO labels.
        if( receivedData.size() % 2 != 0 )
        {
            FatalErrorIn
            (
                "void meshSurfacePartitioner::"
                "calculateCornersEdgesAndAddressing()"
            )
                << "Malformed feature-edge-count stream: received "
                << receivedData.size()
                << " labels, expected a multiple of 2"
                << abort(FatalError);
        }

        label counter(0);
        while( counter < receivedData.size() )
        {
            const label gpI_sp2 = receivedData[counter++];
            const label nEdges = receivedData[counter++];

            if( nEdges < 0 )
            {
                FatalErrorIn
                (
                    "void meshSurfacePartitioner::"
                    "calculateCornersEdgesAndAddressing()"
                )
                    << "Negative received feature-edge count "
                    << nEdges
                    << " for global boundary point " << gpI_sp2
                    << abort(FatalError);
            }

            if( !globalToLocal.found(gpI_sp2) )
                continue;

            const label bpI = globalToLocal[gpI_sp2];

            if( bpI < 0 || bpI >= nEdgesAtPoint_.size() )
            {
                FatalErrorIn
                (
                    "void meshSurfacePartitioner::"
                    "calculateCornersEdgesAndAddressing()"
                )
                    << "Invalid local boundary-point index "
                    << bpI
                    << " for global point " << gpI_sp2
                    << ", nEdgesAtPoint size="
                    << nEdgesAtPoint_.size()
                    << abort(FatalError);
            }

            nEdgesAtPoint_[bpI] += nEdges;
        }
    }

    //- find patches at a surface points -- build BEFORE classification
    //- so patch-count can be used to promote corners/edges robustly
    {
        // (the patches of a point in the order of its faces)
        const auto patchesAt = [&](const label bpI, DynList<label, 32>& at)
        {
            at.clear();
            forAllRow(pointFaces, bpI, pfI)
                at.appendIfNotIn(facePatch_[pointFaces(bpI, pfI)]);
        };
        labelList nAt(pointFaces.size());
        # ifdef USE_OMP
        # pragma omp parallel num_threads(listThreads(pointFaces.size()))
        # endif
        {
            DynList<label, 32> at;
            # ifdef USE_OMP
            # pragma omp for schedule(static)
            # endif
            forAll(nAt, bpI)
            {
                patchesAt(bpI, at);
                nAt[bpI] = at.size();
            }
        }
        pointPatches_.setSizeAndRowSize(nAt);
        # ifdef USE_OMP
        # pragma omp parallel num_threads(listThreads(pointFaces.size()))
        # endif
        {
            DynList<label, 32> at;
            # ifdef USE_OMP
            # pragma omp for schedule(static)
            # endif
            forAll(nAt, bpI)
            {
                patchesAt(bpI, at);
                forAll(at, i) pointPatches_(bpI, i) = at[i];
            }
        }
    }

    if( Pstream::parRun() )
    {
        const Map<label>& globalToLocal =
            meshSurface_.globalToLocalBndPointAddressing();
        const DynList<label>& bpNeiProcs = meshSurface_.bpNeiProcs();
        const VRWGraph& bpAtProcs = meshSurface_.bpAtProcs();

        std::map<label, labelLongList> exchangeData;
        forAll(bpNeiProcs, i)
            exchangeData[bpNeiProcs[i]].clear();

        forAllConstIter(Map<label>, globalToLocal, it)
        {
            const label bpI = it();

            forAllRow(bpAtProcs, bpI, i)
            {
                const label neiProc = bpAtProcs(bpI, i);

                if( neiProc == Pstream::myProcNo() )
                    continue;

                labelLongList& data = exchangeData[neiProc];

                data.append(it.key());
                data.append(pointPatches_.sizeOfRow(bpI));
                forAllRow(pointPatches_, bpI, i)
                    data.append(pointPatches_(bpI, i));
            }
        }

        //- exchange data with other processors
        labelLongList receivedData;
        help::exchangeMap(exchangeData, receivedData);

        // Safety29 variable-length processor record:
        //
        //   globalBoundaryPoint, nPatches,
        //   patch[0..nPatches-1]
        label counter(0);
        while( counter < receivedData.size() )
        {
            if( receivedData.size() - counter < 2 )
            {
                FatalErrorIn
                (
                    "void meshSurfacePartitioner::"
                    "calculateCornersEdgesAndAddressing()"
                )
                    << "Malformed point-patch stream:"
                    << " incomplete header at " << counter
                    << " of " << receivedData.size()
                    << abort(FatalError);
            }

            const label glbI = receivedData[counter++];
            const label size = receivedData[counter++];

            if
            (
                size < 0 ||
                size > receivedData.size() - counter
            )
            {
                FatalErrorIn
                (
                    "void meshSurfacePartitioner::"
                    "calculateCornersEdgesAndAddressing()"
                )
                    << "Invalid received patch count " << size
                    << " for global boundary point " << glbI
                    << ": only "
                    << (receivedData.size() - counter)
                    << " payload entries remain"
                    << abort(FatalError);
            }

            if( !globalToLocal.found(glbI) )
            {
                counter += size;
                continue;
            }

            const label bpI = globalToLocal[glbI];

            if( bpI < 0 || bpI >= pointPatches_.size() )
            {
                FatalErrorIn
                (
                    "void meshSurfacePartitioner::"
                    "calculateCornersEdgesAndAddressing()"
                )
                    << "Invalid local boundary-point index "
                    << bpI
                    << " for global point " << glbI
                    << ", pointPatches rows="
                    << pointPatches_.size()
                    << abort(FatalError);
            }

            for(label i=0; i<size; ++i)
            {
                const label patchI = receivedData[counter++];

                if( patchI < 0 || patchI >= nPatches )
                {
                    FatalErrorIn
                    (
                        "void meshSurfacePartitioner::"
                        "calculateCornersEdgesAndAddressing()"
                    )
                        << "Invalid received surface patch "
                        << patchI
                        << " for global boundary point " << glbI
                        << ", number of patches=" << nPatches
                        << abort(FatalError);
                }

                pointPatches_.appendIfNotIn(bpI, patchI);
            }
        }
    }

    //- mark edges and corners using BOTH feature-edge count AND patch count.
    //- Patch count is more reliable near periodic/non-manifold junctions where
    //- edgeFaces.sizeOfRow==2 filter may undercount feature edges.
    //- Classification order: corners_ first, then edgePoints_ for remainder.
    // (most points are on one patch and no such edge)
    std::vector<label> atEdges;
    gatherInOrder<label>(nEdgesAtPoint_.size(), atEdges, [&](const label bpI, std::vector<label>& mine)
    {
        if( pointPatches_.sizeOfRow(bpI) >= 2 || nEdgesAtPoint_[bpI] >= 2 )
            mine.push_back(bpI);
    });
    for( const label bpI : atEdges )
    {
        const label nPatches = pointPatches_.sizeOfRow(bpI);
        // Patch-count rule: 3+ patches always a corner.
        // Feature-edge count may undercount at periodic/boundary junctions.
        if( nPatches >= 3 || nEdgesAtPoint_[bpI] > 2 )
        {
            corners_.insert(bpI);
        }
        else if( nEdgesAtPoint_[bpI] == 2 || nPatches == 2 )
        {
            // Promote 2-patch points to edgePoints_ even if feature-edge
            // count is only 1 (dangling edge at patch boundary).
            // Conservative: named patch boundary = constrained point.
            edgePoints_.insert(bpI);
        }
    }

    // Ensure corners_ and edgePoints_ are mutually exclusive
    // (corners_ takes priority)
    forAllConstIter(labelHashSet, corners_, it)
        edgePoints_.erase(it.key());

    // Topology audit diagnostics
    if( diagnosticLog::verbose() )
    {
        label nPatch0=0, nPatch1=0, nPatch2=0, nPatch3=0;
        label nMismatchCorner=0, nMismatchEdge=0;
        label nCornerLowPatch=0, nEdgeLowPatch=0;
        forAll(nEdgesAtPoint_, bpI)
        {
            const label nP = pointPatches_.sizeOfRow(bpI);
            if( nP == 0 ) ++nPatch0;
            else if( nP == 1 ) ++nPatch1;
            else if( nP == 2 ) ++nPatch2;
            else ++nPatch3;

            if( nP >= 3 && !corners_.found(bpI) ) ++nMismatchCorner;
            if( nP == 2 && !edgePoints_.found(bpI)
                && !corners_.found(bpI) ) ++nMismatchEdge;
            if( corners_.found(bpI) && nP < 3 ) ++nCornerLowPatch;
            if( edgePoints_.found(bpI) && nP < 2 ) ++nEdgeLowPatch;
        }
        DiagInfo << "PartitionerAudit:"
             << " patchCount(0/1/2/3+)=("
             << nPatch0 << "/" << nPatch1 << "/"
             << nPatch2 << "/" << nPatch3 << ")"
             << " mismatch(corner/edge)=("
             << nMismatchCorner << "/" << nMismatchEdge << ")"
             << " cornerLowPatch=" << nCornerLowPatch
             << " edgeLowPatch=" << nEdgeLowPatch
             << endl;
    }

    label counter = corners_.size();
    reduce(counter, sumOp<label>());
    Info << "Found " << counter
        << " corners at the surface of the volume mesh" << endl;
    counter = edgePoints_.size();
    reduce(counter, sumOp<label>());
    Info << "Found " << counter
        << " edge points at the surface of the volume mesh" << endl;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
