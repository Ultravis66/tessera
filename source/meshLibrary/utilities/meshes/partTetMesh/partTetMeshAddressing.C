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
#include "polyMeshGenModifier.H"
#include "partTetMesh.H"
#include "tetMatcher.H"
#include "polyMeshGenAddressing.H"
#include "helperFunctionsPar.H"
#include "parallelLists.H"

//#define DEBUGSmooth

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace
{
    //- -1 for every item
    void noNodes(labelLongList& node)
    {
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(listThreads(node.size())) schedule(static)
        # endif
        forAll(node, i) node[i] = -1;
    }
}

//- A node for every corner of the faces in use and one in the middle of those
//- with more than three: numbered in the order the faces lead to them, those of
//- the boundary first.
void partTetMesh::numberNodes
(
    const labelList& usedFace,
    labelLongList& nodeLabelForPoint,
    labelLongList& nodeLabelForFace
)
{
    const pointFieldPMG& points = origMesh_.points();
    const faceListPMG& faces = origMesh_.faces();
    const vectorField& faceCentres = origMesh_.addressingData().faceCentres();
    const label nInternalFaces = origMesh_.nInternalFaces(), nFaces = faces.size(), nPoints = points.size();
    const label nBoundary = nFaces - nInternalFaces;
    const auto faceAt = [&](const label i) { return i < nBoundary ? nInternalFaces + i : i - nBoundary; };

    //- the first face at each point; whether a face with one cell in use holds it
    rawList<label> firstAt;
    fillList(firstAt, nPoints, nFaces);
    std::vector<char> still(nPoints, 0);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(nFaces)) schedule(static)
    # endif
    for(label i=0;i<nFaces;++i)
    {
        const label faceI = faceAt(i);
        if( !usedFace[faceI] )
            continue;
        const face& f = faces[faceI];
        const bool edgeOfPart = i >= nBoundary && usedFace[faceI] != 2;
        forAll(f, pI)
        {
            label now = __atomic_load_n(&firstAt[f[pI]], __ATOMIC_RELAXED);
            while( i < now && !__atomic_compare_exchange_n(&firstAt[f[pI]], &now, i, true, __ATOMIC_RELAXED, __ATOMIC_RELAXED) ) {}
            if( edgeOfPart ) __atomic_store_n(&still[f[pI]], char(1), __ATOMIC_RELAXED);
        }
    }

    rawList<label> start;
    fillList(start, nFaces, label(0));
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(nFaces)) schedule(static)
    # endif
    for(label i=0;i<nFaces;++i)
    {
        const label faceI = faceAt(i);
        if( !usedFace[faceI] )
            continue;
        const face& f = faces[faceI];
        label n = f.size() > 3;
        forAll(f, pI) if( firstAt[f[pI]] == i ) ++n;
        start[i] = n;
    }
    const label nNodes = runningSums(start, 0, nFaces);
    points_.setSize(nNodes);
    smoothVertex_.setSize(nNodes);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(nFaces)) schedule(static)
    # endif
    for(label i=0;i<nFaces;++i)
    {
        const label faceI = faceAt(i);
        if( !usedFace[faceI] )
            continue;
        const face& f = faces[faceI];
        label node = i ? start[i-1] : 0;
        if( f.size() > 3 )
        {
            nodeLabelForFace[faceI] = node;
            points_[node] = faceCentres[faceI];
            smoothVertex_[node++] = FACECENTRE;
        }
        forAll(f, pI)
        {
            const label pointI = f[pI];
            if( firstAt[pointI] != i )
                continue;
            nodeLabelForPoint[pointI] = node;
            points_[node] = points[pointI];
            smoothVertex_[node++] = still[pointI] ? NONE : (i < nBoundary ? BOUNDARY : SMOOTH);
        }
    }
}

void partTetMesh::createPointsAndTets
(
    const List<direction>& useCell,
    const boolList& lockedPoints
)
{
    const pointFieldPMG& points = origMesh_.points();
    const faceListPMG& faces = origMesh_.faces();
    const cellListPMG& cells = origMesh_.cells();
    const labelList& owner = origMesh_.owner();
    const labelList& neighbour = origMesh_.neighbour();
    const PtrList<boundaryPatch>& boundaries = origMesh_.boundaries();
    const PtrList<processorBoundaryPatch>& procBoundaries =
        origMesh_.procBoundaries();
    const label nInternalFaces = origMesh_.nInternalFaces();

    //- check how many neighbours of a face are marked for smoothing
    labelList usedFace(faces.size());

    //- mark faces
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(faces.size())) schedule(static)
    # endif
    forAll(faces, faceI)
    {
        usedFace[faceI] = 0;

        if( useCell[owner[faceI]] )
            ++usedFace[faceI];

        if( neighbour[faceI] < 0 )
            continue;

        if( useCell[neighbour[faceI]] )
            ++usedFace[faceI];
    }

    //- send data at processor boundaries
    forAll(procBoundaries, patchI)
    {
        const label start = procBoundaries[patchI].patchStart();
        const label size = procBoundaries[patchI].patchSize();

        labelLongList dataToSend;
        for(label faceI=0;faceI<size;++faceI)
        {
            if( usedFace[start+faceI] )
                dataToSend.append(faceI);
        }

        OPstream toOtherProc
        (
            Pstream::commsTypes::blocking,
            procBoundaries[patchI].neiProcNo(),
            dataToSend.byteSize()
        );

        toOtherProc << dataToSend;
    }

    //- receive data at proc boundaries
    forAll(procBoundaries, patchI)
    {
        labelLongList receivedData;

        IPstream fromOtherProc
        (
            Pstream::commsTypes::blocking,
            procBoundaries[patchI].neiProcNo()
        );

        fromOtherProc >> receivedData;

        const label start = procBoundaries[patchI].patchStart();
        forAll(receivedData, faceI)
            ++usedFace[start+receivedData[faceI]];
    }

    const vectorField& faceCentres = origMesh_.addressingData().faceCentres();
    const vectorField& cellCentres = origMesh_.addressingData().cellCentres();

    //- (as long as the mesh, for a part that is often a few cells: written by
    //- all threads)
    labelLongList nodeLabelForPoint(points.size());
    labelLongList nodeLabelForFace(faces.size());
    labelLongList nodeLabelForCell(cells.size());
    noNodes(nodeLabelForPoint);
    noNodes(nodeLabelForFace);
    noNodes(nodeLabelForCell);

    points_.clear();
    smoothVertex_.clear();

    if( !Pstream::parRun() )
        numberNodes(usedFace, nodeLabelForPoint, nodeLabelForFace);
    else
    {
        //- create BOUNDARY points
        forAll(boundaries, patchI)
        {
            const boundaryPatch& patch = boundaries[patchI];
            const label start = patch.patchStart();
            const label end = start + patch.patchSize();

            for(label faceI=start;faceI<end;++faceI)
            {
                if( !usedFace[faceI] )
                    continue;

                const face& f = faces[faceI];

                if( f.size() > 3 )
                {
                    //- create face centre
                    nodeLabelForFace[faceI] = points_.size();
                    points_.append(faceCentres[faceI]);
                    smoothVertex_.append(FACECENTRE);
                }

                //- add face corners
                forAll(f, pI)
                {
                    const label pointI = f[pI];
                    if( nodeLabelForPoint[pointI] == -1 )
                    {
                        nodeLabelForPoint[pointI] = points_.size();
                        points_.append(points[pointI]);

                        smoothVertex_.append(BOUNDARY);
                    }
                }
            }
        }

        //- create points at processor boundaries
        forAll(procBoundaries, patchI)
        {
            const processorBoundaryPatch& patch = procBoundaries[patchI];
            const label start = patch.patchStart();
            const label end = start + patch.patchSize();

            for(label faceI=start;faceI<end;++faceI)
            {
                if( !usedFace[faceI] )
                    continue;

                const face& f = faces[faceI];

                if( f.size() > 3 )
                {
                    //- create face centre
                    nodeLabelForFace[faceI] = points_.size();
                    points_.append(faceCentres[faceI]);
                    smoothVertex_.append(FACECENTRE);
                }

                //- add face corners
                const direction vType = usedFace[faceI]==2?SMOOTH:NONE;
                forAll(f, pI)
                {
                    const label pointI = f[pI];
                    if( nodeLabelForPoint[pointI] == -1 )
                    {
                        nodeLabelForPoint[pointI] = points_.size();
                        points_.append(points[pointI]);

                        smoothVertex_.append(vType);
                    }
                    else if( vType == NONE )
                    {
                         smoothVertex_[nodeLabelForPoint[pointI]] = NONE;
                    }
                }
            }
        }

        //- create points for internal faces
        for(label faceI=0;faceI<nInternalFaces;++faceI)
        {
            if( usedFace[faceI] )
            {
                const face& f = faces[faceI];

                if( f.size() > 3 )
                {
                    //- create face centre
                    nodeLabelForFace[faceI] = points_.size();
                    points_.append(faceCentres[faceI]);
                    smoothVertex_.append(FACECENTRE);
                }

                //- add face corners
                const direction vType = usedFace[faceI]==2?SMOOTH:NONE;
                forAll(f, pI)
                {
                    const label pointI = f[pI];
                    if( nodeLabelForPoint[pointI] == -1 )
                    {
                        nodeLabelForPoint[pointI] = points_.size();
                        points_.append(points[pointI]);

                        smoothVertex_.append(vType);
                    }
                    else if( vType == NONE )
                    {
                         smoothVertex_[nodeLabelForPoint[pointI]] = NONE;
                    }
                }
            }
        }
    }

    //- a node in the centre of every cell that is not a tetrahedron
    const label nCells = cells.size(), nNodes = points_.size();
    std::vector<char> isTet(nCells, 0);
    # ifdef USE_OMP
    # pragma omp parallel num_threads(listThreads(nCells))
    # endif
    {
        tetMatcher tet;
        # ifdef USE_OMP
        # pragma omp for schedule(static)
        # endif
        for(label cI=0;cI<nCells;++cI)
            isTet[cI] = useCell[cI] && cells[cI].size() == 4 && tet.matchShape(true, faces, owner, cI, cells[cI]);
    }
    rawList<label> centreOf;
    const label nCentres = numberInOrder(centreOf, nCells, [&](const label cI) { return useCell[cI] && !isTet[cI]; });
    points_.setSize(nNodes + nCentres);
    smoothVertex_.setSize(nNodes + nCentres);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(nCells)) schedule(static)
    # endif
    for(label cI=0;cI<nCells;++cI)
        if( centreOf[cI] >= 0 )
        {
            nodeLabelForCell[cI] = nNodes + centreOf[cI];
            points_[nodeLabelForCell[cI]] = cellCentres[cI];
            smoothVertex_[nodeLabelForCell[cI]] = CELLCENTRE;
        }

    //- create tets
    std::vector<partTet> made;
    gatherInOrder<partTet>(nCells, made, [&](const label cI, std::vector<partTet>& mine)
    {
        if( !useCell[cI] )
            return;
        const cell& c = cells[cI];
        if( isTet[cI] )
        {
            tetMatcher tet;
            tet.matchShape(false, faces, owner, cI, c);
            const labelList& tVrt = tet.vertLabels();
            mine.push_back
            (
                partTet
                (
                    nodeLabelForPoint[tVrt[0]], nodeLabelForPoint[tVrt[1]],
                    nodeLabelForPoint[tVrt[2]], nodeLabelForPoint[tVrt[3]]
                )
            );
            return;
        }

        const label centreLabel = nodeLabelForCell[cI];
        forAll(c, fI)
        {
            const face& f = faces[c[fI]];
            const bool owned = owner[c[fI]] == cI;
            if( f.size() == 3 )
                mine.push_back
                (
                    partTet
                    (
                        nodeLabelForPoint[f[0]], nodeLabelForPoint[f[owned ? 2 : 1]],
                        nodeLabelForPoint[f[owned ? 1 : 2]], centreLabel
                    )
                );
            else forAll(f, pI)
                mine.push_back
                (
                    partTet
                    (
                        nodeLabelForPoint[f[pI]],
                        nodeLabelForPoint[owned ? f.prevLabel(pI) : f.nextLabel(pI)],
                        nodeLabelForFace[c[fI]], centreLabel
                    )
                );
        }
    });
    tets_.setSize(made.size());
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(made.size())) schedule(static)
    # endif
    forAll(tets_, tetI) tets_[tetI] = made[tetI];

    //- create node labels in origMesh_
    nodeLabelInOrigMesh_.setSize(points_.size());
    nodeLabelInOrigMesh_ = -1;
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(nodeLabelForPoint.size())) schedule(static)
    # endif
    forAll(nodeLabelForPoint, pI)
        if( nodeLabelForPoint[pI] != -1 )
        {
            //- lock mesh vertices
            if( lockedPoints[pI] )
                smoothVertex_[nodeLabelForPoint[pI]] |= LOCKED;

            nodeLabelInOrigMesh_[nodeLabelForPoint[pI]] = pI;
        }


    //- create pointTets_
    pointTets_.reverseAddressing(points_.size(), tets_);

    //- create addressing for parallel runs
    if( Pstream::parRun() )
    {
        createParallelAddressing
        (
            nodeLabelForPoint,
            nodeLabelForFace,
            nodeLabelForCell
        );

        createBufferLayers();
    }

    # ifdef DEBUGSmooth
    forAll(nodeLabelInOrigMesh_, pI)
        if(
            (nodeLabelInOrigMesh_[pI] != -1) &&
            (mag(points_[pI] - points[nodeLabelInOrigMesh_[pI]]) > SMALL)
        )
            FatalErrorIn
            (
                "void partTetMesh::createPointsAndTets"
                "(const boolList& useCell)"
            ) << "Node " << pI << " is dislocated" << abort(FatalError);
    # endif
}

void partTetMesh::createSMOOTHPointsOrdering() const
{
    internalPointsOrderPtr_ = new VRWGraph();
    VRWGraph& internalPointsOrder = *internalPointsOrderPtr_;

    internalPointsOrder.setSize(0);
    labelLongList order(points_.size(), -1);
    boolList helper(points_.size());

    bool found;
    do
    {
        found = false;
        helper = false;
        labelLongList selectedPoints;

        forAll(points_, nodeI)
        {
            if( smoothVertex_[nodeI] & SMOOTH )
            {
                if( helper[nodeI] )
                    continue;
                if( order[nodeI] != -1 )
                    continue;

                //- find neighbouring FACECENTRE and CELLCENTRE points
                DynList<label, 64> neiCentrePoints, neiSmoothPoints;
                forAllRow(pointTets_, nodeI, ptI)
                {
                    const partTet& tet = tets_[pointTets_(nodeI, ptI)];

                    for(label i=0;i<4;++i)
                        if( smoothVertex_[tet[i]] & (FACECENTRE+CELLCENTRE) )
                        {
                            neiCentrePoints.appendIfNotIn(tet[i]);
                        }
                        else if( smoothVertex_[tet[i]] & SMOOTH )
                        {
                            neiSmoothPoints.appendIfNotIn(tet[i]);
                        }
                }

                //- find neighbouring SMOOTH points
                forAll(neiCentrePoints, ncI)
                {
                    const label centreI = neiCentrePoints[ncI];

                    forAllRow(pointTets_, centreI, ptI)
                    {
                        const partTet& tet = tets_[pointTets_(centreI, ptI)];

                        for(label i=0;i<4;++i)
                            if( smoothVertex_[tet[i]] & SMOOTH )
                                neiSmoothPoints.appendIfNotIn(tet[i]);
                    }
                }

                //- select the point and mark neighbouring SMOOTH points
                selectedPoints.append(nodeI);
                order[nodeI] = internalPointsOrder.size();

                forAll(neiSmoothPoints, i)
                    helper[neiSmoothPoints[i]] = true;
            }
        }

        if( selectedPoints.size() != 0 )
        {
            internalPointsOrder.appendList(selectedPoints);
            found = true;
        }

    } while( found );
}

void partTetMesh::createBOUNDARYPointsOrdering() const
{
    boundaryPointsOrderPtr_ = new VRWGraph();
    VRWGraph& boundaryPointsOrder = *boundaryPointsOrderPtr_;

    boundaryPointsOrder.setSize(0);
    labelLongList order(points_.size(), -1);
    boolList helper(points_.size());

    bool found;
    do
    {
        found = false;
        helper = false;

        labelLongList selectedPoints;
        forAll(points_, nodeI)
        {
            if( smoothVertex_[nodeI] & BOUNDARY )
            {
                if( helper[nodeI] )
                    continue;
                if( order[nodeI] != -1 )
                    continue;

                //- find neighbouring FACECENTRE and CELLCENTRE points
                DynList<label, 64> neiCentrePoints, neiSmoothPoints;
                forAllRow(pointTets_, nodeI, ptI)
                {
                    const partTet& tet = tets_[pointTets_(nodeI, ptI)];

                    for(label i=0;i<4;++i)
                        if( smoothVertex_[tet[i]] & (FACECENTRE+CELLCENTRE) )
                        {
                            neiCentrePoints.appendIfNotIn(tet[i]);
                        }
                        else if( smoothVertex_[tet[i]] & BOUNDARY )
                        {
                            neiSmoothPoints.appendIfNotIn(tet[i]);
                        }
                }

                //- find neighbouring BOUNDARY points
                forAll(neiCentrePoints, ncI)
                {
                    const label centreI = neiCentrePoints[ncI];

                    forAllRow(pointTets_, centreI, ptI)
                    {
                        const partTet& tet = tets_[pointTets_(centreI, ptI)];

                        for(label i=0;i<4;++i)
                            if( smoothVertex_[tet[i]] & BOUNDARY )
                                neiSmoothPoints.appendIfNotIn(tet[i]);
                    }
                }

                //- select the point and mark neighbouring  BOUNDARY points
                selectedPoints.append(nodeI);
                order[nodeI] = boundaryPointsOrder.size();

                forAll(neiSmoothPoints, i)
                    helper[neiSmoothPoints[i]] = true;
            }
        }

        if( selectedPoints.size() != 0 )
        {
            boundaryPointsOrder.appendList(selectedPoints);
            found = true;
        }

    } while( found );
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
