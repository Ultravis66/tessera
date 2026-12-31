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
#include "partTetMesh.H"
#include "polyMeshGenModifier.H"
#include "VRWGraphList.H"
#include "polyMeshGenAddressing.H"
#include "helperFunctions.H"
#include "parallelLists.H"
#include "meshOctree.H"
#include "wallPoints.H"

#include <map>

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

//- number the cells round those with this number with the next
void addCellsRound
(
    List<direction>& useCell,
    const direction layerI,
    const cellListPMG& cells,
    const faceListPMG& faces,
    const VRWGraph& pointCells
)
{
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(useCell.size())) schedule(dynamic, 1000)
    # endif
    forAll(useCell, cI)
    {
        if( __atomic_load_n(&useCell[cI], __ATOMIC_RELAXED) != layerI )
            continue;
        const cell& c = cells[cI];
        forAll(c, fI)
        {
            const face& f = faces[c[fI]];
            forAll(f, pI)
                forAllRow(pointCells, f[pI], pcI)
                {
                    direction& use = useCell[pointCells(f[pI], pcI)];
                    if( !__atomic_load_n(&use, __ATOMIC_RELAXED) )
                        __atomic_store_n(&use, direction(layerI + 1), __ATOMIC_RELAXED);
                }
        }
    }
}

}

partTetMesh::partTetMesh(polyMeshGen& mesh, const labelLongList& lockedPoints)
:
    origMesh_(mesh),
    points_(),
    tets_(),
    nodeLabelInOrigMesh_(),
    smoothVertex_(),
    pointTets_(),
    internalPointsOrderPtr_(NULL),
    boundaryPointsOrderPtr_(NULL),
    globalPointLabelPtr_(NULL),
    pAtProcsPtr_(NULL),
    globalToLocalPointAddressingPtr_(NULL),
    neiProcsPtr_(NULL),
    pAtParallelBoundariesPtr_(NULL),
    pAtBufferLayersPtr_(NULL),
    wallPtr_(nullptr)
{
    List<direction> useCell(mesh.cells().size(), direction(1));

    boolList lockedPoint(mesh.points().size(), false);
    forAll(lockedPoints, i)
        lockedPoint[lockedPoints[i]] = true;

    createPointsAndTets(useCell, lockedPoint);
}

partTetMesh::partTetMesh
(
    polyMeshGen& mesh,
    const labelLongList& lockedPoints,
    const direction nLayers
)
:
    origMesh_(mesh),
    points_(),
    tets_(),
    nodeLabelInOrigMesh_(),
    smoothVertex_(),
    pointTets_(),
    internalPointsOrderPtr_(NULL),
    boundaryPointsOrderPtr_(NULL),
    globalPointLabelPtr_(NULL),
    pAtProcsPtr_(NULL),
    globalToLocalPointAddressingPtr_(NULL),
    neiProcsPtr_(NULL),
    pAtParallelBoundariesPtr_(NULL),
    pAtBufferLayersPtr_(NULL),
    wallPtr_(nullptr)
{
    const faceListPMG& faces = mesh.faces();
    const cellListPMG& cells = mesh.cells();
    const labelList& owner = mesh.owner();
    const PtrList<boundaryPatch>& boundaries = mesh.boundaries();
    const VRWGraph& pointCells = mesh.addressingData().pointCells();

    List<direction> useCell(cells.size(), direction(0));

    //- select cells containing at least one vertex of the bad faces
    forAll(boundaries, patchI)
    {
        const label start = boundaries[patchI].patchStart();
        const label size = boundaries[patchI].patchSize();

        for(label fI=0;fI<size;++fI)
        {
            useCell[owner[start+fI]] = 1;
        }
    }

    //- add additional layer of cells
    for(direction layerI=1;layerI<(nLayers+1);++layerI)
    {
        addCellsRound(useCell, layerI, cells, faces, pointCells);

        if( Pstream::parRun() )
        {
            const labelLongList& globalPointLabel =
                mesh.addressingData().globalPointLabel();
            const VRWGraph& pProcs = mesh.addressingData().pointAtProcs();
            const Map<label>& globalToLocal =
                mesh.addressingData().globalToLocalPointAddressing();

            std::map<label, LongList<label> > eData;
            forAllConstIter(Map<label>, globalToLocal, iter)
            {
                const label pointI = iter();

                forAllRow(pProcs, pointI, procI)
                {
                    const label neiProc = pProcs(pointI, procI);
                    if( neiProc == Pstream::myProcNo() )
                        continue;

                    if( eData.find(neiProc) == eData.end() )
                    {
                        eData.insert
                        (
                            std::make_pair(neiProc, LongList<label>())
                        );
                    }

                    forAllRow(pointCells, pointI, pcI)
                        if( useCell[pointCells(pointI, pcI)] == layerI )
                        {
                            eData[neiProc].append(globalPointLabel[pointI]);
                            break;
                        }
                }
            }

            //- exchange data with other processors
            labelLongList receivedData;
            help::exchangeMap(eData, receivedData);

            forAll(receivedData, i)
            {
                if( !globalToLocal.found(receivedData[i]) ) continue;
                const label pointI = globalToLocal[receivedData[i]];

                forAllRow(pointCells, pointI, pcI)
                {
                    const label cLabel = pointCells(pointI, pcI);
                    if( !useCell[cLabel] )
                        useCell[cLabel] = layerI + 1;
                }
            }
        }
    }

    boolList lockedPoint(mesh.points().size(), false);
    forAll(lockedPoints, i)
        lockedPoint[lockedPoints[i]] = true;

    createPointsAndTets(useCell, lockedPoint);
}

partTetMesh::partTetMesh
(
    polyMeshGen& mesh,
    const labelLongList& lockedPoints,
    labelHashSet& badFaces,
    const direction additionalLayers
)
:
    origMesh_(mesh),
    points_(),
    tets_(),
    nodeLabelInOrigMesh_(),
    smoothVertex_(),
    pointTets_(),
    internalPointsOrderPtr_(NULL),
    boundaryPointsOrderPtr_(NULL),
    globalPointLabelPtr_(NULL),
    pAtProcsPtr_(NULL),
    globalToLocalPointAddressingPtr_(NULL),
    neiProcsPtr_(NULL),
    pAtParallelBoundariesPtr_(NULL),
    pAtBufferLayersPtr_(NULL),
    wallPtr_(nullptr)
{
    const faceListPMG& faces = mesh.faces();
    const cellListPMG& cells = mesh.cells();
    const VRWGraph& pointCells = mesh.addressingData().pointCells();

    List<direction> useCell(cells.size(), direction(0));

    //- select cells containing at least one vertex of the bad faces
    const labelList bad(badFaces.toc());
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(bad.size())) schedule(static)
    # endif
    forAll(bad, i)
    {
        if( bad[i] < 0 || bad[i] >= faces.size() )
            continue;
        const face& f = faces[bad[i]];
        forAll(f, pI)
            forAllRow(pointCells, f[pI], pcI)
                __atomic_store_n(&useCell[pointCells(f[pI], pcI)], direction(1), __ATOMIC_RELAXED);
    }

    //- add additional layer of cells
    for(direction layerI=1;layerI<(additionalLayers+1);++layerI)
    {
        addCellsRound(useCell, layerI, cells, faces, pointCells);

        if( Pstream::parRun() )
        {
            const labelLongList& globalPointLabel =
                mesh.addressingData().globalPointLabel();
            const VRWGraph& pProcs = mesh.addressingData().pointAtProcs();
            const Map<label>& globalToLocal =
                mesh.addressingData().globalToLocalPointAddressing();

            std::map<label, LongList<label> > eData;
            forAllConstIter(Map<label>, globalToLocal, iter)
            {
                const label pointI = iter();

                forAllRow(pProcs, pointI, procI)
                {
                    const label neiProc = pProcs(pointI, procI);
                    if( neiProc == Pstream::myProcNo() )
                        continue;

                    if( eData.find(neiProc) == eData.end() )
                    {
                        eData.insert
                        (
                            std::make_pair(neiProc, LongList<label>())
                        );
                    }

                    forAllRow(pointCells, pointI, pcI)
                        if( useCell[pointCells(pointI, pcI)] == layerI )
                        {
                            eData[neiProc].append(globalPointLabel[pointI]);
                            break;
                        }
                }
            }

            //- exchange data with other processors
            labelLongList receivedData;
            help::exchangeMap(eData, receivedData);

            forAll(receivedData, i)
            {
                if( !globalToLocal.found(receivedData[i]) ) continue;
                const label pointI = globalToLocal[receivedData[i]];

                forAllRow(pointCells, pointI, pcI)
                {
                    const label cLabel = pointCells(pointI, pcI);
                    if( !useCell[cLabel] )
                        useCell[cLabel] = layerI + 1;
                }
            }
        }
    }

    boolList lockedPoint(mesh.points().size(), false);
    forAll(lockedPoints, i)
        lockedPoint[lockedPoints[i]] = true;

    createPointsAndTets(useCell, lockedPoint);
}

partTetMesh::~partTetMesh()
{
    deleteDemandDrivenData(internalPointsOrderPtr_);
    deleteDemandDrivenData(boundaryPointsOrderPtr_);
    deleteDemandDrivenData(globalPointLabelPtr_);
    deleteDemandDrivenData(pAtProcsPtr_);
    deleteDemandDrivenData(globalToLocalPointAddressingPtr_);
    deleteDemandDrivenData(neiProcsPtr_);
    deleteDemandDrivenData(pAtParallelBoundariesPtr_);
    deleteDemandDrivenData(pAtBufferLayersPtr_);
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

const VRWGraph& partTetMesh::internalPointOrdering() const
{
    # ifdef USE_OMP
    if( omp_in_parallel() )
    {
        FatalErrorIn
        (
            "const VRWGraph& partTetMesh::internalPointOrdering() const"
        ) << "Calculating addressing inside a parallel region."
          << " This is not thread safe" << exit(FatalError);
    }
    # endif

    if( !internalPointsOrderPtr_ )
        createSMOOTHPointsOrdering();

    return *internalPointsOrderPtr_;
}

const VRWGraph& partTetMesh::boundaryPointOrdering() const
{
    # ifdef USE_OMP
    if( omp_in_parallel() )
    {
        FatalErrorIn
        (
            "const VRWGraph& partTetMesh::boundaryPointOrdering() const"
        ) << "Calculating addressing inside a parallel region."
          << " This is not thread safe" << exit(FatalError);
    }
    # endif

    if( !boundaryPointsOrderPtr_ )
        createBOUNDARYPointsOrdering();

    return *boundaryPointsOrderPtr_;
}
void partTetMesh::updateVertex(const label pointI, const point& newP)
{
    points_[pointI] = newP;

    if( smoothVertex_[pointI] & (FACECENTRE+CELLCENTRE) )
    {
        Warning << "Smoothing auxiliary vertex."
            << " This has no effect on the original mesh" << endl;
        return;
    }

    //- find face centres attached
    DynList<label, 64> helper;
    forAllRow(pointTets_, pointI, ptI)
    {
        const label centreI = tets_[pointTets_(pointI, ptI)][2];
        if( smoothVertex_[centreI] & FACECENTRE )
            helper.appendIfNotIn(centreI);
    }

    //- update coordinates of FACECENTRE vertices
    forAll(helper, i)
    {
        const label centreI = helper[i];

        point centre(vector::zero);
        scalar faceArea(0.0);
        forAllRow(pointTets_, centreI, ptI)
        {
            const partTet& tet = tets_[pointTets_(centreI, ptI)];
            point c(vector::zero);
            for(label i=0;i<3;++i)
                c += points_[tet[i]];
            c /= 3;
            const scalar area = Foam::mag(tet.Sd(points_)) + VSMALL;

            centre += c * area;
            faceArea += area;
        }

        points_[centreI] = centre / faceArea;
    }

    //- find cell centres attached
    helper.clear();
    forAllRow(pointTets_, pointI, ptI)
    {
        const label centreI = tets_[pointTets_(pointI, ptI)][3];
        if( smoothVertex_[centreI] & CELLCENTRE )
            helper.appendIfNotIn(centreI);
    }

    //- update coordinates of CELLCENTRE vertices
    forAll(helper, i)
    {
        const label centreI = helper[i];

        point centre(vector::zero);
        scalar cellVol(0.0);
        forAllRow(pointTets_, centreI, ptI)
        {
            const partTet& tet = tets_[pointTets_(centreI, ptI)];
            const point c = tet.centroid(points_);
            const scalar vol = Foam::mag(tet.mag(points_)) + VSMALL;

            centre += c * vol;
            cellVol += vol;
        }

        points_[centreI] = centre / cellVol;
    }
}

void partTetMesh::updateVerticesSMP(const List<LongList<labelledPoint> >& np)
{
    //- the positions, and the points in one list (each is in one list only)
    std::vector<label> start(np.size() + 1, 0);
    forAll(np, threadI)
        start[threadI + 1] = start[threadI] + np[threadI].size();
    std::vector<label> moved(start[np.size()]);

    # ifdef USE_OMP
    # pragma omp parallel for schedule(dynamic, 1) if( moved.size() > 2000 )
    # endif
    forAll(np, threadI)
    {
        const LongList<labelledPoint>& newPoints = np[threadI];
        forAll(newPoints, i)
        {
            points_[newPoints[i].pointLabel()] = newPoints[i].coordinates();
            moved[start[threadI] + i] = newPoints[i].pointLabel();
        }
    }

    //- the face centres and cell centres at the moved points, each once
    std::vector<label> centres, faceCentres, cellCentres;
    centresMet_
    (
        moved.size(),
        points_.size(),
        centres,
        [&](const label i, const auto& met)
        {
            forAllRow(pointTets_, moved[i], ptI)
            {
                const partTet& pt = tets_[pointTets_(moved[i], ptI)];

                if( smoothVertex_[pt[3]] & CELLCENTRE )
                    met(pt[3]);
                if( smoothVertex_[pt[2]] & FACECENTRE )
                    met(pt[2]);
            }
        }
    );
    gatherInOrder<label>(centres.size(), cellCentres, [&](const label i, std::vector<label>& mine)
        { if( smoothVertex_[centres[i]] & CELLCENTRE ) mine.push_back(centres[i]); });
    gatherInOrder<label>(centres.size(), faceCentres, [&](const label i, std::vector<label>& mine)
        { if( !(smoothVertex_[centres[i]] & CELLCENTRE) ) mine.push_back(centres[i]); });

    //- the FACECENTRE vertices first, then the CELLCENTRE vertices, whose
    //- position depends on the face centres (as in updateVertex)
    eachItem(faceCentres, [&](const label pI)
    {
        point centre(vector::zero);
        scalar faceArea(0.0);

        forAllRow(pointTets_, pI, ptI)
        {
            const partTet& tet = tets_[pointTets_(pI, ptI)];
            point c(vector::zero);
            for(label i=0;i<3;++i)
                c += points_[tet[i]];
            c /= 3;
            const scalar area = Foam::mag(tet.Sd(points_)) + VSMALL;

            centre += c * area;
            faceArea += area;
        }

        points_[pI] = centre / faceArea;
    });
    eachItem(cellCentres, [&](const label pI)
    {
        point centre(vector::zero);
        scalar cellVol(0.0);

        forAllRow(pointTets_, pI, ptI)
        {
            const partTet& tet = tets_[pointTets_(pI, ptI)];
            const point c = tet.centroid(points_);
            const scalar vol = Foam::mag(tet.mag(points_)) + VSMALL;

            centre += c * vol;
            cellVol += vol;
        }

        points_[pI] = centre / cellVol;
    });
}

void partTetMesh::updateOrigMesh(boolList* changedFacePtr)
{


    pointFieldPMG& pts = origMesh_.points();

    boolList changedNode(pts.size(), false);

    # ifdef USE_OMP
    # pragma omp parallel for if( pts.size() > 1000 ) \
    schedule(guided, 10)
    # endif
    forAll(nodeLabelInOrigMesh_, pI)
    {
        const label p = nodeLabelInOrigMesh_[pI];
        if( p == -1 ) continue;
        changedNode[p] = true;
        // (a point is in one node only: no other thread writes it)
        pts[p] = wallPtr_ && (smoothVertex_[pI] & BOUNDARY) ? wallPtr_->held(p, pts[p], points_[pI]) : points_[pI];
    }

    if( changedFacePtr )
    {
        boolList& chF = *changedFacePtr;
        chF = false;

        const cellListPMG& cells = origMesh_.cells();
        const VRWGraph& pointCells = origMesh_.addressingData().pointCells();

        // (several threads may mark the same face: each write is one byte)
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(listThreads(pointCells.size())) schedule(dynamic, 1000)
        # endif
        forAll(pointCells, pointI)
        {
            if( !changedNode[pointI] )
                continue;
            forAllRow(pointCells, pointI, pcI)
            {
                const cell& c = cells[pointCells(pointI, pcI)];

                forAll(c, fI)
                    __atomic_store_n(&chF[c[fI]], true, __ATOMIC_RELAXED);
            }
        }

        //- make sure that neighbouring processors get the same information
        const PtrList<processorBoundaryPatch>& pBnd = origMesh_.procBoundaries();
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
            forAll(receivedData, i)
                chF[start+receivedData[i]] = true;
        }

        //- update geometry information
        const_cast<polyMeshGenAddressing&>
        (
            origMesh_.addressingData()
        ).updateGeometry(chF);
    }
    else
    {
        const_cast<polyMeshGenAddressing&>
        (
            origMesh_.addressingData()
        ).clearGeom();
    }

}

void partTetMesh::createPolyMesh(polyMeshGen& pmg) const
{
    polyMeshGenModifier meshModifier(pmg);

    pointFieldPMG& pAccess = meshModifier.pointsAccess();
    pAccess.setSize(points_.size());
    forAll(points_, pI)
        pAccess[pI] = points_[pI];

    VRWGraphList cellFaces;

    forAll(tets_, tetI)
    {
        const partTet& tet = tets_[tetI];

        FixedList<FixedList<label, 3>, 4> tetFaces;

        //- face 0
        tetFaces[0][0] = tet[0];
        tetFaces[0][1] = tet[2];
        tetFaces[0][2] = tet[1];

        //- face 1
        tetFaces[1][0] = tet[0];
        tetFaces[1][1] = tet[1];
        tetFaces[1][2] = tet[3];

        //- face 2
        tetFaces[2][0] = tet[0];
        tetFaces[2][1] = tet[3];
        tetFaces[2][2] = tet[2];

        //- face 3
        tetFaces[3][0] = tet[1];
        tetFaces[3][1] = tet[2];
        tetFaces[3][2] = tet[3];

        cellFaces.appendGraph(tetFaces);
    }

    meshModifier.addCells(cellFaces);
    meshModifier.reorderBoundaryFaces();

    //- store points into subsets
    const label bndPointID = pmg.addPointSubset("boundaryPoints");
    const label smoothPointID = pmg.addPointSubset("smoothPoints");
    const label faceCentreID = pmg.addPointSubset("faceCentres");
    const label cellCentreID = pmg.addPointSubset("cellCentres");

    forAll(smoothVertex_, pointI)
    {
        if( smoothVertex_[pointI] & SMOOTH )
            pmg.addPointToSubset(smoothPointID, pointI);
        if( smoothVertex_[pointI] & BOUNDARY )
            pmg.addPointToSubset(bndPointID, pointI);
        if( smoothVertex_[pointI] & FACECENTRE )
            pmg.addPointToSubset(faceCentreID, pointI);
        if( smoothVertex_[pointI] & CELLCENTRE )
            pmg.addPointToSubset(cellCentreID, pointI);
    }

    const VRWGraph& internalOrdering = internalPointOrdering();
    const VRWGraph& boundaryOrdering = boundaryPointOrdering();

    forAll(internalOrdering, i)
    {
        const word name = "smoothPoints_"+help::scalarToText(i);
        const label orderID = pmg.addPointSubset(name);

        forAllRow(internalOrdering, i, nI)
            pmg.addPointToSubset(orderID, internalOrdering(i, nI));
    }

    forAll(boundaryOrdering, i)
    {
        const word name = "boundaryPoints_"+help::scalarToText(i);
        const label orderID = pmg.addPointSubset(name);

        forAllRow(boundaryOrdering, i, nI)
            pmg.addPointToSubset(orderID, boundaryOrdering(i, nI));
    }
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
