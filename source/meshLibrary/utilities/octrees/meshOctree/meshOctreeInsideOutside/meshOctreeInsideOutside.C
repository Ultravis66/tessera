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

#include "meshOctreeInsideOutside.H"
#include "triSurf.H"
#include "boundBox.H"
#include "labelLongList.H"
#include "threadBudget.H"
#include "partsAround.H"
#include "patchKinds.H"
#include <algorithm>
#include <cmath>
#include <vector>

# ifdef USE_OMP
#include <omp.h>
# endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

meshOctreeInsideOutside::meshOctreeInsideOutside
(
    meshOctree& octree,
    const bool cutOffBoxes,
    const dictionary* meshDictPtr
)
:
    octreeModifier_(octree),
    meshDictPtr_(meshDictPtr),
    cubeGroup_(octree.numberOfLeaves(), -1),
    cubesInGroup_(),
    groupType_(),
    boundaryDATACubes_(),
    hasOutsideNeighbour_(octree.numberOfLeaves(), false),
    communicationCubes_(),
    neighbouringGroups_()
{
    initialiseBoxes();

    frontalMarking();

    markOutsideCubes();

    reviseDataBoxes();

    markInsideCubes();

    if( cutOffBoxes ) takeInCutOffBoxes();

    label nInternal(0), nUnknown(0), nData(0), nOutside(0);

    const label nLeaves = octree.numberOfLeaves();
    for(label leafI=0;leafI<nLeaves;++leafI)
    {
        const meshOctreeCubeBasic& oc = octree.returnLeaf(leafI);

        if( oc.cubeType() & meshOctreeCube::INSIDE )
        {
            ++nInternal;
        }
        else if( oc.cubeType() & meshOctreeCube::UNKNOWN )
        {
            ++nUnknown;
        }
        else if( oc.cubeType() & meshOctreeCube::DATA )
        {
            ++nData;
        }
        else if( oc.cubeType() & meshOctreeCube::OUTSIDE )
        {
            ++nOutside;
        }
    }

    if( octree.neiProcs().size() )
    {
        reduce(nInternal, sumOp<label>());
        reduce(nUnknown, sumOp<label>());
        reduce(nData, sumOp<label>());
        reduce(nOutside, sumOp<label>());
    }

    Info << "Number of internal boxes is " << nInternal << endl;
    Info << "Number of outside boxes is " << nOutside << endl;
    Info << "Number of data boxes is " << nData << endl;
    Info << "Number of unknown boxes is " << nUnknown << endl;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

meshOctreeInsideOutside::~meshOctreeInsideOutside()
{
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

void meshOctreeInsideOutside::initialiseBoxes()
{
    const LongList<meshOctreeCube*>& leaves = octreeModifier_.leavesAccess();

    # ifdef USE_OMP
    # pragma omp parallel for if( leaves.size() > 1000 )
    # endif
    forAll(leaves, leafI)
    {
        if( leaves[leafI]->hasContainedElements() )
        {
            leaves[leafI]->setCubeType(meshOctreeCubeBasic::DATA);
        }
        else
        {
            leaves[leafI]->setCubeType(meshOctreeCubeBasic::UNKNOWN);
        }
    }
}

void meshOctreeInsideOutside::frontalMarking()
{
    communicationCubes_.clear();
    neighbouringGroups_.clear();

    labelLongList frontCubes;
    DynList<label> neighbours;

    label nGroup(0), nThreads(1);

    const LongList<meshOctreeCube*>& leaves = octreeModifier_.leavesAccess();
    const meshOctree& octree = octreeModifier_.octree();

    boolList commCubes(leaves.size(), false);

    # ifdef USE_OMP
    if( leaves.size() > 1000 )
        nThreads = omp_get_max_threads();

    # pragma omp parallel num_threads(nThreads) \
    private(frontCubes, neighbours)
    # endif
    {
        LongList<std::pair<label, label> > threadCommPairs;

        # ifdef USE_OMP
        const label threadI = omp_get_thread_num();
        # else
        const label threadI(0);
        # endif

        const label chunkSize = leaves.size() / nThreads + 1;

        const label minLeaf = threadI * chunkSize;

        const label maxLeaf = Foam::min(leaves.size(), minLeaf + chunkSize);

        for(label leafI=minLeaf;leafI<maxLeaf;++leafI)
        {
            if( leaves[leafI]->hasContainedElements() )
                continue;
            if( cubeGroup_[leafI] != -1 )
                continue;

            label groupI;
            # ifdef USE_OMP
            # pragma omp critical
            # endif
            groupI = nGroup++;

            direction cType(meshOctreeCubeBasic::UNKNOWN);
            frontCubes.clear();
            frontCubes.append(leafI);
            cubeGroup_[leafI] = groupI;

            labelLongList neiDATACubes;

            while( frontCubes.size() )
            {
                const label fLabel = frontCubes.removeLastElement();
                octree.findNeighboursForLeaf(fLabel, neighbours);

                forAll(neighbours, neiI)
                {
                    const label nei = neighbours[neiI];
                    if( (nei >= minLeaf) && (nei < maxLeaf) )
                    {
                        if( cubeGroup_[nei] != -1 )
                            continue;

                        if( leaves[nei]->hasContainedElements() )
                        {
                            neiDATACubes.append(nei);
                        }
                        else
                        {
                            frontCubes.append(nei);
                            cubeGroup_[nei] = groupI;
                        }
                    }
                    else if( nei == -1 )
                    {
                        cType = meshOctreeCubeBasic::OUTSIDE;
                    }
                    else if( nei == meshOctreeCubeBasic::OTHERPROC )
                    {
                        commCubes[fLabel] = true;
                    }
                    else
                    {
                        if( leaves[nei]->hasContainedElements() )
                        {
                            neiDATACubes.append(nei);
                        }
                        else
                        {
                            threadCommPairs.append
                            (
                                std::make_pair(fLabel, nei)
                            );
                        }
                    }
                }
            }

            # ifdef USE_OMP
            # pragma omp critical
            # endif
            {
                if( groupI >= boundaryDATACubes_.size() )
                    boundaryDATACubes_.setSize(groupI+1);

                boundaryDATACubes_.setRow(groupI, neiDATACubes);
                groupType_[groupI] = cType;
            }
        }

        # ifdef USE_OMP
        # pragma omp barrier
        # endif

        //- find group to neighbouring groups addressing
        List<DynList<label> > localNeiGroups(nGroup);
        forAll(threadCommPairs, cfI)
        {
            const std::pair<label, label>& lp = threadCommPairs[cfI];
            const label groupI = cubeGroup_[lp.first];
            const label neiGroup = cubeGroup_[lp.second];

            if( (neiGroup >= nGroup) || (groupI >= nGroup) )
                FatalError << "neiGroup " << neiGroup
                    << " groupI " << groupI << " are >= than "
                    << "nGroups " << nGroup << abort(FatalError);

            if( neiGroup != -1 )
            {
                localNeiGroups[groupI].appendIfNotIn(neiGroup);
                localNeiGroups[neiGroup].appendIfNotIn(groupI);
            }
        }

        # ifdef USE_OMP
        # pragma omp critical
        # endif
        {
            neighbouringGroups_.setSize(nGroup);

            forAll(localNeiGroups, groupI)
            {
                const DynList<label>& lGroups = localNeiGroups[groupI];

                neighbouringGroups_.appendIfNotIn(groupI, groupI);

                forAll(lGroups, i)
                {
                    neighbouringGroups_.append(groupI, lGroups[i]);
                }
            }
        }
    }

    //- create cubesInGroup_ addressing
    labelList nCubesInGroup(nGroup, 0);
    forAll(cubeGroup_, leafI)
    {
        if( cubeGroup_[leafI] < 0 )
            continue;

        ++nCubesInGroup[cubeGroup_[leafI]];
    }

    cubesInGroup_.setSizeAndRowSize(nCubesInGroup);

    forAllReverse(cubeGroup_, leafI)
    {
        const label groupI = cubeGroup_[leafI];

        if( groupI < 0 )
            continue;

        cubesInGroup_(groupI, --nCubesInGroup[groupI]) = leafI;
    }

    //- mark cubes at inter-processor boundaries
    forAll(commCubes, leafI)
    {
        if( commCubes[leafI] )
            communicationCubes_.append(leafI);
    }

    # ifdef DEBUGSearch
    label nMarked(0);
    forAll(cubeGroup_, leafI)
    {
        if( cubeGroup_[leafI] != -1 )
            ++nMarked;
    }
    reduce(nMarked, sumOp<label>());
    const label totalLeaves = returnReduce(leaves_.size(), sumOp<label>());
    Info << "Total number of leaves " << totalLeaves << endl;
    Info << "Number of marked leaves " << nMarked << endl;
    # endif
}

void meshOctreeInsideOutside::markOutsideCubes()
{
    const LongList<meshOctreeCube*>& leaves = octreeModifier_.leavesAccess();
    const meshOctree& octree = octreeModifier_.octree();

    DynList<label> neighbours;
    label nChanged;
    bool keepUpdating;

    do
    {
        keepUpdating = false;

        do
        {
            nChanged = 0;

            //- make sure that groups created by different threads
            //- have the same information
            forAll(neighbouringGroups_, groupI)
            {
                if( groupType_[groupI] & meshOctreeCubeBasic::OUTSIDE )
                {
                    forAllRow(neighbouringGroups_, groupI, i)
                    {
                        const label neiGroup = neighbouringGroups_(groupI, i);
                        if( groupType_[neiGroup] & meshOctreeCube::UNKNOWN )
                        {
                            ++nChanged;
                            groupType_[neiGroup] = meshOctreeCube::OUTSIDE;
                        }
                    }
                }
            }

            if( nChanged != 0 )
                keepUpdating = true;

        } while( nChanged != 0 );

        do
        {
            nChanged = 0;
            LongList<meshOctreeCubeCoordinates> dataToSend;

            //- go through the list of communicationCubes and send the ones
            //- which are marked as outside
            forAll(communicationCubes_, i)
            {
                const label groupI = cubeGroup_[communicationCubes_[i]];

                if( groupI < 0 )
                    continue;

                if( groupType_[groupI] & meshOctreeCube::OUTSIDE )
                    dataToSend.append(*leaves[communicationCubes_[i]]);
            }

            LongList<meshOctreeCubeCoordinates> receivedCoords;
            octree.exchangeRequestsWithNeighbourProcessors
            (
                dataToSend,
                receivedCoords
            );

            //- go through the list of received coordinates and check if any
            //- local boxes are their neighbours. If a local neighbour is
            //- a DATA box set the hasOutsideNeighbour_ flag to true. If the
            //- local neighbour is of UNKNOWN type set it to OUTSIDE.
            # ifdef USE_OMP
            # pragma omp parallel for if( receivedCoords.size() > 100 ) \
            private(neighbours) schedule(dynamic, 20)
            # endif
            forAll(receivedCoords, i)
            {
                octree.findNeighboursForLeaf(receivedCoords[i], neighbours);

                forAll(neighbours, neiI)
                {
                    const label nei = neighbours[neiI];

                    if( nei < 0 )
                        continue;

                    if( leaves[nei]->hasContainedElements() )
                    {
                        hasOutsideNeighbour_[nei] = true;
                        continue;
                    }
                    if( groupType_[cubeGroup_[nei]] & meshOctreeCube::UNKNOWN )
                    {
                        groupType_[cubeGroup_[nei]] = meshOctreeCube::OUTSIDE;
                        ++nChanged;
                    }
                }
            }

            if( nChanged != 0 )
                keepUpdating = true;

            reduce(nChanged, sumOp<label>());
        } while( nChanged != 0 );

        reduce(keepUpdating, maxOp<bool>());

    } while( keepUpdating );

    //- set OUTSIDE type to the cubes in OUTSIDE groups
    for
    (
        std::map<label, direction>::const_iterator it=groupType_.begin();
        it!=groupType_.end();
        ++it
    )
    {
        if( it->first < 0 )
            continue;

        if( it->second & meshOctreeCubeBasic::OUTSIDE )
        {
            const label groupI = it->first;

            //- set the cube type to OUTSIDE
            forAllRow(cubesInGroup_, groupI, i)
                leaves[cubesInGroup_(groupI, i)]->setCubeType
                (
                    meshOctreeCube::OUTSIDE
                );

            //- set true to the collected DATA boxes
            forAllRow(boundaryDATACubes_, groupI, neiI)
                hasOutsideNeighbour_[boundaryDATACubes_(groupI, neiI)] = true;
        }
    }
}

void meshOctreeInsideOutside::reviseDataBoxes()
{
    //- remove DATA flag from boxes which do not have an OUTSIDE neighbour
    //- and are not surrounded with DATA boxes containing different surface
    //- triangles in different patches
    const LongList<meshOctreeCube*>& leaves = octreeModifier_.leavesAccess();
    const meshOctree& octree = octreeModifier_.octree();
    const triSurf& surface = octree.surface();
    DynList<label> neighbours;

    boolList checkedPatches(leaves.size(), false);

    label nMarked;

    do
    {
        nMarked = 0;

        LongList<meshOctreeCubeCoordinates> checkCoordinates;
        labelHashSet transferCoordinates;

        # ifdef USE_OMP
        # pragma omp parallel for if( leaves.size() > 1000 ) \
        private(neighbours) schedule(dynamic, 20) reduction(+ : nMarked)
        # endif
        forAll(leaves, leafI)
            if( Pstream::parRun() && hasOutsideNeighbour_[leafI] )
            {
                octree.findAllLeafNeighbours(leafI, neighbours);
                forAll(neighbours, neiI)
                    if( neighbours[neiI] == meshOctreeCubeBasic::OTHERPROC )
                    {
                        # ifdef USE_OMP
                        # pragma omp critical
                        # endif
                        {
                            if( !transferCoordinates.found(leafI) )
                            {
                                checkCoordinates.append
                                (
                                    leaves[leafI]->coordinates()
                                );
                                transferCoordinates.insert(leafI);
                            }
                        }

                        break;
                    }
            }
            else if(
                (leaves[leafI]->cubeType() & meshOctreeCube::DATA) &&
                !hasOutsideNeighbour_[leafI]
            )
            {
                meshOctreeCube* oc = leaves[leafI];

                # ifdef DEBUGSearch
                Info << "Box " << leafI << " may not be a DATA box" << endl;
                # endif

                DynList<label> patches;
                const VRWGraph& ct =
                    oc->slotPtr()->containedTriangles_;
                const constRow el = ct[oc->containedElements()];
                forAll(el, elI)
                    patches.appendIfNotIn(surface[el[elI]].region());

                if( patches.size() > 1 )
                    continue;

                checkedPatches[leafI] = true;

                //- check if there exist neighbours
                //- which have some DATA neighbours
                octree.findAllLeafNeighbours(leafI, neighbours);
                forAll(neighbours, neiI)
                {
                    const label nei = neighbours[neiI];

                    if( nei < 0 )
                        continue;

                    if( hasOutsideNeighbour_[nei] )
                    {
                        oc->setCubeType(meshOctreeCube::INSIDE);

                        ++nMarked;
                        break;
                    }
                }
            }

        if( octree.neiProcs().size() )
        {
            LongList<meshOctreeCubeCoordinates> receivedCoords;
            octree.exchangeRequestsWithNeighbourProcessors
            (
                checkCoordinates,
                receivedCoords
            );

            //- check if any of the local neighbours is a data box with
            //- no OUTSIDE neighbours
            # ifdef USE_OMP
            # pragma omp parallel for if( receivedCoords.size() > 100 ) \
            private(neighbours) schedule(dynamic, 20) reduction(+ : nMarked)
            # endif
            forAll(receivedCoords, i)
            {
                octree.findAllLeafNeighbours(receivedCoords[i], neighbours);

                forAll(neighbours, neiI)
                {
                    const label nei = neighbours[neiI];

                    if( nei < 0 )
                        continue;

                    if
                    (
                        (leaves[nei]->cubeType() & meshOctreeCube::DATA) &&
                        !hasOutsideNeighbour_[nei] && checkedPatches[nei]
                    )
                    {
                        leaves[nei]->setCubeType(meshOctreeCube::INSIDE);

                        ++nMarked;
                    }
                }
            }

            reduce(nMarked, sumOp<label>());
        }
    } while( nMarked != 0 );

    # ifdef DEBUGSearch
    label nOutside(0), nData(0), hasOutNei(0);
    forAll(leaves, leafI)
    {
        const direction cType = leaves[leafI]->cubeType();
        if( cType & meshOctreeCubeBasic::OUTSIDE )
            ++nOutside;
        else if( cType & meshOctreeCubeBasic::DATA )
            ++nData;

        if( hasOutsideNeighbour_[leafI] )
            ++hasOutNei;
    }

    reduce(hasOutNei, sumOp<label>());
    reduce(nData, sumOp<label>());
    reduce(nOutside, sumOp<label>());
    Info << "Number of outside boxes " << nOutside << endl;
    Info << "Number of data boxes " << nData << " real data "
        << hasOutNei << endl;
    returnReduce(1, sumOp<label>());
    //::exit(1);
    # endif
}

void meshOctreeInsideOutside::markInsideCubes()
{
    const LongList<meshOctreeCube*>& leaves = octreeModifier_.leavesAccess();
    const meshOctree& octree = octreeModifier_.octree();
    label nChanged;
    bool keepUpdating;
    DynList<label> neighbours;

    //- make INSIDE groups for which it is possible
    for
    (
        std::map<label, direction>::iterator it=groupType_.begin();
        it!=groupType_.end();
        ++it
    )
    {
        const label groupI = it->first;

        if( groupI < 0 )
            continue;

        if( it->second & meshOctreeCubeBasic::UNKNOWN )
        {
            forAllRow(boundaryDATACubes_, groupI, neiI)
            {
                const label cLabel = boundaryDATACubes_(groupI, neiI);
                if(
                    hasOutsideNeighbour_[cLabel] ||
                    (
                        leaves[cLabel]->cubeType() & meshOctreeCube::INSIDE
                    )
                )
                {
                    it->second = meshOctreeCube::INSIDE;
                    break;
                }
            }
        }
    }

    do
    {
        keepUpdating = false;

        //- mark INSIDE groups created by different threads
        do
        {
            nChanged = 0;

            forAll(neighbouringGroups_, groupI)
            {
                if( groupType_[groupI] & meshOctreeCube::INSIDE )
                {
                    forAllRow(neighbouringGroups_, groupI, i)
                    {
                        const label neiGroup = neighbouringGroups_(groupI, i);

                        if( groupType_[neiGroup] & meshOctreeCube::UNKNOWN )
                        {
                            ++nChanged;
                            groupType_[neiGroup] = meshOctreeCube::INSIDE;
                        }
                    }
                }
            }

            if( nChanged != 0 )
                keepUpdating = true;

        } while( nChanged != 0 );

        if( octree.neiProcs().size() == 0 )
            continue;

        //- the code for exchanging data between different processes
        LongList<meshOctreeCubeCoordinates> dataToSend, receivedCoords;

        //- send coordinates of boxes with hasOutsideNeighbour_ flag and
        //- the boxes which have been marked as INSIDE to the neighbouring procs
        forAll(hasOutsideNeighbour_, leafI)
        {
            if(
                hasOutsideNeighbour_[leafI] ||
                (leaves[leafI]->cubeType() & meshOctreeCubeBasic::INSIDE)
            )
            {
                octree.findNeighboursForLeaf(leafI, neighbours);

                forAll(neighbours, neiI)
                    if( neighbours[neiI] == meshOctreeCube::OTHERPROC )
                    {
                        dataToSend.append(leaves[leafI]->coordinates());
                        break;
                    }
            }
        }

        octree.exchangeRequestsWithNeighbourProcessors
        (
            dataToSend,
            receivedCoords
        );

        # ifdef USE_OMP
        # pragma omp parallel for if( receivedCoords.size() > 100 ) \
        private(neighbours) schedule(dynamic, 20)
        # endif
        forAll(receivedCoords, i)
        {
            octree.findNeighboursForLeaf(receivedCoords[i], neighbours);

            forAll(neighbours, neiI)
            {
                const label nei = neighbours[neiI];

                if( nei < 0 )
                    continue;

                const label groupI = cubeGroup_[nei];

                if( groupI < 0 )
                    continue;

                if( groupType_[groupI] & meshOctreeCube::UNKNOWN )
                    groupType_[groupI] = meshOctreeCubeBasic::INSIDE;
            }
        }

        do
        {
            nChanged = 0;
            dataToSend.clear();

            //- go through the list of communicationCubes and send the ones
            //- which are marked as outside
            forAll(communicationCubes_, i)
            {
                if(
                    groupType_[cubeGroup_[communicationCubes_[i]]] &
                    meshOctreeCubeBasic::INSIDE
                )
                    dataToSend.append
                    (
                        leaves[communicationCubes_[i]]->coordinates()
                    );
            }

            receivedCoords.clear();
            octree.exchangeRequestsWithNeighbourProcessors
            (
                dataToSend,
                receivedCoords
            );

            //- go through the list of received coordinates and check if any
            //- local boxes are their neighbours. If a local neighbour is
            //- a DATA box set the hasOutsideNeighbour_ flag to true. If the
            //- local neighbour is of UNKNOWN type set it to OUTSIDE.
            # ifdef USE_OMP
            # pragma omp parallel for if( receivedCoords.size() > 100 ) \
            private(neighbours) schedule(dynamic, 20) reduction(+ : nChanged)
            # endif
            forAll(receivedCoords, i)
            {
                octree.findNeighboursForLeaf(receivedCoords[i], neighbours);

                forAll(neighbours, neiI)
                {
                    const label nei = neighbours[neiI];

                    if( nei < 0 )
                        continue;

                    const label groupI = cubeGroup_[nei];

                    if( groupI < 0 )
                        continue;

                    if( groupType_[groupI] & meshOctreeCube::UNKNOWN )
                    {
                        groupType_[groupI] = meshOctreeCube::INSIDE;
                        ++nChanged;
                    }
                }
            }

            reduce(nChanged, sumOp<label>());

            if( nChanged != 0 )
                keepUpdating = true;

        } while( nChanged != 0 );

        reduce(keepUpdating, maxOp<bool>());

    } while( keepUpdating );

    leaveOutClosedBodies();

    //- set INSIDE type to the cubes in INSIDE groups
    for
    (
        std::map<label, direction>::const_iterator it=groupType_.begin();
        it!=groupType_.end();
        ++it
    )
    {
        if( it->first < 0 )
            continue;

        if( it->second & meshOctreeCubeBasic::INSIDE )
        {
            const label groupI = it->first;

            //- set the cube type to OUTSIDE
            forAllRow(cubesInGroup_, groupI, i)
                leaves[cubesInGroup_(groupI, i)]->setCubeType
                (
                    meshOctreeCube::INSIDE
                );
        }
    }
}

void meshOctreeInsideOutside::leaveOutClosedBodies()
{
    // A group of boxes was marked INSIDE above because it touches a box of
    // the surface that has the outside of the domain on its other side. The
    // inside of a body that stands on a boundary of the domain does so too: a
    // car on its road (DrivAer, one closed surface of 8.5 million triangles
    // whose tyres end in the plane of the road) was filled with 5.8 million
    // boxes, and every second grid point near its wall contradicted the
    // surface. So the groups are asked how many closed pieces of the surface
    // they lie in, by the solid angle each piece fills: in the domain that is
    // one, the piece round it; in a body inside the domain it is two. (Three,
    // a hollow of a body or two bodies that overlap: left as it is.)
    // Where two pieces cross, one of them a body that sticks out of the
    // other, what lies in the body alone is no part of the domain either. (A
    // block of terrain that reaches past every side of the box over it:
    // larger than the air above it, and it was the terrain that a snapped
    // mesh filled with cells.) Which of the two is the body: the patch types
    // say, or the body has at least twice the share of its surface inside
    // the other that the other has inside it (as for cut cells,
    // cutDistanceField.H).
    const meshOctree& octree = octreeModifier_.octree();
    if( Pstream::parRun() ) return;

    const triSurf& surf = octree.surface();
    const pointField& sp = surf.points();
    const VRWGraph& edgeFacets = surf.edgeFacets();
    const label nTri = surf.size();

    //- the pieces, joined over the edges, and which of them are closed
    labelLongList piece(nTri);
    forAll(piece, tI) piece[tI] = tI;
    auto root = [](labelLongList& parent, label x)
    {
        while( parent[x] != x ) { parent[x] = parent[parent[x]]; x = parent[x]; }
        return x;
    };
    forAll(edgeFacets, eI)
        for( label i = 1; i < edgeFacets.sizeOfRow(eI); ++i )
        {
            const label a = root(piece, edgeFacets(eI, 0)), b = root(piece, edgeFacets(eI, i));
            if( a != b ) piece[max(a, b)] = min(a, b);
        }
    labelLongList closedPiece(nTri, 0);
    forAll(edgeFacets, eI)
        if( edgeFacets.sizeOfRow(eI) % 2 ) closedPiece[root(piece, edgeFacets(eI, 0))] = -1;
    label nClosed = 0;
    for( label tI = 0; tI < nTri; ++tI )
        if( root(piece, tI) == tI && closedPiece[tI] == 0 ) closedPiece[tI] = ++nClosed;
    if( nClosed < 2 ) return;
    forAll(piece, tI) piece[tI] = root(piece, tI);

    //- the groups that hang together (each thread made its own above), and
    //- for the largest of them the largest box, whose centre is asked
    const LongList<meshOctreeCube*>& leaves = octreeModifier_.leavesAccess();
    labelLongList together(neighbouringGroups_.size());
    forAll(together, gI) together[gI] = gI;
    forAll(neighbouringGroups_, gI)
        forAllRow(neighbouringGroups_, gI, i)
        {
            const label a = root(together, gI), b = root(together, neighbouringGroups_(gI, i));
            if( a != b ) together[max(a, b)] = min(a, b);
        }
    std::map<label, std::pair<label, label> > sets;     // (boxes, the largest)
    forAll(together, gI)
    {
        if( !(groupType_[gI] & meshOctreeCube::INSIDE) ) continue;
        std::pair<label, label>& s = sets.insert(std::make_pair(root(together, gI), std::make_pair(0, -1))).first->second;
        forAllRow(cubesInGroup_, gI, i)
        {
            const label leafI = cubesInGroup_(gI, i);
            ++s.first;
            if( s.second < 0 || leaves[leafI]->level() < leaves[s.second]->level() ) s.second = leafI;
        }
    }
    //- (a pocket of a few boxes is all near the surface, where the cut goes
    //- by the surface; and a limit to the time this takes)
    const label fewest = 8, most = 256;
    std::vector<std::pair<label, label> > asked;        // (-boxes, set)
    for( const auto& s : sets )
        if( s.second.first >= fewest ) asked.push_back(std::make_pair(-s.second.first, s.first));
    std::sort(asked.begin(), asked.end());
    if( label(asked.size()) > most ) asked.resize(most);
    if( asked.empty() ) return;

    const label nAsked = asked.size();
    std::vector<point> at(nAsked);
    for( label q = 0; q < nAsked; ++q ) at[q] = leaves[sets[asked[q].second].second]->centre(octree.rootBox());
    std::vector<scalar> angle(size_t(nAsked)*(nClosed + 1), 0);
    # ifdef USE_OMP
    # pragma omp parallel if( nTri > 1000 )
    # endif
    {
        std::vector<scalar> mine(angle.size(), 0);
        # ifdef USE_OMP
        # pragma omp for schedule(static) nowait
        # endif
        for( label tI = 0; tI < nTri; ++tI )
        {
            const label c = closedPiece[piece[tI]];
            if( c < 1 ) continue;
            const labelledTri& tri = surf[tI];
            for( label q = 0; q < nAsked; ++q )
            {
                const vector a = sp[tri[0]] - at[q], b = sp[tri[1]] - at[q], d = sp[tri[2]] - at[q];
                const scalar la = mag(a), lb = mag(b), ld = mag(d);
                mine[size_t(q)*(nClosed + 1) + c] += 2.0*std::atan2
                (
                    a & (b ^ d),
                    la*lb*ld + (a & b)*ld + (b & d)*la + (d & a)*lb
                );
            }
        }
        # ifdef USE_OMP
        # pragma omp critical(meshOctreeClosedBodies)
        # endif
        for( size_t i = 0; i < mine.size(); ++i ) angle[i] += mine[i];
    }

    std::map<label, bool> solid;
    label nBodies = 0, nBoxes = 0, nPast = 0, nPastBoxes = 0;
    std::map<label, std::vector<label> > alone;         // closed piece: the places that lie in it and in no other
    for( label q = 0; q < nAsked; ++q )
    {
        label depth = 0, last = 0;
        for( label c = 1; c <= nClosed; ++c )
            if( mag(angle[size_t(q)*(nClosed + 1) + c]) > 2.0*M_PI ) { ++depth; last = c; }
        if( depth == 1 ) alone[last].push_back(q);
        if( depth != 2 ) continue;
        solid[asked[q].second] = true;
        ++nBodies;
        nBoxes -= asked[q].first;
    }
    if( alone.size() > 1 )
    {
        // the triangles of those pieces, some of each: which share of the surface lies in each other piece
        const vectorField& normals = surf.facetNormals();
        std::vector<label> rootOf(nClosed + 1, -1), nOf(nClosed + 1, 0), place(nClosed + 1, 0);
        for( label tI = 0; tI < nTri; ++tI )
        {
            const label c = closedPiece[piece[tI]];
            if( c > 0 ) { rootOf[c] = piece[tI]; ++nOf[c]; }
        }
        const std::vector<char> kindOf = patchKinds(surf, meshDictPtr_ ? *meshDictPtr_ : dictionary());
        std::vector<char> kind(nClosed + 1, 2);
        struct sample { label tri, piece; };
        std::vector<sample> some;
        std::vector<point> points;
        const label enough = 4096;
        scalar size = 0;
        {
            point lo = sp[0], hi = sp[0];
            forAll(sp, i) { lo = Foam::min(lo, sp[i]); hi = Foam::max(hi, sp[i]); }
            size = mag(hi - lo);
        }
        for( label tI = 0; tI < nTri; ++tI )
        {
            const label c = closedPiece[piece[tI]];
            if( c < 1 || !alone.count(c) ) continue;
            const label r = surf[tI].region();
            kind[c] = min(kind[c], r >= 0 && r < label(kindOf.size()) ? kindOf[r] : char(0));
            if( place[c]++ % (nOf[c]/enough + 1) || mag(normals[tI]) < VSMALL ) continue;
            // (on either side of the triangle: one that lies on the other piece's surface is in neither)
            const point x = (sp[surf[tI][0]] + sp[surf[tI][1]] + sp[surf[tI][2]])/3.0;
            const vector d = (1e-5*size/mag(normals[tI]))*normals[tI];
            some.push_back(sample{tI, c});
            points.push_back(x + d);
            points.push_back(x - d);
        }
        const partsAround within(surf, points, threadBudget::requested());
        std::map<std::pair<label, label>, std::pair<scalar, scalar> > area;     // (piece, other): its area inside, outside
        for( size_t i = 0; i < some.size(); ++i )
        {
            const std::vector<label> a = within(label(2*i)), b = within(label(2*i) + 1);
            const scalar m = mag(normals[some[i].tri]);
            for( const auto& other : alone )
            {
                if( other.first == some[i].piece ) continue;
                const bool inA = std::find(a.begin(), a.end(), rootOf[other.first]) != a.end();
                const bool inB = std::find(b.begin(), b.end(), rootOf[other.first]) != b.end();
                if( inA != inB ) continue;
                std::pair<scalar, scalar>& s = area[std::make_pair(some[i].piece, other.first)];
                (inA ? s.first : s.second) += m;
            }
        }
        for( const auto& body : alone )
            for( const auto& round : alone )
            {
                if( body.first == round.first || solid.count(asked[body.second[0]].second) ) continue;
                const auto a = area[std::make_pair(body.first, round.first)], b = area[std::make_pair(round.first, body.first)];
                if( a.first <= 0 || a.second <= 0 ) continue;
                const bool byTypes = kind[body.first] == 2 && kind[round.first] == 1;
                const bool byTypesNot = kind[body.first] == 1 && kind[round.first] == 2;
                if( byTypesNot || (!byTypes && b.first*(a.first + a.second) > 0.5*a.first*(b.first + b.second)) ) continue;
                for( const label q : body.second )
                {
                    solid[asked[q].second] = true;
                    ++nPast;
                    nPastBoxes -= asked[q].first;
                }
            }
    }
    if( solid.empty() ) return;
    forAll(together, gI)
        if( (groupType_[gI] & meshOctreeCube::INSIDE) && solid.count(root(together, gI)) )
            groupType_[gI] = meshOctreeCube::UNKNOWN;
    if( nPast )
        Info << "Inside of closed bodies that stick out through the boundary of the domain, past it: " << nPastBoxes
             << " boxes in " << nPast << " places are no part of the domain" << endl;
    if( nBodies )
        Info << "Inside of closed bodies that touch a boundary of the domain: " << nBoxes
             << " boxes in " << nBodies << " places are no part of the domain" << endl;
}

void meshOctreeInsideOutside::takeInCutOffBoxes()
{
    // The marks above spread from box to box through those clear of the
    // surface. In a passage a few boxes wide the middle ones are clear of it
    // here and there only, with boxes at the wall all round: nothing led to
    // them, and they were left out of the mesh as the inside of a body is.
    // The cells at the wall were there, and had a wall in mid-air on the
    // side of the missing ones (RVAT turbine: the hollow struts, 5.5 mm
    // wide, cells of 0.5 to 2 mm; 350 faces up to 2.5 cells off the
    // surface). So each such group is asked which pieces of the surface it
    // lies in: the same as the domain, and it is part of it.
    const meshOctree& octree = octreeModifier_.octree();
    if( Pstream::parRun() ) return;
    const LongList<meshOctreeCube*>& leaves = octreeModifier_.leavesAccess();
    const triSurf& surf = octree.surface();
    const label nt = threadBudget::requested();

    //- the groups that hang together, and the largest box of each
    labelLongList together(neighbouringGroups_.size());
    forAll(together, gI) together[gI] = gI;
    auto root = [](labelLongList& parent, label x)
    {
        while( parent[x] != x ) { parent[x] = parent[parent[x]]; x = parent[x]; }
        return x;
    };
    forAll(neighbouringGroups_, gI)
        forAllRow(neighbouringGroups_, gI, i)
        {
            const label a = root(together, gI), b = root(together, neighbouringGroups_(gI, i));
            if( a != b ) together[max(a, b)] = min(a, b);
        }
    struct set { label boxes = 0, box = -1; bool inside = false; };
    std::vector<set> sets(together.size());
    forAll(together, gI)
    {
        const std::map<label, direction>::const_iterator type = groupType_.find(gI);
        if( type == groupType_.end() || !(type->second & (meshOctreeCube::INSIDE | meshOctreeCube::UNKNOWN)) ) continue;
        set& s = sets[root(together, gI)];
        if( type->second & meshOctreeCube::INSIDE ) s.inside = true;
        forAllRow(cubesInGroup_, gI, i)
        {
            const label leafI = cubesInGroup_(gI, i);
            ++s.boxes;
            if( s.box < 0 || leaves[leafI]->level() < leaves[s.box]->level() ) s.box = leafI;
        }
    }
    // (the first asked: a box of the domain)
    std::vector<label> asked(1, -1);
    for( label i = 0; i < label(sets.size()); ++i )
    {
        if( !sets[i].boxes ) continue;
        if( !sets[i].inside ) asked.push_back(i);
        else if( asked[0] < 0 || sets[i].boxes > sets[asked[0]].boxes ) asked[0] = i;
    }
    if( asked[0] < 0 || asked.size() < 2 ) return;

    const label nAsked = asked.size();
    std::vector<point> at(nAsked);
    for( label q = 0; q < nAsked; ++q ) at[q] = leaves[sets[asked[q]].box]->centre(octree.rootBox());
    const partsAround within(surf, at, nt);
    const std::vector<label> domain = within(0);
    if( domain.empty() ) return;
    std::vector<char> take(sets.size(), 0);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nt) schedule(dynamic, 64)
    # endif
    for( label q = 1; q < nAsked; ++q ) if( within(q) == domain ) take[asked[q]] = 1;

    label nSets = 0, nBoxes = 0;
    for( size_t i = 0; i < sets.size(); ++i ) if( take[i] ) { ++nSets; nBoxes += sets[i].boxes; }
    if( !nSets ) return;
    forAll(together, gI)
    {
        if( !take[root(together, gI)] ) continue;
        groupType_[gI] = meshOctreeCube::INSIDE;
        forAllRow(cubesInGroup_, gI, i) leaves[cubesInGroup_(gI, i)]->setCubeType(meshOctreeCube::INSIDE);
    }
    Info << "Boxes of the domain that only boxes at the surface lead to: " << nBoxes << " in " << nSets << " places" << endl;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
