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

#include "meshOctreeAddressing.H"
#include "meshOctree.H"
#include "demandDrivenData.H"
#include "helperFunctions.H"

#include <map>

# ifdef USE_OMP
#include <omp.h>
# endif

//#define DEBUGAddressing

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

void meshOctreeAddressing::calcGlobalPointLabels() const
{
    if( !Pstream::parRun() )
        FatalErrorIn("void meshOctreeAddressing::calcGlobalPointLabels() const")
            << "Cannot calculate global labels! Exitting" << exit(FatalError);

    const VRWGraph& nodeLabels = this->nodeLabels();
    const FRWGraph<label, 8>& nodeLeaves = this->nodeLeaves();

    //- allocate containers
    globalPointLabelPtr_ = new labelLongList(nodeLeaves.size(), -1);
    labelLongList& globalPointLabel = *globalPointLabelPtr_;

    globalPointToLocalPtr_ = new Map<label>();
    Map<label>& globalToLocal = *globalPointToLocalPtr_;

    pointProcsPtr_ = new VRWGraph(nodeLeaves.size());
    VRWGraph& pointProcs = *pointProcsPtr_;

    //- find the number of points local to each processor
    //- The point is taken to be local if it belongs to one processor, only,
    //- or to the leaf with the smallest label
    labelList nLocalPoints(Pstream::nProcs(), 0);

    forAll(nodeLeaves, pointI)
    {
        DynList<label> procs;
        procs.append(Pstream::myProcNo());
        FixedList<bool, 8> validLeaf(true);

        for(label nlI=0;nlI<8;++nlI)
        {
            const label leafI = nodeLeaves(pointI, nlI);

            if( leafI < 0 )
            {
                validLeaf[nlI] = false;
                continue;
            }

            for(label i=0;i<nlI;++i)
                if( nodeLeaves(pointI, i) == nodeLeaves(pointI, nlI) )
                {
                    validLeaf[nlI] = false;
                    validLeaf[i] = false;
                }

            procs.appendIfNotIn(octree_.returnLeaf(leafI).procNo());
        }

        label minLeaf(octree_.numberOfLeaves());
        bool found(false);

        for(label nlI=0;nlI<8;++nlI)
        {
            if( !validLeaf[nlI] )
                continue;

            const label leafI = nodeLeaves(pointI, nlI);

            minLeaf = Foam::min(leafI, minLeaf);
            found = true;
        }

        if( found && octree_.returnLeaf(minLeaf).procNo() == Pstream::myProcNo() )
        {
            if( procs.size() > 1 )
                pointProcs.setRow(pointI, procs);

            globalPointLabel[pointI] = -2;
            ++nLocalPoints[Pstream::myProcNo()];
        }
    }

    //- exchange data with other processors
    Pstream::gatherList(nLocalPoints);
    Pstream::scatterList(nLocalPoints);

    //- find the starting point label
    label startPoint(0);
    for(label procI=0;procI<Pstream::myProcNo();++procI)
        startPoint += nLocalPoints[procI];

    //- assign global labels to local points
    forAll(globalPointLabel, pointI)
    {
        if( globalPointLabel[pointI] == -2 )
        {
            globalPointLabel[pointI] = startPoint++;

            if( pointProcs.sizeOfRow(pointI) != 0 )
                globalToLocal.insert(globalPointLabel[pointI], pointI);
        }
    }

    //- distribute the labels to other processors
    //- it is done by sending the global leaf label and the node labels
    //- to processors which contain the leaves as part of buffer layers
    //- it is performed in reduce-like manner
    const labelLongList& globalLeafLabel = this->globalLeafLabel();
    const Map<label>& globalToLocalLeaf = this->globalToLocalLeafAddressing();
    const VRWGraph& leafAtProcs = this->leafAtProcs();
    const labelList& neiProcs = octree_.neiProcs();

    DynList<label> below, above;
    forAll(neiProcs, i)
    {
        if( neiProcs[i] < Pstream::myProcNo() )
        {
            above.append(neiProcs[i]);
        }
        else if( neiProcs[i] > Pstream::myProcNo() )
        {
            below.append(neiProcs[i]);
        }
    }

    VRWGraph procLeaves;
    procLeaves.reverseAddressing(Pstream::nProcs(), leafAtProcs);

    // CFMitch CodeAudit Safety12:
    // Decode the complete variable-length point-label record even when the
    // referenced leaf is not present on this rank.
    //
    // Wire format:
    //
    //   globalLeafLabel,
    //   [ globalPointLabel, nProcs, proc0 ... procN ] x 8
    //
    // The historical missing-leaf path advanced counter by one label only,
    // which desynchronised the parser and could subsequently read beyond
    // receivedLabels.
    const auto applyReceivedPointLabels =
    [&]
    (
        const labelList& receivedLabels,
        const label sourceProc
    )
    {
        label counter(0);

        while( counter < receivedLabels.size() )
        {
            const label recordStart = counter;
            const label glbl = receivedLabels[counter++];

            const bool haveLeaf = globalToLocalLeaf.found(glbl);
            label leafI = -1;

            if( haveLeaf )
            {
                leafI = globalToLocalLeaf[glbl];

                if
                (
                    leafI < 0 ||
                    leafI >= nodeLabels.size() ||
                    nodeLabels.sizeOfRow(leafI) != 8
                )
                {
                    FatalErrorIn
                    (
                        "void meshOctreeAddressing::"
                        "calcGlobalPointLabels() const"
                    )
                        << "Invalid local leaf addressing while decoding "
                        << "point-label payload from processor " << sourceProc
                        << ". globalLeaf=" << glbl
                        << ", localLeaf=" << leafI
                        << ", nodeLabels.size()=" << nodeLabels.size()
                        << ", rowSize="
                        << (
                            leafI >= 0 && leafI < nodeLabels.size()
                          ? nodeLabels.sizeOfRow(leafI)
                          : -1
                        )
                        << abort(FatalError);
                }
            }

            for(label i=0; i<8; ++i)
            {
                if( counter >= receivedLabels.size() )
                {
                    FatalErrorIn
                    (
                        "void meshOctreeAddressing::"
                        "calcGlobalPointLabels() const"
                    )
                        << "Truncated point-label payload from processor "
                        << sourceProc
                        << " while reading global point label."
                        << " recordStart=" << recordStart
                        << ", node=" << i
                        << ", counter=" << counter
                        << ", payloadSize=" << receivedLabels.size()
                        << abort(FatalError);
                }

                const label globalLabel = receivedLabels[counter++];

                if( counter >= receivedLabels.size() )
                {
                    FatalErrorIn
                    (
                        "void meshOctreeAddressing::"
                        "calcGlobalPointLabels() const"
                    )
                        << "Truncated point-label payload from processor "
                        << sourceProc
                        << " while reading processor count."
                        << " recordStart=" << recordStart
                        << ", node=" << i
                        << ", counter=" << counter
                        << ", payloadSize=" << receivedLabels.size()
                        << abort(FatalError);
                }

                const label nProcs = receivedLabels[counter++];

                if
                (
                    nProcs < 0 ||
                    nProcs > Pstream::nProcs() ||
                    nProcs > (receivedLabels.size() - counter)
                )
                {
                    FatalErrorIn
                    (
                        "void meshOctreeAddressing::"
                        "calcGlobalPointLabels() const"
                    )
                        << "Invalid processor count " << nProcs
                        << " in point-label payload from processor "
                        << sourceProc
                        << ". recordStart=" << recordStart
                        << ", node=" << i
                        << ", counter=" << counter
                        << ", payloadSize=" << receivedLabels.size()
                        << ", nProcs=" << Pstream::nProcs()
                        << abort(FatalError);
                }

                label nI = -1;

                if( haveLeaf )
                {
                    nI = nodeLabels(leafI, i);

                    if
                    (
                        nI < 0 ||
                        nI >= globalPointLabel.size()
                    )
                    {
                        FatalErrorIn
                        (
                            "void meshOctreeAddressing::"
                            "calcGlobalPointLabels() const"
                        )
                            << "Invalid local point label " << nI
                            << " while decoding payload from processor "
                            << sourceProc
                            << ". globalLeaf=" << glbl
                            << ", localLeaf=" << leafI
                            << ", node=" << i
                            << ", pointCount=" << globalPointLabel.size()
                            << abort(FatalError);
                    }
                }

                for(label ppI=0; ppI<nProcs; ++ppI)
                {
                    const label procI = receivedLabels[counter++];

                    if( procI < 0 || procI >= Pstream::nProcs() )
                    {
                        FatalErrorIn
                        (
                            "void meshOctreeAddressing::"
                            "calcGlobalPointLabels() const"
                        )
                            << "Invalid processor label " << procI
                            << " in point-label payload from processor "
                            << sourceProc
                            << ". valid range is [0,"
                            << Pstream::nProcs() << ')'
                            << abort(FatalError);
                    }

                    if( haveLeaf )
                        pointProcs.appendIfNotIn(nI, procI);
                }

                // The record still had to be consumed when the leaf was not
                // present locally, but there is nothing to apply on this rank.
                if( !haveLeaf || globalLabel < 0 )
                    continue;

                label& gpl = globalPointLabel[nI];

                if( (gpl != -1) && (gpl != globalLabel) )
                {
                    FatalErrorIn
                    (
                        "void meshOctreeAddressing::"
                        "calcGlobalPointLabels() const"
                    )
                        << "Wrong global label for point " << nI
                        << ". existing=" << gpl
                        << ", received=" << globalLabel
                        << ", sourceProc=" << sourceProc
                        << abort(FatalError);
                }

                gpl = globalLabel;
                globalToLocal.insert(globalLabel, nI);
            }
        }
    };

    //- scatter the data from the processors above to the processors below
    //- receive the data from the processors above
    forAll(above, aboveI)
    {
        //- receive the data
        labelList receivedLabels;
        IPstream fromOtherProc(Pstream::commsTypes::blocking, above[aboveI], false);
        fromOtherProc >> receivedLabels;

        applyReceivedPointLabels(receivedLabels, above[aboveI]);
    }

    //- send the data to the processors below
    forAll(below, belowI)
    {
        const label neiProc = below[belowI];

        labelLongList dts;
        forAllRow(procLeaves, neiProc, i)
        {
            const label leafI = procLeaves(neiProc, i);

            if( nodeLabels.sizeOfRow(leafI) == 0 )
                continue;

            dts.append(globalLeafLabel[leafI]);
            for(label nI=0;nI<8;++nI)
            {
                const label nodeI = nodeLabels(leafI, nI);
                dts.append(globalPointLabel[nodeI]);

                //- add the current processor
                pointProcs.appendIfNotIn(nodeI, Pstream::myProcNo());

                dts.append(pointProcs.sizeOfRow(nodeI));
                forAllRow(pointProcs, nodeI, ppI)
                    dts.append(pointProcs(nodeI, ppI));
            }
        }

        //- send the data
        OPstream toOtherProc(Pstream::commsTypes::blocking, neiProc, dts.byteSize());
        toOtherProc << dts;
    }

    //- gather the data from the processors below to the processors above
    //- receive the data from the processors below
    forAllReverse(below, belowI)
    {
        //- receive the data
        labelList receivedLabels;
        IPstream fromOtherProc(Pstream::commsTypes::blocking, below[belowI], false);
        fromOtherProc >> receivedLabels;

        applyReceivedPointLabels(receivedLabels, below[belowI]);
    }

    //- send the data to the processors below
    forAllReverse(above, aboveI)
    {
        const label neiProc = above[aboveI];

        labelLongList dts;
        forAllRow(procLeaves, neiProc, i)
        {
            const label leafI = procLeaves(neiProc, i);

            if( nodeLabels.sizeOfRow(leafI) == 0 )
                continue;

            dts.append(globalLeafLabel[leafI]);
            for(label nI=0;nI<8;++nI)
            {
                const label nodeI = nodeLabels(leafI, nI);
                dts.append(globalPointLabel[nodeI]);

                //- add the current processor
                pointProcs.appendIfNotIn(nodeI, Pstream::myProcNo());

                dts.append(pointProcs.sizeOfRow(nodeI));
                forAllRow(pointProcs, nodeI, ppI)
                    dts.append(pointProcs(nodeI, ppI));
            }
        }

        //- send the data
        OPstream toOtherProc(Pstream::commsTypes::blocking, neiProc, dts.byteSize());
        toOtherProc << dts;
    }
}

void meshOctreeAddressing::calcGlobalFaceLabels() const
{
    if( !Pstream::parRun() )
        FatalErrorIn("void meshOctreeAddressing::calcGlobalFaceLabels() const")
            << "Cannot calculate global labels! Exitting" << exit(FatalError);

    FatalError << "Not implemented" << exit(FatalError);
}

void meshOctreeAddressing::calcGlobalLeafLabels() const
{
    if( !Pstream::parRun() )
        FatalErrorIn("void meshOctreeAddressing::calcGlobalLeafLabels() const")
            << "Cannot calculate global labels! Exitting" << exit(FatalError);

    //- allocate the memory
    globalLeafLabelPtr_ = new labelLongList(octree_.numberOfLeaves(), -1);
    labelLongList& globalLeafLabel = *globalLeafLabelPtr_;

    globalLeafToLocalPtr_ = new Map<label>();
    Map<label>& globalToLocal = *globalLeafToLocalPtr_;

    leafAtProcsPtr_ = new VRWGraph(octree_.numberOfLeaves());
    VRWGraph& leafAtProcs = *leafAtProcsPtr_;

    //- find the number of leaves local to each processor
    labelList nLeavesAtProc(Pstream::nProcs(), 0);

    label nLeaves(0);

    # ifdef USE_OMP
    # pragma omp parallel for schedule(static) reduction(+:nLeaves)
    # endif
    for(label leafI=0;leafI<octree_.numberOfLeaves();++leafI)
    {
        const meshOctreeCubeBasic& oc = octree_.returnLeaf(leafI);

        if( oc.procNo() == Pstream::myProcNo() )
            ++nLeaves;
    }

    nLeavesAtProc[Pstream::myProcNo()] = nLeaves;

    //- exchange the data with other processors
    Pstream::gatherList(nLeavesAtProc);
    Pstream::scatterList(nLeavesAtProc);

    //- find the starting labels for
    nLeaves = 0;
    for(label procI=0;procI<Pstream::myProcNo();++procI)
        nLeaves += nLeavesAtProc[procI];

    //- set the global labels to local leaves
    labelLongList otherProcLeaves;
    for(label leafI=0;leafI<octree_.numberOfLeaves();++leafI)
    {
        const meshOctreeCubeBasic& oc = octree_.returnLeaf(leafI);

        if( oc.procNo() == Pstream::myProcNo() )
        {
            globalLeafLabel[leafI] = nLeaves++;
        }
        else
        {
            otherProcLeaves.append(leafI);
            leafAtProcs.append(leafI, Pstream::myProcNo());
            leafAtProcs.append(leafI, oc.procNo());
        }
    }

    //- the rest of the code is needed in case an additional layer of
    //- of octree leaves belonging to other processors is added in order to
    //- simplify the procedure for generation of mesh templates

    //- allocate the map for exchanging of data
    std::map<label, LongList<meshOctreeCubeBasic> > exchangeData;
    const labelList& neiProcs = octree_.neiProcs();
    forAll(neiProcs, procI)
    {
        const std::pair<label, LongList<meshOctreeCubeBasic> > pp
        (
            neiProcs[procI],
            LongList<meshOctreeCubeBasic>()
        );

        exchangeData.insert(pp);
    }

    //- Here we have to combine the information from all processors
    //- it is started such that all processors send the leaves to the processor
    //- that contains them locally

    //- fill the map with data
    forAll(otherProcLeaves, i)
    {
        const meshOctreeCubeBasic& oc = octree_.returnLeaf(otherProcLeaves[i]);
        meshOctreeCubeBasic coc(oc);
        coc.setProcNo(Pstream::myProcNo());
        exchangeData[oc.procNo()].append(coc);
    }

    //- exchange the data with other processors
    LongList<meshOctreeCubeBasic> rLeaves;
    help::exchangeMap(exchangeData, rLeaves, Pstream::commsTypes::scheduled);

    //- update the local data
    forAll(rLeaves, i)
    {
        const label cLabel = octree_.findLeafLabelForPosition(rLeaves[i]);

        // CFMitch CodeAudit Safety12:
        // Received leaves are expected to resolve to a locally owned leaf.
        // findLeafLabelForPosition() can return negative sentinels, so never
        // use its result as an array index without validation.
        if( cLabel < 0 || cLabel >= octree_.numberOfLeaves() )
        {
            FatalErrorIn
            (
                "void meshOctreeAddressing::calcGlobalLeafLabels() const"
            )
                << "Received leaf could not be mapped to a valid local leaf."
                << " resolvedLabel=" << cLabel
                << ", numberOfLeaves=" << octree_.numberOfLeaves()
                << ", sourceProc=" << rLeaves[i].procNo()
                << abort(FatalError);
        }

        if( globalLeafLabel[cLabel] < 0 )
        {
            FatalErrorIn
            (
                "void meshOctreeAddressing::calcGlobalLeafLabels() const"
            )
                << "Received leaf resolved to local leaf " << cLabel
                << " without a valid global label."
                << " globalLabel=" << globalLeafLabel[cLabel]
                << abort(FatalError);
        }

        globalToLocal.insert(globalLeafLabel[cLabel], cLabel);
        leafAtProcs.appendIfNotIn(cLabel, Pstream::myProcNo());
        leafAtProcs.appendIfNotIn(cLabel, rLeaves[i].procNo());
    }

    //- now the global leaf labels shall be sent from the processors
    //- that own the leaves to the processors that also contain them
    std::map<label, labelLongList> exchangeLabels;
    std::map<label, LongList<meshOctreeCubeBasic> >::iterator it;
    for(it=exchangeData.begin();it!=exchangeData.end();++it)
    {
        it->second.clear();
        exchangeLabels.insert(std::make_pair(it->first, labelLongList()));
    }

    //- fill in the data
    forAll(leafAtProcs, leafI)
    {
        if( octree_.returnLeaf(leafI).procNo() == Pstream::myProcNo() )
        {
            forAllRow(leafAtProcs, leafI, i)
            {
                const label procI = leafAtProcs(leafI, i);

                if( procI == Pstream::myProcNo() )
                    continue;

                exchangeData[procI].append(octree_.returnLeaf(leafI));
                exchangeLabels[procI].append(globalLeafLabel[leafI]);
            }
        }
    }

    //- exchange the data
    rLeaves.clear();
    help::exchangeMap(exchangeData, rLeaves, Pstream::commsTypes::scheduled);
    labelLongList rLabels;
    help::exchangeMap(exchangeLabels, rLabels, Pstream::commsTypes::scheduled);

    if( rLeaves.size() != rLabels.size() )
        FatalErrorIn("void meshOctreeAddressing::calcGlobalLeafLabels() const")
            << "Invalid list size!" << abort(FatalError);

    //- set the labels to the leaves originating from other processors
    forAll(rLeaves, i)
    {
        const label cLabel = octree_.findLeafLabelForPosition(rLeaves[i]);

        // CFMitch CodeAudit Safety12:
        // Fail closed rather than indexing globalLeafLabel with a negative
        // sentinel returned by findLeafLabelForPosition().
        if( cLabel < 0 || cLabel >= octree_.numberOfLeaves() )
        {
            FatalErrorIn
            (
                "void meshOctreeAddressing::calcGlobalLeafLabels() const"
            )
                << "Global-label response could not be mapped to a valid "
                << "local leaf."
                << " resolvedLabel=" << cLabel
                << ", numberOfLeaves=" << octree_.numberOfLeaves()
                << ", receivedGlobalLabel=" << rLabels[i]
                << abort(FatalError);
        }

        if( rLabels[i] < 0 )
        {
            FatalErrorIn
            (
                "void meshOctreeAddressing::calcGlobalLeafLabels() const"
            )
                << "Invalid received global leaf label " << rLabels[i]
                << " for local leaf " << cLabel
                << abort(FatalError);
        }

        globalLeafLabel[cLabel] = rLabels[i];
        globalToLocal.insert(rLabels[i], cLabel);
    }

    //- update leafAtProcs for all processors
    exchangeLabels.clear();
    forAll(neiProcs, procI)
        exchangeLabels.insert(std::make_pair(neiProcs[procI], labelLongList()));

    forAllConstIter(Map<label>, globalToLocal, iter)
    {
        const label leafI = iter();

        if( octree_.returnLeaf(leafI).procNo() != Pstream::myProcNo() )
            continue;

        forAllRow(leafAtProcs, leafI, i)
        {
            const label procI = leafAtProcs(leafI, i);

            if( procI == Pstream::myProcNo() )
                continue;

            labelLongList& dts = exchangeLabels[procI];
            dts.append(iter.key());

            dts.append(leafAtProcs.sizeOfRow(leafI));
            forAllRow(leafAtProcs, leafI, j)
                dts.append(leafAtProcs(leafI, j));
        }
    }

    //- exchange the data
    rLabels.clear();
    help::exchangeMap(exchangeLabels, rLabels, Pstream::commsTypes::scheduled);

    //- update the local data
    label counter(0);
    while( counter < rLabels.size() )
    {
        const label gLabel = rLabels[counter++];

        if( !globalToLocal.found(gLabel) )
            FatalErrorIn
            (
                "void meshOctreeAddressing::calcGlobalLeafLabels() const"
            )
                << "Cannot find global label " << gLabel
                << abort(FatalError);

        const label leafI = globalToLocal[gLabel];

        if( counter >= rLabels.size() )
        {
            FatalErrorIn
            (
                "void meshOctreeAddressing::calcGlobalLeafLabels() const"
            )
                << "Truncated leafAtProcs payload after global leaf label "
                << gLabel
                << ". payloadSize=" << rLabels.size()
                << abort(FatalError);
        }

        const label numberOfProcs = rLabels[counter++];

        if
        (
            numberOfProcs < 0 ||
            numberOfProcs > Pstream::nProcs() ||
            numberOfProcs > (rLabels.size() - counter)
        )
        {
            FatalErrorIn
            (
                "void meshOctreeAddressing::calcGlobalLeafLabels() const"
            )
                << "Invalid processor count " << numberOfProcs
                << " for global leaf " << gLabel
                << ". remainingPayload=" << (rLabels.size() - counter)
                << ", nProcs=" << Pstream::nProcs()
                << abort(FatalError);
        }

        for(label i=0; i<numberOfProcs; ++i)
        {
            const label procI = rLabels[counter++];

            if( procI < 0 || procI >= Pstream::nProcs() )
            {
                FatalErrorIn
                (
                    "void meshOctreeAddressing::calcGlobalLeafLabels() const"
                )
                    << "Invalid processor label " << procI
                    << " for global leaf " << gLabel
                    << ". valid range is [0," << Pstream::nProcs() << ')'
                    << abort(FatalError);
            }

            leafAtProcs.append(leafI, procI);
        }
    }

    # ifdef DEBUGAddressing
    returnReduce(1, sumOp<label>());
    const List<direction>& boxType = this->boxType();
    const VRWGraph& nodeLabels = this->nodeLabels();
    for(label i=0;i<Pstream::nProcs();++i)
    {
        if( i == Pstream::myProcNo() )
        {
            forAll(globalLeafLabel, leafI)
            {
                Pout << "Leaf " << leafI << "of type " << label(boxType[leafI])
                    << " has global label " << globalLeafLabel[leafI]
                    << " and coordinates " << octree_.returnLeaf(leafI)
                    << " and located at procs " << leafAtProcs[leafI]
                    << " node labels " << nodeLabels[leafI] << endl;

                if( octree_.returnLeaf(leafI).procNo() == Pstream::myProcNo() )
                    continue;
                if( globalToLocal[globalLeafLabel[leafI]] != leafI )
                    FatalError << "Crap!!" << abort(FatalError);
            }
        }

        returnReduce(1, sumOp<label>());
    }

    //- check if the leaf at procs is ok
    exchangeData.clear();
    for(label i=0;i<Pstream::nProcs();++i)
    {
        if( i == Pstream::myProcNo() )
            continue;

        exchangeData[i];
    }

    for(label leafI=0;leafI<octree_.numberOfLeaves();++leafI)
        for(label i=0;i<Pstream::nProcs();++i)
        {
            if( i == Pstream::myProcNo() )
                continue;

            exchangeData[i].append(octree_.returnLeaf(leafI));
        }

    std::map<label, List<meshOctreeCubeBasic> > rMap;
    help::exchangeMap(exchangeData, rMap);

    for(std::map<label, List<meshOctreeCubeBasic> >::const_iterator it=rMap.begin();it!=rMap.end();++it)
    {
        const List<meshOctreeCubeBasic>& data = it->second;

        forAll(data, i)
        {
            const label leafI = octree_.findLeafLabelForPosition(data[i]);

            if( leafI < 0 )
                continue;

            if( !leafAtProcs.contains(leafI, it->first) )
                FatalError << "Problem!!" << leafI
                    << " does not contain processor " << it->first
                    << " contains procs " << leafAtProcs[leafI]
                    << abort(FatalError);
        }
    }

    returnReduce(1, sumOp<label>());
    # endif
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
