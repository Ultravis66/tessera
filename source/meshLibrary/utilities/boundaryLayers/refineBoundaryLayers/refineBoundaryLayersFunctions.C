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
#include "threadBudget.H"
#include "diagnosticLog.H"
#include "refineBoundaryLayers.H"
#include "layerCellRows.H"
#include "boundaryLayerConstraintPlanner.H"
#include "meshSurfaceEngine.H"
#include "helperFunctions.H"
#include "parallelLists.H"
#include "polyMeshGenAddressing.H"
#include "polyMeshGen2DEngine.H"
#include "VRWGraphList.H"
#include "meshSurfacePartitioner.H"
#include "detectBoundaryLayers.H"

#include "labelledPair.H"
#include "labelledScalar.H"

#include <vector>

# ifdef USE_OMP
#include <omp.h>
#include <map>
#include <utility>
# endif

//#define DEBUGLayer

# ifdef DEBUGLayer
#include "OFstream.H"
# endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

bool refineBoundaryLayers::analyseLayers()
{
    scopeTimer timer_("refineBoundaryLayers::analyseLayers");

    const meshSurfaceEngine& mse = surfaceEngine();
    const faceList::subList& bFaces = mse.boundaryFaces();
    const labelList& facePatch = mse.boundaryFacePatches();

    meshSurfacePartitioner mPart(mse);
    //- Partial-patch BL policy:
    //- use the existing effective requested layer count as the scope.
    //- requestedLayers > 1  => partial detected layer is allowed
    //- requestedLayers <= 1 => preserve legacy all-or-nothing behaviour
    const PtrList<boundaryPatch>& partialBoundaries = mesh_.boundaries();
    boolList allowPartialLayerPatch(partialBoundaries.size(), false);

    forAll(partialBoundaries, patchI)
    {
        label requestedLayers = globalNumLayers_;
        const word pName = partialBoundaries[patchI].patchName();

        std::map<word, label>::const_iterator it =
            numLayersForPatch_.find(pName);

        if( it != numLayersForPatch_.end() )
            requestedLayers = it->second;

        allowPartialLayerPatch[patchI] = (requestedLayers > 1);

        if( allowPartialLayerPatch[patchI] )
        {
            DiagInfo << "BLPARTIALPATCH eligible patch " << pName
                 << " requestedLayers=" << requestedLayers << endl;
        }
    }

    detectBoundaryLayers dbl
    (
        mPart,
        is2DMesh_,
        allowPartialLayerPatch
    );

    const label nGroups = dbl.nDistinctLayers();
    const labelList& faceInLayer = dbl.faceInLayer();

    //- get the hair edges
    splitEdges_ = dbl.hairEdges();

    //- Transaction diagnostic: distinguish "no layers detected" from
    //- "layers detected but hair-edge generation failed".  This runs for
    //- both the ordinary pass and a restored pass-2 mesh.
    label nDetectedLayerFaces = 0;
    forAll(faceInLayer, bfI)
        if( faceInLayer[bfI] >= 0 )
            ++nDetectedLayerFaces;

    Info << "BLANALYSE"
         << " meshPoints=" << mesh_.points().size()
         << " meshFaces=" << mesh_.faces().size()
         << " meshCells=" << mesh_.cells().size()
         << " boundaryFaces=" << bFaces.size()
         << " nGroups=" << nGroups
         << " layerFaces=" << nDetectedLayerFaces
         << " hairEdges=" << splitEdges_.size()
         << endl;

    //- Zero hair edges cannot support refineBoundaryLayers.  Previously
    //- the validation loop below could vacuously succeed when every
    //- faceInLayer entry was negative, allowing generateNewFaces() to run
    //- against empty split-edge metadata.
    //
    //- Do NOT mark refinementValid_ false here: "nothing detected to refine"
    //- and "metadata became structurally inconsistent" are different states.
    //- The caller separately checks refinementCompleted(), which remains
    //- false because done_ is set only after generateNewCells() completes.
    if( splitEdges_.size() == 0 )
    {
        Info << "BLANALYSE_NO_HAIR_EDGES"
             << " nGroups=" << nGroups
             << " layerFaces=" << nDetectedLayerFaces
             << " boundaryFaces=" << bFaces.size()
             << " -- refinement cannot execute"
             << endl;
        return false;
    }

    # ifdef DEBUGLayer
    OFstream file("hairEdges.vtk");

    //- write the header
    file << "# vtk DataFile Version 3.0\n";
    file << "vtk output\n";
    file << "ASCII\n";
    file << "DATASET POLYDATA\n";

    //- write points
    file << "POINTS " << 2*splitEdges_.size() << " float\n";
    forAll(splitEdges_, seI)
    {
        const point& p = mse.mesh().points()[splitEdges_[seI].start()];

        file << p.x() << ' ' << p.y() << ' ' << p.z() << nl;

        const point op = mse.mesh().points()[splitEdges_[seI].end()];

        file << op.x() << ' ' << op.y() << ' ' << op.z() << nl;
    }

    //- write lines
    file << "\nLINES " << splitEdges_.size()
         << " " << 3*splitEdges_.size() << nl;
    forAll(splitEdges_, eI)
    {
        file << 2 << " " << 2*eI << " " << (2*eI+1) << nl;
    }

    file << "\n";
    # endif

    //- create point to split edges addressing
    splitEdgesAtPoint_.reverseAddressing(splitEdges_);

    //- check if the layer is valid
    bool validLayer(true);
    # ifdef USE_OMP
    //- validLayer is shared logically, but each worker must operate on
    //- a private reduction copy.  Unsynchronised writes of false from
    //- multiple threads constitute a C++ data race.
    # pragma omp parallel for schedule(dynamic, 40) reduction(&&:validLayer)
    # endif
    forAll(faceInLayer, bfI)
    {
        if( faceInLayer[bfI] < 0 )
            continue;

        const face& bf = bFaces[bfI];

        forAll(bf, pI)
            if( splitEdgesAtPoint_.sizeOfRow(bf[pI]) == 0 )
                validLayer = false;
    }

    # ifdef DEBUGLayer
    Info << "Number of independent layers in the mesh is " << nGroups << endl;
    Info << "Is valid layer " << validLayer << endl;
    # endif

    const PtrList<boundaryPatch>& boundaries = mesh_.boundaries();

    //- create patch name to index addressing
    std::map<word, label> patchNameToIndex;
    forAll(boundaries, patchI)
        patchNameToIndex[boundaries[patchI].patchName()] = patchI;

    //- check layer labels over a patch
    layerAtPatch_.setSize(boundaries.size());
    forAll(layerAtPatch_, i)
        layerAtPatch_[i].clear();
    List<DynList<label> > groupsAtPatch(boundaries.size());
    forAll(faceInLayer, bfI)
        groupsAtPatch[facePatch[bfI]].appendIfNotIn(faceInLayer[bfI]);

    //- set the information which patches have an extruded layer
    forAll(groupsAtPatch, patchI)
    {
        const DynList<label>& layers = groupsAtPatch[patchI];

        forAll(layers, i)
        {
            if( layers[i] < 0 )
            {
                if
                (
                    patchI >= 0 &&
                    patchI < label(allowPartialLayerPatch.size()) &&
                    allowPartialLayerPatch[patchI]
                )
                {
                    //- Keep the valid detected portion of an explicitly
                    //- requested BL patch. The local unsupported faces
                    //- remain faceInLayer < 0 and are protected below.
                    continue;
                }

                //- Legacy all-or-nothing behaviour for non-BL patches.
                layerAtPatch_[patchI].clear();
                break;
            }
            else
            {
                layerAtPatch_[patchI].append(layers[i]);
            }
        }
    }

    # ifdef DEBUGLayer
    Info << "Layer at patch " << layerAtPatch_ << endl;
    # endif

    //- set the information which patches are a single boundary layer face
    patchesInLayer_.setSize(nGroups);
    forAll(layerAtPatch_, patchI)
    {
        const DynList<label>& layers = layerAtPatch_[patchI];

        forAll(layers, i)
            patchesInLayer_[layers[i]].append
            (
                boundaries[patchI].patchName()
            );
    }

    # ifdef DEBUGLayer
    Info << "Patches in layer " << patchesInLayer_ << endl;
    # endif

    //- set the number of boundary layers for each patch
    labelList nLayersAtPatch(layerAtPatch_.size(), -1);
    boolList protectedValue(layerAtPatch_.size(), false);

    forAll(patchesInLayer_, layerI)
    {
        const DynList<word>& layerPatches = patchesInLayer_[layerI];

        label maxNumLayers(1);
        bool hasLocalValue(false);

        //- find the maximum requested number of layers over the layer
        forAll(layerPatches, lpI)
        {
            const word pName = layerPatches[lpI];

            std::map<word, label>::const_iterator it =
                numLayersForPatch_.find(pName);

            if( it != numLayersForPatch_.end() )
            {
                const label ptchI = patchNameToIndex[pName];

                // CFMitch/shared-modern hard no-BL invariant:
                //
                // setNumberOfLayersForPatch() documents nLayers < 2
                // as disabling boundary layers on the patch.  The original
                // cfMesh layer-group logic allowed such a patch to inherit
                // maxNumLayers from another patch in the same detected
                // layer group, which could silently turn an explicit
                // nLayers=0 surface into a full BL-generating surface.
                //
                // Internally one layer means "retain the unsplit parent",
                // therefore normalize every explicit nLayers < 2 request
                // to one and protect it from group maximum propagation.
                //
                // This is shared by legacyEnhanced and constraintPlanner.
                if( it->second < 2 )
                {
                    nLayersAtPatch[ptchI] = 1;
                    protectedValue[ptchI] = true;
                    hasLocalValue = true;
                }
                //- check if the layer is interrupted at this patch
                else if
                (
                    discontinuousLayersForPatch_.find(pName) !=
                    discontinuousLayersForPatch_.end()
                )
                {
                    //- set the number of layers and lock this location
                    nLayersAtPatch[ptchI] = it->second;
                    protectedValue[ptchI] = true;
                    hasLocalValue = true;
                }
                else
                {
                    //- take the maximum number of layers
                    maxNumLayers = Foam::max(maxNumLayers, it->second);
                    hasLocalValue = true;
                }
            }
        }

        //- apply the global value if no local values exist
        if( !hasLocalValue )
            maxNumLayers = globalNumLayers_;

        //- apply the maximum number of ayer of all unprotected patches
        forAll(layerPatches, lpI)
        {
            const label ptchI = patchNameToIndex[layerPatches[lpI]];

            if( !protectedValue[ptchI] )
                nLayersAtPatch[ptchI] = maxNumLayers;
        }
    }

    if( is2DMesh_ )
    {
        polyMeshGen2DEngine mesh2DEngine(mesh_);
        const boolList& zMinPoint = mesh2DEngine.zMinPoints();
        const boolList& zMaxPoint = mesh2DEngine.zMaxPoints();

        const faceList::subList& bFaces = mse.boundaryFaces();

        boolList allZMax(mesh_.boundaries().size(), true);
        boolList allZMin(mesh_.boundaries().size(), true);

        //- Intentionally serial.
        //-
        //- allZMin/allZMax are patch-indexed while this loop is
        //- boundary-face-indexed.  Multiple faces from one patch may
        //- therefore update the same bool entry.  The old OpenMP loop
        //- performed unsynchronised shared writes and was a data race.
        //- This inexpensive 2-D classification pass is safer serially.
        forAll(bFaces, bfI)
        {
            const face& bf = bFaces[bfI];

            forAll(bf, pI)
            {
                if( !zMinPoint[bf[pI]] )
                    allZMin[facePatch[bfI]] = false;
                if( !zMaxPoint[bf[pI]] )
                    allZMax[facePatch[bfI]] = false;
            }
        }

        //- mark empty patches as already used
        forAll(allZMin, patchI)
        {
            if( allZMin[patchI] ^ allZMax[patchI] )
            {
                nLayersAtPatch[patchI] = -1;
                layerAtPatch_[patchI].clear();
            }
        }
    }

    //- perform reduction over all processors
    // (element-wise; OpenFOAM 14 has no max() for lists, so no maxOp<labelList>)
    Pstream::listCombineGather(nLayersAtPatch, maxEqOp<label>());
    Pstream::listCombineScatter(nLayersAtPatch);

    // CFMitch/shared-modern hard no-BL audit.
    // An explicitly disabled patch must resolve to <= 1 and may never
    // inherit an active layer count from its detected layer group.
    {
        label nHardNoBLPatches = 0;
        label nHardNoBLSafe = 0;
        label nHardNoBLViolations = 0;

        forAll(nLayersAtPatch, patchI)
        {
            const word& pName = boundaries[patchI].patchName();

            const std::map<word, label>::const_iterator it =
                numLayersForPatch_.find(pName);

            if
            (
                it == numLayersForPatch_.end()
             || it->second >= 2
            )
                continue;

            ++nHardNoBLPatches;

            if( nLayersAtPatch[patchI] <= 1 )
                ++nHardNoBLSafe;
            else
                ++nHardNoBLViolations;
        }

        Info
            << "BL_HARD_NOBL_AUDIT"
            << " requestedPatches=" << nHardNoBLPatches
            << " safe=" << nHardNoBLSafe
            << " violations=" << nHardNoBLViolations
            << endl;
    }

    # ifdef DEBUGLayer
    Pout << "nLayersAtPatch " << nLayersAtPatch << endl;
    # endif

    //- set the number of boundary layers which shall be generated above
    //- each boundary face
    nLayersAtBndFace_.setSize(facePatch.size());
    nLayersAtBndFace_ = globalNumLayers_;

    # ifdef USE_OMP
    # pragma omp parallel for schedule(dynamic, 50)
    # endif
    forAll(nLayersAtBndFace_, bfI)
    {
        const label patchI = facePatch[bfI];

        //- A locally unsupported detected-layer face must never be sent
        //- into boundary-layer refinement. This is the critical guard
        //- which lets the rest of a configured BL patch refine safely.
        if( faceInLayer[bfI] < 0 )
        {
            nLayersAtBndFace_[bfI] = 1;
            continue;
        }

        if( nLayersAtPatch[patchI] < 0 )
        {
            nLayersAtBndFace_[bfI] = 1;
        }
        else
        {
            nLayersAtBndFace_[bfI] = nLayersAtPatch[patchI];

            if( specialMode_ )
            {
                ++nLayersAtBndFace_[bfI];
            }
        }
    }

    // BL/BL junction ramp: faces touching sharp junction points get
    // reduced layer count to prevent degenerate cells at blade/hub/shroud.
    // Ring 0 (junction face)    -> 1 layer
    // Ring 1 (neighbor face)    -> max 2 layers
    // Ring 2+ resumes full nLayers
    //
    // Experimental baseline synchronization:
    // the installed test library used for the 15-layer contact-smoother
    // A/B has this historical BL/BL layer-count ramp disabled.  Keep the
    // source behavior identical while testing the contact sweep transaction.
    const bool enableBlblJunctionLayerCountRamp = false;

    if( !enableBlblJunctionLayerCountRamp )
        Info << "BL/BL junction ramp: DISABLED A/B" << endl;

    if
    (
        enableBlblJunctionLayerCountRamp
     && blblJunctionPoints_.size() > 0
    )
    {
        const meshSurfaceEngine& mseLoc = surfaceEngine();
        const VRWGraph& ptFaces = mseLoc.pointFaces();

        // Build mesh-point to boundary-point map
        labelList meshToBnd(mesh_.points().size(), -1);
        const labelList& bPts = mseLoc.boundaryPoints();
        forAll(bPts, bpI)
            meshToBnd[bPts[bpI]] = bpI;

        // Ring 0: faces directly touching junction points -> 1 layer
        // Only reduce faces that already have more than 1 layer
        boolList ring0face(nLayersAtBndFace_.size(), false);
        forAllConstIter(labelHashSet, blblJunctionPoints_, it)
        {
            const label bpI = it.key();
            if( bpI < 0 || bpI >= label(ptFaces.size()) ) continue;
            // Skip finite ramp seeds -- not hard junction caps
            if( rampSeedPoints_.size() > bpI && rampSeedPoints_[bpI] ) continue;
            forAllRow(ptFaces, bpI, pfI)
            {
                const label bfI = ptFaces(bpI, pfI);
                if( bfI < 0 || bfI >= label(nLayersAtBndFace_.size()) ) continue;
                // Virtual topology takes priority -- skip VT-handled faces
                if( bfI < label(vtFaceRing_.size()) && vtFaceRing_[bfI] >= 0 ) continue;
                if( nLayersAtBndFace_[bfI] > 1 )
                {
                    ring0face[bfI] = true;
                    nLayersAtBndFace_[bfI] = 1;
                }
            }
        }

        // Ring 1: faces sharing a point with ring0 faces -> max 2 layers
        // Only reduce faces that already have more than 2 layers
        const faceList::subList& bFacesLoc = mseLoc.boundaryFaces();
        boolList ring1face(nLayersAtBndFace_.size(), false);
        forAll(nLayersAtBndFace_, bfI)
        {
            if( !ring0face[bfI] ) continue;
            const face& f = bFacesLoc[bfI];
            forAll(f, pI)
            {
                const label meshPtI = f[pI];
                if( meshPtI < 0 || meshPtI >= label(meshToBnd.size()) ) continue;
                const label bpI = meshToBnd[meshPtI];
                if( bpI < 0 || bpI >= label(ptFaces.size()) ) continue;
                forAllRow(ptFaces, bpI, pfI)
                {
                    const label nbfI = ptFaces(bpI, pfI);
                    if( nbfI < 0 || nbfI >= label(nLayersAtBndFace_.size()) ) continue;
                    if( ring0face[nbfI] ) continue;
                    // Virtual topology takes priority -- skip VT-handled faces
                    if( nbfI < label(vtFaceRing_.size()) && vtFaceRing_[nbfI] >= 0 ) continue;
                    if( nLayersAtBndFace_[nbfI] > 2 )
                    {
                        ring1face[nbfI] = true;
                        nLayersAtBndFace_[nbfI] = 2;
                    }
                }
            }
        }

        label nRing0 = 0, nRing1 = 0;
        forAll(nLayersAtBndFace_, bfI)
        {
            if( ring0face[bfI] ) ++nRing0;
            else if( ring1face[bfI] ) ++nRing1;
        }
        Info << "BL/BL junction ramp: ring0=" << nRing0
             << " faces forced to 1 layer, ring1=" << nRing1
             << " faces capped at 2 layers" << endl;
    }

    // ============================================================
    // CFMITCH V8A NEUTRAL SEAM LAYER BACKOFF
    //
    // Preserve the macro hair and first-layer thickness.
    //
    // Only reduce the requested OUTER layer count on active BL
    // boundary faces touching a stable BL/neutral seam point.
    //
    // No coordinates are changed.
    // No h1 values are changed.
    // No faces or cells are deleted.
    // No neutral/no-BL face is reactivated.
    //
    // The resulting caps enter the existing canonical
    // forcedMaxLayersAtFace_ -> constraintPlanner path.
    // ============================================================

    if( !neutralSeamBackoffMeshPoints_.empty() )
    {
        if( neutralSeamBackoffMaxLayers_ < 1 )
        {
            FatalErrorIn
            (
                "refineBoundaryLayers::analyseLayers()"
            )
                << "CFMITCH V8A neutral seam max layers must be >= 1"
                << exit(FatalError);
        }


        const meshSurfaceEngine& seamMse =
            surfaceEngine();

        const labelList& seamBoundaryPoints =
            seamMse.boundaryPoints();

        const VRWGraph& seamPointFaces =
            seamMse.pointFaces();


        // global mesh-point label -> CURRENT boundary-point index
        labelList seamMeshToBp
        (
            mesh_.points().size(),
            -1
        );

        forAll(seamBoundaryPoints, bpI)
        {
            const label meshPtI =
                seamBoundaryPoints[bpI];

            if
            (
                meshPtI >= 0
             && meshPtI < label(seamMeshToBp.size())
            )
            {
                seamMeshToBp[meshPtI] =
                    bpI;
            }
        }


        labelHashSet seamSeedFaces;

        label nMappedPoints = 0;
        label nMissingPoints = 0;
        label nInactiveFaces = 0;
        label nOutOfRangeFaces = 0;


        forAllConstIter
        (
            labelHashSet,
            neutralSeamBackoffMeshPoints_,
            seamIt
        )
        {
            const label meshPtI =
                seamIt.key();


            if
            (
                meshPtI < 0
             || meshPtI >= label(seamMeshToBp.size())
            )
            {
                ++nMissingPoints;
                continue;
            }


            const label bpI =
                seamMeshToBp[meshPtI];


            if
            (
                bpI < 0
             || bpI >= label(seamPointFaces.size())
            )
            {
                ++nMissingPoints;
                continue;
            }


            ++nMappedPoints;


            forAllRow(seamPointFaces, bpI, pfI)
            {
                const label bfI =
                    seamPointFaces(bpI, pfI);


                if
                (
                    bfI < 0
                 || bfI >= label(nLayersAtBndFace_.size())
                )
                {
                    ++nOutOfRangeFaces;
                    continue;
                }


                // Only ACTIVE BL faces participate.
                //
                // Neutral/termination/no-BL faces are already at one
                // layer and must remain untouched.
                if( nLayersAtBndFace_[bfI] <= 1 )
                {
                    ++nInactiveFaces;
                    continue;
                }


                seamSeedFaces.insert(bfI);
            }
        }


        label nInserted = 0;
        label nLoweredExisting = 0;
        label nKeptStricter = 0;


        forAllConstIter
        (
            labelHashSet,
            seamSeedFaces,
            faceIt
        )
        {
            const label bfI =
                faceIt.key();


            if( forcedMaxLayersAtFace_.found(bfI) )
            {
                const label oldCap =
                    forcedMaxLayersAtFace_[bfI];


                if
                (
                    neutralSeamBackoffMaxLayers_
                  < oldCap
                )
                {
                    forcedMaxLayersAtFace_[bfI] =
                        neutralSeamBackoffMaxLayers_;

                    ++nLoweredExisting;
                }
                else
                {
                    // Another subsystem already requested an equal
                    // or stricter cap. Preserve the stricter policy.
                    ++nKeptStricter;
                }
            }
            else
            {
                forcedMaxLayersAtFace_.insert
                (
                    bfI,
                    neutralSeamBackoffMaxLayers_
                );

                ++nInserted;
            }
        }


        Info
            << "CFMITCH V8A NEUTRAL_SEAM_BACKOFF:"
            << " seamPoints="
            << neutralSeamBackoffMeshPoints_.size()
            << " mappedPoints="
            << nMappedPoints
            << " missingPoints="
            << nMissingPoints
            << " seedFaces="
            << seamSeedFaces.size()
            << " inactiveFaces="
            << nInactiveFaces
            << " outOfRangeFaces="
            << nOutOfRangeFaces
            << " cap="
            << neutralSeamBackoffMaxLayers_
            << " inserted="
            << nInserted
            << " loweredExisting="
            << nLoweredExisting
            << " keptStricter="
            << nKeptStricter
            << " forcedFaceTotal="
            << forcedMaxLayersAtFace_.size()
            << endl;
    }


    // Provenance/junction BL retraction: cap selected boundary faces to
    // a maximum layer count. Generalizes the old binary
    // forceSingleLayerFaces_ logic into a tapered ring cap.
    // Applied after all global/patch layer-count logic so it always wins.
    actuallyCappedFaces_.clear();
    actuallyCappedProviderPlansAtFace_.clear();

    if( forcedMaxLayersAtFace_.size() )
    {
        label nCapped = 0;
        label nAlreadyAtOrBelow = 0;
        label nOutOfRange = 0;
        label nInvalidCap = 0;
        label nCappedNoProvider = 0;

        forAllConstIter(Map<label>, forcedMaxLayersAtFace_, it)
        {
            const label bfI = it.key();
            const label maxLayers = it();

            if( bfI < 0 || bfI >= label(nLayersAtBndFace_.size()) )
            {
                ++nOutOfRange;
                continue;
            }

            if( maxLayers < 0 )
            {
                ++nInvalidCap;
                continue;
            }

            if( nLayersAtBndFace_[bfI] > maxLayers )
            {
                nLayersAtBndFace_[bfI] = maxLayers;
                ++nCapped;

                actuallyCappedFaces_.insert(bfI);

                if( forcedMaxLayerProviderPlansAtFace_.found(bfI) )
                {
                    actuallyCappedProviderPlansAtFace_.insert
                    (
                        bfI,
                        forcedMaxLayerProviderPlansAtFace_[bfI]
                    );
                }
                else
                {
                    ++nCappedNoProvider;
                }
            }
            else
            {
                ++nAlreadyAtOrBelow;
            }
        }

        Info << "refineBoundaryLayers: forced max-layer caps applied: "
             << "capped=" << nCapped
             << " alreadyAtOrBelow=" << nAlreadyAtOrBelow
             << " outOfRange=" << nOutOfRange
             << " invalidCap=" << nInvalidCap
             << " requested=" << forcedMaxLayersAtFace_.size()
             << " effectiveFaces=" << actuallyCappedFaces_.size()
             << " providerFaces="
             << actuallyCappedProviderPlansAtFace_.size()
             << " cappedNoProvider=" << nCappedNoProvider
             << endl;
    }

    # ifdef DEBUGLayer
    forAll(nLayersAtBndFace_, bfI)
    Pout << "Boundary face " << bfI << " in patch "
        << facePatch[bfI] << " num layers " << nLayersAtBndFace_[bfI] << endl;
    //::exit(1);
    # endif

    return validLayer;
}

label refineBoundaryLayers::keepWholeWhereChildrenTurn()
{
    const meshSurfaceEngine& mse = surfaceEngine();
    const faceList::subList& bFaces = mse.boundaryFaces();
    const labelList& faceOwner = mse.faceOwners();
    const pointFieldPMG& points = mesh_.points();
    const cellListPMG& cells = mesh_.cells();
    const faceListPMG& faces = mesh_.faces();

    // the pyramids from the mean point of a slab (base polygon lo, top
    // polygon hi) to its base, its top and its sides
    auto pyramids = []
    (
        const DynList<point>& lo,
        const DynList<point>& hi,
        DynList<scalar>& pyr
    )
    {
        const label m = lo.size();
        point c(vector::zero);
        forAll(lo, i)
            c += lo[i] + hi[i];
        c /= scalar(2*m);
        pyr.clear();
        for(label side=0;side<2;++side)
        {
            const DynList<point>& f = side == 0 ? lo : hi;
            point fc(vector::zero);
            forAll(f, i)
                fc += f[i];
            fc /= scalar(m);
            scalar v = 0;
            forAll(f, i)
                v += ((f[i] - fc) ^ (f[(i+1)%m] - fc)) & (fc - c);
            pyr.append(side == 0 ? v : -v);
        }
        for(label i=0;i<m;++i)
        {
            const label j = (i+1)%m;
            const point q[4] = {lo[j], lo[i], hi[i], hi[j]};
            const point fc = 0.25*(q[0] + q[1] + q[2] + q[3]);
            scalar v = 0;
            for(label k=0;k<4;++k)
                v += ((q[k] - fc) ^ (q[(k+1)%4] - fc)) & (fc - c);
            pyr.append(v);
        }
    };

    const label start = mesh_.nInternalFaces();
    Map<label> caps;
    label nTurned = 0;
    forAll(bFaces, bfI)
    {
        if( bfI >= nLayersAtBndFace_.size() || nLayersAtBndFace_[bfI] < 2 )
            continue;
        const face& f = bFaces[bfI];
        const cell& c = cells[faceOwner[bfI]];

        // the split edge of this cell at every corner of the face
        DynList<label> se;
        forAll(f, i)
        {
            label found = -1;
            forAllRow(splitEdgesAtPoint_, f[i], k)
            {
                const label seI = splitEdgesAtPoint_(f[i], k);
                const edge& e = splitEdges_[seI];
                if( e.start() != f[i] )
                    continue;
                forAll(c, cfI)
                    if( faces[c[cfI]].which(e.end()) >= 0 )
                    {
                        found = seI;
                        break;
                    }
                if( found >= 0 )
                    break;
            }
            se.append(found);
        }
        // (a corner beside a column with more layers has more points than this one has layers: those over its last
        // cell lie on the sides of that)
        label nHere = nLayersAtBndFace_[bfI], nLeast = labelMax, nMost = 0;
        forAll(se, i)
        {
            const label n = se[i] < 0 ? 0 : newVerticesForSplitEdge_.sizeOfRow(se[i]) - 1;
            nLeast = Foam::min(nLeast, n);
            nMost = Foam::max(nMost, n);
        }
        if( nLeast == nMost )
            nHere = nMost;
        if( nHere < 2 || nLeast < nHere )
            continue;
        if( nLeast != nMost )
        {
            // (a cell with layers on two of its faces is cut both ways: what comes of it are not these columns)
            label nLayered = 0;
            forAll(c, cfI)
                nLayered += c[cfI] >= start && c[cfI] - start < nLayersAtBndFace_.size() && nLayersAtBndFace_[c[cfI] - start] > 1;
            if( nLayered > 1 )
                continue;
        }
        const auto atLevel = [&](const label i, const label k) -> const point&
        {
            return points[newVerticesForSplitEdge_(se[i], k < nHere ? k : newVerticesForSplitEdge_.sizeOfRow(se[i]) - 1)];
        };

        DynList<point> lo, hi;
        DynList<scalar> whole, part;
        forAll(se, i)
        {
            lo.append(atLevel(i, 0));
            hi.append(atLevel(i, nHere));
        }
        pyramids(lo, hi, whole);
        scalar sum = 0;
        forAll(whole, i)
            sum += whole[i];
        if( mag(sum) < VSMALL )
            continue;
        const scalar sign = sum > 0 ? 1.0 : -1.0;
        bool sound = true;
        forAll(whole, i)
            if( sign*whole[i] <= 0 )
                sound = false;
        // A cell that is turned before the split is not cut either: one folded cell is joined to its neighbour in
        // the repair, fifteen folded sheets of it are not. (Rotor 37 on coarse cells: a dozen such cells gave 700 bad
        // cells to the repair, and two of 169 and 21 faces nothing could mend.)
        // (Snapped meshes have no such repair, and with these cells whole the split came out not closed: a duct on a
        // strut went from none to two wrong faces.)
        if( !sound )
        {
            if( alsoTurned_ )
            {
                caps.insert(bfI, 1);
                ++nTurned;
            }
            continue;
        }

        for(label k=0;k<nHere && sound;++k)
        {
            lo.clear();
            hi.clear();
            forAll(se, i)
            {
                lo.append(atLevel(i, k));
                hi.append(atLevel(i, k + 1));
            }
            pyramids(lo, hi, part);
            forAll(part, i)
                if( sign*part[i] <= 0 )
                    sound = false;
        }
        if( !sound )
            caps.insert(bfI, 1);
    }

    if( caps.size() )
        Info<< "Layer split: " << label(caps.size()) << " layer cells stay"
            << " whole: a cell cut from them would be turned inside out ("
            << nTurned << " of them are so themselves)" << endl;
    if( maxSideSkewness_ > 0 ) keepWholeWhereSidesSkew(caps);
    if( caps.size() ) childrenTurnFaces_ = caps;
    return caps.size();
}


namespace
{

// area vector and centre of a polygon, as OpenFOAM has them
void polygon(const point* q, const label n, vector& area, point& centre)
{
    point mid(vector::zero);
    for( label i = 0; i < n; ++i ) mid += q[i];
    mid /= scalar(n);
    area = vector::zero;
    for( label i = 0; i < n; ++i ) area += 0.5*((q[(i + 1)%n] - q[i]) ^ (mid - q[i]));
    const vector unit = area/(mag(area) + VSMALL);
    scalar sum = 0;
    vector moment(vector::zero);
    for( label i = 0; i < n; ++i )
    {
        const scalar a = 0.5*(((q[(i + 1)%n] - q[i]) ^ (mid - q[i])) & unit);
        sum += a;
        moment += a*(q[i] + q[(i + 1)%n] + mid);
    }
    centre = mag(sum) > VSMALL ? point(moment/(3*sum)) : mid;
}

// whether a cell of these quadrilaterals, all pointing out of it or all into it, has one on the wrong side of its centre
bool turned(const point q[][4], const label n)
{
    vector area[6];
    point at[6], mid(vector::zero);
    for( label i = 0; i < n; ++i )
    {
        polygon(q[i], 4, area[i], at[i]);
        mid += at[i];
    }
    mid /= scalar(n);
    scalar sum = 0;
    vector moment(vector::zero);
    for( label i = 0; i < n; ++i )
    {
        const scalar v = area[i] & (at[i] - mid);
        sum += v;
        moment += v*(0.75*at[i] + 0.25*mid);
    }
    const point centre = mag(sum) > VSMALL ? point(moment/sum) : mid;
    for( label i = 0; i < n; ++i ) if( (area[i] & (at[i] - centre))*sum <= 0 ) return true;
    return false;
}

// skewness of a face, as checkMesh has it: between two cells, or (other null) at the boundary
scalar sideSkewness(const point* q, const label n, const point& cell, const point* other)
{
    vector area;
    point centre;
    polygon(q, n, area, centre);
    const vector to = centre - cell;
    const vector unit = area/(mag(area) + VSMALL);
    const vector d = other ? vector(*other - cell) : vector(unit*(unit & to));
    const scalar along = unit & d;
    const vector off = to - ((unit & to)/(along + (along < 0 ? -VSMALL : VSMALL)))*d;
    const scalar most = mag(off);
    if( !(most > VSMALL) ) return 0;
    scalar size = (other ? 0.2 : 0.4)*mag(d) + VSMALL;
    for( label i = 0; i < n; ++i ) size = Foam::max(size, mag((off & (q[i] - centre))/most));
    return most/size;
}

}


// Whether a cell cut from the layer cell at this wall face, that has layers on another of its faces too, would have a face on the
// wrong side. (Looked at once, from the lower of the two faces.) The points are those of refineFace: in rows along the
// edges, and between these in the faces across the edge of the two walls
bool refineBoundaryLayers::cutBothWaysTurns(const label bfI, const label start, const label nFaces) const
{
    if( nLayersAtBndFace_[bfI] < 2 ) return false;
    const faceListPMG& faces = mesh_.faces();
    const cell& c = mesh_.cells()[mesh_.owner()[start + bfI]];
    if( c.size() != 6 ) return false;
    label other = -1;
    forAll(c, cfI)
    {
        const label g = c[cfI] - start;
        if( faces[c[cfI]].size() != 4 ) return false;
        if( g < 0 || g == bfI || g >= nFaces || nLayersAtBndFace_[g] < 2 ) continue;
        if( other >= 0 || g < bfI ) return false;
        other = g;
    }
    if( other < 0 ) return false;
    const face& wall0 = faces[start + bfI];
    const face& wall1 = faces[start + other];
    const edge common = help::sharedEdge(wall0, wall1);
    if( common.start() < 0 || common.end() < 0 || common.start() == common.end() ) return false;
    const label n0 = nLayersAtBndFace_[bfI], n1 = nLayersAtBndFace_[other];
    const pointFieldPMG& points = mesh_.points();
    const auto rowFrom = [&](const label from, const label to, const label n)
    {
        forAllRow(splitEdgesAtPoint_, from, k)
        {
            const label seI = splitEdgesAtPoint_(from, k);
            if( splitEdges_[seI].start() == from && splitEdges_[seI].end() == to )
                return newVerticesForSplitEdge_.sizeOfRow(seI) == n + 1 ? seI : label(-1);
        }
        return label(-1);
    };

    // the points in the two faces across, [end][i][j]: i layers from the first wall, j from the second
    std::vector<point> grid[2];
    for( label end = 0; end < 2; ++end )
    {
        const label p = end ? common.end() : common.start(), q = end ? common.start() : common.end();
        label along0 = -1, along1 = -1, far = -1;
        forAll(c, cfI)
        {
            const face& f = faces[c[cfI]];
            const label at = f.which(p);
            if( at < 0 || f.which(q) >= 0 ) continue;
            const label next = f.nextLabel(at), prev = f.prevLabel(at);
            // (from p along the second wall go the layers of the first)
            along0 = wall1.which(next) >= 0 ? next : prev;
            along1 = wall1.which(next) >= 0 ? prev : next;
            far = f[(at + 2)%4];
        }
        if( far < 0 || wall1.which(along0) < 0 || wall0.which(along1) < 0 ) return false;
        const label low0 = rowFrom(p, along0, n0), low1 = rowFrom(p, along1, n1);
        const label high0 = rowFrom(along1, far, n0), high1 = rowFrom(along0, far, n1);
        if( low0 < 0 || low1 < 0 || high0 < 0 || high1 < 0 ) return false;
        const auto at = [&](const label row, const label k) -> const point& { return points[newVerticesForSplitEdge_(row, k)]; };
        const point& p00 = at(low0, 0);
        const point& p10 = at(low0, n0);
        const point& p01 = at(low1, n1);
        const point& p11 = at(high0, n0);
        const scalar len0 = mag(p10 - p00), len1 = mag(p01 - p00);
        grid[end].resize((n0 + 1)*(n1 + 1));
        for( label i = 0; i <= n0; ++i )
            for( label j = 0; j <= n1; ++j )
            {
                point& g = grid[end][i*(n1 + 1) + j];
                if( j == 0 ) g = at(low0, i);
                else if( i == 0 ) g = at(low1, j);
                else if( j == n1 ) g = at(high0, i);
                else if( i == n0 ) g = at(high1, j);
                else
                {
                    const scalar u = len0 > VSMALL ? mag(at(low0, i) - p00)/len0 : scalar(i)/n0;
                    const scalar v = len1 > VSMALL ? mag(at(low1, j) - p00)/len1 : scalar(j)/n1;
                    g = (1 - u)*(1 - v)*p00 + u*(1 - v)*p10 + u*v*p11 + (1 - u)*v*p01;
                }
            }
    }
    for( label i = 0; i < n0; ++i )
        for( label j = 0; j < n1; ++j )
        {
            const label k = i*(n1 + 1) + j, l = k + n1 + 1;
            const point a[4] = {grid[0][k], grid[0][l], grid[0][l + 1], grid[0][k + 1]};
            const point b[4] = {grid[1][k], grid[1][l], grid[1][l + 1], grid[1][k + 1]};
            const point side[6][4] =
            {
                {a[0], a[3], a[2], a[1]}, {b[0], b[1], b[2], b[3]}, {a[0], a[1], b[1], b[0]},
                {a[1], a[2], b[2], b[1]}, {a[2], a[3], b[3], b[2]}, {a[3], a[0], b[0], b[3]}
            };
            if( turned(side, 6) ) return true;
        }
    return false;
}


// A thin layer cell has its centre over the middle of its wall face. Where its side lies on another wall, as at the foot of a
// blade on its hub, the middle of that side stands off to one side of it, however thin the cell is: with an angle a between
// the walls the skewness is 2.5/tan(a), over 3.5 under 36 degrees. And as much where two columns meet at a bend, with their
// common side nearly in the plane of one of them. Cut into fourteen such a column had fourteen skewed sides, that the repairs
// had to join again; for three of them on a propeller that they could not mend the whole mesh was made again three times.
// The column stays one cell, as high as the layers are.
label refineBoundaryLayers::keepWholeWhereSidesSkew(Map<label>& caps) const
{
    if( Pstream::parRun() ) return 0;
    scopeTimer timer_("refineBoundaryLayers::keepWholeWhereSidesSkew");
    const meshSurfaceEngine& mse = surfaceEngine();
    const faceList::subList& bFaces = mse.boundaryFaces();
    const labelList& faceOwner = mse.faceOwners();
    const VRWGraph& faceEdges = mse.faceEdges();
    const VRWGraph& edgeFaces = mse.edgeFaces();
    const pointFieldPMG& points = mesh_.points();
    const cellListPMG& cells = mesh_.cells();
    const faceListPMG& faces = mesh_.faces();
    const label start = mesh_.boundaries().size() ? mesh_.boundaries()[0].patchStart() : faces.size();
    const label nFaces = Foam::min(label(bFaces.size()), label(nLayersAtBndFace_.size()));
    const int threads = nFaces > 2000 ? threadBudget::requested() : 1;

    // the columns: the split edge at each corner of the wall face, and the centres of the first, the middle and the last cell
    // (a corner beside a column with more layers has more points than this one has layers: those over its last cell lie
    // on the sides of that)
    const label maxCorners = 6;
    struct column { label n; label at[maxCorners]; point centre[3]; };
    std::vector<column> columns(nFaces);
    std::vector<char> skewed(nFaces, 0);
    const auto level = [](const label n, const label k) { return k == 0 ? label(0) : k == 1 ? n/2 : n - 1; };
    const auto corner = [&](const column& c, const label n, const label i, const label k) -> const point&
    {
        return points[newVerticesForSplitEdge_(c.at[i], k < n ? k : newVerticesForSplitEdge_.sizeOfRow(c.at[i]) - 1)];
    };
    const auto side = [&](const column& c, const label n, const label i, const label j, const label k, point* q)
    {
        q[0] = corner(c, n, j, k);
        q[1] = corner(c, n, i, k);
        q[2] = corner(c, n, i, k + 1);
        q[3] = corner(c, n, j, k + 1);
    };
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threads) schedule(static, 1000)
    # endif
    for( label bfI = 0; bfI < nFaces; ++bfI )
    {
        column& col = columns[bfI];
        col.n = 0;
        const face& f = bFaces[bfI];
        const label m = f.size();
        if( nLayersAtBndFace_[bfI] < 2 || m > maxCorners ) continue;
        const cell& c = cells[faceOwner[bfI]];
        const label n = nLayersAtBndFace_[bfI];
        // (a cell with layers on two of its faces is cut both ways: what comes of it are not these columns)
        bool plain = true;
        forAll(c, cfI)
            if( c[cfI] >= start && c[cfI] != start + bfI && c[cfI] - start < nFaces && nLayersAtBndFace_[c[cfI] - start] > 1 ) plain = false;
        for( label i = 0; i < m && plain; ++i )
        {
            col.at[i] = -1;
            forAllRow(splitEdgesAtPoint_, f[i], k)
            {
                const label seI = splitEdgesAtPoint_(f[i], k);
                const edge& e = splitEdges_[seI];
                if( e.start() != f[i] ) continue;
                forAll(c, cfI) if( faces[c[cfI]].which(e.end()) >= 0 ) { col.at[i] = seI; break; }
                if( col.at[i] >= 0 ) break;
            }
            plain = col.at[i] >= 0 && newVerticesForSplitEdge_.sizeOfRow(col.at[i]) > n;
        }
        if( !plain ) continue;
        for( label k = 0; k < n; ++k )
        {
            point lo[maxCorners], hi[maxCorners], q[4], at[maxCorners + 2];
            vector area[maxCorners + 2];
            for( label i = 0; i < m; ++i )
            {
                lo[m - 1 - i] = corner(col, n, i, k);
                hi[i] = corner(col, n, i, k + 1);
            }
            polygon(lo, m, area[0], at[0]);
            polygon(hi, m, area[1], at[1]);
            for( label i = 0; i < m; ++i )
            {
                side(col, n, (i + 1)%m, i, k, q);
                polygon(q, 4, area[i + 2], at[i + 2]);
            }
            point mid(vector::zero);
            for( label i = 0; i < m + 2; ++i ) mid += at[i];
            mid /= scalar(m + 2);
            scalar sum = 0;
            vector moment(vector::zero);
            for( label i = 0; i < m + 2; ++i )
            {
                const scalar v = area[i] & (at[i] - mid);
                sum += v;
                moment += v*(0.75*at[i] + 0.25*mid);
            }
            const point centre = mag(sum) > VSMALL ? point(moment/sum) : mid;
            for( label l = 0; l < 3; ++l ) if( level(n, l) == k ) col.centre[l] = centre;
            // (and none of its faces on the wrong side of it: the split was made to its end, and then again without the column)
            for( label i = 0; i < m + 2; ++i ) if( (area[i] & (at[i] - centre))*sum <= 0 ) skewed[bfI] = 2;
        }
        col.n = n;
    }

    // Cells with layers on two of their faces are cut both ways. What comes of them is judged by whether a face is on the wrong
    // side only: the points in them are smoothed after the split, and nearly all of their skewed sides are mended by that.
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threads) schedule(static, 1000)
    # endif
    for( label bfI = 0; bfI < nFaces; ++bfI )
        if( cutBothWaysTurns(bfI, start, nFaces) ) skewed[bfI] = 2;

    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threads) schedule(static, 1000)
    # endif
    for( label bfI = 0; bfI < nFaces; ++bfI )
    {
        const column& col = columns[bfI];
        if( !col.n ) continue;
        const face& f = bFaces[bfI];
        const label m = f.size();
        for( label i = 0; i < m; ++i )
        {
            const label j = (i + 1)%m, beI = faceEdges(bfI, i);
            label other = -1;
            forAllRow(edgeFaces, beI, l) if( edgeFaces(beI, l) != bfI ) other = edgeFaces(beI, l);
            const bool column2 = other >= 0 && other < nFaces && faceOwner[other] != faceOwner[bfI] && columns[other].n;
            bool both = false;
            if( column2 )
            {
                label nShared = 0;
                for( label l = 0; l < bFaces[other].size(); ++l )
                    nShared += columns[other].at[l] == col.at[i] || columns[other].at[l] == col.at[j];
                both = nShared == 2;
            }
            // (a side between two columns is looked at once)
            if( both && other < bfI ) continue;
            if( !both )
            {
                // the side of the cell there: on a wall, or another patch, that is not cut into layers itself
                const cell& c = cells[faceOwner[bfI]];
                bool atBoundary = false;
                forAll(c, cfI)
                {
                    const label g = c[cfI];
                    if( g < start || g == start + bfI || (g - start < nFaces && nLayersAtBndFace_[g - start] > 1) ) continue;
                    atBoundary = atBoundary || (faces[g].which(f[i]) >= 0 && faces[g].which(f[j]) >= 0);
                }
                if( !atBoundary ) continue;
            }
            // (where the two have different numbers of layers the first cells are beside each other)
            const label nLevels = both && columns[other].n != col.n ? 1 : 3;
            bool bad = false;
            for( label l = 0; l < nLevels && !bad; ++l )
            {
                point q[4];
                side(col, col.n, i, j, level(col.n, l), q);
                bad = sideSkewness(q, 4, col.centre[l], both ? &columns[other].centre[l] : nullptr) > maxSideSkewness_;
            }
            if( !bad ) continue;
            # ifdef USE_OMP
            # pragma omp atomic write
            # endif
            skewed[bfI] = 1;
            if( !both ) continue;
            # ifdef USE_OMP
            # pragma omp atomic write
            # endif
            skewed[other] = 1;
        }
    }
    label nSkewed = 0, nWrong = 0;
    for( label bfI = 0; bfI < nFaces; ++bfI )
        if( skewed[bfI] && !caps.found(bfI) )
        {
            caps.insert(bfI, 1);
            ++nSkewed;
            nWrong += skewed[bfI] == 2;
        }
    if( nSkewed )
        Info<< "Layer split: " << nSkewed << " layer cells stay whole: thin cells cut from them would have a side skewed more than "
            << maxSideSkewness_ << ", by a wall at a small angle or where the wall bends, or (" << nWrong << ") a face on the wrong side" << endl;
    return nSkewed;
}


void refineBoundaryLayers::generateNewVertices()
{
    // (the split edges are worked on one by one, each on its own)
    const int edgeThreads = splitEdges_.size() > 2000 ? threadBudget::requested() : 1;
    scopeTimer timer_("refineBoundaryLayers::generateNewVertices");

    const PtrList<boundaryPatch>& boundaries = mesh_.boundaries();
    pointFieldPMG& points = mesh_.points();

    const meshSurfaceEngine& mse = surfaceEngine();
    const faceList::subList& bFaces = mse.boundaryFaces();
    const VRWGraph& pointFaces = mse.pointFaces();
    const labelList& facePatch = mse.boundaryFacePatches();
    const labelList& bp = mse.bp();

    // CFMitch v0 architecture entry point.
    // The planner is behaviour-neutral at this stage.  The
    // constraintPlanner mode intentionally retains legacyEnhanced
    // execution so exact mesh equivalence can be established before
    // responsibilities are migrated into the planner.
    boundaryLayerConstraintPlanner cfmitchPlanner
    (
        mesh_,
        boundaryLayerArchitecture_
    );

    cfmitchPlanner.report();

    //- allocate the data from storing parameters applying to a split edge
    LongList<scalar> firstLayerThickness(splitEdges_.size());
    LongList<scalar> thicknessRatio(splitEdges_.size());
    labelLongList nNodesAtEdge(splitEdges_.size());
    labelLongList nLayersAtEdge(splitEdges_.size());

    // Per-split-edge thickness scale from BLRepairPlan.
    // Min scale wins if multiple capped faces touch the same edge.
    LongList<scalar> forcedThicknessScaleAtEdge(splitEdges_.size(), scalar(1.0));

    if( forcedThicknessScaleAtFace_.size() )
    {
        const faceList::subList& bFaces = mse.boundaryFaces();

        label nScaledFaces = 0;
        label nScaledEdges = 0;
        label nOutOfRangeFaces = 0;

        forAllConstIter(Map<scalar>, forcedThicknessScaleAtFace_, it)
        {
            const label bfI = it.key();
            const scalar scale =
                Foam::max(scalar(0.0), Foam::min(scalar(1.0), it()));

            if( bfI < 0 || bfI >= label(bFaces.size()) )
            {
                ++nOutOfRangeFaces;
                continue;
            }

            ++nScaledFaces;

            const face& bf = bFaces[bfI];

            forAll(bf, fpI)
            {
                const label bpI = bf[fpI];

                if( bpI < 0 || bpI >= label(splitEdgesAtPoint_.size()) )
                    continue;

                forAllRow(splitEdgesAtPoint_, bpI, seRowI)
                {
                    const label seI = splitEdgesAtPoint_(bpI, seRowI);

                    if( seI < 0 || seI >= label(forcedThicknessScaleAtEdge.size()) )
                        continue;

                    const scalar oldScale = forcedThicknessScaleAtEdge[seI];
                    const scalar newScale = Foam::min(oldScale, scale);

                    if( newScale < oldScale - SMALL )
                        ++nScaledEdges;

                    forcedThicknessScaleAtEdge[seI] = newScale;
                }
            }
        }

        //- Do the requested faces actually own split edges? If their
        //- points have no splitEdgesAtPoint_ rows, no cap and no scale can
        //- ever reach an edge, and the face is invisible to refinement.
        //- analyseLayers() only validates faces with faceInLayer >= 0, so
        //- provenance seed faces outside a detected layer are never checked.
        {
            label nFacesNoRows = 0, nPtsNoRows = 0, nPtsWithRows = 0;
            forAllConstIter(Map<scalar>, forcedThicknessScaleAtFace_, dit)
            {
                const label dbfI = dit.key();
                if( dbfI < 0 || dbfI >= label(bFaces.size()) ) continue;
                const face& dbf = bFaces[dbfI];
                bool anyRow = false;
                forAll(dbf, dpI)
                {
                    const label gp = dbf[dpI];
                    if( gp < 0 || gp >= label(splitEdgesAtPoint_.size()) )
                        { ++nPtsNoRows; continue; }
                    if( splitEdgesAtPoint_.sizeOfRow(gp) == 0 ) ++nPtsNoRows;
                    else { ++nPtsWithRows; anyRow = true; }
                }
                if( !anyRow ) ++nFacesNoRows;
            }
            Info << "refineBoundaryLayers: seed split-edge coverage:"
                 << " facesWithNoSplitEdges=" << nFacesNoRows
                 << " pointsWithRows=" << nPtsWithRows
                 << " pointsWithoutRows=" << nPtsNoRows
                 << " splitEdgesAtPointSize=" << splitEdgesAtPoint_.size()
                 << " splitEdges=" << splitEdges_.size() << endl;
        }

        Info << "refineBoundaryLayers: forced thickness scales prepared: "
             << "scaledFaces=" << nScaledFaces
             << " scaledEdgesUpdates=" << nScaledEdges
             << " outOfRangeFaces=" << nOutOfRangeFaces
             << " requestedFaces=" << forcedThicknessScaleAtFace_.size()
             << endl;
    }

    if( cfmitchPlanner.plannerEnabled() )
    {
        const boundaryLayerPlan cfmitchPlan =
            cfmitchPlanner.solveLayerCounts
            (
                mse,
                splitEdges_,
                neutralLayerScaleAtMeshPoint_,
                nLayersAtBndFace_,
                globalThicknessRatio_,
                thicknessRatioForPatch_,
                vtFaceRing_,
                actuallyCappedFaces_,
                constraintPlannerMaxLayerStep_
            );

        nLayersAtBndFace_ =
            cfmitchPlan.faceLayers();

        Info
            << "CFMITCH: resolved layer-count plan applied"
            << " faces=" << nLayersAtBndFace_.size()
            << endl;

        // -------------------------------------------------------------
        // CFMitch V3.8 -- pre-topology edge-hex compatibility planner.
        //
        // refineEdgeHexCell can refine a parent touched by two active
        // BL boundary faces only when each generating face has one
        // well-defined opposite quadrilateral terminal face.
        //
        // A six-face polyhedron is not necessarily a topological hex.
        // In particular, a polygonal opposite face can contain an
        // edge-conforming chain of N-1 intermediate vertices while
        // remaining a single face. Assigning that whole polygon to one
        // of N terminal children leaves exactly N-1 open child edges.
        //
        // Detect that condition using only the unmodified Q0 topology.
        // Both generating boundary faces are locally terminated at one
        // layer, then the normal constraint planner is re-run so the
        // requested layer count recovers smoothly according to
        // constraintPlannerMaxLayerStep_.
        // -------------------------------------------------------------
        {
            const labelList& structuralFaceOwners =
                mse.faceOwners();

            const cellListPMG& structuralCells =
                mesh_.cells();

            const faceListPMG& structuralFaces =
                mesh_.faces();

            const PtrList<boundaryPatch>& structuralBoundaries =
                mesh_.boundaries();

            const label structuralStartBoundary =
                structuralBoundaries.size()
              ? structuralBoundaries[0].patchStart()
              : structuralFaces.size();

            auto structuralCommonEdgeCount =
            [] (const face& a, const face& b) -> label
            {
                label count = 0;

                forAll(a, aeI)
                {
                    const label a0 = a[aeI];
                    const label a1 = a[(aeI+1) % a.size()];
                    const label alo = Foam::min(a0, a1);
                    const label ahi = Foam::max(a0, a1);

                    forAll(b, beI)
                    {
                        const label b0 = b[beI];
                        const label b1 = b[(beI+1) % b.size()];

                        if
                        (
                            alo == Foam::min(b0, b1)
                         && ahi == Foam::max(b0, b1)
                        )
                        {
                            ++count;
                        }
                    }
                }

                return count;
            };

            label structuralMaxLayers = 1;

            forAll(nLayersAtBndFace_, bfI)
            {
                structuralMaxLayers =
                    Foam::max
                    (
                        structuralMaxLayers,
                        nLayersAtBndFace_[bfI]
                    );
            }

            const label structuralMaxPasses =
                structuralMaxLayers + 2;

            labelHashSet structuralAllSeeds;
            label structuralPass = 0;
            bool structuralChanged = true;

            while
            (
                structuralChanged
             && structuralPass < structuralMaxPasses
            )
            {
                ++structuralPass;
                structuralChanged = false;

                labelList activeCount
                (
                    structuralCells.size(),
                    0
                );

                labelList activeBf0
                (
                    structuralCells.size(),
                    -1
                );

                labelList activeBf1
                (
                    structuralCells.size(),
                    -1
                );

                forAll(structuralFaceOwners, bfI)
                {
                    if
                    (
                        bfI < 0
                     || bfI >= label(nLayersAtBndFace_.size())
                     || nLayersAtBndFace_[bfI] <= 1
                    )
                    {
                        continue;
                    }

                    const label cellI =
                        structuralFaceOwners[bfI];

                    if
                    (
                        cellI < 0
                     || cellI >= label(structuralCells.size())
                    )
                    {
                        continue;
                    }

                    if( activeCount[cellI] == 0 )
                    {
                        activeBf0[cellI] = bfI;
                    }
                    else if( activeCount[cellI] == 1 )
                    {
                        activeBf1[cellI] = bfI;
                    }

                    ++activeCount[cellI];
                }

                labelHashSet structuralPassSeeds;

                label nType2Parents = 0;
                label nBadParentFaceCount = 0;
                label nBadActiveFaces = 0;
                label nBadActiveCommonEdges = 0;
                label nBadOppositeCount = 0;
                label nNonQuadOpposite = 0;

                forAll(activeCount, cellI)
                {
                    if( activeCount[cellI] != 2 )
                        continue;

                    ++nType2Parents;

                    const label bf0 = activeBf0[cellI];
                    const label bf1 = activeBf1[cellI];

                    bool compatible = true;

                    const cell& parent =
                        structuralCells[cellI];

                    if( parent.size() != 6 )
                    {
                        compatible = false;
                        ++nBadParentFaceCount;
                    }

                    const label activeFaceI0 =
                        structuralStartBoundary + bf0;

                    const label activeFaceI1 =
                        structuralStartBoundary + bf1;

                    if
                    (
                        compatible
                     &&
                        (
                            activeFaceI0 < 0
                         || activeFaceI1 < 0
                         || activeFaceI0 >= label(structuralFaces.size())
                         || activeFaceI1 >= label(structuralFaces.size())
                        )
                    )
                    {
                        compatible = false;
                        ++nBadActiveFaces;
                    }

                    bool parentHasActive0 = false;
                    bool parentHasActive1 = false;

                    if( compatible )
                    {
                        forAll(parent, localFaceI)
                        {
                            parentHasActive0 =
                                parentHasActive0
                             || parent[localFaceI] == activeFaceI0;

                            parentHasActive1 =
                                parentHasActive1
                             || parent[localFaceI] == activeFaceI1;
                        }

                        if
                        (
                            !parentHasActive0
                         || !parentHasActive1
                        )
                        {
                            compatible = false;
                            ++nBadActiveFaces;
                        }
                    }

                    if
                    (
                        compatible
                     && structuralCommonEdgeCount
                        (
                            structuralFaces[activeFaceI0],
                            structuralFaces[activeFaceI1]
                        ) != 1
                    )
                    {
                        compatible = false;
                        ++nBadActiveCommonEdges;
                    }

                    label oppositeFaceI0 = -1;
                    label oppositeFaceI1 = -1;
                    label nOpposite0 = 0;
                    label nOpposite1 = 0;

                    if( compatible )
                    {
                        const face& active0 =
                            structuralFaces[activeFaceI0];

                        const face& active1 =
                            structuralFaces[activeFaceI1];

                        forAll(parent, localFaceI)
                        {
                            const label candidateFaceI =
                                parent[localFaceI];

                            if
                            (
                                candidateFaceI < 0
                             || candidateFaceI >=
                                label(structuralFaces.size())
                            )
                            {
                                compatible = false;
                                ++nBadActiveFaces;
                                break;
                            }

                            if
                            (
                                candidateFaceI != activeFaceI0
                             && structuralCommonEdgeCount
                                (
                                    active0,
                                    structuralFaces[candidateFaceI]
                                ) == 0
                            )
                            {
                                oppositeFaceI0 = candidateFaceI;
                                ++nOpposite0;
                            }

                            if
                            (
                                candidateFaceI != activeFaceI1
                             && structuralCommonEdgeCount
                                (
                                    active1,
                                    structuralFaces[candidateFaceI]
                                ) == 0
                            )
                            {
                                oppositeFaceI1 = candidateFaceI;
                                ++nOpposite1;
                            }
                        }
                    }

                    if
                    (
                        compatible
                     &&
                        (
                            nOpposite0 != 1
                         || nOpposite1 != 1
                        )
                    )
                    {
                        compatible = false;
                        ++nBadOppositeCount;
                    }

                    if
                    (
                        compatible
                     &&
                        (
                            structuralFaces[oppositeFaceI0].size() != 4
                         || structuralFaces[oppositeFaceI1].size() != 4
                        )
                    )
                    {
                        compatible = false;
                        ++nNonQuadOpposite;
                    }

                    if( !compatible )
                    {
                        structuralPassSeeds.insert(bf0);
                        structuralPassSeeds.insert(bf1);
                    }
                }

                Info
                    << "CFMITCH V3.8 EDGEHEX PLAN GUARD:"
                    << " pass=" << structuralPass
                    << " type2Parents=" << nType2Parents
                    << " seedFaces=" << structuralPassSeeds.size()
                    << " badParentFaceCount="
                    << nBadParentFaceCount
                    << " badActiveFaces="
                    << nBadActiveFaces
                    << " badActiveCommonEdges="
                    << nBadActiveCommonEdges
                    << " badOppositeCount="
                    << nBadOppositeCount
                    << " nonQuadOpposite="
                    << nNonQuadOpposite
                    << endl;

                if( structuralPassSeeds.empty() )
                    break;

                structuralChanged = true;

                forAllConstIter
                (
                    labelHashSet,
                    structuralPassSeeds,
                    seedIt
                )
                {
                    const label bfI = seedIt.key();

                    if
                    (
                        bfI < 0
                     || bfI >= label(nLayersAtBndFace_.size())
                    )
                    {
                        continue;
                    }

                    nLayersAtBndFace_[bfI] = 1;
                    structuralAllSeeds.insert(bfI);
                }

                const boundaryLayerPlan structuralPlan =
                    cfmitchPlanner.solveLayerCounts
                    (
                        mse,
                        splitEdges_,
                        neutralLayerScaleAtMeshPoint_,
                        nLayersAtBndFace_,
                        globalThicknessRatio_,
                        thicknessRatioForPatch_,
                        vtFaceRing_,
                        structuralAllSeeds,
                        constraintPlannerMaxLayerStep_
                    );

                nLayersAtBndFace_ =
                    structuralPlan.faceLayers();

                // Structural termination is a hard upper bound. The
                // planner is expected to preserve it; enforce it again
                // so a future planner implementation cannot reactivate
                // an unsupported edge-hex parent.
                forAllConstIter
                (
                    labelHashSet,
                    structuralAllSeeds,
                    seedIt
                )
                {
                    const label bfI = seedIt.key();

                    if
                    (
                        bfI >= 0
                     && bfI < label(nLayersAtBndFace_.size())
                    )
                    {
                        nLayersAtBndFace_[bfI] = 1;
                    }
                }
            }

            Info
                << "CFMITCH V3.8 EDGEHEX PLAN SUMMARY:"
                << " passes=" << structuralPass
                << " structuralSeedFaces="
                << structuralAllSeeds.size()
                << " maxPasses="
                << structuralMaxPasses
                << endl;
        }
    }
    else
    {
        // Dense stable mesh-point lookup for BL/neutral height scales.
        // Built serially; the OMP split-edge loop below is read-only.
        scalarField neutralScaleByMeshPoint
        (
            mesh_.points().size(),
            scalar(1)
        );

        label nNeutralScaleMapped = 0;

        forAllConstIter
        (
            Map<scalar>,
            neutralLayerScaleAtMeshPoint_,
            it
        )
        {
            const label meshPtI = it.key();

            if
            (
                meshPtI < 0
             || meshPtI >= label(neutralScaleByMeshPoint.size())
            )
                continue;

            neutralScaleByMeshPoint[meshPtI] =
                Foam::max
                (
                    scalar(0),
                    Foam::min(scalar(1), it())
                );

            ++nNeutralScaleMapped;
        }

        Info << "refineBoundaryLayers: neutral scale metadata:"
             << " input=" << neutralLayerScaleAtMeshPoint_.size()
             << " mapped=" << nNeutralScaleMapped
             << endl;

        // BL/neutral height-aware FACE layer-count adaptation.
        //
        // neutralScaleByMeshPoint is keyed by the ORIGINAL stable wall point.
        // After BL extrusion that point is normally the interior endpoint of a
        // split hair; the current boundary faces contain the opposite/top
        // endpoint. Transfer the scale along the hair first, then modify the
        // canonical nLayersAtBndFace_ topology.
        scalarField neutralScaleByCurrentBp
        (
            mse.boundaryPoints().size(),
            scalar(1)
        );

        boolList neutralScalePresentAtCurrentBp
        (
            mse.boundaryPoints().size(),
            false
        );

        label nNeutralScaleTransferEdges = 0;
        label nNeutralScaleTransferBpUpdates = 0;

        forAll(splitEdges_, seI)
        {
            const edge& se = splitEdges_[seI];

            scalar edgeScale = scalar(1);
            bool hasEdgeScale = false;

            const label ep0 = se.start();
            const label ep1 = se.end();

            if
            (
                ep0 >= 0
             && ep0 < label(neutralScaleByMeshPoint.size())
             && neutralScaleByMeshPoint[ep0]
                    < scalar(1) - SMALL
            )
            {
                edgeScale = neutralScaleByMeshPoint[ep0];
                hasEdgeScale = true;
            }

            if
            (
                ep1 >= 0
             && ep1 < label(neutralScaleByMeshPoint.size())
             && neutralScaleByMeshPoint[ep1]
                    < scalar(1) - SMALL
            )
            {
                edgeScale =
                    hasEdgeScale
                  ? Foam::min
                    (
                        edgeScale,
                        neutralScaleByMeshPoint[ep1]
                    )
                  : neutralScaleByMeshPoint[ep1];

                hasEdgeScale = true;
            }

            if( !hasEdgeScale )
                continue;

            ++nNeutralScaleTransferEdges;

            // Transfer to whichever split-edge endpoint is a CURRENT
            // boundary point. Usually this is e.start(), but deliberately
            // handle both endpoints so the logic is orientation-independent.
            const label endpoints[2] = {ep0, ep1};

            for( label ei=0; ei<2; ++ei )
            {
                const label meshPtI = endpoints[ei];

                if
                (
                    meshPtI < 0
                 || meshPtI >= label(bp.size())
                )
                    continue;

                const label currBpI = bp[meshPtI];

                if
                (
                    currBpI < 0
                 || currBpI >= label(neutralScaleByCurrentBp.size())
                )
                    continue;

                if( neutralScalePresentAtCurrentBp[currBpI] )
                {
                    neutralScaleByCurrentBp[currBpI] =
                        Foam::min
                        (
                            neutralScaleByCurrentBp[currBpI],
                            edgeScale
                        );
                }
                else
                {
                    neutralScaleByCurrentBp[currBpI] =
                        edgeScale;

                    neutralScalePresentAtCurrentBp[currBpI] =
                        true;
                }

                ++nNeutralScaleTransferBpUpdates;
            }
        }

        label nNeutralScaleCappedFaces = 0;
        label minNeutralFaceLayers = labelMax;
        label maxNeutralFaceLayers = 0;

        // Seeds for topology compatibility propagation.
        // Only faces DIRECTLY reduced by the BL/neutral height rule may seed
        // this ramp. Existing low-layer gap/termination/BLBL faces must not
        // initiate propagation.
        boolList neutralScaleDirectCappedFace
        (
            nLayersAtBndFace_.size(),
            false
        );

        forAll(nLayersAtBndFace_, bfI)
        {
            const label requestedNLayers =
                nLayersAtBndFace_[bfI];

            if( requestedNLayers <= 1 )
                continue;

            if( bfI < 0 || bfI >= label(bFaces.size()) )
                continue;

            const face& bf = bFaces[bfI];

            scalar faceScale = scalar(1);
            bool hasFaceScale = false;

            forAll(bf, fpI)
            {
                const label meshPtI = bf[fpI];

                if
                (
                    meshPtI < 0
                 || meshPtI >= label(bp.size())
                )
                    continue;

                const label currBpI = bp[meshPtI];

                if
                (
                    currBpI < 0
                 || currBpI >= label(neutralScaleByCurrentBp.size())
                 || !neutralScalePresentAtCurrentBp[currBpI]
                )
                    continue;

                const scalar sPt =
                    neutralScaleByCurrentBp[currBpI];

                faceScale =
                    hasFaceScale
                  ? Foam::min(faceScale, sPt)
                  : sPt;

                hasFaceScale = true;
            }

            if( !hasFaceScale )
                continue;

            scalar ratio = globalThicknessRatio_;

            if
            (
                bfI >= 0
             && bfI < label(facePatch.size())
            )
            {
                const label patchI = facePatch[bfI];

                if
                (
                    patchI >= 0
                 && patchI < label(boundaries.size())
                )
                {
                    const word& patchName =
                        boundaries[patchI].patchName();

                    const std::map<word, scalar>::const_iterator rIt =
                        thicknessRatioForPatch_.find(patchName);

                    if( rIt != thicknessRatioForPatch_.end() )
                        ratio = rIt->second;
                }
            }

            const scalar r =
                Foam::max(ratio, scalar(1e-12));

            scalar totalWeight = scalar(0);
            scalar w = scalar(1);

            for
            (
                label li=0;
                li<requestedNLayers;
                ++li
            )
            {
                totalWeight += w;
                w *= r;
            }

            const scalar availableWeight =
                faceScale * totalWeight;

            label faceCap = 1;
            scalar cumulative = scalar(0);
            w = scalar(1);

            const scalar fitTol =
                scalar(100) * SMALL
              * Foam::max(scalar(1), totalWeight);

            for
            (
                label li=1;
                li<=requestedNLayers;
                ++li
            )
            {
                cumulative += w;

                if
                (
                    cumulative
                 <= availableWeight + fitTol
                )
                {
                    faceCap = li;
                }
                else
                {
                    break;
                }

                w *= r;
            }

            faceCap =
                Foam::max
                (
                    label(1),
                    Foam::min(requestedNLayers, faceCap)
                );

            if( faceCap < nLayersAtBndFace_[bfI] )
            {
                nLayersAtBndFace_[bfI] = faceCap;
                neutralScaleDirectCappedFace[bfI] = true;

                ++nNeutralScaleCappedFaces;

                minNeutralFaceLayers =
                    Foam::min
                    (
                        minNeutralFaceLayers,
                        faceCap
                    );

                maxNeutralFaceLayers =
                    Foam::max
                    (
                        maxNeutralFaceLayers,
                        faceCap
                    );
            }
        }

        // BL/neutral FACE layer-count compatibility ramp.
        //
        // The directly height-capped faces may differ sharply from neighboring
        // full-layer faces (for example 2 -> 15). Propagate ONLY outward from
        // those direct seeds and ONLY across faces on the same boundary patch.
        //
        // Enforce:
        //
        //     neighbourLayers <= sourceLayers + 1
        //
        // one topological ring per pass. This creates a deterministic
        // 2->3->4->...->15 recovery without allowing unrelated existing
        // one-layer faces to seed a global reduction.
        boolList neutralRampFrontier
        (
            neutralScaleDirectCappedFace
        );

        boolList neutralRampAdjustedFace
        (
            nLayersAtBndFace_.size(),
            false
        );

        label nNeutralRampAdjustedFaces = 0;
        label nNeutralRampUpdates = 0;
        label nNeutralRampPasses = 0;

        // The required number of rings cannot exceed the maximum layer-count
        // difference. Add a small guard margin rather than using an arbitrary
        // fixed iteration count.
        label neutralRampMaxLayers = 1;

        forAll(nLayersAtBndFace_, bfI)
        {
            neutralRampMaxLayers =
                Foam::max
                (
                    neutralRampMaxLayers,
                    nLayersAtBndFace_[bfI]
                );
        }

        const label neutralRampMaxPasses =
            neutralRampMaxLayers + 2;

        bool neutralRampChanged = true;

        while
        (
            neutralRampChanged
         && nNeutralRampPasses < neutralRampMaxPasses
        )
        {
            neutralRampChanged = false;
            ++nNeutralRampPasses;

            boolList nextFrontier
            (
                nLayersAtBndFace_.size(),
                false
            );

            // Snapshot the layer-count field so one pass advances exactly
            // one boundary-face ring regardless of face ordering.
            const labelList layersBeforePass
            (
                nLayersAtBndFace_
            );

            forAll(neutralRampFrontier, bfI)
            {
                if( !neutralRampFrontier[bfI] )
                    continue;

                if
                (
                    bfI < 0
                 || bfI >= label(bFaces.size())
                 || bfI >= label(facePatch.size())
                )
                    continue;

                const label sourcePatch =
                    facePatch[bfI];

                const label sourceLayers =
                    layersBeforePass[bfI];

                // Permit at most a two-layer change per topological ring.
                // This keeps the neutral transition smooth while reducing the
                // spatial footprint of the compatibility ramp.
                const label neighbourCap =
                    sourceLayers + 2;

                const face& f =
                    bFaces[bfI];

                forAll(f, fpI)
                {
                    const label meshPtI =
                        f[fpI];

                    if
                    (
                        meshPtI < 0
                     || meshPtI >= label(bp.size())
                    )
                        continue;

                    const label bpI =
                        bp[meshPtI];

                    if
                    (
                        bpI < 0
                     || bpI >= label(pointFaces.size())
                    )
                        continue;

                    forAllRow(pointFaces, bpI, pfI)
                    {
                        const label nbfI =
                            pointFaces(bpI, pfI);

                        if
                        (
                            nbfI < 0
                         || nbfI >= label(nLayersAtBndFace_.size())
                         || nbfI >= label(facePatch.size())
                         || nbfI == bfI
                        )
                            continue;

                        // Never cross patch boundaries.
                        if( facePatch[nbfI] != sourcePatch )
                            continue;

                        // Existing virtual-topology treatment has priority.
                        if
                        (
                            nbfI < label(vtFaceRing_.size())
                         && vtFaceRing_[nbfI] >= 0
                        )
                            continue;

                        if
                        (
                            layersBeforePass[nbfI]
                         <= neighbourCap
                        )
                            continue;

                        if
                        (
                            nLayersAtBndFace_[nbfI]
                         > neighbourCap
                        )
                        {
                            nLayersAtBndFace_[nbfI] =
                                neighbourCap;

                            nextFrontier[nbfI] = true;
                            neutralRampChanged = true;
                            ++nNeutralRampUpdates;

                            if
                            (
                                !neutralRampAdjustedFace[nbfI]
                            )
                            {
                                neutralRampAdjustedFace[nbfI] =
                                    true;

                                ++nNeutralRampAdjustedFaces;
                            }
                        }
                    }
                }
            }

            neutralRampFrontier.transfer
            (
                nextFrontier
            );
        }

        label nNeutralRampSeeds = 0;

        forAll(neutralScaleDirectCappedFace, bfI)
        {
            if( neutralScaleDirectCappedFace[bfI] )
                ++nNeutralRampSeeds;
        }

        Info << "BL/neutral FACE layer compatibility ramp:"
             << " maxStep=2"
             << " seedFaces=" << nNeutralRampSeeds
             << " adjustedFaces=" << nNeutralRampAdjustedFaces
             << " updates=" << nNeutralRampUpdates
             << " passes=" << nNeutralRampPasses
             << " maxPasses=" << neutralRampMaxPasses
             << endl;

        Info << "BL/neutral hair-scale transfer:"
             << " sourceEdges=" << nNeutralScaleTransferEdges
             << " bpUpdates=" << nNeutralScaleTransferBpUpdates
             << endl;

        Info << "BL/neutral height-aware FACE layer caps:"
             << " cappedFaces=" << nNeutralScaleCappedFaces;

        if( nNeutralScaleCappedFaces > 0 )
        {
            Info << " minLayers=" << minNeutralFaceLayers
                 << " maxLayers=" << maxNeutralFaceLayers;
        }

        Info << endl;

    }


    // ==================================================================
    // CFMITCH V10K CROSS-PATCH TYPE1 LAYER SYNC
    //
    // Production-architecture experiment.
    //
    // V10J proved that the surviving Rotor37 internal-skew family is born
    // where independently refined refType-1 BL parents from different wall
    // patches meet through an ORIGINAL internal lateral face with unequal
    // nLayersAtBndFace_.
    //
    // The downstream topology is deterministic:
    //
    //   - nLayersAtEdge takes the maximum demand from touching BL faces;
    //   - internal lateral quads likewise use max(nSplits0,nSplits1);
    //   - generateNewCellsPrism() clamps excess derived side faces onto
    //     local child zero.
    //
    // Therefore an unequal terminal layer count at this particular
    // interface produces the complex terminal polyhedron by construction.
    //
    // Reproduce the exact V10J refType definition here, BEFORE split-edge
    // depth is derived:
    //
    //     refType[cell] =
    //         number of owned boundary faces having nLayers > 1
    //
    // An original internal face is a cross-patch type1/type1 seam iff:
    //
    //     refType[owner] == 1
    //     refType[neighbour] == 1
    //     patch(ownerBaseFace) != patch(neighbourBaseFace)
    //
    // For eligible seams enforce equality monotonically downward.  Every
    // seam participating in a mismatch also seeds the existing-style +2
    // same-patch recovery constraint.  Equality and recovery are iterated
    // to a fixed point because a propagated reduction can reach another
    // cross-patch seam.
    //
    // Existing virtual-topology faces remain authoritative and are counted
    // but excluded from modification.
    //
    // Disabled by default.
    // ==================================================================

    if
    (
        cfmitchPlanner.plannerEnabled()
     && cfmitchV10KCrossPatchLayerSync_
     && !specialMode_
    )
    {
        const labelList& v10kBoundaryOwners =
            mse.faceOwners();

        const labelList& v10kOwner =
            mesh_.owner();

        const labelList& v10kNeighbour =
            mesh_.neighbour();

        labelList v10kRefType
        (
            mesh_.cells().size(),
            0
        );

        labelList v10kCellToBfI
        (
            mesh_.cells().size(),
            -1
        );

        // --------------------------------------------------------------
        // Reproduce generateNewCells() refType/cellToBfI exactly.
        // --------------------------------------------------------------
        forAll(v10kBoundaryOwners, bfI)
        {
            if
            (
                bfI < 0
             || bfI >= label(nLayersAtBndFace_.size())
            )
                continue;

            const label cellI =
                v10kBoundaryOwners[bfI];

            if
            (
                cellI < 0
             || cellI >= label(v10kRefType.size())
            )
                continue;

            if( nLayersAtBndFace_[bfI] > 1 )
            {
                ++v10kRefType[cellI];

                if( v10kCellToBfI[cellI] < 0 )
                    v10kCellToBfI[cellI] = bfI;
            }
        }

        // Store the exact original internal interface pairs.
        labelLongList v10kPairBf0;
        labelLongList v10kPairBf1;
        labelLongList v10kPairEligible;

        label v10kCandidateInterfaces = 0;
        label v10kProtectedInterfaces = 0;
        label v10kUnequalBefore = 0;
        label v10kEligibleUnequalBefore = 0;

        label v10kDelta2 = 0;
        label v10kDelta4 = 0;
        label v10kDelta6 = 0;
        label v10kDelta8 = 0;
        label v10kDeltaOther = 0;

        label v10kMaxDeltaBefore = 0;
        label v10kMaxLayerBefore = 1;

        forAll(nLayersAtBndFace_, bfI)
        {
            v10kMaxLayerBefore =
                Foam::max
                (
                    v10kMaxLayerBefore,
                    nLayersAtBndFace_[bfI]
                );
        }

        for
        (
            label faceI=0;
            faceI<label(v10kNeighbour.size());
            ++faceI
        )
        {
            if( faceI >= label(v10kOwner.size()) )
                continue;

            const label own =
                v10kOwner[faceI];

            const label nei =
                v10kNeighbour[faceI];

            if
            (
                own < 0
             || nei < 0
             || own >= label(v10kRefType.size())
             || nei >= label(v10kRefType.size())
            )
                continue;

            if
            (
                v10kRefType[own] != 1
             || v10kRefType[nei] != 1
            )
                continue;

            const label bf0 =
                v10kCellToBfI[own];

            const label bf1 =
                v10kCellToBfI[nei];

            if
            (
                bf0 < 0
             || bf1 < 0
             || bf0 >= label(nLayersAtBndFace_.size())
             || bf1 >= label(nLayersAtBndFace_.size())
             || bf0 >= label(facePatch.size())
             || bf1 >= label(facePatch.size())
            )
                continue;

            if( facePatch[bf0] == facePatch[bf1] )
                continue;

            ++v10kCandidateInterfaces;

            const label n0 =
                nLayersAtBndFace_[bf0];

            const label n1 =
                nLayersAtBndFace_[bf1];

            const label delta =
                (n0 >= n1) ? n0-n1 : n1-n0;

            if( delta > 0 )
            {
                ++v10kUnequalBefore;

                v10kMaxDeltaBefore =
                    Foam::max
                    (
                        v10kMaxDeltaBefore,
                        delta
                    );

                if( delta == 2 )
                    ++v10kDelta2;
                else if( delta == 4 )
                    ++v10kDelta4;
                else if( delta == 6 )
                    ++v10kDelta6;
                else if( delta == 8 )
                    ++v10kDelta8;
                else
                    ++v10kDeltaOther;
            }

            bool protectedInterface = false;

            if
            (
                bf0 < label(vtFaceRing_.size())
             && vtFaceRing_[bf0] >= 0
            )
            {
                protectedInterface = true;
            }

            if
            (
                bf1 < label(vtFaceRing_.size())
             && vtFaceRing_[bf1] >= 0
            )
            {
                protectedInterface = true;
            }

            if( protectedInterface )
            {
                ++v10kProtectedInterfaces;
            }
            else if( delta > 0 )
            {
                ++v10kEligibleUnequalBefore;
            }

            v10kPairBf0.append(bf0);
            v10kPairBf1.append(bf1);
            v10kPairEligible.append
            (
                protectedInterface ? label(0) : label(1)
            );
        }

        const labelList v10kLayersBeforeSync
        (
            nLayersAtBndFace_
        );

        boolList v10kFrontier
        (
            nLayersAtBndFace_.size(),
            false
        );

        boolList v10kSeamLoweredFace
        (
            nLayersAtBndFace_.size(),
            false
        );

        boolList v10kRampAdjustedFace
        (
            nLayersAtBndFace_.size(),
            false
        );

        label v10kEqualityPairUpdates = 0;
        label v10kEqualityFaceUpdates = 0;
        label v10kUniqueSeamFacesLowered = 0;

        label v10kRampUpdates = 0;
        label v10kUniqueRampFacesAdjusted = 0;

        label v10kFixedPointPasses = 0;

        // A deliberately generous finite guard.  The solve is monotonic:
        // every legal update lowers an integer count bounded below by 1.
        const label v10kMaxPasses =
            Foam::max
            (
                label(32),
                label(v10kPairBf0.size())
              + v10kMaxLayerBefore
              + label(4)
            );

        bool v10kConverged = false;

        for
        (
            label solvePass=0;
            solvePass<v10kMaxPasses;
            ++solvePass
        )
        {
            ++v10kFixedPointPasses;

            bool changedThisPass = false;

            // ----------------------------------------------------------
            // Equality constraints on actual type1/type1 cross-patch
            // original internal interfaces.
            // ----------------------------------------------------------
            forAll(v10kPairBf0, pairI)
            {
                if( !v10kPairEligible[pairI] )
                    continue;

                const label bf0 =
                    v10kPairBf0[pairI];

                const label bf1 =
                    v10kPairBf1[pairI];

                const label n0 =
                    nLayersAtBndFace_[bf0];

                const label n1 =
                    nLayersAtBndFace_[bf1];

                if( n0 == n1 )
                    continue;

                const label target =
                    Foam::min(n0, n1);

                ++v10kEqualityPairUpdates;

                if( nLayersAtBndFace_[bf0] > target )
                {
                    nLayersAtBndFace_[bf0] =
                        target;

                    ++v10kEqualityFaceUpdates;

                    if( !v10kSeamLoweredFace[bf0] )
                    {
                        v10kSeamLoweredFace[bf0] =
                            true;

                        ++v10kUniqueSeamFacesLowered;
                    }
                }

                if( nLayersAtBndFace_[bf1] > target )
                {
                    nLayersAtBndFace_[bf1] =
                        target;

                    ++v10kEqualityFaceUpdates;

                    if( !v10kSeamLoweredFace[bf1] )
                    {
                        v10kSeamLoweredFace[bf1] =
                            true;

                        ++v10kUniqueSeamFacesLowered;
                    }
                }

                // Seed BOTH sides of the seam.  The already-short side
                // must also have a smooth same-patch recovery away from
                // the newly authoritative equal-count interface.
                v10kFrontier[bf0] = true;
                v10kFrontier[bf1] = true;

                changedThisPass = true;
            }

            // ----------------------------------------------------------
            // One same-patch +2 propagation ring.
            //
            // This deliberately follows the existing compatibility-ramp
            // adjacency: boundary faces sharing a boundary point, same
            // patch only, with VT-protected targets skipped.
            // ----------------------------------------------------------
            const labelList layersBeforePass
            (
                nLayersAtBndFace_
            );

            boolList nextFrontier
            (
                nLayersAtBndFace_.size(),
                false
            );

            forAll(v10kFrontier, bfI)
            {
                if( !v10kFrontier[bfI] )
                    continue;

                if
                (
                    bfI < 0
                 || bfI >= label(bFaces.size())
                 || bfI >= label(facePatch.size())
                )
                    continue;

                const label sourcePatch =
                    facePatch[bfI];

                const label sourceLayers =
                    layersBeforePass[bfI];

                const label neighbourCap =
                    sourceLayers + 2;

                const face& f =
                    bFaces[bfI];

                forAll(f, fpI)
                {
                    const label meshPtI =
                        f[fpI];

                    if
                    (
                        meshPtI < 0
                     || meshPtI >= label(bp.size())
                    )
                        continue;

                    const label bpI =
                        bp[meshPtI];

                    if
                    (
                        bpI < 0
                     || bpI >= label(pointFaces.size())
                    )
                        continue;

                    forAllRow(pointFaces, bpI, pfI)
                    {
                        const label nbfI =
                            pointFaces(bpI, pfI);

                        if
                        (
                            nbfI < 0
                         || nbfI >=
                            label(nLayersAtBndFace_.size())
                         || nbfI >= label(facePatch.size())
                         || nbfI == bfI
                        )
                            continue;

                        if
                        (
                            facePatch[nbfI]
                         != sourcePatch
                        )
                            continue;

                        // Preserve existing VT authority.
                        if
                        (
                            nbfI < label(vtFaceRing_.size())
                         && vtFaceRing_[nbfI] >= 0
                        )
                            continue;

                        if
                        (
                            layersBeforePass[nbfI]
                         <= neighbourCap
                        )
                            continue;

                        if
                        (
                            nLayersAtBndFace_[nbfI]
                         > neighbourCap
                        )
                        {
                            nLayersAtBndFace_[nbfI] =
                                neighbourCap;

                            nextFrontier[nbfI] =
                                true;

                            ++v10kRampUpdates;

                            if
                            (
                                !v10kRampAdjustedFace[nbfI]
                            )
                            {
                                v10kRampAdjustedFace[nbfI] =
                                    true;

                                ++v10kUniqueRampFacesAdjusted;
                            }

                            changedThisPass = true;
                        }
                    }
                }
            }

            v10kFrontier.transfer
            (
                nextFrontier
            );

            if( !changedThisPass )
            {
                v10kConverged = true;
                break;
            }
        }

        // --------------------------------------------------------------
        // Final constraint audit.
        // --------------------------------------------------------------
        label v10kUnequalAfter = 0;
        label v10kEligibleUnequalAfter = 0;
        label v10kProtectedUnequalAfter = 0;
        label v10kMaxDeltaAfter = 0;

        forAll(v10kPairBf0, pairI)
        {
            const label bf0 =
                v10kPairBf0[pairI];

            const label bf1 =
                v10kPairBf1[pairI];

            const label n0 =
                nLayersAtBndFace_[bf0];

            const label n1 =
                nLayersAtBndFace_[bf1];

            const label delta =
                (n0 >= n1) ? n0-n1 : n1-n0;

            if( delta <= 0 )
                continue;

            ++v10kUnequalAfter;

            v10kMaxDeltaAfter =
                Foam::max
                (
                    v10kMaxDeltaAfter,
                    delta
                );

            if( v10kPairEligible[pairI] )
                ++v10kEligibleUnequalAfter;
            else
                ++v10kProtectedUnequalAfter;
        }

        label v10kTotalLayerReduction = 0;
        label v10kChangedFaces = 0;
        label v10kMinFinalActiveLayers = labelMax;

        forAll(nLayersAtBndFace_, bfI)
        {
            if
            (
                nLayersAtBndFace_[bfI]
             < v10kLayersBeforeSync[bfI]
            )
            {
                ++v10kChangedFaces;

                v10kTotalLayerReduction +=
                    v10kLayersBeforeSync[bfI]
                  - nLayersAtBndFace_[bfI];
            }

            if( nLayersAtBndFace_[bfI] > 1 )
            {
                v10kMinFinalActiveLayers =
                    Foam::min
                    (
                        v10kMinFinalActiveLayers,
                        nLayersAtBndFace_[bfI]
                    );
            }
        }

        if( v10kMinFinalActiveLayers == labelMax )
            v10kMinFinalActiveLayers = 0;

        Info
            << "CFMITCH V10K CROSS_PATCH_SYNC:"
            << " candidateInterfaces="
            << v10kCandidateInterfaces
            << " protectedInterfaces="
            << v10kProtectedInterfaces
            << " unequalBefore="
            << v10kUnequalBefore
            << " eligibleUnequalBefore="
            << v10kEligibleUnequalBefore
            << " maxDeltaBefore="
            << v10kMaxDeltaBefore
            << " delta2="
            << v10kDelta2
            << " delta4="
            << v10kDelta4
            << " delta6="
            << v10kDelta6
            << " delta8="
            << v10kDelta8
            << " deltaOther="
            << v10kDeltaOther
            << " equalityPairUpdates="
            << v10kEqualityPairUpdates
            << " equalityFaceUpdates="
            << v10kEqualityFaceUpdates
            << " seamFacesLowered="
            << v10kUniqueSeamFacesLowered
            << " rampAdjustedFaces="
            << v10kUniqueRampFacesAdjusted
            << " rampUpdates="
            << v10kRampUpdates
            << " fixedPointPasses="
            << v10kFixedPointPasses
            << " maxPasses="
            << v10kMaxPasses
            << " changedFaces="
            << v10kChangedFaces
            << " totalLayerReduction="
            << v10kTotalLayerReduction
            << " minFinalActiveLayers="
            << v10kMinFinalActiveLayers
            << " unequalAfter="
            << v10kUnequalAfter
            << " eligibleUnequalAfter="
            << v10kEligibleUnequalAfter
            << " protectedUnequalAfter="
            << v10kProtectedUnequalAfter
            << " maxDeltaAfter="
            << v10kMaxDeltaAfter
            << " converged="
            << v10kConverged
            << endl;

        if
        (
            !v10kConverged
         || v10kEligibleUnequalAfter != 0
        )
        {
            refinementValid_ = false;

            FatalErrorIn
            (
                "refineBoundaryLayers::generateNewVertices()"
            )
                << "CFMITCH V10K cross-patch layer synchronization "
                << "failed to reach its fixed-point constraints."
                << " converged=" << v10kConverged
                << " eligibleUnequalAfter="
                << v10kEligibleUnequalAfter
                << " passes=" << v10kFixedPointPasses
                << " maxPasses=" << v10kMaxPasses
                << exit(FatalError);
        }
    }

    //- count the number of vertices for each split edge
    # ifdef USE_OMP
    const label nThreads = omp_get_max_threads();
    # else
    const label nThreads = 1;
    # endif

    // Most split edges belong to a single patch. Preserve their existing
    // grading. A shared edge adjoining a depth target needs one decision for
    // all its incident layers, independent of face and processor order.
    struct seamSizing
    {
        label firstPatch = -1;
        bool mixed = false, hasTarget = false, touchesUnlayered = false;
        scalar firstCap = VGREAT, fallbackRatio = 1, repairScale = 1;
    };
    const bool hasTargets = targetPatchRoles_.size() != 0;
    std::vector<seamSizing> seam(hasTargets ? splitEdges_.size() : 0);
    scalarList patchFirst(targetPatchRoles_.size(), globalMaxThicknessFirstLayer_);
    scalarList patchRatio(targetPatchRoles_.size(), globalThicknessRatio_);
    forAll(targetPatchRoles_, patchI)
    {
        const word& name = boundaries[patchI].patchName();
        const auto cap = maxThicknessForPatch_.find(name);
        const auto ratio = thicknessRatioForPatch_.find(name);
        if( cap != maxThicknessForPatch_.end() )
            patchFirst[patchI] = cap->second;
        if( ratio != thicknessRatioForPatch_.end() )
            patchRatio[patchI] = ratio->second;
    }
    auto includePatch = [&](const label seI, const label patchI)
    {
        seamSizing& s = seam[seI];
        if( targetPatchRoles_[patchI] == unlayered )
        {
            s.touchesUnlayered = true;
            return;
        }
        if( s.firstPatch < 0 )
            s.firstPatch = patchI;
        else if( s.firstPatch != patchI )
            s.mixed = true;
        s.hasTarget |= targetPatchRoles_[patchI] == targetedLayers;
        s.firstCap = Foam::min(s.firstCap, patchFirst[patchI]);
        s.fallbackRatio = Foam::max(s.fallbackRatio, patchRatio[patchI]);
    };

    boolList cappedEdge(splitEdges_.size(), false);
    # ifdef USE_OMP
    # pragma omp parallel num_threads(nThreads)
    # endif
    {
        //- start counting vertices at each thread
        # ifdef USE_OMP
        # pragma omp for schedule(static, 1)
        # endif
        forAll(splitEdges_, seI)
        {
            const edge& e = splitEdges_[seI];

            //- get the requested number of boundary layers
            label nLayers(1);
            scalar ratio(globalThicknessRatio_);
            scalar thickness(globalMaxThicknessFirstLayer_);
            bool overridenThickness(false);

            const label bpI = bp[e.start()];

            forAllRow(pointFaces, bpI, pfI)
            {
                const label bfI = pointFaces(bpI, pfI);
                const label pos = help::positionOfEdgeInFace(e, bFaces[bfI]);
                if( pos >= 0 )
                    continue;

                const word& patchName =
                    boundaries[facePatch[bfI]].patchName();

                if( hasTargets )
                    includePatch(seI, facePatch[bfI]);

                //- overrride the global value with the maximum number of layers
                //- at this edge
                nLayers = Foam::max(nLayers, nLayersAtBndFace_[bfI]);

                //- override with the maximum ratio
                const std::map<word, scalar>::const_iterator rIt =
                    thicknessRatioForPatch_.find(patchName);
                if( rIt != thicknessRatioForPatch_.end() )
                {
                    ratio = rIt->second;
                }

                //- override with the minimum thickness set for this edge
                const std::map<word, scalar>::const_iterator tIt =
                    maxThicknessForPatch_.find(patchName);
                if( tIt != maxThicknessForPatch_.end() )
                {
                    if( overridenThickness )
                    {
                        thickness = Foam::min(thickness, tIt->second);
                    }
                    else
                    {
                        thickness = tIt->second;
                        overridenThickness = true;
                    }
                }
            }

            // Option B split-edge cap: local gap-zone + loser-side check.
            // Checks BOTH edge endpoints (orientation-independent).
            // Uses mesh point labels (stable) + patch names (stable).
            // Only caps where edge touches gap action zone AND loser patch.
            // Minimum effective cap is 1 (ring0 already topology-suppressed).
            if( gapActionPoints_.size() > 0 && gapLoserPatchNames_.size() > 0 )
            {
                // Gap action points are always boundary surface points (e.start()).
                // Interior BL points (e.end()) are never in gapActionPoints_.
                const bool edgeInGap =
                    gapActionPoints_.found(e.start());
                if( edgeInGap )
                {
                    label edgeCap = -1;
                    forAllRow(pointFaces, bpI, pfI)
                    {
                        const label bfI = pointFaces(bpI, pfI);
                        if( bfI < 0 || bfI >= label(facePatch.size()) ) continue;
                        const word& pName =
                            boundaries[facePatch[bfI]].patchName();
                        bool isLoser = false;
                        forAll(gapLoserPatchNames_, pi)
                            if( gapLoserPatchNames_[pi] == pName )
                                { isLoser = true; break; }
                        if( !isLoser ) continue;
                        const label cap = Foam::max(label(1), gapRing1MaxLayers_);
                        edgeCap = (edgeCap < 0) ?
                            cap : Foam::min(edgeCap, cap);
                    }
                    if( edgeCap > 0 && edgeCap < nLayers )
                    {
                        nLayers = edgeCap;
                        cappedEdge[seI] = true;
                    }
                }
            }

            // BL/termination edge cap: reduce layer count at inlet/outlet junctions.
            // Checks BOTH endpoints. No patch-name check needed -- blTerminationEdgePoints_
            // already contains only BL/no-BL transition points by construction.
            // Default cap=3 means disabled (min(3,3)=3, no effect).
            // Start conservative: blTerminationRing1MaxLayers=2 reduces 3->2 only.
            if( blTerminationEdgePoints_.size() > 0
             && blTerminationRing1MaxLayers_ < 3 )
            {
                const bool edgeAtTermination =
                    blTerminationEdgePoints_.found(e.start())
                 || blTerminationEdgePoints_.found(e.end());
                if( edgeAtTermination )
                {
                    const label cap =
                        Foam::max(label(1), blTerminationRing1MaxLayers_);
                    if( cap < nLayers )
                    {
                        nLayers = cap;
                        cappedEdge[seI] = true;
                    }
                }
            }

            //- store the information
            if( hasTargets )
            {
                seamSizing& s = seam[seI];
                s.repairScale = forcedThicknessScaleAtEdge[seI];
                if( s.hasTarget && (s.mixed || s.touchesUnlayered) )
                {
                    thickness = s.firstCap;
                    ratio = s.fallbackRatio;
                }
            }
            firstLayerThickness[seI] = thickness;

            if( forcedThicknessScaleAtEdge[seI] < scalar(1.0) - SMALL )
                firstLayerThickness[seI] *= forcedThicknessScaleAtEdge[seI];

            thicknessRatio[seI] = ratio;
            nLayersAtEdge[seI] = nLayers;

            if( !specialMode_ )
            {
                nNodesAtEdge[seI] = nLayers + 1;
            }
            else
            {
                nNodesAtEdge[seI] = 3;
            }
        }
    }

    // -------------------------------------------------------------
    // CFMitch V5.4 HYBRID HEIGHT POLICY PRE-SMOOTH
    //
    // Preserve the effective requested first-layer height while avoiding
    // both pathological growth-ratio flattening and unnecessary layer loss.
    //
    // Policy priority:
    //
    //   1. preserve h1
    //   2. preserve nLayers when possible
    //   3. allow growth-ratio backoff to a preferred floor
    //   4. if that floor cannot fit, reduce nLayers
    //
    // Layer-count reductions happen HERE, before the already-existing
    // split-edge compatibility smoother.  This is important: neighboring
    // columns are therefore not left with uncontrolled layer-count cliffs.
    //
    // thicknessRatio is deliberately NOT modified here.  The exact final
    // effective ratio is solved later, after layer smoothing and MPI
    // reconciliation.
    // -------------------------------------------------------------

    const scalar cfmitchHybridMinGrowthRatio(1.15);

    // -------------------------------------------------------------
    // CFMitch V5.4b -- canonical topology / height-only PRE pass.
    //
    // IMPORTANT ARCHITECTURAL CONTRACT:
    //
    //   nLayersAtBndFace_ owns boundary-layer topology.
    //
    // nLayersAtEdge is derived support geometry for that topology and
    // must not independently reduce the number of intervals after the
    // face-layer plan has been solved.
    //
    // Previous V5.4 behaviour reduced nLayersAtEdge when the requested
    // h1 + growth ratio would not fit a hair at the preferred ratio
    // floor.  That created split rows shorter than the still-canonical
    // face topology, e.g.
    //
    //     face topology = 14
    //     split row     = 8 layers / 9 points
    //
    // generateNewFaces() then legitimately failed because canonical
    // face endpoints did not exist in the shortened split row.
    //
    // V5.4b therefore performs NO topology mutation here.
    //
    // Policy:
    //
    //   1. preserve canonical layer count
    //   2. preserve requested h1 when geometrically possible
    //   3. reduce growth ratio in POST
    //   4. preferred ratio floor 1.15 is soft
    //   5. if even r=1 cannot fit n*h1, downstream legacy placement
    //      may compress h1 for that exceptional edge
    // -------------------------------------------------------------
    // Split-edge layer-count compatibility smoothing.
    // Only runs when a cap actually reduced at least one split edge.
    // Prevents 3->1 or 3->2 isolated topology cliffs.
    // Does not propagate on geometries with intentional layer differences.
    {
        label nInitiallyCapped = 0;
        forAll(cappedEdge, seI)
            if( cappedEdge[seI] )
                ++nInitiallyCapped;

        if( nInitiallyCapped > 0 )
        {
            const label nSplitEdges = splitEdges_.size();
            bool changed = true;
            label nAdjusted = 0;
            label nPasses = 0;
            const label maxPasses = 20;

            while( changed && nPasses < maxPasses )
            {
                changed = false;
                ++nPasses;

                forAll(splitEdges_, seI)
                {
                    const edge& e = splitEdges_[seI];
                    const label nL = nLayersAtEdge[seI];

                    forAllRow(splitEdgesAtPoint_, e.start(), i)
                    {
                        const label seJ = splitEdgesAtPoint_(e.start(), i);
                        if( seJ == seI || seJ < 0 || seJ >= nSplitEdges )
                            continue;
                        if( nLayersAtEdge[seJ] > nL + 1 )
                        {
                            nLayersAtEdge[seJ] = nL + 1;
                            nNodesAtEdge[seJ] =
                                specialMode_ ? 3 : nLayersAtEdge[seJ] + 1;
                            changed = true;
                            ++nAdjusted;
                        }
                    }

                    forAllRow(splitEdgesAtPoint_, e.end(), i)
                    {
                        const label seJ = splitEdgesAtPoint_(e.end(), i);
                        if( seJ == seI || seJ < 0 || seJ >= nSplitEdges )
                            continue;
                        if( nLayersAtEdge[seJ] > nL + 1 )
                        {
                            nLayersAtEdge[seJ] = nL + 1;
                            nNodesAtEdge[seJ] =
                                specialMode_ ? 3 : nLayersAtEdge[seJ] + 1;
                            changed = true;
                            ++nAdjusted;
                        }
                    }
                }
            }

            Info << "Split-edge layer-count smoothing: "
                 << "initialCapped=" << nInitiallyCapped
                 << " adjusted=" << nAdjusted
                 << " passes=" << nPasses
                 << endl;
        }
    }

    if( Pstream::parRun() )
    {
        //- transfer the information over all processor for edges
        //- at inter-processor boundaries
        const labelLongList& globalEdgeLabel =
            mesh_.addressingData().globalEdgeLabel();
        const VRWGraph& edgeAtProcs = mesh_.addressingData().edgeAtProcs();
        const Map<label>& globalToLocal =
            mesh_.addressingData().globalToLocalEdgeAddressing();
        const DynList<label>& neiProcs = mesh_.addressingData().edgeNeiProcs();
        const edgeList& edges = mesh_.addressingData().edges();
        const VRWGraph& pointEdges = mesh_.addressingData().pointEdges();

        //- Resolve a BL split edge back to the corresponding mesh edge.
        //- Distributed reconciliation must never use -1 as an array index
        //- when an addressing lookup fails.
        const auto findMeshEdgeForSplitEdge =
        [&]
        (
            const edge& splitEdge
        ) -> label
        {
            const label startPoint = splitEdge.start();

            if
            (
                startPoint < 0
             || startPoint >= label(pointEdges.size())
            )
            {
                return -1;
            }

            forAllRow(pointEdges, startPoint, peI)
            {
                const label eI = pointEdges(startPoint, peI);

                if
                (
                    eI >= 0
                 && eI < label(edges.size())
                 && edges[eI] == splitEdge
                )
                {
                    return eI;
                }
            }

            return -1;
        };

        //- Resolve a mesh edge received from another processor back to
        //- this processor's local split-edge label.
        const auto findSplitEdgeForMeshEdge =
        [&]
        (
            const label edgeI
        ) -> label
        {
            if( edgeI < 0 || edgeI >= label(edges.size()) )
                return -1;

            const edge& meshEdge = edges[edgeI];
            const label startPoint = meshEdge.start();

            if
            (
                startPoint < 0
             || startPoint >= label(splitEdgesAtPoint_.size())
            )
            {
                return -1;
            }

            forAllRow(splitEdgesAtPoint_, startPoint, i)
            {
                const label seI =
                    splitEdgesAtPoint_(startPoint, i);

                if
                (
                    seI >= 0
                 && seI < label(splitEdges_.size())
                 && splitEdges_[seI] == meshEdge
                )
                {
                    return seI;
                }
            }

            return -1;
        };

        //- exchange point number of layers
        std::map<label, LongList<labelPair> > exchangeNumLayers;
        std::map<label, LongList<labelPair> > exchangeNumNodesAtEdge;
        std::map<label, LongList<labelledScalar> > exchangeThickness;
        std::map<label, LongList<labelledScalar> > exchangeRatio;
        std::map<label, LongList<labelPair> > exchangeTargetPatches;
        std::map<label, LongList<labelledScalar> > exchangeTargetScale;
        forAll(neiProcs, i)
        {
            exchangeNumNodesAtEdge.insert
            (
                std::make_pair(neiProcs[i], LongList<labelPair>())
            );
            exchangeNumLayers.insert
            (
                std::make_pair(neiProcs[i], LongList<labelPair>())
            );
            exchangeThickness.insert
            (
                std::make_pair(neiProcs[i], LongList<labelledScalar>())
            );
            exchangeRatio.insert
            (
                std::make_pair(neiProcs[i], LongList<labelledScalar>())
            );
            if( hasTargets )
            {
                exchangeTargetPatches.insert(std::make_pair(neiProcs[i], LongList<labelPair>()));
                exchangeTargetScale.insert(std::make_pair(neiProcs[i], LongList<labelledScalar>()));
            }
        }

        //- exchange the number of layers
        forAll(splitEdges_, seI)
        {
            const edge& se = splitEdges_[seI];

            const label edgeI =
                findMeshEdgeForSplitEdge(se);

            if
            (
                edgeI < 0
             || edgeI >= label(globalEdgeLabel.size())
             || edgeI >= label(edgeAtProcs.size())
            )
            {
                refinementValid_ = false;

                FatalErrorIn
                (
                    "refineBoundaryLayers::generateNewVertices()"
                )
                    << "MPI split-edge reconciliation could not map "
                    << "local split edge " << seI
                    << " edge=" << se
                    << " to valid mesh-edge addressing."
                    << " edgeI=" << edgeI
                    << " edges=" << edges.size()
                    << " globalEdgeLabel=" << globalEdgeLabel.size()
                    << " edgeAtProcs=" << edgeAtProcs.size()
                    << exit(FatalError);
            }

            const label geI = globalEdgeLabel[edgeI];

            if( globalToLocal.found(geI) )
            {
                forAllRow(edgeAtProcs, edgeI, i)
                {
                    const label neiProc = edgeAtProcs(edgeI, i);

                    if( neiProc == Pstream::myProcNo() )
                        continue;

                    if( hasTargets )
                    {
                        // A processor may own faces from only one side of
                        // the seam. Physical patch IDs are shared across
                        // ranks; contribute the same eligible faces as above.
                        exchangeTargetScale[neiProc].append(labelledScalar(geI, seam[seI].repairScale));
                        const label root = bp[se.start()];
                        forAllRow(pointFaces, root, pfI)
                        {
                            const label bfI = pointFaces(root, pfI);
                            const label patchI = facePatch[bfI];
                            if( help::positionOfEdgeInFace(se, bFaces[bfI]) < 0 )
                                exchangeTargetPatches[neiProc].append(labelPair(geI, patchI));
                        }
                    }
                    exchangeNumNodesAtEdge[neiProc].append
                    (
                        labelPair(geI, nNodesAtEdge[seI])
                    );
                    exchangeNumLayers[neiProc].append
                    (
                        labelPair(geI, nLayersAtEdge[seI])
                    );
                    exchangeThickness[neiProc].append
                    (
                        labelledScalar(geI, firstLayerThickness[seI])
                    );
                    exchangeRatio[neiProc].append
                    (
                        labelledScalar(geI, thicknessRatio[seI])
                    );
                }
            }
        }

        //- exchange number of nodes at split edge
        LongList<labelPair> receivedNumLayers;
        help::exchangeMap(exchangeNumNodesAtEdge, receivedNumLayers);

        forAll(receivedNumLayers, i)
        {
            const labelPair& lp = receivedNumLayers[i];
            if( !globalToLocal.found(lp.first()) ) continue;
            const label eI = globalToLocal[lp.first()];
            const label seI =
                findSplitEdgeForMeshEdge(eI);

            if
            (
                seI < 0
             || seI >= label(nNodesAtEdge.size())
            )
            {
                refinementValid_ = false;

                FatalErrorIn
                (
                    "refineBoundaryLayers::generateNewVertices()"
                )
                    << "MPI node-count reconciliation could not map "
                    << "global edge " << lp.first()
                    << " localEdge=" << eI
                    << " to a valid local split edge."
                    << " splitEdge=" << seI
                    << exit(FatalError);
            }

            nNodesAtEdge[seI] =
                std::max(nNodesAtEdge[seI], lp.second());
        }

        //- exchange number of layers
        receivedNumLayers.clear();
        help::exchangeMap(exchangeNumLayers, receivedNumLayers);

        forAll(receivedNumLayers, i)
        {
            const labelPair& lp = receivedNumLayers[i];
            if( !globalToLocal.found(lp.first()) ) continue;
            const label eI = globalToLocal[lp.first()];
            const label seI =
                findSplitEdgeForMeshEdge(eI);

            if
            (
                seI < 0
             || seI >= label(nLayersAtEdge.size())
            )
            {
                refinementValid_ = false;

                FatalErrorIn
                (
                    "refineBoundaryLayers::generateNewVertices()"
                )
                    << "MPI layer-count reconciliation could not map "
                    << "global edge " << lp.first()
                    << " localEdge=" << eI
                    << " to a valid local split edge."
                    << " splitEdge=" << seI
                    << exit(FatalError);
            }

            nLayersAtEdge[seI] =
                std::max(nLayersAtEdge[seI], lp.second());
        }

        //- exchange thickness ratio
        LongList<labelledScalar> receivedScalar;
        help::exchangeMap(exchangeRatio, receivedScalar);

        forAll(receivedScalar, i)
        {
            const labelledScalar& ls = receivedScalar[i];
            if( !globalToLocal.found(ls.scalarLabel()) ) continue;
            const label eI =
                globalToLocal[ls.scalarLabel()];
            const label seI =
                findSplitEdgeForMeshEdge(eI);

            if
            (
                seI < 0
             || seI >= label(thicknessRatio.size())
            )
            {
                refinementValid_ = false;

                FatalErrorIn
                (
                    "refineBoundaryLayers::generateNewVertices()"
                )
                    << "MPI growth-ratio reconciliation could not map "
                    << "global edge " << ls.scalarLabel()
                    << " localEdge=" << eI
                    << " to a valid local split edge."
                    << " splitEdge=" << seI
                    << exit(FatalError);
            }

            thicknessRatio[seI] =
                std::max(thicknessRatio[seI], ls.value());
        }

        //- exchange maximum thickness of the first layer
        receivedScalar.clear();
        help::exchangeMap(exchangeThickness, receivedScalar);

        forAll(receivedScalar, i)
        {
            const labelledScalar& ls = receivedScalar[i];
            if( !globalToLocal.found(ls.scalarLabel()) ) continue;
            const label eI =
                globalToLocal[ls.scalarLabel()];
            const label seI =
                findSplitEdgeForMeshEdge(eI);

            if
            (
                seI < 0
             || seI >= label(firstLayerThickness.size())
            )
            {
                refinementValid_ = false;

                FatalErrorIn
                (
                    "refineBoundaryLayers::generateNewVertices()"
                )
                    << "MPI first-layer-thickness reconciliation "
                    << "could not map global edge "
                    << ls.scalarLabel()
                    << " localEdge=" << eI
                    << " to a valid local split edge."
                    << " splitEdge=" << seI
                    << exit(FatalError);
            }

            firstLayerThickness[seI] =
                std::min(firstLayerThickness[seI], ls.value());
        }
        if( hasTargets )
        {
            LongList<labelPair> patchContributions;
            help::exchangeMap(exchangeTargetPatches, patchContributions);
            forAll(patchContributions, i)
            {
                const labelPair& hit = patchContributions[i];
                if( !globalToLocal.found(hit.first()) )
                    continue;
                const label seI = findSplitEdgeForMeshEdge(globalToLocal[hit.first()]);
                if( seI < 0 || seI >= label(seam.size())
                 || hit.second() < 0 || hit.second() >= targetPatchRoles_.size() )
                    FatalErrorIn("refineBoundaryLayers::generateNewVertices")
                        << "Invalid shared target edge or boundary patch " << hit
                        << exit(FatalError);
                includePatch(seI, hit.second());
            }
            receivedScalar.clear();
            help::exchangeMap(exchangeTargetScale, receivedScalar);
            forAll(receivedScalar, i)
            {
                const labelledScalar& hit = receivedScalar[i];
                if( !globalToLocal.found(hit.scalarLabel()) )
                    continue;
                const label seI = findSplitEdgeForMeshEdge(globalToLocal[hit.scalarLabel()]);
                if( seI < 0 || seI >= label(seam.size()) )
                    FatalErrorIn("refineBoundaryLayers::generateNewVertices")
                        << "Invalid shared repair-scale edge " << hit.scalarLabel() << exit(FatalError);
                seam[seI].repairScale = Foam::min(seam[seI].repairScale, hit.value());
            }
        }
    }

    if( hasTargets )
        forAll(splitEdges_, seI)
        {
            const seamSizing& s = seam[seI];
            if( !s.hasTarget || (!s.mixed && !s.touchesUnlayered) )
                continue;
            // The old unscoped cap/ratio may include excluded wall faces.
            // Rebuild both from participating patches; structural repair
            // scales remain independent of which side supplied a patch cap.
            scalar& cap = firstLayerThickness[seI];
            cap = s.firstCap * s.repairScale;
            thicknessRatio[seI] = s.fallbackRatio;
            // A single eligible side keeps the ratio it would have alone.
            // Fit a genuinely shared layered edge to its achieved span and
            // canonical count after processor reconciliation. Fit the
            // unscaled patch specification so reducing the repair cap does
            // not increase the requested growth and undo the local backoff.
            if( s.mixed && s.firstCap < 0.5*GREAT && nLayersAtEdge[seI] > 1 )
                thicknessRatio[seI] = layerCellRows::patchSizing::growthRatio
                (
                    mag(splitEdges_[seI].vec(points)), nLayersAtEdge[seI],
                    Foam::max(s.firstCap, SMALL)
                );
        }

    // -------------------------------------------------------------
    // CFMitch V5.4b CANONICAL HEIGHT POLICY POST-MPI
    //
    // Layer topology remains owned by the canonical face-layer plan.
    // Any pre-existing edge compatibility handling and processor-boundary
    // reconciliation have now completed.
    //
    // Solve the final largest fitting growth ratio while preserving the
    // effective first-layer height and canonical supporting layer count.
    //
    // Preferred lower bound is cfmitchHybridMinGrowthRatio.  If a shared
    // edge or other reconciliation unexpectedly requires a lower value,
    // first-layer preservation wins and the below-floor recovery is
    // reported explicitly.
    // -------------------------------------------------------------
    if( cfmitchPlanner.plannerEnabled() && !specialMode_ )
    {
        label nPostAudited(0);
        label nPostUnchanged(0);
        label nPostRatioReduced(0);
        label nPostBelowFloorRecovery(0);
        label nPostCannotPreserveH1(0);
        label nPostInvalid(0);

        label nEffLt110(0);
        label nEff110To115(0);
        label nEff115To120(0);
        label nEff120To130(0);
        label nEff130To140(0);
        label nEffGe140(0);

        scalar minEffectiveRatio(GREAT);
        scalar maxEffectiveRatio(-GREAT);

        # ifdef USE_OMP
        # pragma omp parallel for num_threads(edgeThreads) schedule(static) \
            reduction(+: nPostAudited, nPostUnchanged, nPostRatioReduced, nPostBelowFloorRecovery, \
                nPostCannotPreserveH1, nPostInvalid, nEffLt110, nEff110To115, nEff115To120, nEff120To130, \
                nEff130To140, nEffGe140) \
            reduction(min: minEffectiveRatio) reduction(max: maxEffectiveRatio)
        # endif
        forAll(splitEdges_, seI)
        {
            const edge& e = splitEdges_[seI];

            const scalar h1 = firstLayerThickness[seI];
            const scalar requestedRatio = thicknessRatio[seI];
            const label nLayers = nLayersAtEdge[seI];

            if
            (
                h1 <= SMALL
             || h1 > 1e-3*GREAT      // maxFirstLayerThickness not set: the sums would overflow
             || nLayers <= 0
             || e.start() < 0
             || e.end() < 0
             || e.start() >= label(points.size())
             || e.end() >= label(points.size())
            )
            {
                ++nPostInvalid;
                continue;
            }

            const scalar hairLength =
                mag(points[e.end()] - points[e.start()]);

            if( hairLength <= SMALL )
            {
                ++nPostInvalid;
                continue;
            }

            ++nPostAudited;

            scalar requestedSum(1.0);
            scalar requestedTerm(1.0);

            for(label layerI=1; layerI<nLayers; ++layerI)
            {
                requestedTerm *= requestedRatio;
                requestedSum += requestedTerm;
            }

            const scalar requestedTotal =
                h1 * requestedSum;

            const scalar fitTol =
                scalar(1e-10)
              * Foam::max(hairLength, requestedTotal);

            if( requestedTotal <= hairLength + fitTol )
            {
                ++nPostUnchanged;
                continue;
            }

            const scalar minimumTotal =
                scalar(nLayers) * h1;

            if( minimumTotal > hairLength + fitTol )
            {
                // Final reconciled layer count cannot preserve h1 even at
                // r=1.  Keep legacy behaviour for this edge and expose it.
                ++nPostCannotPreserveH1;
                continue;
            }

            const scalar preferredFloor =
                Foam::max
                (
                    scalar(1.0),
                    Foam::min
                    (
                        requestedRatio,
                        cfmitchHybridMinGrowthRatio
                    )
                );

            // Determine whether the preferred floor still fits after all
            // smoothing/MPI reconciliation.
            scalar floorSum(1.0);
            scalar floorTerm(1.0);

            for(label layerI=1; layerI<nLayers; ++layerI)
            {
                floorTerm *= preferredFloor;
                floorSum += floorTerm;
            }

            scalar lo(preferredFloor);
            scalar hi(requestedRatio);

            if( h1 * floorSum > hairLength + fitTol )
            {
                // Unexpected but recoverable.  Preserve h1, even if doing
                // so requires dropping below the preferred growth floor.
                lo = scalar(1.0);
                hi = preferredFloor;
                ++nPostBelowFloorRecovery;
            }

            // Largest fitting ratio.
            for(label iter=0; iter<60; ++iter)
            {
                const scalar mid =
                    scalar(0.5) * (lo + hi);

                scalar candidateSum(1.0);
                scalar candidateTerm(1.0);

                for(label layerI=1; layerI<nLayers; ++layerI)
                {
                    candidateTerm *= mid;
                    candidateSum += candidateTerm;
                }

                if( h1 * candidateSum <= hairLength )
                    lo = mid;
                else
                    hi = mid;
            }

            scalar effectiveRatio = lo;

            effectiveRatio =
                Foam::max
                (
                    scalar(1.0),
                    Foam::min(requestedRatio, effectiveRatio)
                );

            thicknessRatio[seI] = effectiveRatio;

            ++nPostRatioReduced;

            minEffectiveRatio =
                Foam::min(minEffectiveRatio, effectiveRatio);

            maxEffectiveRatio =
                Foam::max(maxEffectiveRatio, effectiveRatio);

            if( effectiveRatio < scalar(1.10) )
                ++nEffLt110;
            else if( effectiveRatio < scalar(1.15) )
                ++nEff110To115;
            else if( effectiveRatio < scalar(1.20) )
                ++nEff115To120;
            else if( effectiveRatio < scalar(1.30) )
                ++nEff120To130;
            else if( effectiveRatio < scalar(1.40) )
                ++nEff130To140;
            else
                ++nEffGe140;
        }

        Info << "CFMITCH V5.4b CANONICAL HEIGHT POST:"
             << " audited=" << nPostAudited
             << " unchanged=" << nPostUnchanged
             << " ratioReduced=" << nPostRatioReduced
             << " belowFloorRecovery=" << nPostBelowFloorRecovery
             << " cannotPreserveH1=" << nPostCannotPreserveH1
             << " invalid=" << nPostInvalid;

        if( nPostRatioReduced > 0 )
        {
            Info << " minEffectiveRatio=" << minEffectiveRatio
                 << " maxEffectiveRatio=" << maxEffectiveRatio
                 << " r_lt1.10=" << nEffLt110
                 << " r_1.10_1.15=" << nEff110To115
                 << " r_1.15_1.20=" << nEff115To120
                 << " r_1.20_1.30=" << nEff120To130
                 << " r_1.30_1.40=" << nEff130To140
                 << " r_ge1.40=" << nEffGe140;
        }

        Info << endl;
    }

    //- the first new point of each split edge, in the order of the edges
    //  (an edge of no length gets none: see below; the room for its points
    //  is left at the end)
    label numPoints = points.size();
    std::vector<label> firstNewPoint(splitEdges_.size() + 1, 0);
    const label nPointsBefore = points.size();
    {
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(edgeThreads) schedule(static) reduction(+: numPoints)
        # endif
        forAll(splitEdges_, seI)
        {
            const label nNew = nNodesAtEdge[seI] - 2;
            numPoints += nNew;
            firstNewPoint[seI + 1] = mag(splitEdges_[seI].vec(points)) < 1000.0*SMALL ? label(0) : nNew;
        }
        runningSums(firstNewPoint, 1, splitEdges_.size());
    }

    //- allocate the space in a graph storing ids of points on a split edge
    newVerticesForSplitEdge_.setSizeAndRowSize(nNodesAtEdge);

    points.setSize(numPoints);

    # ifdef DEBUGLayer
    Info << "Generating split vertices" << endl;
    # endif

    //- generate vertices on split edges
    {
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(edgeThreads) schedule(static)
        # endif
        forAll(splitEdges_, seI)
        {
            label nPoints = nPointsBefore + firstNewPoint[seI];
            const edge& e = splitEdges_[seI];

            const vector v = e.vec(points);
            const scalar magv = mag(v);

            const label nLayers = newVerticesForSplitEdge_.sizeOfRow(seI) - 1;

            scalar firstThickness = magv / nLayersAtEdge[seI];
            if( thicknessRatio[seI] > (1. + SMALL) )
            {
                firstThickness =
                    magv /
                    (
                        (1 - Foam::pow(thicknessRatio[seI], nLayersAtEdge[seI]))
                        / (1.0 - thicknessRatio[seI])
                    );

                # ifdef DEBUGLayer
                Pout << "Generating vertices at split edge "
                     << " start point " << points[e.start()]
                     << " end point " << points[e.end()] << endl;
                Pout << "Edge length " << magv << endl;
                Pout << "Thickness of the first layer "
                     << firstThickness << endl;
                # endif
            }

            //- the growth ratio used to place the points of this edge
            scalar placeRatio = thicknessRatio[seI];

            if
            (
                stretchCappedLayers_
             && !specialMode_
             && nLayersAtEdge[seI] > 1
             && magv > 1000.0*SMALL
             && Foam::max(firstLayerThickness[seI], SMALL) < firstThickness
            )
            {
                //- maxFirstLayerThickness limits the first layer: with the
                //- requested ratio the layers would not fill the edge and
                //- the last one would take the remainder. Find the ratio
                //- r > requested with h1*(r^n - 1)/(r - 1) = edge length
                const scalar h1 = Foam::max(firstLayerThickness[seI], SMALL);
                const label n = nLayersAtEdge[seI];
                const scalar target = magv / h1;

                scalar lo = Foam::max(thicknessRatio[seI], scalar(1.0));
                scalar hi = Foam::max(scalar(2.0), lo);
                label guard(0);
                while
                (
                    (Foam::pow(hi, n) - 1.0) / (hi - 1.0) < target
                 && guard++ < 60
                )
                    hi *= 2.0;

                for(label it=0;it<60;++it)
                {
                    const scalar mid = 0.5 * (lo + hi);
                    const scalar sum =
                        (mid > 1.0 + SMALL) ?
                        (Foam::pow(mid, n) - 1.0) / (mid - 1.0) : scalar(n);

                    if( sum < target )
                        lo = mid;
                    else
                        hi = mid;
                }

                placeRatio = 0.5 * (lo + hi);

                //- a ratio above 2 is of no use to a solver: stop there and
                //- let the last layer take what is then left
                placeRatio =
                    Foam::min
                    (
                        placeRatio,
                        Foam::max(scalar(2.0), thicknessRatio[seI])
                    );
            }

            firstThickness =
                Foam::min
                (
                    Foam::max(firstLayerThickness[seI], SMALL),
                    firstThickness
                );

            if( specialMode_ )
            {
                scalar t = firstThickness;

                for(label i=1;i<nLayersAtEdge[seI]-1;++i)
                    t += firstThickness * Foam::pow(thicknessRatio[seI], i);

                firstThickness = t;
            }

            //- generate vertices for this edge
            newVerticesForSplitEdge_(seI, 0) = e.start();

            // C3: degenerate hair edge (zero-length, BL/BL junction point)
            // Force all intermediate vertices to surface point to produce
            // clean zero-height wedge topology instead of machine-epsilon cells
            if( magv < 1000.0*SMALL )
            {
                for(label pI=1;pI<nLayers;++pI)
                    newVerticesForSplitEdge_(seI, pI) = e.start();
                // the row still ends at the edge's own end point (a second
                // label at the same position): writing the start point
                // there made every lookup of the end point fail, which
                // rejected the split of the whole mesh
                newVerticesForSplitEdge_(seI, nLayers) = e.end();
                continue;
            }

            scalar param = firstThickness;
            const vector vec = v / (magv + VSMALL);

            for(label pI=1;pI<nLayers;++pI)
            {
                //- generate the new vertex
                const point newP = points[e.start()] + param * vec;

                # ifdef DEBUGLayer
                Pout << "Split edge " << seI << " edge points " << e
                    << " start point " << points[e.start()]
                    << " end point " << points[e.end()]
                    << " param " << param
                    << " new point " << nPoints
                    << " has coordinates " << newP << endl;
                # endif

                param += firstThickness * Foam::pow(placeRatio, pI);

                newVerticesForSplitEdge_(seI, pI) = nPoints;
                points[nPoints++] = newP;
            }

            newVerticesForSplitEdge_(seI, nLayers) = e.end();
        }
    }

    // -------------------------------------------------------------
    // CFMitch V5.4 placement audit.
    //
    // Behaviour-neutral.  Measure the ACTUAL coordinates produced by
    // split-edge subdivision after all h1/ratio/layer-count policy has
    // completed.  This distinguishes planner intent from placed geometry.
    // -------------------------------------------------------------
    // (goes over all layer edges: for the diagnostic log only)
    if( cfmitchPlanner.plannerEnabled() && !specialMode_ && diagnosticLog::verbose() )
    {
        label nPlacementAudited(0);
        label nPlacementInvalid(0);
        label nPlacementZero(0);

        label nH1Ge095(0);
        label nH1075To095(0);
        label nH1050To075(0);
        label nH1025To050(0);
        label nH1Lt025(0);

        label nL1(0);
        label nL2To3(0);
        label nL4To6(0);
        label nL7To9(0);
        label nL10To13(0);
        label nL14(0);
        label nLGt14(0);

        scalar minRequestedH1(GREAT);
        scalar maxRequestedH1(-GREAT);
        scalar minActualH1(GREAT);
        scalar maxActualH1(-GREAT);
        scalar minActualOverRequested(GREAT);
        scalar maxActualOverRequested(-GREAT);

        scalar minHair(GREAT);
        scalar maxHair(-GREAT);

        label nPrinted(0);

        forAll(splitEdges_, seI)
        {
            const edge& e = splitEdges_[seI];

            const label rowSize =
                newVerticesForSplitEdge_.sizeOfRow(seI);

            if
            (
                rowSize < 2
             || e.start() < 0
             || e.end() < 0
             || e.start() >= label(points.size())
             || e.end() >= label(points.size())
            )
            {
                ++nPlacementInvalid;
                continue;
            }

            const label firstPoint =
                newVerticesForSplitEdge_(seI, 1);

            if
            (
                firstPoint < 0
             || firstPoint >= label(points.size())
            )
            {
                ++nPlacementInvalid;
                continue;
            }

            const scalar requestedH1 =
                firstLayerThickness[seI];

            if( requestedH1 <= SMALL || requestedH1 > 1e-3*GREAT )
            {
                ++nPlacementInvalid;
                continue;
            }

            const scalar actualH1 =
                mag
                (
                    points[firstPoint]
                  - points[e.start()]
                );

            const scalar hairLength =
                mag
                (
                    points[e.end()]
                  - points[e.start()]
                );

            const label placedLayers = rowSize - 1;

            const scalar h1Ratio =
                actualH1 / requestedH1;

            ++nPlacementAudited;

            minRequestedH1 =
                Foam::min(minRequestedH1, requestedH1);
            maxRequestedH1 =
                Foam::max(maxRequestedH1, requestedH1);

            minActualH1 =
                Foam::min(minActualH1, actualH1);
            maxActualH1 =
                Foam::max(maxActualH1, actualH1);

            minActualOverRequested =
                Foam::min(minActualOverRequested, h1Ratio);
            maxActualOverRequested =
                Foam::max(maxActualOverRequested, h1Ratio);

            minHair =
                Foam::min(minHair, hairLength);
            maxHair =
                Foam::max(maxHair, hairLength);

            if( actualH1 <= SMALL )
                ++nPlacementZero;

            if( h1Ratio >= scalar(0.95) )
                ++nH1Ge095;
            else if( h1Ratio >= scalar(0.75) )
                ++nH1075To095;
            else if( h1Ratio >= scalar(0.50) )
                ++nH1050To075;
            else if( h1Ratio >= scalar(0.25) )
                ++nH1025To050;
            else
                ++nH1Lt025;

            if( placedLayers <= 1 )
                ++nL1;
            else if( placedLayers <= 3 )
                ++nL2To3;
            else if( placedLayers <= 6 )
                ++nL4To6;
            else if( placedLayers <= 9 )
                ++nL7To9;
            else if( placedLayers <= 13 )
                ++nL10To13;
            else if( placedLayers == 14 )
                ++nL14;
            else
                ++nLGt14;

            // Print a small deterministic sample of genuine BL columns.
            if
            (
                nPrinted < 30
             && placedLayers >= 7
            )
            {
                ++nPrinted;

                DiagInfo << "CFMITCH V5.4 H1DIAG:"
                     << " se=" << seI
                     << " requestedH1=" << requestedH1
                     << " actualH1=" << actualH1
                     << " actualOverRequested=" << h1Ratio
                     << " ratio=" << thicknessRatio[seI]
                     << " nLayers=" << nLayersAtEdge[seI]
                     << " rowLayers=" << placedLayers
                     << " hair=" << hairLength
                     << endl;
            }
        }

        Info << "CFMITCH V5.4 PLACEMENT AUDIT:"
             << " audited=" << nPlacementAudited
             << " invalid=" << nPlacementInvalid
             << " zeroH1=" << nPlacementZero
             << " h1_ge0.95=" << nH1Ge095
             << " h1_0.75_0.95=" << nH1075To095
             << " h1_0.50_0.75=" << nH1050To075
             << " h1_0.25_0.50=" << nH1025To050
             << " h1_lt0.25=" << nH1Lt025
             << " layers1=" << nL1
             << " layers2to3=" << nL2To3
             << " layers4to6=" << nL4To6
             << " layers7to9=" << nL7To9
             << " layers10to13=" << nL10To13
             << " layers14=" << nL14
             << " layersGt14=" << nLGt14;

        if( nPlacementAudited > 0 )
        {
            Info << " minRequestedH1=" << minRequestedH1
                 << " maxRequestedH1=" << maxRequestedH1
                 << " minActualH1=" << minActualH1
                 << " maxActualH1=" << maxActualH1
                 << " minActualOverRequested="
                 << minActualOverRequested
                 << " maxActualOverRequested="
                 << maxActualOverRequested
                 << " minHair=" << minHair
                 << " maxHair=" << maxHair;
        }

        Info << endl;
    }

    // -------------------------------------------------------------
    // CFMitch face-topology authority audit.
    //
    // Behaviour-neutral.
    //
    // nLayersAtBndFace_ is the layer-count field consumed downstream by
    // generateNewFaces()/generateNewCellsPrism().  Report its distribution
    // by patch after split-edge geometry has been generated.
    // -------------------------------------------------------------
    // (the diagnostic log only: it goes over all wall faces for every patch, half a second with 700 patches)
    if( cfmitchPlanner.plannerEnabled() && !specialMode_ && diagnosticLog::verbose() )
    {
        const meshSurfaceEngine& topoMse =
            surfaceEngine();

        const labelList& topoFacePatch =
            topoMse.boundaryFacePatches();

        const PtrList<boundaryPatch>& topoBoundaries =
            mesh_.boundaries();

        label g0(0), g1(0), g2(0), g3to6(0);
        label g7to9(0), g10to13(0), g14(0), gGt14(0);
        label gInvalid(0);

        forAll(nLayersAtBndFace_, bfI)
        {
            const label n = nLayersAtBndFace_[bfI];

            if( n <= 0 ) ++g0;
            else if( n == 1 ) ++g1;
            else if( n == 2 ) ++g2;
            else if( n <= 6 ) ++g3to6;
            else if( n <= 9 ) ++g7to9;
            else if( n <= 13 ) ++g10to13;
            else if( n == 14 ) ++g14;
            else ++gGt14;

            if
            (
                bfI < 0
             || bfI >= label(topoFacePatch.size())
             || topoFacePatch[bfI] < 0
             || topoFacePatch[bfI] >= label(topoBoundaries.size())
            )
                ++gInvalid;
        }

        Info
            << "CFMITCH FACE TOPOLOGY AUTHORITY:"
            << " faces=" << nLayersAtBndFace_.size()
            << " n0=" << g0
            << " n1=" << g1
            << " n2=" << g2
            << " n3to6=" << g3to6
            << " n7to9=" << g7to9
            << " n10to13=" << g10to13
            << " n14=" << g14
            << " nGt14=" << gGt14
            << " invalidPatchRefs=" << gInvalid
            << endl;

        forAll(topoBoundaries, patchI)
        {
            label p0(0), p1(0), p2(0), p3to6(0);
            label p7to9(0), p10to13(0), p14(0), pGt14(0);
            label total(0);

            forAll(nLayersAtBndFace_, bfI)
            {
                if
                (
                    bfI >= label(topoFacePatch.size())
                 || topoFacePatch[bfI] != patchI
                )
                    continue;

                ++total;

                const label n = nLayersAtBndFace_[bfI];

                if( n <= 0 ) ++p0;
                else if( n == 1 ) ++p1;
                else if( n == 2 ) ++p2;
                else if( n <= 6 ) ++p3to6;
                else if( n <= 9 ) ++p7to9;
                else if( n <= 13 ) ++p10to13;
                else if( n == 14 ) ++p14;
                else ++pGt14;
            }

            if( total > 0 )
            {
                DiagInfo
                    << "CFMITCH FACE TOPOLOGY PATCH:"
                    << " patch="
                    << topoBoundaries[patchI].patchName()
                    << " faces=" << total
                    << " n0=" << p0
                    << " n1=" << p1
                    << " n2=" << p2
                    << " n3to6=" << p3to6
                    << " n7to9=" << p7to9
                    << " n10to13=" << p10to13
                    << " n14=" << p14
                    << " nGt14=" << pGt14
                    << endl;
            }
        }
    }

    if( specialMode_ )
    {
        //- set the number of layers to 2
        forAll(nLayersAtBndFace_, bfI)
            if( nLayersAtBndFace_[bfI] > 1 )
                nLayersAtBndFace_[bfI] = 2;
    }

    # ifdef DEBUGLayer
    for(label procI=0;procI<Pstream::nProcs();++procI)
    {
        if( procI == Pstream::myProcNo() )
        {
            forAll(splitEdges_, seI)
            {
                Pout << "\nSplit edge " << seI << " nodes " << splitEdges_[seI]
                    << " coordinates " << points[splitEdges_[seI][0]]
                    << " " << points[splitEdges_[seI][1]]
                    << " has new points "
                    << newVerticesForSplitEdge_[seI] << endl;

                forAllRow(newVerticesForSplitEdge_, seI, i)
                    Pout << "Point " << i << " on edge ha coordinates "
                         << points[newVerticesForSplitEdge_(seI, i)] << endl;
            }
        }

        returnReduce(1, sumOp<label>());
    }

    Info << "Finished generating vertices at split edges" << endl;
    //::exit(1);
    # endif
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
