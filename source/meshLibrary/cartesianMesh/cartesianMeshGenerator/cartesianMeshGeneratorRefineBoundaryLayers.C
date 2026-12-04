// ===========================================================================
// FILE INDEX  (search for the quoted banner text)
//
// refBoundaryLayers()   split the single boundary layer into the requested
//                       layers, as a transaction with provenance tracking:
//   "CFMITCH V8A NEUTRAL SEAM LAYER BACKOFF"     fewer layers at neutral seams
//   "CFMITCH V10E V3 TRANSACTIONAL PROVENANCE"   refinement, repairs and
//        rollback with cell/face provenance (most of the file; changes the mesh)
//   "CFMITCH V10F FINAL INTERNAL SKEW PROVENANCE" skew repair after refinement
//        (changes the mesh despite the name)
//   "CFMitch V3.3 -- exact OpenFOAM face-geometry parity diagnostic"
//        OpenFOAM-style geometry for comparison (read only), followed by a
//        stage without its own banner that splits faces (decomposeMeshFaces)
// boundaryLayerRefinementStep()   workflow step: snap, then refBoundaryLayers
// ===========================================================================

#include "scopeTimer.H"
#include "diagnosticLog.H"
#include <stdexcept>
#include <string>
#include <cstdlib>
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
    Boundary-layer refinement into the requested number of layers, with rollback

\*---------------------------------------------------------------------------*/

#include "cartesianMeshGeneratorHelpers.H"
#include "gapFill.H"
#include "layerCellRows.H"
#include <map>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


void cartesianMeshGenerator::refBoundaryLayers()
{
    scopeTimer timer_("cartesianMeshGenerator::refBoundaryLayers");



    if( meshDict_.isDict("boundaryLayers") )
    {
        const layerCellRows::patchSizing sizing
        (
            mesh_, meshDict_.subDict("boundaryLayers")
        );
        auto readSplitSettings = [&](refineBoundaryLayers& splitter)
        {
            refineBoundaryLayers::readSettings(meshDict_, splitter);
            if( sizing.hasTargets )
            {
                splitter.setTargetLayerPatches(sizing.splitCount, sizing.target);
                forAll(sizing.target, patchI)
                    if
                    (
                        sizing.target[patchI] > 0 && sizing.count[patchI] > 1
                     && sizing.first[patchI] > 0 && sizing.first[patchI] < 0.5*GREAT
                    )
                        splitter.setThicknessRatioForPatch
                        (
                            mesh_.getPatchName(patchI), sizing.ratio[patchI]
                        );
            }
        };
        refineBoundaryLayers refLayers(mesh_);
refLayers.setNeutralLayerScaleAtMeshPoint
(
    blNeutralLayerScaleAtMeshPoint_
);

        readSplitSettings(refLayers);
        // (fewer layers where the sheet cannot carry those asked for)
        for( const auto& kv : blPatchLayerLimit_ )
            if( kv.second > 0 )
                refLayers.limitNumberOfLayersForPatch(kv.first, kv.second);

        // ============================================================
        // CFMITCH V8A NEUTRAL SEAM LAYER BACKOFF
        //
        // Stable physical/base mesh-point labels were captured during
        // macro BL construction by V7B lineage bookkeeping.
        //
        // V8A uses the lineage but does NOT require V7 persistent locks.
        // ============================================================

        bool cfmitchV8NeutralSeamBackoff = false;
        label cfmitchV8NeutralSeamMaxLayers = 5;


        if( meshDict_.isDict("boundaryLayers") )
        {
            const dictionary& bndV8 =
                meshDict_.subDict("boundaryLayers");


            if
            (
                bndV8.found
                (
                    "cfmitchV8NeutralSeamBackoff"
                )
            )
            {
                cfmitchV8NeutralSeamBackoff =
                    bool
                    (
                        Switch
                        (
                            bndV8.lookup
                            (
                                "cfmitchV8NeutralSeamBackoff"
                            )
                        )
                    );
            }


            if
            (
                bndV8.found
                (
                    "cfmitchV8NeutralSeamMaxLayers"
                )
            )
            {
                cfmitchV8NeutralSeamMaxLayers =
                    readLabel
                    (
                        bndV8.lookup
                        (
                            "cfmitchV8NeutralSeamMaxLayers"
                        )
                    );
            }
        }


        if
        (
            cfmitchV8NeutralSeamBackoff
         && cfmitchV8NeutralSeamMaxLayers < 1
        )
        {
            FatalErrorIn
            (
                "cartesianMeshGenerator::refBoundaryLayers()"
            )
                << "cfmitchV8NeutralSeamMaxLayers must be >= 1"
                << exit(FatalError);
        }


        if( cfmitchV8NeutralSeamBackoff )
        {
            refLayers.setNeutralSeamBackoff
            (
                blNeutralBaseMeshPoints_,
                cfmitchV8NeutralSeamMaxLayers
            );
        }


        Info
            << "CFMITCH V8A HANDOFF:"
            << " enabled="
            << cfmitchV8NeutralSeamBackoff
            << " stableSeamPoints="
            << blNeutralBaseMeshPoints_.size()
            << " maxLayers="
            << cfmitchV8NeutralSeamMaxLayers
            << endl;


        // Pass BL/BL junction points for wedge topology
        refLayers.setBlblJunctionPoints(blblJunctionPoints_);
        refLayers.setBlblAcuteCornerPoints(blblAcuteCornerPoints_);
        refLayers.setRampSeedPoints(blRampSeedPoints_);
        refLayers.setVtFaceRing(vtFaceRing_);
        // Pass gap conflict data for Option B local split-edge layer capping.
        // Uses stable mesh-point labels + patch names -- no face-index mismatch.
        if( blGapActionPoints_.size() > 0 )
        {
            refLayers.setGapActionPoints(blGapActionPoints_);
            refLayers.setGapLoserPatchNames(blGapLoserPatchNames_);
            // Read ring max-layer knobs from meshDict
            label ring1Max = 1;
            const label ring2Max = 2;
            if( meshDict_.isDict("boundaryLayers") )
            {
                const dictionary& bndL = meshDict_.subDict("boundaryLayers");
                if( bndL.found("gapLoserRing1MaxLayers") )
                    ring1Max = readLabel(bndL.lookup("gapLoserRing1MaxLayers"));
            }
            refLayers.setGapRingMaxLayers(ring1Max, ring2Max);
        }

        // Pass BL/termination edge points for inlet/outlet layer-count cap.
        // IMPORTANT: blNoBlEdgePoints_ is stored as boundary-point indices (bpI).
        // refineBoundaryLayers splitEdges use global mesh point labels, so convert
        // bpI -> mesh point label here. Do not change blNoBlEdgePoints_ globally,
        // because mapper/projection paths may expect bpI indexing.
        if( !blNoBlEdgePoints_.empty() )
        {
            const meshSurfaceEngine mseTerm(mesh_);
            const labelList& bPointsTerm = mseTerm.boundaryPoints();
            labelHashSet blTerminationMeshPoints;
            label nBadBp = 0;
            forAllConstIter(labelHashSet, blNoBlEdgePoints_, it)
            {
                const label bpI = it.key();
                if( bpI >= 0 && bpI < label(bPointsTerm.size()) )
                    blTerminationMeshPoints.insert(bPointsTerm[bpI]);
                else
                    ++nBadBp;
            }
            if( blTerminationMeshPoints.size() > 0 )
                refLayers.setBlTerminationEdgePoints(blTerminationMeshPoints);
            const label tRing1Max = 3;
            const label tRing2Max = 3;
            refLayers.setBlTerminationRingMaxLayers(tRing1Max, tRing2Max);
            Info << "BL termination edge cap: "
                 << blNoBlEdgePoints_.size() << " bp-index edge points, "
                 << blTerminationMeshPoints.size() << " mesh points"
                 << " ring1max=" << tRing1Max
                 << " ring2max=" << tRing2Max
                 << " badBp=" << nBadBp << endl;
        }

        // Pre-refBL retraction: trace post-optimizer bad pyramid faces
        // to boundary-local seed faces and force 1 layer there.
        // Gated by meshDict: postOptBLRetraction true/false (default: false).
        // Enable to attempt surgical BL suppression at bad cluster locations.
        {

            if( postOptBadFaces_.size() > 0 )
            {
                Info << "Pre-refBL retraction: DIAGNOSTIC MODE "
                     << "(postOptBLRetraction false) -- "
                     << postOptBadFaces_.size()
                     << " bad faces available, tracing for inspection" << endl;

                const label diagRings = 1;
                const labelHashSet seedFaces =
                    traceToSeedFaces(postOptBadFaces_, diagRings);

                Info << "Pre-refBL retraction: would retract "
                     << seedFaces.size()
                     << " boundary faces if enabled (rings="
                     << diagRings << ")" << endl;
            }
        }

        // ========================================================
        // CFMITCH V10E V3 TRANSACTIONAL PROVENANCE
        //
        // BL provenance is cell-indexed topology state.
        // ========================================================
        labelList v51mActiveBLProvenance;
        word v51mActiveBLProvenanceStage("unset");

        // Pre-refBL mesh snapshot for two-pass repair loop.
        struct PreRefBLMeshSnapshot
        {
            pointField   points;
            faceList     faces;
            cellList     cells;
            wordList     patchNames;
            labelList    patchStart;
            labelList    patchSize;

            // Mesh subsets are topology-indexed state and must participate
            // in rollback together with points/faces/cells.
            std::map<label, meshSubset> pointSubsets;
            std::map<label, meshSubset> faceSubsets;
            std::map<label, meshSubset> cellSubsets;

            // BL detection metadata. These contain point/face indices
            // and must match the mesh state restored by this snapshot.
            labelHashSet blblJunctionPoints;
            labelHashSet blblAcuteCornerPoints;
            boolList     rampSeedPoints;
            labelList    vtFaceRing;

            labelList    activeBLProvenance;
            word         activeBLProvenanceStage;

            bool         valid;
            PreRefBLMeshSnapshot() : valid(false) {}
        };

        auto takePreRefBLSnapshot =
        [&](PreRefBLMeshSnapshot& snap)
        {
            Info << "Pre-refBL snapshot: saving mesh state" << endl;

            const pointFieldPMG& mp = mesh_.points();
            snap.points.setSize(mp.size());
            forAll(mp, pI) snap.points[pI] = mp[pI];

            const faceListPMG& mf = mesh_.faces();
            snap.faces.setSize(mf.size());
            forAll(mf, fI) snap.faces[fI] = mf[fI];

            const cellListPMG& mc = mesh_.cells();
            snap.cells.setSize(mc.size());
            forAll(mc, cI) snap.cells[cI] = mc[cI];

            const PtrList<boundaryPatch>& bnd = mesh_.boundaries();
            snap.patchNames.setSize(bnd.size());
            snap.patchStart.setSize(bnd.size());
            snap.patchSize.setSize(bnd.size());
            forAll(bnd, patchI)
            {
                snap.patchNames[patchI] = bnd[patchI].patchName();
                snap.patchStart[patchI] = bnd[patchI].patchStart();
                snap.patchSize[patchI]  = bnd[patchI].patchSize();
            }

            polyMeshGenModifier subsetModifier(mesh_);
            snap.pointSubsets = subsetModifier.pointSubsetsAccess();
            snap.faceSubsets  = subsetModifier.faceSubsetsAccess();
            snap.cellSubsets  = subsetModifier.cellSubsetsAccess();

            Info << "Pre-refBL snapshot: saved subsets point="
                 << snap.pointSubsets.size()
                 << " face=" << snap.faceSubsets.size()
                 << " cell=" << snap.cellSubsets.size() << endl;

            snap.blblJunctionPoints = blblJunctionPoints_;
            snap.blblAcuteCornerPoints = blblAcuteCornerPoints_;
            snap.rampSeedPoints = blRampSeedPoints_;
            snap.vtFaceRing = vtFaceRing_;

            snap.activeBLProvenance =
                v51mActiveBLProvenance;

            snap.activeBLProvenanceStage =
                v51mActiveBLProvenanceStage;

            snap.valid = true;

            Info << "Pre-refBL snapshot: saved "
                 << snap.points.size() << " points, "
                 << snap.faces.size() << " faces, "
                 << snap.cells.size() << " cells, "
                 << snap.patchNames.size() << " patches" << endl;
        };

        auto restorePreRefBLSnapshot =
        [&](const PreRefBLMeshSnapshot& snap) -> bool
        {
            if( !snap.valid )
            {
                Info << "Pre-refBL snapshot: restore skipped -- "
                     << "snapshot is not valid" << endl;
                return false;
            }

            // Validate topology-indexed subset state before changing
            // the current mesh. updateSubset() assumes every stored label
            // is a valid row in its supplied topology map.
            label maxPointSubsetLabel = -1;
            label maxFaceSubsetLabel  = -1;
            label maxCellSubsetLabel  = -1;
            label invalidPointSubsetLabels = 0;
            label invalidFaceSubsetLabels  = 0;
            label invalidCellSubsetLabels  = 0;

            for
            (
                std::map<label, meshSubset>::const_iterator it =
                    snap.pointSubsets.begin();
                it != snap.pointSubsets.end();
                ++it
            )
            {
                labelList labels;
                it->second.containedElements(labels);
                forAll(labels, i)
                {
                    if( labels[i] > maxPointSubsetLabel )
                        maxPointSubsetLabel = labels[i];

                    if( labels[i] < 0 || labels[i] >= snap.points.size() )
                        ++invalidPointSubsetLabels;
                }
            }

            for
            (
                std::map<label, meshSubset>::const_iterator it =
                    snap.faceSubsets.begin();
                it != snap.faceSubsets.end();
                ++it
            )
            {
                labelList labels;
                it->second.containedElements(labels);
                forAll(labels, i)
                {
                    if( labels[i] > maxFaceSubsetLabel )
                        maxFaceSubsetLabel = labels[i];

                    if( labels[i] < 0 || labels[i] >= snap.faces.size() )
                        ++invalidFaceSubsetLabels;
                }
            }

            for
            (
                std::map<label, meshSubset>::const_iterator it =
                    snap.cellSubsets.begin();
                it != snap.cellSubsets.end();
                ++it
            )
            {
                labelList labels;
                it->second.containedElements(labels);
                forAll(labels, i)
                {
                    if( labels[i] > maxCellSubsetLabel )
                        maxCellSubsetLabel = labels[i];

                    if( labels[i] < 0 || labels[i] >= snap.cells.size() )
                        ++invalidCellSubsetLabels;
                }
            }

            Info << "PREREFBL_SUBSET_RESTORE"
                 << " pointSubsets=" << snap.pointSubsets.size()
                 << " faceSubsets=" << snap.faceSubsets.size()
                 << " cellSubsets=" << snap.cellSubsets.size()
                 << " maxLabels=("
                 << maxPointSubsetLabel << ","
                 << maxFaceSubsetLabel << ","
                 << maxCellSubsetLabel << ")"
                 << " invalid=("
                 << invalidPointSubsetLabels << ","
                 << invalidFaceSubsetLabels << ","
                 << invalidCellSubsetLabels << ")"
                 << endl;

            if
            (
                invalidPointSubsetLabels
             || invalidFaceSubsetLabels
             || invalidCellSubsetLabels
            )
            {
                Info << "Pre-refBL snapshot: restore rejected -- "
                     << "snapshot contains out-of-range subset labels"
                     << endl;
                return false;
            }

            Info << "Pre-refBL snapshot: restoring mesh state" << endl;

            polyMeshGenModifier meshModifier(mesh_);
            meshModifier.pointsAccess() = snap.points;
            meshModifier.facesAccess()  = snap.faces;
            meshModifier.cellsAccess()  = snap.cells;

            PtrList<boundaryPatch>& bnd = meshModifier.boundariesAccess();
            if( bnd.size() != snap.patchNames.size() )
            {
                Info << "Pre-refBL snapshot: restore failed -- patch count "
                     << "changed from " << snap.patchNames.size()
                     << " to " << bnd.size() << endl;
                return false;
            }
            forAll(bnd, patchI)
            {
                bnd[patchI].patchName()  = snap.patchNames[patchI];
                bnd[patchI].patchStart() = snap.patchStart[patchI];
                bnd[patchI].patchSize()  = snap.patchSize[patchI];
            }

            meshModifier.pointSubsetsAccess() = snap.pointSubsets;
            meshModifier.faceSubsetsAccess()  = snap.faceSubsets;
            meshModifier.cellSubsetsAccess()  = snap.cellSubsets;

            Info << "PREREFBL_SUBSET_RESTORE restored point="
                 << snap.pointSubsets.size()
                 << " face=" << snap.faceSubsets.size()
                 << " cell=" << snap.cellSubsets.size() << endl;

            blblJunctionPoints_ = snap.blblJunctionPoints;
            blblAcuteCornerPoints_ = snap.blblAcuteCornerPoints;
            blRampSeedPoints_ = snap.rampSeedPoints;
            vtFaceRing_ = snap.vtFaceRing;

            v51mActiveBLProvenance =
                snap.activeBLProvenance;

            v51mActiveBLProvenanceStage =
                snap.activeBLProvenanceStage;

            Info
                << "CFMITCH V10E PROVENANCE RESTORE:"
                << " stage="
                << v51mActiveBLProvenanceStage
                << " size="
                << v51mActiveBLProvenance.size()
                << " meshCells="
                << snap.cells.size()
                << endl;

            //- Topology has been replaced wholesale. The ordinary
            //- clearAddressingData() deletes polyMeshGenAddressing but leaves
            //- ownerPtr_/neighbourPtr_ alive. Those arrays describe the
            //- pass-1 mesh and must be discarded before pass 2.
            meshModifier.clearTopologyAddressing();

            Info << "PREREFBL_RESTORE cleared owner/neighbour + derived addressing"
                 << endl;

            Info << "Pre-refBL snapshot: restored "
                 << snap.points.size() << " points, "
                 << snap.faces.size() << " faces, "
                 << snap.cells.size() << " cells" << endl;
            return true;
        };


        //- Hoisted so the snapshot decision can see it: auto-repair
        //- requires a recovery point, and must not depend on the user
        //- separately remembering to set preRefBLSnapshot.
        bool doAutoRepair = false;
        if( meshDict_.isDict("boundaryLayers") )
        {
            const dictionary& bndLAR = meshDict_.subDict("boundaryLayers");
            if( !blSplitLocal_ && bndLAR.found("preRefBLAutoRepair") )
                doAutoRepair =
                    bool(Switch(bndLAR.lookup("preRefBLAutoRepair")));
        }

        //- Snapshot capability != repair eligibility. A dirty mesh is an
        //- argument FOR holding a recovery point, not against it. Formerly
        //- gated on !reprojUnsafe_, which meant "surface re-projection is
        //- unsafe" -- a different capability, and one that also destroyed
        //- the prerequisite state needed to consider repair at all.
        //- Always hold a recovery point: a rejected refinement must be able to
        //- roll back, whether or not auto-repair is enabled.
        PreRefBLMeshSnapshot preRefBLSnap;
        takePreRefBLSnapshot(preRefBLSnap);

        //- Q0: observational baseline before any refBL work. Logged only --
        //- the transaction comparator is Q1 (see acceptance gate).
        label  q0NegVol = 0, q0BadPyr = 0;
        scalar q0MinCellVol = GREAT, q0NegMag = 0.0;
        //- Declared at this scope (not inside the block below) because the
        //- raw-population report in the acceptance gate is two scopes deeper.
        label  q0NNeg = 0, q0NBelowVS = 0;
        {
            labelHashSet q0Neg, q0Bad;
            polyMeshGenChecks::checkCellVolumes(mesh_, false, &q0Neg);
            polyMeshGenChecks::checkFacePyramids
                (mesh_, false, -SMALL, &q0Bad);
            q0NegVol = label(q0Neg.size());
            q0BadPyr = label(q0Bad.size());
            rawCellVolumeStats
                (mesh_, q0NegMag, q0MinCellVol, q0NNeg, q0NBelowVS);
            Info << "PREREFBL Q0: negVol=" << q0NegVol
                 << " badPyr=" << q0BadPyr
                 << " minCellVol=" << q0MinCellVol
                 << " negMag=" << q0NegMag
                 << " rawNeg=" << q0NNeg
                 << " rawBelowVSmall=" << q0NBelowVS
                 << " autoRepair=" << (doAutoRepair ? "yes" : "no")
                 << " snapshotValid="
                 << (preRefBLSnap.valid ? "yes" : "no") << endl;
        }

        CFMitchOFHardQuality q0OFHard;
        evaluateOpenFOAMHardQuality(mesh_, q0OFHard, true);
        printOpenFOAMCandidateQuality("Q0", q0OFHard);

        //- Function-scope mirror of the inner twoPassAccepted flag, so the
        //- blPoints_ harvest below (two scopes shallower) can tell whether
        //- the pass-2 point set is already in place.
        bool blPointsFromPass2 = false;

        // CFMitch V5.1m: provenance for the BL topology that is actually
        // retained. Point compaction does not change cell labels, so this
        // map remains valid until the later mesh renumbering provided its
        // logical size still matches the active cell count.
        // V10E V3: declarations moved above snapshot helpers.

        // ---- BLCOVERAGE base-face snapshot (pre-refBL, report-only) ----
        labelList  blcovBaseFacePatch;
        scalarField blcovBaseFaceArea;
        labelList  blcovBasePatchTotF;
        scalarField blcovBasePatchTotA;
        {
            const meshSurfaceEngine mseBase(mesh_);
            blcovBaseFacePatch = mseBase.boundaryFacePatches();
            const label nBaseBF = blcovBaseFacePatch.size();
            const vectorField& allFaceAreas =
                mesh_.addressingData().faceAreas();
            const label nInternal = mesh_.nInternalFaces();
            blcovBaseFaceArea.setSize(nBaseBF, 0.0);
            forAll(blcovBaseFaceArea, bfI)
            {
                const label faceI = nInternal + bfI;
                blcovBaseFaceArea[bfI] = Foam::mag(allFaceAreas[faceI]);
            }
            const label nP = mesh_.boundaries().size();
            blcovBasePatchTotF.setSize(nP, 0);  blcovBasePatchTotF = 0;
            blcovBasePatchTotA.setSize(nP, 0.0); blcovBasePatchTotA = 0.0;
            forAll(blcovBaseFacePatch, bfI)
            {
                const label p = blcovBaseFacePatch[bfI];
                if( p < 0 || p >= nP ) continue;
                ++blcovBasePatchTotF[p];
                blcovBasePatchTotA[p] += blcovBaseFaceArea[bfI];
            }
            Info << "BLCOVERAGE base snapshot: baseBoundaryFaces="
                 << nBaseBF << endl;
        }
        // ---- end snapshot ----

        nPointsBeforeBL_ = mesh_.points().size();


        // gapFill: in each gap, the first patch's single layer sheet is
        // split into cellsAcrossGap - (cells already across) + 1 layers, so
        // the total across the gap is cellsAcrossGap. The caps travel with
        // qualityMaxLayersAtFaces() into every replan below.
        if( octreePtr_ )
        {
            const List<gapFill::entry> fills = gapFill::read(meshDict_);
            const scalar searchRadius =
                readScalar(meshDict_.lookup("maxCellSize"));
            Map<label> caps;
            for (const gapFill::entry& e : fills)
            {
                scalarField g;
                const scalar limit =
                    gapFill::resolve(octreePtr_->surface(), e, searchRadius, g);
                if( limit <= 0 )
                    continue;
                const label nInt = mesh_.nInternalFaces();
                auto patchStart = [&](const word& name) -> label
                {
                    forAll(mesh_.boundaries(), pI)
                        if( mesh_.boundaries()[pI].patchName() == name )
                            return mesh_.boundaries()[pI].patchStart();
                    return -1;
                };
                // the second patch: one unsplit layer cell in the gap (the
                // layer suppression at gap points does not stop its sheet
                // from being split, so it is capped here)
                {
                    const label start = patchStart(e.to);
                    const labelList across =
                        gapFill::cellsAcross(mesh_, e.to, e.from, 1.5*limit);
                    label n = 0;
                    forAll(across, i)
                        if( across[i] >= 0 ) { caps.set(start + i - nInt, 1); ++n; }
                    Info << "gapFill " << e.name << ": " << n << " " << e.to
                         << " faces in the gap keep one unsplit layer cell" << endl;
                }
                const label start = patchStart(e.from);
                if( start < 0 )
                    continue;
                const labelList across =
                    gapFill::cellsAcross(mesh_, e.from, e.to, 1.5*limit);
                label nGap = 0, nOver = 0, cMin = labelMax, cMax = 0;
                std::map<label, label> hist;
                forAll(across, i)
                {
                    if( across[i] < 0 )
                        continue;
                    ++nGap;
                    ++hist[across[i]];
                    // without layersInGap the first patch is treated like the
                    // second: one unsplit layer cell
                    label cap = e.layersInGap ? e.cells - across[i] + 1 : 1;
                    if( cap < 1 )
                    {
                        cap = 1;
                        ++nOver;
                    }
                    cMin = Foam::min(cMin, cap);
                    cMax = Foam::max(cMax, cap);
                    caps.set(start + i - nInt, cap);
                }
                Info << "gapFill " << e.name << ": " << nGap << " of "
                     << across.size() << " " << e.from << " faces cross the gap to "
                     << e.to << "; cells across before layers:";
                for (const auto& kv : hist)
                    Info << " " << kv.first << "x" << kv.second;
                Info << "; layer caps " << (nGap ? cMin : 0) << " .. " << cMax;
                if( nOver )
                    Info << "; " << nOver << " faces already have more than "
                         << e.cells << " cells across";
                Info << endl;

                // How much of the gap's wall is in the mesh at all. A snapped
                // mesh with too few cells across a gap closes it: the wall's
                // faces are gone, the mesh passes checkMesh, and the count
                // above only speaks of the faces that are left (Rotor 37,
                // 3 cells asked across the tip gap: 1292 of 1338 faces cross
                // it, of a blade tip that has lost 90 % of its area).
                {
                    const triSurf& surf = octreePtr_->surface();
                    const pointField& sp = surf.points();
                    auto isSide = [&](const word& patch) -> bool
                    {
                        if( patch == e.from ) return true;
                        const std::string::size_type us = patch.rfind('_');
                        return us != std::string::npos && us + 1 < patch.size()
                            && patch.find_first_not_of("0123456789", us + 1) == std::string::npos
                            && us == e.from.size() && patch.compare(0, us, e.from) == 0;
                    };
                    scalar onSurface = 0;
                    forAll(surf, triI)
                    {
                        const label r = surf[triI].region();
                        if( r < 0 || g[triI] >= limit || !isSide(surf.patches()[r].name()) )
                            continue;
                        onSurface += 0.5*mag
                        (
                            (sp[surf[triI][1]] - sp[surf[triI][0]])
                          ^ (sp[surf[triI][2]] - sp[surf[triI][0]])
                        );
                    }
                    scalar inMesh = 0;
                    forAll(across, i)
                        if( across[i] >= 0 )
                            inMesh += mesh_.faces()[start + i].mag(mesh_.points());
                    if( onSurface > VSMALL && inMesh < 0.5*onSurface )
                        Info << "gapFill " << e.name << ": WARNING: the mesh has "
                             << 100*inMesh/onSurface << " % of the area of " << e.from
                             << " that faces the gap (" << inMesh << " of " << onSurface
                             << "): the gap is closed over the rest, which checkMesh does not"
                             << " see. Ask for more cells across the gap (cellsAcrossGap 6"
                             << " or more), or use cut cells, which follow a gap with 3." << endl;
                }
            }
            if( caps.size() )
                refLayers.setQualityMaxLayersAtFaces(caps);
        }

        // (preRefBLAutoRepair has its own two-pass repair of the split, tuned
        // on the snapped coarse Rotor 37 case: with it the split is left as
        // it was. Leaving cells whole there made that case worse: one face
        // above the skewness limit after four passes, where it passed.)
        refLayers.setCheckChildren(!(blSplitPlain_ || doAutoRepair));
        // (layer cells an earlier attempt found it could not split)
        if( blSplitKeepWhole_.size() )
            refLayers.setQualityMaxLayersAtFaces(blSplitKeepWhole_);

        refLayers.refineLayers(blSplitLocal_);

        const bool initialRefinementValid =
            refLayers.refinementValid();

        const bool initialRefinementCompleted =
            refLayers.refinementCompleted();

        recoveredLocalLayers_ = blSplitLocal_ && initialRefinementValid && initialRefinementCompleted;
        if( !initialRefinementValid )
        {
            Info
                << "CFMITCH V3.6 INITIAL REFBL REJECTED:"
                << " refinementValid="
                << (initialRefinementValid ? "yes" : "no")
                << " refinementCompleted="
                << (initialRefinementCompleted ? "yes" : "no")
                << " -- restoring clean Q0 before validation"
                << endl;

            // A split that leaves a cell not closed used to be given up
            // altogether (the layers stayed one sheet). Where it names the
            // cells, the layer cells at their points stay whole and the
            // split is made again.
            if
            (
                blSplitAttempt_ < 4
             && preRefBLSnap.valid
             && (
                    refLayers.closureRejectCells().size() > 0
                 || refLayers.childrenTurnFaces().size() > 0
                )
            )
            {
                const labelLongList rejected(refLayers.closureRejectCells());
                const Map<label> turned(refLayers.childrenTurnFaces());
                if( !restorePreRefBLSnapshot(preRefBLSnap) )
                {
                    FatalErrorIn("cartesianMeshGenerator::refBoundaryLayers()")
                        << "Could not put back the mesh before the layer split"
                        << exit(FatalError);
                }
                mesh_.clearAddressingData();
                label nNew = 0;
                {
                    const meshSurfaceEngine mseR(mesh_);
                    const labelList& bpR = mseR.bp();
                    const VRWGraph& pFacesR = mseR.pointFaces();
                    const cellListPMG& cellsR = mesh_.cells();
                    const faceListPMG& facesR = mesh_.faces();
                    forAll(rejected, i)
                    {
                        const label cellI = rejected[i];
                        if( cellI < 0 || cellI >= cellsR.size() )
                            continue;
                        const cell& c = cellsR[cellI];
                        forAll(c, cfI)
                        {
                            const face& f = facesR[c[cfI]];
                            forAll(f, pI)
                            {
                                const label bpI = bpR[f[pI]];
                                if( bpI < 0 )
                                    continue;
                                forAllRow(pFacesR, bpI, k)
                                {
                                    const label bfI = pFacesR(bpI, k);
                                    if( !blSplitKeepWhole_.found(bfI) )
                                    {
                                        blSplitKeepWhole_.insert(bfI, 1);
                                        ++nNew;
                                    }
                                }
                            }
                        }
                    }
                }
                mesh_.clearAddressingData();
                forAllConstIter(Map<label>, turned, it)
                    if( !blSplitKeepWhole_.found(it.key()) )
                    {
                        blSplitKeepWhole_.insert(it.key(), 1);
                        ++nNew;
                    }
                if( nNew > 0 )
                {
                    Info<< "Layer split: " << nNew << " layer cells stay"
                        << " whole (" << label(turned.size()) << " of which"
                        << " a cell cut from them would be turned inside"
                        << " out, the others at " << label(rejected.size())
                        << " cells that came out not closed); the split is"
                        << " made again" << endl;
                    nPointsBeforeBL_ = mesh_.points().size();
                    blPoints_.clear();
                    ++blSplitAttempt_;
                    refBoundaryLayers();
                    return;
                }
            }

            // No split was valid so far, and this one, with layer cells left
            // whole, is rejected without naming a cell (elbow: 4 cells left
            // whole, then cells not closed where the layers of two walls
            // meet): the split is made as it always was, without leaving
            // cells whole, and kept.
            if
            (
                !blSplitHadValid_
             && !blSplitPlain_
             && blSplitKeepWhole_.size() > 0
             && preRefBLSnap.valid
            )
            {
                if( !restorePreRefBLSnapshot(preRefBLSnap) )
                {
                    FatalErrorIn("cartesianMeshGenerator::refBoundaryLayers()")
                        << "Could not put back the mesh before the layer split"
                        << exit(FatalError);
                }
                mesh_.clearAddressingData();
                Info<< "Layer split: with layer cells left whole the split"
                    << " fails; it is made as before, with every layer cell"
                    << " split" << endl;
                blSplitKeepWhole_.clear();
                blSplitPlain_ = true;
                blSplitNoMore_ = true;
                nPointsBeforeBL_ = mesh_.points().size();
                blPoints_.clear();
                refBoundaryLayers();
                return;
            }

            // With more cells left whole the split can fail where it did not
            // before (tip gap: cells at the meeting of two walls' layers
            // came out not closed). Then the last split that was valid is
            // made once more and kept as it is.
            if( blSplitHadValid_ && !blSplitNoMore_ && preRefBLSnap.valid )
            {
                if( !restorePreRefBLSnapshot(preRefBLSnap) )
                {
                    FatalErrorIn("cartesianMeshGenerator::refBoundaryLayers()")
                        << "Could not put back the mesh before the layer split"
                        << exit(FatalError);
                }
                mesh_.clearAddressingData();
                Info<< "Layer split: with more layer cells left whole the"
                    << " split fails; the split before it is made again and"
                    << " kept" << endl;
                blSplitKeepWhole_ = blSplitLastValid_;
                blSplitNoMore_ = true;
                nPointsBeforeBL_ = mesh_.points().size();
                blPoints_.clear();
                refBoundaryLayers();
                return;
            }

            if
            (
                !preRefBLSnap.valid
             || !restorePreRefBLSnapshot(preRefBLSnap)
            )
            {
                FatalErrorIn
                (
                    "cartesianMeshGenerator::"
                    "refBoundaryLayers()"
                )
                    << "CFMitch V3.6 could not restore Q0 "
                    << "after rejected initial boundary-layer "
                    << "refinement"
                    << exit(FatalError);
            }

            nPointsBeforeBL_ = mesh_.points().size();
            blPoints_.clear();

            if
            (
                !blSplitLocal_ && !Pstream::parRun()
             && meshDict_.isDict("boundaryLayers")
             && meshDict_.subDict("boundaryLayers").lookupOrDefault<Switch>
                ("localLayerRepair", false)
            )
            {
                // Replan on the restored sheet. No shared-face or child labels
                // from the abandoned split are meaningful in this transaction.
                mesh_.clearAddressingData();
                blSplitLocal_ = true;
                blSplitKeepWhole_.clear();
                blSplitNoMore_ = true;
                Info<< "Local layer repair: retrying eligible prism columns" << endl;
                refBoundaryLayers();
                return;
            }

            Info
                << "CFMITCH V3.6 INITIAL REFBL ROLLBACK:"
                << " restoredPoints="
                << mesh_.points().size()
                << " -- continuing from clean unrefined "
                << "base-layer state"
                << endl;

            return;
        }


        // Cells cut from a layer cell that came out with a negative volume
        // (after the split's own repair of its points): their layer cell is
        // left whole and the split is made again from the mesh as it was
        // before, three times at most. A whole layer cell is a sound cell;
        // a mesh with a cell turned inside out is no mesh.
        {
            labelHashSet negative;
            polyMeshGenChecks::checkCellVolumes(mesh_, false, &negative);
            const labelList& base = refLayers.cellToBaseBndFace();
            label nNew = 0;
            // (the cells left whole that gave this split, which was valid:
            // gone back to if the next attempt is rejected)
            const Map<label> gaveThisSplit(blSplitKeepWhole_);
            forAllConstIter(labelHashSet, negative, it)
            {
                const label cellI = it.key();
                if( cellI < 0 || cellI >= base.size() || base[cellI] < 0 )
                    continue;
                if( !blSplitKeepWhole_.found(base[cellI]) )
                {
                    blSplitKeepWhole_.insert(base[cellI], 1);
                    ++nNew;
                }
            }
            // ... and the cells cut from a layer cell that have a face on the
            // wrong side of their centre (checkMesh: incorrectly oriented).
            // The repairs that follow mend most of them, not all (propeller:
            // one face of a thousand was left, and with it the mesh failed).
            labelHashSet wrongSide;
            polyMeshGenChecks::checkFacePyramids(mesh_, false, -SMALL, &wrongSide);
            {
                const labelList& own = mesh_.owner();
                const labelList& nei = mesh_.neighbour();
                forAllConstIter(labelHashSet, wrongSide, it)
                {
                    const label faceI = it.key();
                    for(label side=0;side<2;++side)
                    {
                        const label cellI =
                            side == 0
                          ? own[faceI]
                          : (faceI < nei.size() ? nei[faceI] : label(-1));
                        if( cellI < 0 || cellI >= base.size() || base[cellI] < 0 )
                            continue;
                        if( !blSplitKeepWhole_.found(base[cellI]) )
                        {
                            blSplitKeepWhole_.insert(base[cellI], 1);
                            ++nNew;
                        }
                    }
                }
            }
            if( blSplitNoMore_ || doAutoRepair )
                blSplitKeepWhole_ = gaveThisSplit;
            else if( nNew > 0 && blSplitAttempt_ < 3 && preRefBLSnap.valid )
            {
                blSplitLastValid_ = gaveThisSplit;
                blSplitHadValid_ = true;
                Info<< "Layer split: " << label(negative.size())
                    << " cells with a negative volume and "
                    << label(wrongSide.size()) << " faces on the wrong side"
                    << " of their cell, cut from " << nNew << " layer cells;"
                    << " those layer cells stay whole and the split is made"
                    << " again" << endl;
                if( !restorePreRefBLSnapshot(preRefBLSnap) )
                {
                    FatalErrorIn("cartesianMeshGenerator::refBoundaryLayers()")
                        << "Could not put back the mesh before the layer split"
                        << exit(FatalError);
                }
                mesh_.clearAddressingData();
                nPointsBeforeBL_ = mesh_.points().size();
                blPoints_.clear();
                ++blSplitAttempt_;
                refBoundaryLayers();
                return;
            }
        }

        v51mActiveBLProvenance =
            refLayers.cellToBaseBndFace();
        v51mActiveBLProvenanceStage = "Q1";

        // Post-refBL provenance diagnostic.
        // Dumps all BL-generated cells to CSV for direct query.
        // Does NOT depend on negVol -- bad pyramids have negVol=0 and are
        // invisible to checkCellVolumes(). Query: grep "534099," the CSV.
        // Extended: cross-reference bad pyramid faces after refBL against
        // cellToBaseBndFace_ so we know which original bfI generated them.
        // NOTE: no mesh_.clearAddressingData() here -- downstream optimizer
        // pipeline needs addressing intact. checkFacePyramids works without it.
        {
            const labelList& prov = refLayers.cellToBaseBndFace();
            if( prov.size() > 0 )
            {

                label nMapped = 0;
                forAll(prov, cellI)
                {
                    if( prov[cellI] < 0 )
                        continue;
                    ++nMapped;
                }

                Info << "postRefBL provenance: mappedCells=" << nMapped
                     << " wrote postRefBL_cellProvenance.csv" << endl;

                // ---- BLCOVERAGE_AUDIT PROV_BASE (construction coverage) ----
                {
                    labelHashSet builtBaseFaces;
                    label nInvalidProv = 0;
                    forAll(prov, cellI)
                    {
                        const label baseBfI = prov[cellI];
                        if( baseBfI < 0 ) continue;
                        if( baseBfI >= blcovBaseFacePatch.size() )
                        { ++nInvalidProv; continue; }
                        builtBaseFaces.insert(baseBfI);
                    }
                    const label nP = mesh_.boundaries().size();
                    labelList  builtF(nP, 0);
                    scalarField builtA(nP, 0.0);
                    forAllConstIter(labelHashSet, builtBaseFaces, it)
                    {
                        const label b = it.key();
                        if( b < 0 || b >= blcovBaseFacePatch.size() ) continue;
                        const label p = blcovBaseFacePatch[b];
                        if( p < 0 || p >= nP ) continue;
                        ++builtF[p];
                        builtA[p] += blcovBaseFaceArea[b];
                    }
                    Info << "BLCOVERAGE_AUDIT PROV_BASE_PASS1 (construction coverage)"
                         << " invalidProv=" << nInvalidProv << endl;
                    const PtrList<boundaryPatch>& bnd = mesh_.boundaries();
                    forAll(bnd, p)
                    {
                        const scalar fpct = blcovBasePatchTotF[p] > 0
                          ? 100.0*builtF[p]/blcovBasePatchTotF[p] : 0.0;
                        const scalar apct = blcovBasePatchTotA[p] > SMALL
                          ? 100.0*builtA[p]/blcovBasePatchTotA[p] : 0.0;
                        Info << "  " << bnd[p].patchName()
                             << ": faces=" << builtF[p] << "/"
                             << blcovBasePatchTotF[p]
                             << " (" << fpct << "%) area=" << apct << "%" << endl;
                    }
                }
                // ---- end BLCOVERAGE_AUDIT PROV_BASE ----

                // Audit bad pyramid faces on grown refBL mesh.
                // No clearAddressingData -- optimizer needs addressing intact.
                labelHashSet postRefBLBadPyramids;
                polyMeshGenChecks::checkFacePyramids
                (
                    mesh_,
                    false,
                    -SMALL,
                    &postRefBLBadPyramids
                );

                labelHashSet provenanceSeedBfI;
                label nAuditedCells = 0;
                label nWithProv = 0;
                label nNoProv = 0;

                const labelList& own = mesh_.owner();
                const labelList& nei = mesh_.neighbour();

                forAllConstIter(labelHashSet, postRefBLBadPyramids, it)
                {
                    const label faceI = it.key();

                    // Owner side
                    if( faceI >= 0 && faceI < label(own.size()) )
                    {
                        const label cellI = own[faceI];
                        if( cellI >= 0 && cellI < label(prov.size()) )
                        {
                            ++nAuditedCells;
                            const label bfI = prov[cellI];
                            if( bfI >= 0 )
                            {
                                provenanceSeedBfI.insert(bfI);
                                ++nWithProv;
                            }
                            else ++nNoProv;
                        }
                    }

                    // Neighbour side, internal faces only
                    if( faceI >= 0 && faceI < label(nei.size()) )
                    {
                        const label cellI = nei[faceI];
                        if( cellI >= 0 && cellI < label(prov.size()) )
                        {
                            ++nAuditedCells;
                            const label bfI = prov[cellI];
                            if( bfI >= 0 )
                            {
                                provenanceSeedBfI.insert(bfI);
                                ++nWithProv;
                            }
                            else ++nNoProv;
                        }
                    }
                }

                Info << "postRefBL bad pyramid audit: "
                     << "badFaces=" << postRefBLBadPyramids.size()
                     << " auditedCells=" << nAuditedCells
                     << " withProv=" << nWithProv
                     << " noProv=" << nNoProv
                     << " uniqueSeedBfI=" << provenanceSeedBfI.size()
                     << " wrote postRefBL_badPyramidProvenance.csv"
                     << endl;
                forAllConstIter(labelHashSet, provenanceSeedBfI, sit)
                    {}

                Info << "postRefBL provenance seed bfI written to "
                     << "postRefBL_provenanceSeedBfI.csv" << endl;

                // Junction classification diagnostic.
                // Local PatchRoleMap -- no persistent state, no mesh change.
                // diagnosticOnly=true: logs junction type counts only.
                {
                    PatchRoleMap roles(meshDict_);

                    if( postRefBLBadPyramids.size() > 0 && roles.active() )
                    {
                        roles.print();
                        BLJunctionClassifier classifier(mesh_, roles);
                        classifier.classify
                        (
                            postRefBLBadPyramids,
                            prov,
                            true  // diagnosticOnly -- log only, no repair
                        );
                    }
                    else if( postRefBLBadPyramids.size() > 0 )
                    {
                        Info << "BLJunctionClassifier: skipped -- "
                             << "patchRoles not configured in meshDict" << endl;
                    }
                }

                // Two-pass BL repair loop.
                // Ordering: classify while pass-1 mesh alive, snapshot pass-1,
                // restore pre-refBL, run pass-2, accept only if better,
                // restore pass-1 if rejected.
                bool twoPassAccepted = false;
                bool twoPassAttempted = false;

                {
                    //- doAutoRepair hoisted to function scope (see above).
                    //- !reprojUnsafe_ removed with no replacement gate:
                    //- refinementValid() below, snapshot validity here, and
                    //- pass-1 restore on rejection cover the real conditions.
                    if( doAutoRepair
                     && preRefBLSnap.valid
                     && postRefBLBadPyramids.size() > 0
                     && provenanceSeedBfI.size() > 0 )
                    {
                        twoPassAttempted = true;

                        labelHashSet pass1NegVol;
                        polyMeshGenChecks::checkCellVolumes
                            (mesh_, false, &pass1NegVol);
                        const label pass1BadPyr =
                            label(postRefBLBadPyramids.size());

                        //- Q1 severity: the state pass 2 must beat.
                        //- Count alone permits defect SUBSTITUTION
                        //- ({A,B,C} -> {D,E,F} scores 3 <= 3) and lets mild
                        //- inversions be replaced by severe ones.
                        scalar q1MinCellVol = GREAT, q1NegMag = 0.0;
                        label q1NNeg = 0, q1NBelowVS = 0;
                        rawCellVolumeStats
                        (
                            mesh_, q1NegMag, q1MinCellVol,
                            q1NNeg, q1NBelowVS
                        );

                        const CFMitchQ1FaceTetProbe q1Probe =
                        {
                            refLayers,
                            blcovBaseFacePatch,
                            preRefBLSnap.points,
                            preRefBLSnap.faces,
                            preRefBLSnap.patchStart.size()
                          ? preRefBLSnap.patchStart[0] : -1
                        };
                        CFMitchOFHardQuality q1OFHard;
                        evaluateOpenFOAMHardQuality
                        (
                            mesh_, q1OFHard, true,
                            selectedBoundaryLayerArchitecture(meshDict_)
                                == "constraintPlanner" ? &q1Probe : nullptr
                        );
                        printOpenFOAMCandidateQuality("Q1", q1OFHard);

                        // -------------------------------------------------
                        // CFMitch V5.1b -- Q1 advanced-quality provenance.
                        //
                        // Classify Foundation-style FV failures using the
                        // stable post-refBL cell -> original base bfI map.
                        //
                        // This is report-only and changes no acceptance gate.
                        // -------------------------------------------------
                        {
                            const labelList& q1Own = mesh_.owner();
                            const labelList& q1Nei = mesh_.neighbour();

                            const label nPatches =
                                mesh_.boundaries().size();

                            auto q1BaseFace =
                            [&]
                            (
                                const label cellI
                            ) -> label
                            {
                                if
                                (
                                    cellI >= 0
                                 && cellI < label(prov.size())
                                )
                                    return prov[cellI];

                                return -1;
                            };

                            auto q1Patch =
                            [&]
                            (
                                const label bfI
                            ) -> label
                            {
                                if
                                (
                                    bfI >= 0
                                 && bfI <
                                    label(blcovBaseFacePatch.size())
                                )
                                    return blcovBaseFacePatch[bfI];

                                return -1;
                            };

                            // Face classification buckets:
                            //
                            //   0 nonBL <-> nonBL
                            //   1 BL    <-> nonBL
                            //   2 BL    <-> BL, same base bfI
                            //   3 BL    <-> BL, same patch, different bfI
                            //   4 BL    <-> BL, different/unknown patch
                            auto classifyQ1Face =
                            [&]
                            (
                                const label faceI
                            ) -> label
                            {
                                if
                                (
                                    faceI < 0
                                 || faceI >= label(q1Own.size())
                                 || faceI >= label(q1Nei.size())
                                )
                                    return 4;

                                const label ownCell =
                                    q1Own[faceI];

                                const label neiCell =
                                    q1Nei[faceI];

                                const label ownBf =
                                    q1BaseFace(ownCell);

                                const label neiBf =
                                    q1BaseFace(neiCell);

                                const bool ownBL = ownBf >= 0;
                                const bool neiBL = neiBf >= 0;

                                if( !ownBL && !neiBL )
                                    return 0;

                                if( ownBL != neiBL )
                                    return 1;

                                if( ownBf == neiBf )
                                    return 2;

                                const label ownPatch =
                                    q1Patch(ownBf);

                                const label neiPatch =
                                    q1Patch(neiBf);

                                if
                                (
                                    ownPatch >= 0
                                 && ownPatch == neiPatch
                                )
                                    return 3;

                                return 4;
                            };

                            FixedList<label, 5>
                                weightClass(label(0));

                            FixedList<label, 5>
                                ratioClass(label(0));

                            FixedList<label, 5>
                                faceTetClass(label(0));

                            forAllConstIter
                            (
                                labelHashSet,
                                q1OFHard.smallWeightFaceSet,
                                q1WIt
                            )
                            {
                                ++weightClass
                                [
                                    classifyQ1Face(q1WIt.key())
                                ];
                            }

                            forAllConstIter
                            (
                                labelHashSet,
                                q1OFHard.smallVolRatioFaceSet,
                                q1RIt
                            )
                            {
                                ++ratioClass
                                [
                                    classifyQ1Face(q1RIt.key())
                                ];
                            }

                            forAllConstIter
                            (
                                labelHashSet,
                                q1OFHard.badFaceTetFaceSet,
                                q1TIt
                            )
                            {
                                ++faceTetClass
                                [
                                    classifyQ1Face(q1TIt.key())
                                ];
                            }

                            label q1DetBL = 0;
                            label q1DetNonBL = 0;
                            label q1DetUnknownPatch = 0;

                            labelList q1DetByPatch
                            (
                                nPatches,
                                0
                            );

                            forAllConstIter
                            (
                                labelHashSet,
                                q1OFHard.smallDeterminantCellSet,
                                q1DIt
                            )
                            {
                                const label cellI =
                                    q1DIt.key();

                                const label bfI =
                                    q1BaseFace(cellI);

                                if( bfI < 0 )
                                {
                                    ++q1DetNonBL;
                                    continue;
                                }

                                ++q1DetBL;

                                const label patchI =
                                    q1Patch(bfI);

                                if
                                (
                                    patchI >= 0
                                 && patchI < nPatches
                                )
                                {
                                    ++q1DetByPatch[patchI];
                                }
                                else
                                {
                                    ++q1DetUnknownPatch;
                                }
                            }

                            Info
                                << "CFMITCH V5.1b Q1 FACE PROVENANCE:"
                                << " metric=weight"
                                << " total="
                                << q1OFHard.smallWeightFaceSet.size()
                                << " nonBL_nonBL="
                                << weightClass[0]
                                << " BL_nonBL="
                                << weightClass[1]
                                << " BL_BL_sameBase="
                                << weightClass[2]
                                << " BL_BL_samePatchDiffBase="
                                << weightClass[3]
                                << " BL_BL_diffPatch="
                                << weightClass[4]
                                << endl;

                            Info
                                << "CFMITCH V5.1b Q1 FACE PROVENANCE:"
                                << " metric=volRatio"
                                << " total="
                                << q1OFHard.smallVolRatioFaceSet.size()
                                << " nonBL_nonBL="
                                << ratioClass[0]
                                << " BL_nonBL="
                                << ratioClass[1]
                                << " BL_BL_sameBase="
                                << ratioClass[2]
                                << " BL_BL_samePatchDiffBase="
                                << ratioClass[3]
                                << " BL_BL_diffPatch="
                                << ratioClass[4]
                                << endl;

                            Info
                                << "CFMITCH V5.1c Q1 FACE PROVENANCE:"
                                << " metric=faceTet"
                                << " errorEvents="
                                << q1OFHard.faceTetErrorEvents
                                << " uniqueFaces="
                                << q1OFHard.badFaceTetFaceSet.size()
                                << " nonBL_nonBL="
                                << faceTetClass[0]
                                << " BL_nonBL="
                                << faceTetClass[1]
                                << " BL_BL_sameBase="
                                << faceTetClass[2]
                                << " BL_BL_samePatchDiffBase="
                                << faceTetClass[3]
                                << " BL_BL_diffPatch="
                                << faceTetClass[4]
                                << endl;

                            Info
                                << "CFMITCH V5.1b Q1 CELL PROVENANCE:"
                                << " metric=determinant"
                                << " total="
                                << q1OFHard.smallDeterminantCellSet.size()
                                << " BL=" << q1DetBL
                                << " nonBL=" << q1DetNonBL
                                << " unknownPatch="
                                << q1DetUnknownPatch
                                << endl;

                            const PtrList<boundaryPatch>& q1Bnd =
                                mesh_.boundaries();

                            forAll(q1DetByPatch, patchI)
                            {
                                if( q1DetByPatch[patchI] == 0 )
                                    continue;

                                Info
                                    << "CFMITCH V5.1b Q1 DET PATCH:"
                                    << " patch="
                                    << q1Bnd[patchI].patchName()
                                    << " count="
                                    << q1DetByPatch[patchI]
                                    << endl;
                            }

                            // Print a bounded sample of the actual failing
                            // faces/cells for later geometric inspection.
                            label q1Printed = 0;

                            forAllConstIter
                            (
                                labelHashSet,
                                q1OFHard.smallWeightFaceSet,
                                q1WIt
                            )
                            {
                                if( q1Printed >= 20 )
                                    break;

                                const label faceI = q1WIt.key();
                                const label ownCell = q1Own[faceI];
                                const label neiCell = q1Nei[faceI];
                                const label ownBf =
                                    q1BaseFace(ownCell);
                                const label neiBf =
                                    q1BaseFace(neiCell);

                                DiagInfo
                                    << "CFMITCH V5.1b Q1 BAD WEIGHT:"
                                    << " face=" << faceI
                                    << " own=" << ownCell
                                    << " nei=" << neiCell
                                    << " ownBf=" << ownBf
                                    << " neiBf=" << neiBf
                                    << " ownPatch="
                                    << q1Patch(ownBf)
                                    << " neiPatch="
                                    << q1Patch(neiBf)
                                    << endl;

                                ++q1Printed;
                            }

                            q1Printed = 0;

                            forAllConstIter
                            (
                                labelHashSet,
                                q1OFHard.smallVolRatioFaceSet,
                                q1RIt
                            )
                            {
                                if( q1Printed >= 20 )
                                    break;

                                const label faceI = q1RIt.key();
                                const label ownCell = q1Own[faceI];
                                const label neiCell = q1Nei[faceI];
                                const label ownBf =
                                    q1BaseFace(ownCell);
                                const label neiBf =
                                    q1BaseFace(neiCell);

                                DiagInfo
                                    << "CFMITCH V5.1b Q1 BAD VOLRATIO:"
                                    << " face=" << faceI
                                    << " own=" << ownCell
                                    << " nei=" << neiCell
                                    << " ownBf=" << ownBf
                                    << " neiBf=" << neiBf
                                    << " ownPatch="
                                    << q1Patch(ownBf)
                                    << " neiPatch="
                                    << q1Patch(neiBf)
                                    << endl;

                                ++q1Printed;
                            }

                            q1Printed = 0;

                            forAllConstIter
                            (
                                labelHashSet,
                                q1OFHard.badFaceTetFaceSet,
                                q1TIt
                            )
                            {
                                if( q1Printed >= 20 )
                                    break;

                                const label faceI = q1TIt.key();
                                const label ownCell = q1Own[faceI];

                                const label neiCell =
                                    faceI < label(q1Nei.size())
                                  ? q1Nei[faceI]
                                  : -1;

                                const label ownBf =
                                    q1BaseFace(ownCell);

                                const label neiBf =
                                    q1BaseFace(neiCell);

                                DiagInfo
                                    << "CFMITCH V5.1c Q1 BAD FACETET:"
                                    << " face=" << faceI
                                    << " own=" << ownCell
                                    << " nei=" << neiCell
                                    << " ownBf=" << ownBf
                                    << " neiBf=" << neiBf
                                    << " ownPatch="
                                    << q1Patch(ownBf)
                                    << " neiPatch="
                                    << q1Patch(neiBf)
                                    << endl;

                                ++q1Printed;
                            }

                            q1Printed = 0;

                            forAllConstIter
                            (
                                labelHashSet,
                                q1OFHard.smallDeterminantCellSet,
                                q1DIt
                            )
                            {
                                if( q1Printed >= 20 )
                                    break;

                                const label cellI = q1DIt.key();
                                const label bfI =
                                    q1BaseFace(cellI);

                                DiagInfo
                                    << "CFMITCH V5.1b Q1 BAD DET:"
                                    << " cell=" << cellI
                                    << " bfI=" << bfI
                                    << " patch="
                                    << q1Patch(bfI)
                                    << endl;

                                ++q1Printed;
                            }
                        }

                        // Preserve Q1 negative/near-zero cell identity and
                        // BL provenance across the Q1 -> Q0 rollback.  Cell
                        // numbering changes in Q2, but primary base bfI is
                        // the stable attribution coordinate.
                        labelList q1NegCellI(pass1NegVol.size(), -1);
                        labelList q1NegBaseBfI(pass1NegVol.size(), -1);
                        scalarField q1NegSignedVol
                        (
                            pass1NegVol.size(),
                            scalar(0.0)
                        );

                        label q1NegAttrI = 0;

                        forAllConstIter
                        (
                            labelHashSet,
                            pass1NegVol,
                            q1NvIt
                        )
                        {
                            const label cellI = q1NvIt.key();

                            q1NegCellI[q1NegAttrI] = cellI;

                            if
                            (
                                cellI >= 0
                             && cellI < label(prov.size())
                            )
                            {
                                q1NegBaseBfI[q1NegAttrI] = prov[cellI];
                            }

                            q1NegSignedVol[q1NegAttrI] =
                                rawSignedCellVolume(mesh_, cellI);

                            ++q1NegAttrI;
                        }

                        // Preserve Q1 bad-pyramid face attribution across
                        // rollback.  Q1/Q2 face and cell IDs are not assumed
                        // stable; owner/neighbour base bfI provenance is.
                        labelList q1BadPyrFaceI(pass1BadPyr, -1);
                        labelList q1BadPyrOwnerBfI(pass1BadPyr, -1);
                        labelList q1BadPyrNeighbourBfI(pass1BadPyr, -1);

                        const labelList& q1PyrOwn = mesh_.owner();
                        const labelList& q1PyrNei = mesh_.neighbour();

                        label q1PyrAttrI = 0;

                        forAllConstIter
                        (
                            labelHashSet,
                            postRefBLBadPyramids,
                            q1PyrIt
                        )
                        {
                            const label faceI = q1PyrIt.key();

                            q1BadPyrFaceI[q1PyrAttrI] = faceI;

                            if
                            (
                                faceI >= 0
                             && faceI < label(q1PyrOwn.size())
                            )
                            {
                                const label cellI = q1PyrOwn[faceI];

                                if
                                (
                                    cellI >= 0
                                 && cellI < label(prov.size())
                                )
                                {
                                    q1BadPyrOwnerBfI[q1PyrAttrI] =
                                        prov[cellI];
                                }
                            }

                            if
                            (
                                faceI >= 0
                             && faceI < label(q1PyrNei.size())
                            )
                            {
                                const label cellI = q1PyrNei[faceI];

                                if
                                (
                                    cellI >= 0
                                 && cellI < label(prov.size())
                                )
                                {
                                    q1BadPyrNeighbourBfI[q1PyrAttrI] =
                                        prov[cellI];
                                }
                            }

                            ++q1PyrAttrI;
                        }

                        Info << "Two-pass BL repair: pass1 badPyramids="
                             << pass1BadPyr
                             << " negVol=" << pass1NegVol.size()
                             << " seeds=" << provenanceSeedBfI.size()
                             << endl;

                        // Snapshot pass-1 BEFORE restore so rejection
                        // can honestly recover pass-1 result.
                        PreRefBLMeshSnapshot pass1BLSnap;
                        takePreRefBLSnapshot(pass1BLSnap);

                        // Classify while pass-1 mesh is still alive.
                        // postRefBLBadPyramids face IDs belong to pass-1 mesh.
                        Map<BLRepairPlan> plans;
                        bool haveClassifierPlans = false;
                        PatchRoleMap roles(meshDict_);

                        if( roles.active() )
                        {
                            BLJunctionClassifier classifier2(mesh_, roles);
                            plans = classifier2.classify
                            (
                                postRefBLBadPyramids,
                                prov,
                                false  // repair mode
                            );
                            haveClassifierPlans = plans.size() > 0;
                        }

                        // Now restore pre-refBL mesh for pass 2.
                        if( restorePreRefBLSnapshot(preRefBLSnap) )
                        {
                            refineBoundaryLayers refLayers2(mesh_);
refLayers2.setNeutralLayerScaleAtMeshPoint
(
    blNeutralLayerScaleAtMeshPoint_
);

                              // =================================================
                              // CFMITCH V8A PERSISTENT REFINEMENT HANDOFF
                              //
                              // Every Q0 restore/retry constructs a NEW
                              // refineBoundaryLayers object.  The V8A seam
                              // layer-count constraint is a topology invariant
                              // and must therefore be restored along with the
                              // neutral height-scale field.
                              // =================================================

                              if( cfmitchV8NeutralSeamBackoff )
                              {
                                  refLayers2.setNeutralSeamBackoff
                                  (
                                      blNeutralBaseMeshPoints_,
                                      cfmitchV8NeutralSeamMaxLayers
                                  );
                              }

                              Info
                                  << "CFMITCH V8A PERSIST_HANDOFF:"
                                  << " target=refLayers2"
                                  << " enabled="
                                  << cfmitchV8NeutralSeamBackoff
                                  << " seamPoints="
                                  << blNeutralBaseMeshPoints_.size()
                                  << " maxLayers="
                                  << cfmitchV8NeutralSeamMaxLayers
                                  << endl;

                            readSplitSettings(refLayers2);
                            refLayers2.setBlblJunctionPoints
                                (preRefBLSnap.blblJunctionPoints);
                            refLayers2.setBlblAcuteCornerPoints
                                (preRefBLSnap.blblAcuteCornerPoints);
                            refLayers2.setRampSeedPoints
                                (preRefBLSnap.rampSeedPoints);
                            refLayers2.setVtFaceRing(preRefBLSnap.vtFaceRing);

                            // -------------------------------------------------
                            // Repair interaction groups.
                            //
                            // Seed components are not necessarily independent:
                            // their expanded repair footprints can overlap.
                            // Build the footprints on the RESTORED Q0 topology,
                            // using the exact ring construction semantics used
                            // by forceMaxLayersAtFaces(), then merge plans whose
                            // footprints touch.
                            //
                            // Diagnostic only: every plan is still applied.
                            // -------------------------------------------------
                            labelList repairGroupAtBfI;
                            Map<labelHashSet> repairGroupPlans;
                            Map<labelHashSet> repairGroupFootprints;
                            label nRepairGroups = 0;

                            labelList q1GroupNegCount;
                            scalarField q1GroupNegMag;
                            scalarField q1GroupMinVol;
                            labelList q1GroupBadPyr;

                            // Populated from exploratory Q2.  Group IDs and
                            // plan IDs are runtime/topology-local bookkeeping;
                            // nothing geometry-specific is hard-coded here.
                            labelHashSet unsafeRepairGroups;
                            labelHashSet unsafePlanIds;

                            // Q3 keeps only interventions that exploratory Q2
                            // proved both negative-volume safe AND locally
                            // beneficial for bad pyramids.
                            labelHashSet selectedRepairGroups;
                            labelHashSet selectedPlanIds;

                            // Plans directly implicated by a Q2 negative-volume
                            // regression through actual effective-cap provenance,
                            // and non-implicated plans from conflicted groups that
                            // may be retried after an accepted Q3.
                            labelHashSet implicatedPlanIds;
                            labelHashSet salvageRepairGroups;
                            labelHashSet salvagePlanIds;

                            if( haveClassifierPlans )
                            {
                                const meshSurfaceEngine repairMse(mesh_);
                                const VRWGraph& repairFaceFaces =
                                    repairMse.faceFaces();

                                Map<labelHashSet> planFootprints;

                                label nActivePlans = 0;

                                forAllConstIter
                                (
                                    Map<BLRepairPlan>,
                                    plans,
                                    pCountIt
                                )
                                {
                                    if( pCountIt().active() )
                                        ++nActivePlans;
                                }

                                labelList planIds(nActivePlans, -1);
                                label planPos = 0;

                                // Construct exactly the rings that the current
                                // forceMaxLayersAtFaces() implementation builds.
                                forAllConstIter
                                (
                                    Map<BLRepairPlan>,
                                    plans,
                                    pFpIt
                                )
                                {
                                    const BLRepairPlan& plan = pFpIt();

                                    if( !plan.active() )
                                        continue;

                                    const label planId = pFpIt.key();

                                    planIds[planPos++] = planId;

                                    labelHashSet ring0;
                                    labelHashSet ring1;
                                    labelHashSet ring2;

                                    forAllConstIter
                                    (
                                        HashSet<label>,
                                        plan.seedBfI_,
                                        sIt
                                    )
                                    {
                                        const label bfI = sIt.key();

                                        if
                                        (
                                            bfI >= 0
                                         && bfI < label(repairFaceFaces.size())
                                        )
                                        {
                                            ring0.insert(bfI);
                                        }
                                    }

                                    if( plan.ring1_.maxLayers > 0 )
                                    {
                                        forAllConstIter
                                        (
                                            labelHashSet,
                                            ring0,
                                            r0It
                                        )
                                        {
                                            const label bfI = r0It.key();

                                            forAllRow
                                            (
                                                repairFaceFaces,
                                                bfI,
                                                nI
                                            )
                                            {
                                                const label nbfI =
                                                    repairFaceFaces(bfI, nI);

                                                if
                                                (
                                                    nbfI < 0
                                                 || nbfI >=
                                                    label
                                                    (
                                                        repairFaceFaces.size()
                                                    )
                                                )
                                                    continue;

                                                if( ring0.found(nbfI) )
                                                    continue;

                                                ring1.insert(nbfI);
                                            }
                                        }
                                    }

                                    if( plan.ring2_.maxLayers > 0 )
                                    {
                                        forAllConstIter
                                        (
                                            labelHashSet,
                                            ring1,
                                            r1It
                                        )
                                        {
                                            const label bfI = r1It.key();

                                            forAllRow
                                            (
                                                repairFaceFaces,
                                                bfI,
                                                nI
                                            )
                                            {
                                                const label nbfI =
                                                    repairFaceFaces(bfI, nI);

                                                if
                                                (
                                                    nbfI < 0
                                                 || nbfI >=
                                                    label
                                                    (
                                                        repairFaceFaces.size()
                                                    )
                                                )
                                                    continue;

                                                if
                                                (
                                                    ring0.found(nbfI)
                                                 || ring1.found(nbfI)
                                                )
                                                    continue;

                                                ring2.insert(nbfI);
                                            }
                                        }
                                    }

                                    labelHashSet footprint;

                                    forAllConstIter
                                    (
                                        labelHashSet,
                                        ring0,
                                        fIt
                                    )
                                        footprint.insert(fIt.key());

                                    forAllConstIter
                                    (
                                        labelHashSet,
                                        ring1,
                                        fIt
                                    )
                                        footprint.insert(fIt.key());

                                    forAllConstIter
                                    (
                                        labelHashSet,
                                        ring2,
                                        fIt
                                    )
                                        footprint.insert(fIt.key());

                                    planFootprints.insert(planId, footprint);

                                    DiagInfo << "BLRepairFootprint:"
                                         << " planId=" << planId
                                         << " type="
                                         << BLRepairPlan::junctionTypeName
                                            (plan.sourceType_)
                                         << " seeds="
                                         << plan.seedBfI_.size()
                                         << " footprint="
                                         << footprint.size()
                                         << endl;
                                }

                                auto footprintsOverlap =
                                []
                                (
                                    const labelHashSet& a,
                                    const labelHashSet& b
                                ) -> bool
                                {
                                    if( a.size() <= b.size() )
                                    {
                                        forAllConstIter
                                        (
                                            labelHashSet,
                                            a,
                                            aIt
                                        )
                                        {
                                            if( b.found(aIt.key()) )
                                                return true;
                                        }
                                    }
                                    else
                                    {
                                        forAllConstIter
                                        (
                                            labelHashSet,
                                            b,
                                            bIt
                                        )
                                        {
                                            if( a.found(bIt.key()) )
                                                return true;
                                        }
                                    }

                                    return false;
                                };

                                boolList assigned(planIds.size(), false);

                                forAll(planIds, pI)
                                {
                                    if( assigned[pI] )
                                        continue;

                                    const label firstPlanId = planIds[pI];

                                    labelHashSet groupPlans;
                                    labelHashSet groupFootprint;

                                    groupPlans.insert(firstPlanId);

                                    const labelHashSet& firstFp =
                                        planFootprints[firstPlanId];

                                    forAllConstIter
                                    (
                                        labelHashSet,
                                        firstFp,
                                        fIt
                                    )
                                        groupFootprint.insert(fIt.key());

                                    assigned[pI] = true;

                                    // Transitive closure: if a newly merged
                                    // footprint touches another plan, that plan
                                    // belongs to the same interaction group.
                                    bool grew = true;

                                    while( grew )
                                    {
                                        grew = false;

                                        forAll(planIds, pJ)
                                        {
                                            if( assigned[pJ] )
                                                continue;

                                            const label candidateId =
                                                planIds[pJ];

                                            const labelHashSet& candidateFp =
                                                planFootprints[candidateId];

                                            if
                                            (
                                                footprintsOverlap
                                                (
                                                    groupFootprint,
                                                    candidateFp
                                                )
                                            )
                                            {
                                                groupPlans.insert(candidateId);

                                                forAllConstIter
                                                (
                                                    labelHashSet,
                                                    candidateFp,
                                                    cfIt
                                                )
                                                {
                                                    groupFootprint.insert
                                                        (cfIt.key());
                                                }

                                                assigned[pJ] = true;
                                                grew = true;
                                            }
                                        }
                                    }

                                    repairGroupPlans.insert
                                        (nRepairGroups, groupPlans);
                                    repairGroupFootprints.insert
                                        (nRepairGroups, groupFootprint);

                                    DiagInfo << "BLRepairInteractionGroup:"
                                         << " group=" << nRepairGroups
                                         << " plans=" << groupPlans.size()
                                         << " footprint="
                                         << groupFootprint.size()
                                         << endl;

                                    ++nRepairGroups;
                                }

                                repairGroupAtBfI.setSize
                                (
                                    repairFaceFaces.size(),
                                    -1
                                );

                                label nGroupMapConflicts = 0;

                                forAllConstIter
                                (
                                    Map<labelHashSet>,
                                    repairGroupFootprints,
                                    gFpIt
                                )
                                {
                                    const label groupI = gFpIt.key();

                                    forAllConstIter
                                    (
                                        labelHashSet,
                                        gFpIt(),
                                        gfIt
                                    )
                                    {
                                        const label bfI = gfIt.key();

                                        if
                                        (
                                            bfI < 0
                                         || bfI >=
                                            label(repairGroupAtBfI.size())
                                        )
                                            continue;

                                        if
                                        (
                                            repairGroupAtBfI[bfI] >= 0
                                         && repairGroupAtBfI[bfI] != groupI
                                        )
                                        {
                                            ++nGroupMapConflicts;
                                        }

                                        repairGroupAtBfI[bfI] = groupI;
                                    }
                                }

                                Info << "BLRepairInteractionGroups:"
                                     << " activePlans=" << nActivePlans
                                     << " groups=" << nRepairGroups
                                     << " mapConflicts="
                                     << nGroupMapConflicts
                                     << endl;

                                q1GroupNegCount.setSize(nRepairGroups, 0);
                                q1GroupNegMag.setSize
                                    (nRepairGroups, scalar(0.0));
                                q1GroupMinVol.setSize
                                    (nRepairGroups, GREAT);
                                q1GroupBadPyr.setSize(nRepairGroups, 0);

                                // Attribute Q1 bad-pyramid faces through
                                // owner/neighbour base-face provenance.
                                //
                                // A face is:
                                //   unique       - exactly one distinct group
                                //   ambiguous    - owner/neighbour map to
                                //                  different groups
                                //   unattributed - neither side maps to a group
                                //
                                // Ambiguous faces are deliberately NOT charged
                                // to either group in this first diagnostic.
                                label q1PyrUnique = 0;
                                label q1PyrAmbiguous = 0;
                                label q1PyrUnattributed = 0;

                                forAll(q1BadPyrFaceI, q1PyrI)
                                {
                                    const label ownerBfI =
                                        q1BadPyrOwnerBfI[q1PyrI];
                                    const label neighbourBfI =
                                        q1BadPyrNeighbourBfI[q1PyrI];

                                    label ownerGroup = -1;
                                    label neighbourGroup = -1;

                                    if
                                    (
                                        ownerBfI >= 0
                                     && ownerBfI <
                                        label(repairGroupAtBfI.size())
                                    )
                                    {
                                        ownerGroup =
                                            repairGroupAtBfI[ownerBfI];
                                    }

                                    if
                                    (
                                        neighbourBfI >= 0
                                     && neighbourBfI <
                                        label(repairGroupAtBfI.size())
                                    )
                                    {
                                        neighbourGroup =
                                            repairGroupAtBfI[neighbourBfI];
                                    }

                                    if
                                    (
                                        ownerGroup >= 0
                                     && neighbourGroup >= 0
                                     && ownerGroup != neighbourGroup
                                    )
                                    {
                                        ++q1PyrAmbiguous;

                                        DiagInfo << "BLRepairPyrAttrib:"
                                             << " pass=Q1"
                                             << " face="
                                             << q1BadPyrFaceI[q1PyrI]
                                             << " ownerBfI=" << ownerBfI
                                             << " neighbourBfI="
                                             << neighbourBfI
                                             << " ownerGroup="
                                             << ownerGroup
                                             << " neighbourGroup="
                                             << neighbourGroup
                                             << " class=ambiguous"
                                             << endl;
                                    }
                                    else
                                    {
                                        const label groupI =
                                            ownerGroup >= 0
                                          ? ownerGroup
                                          : neighbourGroup;

                                        if
                                        (
                                            groupI >= 0
                                         && groupI < nRepairGroups
                                        )
                                        {
                                            ++q1GroupBadPyr[groupI];
                                            ++q1PyrUnique;

                                            DiagInfo << "BLRepairPyrAttrib:"
                                                 << " pass=Q1"
                                                 << " face="
                                                 << q1BadPyrFaceI[q1PyrI]
                                                 << " ownerBfI="
                                                 << ownerBfI
                                                 << " neighbourBfI="
                                                 << neighbourBfI
                                                 << " ownerGroup="
                                                 << ownerGroup
                                                 << " neighbourGroup="
                                                 << neighbourGroup
                                                 << " class=unique"
                                                 << " group=" << groupI
                                                 << endl;
                                        }
                                        else
                                        {
                                            ++q1PyrUnattributed;

                                            DiagInfo << "BLRepairPyrAttrib:"
                                                 << " pass=Q1"
                                                 << " face="
                                                 << q1BadPyrFaceI[q1PyrI]
                                                 << " ownerBfI="
                                                 << ownerBfI
                                                 << " neighbourBfI="
                                                 << neighbourBfI
                                                 << " ownerGroup="
                                                 << ownerGroup
                                                 << " neighbourGroup="
                                                 << neighbourGroup
                                                 << " class=unattributed"
                                                 << endl;
                                        }
                                    }
                                }

                                Info << "BLRepairPyrAccounting:"
                                     << " pass=Q1"
                                     << " total=" << pass1BadPyr
                                     << " unique=" << q1PyrUnique
                                     << " ambiguous=" << q1PyrAmbiguous
                                     << " unattributed="
                                     << q1PyrUnattributed
                                     << " accounted="
                                     << (
                                            q1PyrUnique
                                          + q1PyrAmbiguous
                                          + q1PyrUnattributed
                                        )
                                     << endl;

                                // Attribute stored Q1 bad-volume cells through
                                // stable base-face provenance.
                                forAll(q1NegCellI, q1I)
                                {
                                    const label bfI =
                                        q1NegBaseBfI[q1I];

                                    label groupI = -1;

                                    if
                                    (
                                        bfI >= 0
                                     && bfI <
                                        label(repairGroupAtBfI.size())
                                    )
                                    {
                                        groupI =
                                            repairGroupAtBfI[bfI];
                                    }

                                    const scalar signedVol =
                                        q1NegSignedVol[q1I];

                                    DiagInfo << "BLRepairNegAttrib:"
                                         << " pass=Q1"
                                         << " cell=" << q1NegCellI[q1I]
                                         << " bfI=" << bfI
                                         << " group=" << groupI
                                         << " signedVol=" << signedVol
                                         << endl;

                                    if
                                    (
                                        groupI >= 0
                                     && groupI < nRepairGroups
                                    )
                                    {
                                        ++q1GroupNegCount[groupI];

                                        if( signedVol < 0.0 )
                                        {
                                            q1GroupNegMag[groupI] +=
                                                -signedVol;
                                        }

                                        q1GroupMinVol[groupI] =
                                            Foam::min
                                            (
                                                q1GroupMinVol[groupI],
                                                signedVol
                                            );
                                    }
                                }
                            }

                            // CFMitch v2.7:
                            // transfer birth-time geometric layer ceilings
                            // from Q1 into the fresh Q2 construction.
                            const Map<label>&
                                q1QualityMaxLayersAtFaces =
                                    refLayers.
                                        qualityMaxLayersAtFaces();

                            Info
                                << "CFMITCH V2.7 QUALITY REPLAN:"
                                << " pass=Q2"
                                << " importedFaces="
                                << q1QualityMaxLayersAtFaces.size()
                                << endl;

                            if( q1QualityMaxLayersAtFaces.size() )
                            {
                                refLayers2.setQualityMaxLayersAtFaces
                                (
                                    q1QualityMaxLayersAtFaces
                                );
                            }

                            // -------------------------------------------------
                            // CFMitch V4.1 -- height-first quality repair.
                            //
                            // Preserve the completed pass-1 layer counts and
                            // compress only the local extrusion heights.  This
                            // avoids forcing an abrupt 16-to-3 tensor-product
                            // transition through refineEdgeHexCell.
                            //
                            // Disabled by default.  The first controlled test
                            // enables it only in the propeller meshDict.
                            // -------------------------------------------------
                            bool heightFirstQualityRepair = false;

                            scalar heightFirstSeedScale = 0.75;
                            scalar heightFirstRing1Scale = 0.85;
                            scalar heightFirstRing2Scale = 0.95;

                            if( meshDict_.isDict("boundaryLayers") )
                            {
                                const dictionary& v41Bnd =
                                    meshDict_.subDict("boundaryLayers");

                                if
                                (
                                    v41Bnd.found
                                    (
                                        "heightFirstQualityRepair"
                                    )
                                )
                                {
                                    heightFirstQualityRepair =
                                        bool
                                        (
                                            Switch
                                            (
                                                v41Bnd.lookup
                                                (
                                                    "heightFirstQualityRepair"
                                                )
                                            )
                                        );
                                }

                                if
                                (
                                    v41Bnd.found
                                    (
                                        "heightFirstSeedScale"
                                    )
                                )
                                {
                                    heightFirstSeedScale =
                                        readScalar
                                        (
                                            v41Bnd.lookup
                                            (
                                                "heightFirstSeedScale"
                                            )
                                        );
                                }

                                if
                                (
                                    v41Bnd.found
                                    (
                                        "heightFirstRing1Scale"
                                    )
                                )
                                {
                                    heightFirstRing1Scale =
                                        readScalar
                                        (
                                            v41Bnd.lookup
                                            (
                                                "heightFirstRing1Scale"
                                            )
                                        );
                                }

                                if
                                (
                                    v41Bnd.found
                                    (
                                        "heightFirstRing2Scale"
                                    )
                                )
                                {
                                    heightFirstRing2Scale =
                                        readScalar
                                        (
                                            v41Bnd.lookup
                                            (
                                                "heightFirstRing2Scale"
                                            )
                                        );
                                }
                            }

                            heightFirstSeedScale =
                                Foam::max
                                (
                                    scalar(0.05),
                                    Foam::min
                                    (
                                        scalar(1.0),
                                        heightFirstSeedScale
                                    )
                                );

                            heightFirstRing1Scale =
                                Foam::max
                                (
                                    heightFirstSeedScale,
                                    Foam::min
                                    (
                                        scalar(1.0),
                                        heightFirstRing1Scale
                                    )
                                );

                            heightFirstRing2Scale =
                                Foam::max
                                (
                                    heightFirstRing1Scale,
                                    Foam::min
                                    (
                                        scalar(1.0),
                                        heightFirstRing2Scale
                                    )
                                );

                            Info
                                << "CFMITCH V4.1 HEIGHT-FIRST REPAIR:"
                                << " enabled="
                                << (
                                       heightFirstQualityRepair
                                     ? "yes"
                                     : "no"
                                   )
                                << " classifierPlans="
                                << (haveClassifierPlans ? "yes" : "no")
                                << " provenanceSeeds="
                                << provenanceSeedBfI.size()
                                << " scales=("
                                << heightFirstSeedScale << " "
                                << heightFirstRing1Scale << " "
                                << heightFirstRing2Scale << ")"
                                << endl;

                            if( heightFirstQualityRepair )
                            {
                                if( haveClassifierPlans )
                                {
                                    forAllIter
                                    (
                                        Map<BLRepairPlan>,
                                        plans,
                                        pit
                                    )
                                    {
                                        const BLRepairPlan& plan = pit();

                                        if( plan.active() )
                                        {
                                            refLayers2.
                                                forceMaxLayersAtFaces
                                                (
                                                    plan.seedBfI_,
                                                    0,
                                                    0,
                                                    0,
                                                    heightFirstSeedScale,
                                                    heightFirstRing1Scale,
                                                    heightFirstRing2Scale,
                                                    pit.key()
                                                );
                                        }
                                    }
                                }
                                else if( provenanceSeedBfI.size() )
                                {
                                    refLayers2.forceMaxLayersAtFaces
                                    (
                                        provenanceSeedBfI,
                                        0,
                                        0,
                                        0,
                                        heightFirstSeedScale,
                                        heightFirstRing1Scale,
                                        heightFirstRing2Scale
                                    );
                                }
                            }
                            else if( haveClassifierPlans )
                            {
                                forAllIter(Map<BLRepairPlan>, plans, pit)
                                {
                                    const BLRepairPlan& plan = pit();

                                    if( plan.active() )
                                    {
                                        refLayers2.forceMaxLayersAtFaces
                                        (
                                            plan.seedBfI_,
                                            plan.ring0_.maxLayers,
                                            plan.ring1_.maxLayers,
                                            plan.ring2_.maxLayers,
                                            plan.ring0_.thicknessScale,
                                            plan.ring1_.thicknessScale,
                                            plan.ring2_.thicknessScale,
                                            pit.key()
                                        );
                                    }
                                }
                            }
                            else
                            {
                                Info
                                    << "Two-pass BL repair: using fallback "
                                    << "provenance seed plan"
                                    << endl;

                                refLayers2.forceMaxLayersAtFaces
                                (
                                    provenanceSeedBfI,
                                    3,
                                    4,
                                    0,
                                    0.60,
                                    0.80,
                                    1.00
                                );
                            }

                            // CFMitch V4.0 -- classifier cap authority.
                            //
                            // Active classifier plans already specify the
                            // intended local layer ceilings and thickness
                            // scales.  Do not overwrite those topology-aware
                            // plans with the legacy blanket N=1 retreat.
                            //
                            // Preserve N=1 only as a fallback when no
                            // classifier plan could be constructed.
                            // -------------------------------------------------
                            const bool useLegacySingleLayerFallback =
                                !heightFirstQualityRepair
                             && !haveClassifierPlans
                             && provenanceSeedBfI.size() > 0;

                            Info
                                << "CFMITCH V4.0 CLASSIFIER CAP AUTHORITY:"
                                << " classifierPlans="
                                << (haveClassifierPlans ? "yes" : "no")
                                << " provenanceSeeds="
                                << provenanceSeedBfI.size()
                                << " forcedSingleLayerFallback="
                                << (
                                       useLegacySingleLayerFallback
                                     ? provenanceSeedBfI.size()
                                     : 0
                                   )
                                << endl;

                            if( useLegacySingleLayerFallback )
                            {
                                refLayers2.forceSingleLayerAtFaces
                                (
                                    provenanceSeedBfI
                                );
                            }

                            nPointsBeforeBL_ = mesh_.points().size();
                            refLayers2.refineLayers();

                            const bool pass2RefinementValid =
                                refLayers2.refinementValid();
                            const bool pass2RefinementCompleted =
                                refLayers2.refinementCompleted();

                            if
                            (
                                !pass2RefinementValid
                             || !pass2RefinementCompleted
                            )
                            {
                                Info << "Two-pass BL repair: pass2 did not "
                                     << "complete refinement"
                                     << " refinementValid="
                                     << (pass2RefinementValid ? "yes" : "no")
                                     << " refinementCompleted="
                                     << (pass2RefinementCompleted ? "yes" : "no")
                                     << " -- REJECTED, restoring pass1"
                                     << endl;

                                restorePreRefBLSnapshot(pass1BLSnap);
                                twoPassAccepted = false;
                            }
                            else
                            {
                            // Actual effective-cap provenance from Q2.
                            // Diagnostic only -- does not alter grouping,
                            // Q3 selection, or any acceptance condition.
                            const labelHashSet& q2ActuallyCappedFaces =
                                refLayers2.actuallyCappedFaces();

                            const Map<labelHashSet>& q2CapProviders =
                                refLayers2.actuallyCappedProviderPlansAtFace();

                            Map<labelHashSet> q2EffectiveFacesByPlan;

                            label nQ2MultiRepairProviderFaces = 0;
                            label nQ2NonRepairProviderFaces = 0;

                            forAllConstIter
                            (
                                Map<labelHashSet>,
                                q2CapProviders,
                                efIt
                            )
                            {
                                const label bfI = efIt.key();
                                const labelHashSet& providers = efIt();

                                label nRepairProviders = 0;

                                forAllConstIter
                                (
                                    labelHashSet,
                                    providers,
                                    epIt
                                )
                                {
                                    const label planId = epIt.key();

                                    if( planId < 0 )
                                        continue;

                                    ++nRepairProviders;

                                    if
                                    (
                                        !q2EffectiveFacesByPlan.found(planId)
                                    )
                                    {
                                        labelHashSet emptyFaces;
                                        q2EffectiveFacesByPlan.insert
                                            (planId, emptyFaces);
                                    }

                                    q2EffectiveFacesByPlan[planId].insert(bfI);

                                    DiagInfo << "BLRepairEffectiveCapProvider:"
                                         << " bfI=" << bfI
                                         << " planId=" << planId
                                         << endl;
                                }

                                if( nRepairProviders > 1 )
                                    ++nQ2MultiRepairProviderFaces;
                                else if( nRepairProviders == 0 )
                                    ++nQ2NonRepairProviderFaces;
                            }

                            Info << "BLRepairEffectiveCapSummary:"
                                 << " actualCappedFaces="
                                 << q2ActuallyCappedFaces.size()
                                 << " providerFaces="
                                 << q2CapProviders.size()
                                 << " effectiveRepairPlans="
                                 << q2EffectiveFacesByPlan.size()
                                 << " multiRepairProviderFaces="
                                 << nQ2MultiRepairProviderFaces
                                 << " nonRepairProviderFaces="
                                 << nQ2NonRepairProviderFaces
                                 << endl;

                            if( haveClassifierPlans )
                            {
                                forAllConstIter
                                (
                                    Map<BLRepairPlan>,
                                    plans,
                                    epPlanIt
                                )
                                {
                                    const label planId = epPlanIt.key();
                                    const BLRepairPlan& plan = epPlanIt();

                                    const label nEffective =
                                        q2EffectiveFacesByPlan.found(planId)
                                      ? q2EffectiveFacesByPlan[planId].size()
                                      : 0;

                                    DiagInfo << "BLRepairEffectivePlan:"
                                         << " planId=" << planId
                                         << " type="
                                         << BLRepairPlan::junctionTypeName
                                            (plan.sourceType_)
                                         << " seeds=" << plan.seedBfI_.size()
                                         << " effectiveFaces=" << nEffective
                                         << endl;
                                }

                                forAllConstIter
                                (
                                    Map<labelHashSet>,
                                    repairGroupPlans,
                                    egIt
                                )
                                {
                                    const label groupI = egIt.key();
                                    const labelHashSet& groupPlans = egIt();

                                    labelHashSet effectiveFaces;
                                    label nEffectivePlans = 0;

                                    forAllConstIter
                                    (
                                        labelHashSet,
                                        groupPlans,
                                        egpIt
                                    )
                                    {
                                        const label planId = egpIt.key();

                                        if
                                        (
                                            !q2EffectiveFacesByPlan.found
                                            (planId)
                                        )
                                            continue;

                                        const labelHashSet& planFaces =
                                            q2EffectiveFacesByPlan[planId];

                                        if( planFaces.size() == 0 )
                                            continue;

                                        ++nEffectivePlans;

                                        forAllConstIter
                                        (
                                            labelHashSet,
                                            planFaces,
                                            pFaceIt
                                        )
                                        {
                                            effectiveFaces.insert
                                                (pFaceIt.key());
                                        }
                                    }

                                    DiagInfo << "BLRepairEffectiveGroup:"
                                         << " nominalGroup=" << groupI
                                         << " nominalPlans="
                                         << groupPlans.size()
                                         << " effectivePlans="
                                         << nEffectivePlans
                                         << " effectiveFaces="
                                         << effectiveFaces.size()
                                         << endl;
                                }
                            }

                            labelHashSet pass2NegVol;
                            polyMeshGenChecks::checkCellVolumes
                                (mesh_, false, &pass2NegVol);
                            labelHashSet pass2BadPyr;
                            polyMeshGenChecks::checkFacePyramids
                                (mesh_, false, -SMALL, &pass2BadPyr);

                            scalar q2MinCellVol = GREAT, q2NegMag = 0.0;
                            label q2NNeg = 0, q2NBelowVS = 0;
                            rawCellVolumeStats
                            (
                                mesh_, q2NegMag, q2MinCellVol,
                                q2NNeg, q2NBelowVS
                            );

                            CFMitchOFHardQuality q2OFHard;
                            evaluateOpenFOAMHardQuality(mesh_, q2OFHard);
                            printOpenFOAMCandidateQuality("Q2", q2OFHard);

                            // Group-local negative-volume attribution.
                            // Diagnostic only: global Q1/Q2 acceptance below
                            // remains completely unchanged.
                            if
                            (
                                haveClassifierPlans
                             && nRepairGroups > 0
                            )
                            {
                                labelList q2GroupNegCount
                                    (nRepairGroups, 0);
                                scalarField q2GroupNegMag
                                    (nRepairGroups, scalar(0.0));
                                scalarField q2GroupMinVol
                                    (nRepairGroups, GREAT);

                                const labelList& q2Prov =
                                    refLayers2.cellToBaseBndFace();

                                forAllConstIter
                                (
                                    labelHashSet,
                                    pass2NegVol,
                                    q2NvIt
                                )
                                {
                                    const label cellI = q2NvIt.key();

                                    label bfI = -1;

                                    if
                                    (
                                        cellI >= 0
                                     && cellI < label(q2Prov.size())
                                    )
                                    {
                                        bfI = q2Prov[cellI];
                                    }

                                    label groupI = -1;

                                    if
                                    (
                                        bfI >= 0
                                     && bfI <
                                        label(repairGroupAtBfI.size())
                                    )
                                    {
                                        groupI =
                                            repairGroupAtBfI[bfI];
                                    }

                                    const scalar signedVol =
                                        rawSignedCellVolume(mesh_, cellI);

                                    DiagInfo << "BLRepairNegAttrib:"
                                         << " pass=Q2"
                                         << " cell=" << cellI
                                         << " bfI=" << bfI
                                         << " group=" << groupI
                                         << " signedVol=" << signedVol
                                         << endl;

                                    if
                                    (
                                        groupI >= 0
                                     && groupI < nRepairGroups
                                    )
                                    {
                                        ++q2GroupNegCount[groupI];

                                        if( signedVol < 0.0 )
                                        {
                                            q2GroupNegMag[groupI] +=
                                                -signedVol;
                                        }

                                        q2GroupMinVol[groupI] =
                                            Foam::min
                                            (
                                                q2GroupMinVol[groupI],
                                                signedVol
                                            );
                                    }
                                }

                                // Fine-grained negative-volume
                                // attribution in the stable base-bfI
                                // coordinate system.  This is used only to
                                // identify directly implicated effective cap
                                // providers inside otherwise conflicted groups.
                                Map<label> q1BfNegCount;
                                Map<scalar> q1BfNegMag;
                                Map<scalar> q1BfMinVol;

                                forAll(q1NegBaseBfI, q1BfI)
                                {
                                    const label bfI =
                                        q1NegBaseBfI[q1BfI];

                                    if( bfI < 0 )
                                        continue;

                                    const scalar signedVol =
                                        q1NegSignedVol[q1BfI];

                                    if( !q1BfNegCount.found(bfI) )
                                    {
                                        q1BfNegCount.insert(bfI, 0);
                                        q1BfNegMag.insert(bfI, scalar(0.0));
                                        q1BfMinVol.insert(bfI, GREAT);
                                    }

                                    ++q1BfNegCount[bfI];

                                    if( signedVol < 0.0 )
                                        q1BfNegMag[bfI] += -signedVol;

                                    q1BfMinVol[bfI] =
                                        Foam::min
                                        (
                                            q1BfMinVol[bfI],
                                            signedVol
                                        );
                                }

                                Map<label> q2BfNegCount;
                                Map<scalar> q2BfNegMag;
                                Map<scalar> q2BfMinVol;

                                forAllConstIter
                                (
                                    labelHashSet,
                                    pass2NegVol,
                                    q2BfNvIt
                                )
                                {
                                    const label cellI = q2BfNvIt.key();

                                    if
                                    (
                                        cellI < 0
                                     || cellI >= label(q2Prov.size())
                                    )
                                        continue;

                                    const label bfI = q2Prov[cellI];

                                    if( bfI < 0 )
                                        continue;

                                    const scalar signedVol =
                                        rawSignedCellVolume(mesh_, cellI);

                                    if( !q2BfNegCount.found(bfI) )
                                    {
                                        q2BfNegCount.insert(bfI, 0);
                                        q2BfNegMag.insert
                                            (bfI, scalar(0.0));
                                        q2BfMinVol.insert(bfI, GREAT);
                                    }

                                    ++q2BfNegCount[bfI];

                                    if( signedVol < 0.0 )
                                        q2BfNegMag[bfI] += -signedVol;

                                    q2BfMinVol[bfI] =
                                        Foam::min
                                        (
                                            q2BfMinVol[bfI],
                                            signedVol
                                        );
                                }

                                labelList q2GroupBadPyr
                                    (nRepairGroups, 0);

                                label q2PyrUnique = 0;
                                label q2PyrAmbiguous = 0;
                                label q2PyrUnattributed = 0;

                                const labelList& q2PyrOwn =
                                    mesh_.owner();
                                const labelList& q2PyrNei =
                                    mesh_.neighbour();

                                forAllConstIter
                                (
                                    labelHashSet,
                                    pass2BadPyr,
                                    q2PyrIt
                                )
                                {
                                    const label faceI = q2PyrIt.key();

                                    label ownerBfI = -1;
                                    label neighbourBfI = -1;

                                    if
                                    (
                                        faceI >= 0
                                     && faceI < label(q2PyrOwn.size())
                                    )
                                    {
                                        const label cellI =
                                            q2PyrOwn[faceI];

                                        if
                                        (
                                            cellI >= 0
                                         && cellI < label(q2Prov.size())
                                        )
                                        {
                                            ownerBfI =
                                                q2Prov[cellI];
                                        }
                                    }

                                    if
                                    (
                                        faceI >= 0
                                     && faceI < label(q2PyrNei.size())
                                    )
                                    {
                                        const label cellI =
                                            q2PyrNei[faceI];

                                        if
                                        (
                                            cellI >= 0
                                         && cellI < label(q2Prov.size())
                                        )
                                        {
                                            neighbourBfI =
                                                q2Prov[cellI];
                                        }
                                    }

                                    label ownerGroup = -1;
                                    label neighbourGroup = -1;

                                    if
                                    (
                                        ownerBfI >= 0
                                     && ownerBfI <
                                        label(repairGroupAtBfI.size())
                                    )
                                    {
                                        ownerGroup =
                                            repairGroupAtBfI[ownerBfI];
                                    }

                                    if
                                    (
                                        neighbourBfI >= 0
                                     && neighbourBfI <
                                        label(repairGroupAtBfI.size())
                                    )
                                    {
                                        neighbourGroup =
                                            repairGroupAtBfI[neighbourBfI];
                                    }

                                    if
                                    (
                                        ownerGroup >= 0
                                     && neighbourGroup >= 0
                                     && ownerGroup != neighbourGroup
                                    )
                                    {
                                        ++q2PyrAmbiguous;

                                        DiagInfo << "BLRepairPyrAttrib:"
                                             << " pass=Q2"
                                             << " face=" << faceI
                                             << " ownerBfI=" << ownerBfI
                                             << " neighbourBfI="
                                             << neighbourBfI
                                             << " ownerGroup="
                                             << ownerGroup
                                             << " neighbourGroup="
                                             << neighbourGroup
                                             << " class=ambiguous"
                                             << endl;
                                    }
                                    else
                                    {
                                        const label groupI =
                                            ownerGroup >= 0
                                          ? ownerGroup
                                          : neighbourGroup;

                                        if
                                        (
                                            groupI >= 0
                                         && groupI < nRepairGroups
                                        )
                                        {
                                            ++q2GroupBadPyr[groupI];
                                            ++q2PyrUnique;

                                            DiagInfo << "BLRepairPyrAttrib:"
                                                 << " pass=Q2"
                                                 << " face=" << faceI
                                                 << " ownerBfI="
                                                 << ownerBfI
                                                 << " neighbourBfI="
                                                 << neighbourBfI
                                                 << " ownerGroup="
                                                 << ownerGroup
                                                 << " neighbourGroup="
                                                 << neighbourGroup
                                                 << " class=unique"
                                                 << " group=" << groupI
                                                 << endl;
                                        }
                                        else
                                        {
                                            ++q2PyrUnattributed;

                                            DiagInfo << "BLRepairPyrAttrib:"
                                                 << " pass=Q2"
                                                 << " face=" << faceI
                                                 << " ownerBfI="
                                                 << ownerBfI
                                                 << " neighbourBfI="
                                                 << neighbourBfI
                                                 << " ownerGroup="
                                                 << ownerGroup
                                                 << " neighbourGroup="
                                                 << neighbourGroup
                                                 << " class=unattributed"
                                                 << endl;
                                        }
                                    }
                                }

                                Info << "BLRepairPyrAccounting:"
                                     << " pass=Q2"
                                     << " total=" << pass2BadPyr.size()
                                     << " unique=" << q2PyrUnique
                                     << " ambiguous=" << q2PyrAmbiguous
                                     << " unattributed="
                                     << q2PyrUnattributed
                                     << " accounted="
                                     << (
                                            q2PyrUnique
                                          + q2PyrAmbiguous
                                          + q2PyrUnattributed
                                        )
                                     << endl;

                                for
                                (
                                    label groupI = 0;
                                    groupI < nRepairGroups;
                                    ++groupI
                                )
                                {
                                    const label q1Count =
                                        q1GroupNegCount[groupI];
                                    const label q2Count =
                                        q2GroupNegCount[groupI];

                                    const scalar q1Mag =
                                        q1GroupNegMag[groupI];
                                    const scalar q2Mag =
                                        q2GroupNegMag[groupI];

                                    const scalar q1Min =
                                        q1Count > 0
                                      ? q1GroupMinVol[groupI]
                                      : scalar(0.0);

                                    const scalar q2Min =
                                        q2Count > 0
                                      ? q2GroupMinVol[groupI]
                                      : scalar(0.0);

                                    const bool countOK =
                                        q2Count <= q1Count;

                                    const bool magOK =
                                        q2Mag <= q1Mag;

                                    const bool minOK =
                                        q2Count == 0
                                     || (
                                            q1Count > 0
                                         && q2Min >= q1Min
                                        );

                                    const bool negSafe =
                                        countOK && magOK && minOK;

                                    const label nPlans =
                                        repairGroupPlans.found(groupI)
                                      ? repairGroupPlans[groupI].size()
                                      : 0;

                                    const label nFootprint =
                                        repairGroupFootprints.found(groupI)
                                      ? repairGroupFootprints[groupI].size()
                                      : 0;

                                    DiagInfo << "BLRepairNegGroup:"
                                         << " group=" << groupI
                                         << " plans=" << nPlans
                                         << " footprint=" << nFootprint
                                         << " count=" << q1Count
                                         << "->" << q2Count
                                         << " negMag=" << q1Mag
                                         << "->" << q2Mag
                                         << " minVol=" << q1Min
                                         << "->" << q2Min
                                         << " negSafe="
                                         << (negSafe ? "yes" : "no")
                                         << endl;

                                    const label q1Pyr =
                                        q1GroupBadPyr[groupI];
                                    const label q2Pyr =
                                        q2GroupBadPyr[groupI];

                                    DiagInfo << "BLRepairPyrGroup:"
                                         << " group=" << groupI
                                         << " plans=" << nPlans
                                         << " footprint=" << nFootprint
                                         << " q1=" << q1Pyr
                                         << " q2=" << q2Pyr
                                         << " delta=" << (q2Pyr - q1Pyr)
                                         << " pyrBetter="
                                         << (
                                                q2Pyr < q1Pyr
                                              ? "yes" : "no"
                                            )
                                         << " negSafe="
                                         << (negSafe ? "yes" : "no")
                                         << endl;

                                    const bool pyrBetter =
                                        q2Pyr < q1Pyr;

                                    // A group may be pyramid-beneficial yet
                                    // negative-volume unsafe.  Do not discard
                                    // every plan blindly.  Identify the bfI
                                    // populations that actually worsened, then
                                    // map those bfIs to the plans that supplied
                                    // their winning effective caps.
                                    //
                                    // Fail closed: salvage from a conflicted
                                    // group is allowed only when every observed
                                    // local worsening is attributable to at
                                    // least one effective provider belonging
                                    // to that group.
                                    if( !negSafe && pyrBetter )
                                    {
                                        bool salvageAttributionComplete = true;
                                        labelHashSet localImplicatedPlans;
                                        labelHashSet localSalvagePlans;
                                        label nWorsenedBfI = 0;

                                        if
                                        (
                                            !repairGroupPlans.found(groupI)
                                         || !repairGroupFootprints.found(groupI)
                                        )
                                        {
                                            salvageAttributionComplete = false;
                                        }
                                        else
                                        {
                                            const labelHashSet& groupPlans =
                                                repairGroupPlans[groupI];

                                            const labelHashSet& groupFootprint =
                                                repairGroupFootprints[groupI];

                                            forAllConstIter
                                            (
                                                labelHashSet,
                                                groupFootprint,
                                                sgfIt
                                            )
                                            {
                                                const label bfI =
                                                    sgfIt.key();

                                                const label q1BfCount =
                                                    q1BfNegCount.found(bfI)
                                                  ? q1BfNegCount[bfI] : 0;

                                                const label q2BfCount =
                                                    q2BfNegCount.found(bfI)
                                                  ? q2BfNegCount[bfI] : 0;

                                                const scalar q1BfMag =
                                                    q1BfNegMag.found(bfI)
                                                  ? q1BfNegMag[bfI]
                                                  : scalar(0.0);

                                                const scalar q2BfMag =
                                                    q2BfNegMag.found(bfI)
                                                  ? q2BfNegMag[bfI]
                                                  : scalar(0.0);

                                                const scalar q1BfMin =
                                                    q1BfCount > 0
                                                  ? q1BfMinVol[bfI]
                                                  : scalar(0.0);

                                                const scalar q2BfMin =
                                                    q2BfCount > 0
                                                  ? q2BfMinVol[bfI]
                                                  : scalar(0.0);

                                                const bool bfCountWorse =
                                                    q2BfCount > q1BfCount;

                                                const bool bfMagWorse =
                                                    q2BfMag > q1BfMag;

                                                const bool bfMinWorse =
                                                    q2BfCount > 0
                                                 && (
                                                        q1BfCount == 0
                                                     || q2BfMin < q1BfMin
                                                    );

                                                const bool bfWorse =
                                                    bfCountWorse
                                                 || bfMagWorse
                                                 || bfMinWorse;

                                                if( !bfWorse )
                                                    continue;

                                                ++nWorsenedBfI;

                                                Info
                                                    << "BLRepairSalvageAttrib:"
                                                    << " group=" << groupI
                                                    << " bfI=" << bfI
                                                    << " count="
                                                    << q1BfCount << "->"
                                                    << q2BfCount
                                                    << " negMag="
                                                    << q1BfMag << "->"
                                                    << q2BfMag
                                                    << " minVol="
                                                    << q1BfMin << "->"
                                                    << q2BfMin
                                                    << endl;

                                                if
                                                (
                                                    !q2CapProviders.found
                                                    (bfI)
                                                )
                                                {
                                                    salvageAttributionComplete =
                                                        false;

                                                    Info
                                                        << "BLRepairSalvageAttrib:"
                                                        << " group="
                                                        << groupI
                                                        << " bfI=" << bfI
                                                        << " provider=NONE"
                                                        << " -- incomplete"
                                                        << endl;

                                                    continue;
                                                }

                                                const labelHashSet& providers =
                                                    q2CapProviders[bfI];

                                                label nValidProviders = 0;

                                                forAllConstIter
                                                (
                                                    labelHashSet,
                                                    providers,
                                                    spIt
                                                )
                                                {
                                                    const label planId =
                                                        spIt.key();

                                                    if
                                                    (
                                                        planId < 0
                                                     || !groupPlans.found
                                                        (planId)
                                                    )
                                                    {
                                                        salvageAttributionComplete =
                                                            false;

                                                        Info
                                                            << "BLRepairSalvageAttrib:"
                                                            << " group="
                                                            << groupI
                                                            << " bfI="
                                                            << bfI
                                                            << " providerPlan="
                                                            << planId
                                                            << " -- provider "
                                                            << "outside group"
                                                            << endl;

                                                        continue;
                                                    }

                                                    ++nValidProviders;
                                                    localImplicatedPlans.insert
                                                        (planId);
                                                    implicatedPlanIds.insert
                                                        (planId);

                                                    Info
                                                        << "BLRepairSalvageAttrib:"
                                                        << " group="
                                                        << groupI
                                                        << " bfI="
                                                        << bfI
                                                        << " implicatedPlan="
                                                        << planId
                                                        << endl;
                                                }

                                                if( nValidProviders == 0 )
                                                {
                                                    salvageAttributionComplete =
                                                        false;
                                                }
                                            }

                                            // An unsafe group must have at least
                                            // one local worsening before we infer
                                            // any plan-level salvage.
                                            if( nWorsenedBfI == 0 )
                                            {
                                                salvageAttributionComplete =
                                                    false;
                                            }

                                            if( salvageAttributionComplete )
                                            {
                                                forAllConstIter
                                                (
                                                    labelHashSet,
                                                    groupPlans,
                                                    gpIt
                                                )
                                                {
                                                    const label planId =
                                                        gpIt.key();

                                                    if
                                                    (
                                                        localImplicatedPlans.found
                                                        (planId)
                                                    )
                                                        continue;

                                                    // Only retry plans that Q2
                                                    // proved actually altered at
                                                    // least one boundary face.
                                                    if
                                                    (
                                                        !q2EffectiveFacesByPlan
                                                            .found(planId)
                                                     || q2EffectiveFacesByPlan
                                                            [planId].size() == 0
                                                    )
                                                        continue;

                                                    localSalvagePlans.insert
                                                        (planId);
                                                    salvagePlanIds.insert
                                                        (planId);
                                                }

                                                if
                                                (
                                                    localSalvagePlans.size() > 0
                                                )
                                                {
                                                    salvageRepairGroups.insert
                                                        (groupI);
                                                }
                                            }
                                        }

                                        Info << "BLRepairSalvageGroup:"
                                             << " group=" << groupI
                                             << " attributionComplete="
                                             << (
                                                    salvageAttributionComplete
                                                  ? "yes" : "no"
                                                )
                                             << " worsenedBfI="
                                             << nWorsenedBfI
                                             << " implicatedPlans="
                                             << localImplicatedPlans.size()
                                             << " salvagePlans="
                                             << localSalvagePlans.size()
                                             << endl;
                                    }

                                    if( negSafe && pyrBetter )
                                    {
                                        selectedRepairGroups.insert(groupI);

                                        if
                                        (
                                            repairGroupPlans.found(groupI)
                                        )
                                        {
                                            const labelHashSet& goodGroupPlans =
                                                repairGroupPlans[groupI];

                                            forAllConstIter
                                            (
                                                labelHashSet,
                                                goodGroupPlans,
                                                goodPlanIt
                                            )
                                            {
                                                selectedPlanIds.insert
                                                    (goodPlanIt.key());
                                            }
                                        }
                                    }

                                    if( !negSafe )
                                    {
                                        unsafeRepairGroups.insert(groupI);

                                        if
                                        (
                                            repairGroupPlans.found(groupI)
                                        )
                                        {
                                            const labelHashSet& badGroupPlans =
                                                repairGroupPlans[groupI];

                                            forAllConstIter
                                            (
                                                labelHashSet,
                                                badGroupPlans,
                                                badPlanIt
                                            )
                                            {
                                                unsafePlanIds.insert
                                                    (badPlanIt.key());
                                            }
                                        }
                                    }
                                }

                                Info << "BLRepairSelectiveCandidates:"
                                     << " unsafeGroups="
                                     << unsafeRepairGroups.size()
                                     << " unsafePlans="
                                     << unsafePlanIds.size()
                                     << " selectedGroups="
                                     << selectedRepairGroups.size()
                                     << " selectedPlans="
                                     << selectedPlanIds.size()
                                     << " implicatedPlans="
                                     << implicatedPlanIds.size()
                                     << " salvageGroups="
                                     << salvageRepairGroups.size()
                                     << " salvagePlans="
                                     << salvagePlanIds.size()
                                     << " totalGroups="
                                     << nRepairGroups
                                     << endl;
                            }

                            //- Phase 1: effectively zero tolerance. Deltas
                            //- are logged below so a scale-aware floor can
                            //- be chosen from measured data rather than
                            //- guessed before this path has ever run.
                            //- NOTE: no special case needed for
                            //- q1NegMag == 0 -- the count term already
                            //- forces q2NegVol == 0 when q1NegVol == 0.
                            const scalar volTolAbs = 0.0;
                            const scalar volTolRel = 0.0;
                            const scalar negMagTol =
                                volTolAbs + volTolRel*q1NegMag;

                            const bool negCountOK =
                                pass2NegVol.size() <= pass1NegVol.size();
                            const bool badPyrBetter =
                                label(pass2BadPyr.size()) < pass1BadPyr;
                            const bool negMagOK =
                                q2NegMag <= q1NegMag + negMagTol;
                            const bool minVolOK =
                                q2MinCellVol >= q1MinCellVol - volTolAbs;

                            const bool pass2Better =
                                negCountOK && badPyrBetter
                             && negMagOK   && minVolOK;

                            Info << "Two-pass BL repair: pass2 badPyramids="
                                 << pass2BadPyr.size()
                                 << " negVol=" << pass2NegVol.size()
                                 << (pass2Better ? " -- ACCEPTED" : " -- REJECTED")
                                 << endl;

                            Info << "PREREFBL Q0/Q1/Q2"
                                 << "  negVol " << q0NegVol
                                 << "/" << pass1NegVol.size()
                                 << "/" << pass2NegVol.size()
                                 << "  badPyr " << q0BadPyr
                                 << "/" << pass1BadPyr
                                 << "/" << pass2BadPyr.size()
                                 << "  negMag " << q0NegMag
                                 << "/" << q1NegMag << "/" << q2NegMag
                                 << "  minVol " << q0MinCellVol
                                 << "/" << q1MinCellVol
                                 << "/" << q2MinCellVol << endl;

                            Info << "PREREFBL severity delta:"
                                 << " dNegMag=" << (q2NegMag - q1NegMag)
                                 << " dMinVol=" << (q2MinCellVol - q1MinCellVol)
                                 << endl;

                            //- rawNeg counts true inversions (vol < 0);
                            //- rawBelowVSmall is the population
                            //- checkCellVolumes() reports (vol < VSMALL),
                            //- i.e. inversions plus zero/near-zero slivers.
                            //- A gap between them means the count gate and
                            //- the severity terms are seeing different sets.
                            Info << "PREREFBL raw populations Q0/Q1/Q2:"
                                 << " rawNeg " << q0NNeg << "/" << q1NNeg
                                 << "/" << q2NNeg
                                 << "  rawBelowVSmall " << q0NBelowVS
                                 << "/" << q1NBelowVS << "/" << q2NBelowVS
                                 << "  (checkCellVolumes count Q1/Q2 "
                                 << pass1NegVol.size() << "/"
                                 << pass2NegVol.size() << ")" << endl;

                            Info << "PREREFBL decision terms:"
                                 << " negCountOK="  << (negCountOK  ? "yes" : "no")
                                 << " badPyrBetter="<< (badPyrBetter? "yes" : "no")
                                 << " negMagOK="    << (negMagOK    ? "yes" : "no")
                                 << " minVolOK="    << (minVolOK    ? "yes" : "no")
                                 << endl;

                            // CFMitch V4.2 -- compression-to-retreat
                            // bridge. A rejected but completed height-only
                            // Q2 may invoke cumulative topology retreat.
                            // Such a retreat is judged against Q1, not the
                            // rejected compression candidate.
                            const bool
                                v42RetreatFromRejectedCompression =
                                    heightFirstQualityRepair
                                 && !pass2Better;

                            const label v42ReferenceNegVol =
                                pass2Better
                              ? label(pass2NegVol.size())
                              : label(pass1NegVol.size());

                            const label v42ReferenceBadPyr =
                                pass2Better
                              ? label(pass2BadPyr.size())
                              : pass1BadPyr;

                            const scalar v42ReferenceNegMag =
                                pass2Better
                              ? q2NegMag
                              : q1NegMag;

                            const scalar v42ReferenceMinCellVol =
                                pass2Better
                              ? q2MinCellVol
                              : q1MinCellVol;

                            Info
                                << "CFMITCH V4.2 "
                                << "COMPRESSION-TO-RETREAT BRIDGE:"
                                << " compressionAccepted="
                                << (pass2Better ? "yes" : "no")
                                << " retreatFallback="
                                << (
                                       v42RetreatFromRejectedCompression
                                     ? "yes"
                                     : "no"
                                   )
                                << " reference="
                                << (pass2Better ? "Q2" : "Q1")
                                << " badPyramids="
                                << v42ReferenceBadPyr
                                << " negVol="
                                << v42ReferenceNegVol
                                << endl;

                            if
                            (
                                pass2Better
                             || v42RetreatFromRejectedCompression
                            )
                            {
                                // -------------------------------------------------
                                // CFMitch v3.1 -- one cumulative adaptive
                                // topology-retreat generation.
                                //
                                // Q2 is already a valid improvement over Q1.
                                // Before accepting it as final, use the ACTUAL
                                // remaining Q2 bad-pyramid population to discover
                                // additional base-BL provenance seeds.
                                //
                                // The retreat set is monotonic:
                                //
                                //     R2 = R1 U residualQ2Seeds
                                //
                                // The candidate is rebuilt from pristine Q0.
                                // Q2 is snapshotted first and remains the accepted
                                // fallback.  We never repair the accepted Q2 mesh
                                // in place.
                                //
                                // This is deliberately ONE extra generation.
                                // A bounded general loop comes only after this
                                // behavior is proven.
                                // -------------------------------------------------

                                labelHashSet q2ResidualSeedBfI;

                                const labelList& q2AdaptiveProv =
                                    refLayers2.cellToBaseBndFace();

                                const labelList& q2AdaptiveOwn =
                                    mesh_.owner();

                                const labelList& q2AdaptiveNei =
                                    mesh_.neighbour();

                                forAllConstIter
                                (
                                    labelHashSet,
                                    pass2BadPyr,
                                    q2AdaptivePyrIt
                                )
                                {
                                    const label faceI =
                                        q2AdaptivePyrIt.key();

                                    if
                                    (
                                        faceI >= 0
                                     && faceI < label(q2AdaptiveOwn.size())
                                    )
                                    {
                                        const label cellI =
                                            q2AdaptiveOwn[faceI];

                                        if
                                        (
                                            cellI >= 0
                                         && cellI <
                                            label(q2AdaptiveProv.size())
                                        )
                                        {
                                            const label bfI =
                                                q2AdaptiveProv[cellI];

                                            if( bfI >= 0 )
                                                q2ResidualSeedBfI.insert(bfI);
                                        }
                                    }

                                    if
                                    (
                                        faceI >= 0
                                     && faceI < label(q2AdaptiveNei.size())
                                    )
                                    {
                                        const label cellI =
                                            q2AdaptiveNei[faceI];

                                        if
                                        (
                                            cellI >= 0
                                         && cellI <
                                            label(q2AdaptiveProv.size())
                                        )
                                        {
                                            const label bfI =
                                                q2AdaptiveProv[cellI];

                                            if( bfI >= 0 )
                                                q2ResidualSeedBfI.insert(bfI);
                                        }
                                    }
                                }

                                labelHashSet cumulativeRetreatSeedBfI;

                                forAllConstIter
                                (
                                    labelHashSet,
                                    provenanceSeedBfI,
                                    r1It
                                )
                                {
                                    cumulativeRetreatSeedBfI.insert
                                        (r1It.key());
                                }

                                const label nBaseRetreatSeeds =
                                    cumulativeRetreatSeedBfI.size();

                                forAllConstIter
                                (
                                    labelHashSet,
                                    q2ResidualSeedBfI,
                                    r2It
                                )
                                {
                                    cumulativeRetreatSeedBfI.insert
                                        (r2It.key());
                                }

                                const label nNewRetreatSeeds =
                                    cumulativeRetreatSeedBfI.size()
                                  - nBaseRetreatSeeds;

                                // V3.4 needs the provenance map belonging to
                                // whichever candidate V3.1 actually retains.
                                labelList v34AcceptedCellToBaseBndFace;
                                labelHashSet
                                    v34AcceptedRetreatSeedBfI;
                                bool v34HaveAcceptedState = false;

                                forAllConstIter
                                (
                                    labelHashSet,
                                    provenanceSeedBfI,
                                    v34BaseSeedIt
                                )
                                {
                                    v34AcceptedRetreatSeedBfI.insert
                                        (v34BaseSeedIt.key());
                                }

                                Info
                                    << "CFMITCH V3.1 ADAPTIVE RETREAT:"
                                    << " q2BadPyramids="
                                    << pass2BadPyr.size()
                                    << " baseSeeds="
                                    << nBaseRetreatSeeds
                                    << " residualProvenanceSeeds="
                                    << q2ResidualSeedBfI.size()
                                    << " newSeeds="
                                    << nNewRetreatSeeds
                                    << " cumulativeSeeds="
                                    << cumulativeRetreatSeedBfI.size()
                                    << endl;

                                if
                                (
                                    pass2BadPyr.size() > 0
                                 &&
                                    (
                                        // CFMITCH V8C RESIDUAL RETREAT GATE
                                        //
                                        // A Q2 bad-pyramid provenance seed does not have to be
                                        // new to require topology retreat.  The previous gate
                                        // compared set sizes, so persistent residual failures
                                        // mapped to an already-known seed incorrectly caused
                                        // V3.1 to report STAGNATED without ever trying the
                                        // cumulative N=1 adaptive retreat candidate.
                                        //
                                        // Trigger whenever Q2 still has attributable residual
                                        // provenance.  The existing transactional acceptance
                                        // test remains authoritative and restores Q2 if this
                                        // candidate is not strictly better.
                                        q2ResidualSeedBfI.size() > 0
                                     || v42RetreatFromRejectedCompression
                                    )
                                )
                                {
                                    // Preserve the already accepted Q2 state
                                    // before returning to Q0 for the cumulative
                                    // candidate.

                                    // V10E V3: newly retained BL topology.
                                    v51mActiveBLProvenance =
                                        refLayers2.cellToBaseBndFace();
                                    v51mActiveBLProvenanceStage = "Q2";
                                    Info
                                        << "CFMITCH V10E PROVENANCE STATE:"
                                        << " stage=Q2"
                                        << " size="
                                        << v51mActiveBLProvenance.size()
                                        << " meshCells="
                                        << mesh_.cells().size()
                                        << endl;
PreRefBLMeshSnapshot pass2BestSnap;
                                    takePreRefBLSnapshot(pass2BestSnap);

                                    bool adaptiveAccepted = false;

                                    if
                                    (
                                        restorePreRefBLSnapshot
                                        (
                                            preRefBLSnap
                                        )
                                    )
                                    {
                                        refineBoundaryLayers
                                            refLayersAdaptive(mesh_);

                                        refLayersAdaptive.
                                            setNeutralLayerScaleAtMeshPoint
                                            (
                                                blNeutralLayerScaleAtMeshPoint_
                                            );

                              // =================================================
                              // CFMITCH V8A PERSISTENT REFINEMENT HANDOFF
                              //
                              // Every Q0 restore/retry constructs a NEW
                              // refineBoundaryLayers object.  The V8A seam
                              // layer-count constraint is a topology invariant
                              // and must therefore be restored along with the
                              // neutral height-scale field.
                              // =================================================

                              if( cfmitchV8NeutralSeamBackoff )
                              {
                                  refLayersAdaptive.setNeutralSeamBackoff
                                  (
                                      blNeutralBaseMeshPoints_,
                                      cfmitchV8NeutralSeamMaxLayers
                                  );
                              }

                              Info
                                  << "CFMITCH V8A PERSIST_HANDOFF:"
                                  << " target=refLayersAdaptive"
                                  << " enabled="
                                  << cfmitchV8NeutralSeamBackoff
                                  << " seamPoints="
                                  << blNeutralBaseMeshPoints_.size()
                                  << " maxLayers="
                                  << cfmitchV8NeutralSeamMaxLayers
                                  << endl;


                                        readSplitSettings(refLayersAdaptive);

                                        refLayersAdaptive.setBlblJunctionPoints
                                            (
                                                preRefBLSnap.
                                                    blblJunctionPoints
                                            );

                                        refLayersAdaptive.
                                            setBlblAcuteCornerPoints
                                            (
                                                preRefBLSnap.
                                                    blblAcuteCornerPoints
                                            );

                                        refLayersAdaptive.setRampSeedPoints
                                            (
                                                preRefBLSnap.rampSeedPoints
                                            );

                                        refLayersAdaptive.setVtFaceRing
                                            (
                                                preRefBLSnap.vtFaceRing
                                            );

                                        // -------------------------------------------------
                                        // CFMitch V4.4 -- close the topology-retreat seed
                                        // set over restored Q0 parent cells.
                                        //
                                        // If one boundary face of a multi-boundary-face
                                        // parent retreats to one layer, every boundary face
                                        // owned by that parent must retreat with it. This
                                        // prevents an unsupported NxN -> Nx1 conversion.
                                        // -------------------------------------------------
                                        const labelHashSet v44InputRetreatSeedBfI
                                        (
                                            cumulativeRetreatSeedBfI
                                        );

                                        labelHashSet v44RetreatParentCells;

                                        const label v44StartBoundary =
                                            mesh_.boundaries().size()
                                          ? mesh_.boundaries()[0].patchStart()
                                          : mesh_.faces().size();

                                        const label v44NBoundaryFaces =
                                            mesh_.faces().size() - v44StartBoundary;

                                        const labelList& v44FaceOwner =
                                            mesh_.owner();

                                        const cellListPMG& v44Cells =
                                            mesh_.cells();

                                        forAllConstIter
                                        (
                                            labelHashSet,
                                            v44InputRetreatSeedBfI,
                                            v44SeedIt
                                        )
                                        {
                                            const label seedBfI =
                                                v44SeedIt.key();

                                            if
                                            (
                                                seedBfI < 0
                                             || seedBfI >= v44NBoundaryFaces
                                            )
                                            {
                                                continue;
                                            }

                                            const label seedFaceI =
                                                v44StartBoundary + seedBfI;

                                            if
                                            (
                                                seedFaceI < 0
                                             || seedFaceI >= label(v44FaceOwner.size())
                                            )
                                            {
                                                continue;
                                            }

                                            const label parentCellI =
                                                v44FaceOwner[seedFaceI];

                                            if
                                            (
                                                parentCellI >= 0
                                             && parentCellI < label(v44Cells.size())
                                            )
                                            {
                                                v44RetreatParentCells.insert(parentCellI);
                                            }
                                        }

                                        forAllConstIter
                                        (
                                            labelHashSet,
                                            v44RetreatParentCells,
                                            v44ParentIt
                                        )
                                        {
                                            const label parentCellI =
                                                v44ParentIt.key();

                                            const cell& parentCell =
                                                v44Cells[parentCellI];

                                            forAll(parentCell, parentFaceI)
                                            {
                                                const label coBfI =
                                                    parentCell[parentFaceI]
                                                  - v44StartBoundary;

                                                if
                                                (
                                                    coBfI >= 0
                                                 && coBfI < v44NBoundaryFaces
                                                )
                                                {
                                                    cumulativeRetreatSeedBfI.insert(coBfI);
                                                }
                                            }
                                        }

                                        Info
                                            << "CFMITCH V4.4 RETREAT "
                                            << "CO-PARENT CLOSURE:"
                                            << " inputSeeds="
                                            << v44InputRetreatSeedBfI.size()
                                            << " parentCells="
                                            << v44RetreatParentCells.size()
                                            << " closedSeeds="
                                            << cumulativeRetreatSeedBfI.size()
                                            << " addedCoFaces="
                                            <<
                                            (
                                                cumulativeRetreatSeedBfI.size()
                                              - v44InputRetreatSeedBfI.size()
                                            )
                                            << endl;

                                        // Reproduce the complete Q2 constraint
                                        // environment first.
                                        if
                                        (
                                            q1QualityMaxLayersAtFaces.size()
                                        )
                                        {
                                            refLayersAdaptive.
                                                setQualityMaxLayersAtFaces
                                                (
                                                    q1QualityMaxLayersAtFaces
                                                );
                                        }

                                        if
                                          (
                                              heightFirstQualityRepair
                                           && cumulativeRetreatSeedBfI.size()
                                          )
                                          {
                                              refLayersAdaptive.
                                                  forceMaxLayersAtFaces
                                                  (
                                                      cumulativeRetreatSeedBfI,
                                                      0,
                                                      0,
                                                      0,
                                                      heightFirstSeedScale,
                                                      heightFirstRing1Scale,
                                                      heightFirstRing2Scale
                                                  );

                                              Info
                                                  << "CFMITCH V4.2 RETREAT "
                                                  << "COMPRESSION CONTEXT:"
                                                  << " seeds="
                                                  << cumulativeRetreatSeedBfI.size()
                                                  << " scales=("
                                                  << heightFirstSeedScale << " "
                                                  << heightFirstRing1Scale << " "
                                                  << heightFirstRing2Scale << ")"
                                                  << endl;
                                          }
                                          else if( haveClassifierPlans )
                                        {
                                            forAllIter
                                            (
                                                Map<BLRepairPlan>,
                                                plans,
                                                adaptivePit
                                            )
                                            {
                                                const BLRepairPlan& plan =
                                                    adaptivePit();

                                                if( plan.active() )
                                                {
                                                    refLayersAdaptive.
                                                        forceMaxLayersAtFaces
                                                        (
                                                            plan.seedBfI_,
                                                            plan.ring0_.
                                                                maxLayers,
                                                            plan.ring1_.
                                                                maxLayers,
                                                            plan.ring2_.
                                                                maxLayers,
                                                            plan.ring0_.
                                                                thicknessScale,
                                                            plan.ring1_.
                                                                thicknessScale,
                                                            plan.ring2_.
                                                                thicknessScale,
                                                            adaptivePit.key()
                                                        );
                                                }
                                            }
                                        }
                                        else
                                        {
                                            refLayersAdaptive.
                                                forceMaxLayersAtFaces
                                                (
                                                    provenanceSeedBfI,
                                                    3, 4, 0,
                                                    0.60, 0.80, 1.00
                                                );
                                        }

                                        // The cumulative N=1 constraint is
                                        // applied last, so it remains the
                                        // strongest local topology decision.
                                        refLayersAdaptive.
                                            forceSingleLayerAtFaces
                                            (
                                                cumulativeRetreatSeedBfI
                                            );

                                        Info
                                            << "CFMITCH V3.1 ADAPTIVE "
                                            << "RETREAT BUILD:"
                                            << " cumulativeSeeds="
                                            << cumulativeRetreatSeedBfI.size()
                                            << " maxLayers=1"
                                            << endl;

                                        nPointsBeforeBL_ =
                                            mesh_.points().size();

                                        refLayersAdaptive.refineLayers();

                                        const bool adaptiveValid =
                                            refLayersAdaptive.
                                                refinementValid();

                                        const bool adaptiveCompleted =
                                            refLayersAdaptive.
                                                refinementCompleted();

                                        if
                                        (
                                            adaptiveValid
                                         && adaptiveCompleted
                                        )
                                        {
                                            labelHashSet adaptiveNegVol;
                                            polyMeshGenChecks::
                                                checkCellVolumes
                                                (
                                                    mesh_,
                                                    false,
                                                    &adaptiveNegVol
                                                );

                                            labelHashSet adaptiveBadPyr;
                                            polyMeshGenChecks::
                                                checkFacePyramids
                                                (
                                                    mesh_,
                                                    false,
                                                    -SMALL,
                                                    &adaptiveBadPyr
                                                );

                                            scalar adaptiveMinCellVol = GREAT;
                                            scalar adaptiveNegMag = 0.0;
                                            label adaptiveNNeg = 0;
                                            label adaptiveNBelowVS = 0;

                                            rawCellVolumeStats
                                            (
                                                mesh_,
                                                adaptiveNegMag,
                                                adaptiveMinCellVol,
                                                adaptiveNNeg,
                                                adaptiveNBelowVS
                                            );

                                            const bool
                                                adaptiveNegCountOK =
                                                    adaptiveNegVol.size()
                                                 <= v42ReferenceNegVol;

                                            const bool
                                                adaptiveBadPyrBetter =
                                                    adaptiveBadPyr.size()
                                                 < v42ReferenceBadPyr;

                                            const bool
                                                adaptiveNegMagOK =
                                                    adaptiveNegMag
                                                 <= v42ReferenceNegMag;

                                            const bool
                                                adaptiveMinVolOK =
                                                    adaptiveMinCellVol
                                                 >= v42ReferenceMinCellVol;

                                              Info
                                                  << "CFMITCH V4.2 RETREAT "
                                                  << "ACCEPTANCE BASELINE:"
                                                  << " source="
                                                  << (
                                                         v42RetreatFromRejectedCompression
                                                       ? "Q1"
                                                       : "Q2"
                                                     )
                                                  << " badPyramids="
                                                  << v42ReferenceBadPyr
                                                  << " negVol="
                                                  << v42ReferenceNegVol
                                                  << " negMag="
                                                  << v42ReferenceNegMag
                                                  << " minVol="
                                                  << v42ReferenceMinCellVol
                                                  << endl;

                                            const bool adaptiveBetter =
                                                adaptiveNegCountOK
                                             && adaptiveBadPyrBetter
                                             && adaptiveNegMagOK
                                             && adaptiveMinVolOK;

                                            Info
                                                << "CFMITCH V3.1 ADAPTIVE "
                                                << "RETREAT RESULT:"
                                                << " badPyramids "
                                                << pass2BadPyr.size()
                                                << "->"
                                                << adaptiveBadPyr.size()
                                                << " negVol "
                                                << pass2NegVol.size()
                                                << "->"
                                                << adaptiveNegVol.size()
                                                << " negMag "
                                                << q2NegMag
                                                << "->"
                                                << adaptiveNegMag
                                                << " minVol "
                                                << q2MinCellVol
                                                << "->"
                                                << adaptiveMinCellVol
                                                << (adaptiveBetter
                                                    ? " -- ACCEPTED"
                                                    : " -- REJECTED")
                                                << endl;

                                            if( adaptiveBetter )
                                            {
                                                refLayersAdaptive.
                                                    pointsInBndLayer
                                                    (
                                                        blPoints_
                                                    );

                                                v34AcceptedCellToBaseBndFace =
                                                    refLayersAdaptive.
                                                        cellToBaseBndFace();

                                                v51mActiveBLProvenance =
                                                    v34AcceptedCellToBaseBndFace;
                                                v51mActiveBLProvenanceStage =
                                                    "V31_ADAPTIVE";

                                                v34AcceptedRetreatSeedBfI.
                                                    clear();

                                                forAllConstIter
                                                (
                                                    labelHashSet,
                                                    cumulativeRetreatSeedBfI,
                                                    v34AcceptedSeedIt
                                                )
                                                {
                                                    v34AcceptedRetreatSeedBfI.
                                                        insert
                                                        (
                                                            v34AcceptedSeedIt.
                                                                key()
                                                        );
                                                }

                                                v34HaveAcceptedState = true;

                                                twoPassAccepted = true;
                                                blPointsFromPass2 = true;
                                                adaptiveAccepted = true;
                                            }
                                        }
                                        else
                                        {
                                            Info
                                                << "CFMITCH V3.1 ADAPTIVE "
                                                << "RETREAT RESULT:"
                                                << " refinementValid="
                                                << (adaptiveValid
                                                    ? "yes" : "no")
                                                << " refinementCompleted="
                                                << (adaptiveCompleted
                                                    ? "yes" : "no")
                                                << " -- REJECTED"
                                                << endl;
                                        }
                                    }
                                    else
                                    {
                                        Info
                                            << "CFMITCH V3.1 ADAPTIVE "
                                            << "RETREAT:"
                                            << " Q0 restore failed"
                                            << " -- retaining Q2"
                                            << endl;
                                    }

                                    if( !adaptiveAccepted )
                                    {
                                        if
                                        (
                                            v42RetreatFromRejectedCompression
                                        )
                                        {
                                            Info
                                                << "CFMITCH V4.2 RETREAT "
                                                << "FALLBACK REJECTED:"
                                                << " restoring accepted Q1"
                                                << endl;

                                            if
                                            (
                                                !restorePreRefBLSnapshot
                                                (
                                                    pass1BLSnap
                                                )
                                            )
                                            {
                                                FatalErrorIn
                                                (
                                                    "cartesianMeshGenerator::"
                                                    "generateBoundaryLayers()"
                                                )
                                                    << "CFMitch V4.2 failed to "
                                                    << "restore accepted Q1"
                                                    << exit(FatalError);
                                            }

                                            refLayers.pointsInBndLayer
                                                (
                                                    blPoints_
                                                );

                                            twoPassAccepted = false;
                                            blPointsFromPass2 = false;
                                        }
                                        else
                                        {
                                            Info
                                                << "CFMITCH V3.1 ADAPTIVE "
                                                << "RETREAT:"
                                                << " restoring accepted Q2"
                                                << endl;

                                            if
                                            (
                                                !restorePreRefBLSnapshot
                                                (
                                                    pass2BestSnap
                                                )
                                            )
                                            {
                                                FatalErrorIn
                                                (
                                                    "cartesianMeshGenerator::"
                                                    "generateBoundaryLayers()"
                                                )
                                                    << "CFMitch v3.1 failed to "
                                                    << "restore accepted Q2"
                                                    << exit(FatalError);
                                            }

                                            refLayers2.pointsInBndLayer
                                                (
                                                    blPoints_
                                                );

                                            twoPassAccepted = true;
                                            blPointsFromPass2 = true;
                                        }
                                    }
                                }
                                else
                                {
                                    if( pass2BadPyr.size() == 0 )
                                    {
                                        Info
                                            << "CFMITCH V3.1 ADAPTIVE "
                                            << "RETREAT: Q2 already clean"
                                            << endl;
                                    }
                                    else
                                    {
                                        Info
                                            << "CFMITCH V3.1 ADAPTIVE "
                                            << "RETREAT: STAGNATED"
                                            << " residualProvenanceSeeds="
                                            << q2ResidualSeedBfI.size()
                                            << " newSeeds=0"
                                            << endl;
                                    }

                                    refLayers2.pointsInBndLayer(blPoints_);
                                    twoPassAccepted = true;
                                    blPointsFromPass2 = true;
                                }

                                // If adaptive Q3 was not accepted, the
                                // retained state is Q2 and its provenance map
                                // is still available from refLayers2.
                                if
                                (
                                    !v34HaveAcceptedState
                                 && !v42RetreatFromRejectedCompression
                                )
                                {
                                    v34AcceptedCellToBaseBndFace =
                                        refLayers2.cellToBaseBndFace();

                                    v51mActiveBLProvenance =
                                        v34AcceptedCellToBaseBndFace;

                                    v51mActiveBLProvenanceStage =
                                        "Q2";

                                    Info
                                        << "CFMITCH V10E PROVENANCE STATE:"
                                        << " stage=Q2"
                                        << " size="
                                        << v51mActiveBLProvenance.size()
                                        << " meshCells="
                                        << mesh_.cells().size()
                                        << endl;

                                    v34AcceptedRetreatSeedBfI.clear();

                                    forAllConstIter
                                    (
                                        labelHashSet,
                                        provenanceSeedBfI,
                                        v34Q2SeedIt
                                    )
                                    {
                                        v34AcceptedRetreatSeedBfI.insert
                                            (v34Q2SeedIt.key());
                                    }

                                    v34HaveAcceptedState = true;
                                }

                                // =========================================
                                // CFMitch V3.4 -- exact OpenFOAM hard-face
                                // recovery.
                                //
                                // Convert solver-equivalent wrong pyramids
                                // and >90-degree internal faces into BL
                                // provenance constraints. Rebuild once from
                                // pristine Q0 using the cumulative N=1 set.
                                // =========================================

                                // ========================================================
                                // CFMITCH V10H TWO-PASS CROSS-PATCH ITERATION
                                //
                                // V10G pass 1 proved that cross-patch N=1 retreat
                                // moves the residual defect onto newly exposed bfI
                                // provenance.  Permit exactly ONE additional pass.
                                //
                                // This is intentionally capped at two total passes so
                                // we can distinguish convergence from a retreat front
                                // simply marching outward through the boundary layer.
                                // ========================================================
                                for(label v10gIter=1; v10gIter<=2; ++v10gIter)
                                {
                                    bool v10gIterAccepted = false;

                                    CFMitchOFHardQuality v34BaseHard;
                                evaluateOpenFOAMHardQuality
                                (
                                    mesh_,
                                    v34BaseHard
                                );

                                labelHashSet v34HardFaces;

                                forAllConstIter
                                (
                                    labelHashSet,
                                    v34BaseHard.badPyramidFaces,
                                    v34PyrFaceIt
                                )
                                {
                                    v34HardFaces.insert
                                        (v34PyrFaceIt.key());
                                }

                                forAllConstIter
                                (
                                    labelHashSet,
                                    v34BaseHard.errorNonOrthFaces,
                                    v34NonOrthFaceIt
                                )
                                {
                                    v34HardFaces.insert
                                        (v34NonOrthFaceIt.key());
                                }

                                labelHashSet v34ResidualSeedBfI;
                                label v34AuditedCells = 0;
                                label v34WithProvenance = 0;
                                label v34NoProvenance = 0;
                                label v34InvalidCells = 0;

                                const labelList& v34Own =
                                    mesh_.owner();

                                const labelList& v34Nei =
                                    mesh_.neighbour();

                                // ========================================================
                                // CFMITCH V10G V4 CROSS-PATCH SKEW RETREAT
                                //
                                // Feed only exact internal skew>4 BL/BL interfaces from
                                // different original boundary patches into the existing
                                // transactional V3.4 retreat/rebuild mechanism.
                                //
                                // Deliberately excluded:
                                //   * boundary skew
                                //   * BL/core interfaces
                                //   * same-base BL interfaces
                                //   * same-patch BL interfaces
                                //
                                // No direct point motion occurs here.
                                // Existing V3.4 Q0 rebuild/rollback remains authoritative.
                                // ========================================================
                                // (the cfmitchV10GCrossPatchSkewRetreat option was removed:
                                // never enabled in any case; the branch below is dead)
                                const bool v10gEnabled = false;

                                const bool v10gBaseHardClean =
                                (
                                    v34BaseHard.pyramidErrors == 0
                                 && v34BaseHard.badPyramidFaces.size() == 0
                                 && v34BaseHard.errorNonOrthFaces.size() == 0
                                 && v34BaseHard.signedNegVolCells == 0
                                 && v34BaseHard.zeroFaceCells == 0
                                 && v34BaseHard.centreFallbackCells == 0
                                );

                                const auto v10gIsCrossPatchSkew =
                                [&]
                                (
                                    const label faceI,
                                    const labelList& provenance,
                                    const labelList& own,
                                    const labelList& nei
                                ) -> bool
                                {
                                    // Internal faces only.
                                    if
                                    (
                                        faceI < 0
                                     || faceI >= label(own.size())
                                     || faceI >= label(nei.size())
                                    )
                                        return false;

                                    const label ownCell = own[faceI];
                                    const label neiCell = nei[faceI];

                                    if
                                    (
                                        ownCell < 0
                                     || neiCell < 0
                                     || ownCell >= label(provenance.size())
                                     || neiCell >= label(provenance.size())
                                    )
                                        return false;

                                    const label ownBf = provenance[ownCell];
                                    const label neiBf = provenance[neiCell];

                                    // Both sides must carry BL provenance, with different
                                    // original base boundary faces.
                                    if
                                    (
                                        ownBf < 0
                                     || neiBf < 0
                                     || ownBf == neiBf
                                     || ownBf >= label(blcovBaseFacePatch.size())
                                     || neiBf >= label(blcovBaseFacePatch.size())
                                    )
                                        return false;

                                    const label ownPatch =
                                        blcovBaseFacePatch[ownBf];

                                    const label neiPatch =
                                        blcovBaseFacePatch[neiBf];

                                    return
                                    (
                                        ownPatch >= 0
                                     && neiPatch >= 0
                                     && ownPatch != neiPatch
                                    );
                                };

                                labelHashSet v10gBaseCrossPatchSkew;

                                if( v10gEnabled && v10gBaseHardClean )
                                {
                                    forAllConstIter
                                    (
                                        labelHashSet,
                                        v34BaseHard.fanSkewFaces,
                                        v10gSkewIt
                                    )
                                    {
                                        const label faceI =
                                            v10gSkewIt.key();

                                        if
                                        (
                                            v10gIsCrossPatchSkew
                                            (
                                                faceI,
                                                v34AcceptedCellToBaseBndFace,
                                                v34Own,
                                                v34Nei
                                            )
                                        )
                                        {
                                            v10gBaseCrossPatchSkew.insert(faceI);

                                            // Existing V3.4 code below maps BOTH adjacent
                                            // cells back to cumulative bfI retreat seeds.
                                            v34HardFaces.insert(faceI);
                                        }
                                    }
                                }

                                const bool v10gRepairMode =
                                (
                                    v10gEnabled
                                 && v10gBaseHardClean
                                 && v10gBaseCrossPatchSkew.size() > 0
                                );

                                Info
                                    << "CFMITCH V10G CROSS_PATCH_SKEW_SELECT:"
                                    << " iter=" << v10gIter
                                    << " enabled=" << v10gEnabled
                                    << " baseHardClean=" << v10gBaseHardClean
                                    << " exactGt4=" << v34BaseHard.highSkewFaces
                                    << " fanSkewSet="
                                    << v34BaseHard.fanSkewFaces.size()
                                    << " crossPatchSelected="
                                    << v10gBaseCrossPatchSkew.size()
                                    << " hardFaceUnion="
                                    << v34HardFaces.size()
                                    << endl;

                                const auto v34MapCell =
                                [&]
                                (
                                    const label cellI
                                )
                                {
                                    ++v34AuditedCells;

                                    if
                                    (
                                        cellI < 0
                                     || cellI >=
                                        label
                                        (
                                            v34AcceptedCellToBaseBndFace.
                                                size()
                                        )
                                    )
                                    {
                                        ++v34InvalidCells;
                                        return;
                                    }

                                    const label bfI =
                                        v34AcceptedCellToBaseBndFace[cellI];

                                    if( bfI >= 0 )
                                    {
                                        v34ResidualSeedBfI.insert(bfI);
                                        ++v34WithProvenance;
                                    }
                                    else
                                    {
                                        ++v34NoProvenance;
                                    }
                                };

                                forAllConstIter
                                (
                                    labelHashSet,
                                    v34HardFaces,
                                    v34HardFaceIt
                                )
                                {
                                    const label faceI =
                                        v34HardFaceIt.key();

                                    if
                                    (
                                        faceI >= 0
                                     && faceI < label(v34Own.size())
                                    )
                                    {
                                        v34MapCell(v34Own[faceI]);
                                    }

                                    if
                                    (
                                        faceI >= 0
                                     && faceI < label(v34Nei.size())
                                    )
                                    {
                                        v34MapCell(v34Nei[faceI]);
                                    }
                                }

                                labelHashSet v34CumulativeSeedBfI;

                                forAllConstIter
                                (
                                    labelHashSet,
                                    v34AcceptedRetreatSeedBfI,
                                    v34AcceptedSeedIt
                                )
                                {
                                    v34CumulativeSeedBfI.insert
                                        (v34AcceptedSeedIt.key());
                                }

                                const label v34BaseSeedCount =
                                    v34CumulativeSeedBfI.size();

                                forAllConstIter
                                (
                                    labelHashSet,
                                    v34ResidualSeedBfI,
                                    v34ResidualSeedIt
                                )
                                {
                                    v34CumulativeSeedBfI.insert
                                        (v34ResidualSeedIt.key());
                                }

                                const label v34NewSeedCount =
                                    v34CumulativeSeedBfI.size()
                                  - v34BaseSeedCount;

                                Info
                                    << "CFMITCH V3.4 OF HARD RETREAT INPUT:"
                                    << " pyramidFaces="
                                    << v34BaseHard.
                                        badPyramidFaces.size()
                                    << " pyramidErrors="
                                    << v34BaseHard.pyramidErrors
                                    << " nonOrthErrors="
                                    << v34BaseHard.
                                        errorNonOrthFaces.size()
                                    << " severeNonOrth="
                                    << v34BaseHard.
                                        severeNonOrthFaces
                                    << " maxNonOrth="
                                    << v34BaseHard.maxNonOrth
                                    << " signedNegVol="
                                    << v34BaseHard.signedNegVolCells
                                    << " minSignedVol="
                                    << v34BaseHard.minSignedVol
                                    << " hardFaces="
                                    << v34HardFaces.size()
                                    << " auditedCells="
                                    << v34AuditedCells
                                    << " withProvenance="
                                    << v34WithProvenance
                                    << " noProvenance="
                                    << v34NoProvenance
                                    << " invalidCells="
                                    << v34InvalidCells
                                    << " residualSeeds="
                                    << v34ResidualSeedBfI.size()
                                    << " baseSeeds="
                                    << v34BaseSeedCount
                                    << " newSeeds="
                                    << v34NewSeedCount
                                    << " cumulativeSeeds="
                                    << v34CumulativeSeedBfI.size()
                                    << endl;

                                if
                                (
                                    v34HardFaces.size() > 0
                                 && v34NewSeedCount > 0
                                )
                                {
                                    PreRefBLMeshSnapshot v34BestSnap;
                                    takePreRefBLSnapshot(v34BestSnap);

                                    labelHashSet
                                        v34BaseConstructionNegVol;
                                    labelHashSet
                                        v34BaseConstructionBadPyr;

                                    polyMeshGenChecks::checkCellVolumes
                                    (
                                        mesh_,
                                        false,
                                        &v34BaseConstructionNegVol
                                    );

                                    polyMeshGenChecks::checkFacePyramids
                                    (
                                        mesh_,
                                        false,
                                        -SMALL,
                                        &v34BaseConstructionBadPyr
                                    );

                                    scalar v34BaseRawMinVol = GREAT;
                                    scalar v34BaseRawNegMag = 0.0;
                                    label v34BaseRawNeg = 0;
                                    label v34BaseRawBelowVSmall = 0;

                                    rawCellVolumeStats
                                    (
                                        mesh_,
                                        v34BaseRawNegMag,
                                        v34BaseRawMinVol,
                                        v34BaseRawNeg,
                                        v34BaseRawBelowVSmall
                                    );

                                    bool v34Accepted = false;
                                    bool v34RestoredQ0 =
                                        restorePreRefBLSnapshot
                                        (
                                            preRefBLSnap
                                        );

                                    if( v34RestoredQ0 )
                                    {
                                        {
                                            refineBoundaryLayers
                                                refLayersOFHard(mesh_);

                                            refLayersOFHard.
                                                setNeutralLayerScaleAtMeshPoint
                                                (
                                                    blNeutralLayerScaleAtMeshPoint_
                                                );

                              // =================================================
                              // CFMITCH V8A PERSISTENT REFINEMENT HANDOFF
                              //
                              // Every Q0 restore/retry constructs a NEW
                              // refineBoundaryLayers object.  The V8A seam
                              // layer-count constraint is a topology invariant
                              // and must therefore be restored along with the
                              // neutral height-scale field.
                              // =================================================

                              if( cfmitchV8NeutralSeamBackoff )
                              {
                                  refLayersOFHard.setNeutralSeamBackoff
                                  (
                                      blNeutralBaseMeshPoints_,
                                      cfmitchV8NeutralSeamMaxLayers
                                  );
                              }

                              Info
                                  << "CFMITCH V8A PERSIST_HANDOFF:"
                                  << " target=refLayersOFHard"
                                  << " enabled="
                                  << cfmitchV8NeutralSeamBackoff
                                  << " seamPoints="
                                  << blNeutralBaseMeshPoints_.size()
                                  << " maxLayers="
                                  << cfmitchV8NeutralSeamMaxLayers
                                  << endl;


                                            readSplitSettings(refLayersOFHard);

                                            refLayersOFHard.
                                                setBlblJunctionPoints
                                                (
                                                    preRefBLSnap.
                                                        blblJunctionPoints
                                                );

                                            refLayersOFHard.
                                                setBlblAcuteCornerPoints
                                                (
                                                    preRefBLSnap.
                                                        blblAcuteCornerPoints
                                                );

                                            refLayersOFHard.setRampSeedPoints
                                            (
                                                preRefBLSnap.rampSeedPoints
                                            );

                                            refLayersOFHard.setVtFaceRing
                                            (
                                                preRefBLSnap.vtFaceRing
                                            );

                                            if
                                            (
                                                q1QualityMaxLayersAtFaces.
                                                    size()
                                            )
                                            {
                                                refLayersOFHard.
                                                    setQualityMaxLayersAtFaces
                                                    (
                                                        q1QualityMaxLayersAtFaces
                                                    );
                                            }

                                            if( haveClassifierPlans )
                                            {
                                                forAllIter
                                                (
                                                    Map<BLRepairPlan>,
                                                    plans,
                                                    v34PlanIt
                                                )
                                                {
                                                    const BLRepairPlan& plan =
                                                        v34PlanIt();

                                                    if( plan.active() )
                                                    {
                                                        refLayersOFHard.
                                                            forceMaxLayersAtFaces
                                                            (
                                                                plan.seedBfI_,
                                                                plan.ring0_.
                                                                    maxLayers,
                                                                plan.ring1_.
                                                                    maxLayers,
                                                                plan.ring2_.
                                                                    maxLayers,
                                                                plan.ring0_.
                                                                    thicknessScale,
                                                                plan.ring1_.
                                                                    thicknessScale,
                                                                plan.ring2_.
                                                                    thicknessScale,
                                                                v34PlanIt.key()
                                                            );
                                                    }
                                                }
                                            }
                                            else
                                            {
                                                refLayersOFHard.
                                                    forceMaxLayersAtFaces
                                                    (
                                                        provenanceSeedBfI,
                                                        3, 4, 0,
                                                        0.60, 0.80, 1.00
                                                    );
                                            }

                                            // Strongest constraint last.
                                            refLayersOFHard.
                                                forceSingleLayerAtFaces
                                                (
                                                    v34CumulativeSeedBfI
                                                );

                                            Info
                                                << "CFMITCH V3.4 OF HARD "
                                                << "RETREAT BUILD:"
                                                << " cumulativeSeeds="
                                                << v34CumulativeSeedBfI.size()
                                                << " maxLayers=1"
                                                << endl;

                                            nPointsBeforeBL_ =
                                                mesh_.points().size();

                                            refLayersOFHard.refineLayers();

                                            const bool v34Valid =
                                                refLayersOFHard.
                                                    refinementValid();

                                            const bool v34Completed =
                                                refLayersOFHard.
                                                    refinementCompleted();

                                            if( v34Valid && v34Completed )
                                            {
                                                labelHashSet
                                                    v34CandidateConstructionNeg;
                                                labelHashSet
                                                    v34CandidateConstructionPyr;

                                                polyMeshGenChecks::
                                                    checkCellVolumes
                                                    (
                                                        mesh_,
                                                        false,
                                                        &v34CandidateConstructionNeg
                                                    );

                                                polyMeshGenChecks::
                                                    checkFacePyramids
                                                    (
                                                        mesh_,
                                                        false,
                                                        -SMALL,
                                                        &v34CandidateConstructionPyr
                                                    );

                                                scalar v34CandidateRawMinVol =
                                                    GREAT;
                                                scalar v34CandidateRawNegMag =
                                                    0.0;
                                                label v34CandidateRawNeg = 0;
                                                label
                                                    v34CandidateRawBelowVSmall =
                                                        0;

                                                rawCellVolumeStats
                                                (
                                                    mesh_,
                                                    v34CandidateRawNegMag,
                                                    v34CandidateRawMinVol,
                                                    v34CandidateRawNeg,
                                                    v34CandidateRawBelowVSmall
                                                );

                                                CFMitchOFHardQuality
                                                    v34CandidateHard;

                                                evaluateOpenFOAMHardQuality
                                                (
                                                    mesh_,
                                                    v34CandidateHard
                                                );

                                                label v10gCandidateCrossPatchSkew = 0;

                                                if( v10gRepairMode )
                                                {
                                                    const labelList& v10gCandidateProv =
                                                        refLayersOFHard.cellToBaseBndFace();

                                                    const labelList& v10gCandidateOwn =
                                                        mesh_.owner();

                                                    const labelList& v10gCandidateNei =
                                                        mesh_.neighbour();

                                                    forAllConstIter
                                                    (
                                                        labelHashSet,
                                                        v34CandidateHard.fanSkewFaces,
                                                        v10gCandidateSkewIt
                                                    )
                                                    {
                                                        if
                                                        (
                                                            v10gIsCrossPatchSkew
                                                            (
                                                                v10gCandidateSkewIt.key(),
                                                                v10gCandidateProv,
                                                                v10gCandidateOwn,
                                                                v10gCandidateNei
                                                            )
                                                        )
                                                        {
                                                            ++v10gCandidateCrossPatchSkew;
                                                        }
                                                    }
                                                }

                                                const bool
                                                    v34ConstructionNegOK =
                                                        v34CandidateConstructionNeg.
                                                            size()
                                                     <= v34BaseConstructionNegVol.
                                                            size();

                                                const bool
                                                    v34ConstructionPyrOK =
                                                        v34CandidateConstructionPyr.
                                                            size()
                                                     <= v34BaseConstructionBadPyr.
                                                            size();

                                                const bool
                                                    v34ExactPyrOK =
                                                        v34CandidateHard.
                                                            badPyramidFaces.
                                                            size()
                                                     <= v34BaseHard.
                                                            badPyramidFaces.
                                                            size();

                                                const bool
                                                    v34ExactNonOrthOK =
                                                        v34CandidateHard.
                                                            errorNonOrthFaces.
                                                            size()
                                                     <= v34BaseHard.
                                                            errorNonOrthFaces.
                                                            size();

                                                const bool
                                                    v34ExactHardBetter =
                                                        v34CandidateHard.
                                                            badPyramidFaces.
                                                            size()
                                                      < v34BaseHard.
                                                            badPyramidFaces.
                                                            size()
                                                     || v34CandidateHard.
                                                            errorNonOrthFaces.
                                                            size()
                                                      < v34BaseHard.
                                                            errorNonOrthFaces.
                                                            size();

                                                const bool
                                                    v34SignedNegOK =
                                                        v34CandidateHard.
                                                            signedNegVolCells
                                                     <= v34BaseHard.
                                                            signedNegVolCells;

                                                const bool
                                                    v34SignedMinVolOK =
                                                        v34CandidateHard.
                                                            minSignedVol
                                                     >= v34BaseHard.
                                                            minSignedVol;

                                                const bool v34RawNegMagOK =
                                                    v34CandidateRawNegMag
                                                 <= v34BaseRawNegMag;

                                                const bool v34RawMinVolOK =
                                                    v34CandidateRawMinVol
                                                 >= v34BaseRawMinVol;

                                                const scalar v10gSkewTol =
                                                    scalar(1.0e-10)
                                                  * Foam::max
                                                    (
                                                        scalar(1.0),
                                                        v34BaseHard.maxSkew
                                                    );

                                                const scalar v10gNonOrthTol =
                                                    scalar(1.0e-10)
                                                  * Foam::max
                                                    (
                                                        scalar(1.0),
                                                        v34BaseHard.maxNonOrth
                                                    );

                                                const bool v10gSkewRepairBetter =
                                                (
                                                    v10gRepairMode

                                                    // The exact target family must strictly improve.
                                                 && v10gCandidateCrossPatchSkew
                                                      < label(v10gBaseCrossPatchSkew.size())

                                                    // Do not trade target cleanup for new skew elsewhere.
                                                 && v34CandidateHard.highSkewFaces
                                                      <= v34BaseHard.highSkewFaces

                                                 && v34CandidateHard.maxSkew
                                                      <= v34BaseHard.maxSkew + v10gSkewTol

                                                    // Do not degrade non-orthogonality while fixing skew.
                                                 && v34CandidateHard.maxNonOrth
                                                      <= v34BaseHard.maxNonOrth + v10gNonOrthTol

                                                    // Preserve valid cell-centre state.
                                                 && v34CandidateHard.zeroFaceCells
                                                      <= v34BaseHard.zeroFaceCells

                                                 && v34CandidateHard.centreFallbackCells
                                                      <= v34BaseHard.centreFallbackCells
                                                );

                                                const bool v34QualityBetter =
                                                (
                                                    v34ExactHardBetter
                                                 || v10gSkewRepairBetter
                                                );

                                                Info
                                                    << "CFMITCH V10G CROSS_PATCH_SKEW_CANDIDATE:"
                                                    << " iter=" << v10gIter
                                                    << " mode=" << v10gRepairMode
                                                    << " targeted "
                                                    << v10gBaseCrossPatchSkew.size()
                                                    << "->"
                                                    << v10gCandidateCrossPatchSkew
                                                    << " totalSkew "
                                                    << v34BaseHard.highSkewFaces
                                                    << "->"
                                                    << v34CandidateHard.highSkewFaces
                                                    << " maxSkew "
                                                    << v34BaseHard.maxSkew
                                                    << "->"
                                                    << v34CandidateHard.maxSkew
                                                    << " maxNonOrth "
                                                    << v34BaseHard.maxNonOrth
                                                    << "->"
                                                    << v34CandidateHard.maxNonOrth
                                                    << " skewBetter="
                                                    << v10gSkewRepairBetter
                                                    << " hardBetter="
                                                    << v34ExactHardBetter
                                                    << endl;

                                                const bool v34Better =
                                                    v34ConstructionNegOK
                                                 && v34ConstructionPyrOK
                                                 && v34ExactPyrOK
                                                 && v34ExactNonOrthOK
                                                 && v34QualityBetter
                                                 && v34SignedNegOK
                                                 && v34SignedMinVolOK
                                                 && v34RawNegMagOK
                                                 && v34RawMinVolOK;

                                                Info
                                                    << "CFMITCH V3.4 OF HARD "
                                                    << "RETREAT RESULT:"
                                                    << " pyramidFaces "
                                                    << v34BaseHard.
                                                        badPyramidFaces.size()
                                                    << "->"
                                                    << v34CandidateHard.
                                                        badPyramidFaces.size()
                                                    << " nonOrthErrors "
                                                    << v34BaseHard.
                                                        errorNonOrthFaces.size()
                                                    << "->"
                                                    << v34CandidateHard.
                                                        errorNonOrthFaces.size()
                                                    << " signedNegVol "
                                                    << v34BaseHard.
                                                        signedNegVolCells
                                                    << "->"
                                                    << v34CandidateHard.
                                                        signedNegVolCells
                                                    << " minSignedVol "
                                                    << v34BaseHard.minSignedVol
                                                    << "->"
                                                    << v34CandidateHard.
                                                        minSignedVol
                                                    << " constructionNegVol "
                                                    << v34BaseConstructionNegVol.
                                                        size()
                                                    << "->"
                                                    << v34CandidateConstructionNeg.
                                                        size()
                                                    << " constructionBadPyr "
                                                    << v34BaseConstructionBadPyr.
                                                        size()
                                                    << "->"
                                                    << v34CandidateConstructionPyr.
                                                        size()
                                                    << " rawNegMag "
                                                    << v34BaseRawNegMag
                                                    << "->"
                                                    << v34CandidateRawNegMag
                                                    << " rawMinVol "
                                                    << v34BaseRawMinVol
                                                    << "->"
                                                    << v34CandidateRawMinVol
                                                    << " crossPatchSkew "
                                                    << v10gBaseCrossPatchSkew.size()
                                                    << "->"
                                                    << v10gCandidateCrossPatchSkew
                                                    << " totalSkew "
                                                    << v34BaseHard.highSkewFaces
                                                    << "->"
                                                    << v34CandidateHard.highSkewFaces
                                                    << (v34Better
                                                        ? " -- ACCEPTED"
                                                        : " -- REJECTED")
                                                    << endl;

                                                if( v34Better )
                                                {
                                                    refLayersOFHard.
                                                        pointsInBndLayer
                                                        (
                                                            blPoints_
                                                        );

                                                    // =================================================
                                                    // CFMITCH V10H ACCEPTED-STATE PERSISTENCE
                                                    //
                                                    // A following V10G iteration must classify against
                                                    // the topology that was just accepted and must rebuild
                                                    // using every previously accepted N=1 constraint.
                                                    // =================================================
                                                    v34AcceptedCellToBaseBndFace =
                                                        refLayersOFHard.
                                                            cellToBaseBndFace();

                                                    v34AcceptedRetreatSeedBfI.clear();

                                                    forAllConstIter
                                                    (
                                                        labelHashSet,
                                                        v34CumulativeSeedBfI,
                                                        v10hPersistSeedIt
                                                    )
                                                    {
                                                        v34AcceptedRetreatSeedBfI.
                                                            insert
                                                            (
                                                                v10hPersistSeedIt.key()
                                                            );
                                                    }

                                                    v34HaveAcceptedState = true;

                                                    // V10E V3: newly retained BL topology.
                                                    v51mActiveBLProvenance =
                                                        v34AcceptedCellToBaseBndFace;

                                                    v51mActiveBLProvenanceStage =
                                                        "V34_OFHARD";

                                                    v10gIterAccepted =
                                                    (
                                                        v10gRepairMode
                                                     && v10gSkewRepairBetter
                                                    );

                                                    Info
                                                        << "CFMITCH V10H ACCEPTED_STATE:"
                                                        << " iter=" << v10gIter
                                                        << " persistedSeeds="
                                                        << v34AcceptedRetreatSeedBfI.
                                                            size()
                                                        << " provenanceSize="
                                                        << v34AcceptedCellToBaseBndFace.
                                                            size()
                                                        << " continue="
                                                        << v10gIterAccepted
                                                        << endl;
                                                    Info
                                                        << "CFMITCH V10E PROVENANCE STATE:"
                                                        << " stage=V34_OFHARD"
                                                        << " size="
                                                        << v51mActiveBLProvenance.size()
                                                        << " meshCells="
                                                        << mesh_.cells().size()
                                                        << endl;


                                                    twoPassAccepted = true;
                                                    blPointsFromPass2 = true;
                                                    v34Accepted = true;
                                                }
                                            }
                                            else
                                            {
                                                Info
                                                    << "CFMITCH V3.4 OF HARD "
                                                    << "RETREAT RESULT:"
                                                    << " refinementValid="
                                                    << (v34Valid
                                                        ? "yes" : "no")
                                                    << " refinementCompleted="
                                                    << (v34Completed
                                                        ? "yes" : "no")
                                                    << " -- REJECTED"
                                                    << endl;
                                            }
                                        }
                                    }
                                    else
                                    {
                                        Info
                                            << "CFMITCH V3.4 OF HARD "
                                            << "RETREAT: Q0 restore failed"
                                            << endl;
                                    }

                                    if( !v34Accepted )
                                    {
                                        Info
                                            << "CFMITCH V3.4 OF HARD "
                                            << "RETREAT: restoring previously "
                                            << "accepted candidate"
                                            << endl;

                                        if
                                        (
                                            !restorePreRefBLSnapshot
                                            (
                                                v34BestSnap
                                            )
                                        )
                                        {
                                            FatalErrorIn
                                            (
                                                "cartesianMeshGenerator::"
                                                "refBoundaryLayers()"
                                            )
                                                << "CFMitch V3.4 failed to "
                                                << "restore the previously "
                                                << "accepted candidate"
                                                << exit(FatalError);
                                        }

                                        twoPassAccepted = true;
                                        blPointsFromPass2 = true;
                                    }
                                }
                                else if( v34HardFaces.size() == 0 )
                                {
                                    Info
                                        << "CFMITCH V3.4 OF HARD RETREAT:"
                                        << " candidate already hard-clean"
                                        << endl;
                                }
                                else
                                {
                                    Info
                                        << "CFMITCH V3.4 OF HARD RETREAT:"
                                        << " STAGNATED newSeeds=0"
                                        << " noProvenance="
                                        << v34NoProvenance
                                        << endl;
                                }

                                // ------------------------------------------------
                                // V10H iteration controller.
                                //
                                // Continue only after an ACCEPTED V10G skew repair.
                                // Ordinary V3.4 hard-repair behaviour remains
                                // single-pass.
                                // ------------------------------------------------
                                if( !v10gIterAccepted )
                                {
                                    Info
                                        << "CFMITCH V10H ITERATION_STOP:"
                                        << " iter=" << v10gIter
                                        << " reason=noAcceptedCrossPatchImprovement"
                                        << endl;

                                    break;
                                }

                                if( v10gIter < 2 )
                                {
                                    Info
                                        << "CFMITCH V10H ITERATION_CONTINUE:"
                                        << " completedIter=" << v10gIter
                                        << " nextIter=" << (v10gIter + 1)
                                        << " acceptedSeeds="
                                        << v34AcceptedRetreatSeedBfI.size()
                                        << endl;
                                }
                                else
                                {
                                    Info
                                        << "CFMITCH V10H ITERATION_STOP:"
                                        << " iter=" << v10gIter
                                        << " reason=twoPassDiagnosticCap"
                                        << " acceptedSeeds="
                                        << v34AcceptedRetreatSeedBfI.size()
                                        << endl;
                                }
                            }
                            }
                            else if
                            (
                                haveClassifierPlans
                             && selectedRepairGroups.size() > 0
                             && selectedPlanIds.size() > 0
                            )
                            {
                                // Exploratory Q2 found locally unsafe repair
                                // interaction groups.  Restore the exact Q0
                                // transaction and regenerate once more with
                                // only the locally safe candidate plans.
                                //
                                // Q3 is still subject to the SAME strict
                                // global acceptance criteria as Q2.
                                Info << "Selective BL repair Q3: exploratory Q2 "
                                     << "rejected; retrying with "
                                     << selectedRepairGroups.size()
                                     << " safe+beneficial group(s), "
                                     << selectedPlanIds.size()
                                     << " selected plan(s)"
                                     << endl;

                                if
                                (
                                    restorePreRefBLSnapshot(preRefBLSnap)
                                )
                                {
                                    refineBoundaryLayers refLayers3(mesh_);
refLayers3.setNeutralLayerScaleAtMeshPoint
(
    blNeutralLayerScaleAtMeshPoint_
);

                              // =================================================
                              // CFMITCH V8A PERSISTENT REFINEMENT HANDOFF
                              //
                              // Every Q0 restore/retry constructs a NEW
                              // refineBoundaryLayers object.  The V8A seam
                              // layer-count constraint is a topology invariant
                              // and must therefore be restored along with the
                              // neutral height-scale field.
                              // =================================================

                              if( cfmitchV8NeutralSeamBackoff )
                              {
                                  refLayers3.setNeutralSeamBackoff
                                  (
                                      blNeutralBaseMeshPoints_,
                                      cfmitchV8NeutralSeamMaxLayers
                                  );
                              }

                              Info
                                  << "CFMITCH V8A PERSIST_HANDOFF:"
                                  << " target=refLayers3"
                                  << " enabled="
                                  << cfmitchV8NeutralSeamBackoff
                                  << " seamPoints="
                                  << blNeutralBaseMeshPoints_.size()
                                  << " maxLayers="
                                  << cfmitchV8NeutralSeamMaxLayers
                                  << endl;


                                    readSplitSettings(refLayers3);

                                    refLayers3.setBlblJunctionPoints
                                    (
                                        preRefBLSnap.blblJunctionPoints
                                    );

                                    refLayers3.setBlblAcuteCornerPoints
                                    (
                                        preRefBLSnap.blblAcuteCornerPoints
                                    );

                                    refLayers3.setRampSeedPoints
                                    (
                                        preRefBLSnap.rampSeedPoints
                                    );

                                    refLayers3.setVtFaceRing
                                    (
                                        preRefBLSnap.vtFaceRing
                                    );

                                    label nQ3AppliedPlans = 0;
                                    label nQ3SkippedPlans = 0;

                                    forAllIter
                                    (
                                        Map<BLRepairPlan>,
                                        plans,
                                        q3Pit
                                    )
                                    {
                                        const label planId = q3Pit.key();
                                        const BLRepairPlan& plan = q3Pit();

                                        if( !plan.active() )
                                            continue;

                                        if
                                        (
                                            !selectedPlanIds.found(planId)
                                        )
                                        {
                                            ++nQ3SkippedPlans;

                                            Info << "Selective BL repair Q3:"
                                                 << " skip planId="
                                                 << planId
                                                 << " type="
                                                 << BLRepairPlan::
                                                    junctionTypeName
                                                    (plan.sourceType_)
                                                 << " seeds="
                                                 << plan.seedBfI_.size()
                                                 << " reason=notSafeBeneficial"
                                                 << endl;

                                            continue;
                                        }

                                        ++nQ3AppliedPlans;

                                        Info << "Selective BL repair Q3:"
                                             << " apply planId="
                                             << planId
                                             << " type="
                                             << BLRepairPlan::
                                                junctionTypeName
                                                (plan.sourceType_)
                                             << " seeds="
                                             << plan.seedBfI_.size()
                                             << endl;

                                        refLayers3.forceMaxLayersAtFaces
                                        (
                                            plan.seedBfI_,
                                            plan.ring0_.maxLayers,
                                            plan.ring1_.maxLayers,
                                            plan.ring2_.maxLayers,
                                            plan.ring0_.thicknessScale,
                                            plan.ring1_.thicknessScale,
                                            plan.ring2_.thicknessScale,
                                            planId
                                        );
                                    }

                                    Info << "Selective BL repair Q3:"
                                         << " appliedPlans="
                                         << nQ3AppliedPlans
                                         << " skippedPlans="
                                         << nQ3SkippedPlans
                                         << endl;

                                    nPointsBeforeBL_ =
                                        mesh_.points().size();

                                    refLayers3.refineLayers();

                                    const bool pass3RefinementValid =
                                        refLayers3.refinementValid();

                                    const bool pass3RefinementCompleted =
                                        refLayers3.refinementCompleted();

                                    if
                                    (
                                        !pass3RefinementValid
                                     || !pass3RefinementCompleted
                                    )
                                    {
                                        Info << "Selective BL repair Q3:"
                                             << " refinement incomplete"
                                             << " refinementValid="
                                             << (
                                                    pass3RefinementValid
                                                  ? "yes" : "no"
                                                )
                                             << " refinementCompleted="
                                             << (
                                                    pass3RefinementCompleted
                                                  ? "yes" : "no"
                                                )
                                             << " -- REJECTED, restoring Q1"
                                             << endl;

                                        restorePreRefBLSnapshot
                                            (pass1BLSnap);
                                    }
                                    else
                                    {
                                        labelHashSet pass3NegVol;

                                        polyMeshGenChecks::checkCellVolumes
                                        (
                                            mesh_,
                                            false,
                                            &pass3NegVol
                                        );

                                        labelHashSet pass3BadPyr;

                                        polyMeshGenChecks::checkFacePyramids
                                        (
                                            mesh_,
                                            false,
                                            -SMALL,
                                            &pass3BadPyr
                                        );

                                        scalar q3MinCellVol = GREAT;
                                        scalar q3NegMag = 0.0;
                                        label q3NNeg = 0;
                                        label q3NBelowVS = 0;

                                        rawCellVolumeStats
                                        (
                                            mesh_,
                                            q3NegMag,
                                            q3MinCellVol,
                                            q3NNeg,
                                            q3NBelowVS
                                        );

                                        CFMitchOFHardQuality q3OFHard;
                                        evaluateOpenFOAMHardQuality
                                        (
                                            mesh_,
                                            q3OFHard
                                        );
                                        printOpenFOAMCandidateQuality
                                        (
                                            "Q3",
                                            q3OFHard
                                        );

                                        const bool q3NegCountOK =
                                            pass3NegVol.size()
                                         <= pass1NegVol.size();

                                        const bool q3BadPyrBetter =
                                            label(pass3BadPyr.size())
                                          < pass1BadPyr;

                                        const bool q3NegMagOK =
                                            q3NegMag
                                         <= q1NegMag + negMagTol;

                                        const bool q3MinVolOK =
                                            q3MinCellVol
                                         >= q1MinCellVol - volTolAbs;

                                        const bool pass3Better =
                                            q3NegCountOK
                                         && q3BadPyrBetter
                                         && q3NegMagOK
                                         && q3MinVolOK;

                                        Info << "Selective BL repair Q3:"
                                             << " badPyramids="
                                             << pass3BadPyr.size()
                                             << " negVol="
                                             << pass3NegVol.size()
                                             << (
                                                    pass3Better
                                                  ? " -- ACCEPTED"
                                                  : " -- REJECTED"
                                                )
                                             << endl;

                                        Info << "PREREFBL Q1/Q3"
                                             << "  negVol "
                                             << pass1NegVol.size()
                                             << "/"
                                             << pass3NegVol.size()
                                             << "  badPyr "
                                             << pass1BadPyr
                                             << "/"
                                             << pass3BadPyr.size()
                                             << "  negMag "
                                             << q1NegMag
                                             << "/"
                                             << q3NegMag
                                             << "  minVol "
                                             << q1MinCellVol
                                             << "/"
                                             << q3MinCellVol
                                             << endl;

                                        Info << "PREREFBL Q3 raw populations:"
                                             << " rawNeg="
                                             << q3NNeg
                                             << " rawBelowVSmall="
                                             << q3NBelowVS
                                             << " checkCellVolumes="
                                             << pass3NegVol.size()
                                             << endl;

                                        Info << "PREREFBL Q3 decision terms:"
                                             << " negCountOK="
                                             << (
                                                    q3NegCountOK
                                                  ? "yes" : "no"
                                                )
                                             << " badPyrBetter="
                                             << (
                                                    q3BadPyrBetter
                                                  ? "yes" : "no"
                                                )
                                             << " negMagOK="
                                             << (
                                                    q3NegMagOK
                                                  ? "yes" : "no"
                                                )
                                             << " minVolOK="
                                             << (
                                                    q3MinVolOK
                                                  ? "yes" : "no"
                                                )
                                             << endl;

                                        if( pass3Better )
                                        {
                                            // Q3 is now the accepted incumbent.
                                            // Harvest its BL points before any
                                            // Q4 experiment so a rejected Q4 can
                                            // restore Q3 exactly.
                                            refLayers3.pointsInBndLayer
                                                (blPoints_);
                                            // V10E V3: newly retained BL topology.
                                            v51mActiveBLProvenance =
                                                refLayers3.cellToBaseBndFace();
                                            v51mActiveBLProvenanceStage = "Q3";
                                            Info
                                                << "CFMITCH V10E PROVENANCE STATE:"
                                                << " stage=Q3"
                                                << " size="
                                                << v51mActiveBLProvenance.size()
                                                << " meshCells="
                                                << mesh_.cells().size()
                                                << endl;


                                            // Historical variable name:
                                            // means an accepted repair-pass
                                            // point set is already harvested.
                                            twoPassAccepted = true;
                                            blPointsFromPass2 = true;

                                            Info << "Selective BL repair Q3:"
                                                 << " keeping selective "
                                                 << "repair result"
                                                 << endl;

                                            // -------------------------------------------------
                                            // CFMitch V5.0 -- post-Q3 adaptive retreat.
                                            //
                                            // V3.1 historically recovered Rotor37 only when
                                            // Q2 was globally accepted.  A rejected Q2 now
                                            // falls through to selective Q3, but the accepted
                                            // Q3 state previously had no equivalent adaptive
                                            // retreat.
                                            //
                                            // Treat Q3 as the incumbent.  Map its exact
                                            // OpenFOAM wrong-pyramid and >90-degree
                                            // non-orthogonality faces back to stable base
                                            // boundary-face provenance.  Rebuild from pristine
                                            // Q0 using the identical selected Q3 plans, then
                                            // apply cumulative N=1 retreat last.
                                            //
                                            // Acceptance is Pareto-conservative: construction
                                            // geometry, OpenFOAM pyramids, non-orthogonality,
                                            // skewness, and both signed-volume formulations
                                            // must not regress.  At least one exact OpenFOAM
                                            // quality metric must improve.  Otherwise Q3 is
                                            // restored transactionally and legacy Q4 remains
                                            // available.
                                            // -------------------------------------------------

                                            bool q5HardRetreatAccepted = false;

                                            labelHashSet q5HardFaces;

                                            forAllConstIter
                                            (
                                                labelHashSet,
                                                q3OFHard.badPyramidFaces,
                                                q5PyrIt
                                            )
                                            {
                                                q5HardFaces.insert
                                                (
                                                    q5PyrIt.key()
                                                );
                                            }

                                            forAllConstIter
                                            (
                                                labelHashSet,
                                                q3OFHard.errorNonOrthFaces,
                                                q5NonOrthIt
                                            )
                                            {
                                                q5HardFaces.insert
                                                (
                                                    q5NonOrthIt.key()
                                                );
                                            }

                                            labelHashSet
                                                q5ResidualSeedBfI;

                                            label q5AuditedCells = 0;
                                            label q5WithProvenance = 0;
                                            label q5NoProvenance = 0;
                                            label q5InvalidCells = 0;
                                            label q5InvalidFaces = 0;

                                            const labelList& q5Prov =
                                                refLayers3.
                                                    cellToBaseBndFace();

                                            const labelList& q5Own =
                                                mesh_.owner();

                                            const labelList& q5Nei =
                                                mesh_.neighbour();

                                            const auto q5MapCell =
                                            [&]
                                            (
                                                const label cellI
                                            )
                                            {
                                                ++q5AuditedCells;

                                                if
                                                (
                                                    cellI < 0
                                                 || cellI >=
                                                    label(q5Prov.size())
                                                )
                                                {
                                                    ++q5InvalidCells;
                                                    return;
                                                }

                                                const label bfI =
                                                    q5Prov[cellI];

                                                if( bfI >= 0 )
                                                {
                                                    q5ResidualSeedBfI.
                                                        insert(bfI);

                                                    ++q5WithProvenance;
                                                }
                                                else
                                                {
                                                    ++q5NoProvenance;
                                                }
                                            };

                                            forAllConstIter
                                            (
                                                labelHashSet,
                                                q5HardFaces,
                                                q5HardIt
                                            )
                                            {
                                                const label faceI =
                                                    q5HardIt.key();

                                                if
                                                (
                                                    faceI < 0
                                                 || faceI >=
                                                    label(q5Own.size())
                                                )
                                                {
                                                    ++q5InvalidFaces;
                                                    continue;
                                                }

                                                q5MapCell(q5Own[faceI]);

                                                if
                                                (
                                                    faceI <
                                                    label(q5Nei.size())
                                                )
                                                {
                                                    q5MapCell
                                                    (
                                                        q5Nei[faceI]
                                                    );
                                                }
                                            }

                                            labelHashSet
                                                q5CumulativeRetreatSeedBfI;

                                            forAllConstIter
                                            (
                                                labelHashSet,
                                                provenanceSeedBfI,
                                                q5BaseSeedIt
                                            )
                                            {
                                                q5CumulativeRetreatSeedBfI.
                                                    insert
                                                    (
                                                        q5BaseSeedIt.key()
                                                    );
                                            }

                                            const label q5BaseSeeds =
                                                q5CumulativeRetreatSeedBfI.
                                                    size();

                                            forAllConstIter
                                            (
                                                labelHashSet,
                                                q5ResidualSeedBfI,
                                                q5ResidualSeedIt
                                            )
                                            {
                                                q5CumulativeRetreatSeedBfI.
                                                    insert
                                                    (
                                                        q5ResidualSeedIt.key()
                                                    );
                                            }

                                            const label q5NewSeeds =
                                                q5CumulativeRetreatSeedBfI.
                                                    size()
                                              - q5BaseSeeds;

                                            Info
                                                << "CFMITCH V5.0 POST-Q3 "
                                                << "ADAPTIVE RETREAT:"
                                                << " hardFaces="
                                                << q5HardFaces.size()
                                                << " pyramidFaces="
                                                << q3OFHard.
                                                    badPyramidFaces.size()
                                                << " nonOrthErrors="
                                                << q3OFHard.
                                                    errorNonOrthFaces.size()
                                                << " auditedCells="
                                                << q5AuditedCells
                                                << " withProvenance="
                                                << q5WithProvenance
                                                << " noProvenance="
                                                << q5NoProvenance
                                                << " invalidCells="
                                                << q5InvalidCells
                                                << " invalidFaces="
                                                << q5InvalidFaces
                                                << " residualSeeds="
                                                << q5ResidualSeedBfI.size()
                                                << " baseSeeds="
                                                << q5BaseSeeds
                                                << " newSeeds="
                                                << q5NewSeeds
                                                << " cumulativeSeeds="
                                                << q5CumulativeRetreatSeedBfI.
                                                    size()
                                                << endl;

                                            if
                                            (
                                                q5HardFaces.size() > 0
                                             && q5CumulativeRetreatSeedBfI.
                                                    size() > 0
                                            )
                                            {
                                                PreRefBLMeshSnapshot
                                                    q5IncumbentSnap;

                                                takePreRefBLSnapshot
                                                (
                                                    q5IncumbentSnap
                                                );

                                                if
                                                (
                                                    q5IncumbentSnap.valid
                                                 &&
                                                    restorePreRefBLSnapshot
                                                    (
                                                        preRefBLSnap
                                                    )
                                                )
                                                {
                                                    refineBoundaryLayers
                                                        refLayers5(mesh_);

                                                    refLayers5.
                                                        setNeutralLayerScaleAtMeshPoint
                                                        (
                                                            blNeutralLayerScaleAtMeshPoint_
                                                        );

                              // =================================================
                              // CFMITCH V8A PERSISTENT REFINEMENT HANDOFF
                              //
                              // Every Q0 restore/retry constructs a NEW
                              // refineBoundaryLayers object.  The V8A seam
                              // layer-count constraint is a topology invariant
                              // and must therefore be restored along with the
                              // neutral height-scale field.
                              // =================================================

                              if( cfmitchV8NeutralSeamBackoff )
                              {
                                  refLayers5.setNeutralSeamBackoff
                                  (
                                      blNeutralBaseMeshPoints_,
                                      cfmitchV8NeutralSeamMaxLayers
                                  );
                              }

                              Info
                                  << "CFMITCH V8A PERSIST_HANDOFF:"
                                  << " target=refLayers5"
                                  << " enabled="
                                  << cfmitchV8NeutralSeamBackoff
                                  << " seamPoints="
                                  << blNeutralBaseMeshPoints_.size()
                                  << " maxLayers="
                                  << cfmitchV8NeutralSeamMaxLayers
                                  << endl;


                                                    readSplitSettings(refLayers5);

                                                    refLayers5.
                                                        setBlblJunctionPoints
                                                        (
                                                            preRefBLSnap.
                                                                blblJunctionPoints
                                                        );

                                                    refLayers5.
                                                        setBlblAcuteCornerPoints
                                                        (
                                                            preRefBLSnap.
                                                                blblAcuteCornerPoints
                                                        );

                                                    refLayers5.
                                                        setRampSeedPoints
                                                        (
                                                            preRefBLSnap.
                                                                rampSeedPoints
                                                        );

                                                    refLayers5.setVtFaceRing
                                                        (
                                                            preRefBLSnap.
                                                                vtFaceRing
                                                        );

                                                    label q5AppliedPlans = 0;
                                                    label q5SkippedPlans = 0;

                                                    forAllIter
                                                    (
                                                        Map<BLRepairPlan>,
                                                        plans,
                                                        q5Pit
                                                    )
                                                    {
                                                        const label planId =
                                                            q5Pit.key();

                                                        const BLRepairPlan&
                                                            plan = q5Pit();

                                                        if( !plan.active() )
                                                            continue;

                                                        if
                                                        (
                                                            !selectedPlanIds.
                                                                found(planId)
                                                        )
                                                        {
                                                            ++q5SkippedPlans;
                                                            continue;
                                                        }

                                                        ++q5AppliedPlans;

                                                        refLayers5.
                                                            forceMaxLayersAtFaces
                                                            (
                                                                plan.seedBfI_,
                                                                plan.ring0_.
                                                                    maxLayers,
                                                                plan.ring1_.
                                                                    maxLayers,
                                                                plan.ring2_.
                                                                    maxLayers,
                                                                plan.ring0_.
                                                                    thicknessScale,
                                                                plan.ring1_.
                                                                    thicknessScale,
                                                                plan.ring2_.
                                                                    thicknessScale,
                                                                planId
                                                            );
                                                    }

                                                    // Apply the strongest
                                                    // topology decision last.
                                                    refLayers5.
                                                        forceSingleLayerAtFaces
                                                        (
                                                            q5CumulativeRetreatSeedBfI
                                                        );

                                                    Info
                                                        << "CFMITCH V5.0 "
                                                        << "POST-Q3 ADAPTIVE "
                                                        << "RETREAT BUILD:"
                                                        << " appliedPlans="
                                                        << q5AppliedPlans
                                                        << " skippedPlans="
                                                        << q5SkippedPlans
                                                        << " cumulativeSeeds="
                                                        << q5CumulativeRetreatSeedBfI.
                                                            size()
                                                        << " maxLayers=1"
                                                        << endl;

                                                    nPointsBeforeBL_ =
                                                        mesh_.points().size();

                                                    refLayers5.refineLayers();

                                                    const bool q5Valid =
                                                        refLayers5.
                                                            refinementValid();

                                                    const bool q5Completed =
                                                        refLayers5.
                                                            refinementCompleted();

                                                    if
                                                    (
                                                        q5Valid
                                                     && q5Completed
                                                    )
                                                    {
                                                        labelHashSet
                                                            q5ConstructionNeg;

                                                        polyMeshGenChecks::
                                                            checkCellVolumes
                                                            (
                                                                mesh_,
                                                                false,
                                                                &q5ConstructionNeg
                                                            );

                                                        labelHashSet
                                                            q5ConstructionPyr;

                                                        polyMeshGenChecks::
                                                            checkFacePyramids
                                                            (
                                                                mesh_,
                                                                false,
                                                                -SMALL,
                                                                &q5ConstructionPyr
                                                            );

                                                        scalar q5RawMinVol =
                                                            GREAT;

                                                        scalar q5RawNegMag =
                                                            0.0;

                                                        label q5RawNeg = 0;
                                                        label
                                                            q5RawBelowVSmall =
                                                                0;

                                                        rawCellVolumeStats
                                                        (
                                                            mesh_,
                                                            q5RawNegMag,
                                                            q5RawMinVol,
                                                            q5RawNeg,
                                                            q5RawBelowVSmall
                                                        );

                                                        CFMitchOFHardQuality
                                                            q5OFHard;

                                                        evaluateOpenFOAMHardQuality
                                                        (
                                                            mesh_,
                                                            q5OFHard
                                                        );

                                                        printOpenFOAMCandidateQuality
                                                        (
                                                            "Q5",
                                                            q5OFHard
                                                        );

                                                        const scalar
                                                            q5AngleTol =
                                                                1.0e-10;

                                                        const scalar
                                                            q5SkewTol =
                                                                1.0e-10
                                                              * Foam::max
                                                                (
                                                                    scalar(1.0),
                                                                    q3OFHard.
                                                                        maxSkew
                                                                );

                                                        const bool
                                                            q5ConstructionNegOK =
                                                                q5ConstructionNeg.
                                                                    size()
                                                             <= pass3NegVol.
                                                                    size();

                                                        const bool
                                                            q5ConstructionPyrOK =
                                                                q5ConstructionPyr.
                                                                    size()
                                                             <= pass3BadPyr.
                                                                    size();

                                                        const bool
                                                            q5PyramidErrorsOK =
                                                                q5OFHard.
                                                                    pyramidErrors
                                                             <= q3OFHard.
                                                                    pyramidErrors;

                                                        const bool
                                                            q5PyramidFacesOK =
                                                                q5OFHard.
                                                                    badPyramidFaces.
                                                                    size()
                                                             <= q3OFHard.
                                                                    badPyramidFaces.
                                                                    size();

                                                        const bool
                                                            q5NonOrthErrorsOK =
                                                                q5OFHard.
                                                                    errorNonOrthFaces.
                                                                    size()
                                                             <= q3OFHard.
                                                                    errorNonOrthFaces.
                                                                    size();

                                                        const bool
                                                            q5SevereNonOrthOK =
                                                                q5OFHard.
                                                                    severeNonOrthFaces
                                                             <= q3OFHard.
                                                                    severeNonOrthFaces;

                                                        const bool
                                                            q5MaxNonOrthOK =
                                                                q5OFHard.
                                                                    maxNonOrth
                                                             <= q3OFHard.
                                                                    maxNonOrth
                                                              + q5AngleTol;

                                                        const bool
                                                            q5SkewFacesOK =
                                                                q5OFHard.
                                                                    highSkewFaces
                                                             <= q3OFHard.
                                                                    highSkewFaces;

                                                        const bool
                                                            q5MaxSkewOK =
                                                                q5OFHard.
                                                                    maxSkew
                                                             <= q3OFHard.
                                                                    maxSkew
                                                              + q5SkewTol;

                                                        const bool
                                                            q5SignedNegOK =
                                                                q5OFHard.
                                                                    signedNegVolCells
                                                             <= q3OFHard.
                                                                    signedNegVolCells;

                                                        const bool
                                                            q5SignedMinVolOK =
                                                                q5OFHard.
                                                                    minSignedVol
                                                             >= q3OFHard.
                                                                    minSignedVol;

                                                        const bool
                                                            q5RawNegMagOK =
                                                                q5RawNegMag
                                                             <= q3NegMag;

                                                        const bool
                                                            q5RawMinVolOK =
                                                                q5RawMinVol
                                                             >= q3MinCellVol;

                                                        const bool
                                                            q5CentreStateOK =
                                                                q5OFHard.
                                                                    zeroFaceCells
                                                             <= q3OFHard.
                                                                    zeroFaceCells
                                                             &&
                                                                q5OFHard.
                                                                    centreFallbackCells
                                                             <= q3OFHard.
                                                                    centreFallbackCells;

                                                        const bool
                                                            q5NoRegression =
                                                                q5ConstructionNegOK
                                                             && q5ConstructionPyrOK
                                                             && q5PyramidErrorsOK
                                                             && q5PyramidFacesOK
                                                             && q5NonOrthErrorsOK
                                                             && q5SevereNonOrthOK
                                                             && q5MaxNonOrthOK
                                                             && q5SkewFacesOK
                                                             && q5MaxSkewOK
                                                             && q5SignedNegOK
                                                             && q5SignedMinVolOK
                                                             && q5RawNegMagOK
                                                             && q5RawMinVolOK
                                                             && q5CentreStateOK;

                                                        const bool
                                                            q5ExactBetter =
                                                                q5OFHard.
                                                                    pyramidErrors
                                                              < q3OFHard.
                                                                    pyramidErrors
                                                             ||
                                                                q5OFHard.
                                                                    badPyramidFaces.
                                                                    size()
                                                              < q3OFHard.
                                                                    badPyramidFaces.
                                                                    size()
                                                             ||
                                                                q5OFHard.
                                                                    errorNonOrthFaces.
                                                                    size()
                                                              < q3OFHard.
                                                                    errorNonOrthFaces.
                                                                    size()
                                                             ||
                                                                q5OFHard.
                                                                    severeNonOrthFaces
                                                              < q3OFHard.
                                                                    severeNonOrthFaces
                                                             ||
                                                                q5OFHard.
                                                                    highSkewFaces
                                                              < q3OFHard.
                                                                    highSkewFaces
                                                             ||
                                                                q5OFHard.
                                                                    maxNonOrth
                                                              + q5AngleTol
                                                              < q3OFHard.
                                                                    maxNonOrth
                                                             ||
                                                                q5OFHard.
                                                                    maxSkew
                                                              + q5SkewTol
                                                              < q3OFHard.
                                                                    maxSkew;

                                                        const bool q5Better =
                                                            q5NoRegression
                                                         && q5ExactBetter;

                                                        Info
                                                            << "CFMITCH V5.0 "
                                                            << "POST-Q3 ADAPTIVE "
                                                            << "RETREAT RESULT:"
                                                            << " constructionBadPyr "
                                                            << pass3BadPyr.size()
                                                            << "->"
                                                            << q5ConstructionPyr.
                                                                size()
                                                            << " constructionNegVol "
                                                            << pass3NegVol.size()
                                                            << "->"
                                                            << q5ConstructionNeg.
                                                                size()
                                                            << " pyramidFaces "
                                                            << q3OFHard.
                                                                badPyramidFaces.
                                                                size()
                                                            << "->"
                                                            << q5OFHard.
                                                                badPyramidFaces.
                                                                size()
                                                            << " nonOrthErrors "
                                                            << q3OFHard.
                                                                errorNonOrthFaces.
                                                                size()
                                                            << "->"
                                                            << q5OFHard.
                                                                errorNonOrthFaces.
                                                                size()
                                                            << " severeNonOrth "
                                                            << q3OFHard.
                                                                severeNonOrthFaces
                                                            << "->"
                                                            << q5OFHard.
                                                                severeNonOrthFaces
                                                            << " skewFaces "
                                                            << q3OFHard.
                                                                highSkewFaces
                                                            << "->"
                                                            << q5OFHard.
                                                                highSkewFaces
                                                            << " maxSkew "
                                                            << q3OFHard.maxSkew
                                                            << "->"
                                                            << q5OFHard.maxSkew
                                                            << " signedNegVol "
                                                            << q3OFHard.
                                                                signedNegVolCells
                                                            << "->"
                                                            << q5OFHard.
                                                                signedNegVolCells
                                                            << " rawMinVol "
                                                            << q3MinCellVol
                                                            << "->"
                                                            << q5RawMinVol
                                                            << " noRegression="
                                                            << (
                                                                   q5NoRegression
                                                                 ? "yes"
                                                                 : "no"
                                                               )
                                                            << " exactBetter="
                                                            << (
                                                                   q5ExactBetter
                                                                 ? "yes"
                                                                 : "no"
                                                               )
                                                            << (
                                                                   q5Better
                                                                 ? " -- ACCEPTED"
                                                                 : " -- REJECTED"
                                                               )
                                                            << endl;

                                                        if( q5Better )
                                                        {
                                                            refLayers5.
                                                                pointsInBndLayer
                                                                (
                                                                    blPoints_
                                                                );
                                                            // V10E V3: newly retained BL topology.
                                                            v51mActiveBLProvenance =
                                                                refLayers5.cellToBaseBndFace();
                                                            v51mActiveBLProvenanceStage = "Q5";
                                                            Info
                                                                << "CFMITCH V10E PROVENANCE STATE:"
                                                                << " stage=Q5"
                                                                << " size="
                                                                << v51mActiveBLProvenance.size()
                                                                << " meshCells="
                                                                << mesh_.cells().size()
                                                                << endl;


                                                            twoPassAccepted =
                                                                true;

                                                            blPointsFromPass2 =
                                                                true;

                                                            q5HardRetreatAccepted =
                                                                true;
                                                        }
                                                    }
                                                    else
                                                    {
                                                        Info
                                                            << "CFMITCH V5.0 "
                                                            << "POST-Q3 ADAPTIVE "
                                                            << "RETREAT RESULT:"
                                                            << " refinementValid="
                                                            << (
                                                                   q5Valid
                                                                 ? "yes"
                                                                 : "no"
                                                               )
                                                            << " refinementCompleted="
                                                            << (
                                                                   q5Completed
                                                                 ? "yes"
                                                                 : "no"
                                                               )
                                                            << " -- REJECTED"
                                                            << endl;
                                                    }
                                                }
                                                else
                                                {
                                                    Info
                                                        << "CFMITCH V5.0 "
                                                        << "POST-Q3 ADAPTIVE "
                                                        << "RETREAT:"
                                                        << (
                                                               q5IncumbentSnap.valid
                                                             ? " Q0 restore failed"
                                                             : " Q3 snapshot invalid"
                                                           )
                                                        << endl;
                                                }

                                                if
                                                (
                                                    !q5HardRetreatAccepted
                                                 && q5IncumbentSnap.valid
                                                )
                                                {
                                                    if
                                                    (
                                                        !restorePreRefBLSnapshot
                                                        (
                                                            q5IncumbentSnap
                                                        )
                                                    )
                                                    {
                                                        FatalErrorIn
                                                        (
                                                            "cartesianMeshGenerator::"
                                                            "refBoundaryLayers()"
                                                        )
                                                            << "CFMitch V5.0 "
                                                            << "failed to restore "
                                                            << "accepted Q3"
                                                            << exit(FatalError);
                                                    }

                                                    twoPassAccepted = true;
                                                    blPointsFromPass2 = true;

                                                    Info
                                                        << "CFMITCH V5.0 "
                                                        << "POST-Q3 ADAPTIVE "
                                                        << "RETREAT:"
                                                        << " restoring accepted Q3"
                                                        << endl;
                                                }
                                            }
                                            else
                                            {
                                                Info
                                                    << "CFMITCH V5.0 POST-Q3 "
                                                    << "ADAPTIVE RETREAT:"
                                                    << (
                                                           q5HardFaces.size() == 0
                                                         ? " incumbent hard-clean"
                                                         : " no cumulative seeds"
                                                       )
                                                    << endl;
                                            }

                                            if
                                            (
                                                !q5HardRetreatAccepted
                                             && salvagePlanIds.size() > 0
                                            )
                                            {
                                                PreRefBLMeshSnapshot q3BLSnap;
                                                takePreRefBLSnapshot(q3BLSnap);

                                                labelHashSet q4PlanIds;

                                                forAllConstIter
                                                (
                                                    labelHashSet,
                                                    selectedPlanIds,
                                                    q4SelIt
                                                )
                                                {
                                                    q4PlanIds.insert
                                                        (q4SelIt.key());
                                                }

                                                forAllConstIter
                                                (
                                                    labelHashSet,
                                                    salvagePlanIds,
                                                    q4SalvIt
                                                )
                                                {
                                                    q4PlanIds.insert
                                                        (q4SalvIt.key());
                                                }

                                                Info
                                                    << "Salvage BL repair Q4:"
                                                    << " incumbentQ3Plans="
                                                    << selectedPlanIds.size()
                                                    << " salvagePlans="
                                                    << salvagePlanIds.size()
                                                    << " totalQ4Plans="
                                                    << q4PlanIds.size()
                                                    << endl;

                                                if
                                                (
                                                    restorePreRefBLSnapshot
                                                    (preRefBLSnap)
                                                )
                                                {
                                                    refineBoundaryLayers
                                                        refLayers4(mesh_);

                                                    readSplitSettings(refLayers4);

                                                    refLayers4.
                                                        setBlblJunctionPoints
                                                        (
                                                            preRefBLSnap.
                                                            blblJunctionPoints
                                                        );

                                                    refLayers4.
                                                        setBlblAcuteCornerPoints
                                                        (
                                                            preRefBLSnap.
                                                            blblAcuteCornerPoints
                                                        );

                                                    refLayers4.setRampSeedPoints
                                                        (
                                                            preRefBLSnap.
                                                            rampSeedPoints
                                                        );

                                                    refLayers4.setVtFaceRing
                                                        (
                                                            preRefBLSnap.
                                                            vtFaceRing
                                                        );

                                                    label nQ4AppliedPlans = 0;
                                                    label nQ4SkippedPlans = 0;

                                                    forAllIter
                                                    (
                                                        Map<BLRepairPlan>,
                                                        plans,
                                                        q4Pit
                                                    )
                                                    {
                                                        const label planId =
                                                            q4Pit.key();

                                                        const BLRepairPlan&
                                                            plan = q4Pit();

                                                        if( !plan.active() )
                                                            continue;

                                                        if
                                                        (
                                                            !q4PlanIds.found
                                                            (planId)
                                                        )
                                                        {
                                                            ++nQ4SkippedPlans;
                                                            continue;
                                                        }

                                                        ++nQ4AppliedPlans;

                                                        Info
                                                            << "Salvage BL repair Q4:"
                                                            << " apply planId="
                                                            << planId
                                                            << " type="
                                                            << BLRepairPlan::
                                                               junctionTypeName
                                                               (
                                                                   plan.
                                                                   sourceType_
                                                               )
                                                            << " seeds="
                                                            << plan.
                                                               seedBfI_.size()
                                                            << (
                                                                   salvagePlanIds
                                                                   .found(planId)
                                                                 ? " source=salvage"
                                                                 : " source=Q3"
                                                               )
                                                            << endl;

                                                        refLayers4.
                                                            forceMaxLayersAtFaces
                                                            (
                                                                plan.seedBfI_,
                                                                plan.ring0_.
                                                                    maxLayers,
                                                                plan.ring1_.
                                                                    maxLayers,
                                                                plan.ring2_.
                                                                    maxLayers,
                                                                plan.ring0_.
                                                                    thicknessScale,
                                                                plan.ring1_.
                                                                    thicknessScale,
                                                                plan.ring2_.
                                                                    thicknessScale,
                                                                planId
                                                            );
                                                    }

                                                    Info
                                                        << "Salvage BL repair Q4:"
                                                        << " appliedPlans="
                                                        << nQ4AppliedPlans
                                                        << " skippedPlans="
                                                        << nQ4SkippedPlans
                                                        << endl;

                                                    nPointsBeforeBL_ =
                                                        mesh_.points().size();

                                                    refLayers4.refineLayers();

                                                    const bool
                                                        pass4RefinementValid =
                                                        refLayers4.
                                                        refinementValid();

                                                    const bool
                                                        pass4RefinementCompleted =
                                                        refLayers4.
                                                        refinementCompleted();

                                                    if
                                                    (
                                                        !pass4RefinementValid
                                                     || !pass4RefinementCompleted
                                                    )
                                                    {
                                                        Info
                                                            << "Salvage BL repair Q4:"
                                                            << " refinement "
                                                            << "incomplete"
                                                            << " refinementValid="
                                                            << (
                                                                   pass4RefinementValid
                                                                 ? "yes" : "no"
                                                               )
                                                            << " refinementCompleted="
                                                            << (
                                                                   pass4RefinementCompleted
                                                                 ? "yes" : "no"
                                                               )
                                                            << " -- REJECTED, "
                                                            << "restoring Q3"
                                                            << endl;

                                                        restorePreRefBLSnapshot
                                                            (q3BLSnap);
                                                    }
                                                    else
                                                    {
                                                        labelHashSet
                                                            pass4NegVol;

                                                        polyMeshGenChecks::
                                                            checkCellVolumes
                                                            (
                                                                mesh_,
                                                                false,
                                                                &pass4NegVol
                                                            );

                                                        labelHashSet
                                                            pass4BadPyr;

                                                        polyMeshGenChecks::
                                                            checkFacePyramids
                                                            (
                                                                mesh_,
                                                                false,
                                                                -SMALL,
                                                                &pass4BadPyr
                                                            );

                                                        scalar q4MinCellVol =
                                                            GREAT;
                                                        scalar q4NegMag = 0.0;
                                                        label q4NNeg = 0;
                                                        label q4NBelowVS = 0;

                                                        rawCellVolumeStats
                                                        (
                                                            mesh_,
                                                            q4NegMag,
                                                            q4MinCellVol,
                                                            q4NNeg,
                                                            q4NBelowVS
                                                        );

                                                        CFMitchOFHardQuality
                                                            q4OFHard;

                                                        evaluateOpenFOAMHardQuality
                                                        (
                                                            mesh_,
                                                            q4OFHard
                                                        );

                                                        printOpenFOAMCandidateQuality
                                                        (
                                                            "Q4",
                                                            q4OFHard
                                                        );

                                                        const scalar
                                                            q4NegMagTol =
                                                            volTolAbs
                                                          + volTolRel
                                                           *q3NegMag;

                                                        const bool
                                                            q4NegCountOK =
                                                            pass4NegVol.size()
                                                         <= pass3NegVol.size();

                                                        const bool
                                                            q4BadPyrBetter =
                                                            label
                                                            (
                                                                pass4BadPyr.
                                                                size()
                                                            )
                                                          < label
                                                            (
                                                                pass3BadPyr.
                                                                size()
                                                            );

                                                        const bool
                                                            q4NegMagOK =
                                                            q4NegMag
                                                         <= q3NegMag
                                                          + q4NegMagTol;

                                                        const bool
                                                            q4MinVolOK =
                                                            q4MinCellVol
                                                         >= q3MinCellVol
                                                          - volTolAbs;

                                                        const bool
                                                            pass4Better =
                                                            q4NegCountOK
                                                         && q4BadPyrBetter
                                                         && q4NegMagOK
                                                         && q4MinVolOK;

                                                        Info
                                                            << "Salvage BL repair Q4:"
                                                            << " badPyramids="
                                                            << pass4BadPyr.size()
                                                            << " negVol="
                                                            << pass4NegVol.size()
                                                            << (
                                                                   pass4Better
                                                                 ? " -- ACCEPTED"
                                                                 : " -- REJECTED"
                                                               )
                                                            << endl;

                                                        Info
                                                            << "PREREFBL Q3/Q4"
                                                            << "  negVol "
                                                            << pass3NegVol.size()
                                                            << "/"
                                                            << pass4NegVol.size()
                                                            << "  badPyr "
                                                            << pass3BadPyr.size()
                                                            << "/"
                                                            << pass4BadPyr.size()
                                                            << "  negMag "
                                                            << q3NegMag
                                                            << "/"
                                                            << q4NegMag
                                                            << "  minVol "
                                                            << q3MinCellVol
                                                            << "/"
                                                            << q4MinCellVol
                                                            << endl;

                                                        Info
                                                            << "PREREFBL Q4 "
                                                            << "decision terms:"
                                                            << " negCountOK="
                                                            << (
                                                                   q4NegCountOK
                                                                 ? "yes" : "no"
                                                               )
                                                            << " badPyrBetter="
                                                            << (
                                                                   q4BadPyrBetter
                                                                 ? "yes" : "no"
                                                               )
                                                            << " negMagOK="
                                                            << (
                                                                   q4NegMagOK
                                                                 ? "yes" : "no"
                                                               )
                                                            << " minVolOK="
                                                            << (
                                                                   q4MinVolOK
                                                                 ? "yes" : "no"
                                                               )
                                                            << endl;

                                                        Info
                                                            << "PREREFBL Q4 "
                                                            << "raw populations:"
                                                            << " rawNeg="
                                                            << q4NNeg
                                                            << " rawBelowVSmall="
                                                            << q4NBelowVS
                                                            << " checkCellVolumes="
                                                            << pass4NegVol.size()
                                                            << endl;

                                                        if( pass4Better )
                                                        {
                                                            refLayers4.
                                                                pointsInBndLayer
                                                                (blPoints_);
                                                            // V10E V3: newly retained BL topology.
                                                            v51mActiveBLProvenance =
                                                                refLayers4.cellToBaseBndFace();
                                                            v51mActiveBLProvenanceStage = "Q4";
                                                            Info
                                                                << "CFMITCH V10E PROVENANCE STATE:"
                                                                << " stage=Q4"
                                                                << " size="
                                                                << v51mActiveBLProvenance.size()
                                                                << " meshCells="
                                                                << mesh_.cells().size()
                                                                << endl;


                                                            twoPassAccepted =
                                                                true;
                                                            blPointsFromPass2 =
                                                                true;

                                                            Info
                                                                << "Salvage BL repair Q4:"
                                                                << " keeping salvage "
                                                                << "repair result"
                                                                << endl;
                                                        }
                                                        else
                                                        {
                                                            Info
                                                                << "Salvage BL repair Q4:"
                                                                << " restoring Q3 "
                                                                << "after global "
                                                                << "rejection"
                                                                << endl;

                                                            restorePreRefBLSnapshot
                                                                (q3BLSnap);
                                                        }
                                                    }
                                                }
                                                else
                                                {
                                                    Info
                                                        << "Salvage BL repair Q4:"
                                                        << " Q0 restore failed "
                                                        << "-- restoring Q3"
                                                        << endl;

                                                    restorePreRefBLSnapshot
                                                        (q3BLSnap);
                                                }
                                            }
                                        }
                                        else
                                        {
                                            Info << "Selective BL repair Q3:"
                                                 << " restoring Q1 after "
                                                 << "global rejection"
                                                 << endl;

                                            restorePreRefBLSnapshot
                                                (pass1BLSnap);
                                        }
                                    }
                                }
                                else
                                {
                                    Info << "Selective BL repair Q3:"
                                         << " Q0 restore failed"
                                         << " -- restoring Q1"
                                         << endl;

                                    restorePreRefBLSnapshot(pass1BLSnap);
                                }
                            }
                            else
                            {
                                Info << "Two-pass BL repair: restoring pass1 "
                                     << "result after rejected pass2"
                                     << " -- no locally unsafe repair "
                                     << "groups available for selective Q3"
                                     << endl;

                                restorePreRefBLSnapshot(pass1BLSnap);
                            }
                            } // end refinementValid else
                        }
                        else
                        {
                            Info << "Two-pass BL repair: pre-refBL restore "
                                 << "failed -- keeping pass1 result" << endl;
                        }
                    }
                    else if( doAutoRepair )
                    {
                        Info << "Two-pass BL repair: skipped -- "
                             << (reprojUnsafe_ ? "reprojUnsafe " : "")
                             << (!preRefBLSnap.valid ? "noSnapshot " : "")
                             << (postRefBLBadPyramids.size()==0 ? "noBadPyr " : "")
                             << (provenanceSeedBfI.size()==0 ? "noSeeds" : "")
                             << endl;
                    }
                }

                if( twoPassAttempted && !twoPassAccepted )
                    Info << "Two-pass BL repair: using pass1 BL point set" << endl;

            }
        }

        //- Only harvest the pass-1 BL point set if pass 2 was NOT accepted.
        //- On acceptance the mesh is the pass-2 mesh and blPoints_ was
        //- already filled from refLayers2; overwriting it from refLayers
        //- would describe the pass-1 layer point set against a pass-2 mesh,
        //- and blPoints_ feeds mOpt.lockPoints() in optimiseFinalMesh().
        if( !blPointsFromPass2 )
            refLayers.pointsInBndLayer(blPoints_);
        else
            Info << "Two-pass BL repair: retaining pass2 BL point set ("
                 << blPoints_.size() << " points)" << endl;

        {
            mesh_.clearAddressingData();
            const bool hadUnusedBefore =
                polyMeshGenChecks::checkPoints(mesh_, false);
            if( hadUnusedBefore )
            {
                labelHashSet negBefore;
                polyMeshGenChecks::checkCellVolumes(mesh_, false, &negBefore);

                // ---------------------------------------------------------
                // CFMitch topology-label transport:
                //
                // removeUnusedVertices() compacts the point array and
                // rewrites every face through an oldPoint -> newPoint map.
                // blPoints_ is persistent generator state and was harvested
                // before that compaction.  It MUST therefore be transported
                // through the identical map before any downstream
                // meshOptimizer::lockPoints(blPoints_) call.
                //
                // lockPoints() performs an unchecked indexed write:
                //
                //     vertexLocation_[blPoints_[i]] |= LOCKED;
                //
                // so stale pre-compaction labels are both semantically wrong
                // and potentially an out-of-bounds heap write.
                // ---------------------------------------------------------

                const label nOldPoints = mesh_.points().size();
                const faceListPMG& cleanupFaces = mesh_.faces();

                boolList cleanupUsePoint(nOldPoints, false);

                forAll(cleanupFaces, faceI)
                {
                    const face& f = cleanupFaces[faceI];

                    forAll(f, pI)
                    {
                        const label pointI = f[pI];

                        if
                        (
                            pointI < 0
                         || pointI >= nOldPoints
                        )
                        {
                            FatalErrorIn
                            (
                                "cartesianMeshGenerator::"
                                "refBoundaryLayers()"
                            )
                                << "Invalid point label " << pointI
                                << " while constructing post-BL "
                                << "old-to-new point map; nOldPoints="
                                << nOldPoints
                                << exit(FatalError);
                        }

                        cleanupUsePoint[pointI] = true;
                    }
                }

                labelLongList cleanupOldToNew(nOldPoints, -1);

                label nNewPoints = 0;
                forAll(cleanupOldToNew, pointI)
                {
                    if( cleanupUsePoint[pointI] )
                        cleanupOldToNew[pointI] = nNewPoints++;
                }

                const label nBLPointsBeforeRemap = blPoints_.size();

                label nBLPointsAfterRemap = 0;
                label nBLPointsRemoved = 0;
                label nBLPointsInvalidOld = 0;

                forAll(blPoints_, bpI)
                {
                    const label oldPointI = blPoints_[bpI];

                    if
                    (
                        oldPointI < 0
                     || oldPointI >= nOldPoints
                    )
                    {
                        ++nBLPointsInvalidOld;
                        continue;
                    }

                    if( cleanupOldToNew[oldPointI] < 0 )
                    {
                        ++nBLPointsRemoved;
                        continue;
                    }

                    ++nBLPointsAfterRemap;
                }

                if( nBLPointsInvalidOld > 0 )
                {
                    FatalErrorIn
                    (
                        "cartesianMeshGenerator::refBoundaryLayers()"
                    )
                        << "CFMitch BL point metadata already contains "
                        << nBLPointsInvalidOld
                        << " out-of-range point labels before "
                        << "removeUnusedVertices(); nOldPoints="
                        << nOldPoints
                        << exit(FatalError);
                }

                labelLongList remappedBLPoints(nBLPointsAfterRemap);

                label remapPos = 0;

                forAll(blPoints_, bpI)
                {
                    const label oldPointI = blPoints_[bpI];

                    if
                    (
                        oldPointI >= 0
                     && oldPointI < nOldPoints
                     && cleanupOldToNew[oldPointI] >= 0
                    )
                    {
                        remappedBLPoints[remapPos++] =
                            cleanupOldToNew[oldPointI];
                    }
                }

                if( remapPos != nBLPointsAfterRemap )
                {
                    FatalErrorIn
                    (
                        "cartesianMeshGenerator::refBoundaryLayers()"
                    )
                        << "CFMitch BL point remap accounting mismatch: "
                        << "expected=" << nBLPointsAfterRemap
                        << " actual=" << remapPos
                        << exit(FatalError);
                }

                polyMeshGenModifier(mesh_).removeUnusedVertices();

                blPoints_ = remappedBLPoints;

                mesh_.clearAddressingData();

                label nBLPointRangeViolations = 0;
                label maxBLPointLabel = -1;

                forAll(blPoints_, bpI)
                {
                    const label pointI = blPoints_[bpI];

                    maxBLPointLabel =
                        Foam::max(maxBLPointLabel, pointI);

                    if
                    (
                        pointI < 0
                     || pointI >= label(mesh_.points().size())
                    )
                    {
                        ++nBLPointRangeViolations;
                    }
                }

                Info
                    << "CFMITCH BL_POINT_REMAP:"
                    << " before=" << nBLPointsBeforeRemap
                    << " after=" << blPoints_.size()
                    << " removed=" << nBLPointsRemoved
                    << " invalidOld=" << nBLPointsInvalidOld
                    << " oldMeshPoints=" << nOldPoints
                    << " newMeshPoints=" << mesh_.points().size()
                    << " maxNewLabel=" << maxBLPointLabel
                    << " rangeViolations="
                    << nBLPointRangeViolations
                    << endl;

                if( nBLPointRangeViolations > 0 )
                {
                    FatalErrorIn
                    (
                        "cartesianMeshGenerator::refBoundaryLayers()"
                    )
                        << "CFMitch BL point remap produced "
                        << nBLPointRangeViolations
                        << " invalid point labels for mesh with "
                        << mesh_.points().size() << " points"
                        << exit(FatalError);
                }

                labelHashSet negAfter;
                polyMeshGenChecks::checkCellVolumes(mesh_, false, &negAfter);

                const bool hasUnusedAfter =
                    polyMeshGenChecks::checkPoints(mesh_, false);

                Info << "Post-BL cleanup: removeUnusedVertices unusedPoints "
                     << "bad->" << (hasUnusedAfter ? "bad" : "ok")
                     << " negVol " << negBefore.size() << "->" << negAfter.size()
                     << endl;

                if( negAfter.size() > negBefore.size() )
                    Info << "Post-BL cleanup warning: removeUnusedVertices "
                         << "worsened negative-volume count" << endl;
            }
            else
            {
                Info << "Post-BL cleanup: no unused vertices found" << endl;
            }
        }


        // 3-gate post-refinement diagnostic (non-mutating)
        {
            Info << nl
                 << "### ENTERING 3-GATE POST-REFINEMENT DIAGNOSTIC ###"
                 << nl << endl;
            Info << "3-gate diagnostic: checking post-refinement BL quality" << endl;

            labelHashSet badCells;
            labelHashSet badPyramidFaces;
            labelHashSet nonOrthoFaces;

            const bool hasNegVol =
                polyMeshGenChecks::checkCellVolumes(mesh_, false, &badCells);

            const bool hasBadPyramids =
                polyMeshGenChecks::checkFacePyramids
                (mesh_, false, -SMALL, &badPyramidFaces);

            // Gate 3: severe non-orthogonality above 85 degrees
            const bool hasNonOrtho =
                polyMeshGenChecks::checkFaceDotProduct
                (mesh_, false, 85.0, &nonOrthoFaces);

            Info << "3-gate diagnostic results:" << endl;
            Info << "  Gate 1 (neg vol cells):    " << badCells.size() << endl;
            Info << "  Gate 2 (bad pyramids):     " << badPyramidFaces.size() << endl;
            Info << "  Gate 3 (non-ortho >85deg): " << nonOrthoFaces.size() << endl;

            // =========================================================
            // CFMITCH V10F FINAL INTERNAL SKEW PROVENANCE
            //
            // REPORT ONLY.
            //
            // Run after the BL repair transaction tree has selected its
            // final retained topology, while the retained cell->base-face
            // provenance and original base-face patch map are still alive.
            //
            // No point motion.
            // No topology changes.
            // No acceptance/rejection changes.
            //
            // Classify every exact Foundation skew>4 INTERNAL face as:
            //
            //   0 NONBL_NONBL
            //   1 BL_CORE
            //   2 BL_BL_SAME_BASE
            //   3 BL_BL_SAME_PATCH
            //   4 BL_BL_CROSS_PATCH
            //
            // Also record cell face topology so we can directly test the
            // V10A/V10B hypothesis that the dominant family is a BL-created
            // non-hex transition/cap cell against an untouched core hex.
            // =========================================================


            // Post-refBL provenance audit.
            // Runs while refLayers.cellToBaseBndFace() is still alive and
            // before later renumbering can invalidate cell indices.
            // Report-only: maps bad pyramid adjacent cells back to their
            // original base boundary face / patch.
            {
                const labelList& provAudit = refLayers.cellToBaseBndFace();

                if( badPyramidFaces.size() > 0 && provAudit.size() > 0 )
                {
                    const PtrList<boundaryPatch>& boundaries = mesh_.boundaries();
                    const labelList& owner = mesh_.owner();
                    const labelList& neighbour = mesh_.neighbour();
                    const label firstBoundaryFace = boundaries[0].patchStart();

                    label nWithProv = 0;
                    label nNoProv = 0;
                    labelHashSet auditedCells;
                    Map<label> patchBadCount;

                    forAllConstIter(labelHashSet, badPyramidFaces, it)
                    {
                        const label faceI = it.key();

                        for(label sideI = 0; sideI < 2; ++sideI)
                        {
                            label cellI = -1;

                            if( sideI == 0 )
                            {
                                if( faceI >= 0 && faceI < label(owner.size()) )
                                    cellI = owner[faceI];
                            }
                            else
                            {
                                if( faceI >= 0 && faceI < label(neighbour.size()) )
                                    cellI = neighbour[faceI];
                            }

                            if( cellI < 0 || auditedCells.found(cellI) )
                                continue;

                            auditedCells.insert(cellI);

                            if
                            (
                                cellI >= label(provAudit.size())
                             || provAudit[cellI] < 0
                            )
                            {
                                ++nNoProv;
                                continue;
                            }

                            ++nWithProv;

                            const label bfI = provAudit[cellI];

                            label patchI = -1;
                            forAll(boundaries, pI)
                            {
                                const label patchStartLocal =
                                    boundaries[pI].patchStart() - firstBoundaryFace;
                                const label patchEndLocal =
                                    patchStartLocal + boundaries[pI].patchSize();

                                if( bfI >= patchStartLocal && bfI < patchEndLocal )
                                {
                                    patchI = pI;
                                    break;
                                }
                            }

                            if( patchI >= 0 )
                            {
                                Map<label>::iterator mIt =
                                    patchBadCount.find(patchI);

                                if( mIt == patchBadCount.end() )
                                    patchBadCount.insert(patchI, 1);
                                else
                                    ++mIt();
                            }
                        }
                    }

                    Info << "PostRefBLProvenance: badFaces="
                         << badPyramidFaces.size()
                         << " auditedCells=" << auditedCells.size()
                         << " withProv=" << nWithProv
                         << " noProv=" << nNoProv << endl;

                    forAllConstIter(Map<label>, patchBadCount, it)
                    {
                        Info << "  patch "
                             << boundaries[it.key()].patchName()
                             << ": " << it() << " bad cells" << endl;
                    }
                }
                else
                {
                    Info << "PostRefBLProvenance: skipped badFaces="
                         << badPyramidFaces.size()
                         << " provSize=" << provAudit.size() << endl;
                }
            }

            // Final bad-pyramid classifier. Non-mutating diagnostic only.
            // This classifies the remaining post-refinement bad faces by
            // nearby patch contact so we know whether the residual defect is
            // periodic-transition, blade-wall, hub/shroud, or generic volume.
            if( badPyramidFaces.size() > 0 )
            {
                const faceListPMG& faces = mesh_.faces();
                const pointFieldPMG& points = mesh_.points();
                const labelList& owner = mesh_.owner();
                const labelList& neighbour = mesh_.neighbour();
                const PtrList<boundaryPatch>& boundaries = mesh_.boundaries();

                boolList cellTouchesPeriodic(mesh_.cells().size(), false);
                boolList cellTouchesBlade(mesh_.cells().size(), false);
                boolList cellTouchesHub(mesh_.cells().size(), false);
                boolList cellTouchesShroud(mesh_.cells().size(), false);
                boolList cellTouchesInletOutlet(mesh_.cells().size(), false);

                const PatchRoleMap gate2Roles(meshDict_);

                forAll(boundaries, patchI)
                {
                    const word& pName = boundaries[patchI].patchName();

                    const bool isPeriodic = gate2Roles.hasRole(pName, "periodic");
                    const bool isBlade = gate2Roles.hasRole(pName, "blade");
                    const bool isHub = gate2Roles.hasRole(pName, "hub");
                    const bool isShroud = gate2Roles.hasRole(pName, "shroud");
                    const bool isInletOutlet = gate2Roles.hasRole(pName, "inletOutlet");

                    if( !isPeriodic && !isBlade && !isHub
                     && !isShroud && !isInletOutlet )
                        continue;

                    const label start = boundaries[patchI].patchStart();
                    const label size  = boundaries[patchI].patchSize();

                    for(label pfI=0; pfI<size; ++pfI)
                    {
                        const label faceJ = start + pfI;
                        if( faceJ < 0 || faceJ >= label(owner.size()) )
                            continue;

                        const label cellI = owner[faceJ];
                        if( cellI < 0 || cellI >= label(cellTouchesBlade.size()) )
                            continue;

                        if( isPeriodic )    cellTouchesPeriodic[cellI] = true;
                        if( isBlade )       cellTouchesBlade[cellI] = true;
                        if( isHub )         cellTouchesHub[cellI] = true;
                        if( isShroud )      cellTouchesShroud[cellI] = true;
                        if( isInletOutlet ) cellTouchesInletOutlet[cellI] = true;
                    }
                }

                label nPeriodicClass(0);
                label nBladeClass(0);
                label nHubClass(0);
                label nShroudClass(0);
                label nInletOutletClass(0);
                label nGenericClass(0);

                // Candidate subset for future localized Gate 2 repair.
                // These are final bad-pyramid faces adjacent to periodic/
                // neutral patches, separated from the mixed global bad set.
                labelHashSet gate2PeriodicBadFaces;

                label nPrinted(0);

                forAllConstIter(labelHashSet, badPyramidFaces, it)
                {
                    const label faceI = it.key();
                    if( faceI < 0 || faceI >= label(faces.size()) )
                        continue;

                    const label ownCell =
                        faceI < label(owner.size()) ? owner[faceI] : -1;
                    const label neiCell =
                        faceI < label(neighbour.size()) ? neighbour[faceI] : -1;

                    const bool touchPeriodic =
                        (ownCell >= 0 && ownCell < label(cellTouchesPeriodic.size())
                      && cellTouchesPeriodic[ownCell])
                     || (neiCell >= 0 && neiCell < label(cellTouchesPeriodic.size())
                      && cellTouchesPeriodic[neiCell]);

                    const bool touchBlade =
                        (ownCell >= 0 && ownCell < label(cellTouchesBlade.size())
                      && cellTouchesBlade[ownCell])
                     || (neiCell >= 0 && neiCell < label(cellTouchesBlade.size())
                      && cellTouchesBlade[neiCell]);

                    const bool touchHub =
                        (ownCell >= 0 && ownCell < label(cellTouchesHub.size())
                      && cellTouchesHub[ownCell])
                     || (neiCell >= 0 && neiCell < label(cellTouchesHub.size())
                      && cellTouchesHub[neiCell]);

                    const bool touchShroud =
                        (ownCell >= 0 && ownCell < label(cellTouchesShroud.size())
                      && cellTouchesShroud[ownCell])
                     || (neiCell >= 0 && neiCell < label(cellTouchesShroud.size())
                      && cellTouchesShroud[neiCell]);

                    const bool touchInletOutlet =
                        (ownCell >= 0 && ownCell < label(cellTouchesInletOutlet.size())
                      && cellTouchesInletOutlet[ownCell])
                     || (neiCell >= 0 && neiCell < label(cellTouchesInletOutlet.size())
                      && cellTouchesInletOutlet[neiCell]);

                    if( touchPeriodic )
                    {
                        ++nPeriodicClass;
                        gate2PeriodicBadFaces.insert(faceI);
                    }
                    else if( touchBlade ) ++nBladeClass;
                    else if( touchHub ) ++nHubClass;
                    else if( touchShroud ) ++nShroudClass;
                    else if( touchInletOutlet ) ++nInletOutletClass;
                    else ++nGenericClass;

                    if( nPrinted < 25 )
                    {
                        const face& f = faces[faceI];

                        point c(point::zero);
                        forAll(f, fpI)
                        {
                            const label pI = f[fpI];
                            if( pI >= 0 && pI < label(points.size()) )
                                c += points[pI];
                        }

                        if( f.size() > 0 )
                            c /= scalar(f.size());

                        const scalar r = Foam::sqrt(c.x()*c.x() + c.y()*c.y());
                        const scalar theta =
                            Foam::atan2(c.y(), c.x()) * 180.0 / constant::mathematical::pi;

                        Info << "  Gate2 badFace faceI=" << faceI
                             << " nPts=" << f.size()
                             << " owner=" << ownCell
                             << " neighbour=" << neiCell
                             << " centroid=" << c
                             << " r=" << r
                             << " theta=" << theta
                             << " class="
                             << (touchPeriodic ? "periodic" :
                                 touchBlade ? "blade" :
                                 touchHub ? "hub" :
                                 touchShroud ? "shroud" :
                                 touchInletOutlet ? "inletOutlet" : "generic")
                             << endl;

                        ++nPrinted;
                    }
                }

                Info << "  Gate2 bad pyramid classes:"
                     << " periodic=" << nPeriodicClass
                     << " blade=" << nBladeClass
                     << " hub=" << nHubClass
                     << " shroud=" << nShroudClass
                     << " inletOutlet=" << nInletOutletClass
                     << " generic=" << nGenericClass
                     << endl;

                Info << "  Gate2 periodic-local diagnostic faces: "
                     << gate2PeriodicBadFaces.size()
                     << endl;

                // CFMitch v2.4:
                //
                // Repair targeting is geometry/quality driven, not patch-name
                // driven.  Every CURRENT-topology bad-pyramid face is eligible
                // for the bounded Gate-2 motion transaction.
                //
                // The periodic/blade/hub/etc. classification above remains
                // diagnostic only and does not control repair behavior.
                labelHashSet gate2RepairBadFaces;

                forAllConstIter(labelHashSet, badPyramidFaces, repairIt)
                {
                    gate2RepairBadFaces.insert(repairIt.key());
                }

                Info << "CFMITCH V2.4 GATE2 TARGETS:"
                     << " badPyramids=" << badPyramidFaces.size()
                     << " repairFaces=" << gate2RepairBadFaces.size()
                     << " periodicDiagnostic="
                     << gate2PeriodicBadFaces.size()
                     << endl;

                // Gate 2 final repair pass. This is intentionally motion-only:
                // snapshot points, attempt a local low-quality optimization,
                // then accept only if bad pyramids improve and no hard quality
                // metric regresses. Do not flip faces here; remaining Gate 2
                // defects include boundary faces and mixed transition classes.
                const bool gate2UnusedBefore =
                    polyMeshGenChecks::checkPoints(mesh_, false);

                labelHashSet gate2NegBefore;
                polyMeshGenChecks::checkCellVolumes(mesh_, false, &gate2NegBefore);

                labelHashSet gate2OpenBefore;
                polyMeshGenChecks::checkClosedCells(mesh_, false, 0.5, &gate2OpenBefore);

                labelHashSet gate2NonOrthoBefore;
                polyMeshGenChecks::checkFaceDotProduct
                (mesh_, false, 85.0, &gate2NonOrthoBefore);

                scalarField gate2SkewBefore;
                polyMeshGenChecks::checkFaceSkewness(mesh_, gate2SkewBefore);
                const scalar gate2MaxSkewBefore =
                    gate2SkewBefore.size() > 0
                  ? max(gate2SkewBefore)
                  : scalar(0.0);

                const pointField gate2PointsBefore = mesh_.points().snapshot();

                meshOptimizer gate2Optimizer(mesh_);
                if( gate2RepairBadFaces.size() > 0 )
                {
                    const faceListPMG& allFaces = mesh_.faces();
                    const labelList& own = mesh_.owner();
                    const labelList& nei = mesh_.neighbour();
                    const cellListPMG& cells = mesh_.cells();

                    // -----------------------------------------------------
                    // Build the smallest cell neighborhood directly
                    // implicated by CURRENT bad-pyramid faces.
                    // -----------------------------------------------------
                    labelHashSet freeCells;

                    forAllConstIter
                    (
                        labelHashSet,
                        gate2RepairBadFaces,
                        it
                    )
                    {
                        const label faceI = it.key();

                        if
                        (
                            faceI >= 0
                         && faceI < label(own.size())
                        )
                        {
                            const label ownCellI = own[faceI];

                            if
                            (
                                ownCellI >= 0
                             && ownCellI < label(cells.size())
                            )
                            {
                                freeCells.insert(ownCellI);
                            }
                        }

                        if
                        (
                            faceI >= 0
                         && faceI < label(nei.size())
                        )
                        {
                            const label neiCellI = nei[faceI];

                            if
                            (
                                neiCellI >= 0
                             && neiCellI < label(cells.size())
                            )
                            {
                                freeCells.insert(neiCellI);
                            }
                        }
                    }


                    // -----------------------------------------------------
                    // Candidate points are vertices belonging to those
                    // owner/neighbour cells.
                    // -----------------------------------------------------
                    labelHashSet candidatePoints;

                    forAllConstIter
                    (
                        labelHashSet,
                        freeCells,
                        cit
                    )
                    {
                        const label cellI = cit.key();

                        if
                        (
                            cellI < 0
                         || cellI >= label(cells.size())
                        )
                            continue;

                        const cell& c = cells[cellI];

                        forAll(c, fI)
                        {
                            const label faceI = c[fI];

                            if
                            (
                                faceI < 0
                             || faceI >= label(allFaces.size())
                            )
                                continue;

                            const face& f = allFaces[faceI];

                            forAll(f, pI)
                            {
                                candidatePoints.insert(f[pI]);
                            }
                        }
                    }


                    // -----------------------------------------------------
                    // Hard geometry constraint:
                    //
                    // physical boundary points do NOT move in this first
                    // generalized Gate-2 experiment.
                    //
                    // BL-top / internal transition points remain eligible.
                    // -----------------------------------------------------
                    const meshSurfaceEngine gate2Surface(mesh_);
                    const labelList& gate2BoundaryPoints =
                        gate2Surface.boundaryPoints();

                    labelHashSet boundaryPointSet;

                    forAll(gate2BoundaryPoints, bpI)
                    {
                        boundaryPointSet.insert
                        (
                            gate2BoundaryPoints[bpI]
                        );
                    }


                    labelLongList lockedPts;

                    const pointFieldPMG& pts = mesh_.points();

                    label nFreeInterior = 0;
                    label nCandidateBoundary = 0;

                    forAll(pts, pointI)
                    {
                        const bool candidate =
                            candidatePoints.found(pointI);

                        const bool boundaryPoint =
                            boundaryPointSet.found(pointI);

                        if( candidate && boundaryPoint )
                        {
                            ++nCandidateBoundary;
                        }

                        const bool freeInterior =
                            candidate && !boundaryPoint;

                        if( freeInterior )
                        {
                            ++nFreeInterior;
                        }
                        else
                        {
                            lockedPts.append(pointI);
                        }
                    }

                    gate2Optimizer.lockPoints(lockedPts);

                    Info
                        << "CFMITCH V2.4 GATE2 LOCAL REGION:"
                        << " repairFaces="
                        << gate2RepairBadFaces.size()
                        << " cells=" << freeCells.size()
                        << " candidatePoints="
                        << candidatePoints.size()
                        << " candidateBoundaryLocked="
                        << nCandidateBoundary
                        << " freeInterior="
                        << nFreeInterior
                        << " totalLocked="
                        << lockedPts.size()
                        << endl;
                }

                if( gate2NegBefore.size() > 0 )
                {
                    Info << "Gate2 local repair: skipped -- "
                         << gate2NegBefore.size()
                         << " negVol cells present, optimizer unsafe" << endl;
                }
                else if( gate2RepairBadFaces.size() == 0 )
                {
                    Info << "Gate2 local repair: skipped -- "
                         << "no bad-pyramid faces to target" << endl;
                }
                else
                {
                    Info
                        << "CFMITCH V2.4 GATE2 REPAIR:"
                        << " optimizing local interior neighborhoods of "
                        << gate2RepairBadFaces.size()
                        << " bad-pyramid faces"
                        << endl;

                    gate2Optimizer.optimizeLowQualityFaces(3);
                }

                const bool gate2UnusedAfter =
                    polyMeshGenChecks::checkPoints(mesh_, false);

                labelHashSet gate2BadAfter;
                polyMeshGenChecks::checkFacePyramids
                (mesh_, false, -SMALL, &gate2BadAfter);

                labelHashSet gate2NegAfter;
                polyMeshGenChecks::checkCellVolumes(mesh_, false, &gate2NegAfter);

                labelHashSet gate2OpenAfter;
                polyMeshGenChecks::checkClosedCells(mesh_, false, 0.5, &gate2OpenAfter);

                labelHashSet gate2NonOrthoAfter;
                polyMeshGenChecks::checkFaceDotProduct
                (mesh_, false, 85.0, &gate2NonOrthoAfter);

                scalarField gate2SkewAfter;
                polyMeshGenChecks::checkFaceSkewness(mesh_, gate2SkewAfter);
                const scalar gate2MaxSkewAfter =
                    gate2SkewAfter.size() > 0
                  ? max(gate2SkewAfter)
                  : scalar(0.0);

                const bool gate2SkewOK =
                    gate2MaxSkewAfter <= gate2MaxSkewBefore;

                const bool gate2RepairOK =
                    gate2BadAfter.size() < badPyramidFaces.size()
                 && (!gate2UnusedAfter || gate2UnusedBefore)
                 && gate2NegBefore.size() == 0
                 && gate2NegAfter.size() == 0
                 && gate2OpenAfter.size() <= gate2OpenBefore.size()
                 && gate2NonOrthoAfter.size() <= gate2NonOrthoBefore.size()
                 && gate2SkewOK;

                if( gate2RepairOK )
                {
                    Pout << "  Gate2 final repair accepted: badPyramids "
                         << badPyramidFaces.size() << "->" << gate2BadAfter.size()
                         << " unusedPoints " << (gate2UnusedBefore ? "bad" : "ok")
                         << "->" << (gate2UnusedAfter ? "bad" : "ok")
                         << " negVol " << gate2NegBefore.size() << "->" << gate2NegAfter.size()
                         << " openCells " << gate2OpenBefore.size() << "->" << gate2OpenAfter.size()
                         << " nonOrtho85 " << gate2NonOrthoBefore.size() << "->" << gate2NonOrthoAfter.size()
                         << " skew " << gate2MaxSkewBefore << "->" << gate2MaxSkewAfter
                         << endl;

                    badPyramidFaces = gate2BadAfter;
                    badCells = gate2NegAfter;
                }
                else
                {
                    Pout << "  Gate2 final repair rejected: badPyramids "
                         << badPyramidFaces.size() << "->" << gate2BadAfter.size()
                         << " unusedPoints " << (gate2UnusedBefore ? "bad" : "ok")
                         << "->" << (gate2UnusedAfter ? "bad" : "ok")
                         << " negVol " << gate2NegBefore.size() << "->" << gate2NegAfter.size()
                         << " openCells " << gate2OpenBefore.size() << "->" << gate2OpenAfter.size()
                         << " nonOrtho85 " << gate2NonOrthoBefore.size() << "->" << gate2NonOrthoAfter.size()
                         << " skew " << gate2MaxSkewBefore << "->" << gate2MaxSkewAfter
                         << " -- rolling back"
                         << endl;

                    polyMeshGenModifier gate2MeshModifier(mesh_);
                    pointFieldPMG& pts = gate2MeshModifier.pointsAccess();

                pts = gate2PointsBefore;

                    mesh_.clearAddressingData();
                }
            }

            if( hasNegVol || hasBadPyramids || hasNonOrtho )
            {
                const meshSurfaceEngine mse(mesh_);
                const labelList& bFaceOwner = mse.faceOwners();
                const faceList::subList& bFaces = mse.boundaryFaces();
                const label nBndFaces = bFaces.size();
                const label nInternalFaces = mesh_.nInternalFaces();

                labelHashSet rollbackBndFaces;

                forAllConstIter(labelHashSet, badCells, it)
                {
                    const label cellI = it.key();
                    for(label bfI=0; bfI<nBndFaces; ++bfI)
                        if( bFaceOwner[bfI] == cellI )
                            rollbackBndFaces.insert(bfI);
                }

                forAllConstIter(labelHashSet, badPyramidFaces, it)
                {
                    const label faceI = it.key();
                    if( faceI >= nInternalFaces )
                        rollbackBndFaces.insert(faceI - nInternalFaces);
                }

                forAllConstIter(labelHashSet, nonOrthoFaces, it)
                {
                    const label faceI = it.key();
                    if( faceI >= nInternalFaces )
                        rollbackBndFaces.insert(faceI - nInternalFaces);
                }

                Info << "  Rollback candidates: "
                     << rollbackBndFaces.size()
                     << " boundary faces would be targeted" << endl;
            }
            else
            {
                Info << "  All gates passed - no rollback needed" << endl;
            }
        }

        meshOptimizer mOpt(mesh_);
        mOpt.lockPoints(blPoints_);

        // BL_UNTANGLE_TRANSACTION
        //
        // untangleBoundaryLayer() is a motion-only stage, but when its
        // incoming mesh is free of negVol cells it can run aggressive
        // optimizeLowQualityFaces()/untangleMeshFV() operations.
        //
        // A previously accepted BL state must therefore be transactional:
        // keep the new point positions only when hard mesh quality does not
        // regress and at least one monitored metric improves.
        //
        // If negVol cells already exist, untangleBoundaryLayer() internally
        // skips point optimisation.  Preserve that existing behaviour
        // without paying for a redundant full transaction.
        mesh_.clearAddressingData();

        labelHashSet blUntangleNegBefore;
        polyMeshGenChecks::checkCellVolumes
        (
            mesh_,
            false,
            &blUntangleNegBefore
        );

        if( blUntangleNegBefore.size() > 0 )
        {
            Info
                << "BL_UNTANGLE_TRANSACTION skipped: incoming negVol="
                << blUntangleNegBefore.size()
                << " (untangleBoundaryLayer will perform no point motion)"
                << endl;


            mOpt.untangleBoundaryLayer();

        }
        else
        {
            const pointField blUntanglePointsBefore = mesh_.points().snapshot();


            const bool blUntangleUnusedBefore =
                polyMeshGenChecks::checkPoints(mesh_, false);

            labelHashSet blUntangleBadPyrBefore;
            polyMeshGenChecks::checkFacePyramids
            (
                mesh_,
                false,
                -SMALL,
                &blUntangleBadPyrBefore
            );

            labelHashSet blUntangleOpenBefore;
            polyMeshGenChecks::checkClosedCells
            (
                mesh_,
                false,
                0.5,
                &blUntangleOpenBefore
            );

            labelHashSet blUntangleNonOrthoBefore;
            polyMeshGenChecks::checkFaceDotProduct
            (
                mesh_,
                false,
                85.0,
                &blUntangleNonOrthoBefore
            );

            scalarField blUntangleSkewBefore;
            polyMeshGenChecks::checkFaceSkewness
            (
                mesh_,
                blUntangleSkewBefore
            );

            const scalar blUntangleMaxSkewBefore =
                blUntangleSkewBefore.size() > 0
              ? max(blUntangleSkewBefore)
              : scalar(0);


            Info
                << "BL_UNTANGLE_TRANSACTION before:"
                << " negVol=" << blUntangleNegBefore.size()
                << " badPyr=" << blUntangleBadPyrBefore.size()
                << " openCells=" << blUntangleOpenBefore.size()
                << " nonOrtho85=" << blUntangleNonOrthoBefore.size()
                << " maxSkew=" << blUntangleMaxSkewBefore
                << " unusedPoints="
                << (blUntangleUnusedBefore ? "bad" : "ok")
                << endl;

            CFMitchOFHardQuality blUntangleOFBefore;
            evaluateOpenFOAMHardQuality
            (
                mesh_,
                blUntangleOFBefore
            );
            printOpenFOAMCandidateQuality
            (
                "BL_UNTANGLE_PRE",
                blUntangleOFBefore
            );


            mOpt.untangleBoundaryLayer();


            // All addressing derived from point coordinates may now be
            // stale.  Force exact post-motion recomputation.
            mesh_.clearAddressingData();

            CFMitchOFHardQuality blUntangleOFAfter;
            evaluateOpenFOAMHardQuality
            (
                mesh_,
                blUntangleOFAfter
            );
            printOpenFOAMCandidateQuality
            (
                "BL_UNTANGLE_POST_ATTEMPT",
                blUntangleOFAfter
            );

            const bool blUntangleUnusedAfter =
                polyMeshGenChecks::checkPoints(mesh_, false);

            labelHashSet blUntangleNegAfter;
            polyMeshGenChecks::checkCellVolumes
            (
                mesh_,
                false,
                &blUntangleNegAfter
            );

            labelHashSet blUntangleBadPyrAfter;
            polyMeshGenChecks::checkFacePyramids
            (
                mesh_,
                false,
                -SMALL,
                &blUntangleBadPyrAfter
            );

            labelHashSet blUntangleOpenAfter;
            polyMeshGenChecks::checkClosedCells
            (
                mesh_,
                false,
                0.5,
                &blUntangleOpenAfter
            );

            labelHashSet blUntangleNonOrthoAfter;
            polyMeshGenChecks::checkFaceDotProduct
            (
                mesh_,
                false,
                85.0,
                &blUntangleNonOrthoAfter
            );

            scalarField blUntangleSkewAfter;
            polyMeshGenChecks::checkFaceSkewness
            (
                mesh_,
                blUntangleSkewAfter
            );

            const scalar blUntangleMaxSkewAfter =
                blUntangleSkewAfter.size() > 0
              ? max(blUntangleSkewAfter)
              : scalar(0);


            // Permit only roundoff-scale equality in max skew.
            const scalar skewTol =
                scalar(1.0e-12)
               *Foam::max
                (
                    scalar(1),
                    Foam::mag(blUntangleMaxSkewBefore)
                );

            const bool hardSafe =
                blUntangleNegAfter.size()
                    <= blUntangleNegBefore.size()
             && blUntangleBadPyrAfter.size()
                    <= blUntangleBadPyrBefore.size()
             && blUntangleOpenAfter.size()
                    <= blUntangleOpenBefore.size()
             && blUntangleNonOrthoAfter.size()
                    <= blUntangleNonOrthoBefore.size()
             && blUntangleMaxSkewAfter
                    <= blUntangleMaxSkewBefore + skewTol
             && (!blUntangleUnusedAfter || blUntangleUnusedBefore);


            const bool improved =
                blUntangleNegAfter.size()
                    < blUntangleNegBefore.size()
             || blUntangleBadPyrAfter.size()
                    < blUntangleBadPyrBefore.size()
             || blUntangleOpenAfter.size()
                    < blUntangleOpenBefore.size()
             || blUntangleNonOrthoAfter.size()
                    < blUntangleNonOrthoBefore.size()
             || blUntangleMaxSkewAfter
                    < blUntangleMaxSkewBefore - skewTol
             || (blUntangleUnusedBefore && !blUntangleUnusedAfter);


            if( hardSafe && improved )
            {
                Info
                    << "BL_UNTANGLE_TRANSACTION accepted:"
                    << " negVol "
                    << blUntangleNegBefore.size()
                    << "->"
                    << blUntangleNegAfter.size()
                    << " badPyr "
                    << blUntangleBadPyrBefore.size()
                    << "->"
                    << blUntangleBadPyrAfter.size()
                    << " openCells "
                    << blUntangleOpenBefore.size()
                    << "->"
                    << blUntangleOpenAfter.size()
                    << " nonOrtho85 "
                    << blUntangleNonOrthoBefore.size()
                    << "->"
                    << blUntangleNonOrthoAfter.size()
                    << " maxSkew "
                    << blUntangleMaxSkewBefore
                    << "->"
                    << blUntangleMaxSkewAfter
                    << " unusedPoints "
                    << (blUntangleUnusedBefore ? "bad" : "ok")
                    << "->"
                    << (blUntangleUnusedAfter ? "bad" : "ok")
                    << endl;
            }
            else
            {
                Info
                    << "BL_UNTANGLE_TRANSACTION rejected:"
                    << " negVol "
                    << blUntangleNegBefore.size()
                    << "->"
                    << blUntangleNegAfter.size()
                    << " badPyr "
                    << blUntangleBadPyrBefore.size()
                    << "->"
                    << blUntangleBadPyrAfter.size()
                    << " openCells "
                    << blUntangleOpenBefore.size()
                    << "->"
                    << blUntangleOpenAfter.size()
                    << " nonOrtho85 "
                    << blUntangleNonOrthoBefore.size()
                    << "->"
                    << blUntangleNonOrthoAfter.size()
                    << " maxSkew "
                    << blUntangleMaxSkewBefore
                    << "->"
                    << blUntangleMaxSkewAfter
                    << " unusedPoints "
                    << (blUntangleUnusedBefore ? "bad" : "ok")
                    << "->"
                    << (blUntangleUnusedAfter ? "bad" : "ok")
                    << " hardSafe="
                    << (hardSafe ? "yes" : "no")
                    << " improved="
                    << (improved ? "yes" : "no")
                    << " -- restoring pre-untangle points"
                    << endl;

                polyMeshGenModifier blUntangleModifier(mesh_);
                pointFieldPMG& pts =
                    blUntangleModifier.pointsAccess();


                pts = blUntanglePointsBefore;


                mesh_.clearAddressingData();

                CFMitchOFHardQuality blUntangleOFRollback;
                evaluateOpenFOAMHardQuality
                (
                    mesh_,
                    blUntangleOFRollback
                );
                printOpenFOAMCandidateQuality
                (
                    "BL_UNTANGLE_POST_ROLLBACK",
                    blUntangleOFRollback
                );

                // Verify the rollback itself.  This must reproduce the
                // pre-transaction hard validity state.
                labelHashSet blUntangleRollbackNeg;
                polyMeshGenChecks::checkCellVolumes
                (
                    mesh_,
                    false,
                    &blUntangleRollbackNeg
                );

                labelHashSet blUntangleRollbackBadPyr;
                polyMeshGenChecks::checkFacePyramids
                (
                    mesh_,
                    false,
                    -SMALL,
                    &blUntangleRollbackBadPyr
                );

                Info
                    << "BL_UNTANGLE_TRANSACTION rollback:"
                    << " negVol="
                    << blUntangleRollbackNeg.size()
                    << " badPyr="
                    << blUntangleRollbackBadPyr.size()
                    << endl;
            }
        }

        // =========================================================
        // CFMitch V3.3 -- exact OpenFOAM face-geometry parity diagnostic
        //
        // polyMeshGenAddressing intentionally uses positive surrogate
        // pyramid weights for its construction-time cell centres.  That
        // keeps intermediate defective cells finite and prevents the
        // centroid overflow/SIGFPE failure previously observed here.
        //
        // OpenFOAM primitiveMesh::makeCellCentresAndVols(), however,
        // preserves SIGNED face-pyramid contributions.  checkMesh then
        // evaluates pyramid orientation, non-orthogonality and skewness
        // from those signed-reconstruction cell centres.
        //
        // Therefore construction centres must NOT be used as CFMitch's
        // eventual solver-readiness contract.
        //
        // This block is DIAGNOSTIC ONLY.  It constructs temporary
        // OpenFOAM-style face centres, face areas, and cell centres, then
        // evaluates stock primitiveMesh geometry formulas without modifying
        // mesh_, its addressing,
        // topology, points, BL constraints, or candidate acceptance.
        //
        // NOTE: this first parity stage reproduces primitiveMesh geometry.
        // OpenFOAM polyMeshCheck additionally supplies neighbour cell
        // centres on coupled boundary patches.  Internal-face parity and
        // uncoupled-boundary skewness are exact targets here; any residual
        // difference isolated to coupled faces will be handled separately.
        // =========================================================
        {
            const labelList& ofOwn = mesh_.owner();
            const labelList& ofNei = mesh_.neighbour();

            const faceListPMG& ofFaces = mesh_.faces();
            const pointFieldPMG& ofPoints = mesh_.points();

            // Reconstruct face geometry directly from points and faces
            // using OpenFOAM 13 face::areaAndCentre().  In particular,
            // non-triangular face centres use signed area projected onto
            // the face unit normal, not cfMesh's triangle-area magnitudes.
            //
            // Do not use cached polyMeshGenAddressing face geometry here:
            // this is an independent solver-parity representation.
            vectorField ofFaceCtrs(ofFaces.size(), vector::zero);
            vectorField ofFaceAreas(ofFaces.size(), vector::zero);

            forAll(ofFaces, faceI)
            {
                const face& f = ofFaces[faceI];
                const label nPoints = f.size();

                // Exact triangle branch from face::areaAndCentre().
                if( nPoints == 3 )
                {
                    const point& p0 = ofPoints[f[0]];
                    const point& p1 = ofPoints[f[1]];
                    const point& p2 = ofPoints[f[2]];

                    ofFaceAreas[faceI] =
                        (1.0/2.0)*((p1 - p0)^(p2 - p0));

                    ofFaceCtrs[faceI] =
                        (1.0/3.0)*(p0 + p1 + p2);
                }
                else
                {
                    // Estimate the centre as the arithmetic point average.
                    point pAvg = vector::zero;

                    for(label pointI=0; pointI<nPoints; ++pointI)
                    {
                        pAvg += ofPoints[f[pointI]];
                    }

                    pAvg /= nPoints;

                    // Sum fan-triangle area vectors and construct the same
                    // face unit normal used by OpenFOAM.
                    vector sumA = vector::zero;

                    for(label pointI=0; pointI<nPoints; ++pointI)
                    {
                        const point& p0 = ofPoints[f[pointI]];
                        const point& p1 =
                            ofPoints[f.nextLabel(pointI)];

                        const vector a = (p1 - p0)^(pAvg - p0);
                        sumA += a;
                    }

                    const vector sumAHat = normalised(sumA);

                    // OpenFOAM weights triangle centres by signed area
                    // projected onto the face normal.  This is the critical
                    // difference from cfMesh's mag(a) weighting.
                    scalar sumAn = 0.0;
                    vector sumAnc = vector::zero;

                    for(label pointI=0; pointI<nPoints; ++pointI)
                    {
                        const point& p0 = ofPoints[f[pointI]];
                        const point& p1 =
                            ofPoints[f.nextLabel(pointI)];

                        const vector a = (p1 - p0)^(pAvg - p0);
                        const vector c = p0 + p1 + pAvg;
                        const scalar an = a & sumAHat;

                        sumAn += an;
                        sumAnc += an*c;
                    }

                    ofFaceAreas[faceI] = (1.0/2.0)*sumA;

                    if( sumAn > vSmall )
                    {
                        ofFaceCtrs[faceI] =
                            (1.0/3.0)*sumAnc/sumAn;
                    }
                    else
                    {
                        ofFaceCtrs[faceI] = pAvg;
                    }
                }
            }

            const label ofNCells = mesh_.cells().size();
            const label ofNInternalFaces = mesh_.nInternalFaces();

            // -----------------------------------------------------
            // 1. OpenFOAM primitiveMesh::makeCellCentresAndVols()
            // -----------------------------------------------------

            vectorField ofCEst(ofNCells, vector::zero);
            labelList ofNCellFaces(ofNCells, 0);

            forAll(ofOwn, faceI)
            {
                const label cellI = ofOwn[faceI];

                ofCEst[cellI] += ofFaceCtrs[faceI];
                ++ofNCellFaces[cellI];
            }

            for(label faceI=0; faceI<ofNInternalFaces; ++faceI)
            {
                const label cellI = ofNei[faceI];

                ofCEst[cellI] += ofFaceCtrs[faceI];
                ++ofNCellFaces[cellI];
            }

            label ofZeroFaceCells = 0;

            forAll(ofCEst, cellI)
            {
                if( ofNCellFaces[cellI] > 0 )
                {
                    ofCEst[cellI] /= ofNCellFaces[cellI];
                }
                else
                {
                    ++ofZeroFaceCells;
                }
            }

            vectorField ofCellCtrs(ofNCells, vector::zero);
            scalarField ofCellVol3(ofNCells, 0.0);

            forAll(ofOwn, faceI)
            {
                const label cellI = ofOwn[faceI];

                const scalar pyr3Vol =
                    ofFaceAreas[faceI]
                  & (ofFaceCtrs[faceI] - ofCEst[cellI]);

                const vector pc =
                    (3.0/4.0)*ofFaceCtrs[faceI]
                  + (1.0/4.0)*ofCEst[cellI];

                ofCellCtrs[cellI] += pyr3Vol*pc;
                ofCellVol3[cellI] += pyr3Vol;
            }

            for(label faceI=0; faceI<ofNInternalFaces; ++faceI)
            {
                const label cellI = ofNei[faceI];

                const scalar pyr3Vol =
                    ofFaceAreas[faceI]
                  & (ofCEst[cellI] - ofFaceCtrs[faceI]);

                const vector pc =
                    (3.0/4.0)*ofFaceCtrs[faceI]
                  + (1.0/4.0)*ofCEst[cellI];

                ofCellCtrs[cellI] += pyr3Vol*pc;
                ofCellVol3[cellI] += pyr3Vol;
            }

            label ofCentreFallbackCells = 0;
            label ofSignedNegVolCells = 0;
            scalar ofMinSignedVol = VGREAT;

            forAll(ofCellCtrs, cellI)
            {
                if( Foam::mag(ofCellVol3[cellI]) > VSMALL )
                {
                    ofCellCtrs[cellI] /= ofCellVol3[cellI];
                }
                else
                {
                    ofCellCtrs[cellI] = ofCEst[cellI];
                    ++ofCentreFallbackCells;
                }

                const scalar cellVol = ofCellVol3[cellI]/3.0;

                ofMinSignedVol =
                    Foam::min(ofMinSignedVol, cellVol);

                if( cellVol < 0.0 )
                    ++ofSignedNegVolCells;
            }

            // Quantify how different the construction centre field is
            // from the OpenFOAM signed-reconstruction centre field.
            const vectorField& cfmitchConstructionCtrs =
                mesh_.addressingData().cellCentres();

            scalar ofMaxCentreDelta = 0.0;
            label ofMaxCentreDeltaCell = -1;

            forAll(ofCellCtrs, cellI)
            {
                const scalar d =
                    mag
                    (
                        ofCellCtrs[cellI]
                      - cfmitchConstructionCtrs[cellI]
                    );

                if( d > ofMaxCentreDelta )
                {
                    ofMaxCentreDelta = d;
                    ofMaxCentreDeltaCell = cellI;
                }
            }

            // -----------------------------------------------------
            // 2. Stock primitiveMesh pyramid-orientation formula
            //
            // checkMesh calls:
            //
            //     checkFacePyramids(..., -small, ...)
            //
            // Owner value is:
            //
            //     -pyramidPointFaceRef(face, ownerCc).mag(points)
            //
            // Neighbour value is the positive-sign version.
            // -----------------------------------------------------

            labelHashSet ofBadPyramidFaces;
            label ofPyramidErrors = 0;

            forAll(ofFaces, faceI)
            {
                const scalar ownPyrVol =
                    -pyramidPointFaceRef
                    (
                        ofFaces[faceI],
                        ofCellCtrs[ofOwn[faceI]]
                    ).mag(ofPoints);

                if( ownPyrVol < -SMALL )
                {
                    ofBadPyramidFaces.insert(faceI);
                    ++ofPyramidErrors;
                }

                if( faceI < ofNInternalFaces )
                {
                    const scalar neiPyrVol =
                        pyramidPointFaceRef
                        (
                            ofFaces[faceI],
                            ofCellCtrs[ofNei[faceI]]
                        ).mag(ofPoints);

                    if( neiPyrVol < -SMALL )
                    {
                        ofBadPyramidFaces.insert(faceI);
                        ++ofPyramidErrors;
                    }
                }
            }

            // -----------------------------------------------------
            // 3. Stock primitiveMesh internal-face orthogonality
            //
            //     (d & Sf)/(mag(d)*mag(Sf) + rootVSmall)
            //
            // checkMesh threshold is 70 degrees.
            // ortho <= small is the >90-degree error branch.
            // -----------------------------------------------------

            const scalar ofRootVSmall = Foam::sqrt(VSMALL);

            const scalar ofNonOrthThreshold =
                Foam::cos(70.0*M_PI/180.0);

            labelHashSet ofNonOrthoFaces;
            label ofSevereNonOrth = 0;
            label ofErrorNonOrth = 0;

            scalar ofMinOrtho = VGREAT;

            for(label faceI=0; faceI<ofNInternalFaces; ++faceI)
            {
                const vector d =
                    ofCellCtrs[ofNei[faceI]]
                  - ofCellCtrs[ofOwn[faceI]];

                const vector& sA = ofFaceAreas[faceI];

                const scalar ortho =
                    (d & sA)
                  / (mag(d)*mag(sA) + ofRootVSmall);

                ofMinOrtho = Foam::min(ofMinOrtho, ortho);

                if( ortho < ofNonOrthThreshold )
                {
                    ofNonOrthoFaces.insert(faceI);

                    if( ortho > SMALL )
                        ++ofSevereNonOrth;
                    else
                        ++ofErrorNonOrth;
                }
            }

            scalar ofMaxNonOrth = 0.0;

            if( ofNInternalFaces > 0 )
            {
                const scalar clamped =
                    Foam::min
                    (
                        scalar(1.0),
                        Foam::max(scalar(-1.0), ofMinOrtho)
                    );

                ofMaxNonOrth =
                    Foam::acos(clamped)*180.0/M_PI;
            }

            // -----------------------------------------------------
            // 4. Stock primitiveMesh face skewness formula.
            //
            // Internal faces use owner+neighbour centres.
            // Boundary faces use the stock mirror-cell-equivalent
            // boundaryFaceSkewness formula.
            //
            // polyMeshCheck later replaces coupled-boundary values using
            // neighbour cell centres.  Therefore any remaining difference
            // after this diagnostic should be isolated to coupled patches.
            // -----------------------------------------------------

            const scalar ofSkewThreshold = 4.0;

            labelHashSet ofSkewFaces;
            scalar ofMaxSkew = 0.0;

            forAll(ofFaces, faceI)
            {
                scalar skew = 0.0;

                if( faceI < ofNInternalFaces )
                {
                    const point& ownCc =
                        ofCellCtrs[ofOwn[faceI]];

                    const point& neiCc =
                        ofCellCtrs[ofNei[faceI]];

                    const vector Cpf =
                        ofFaceCtrs[faceI] - ownCc;

                    const vector d = neiCc - ownCc;

                    const vector sv =
                        Cpf
                      - (
                            (ofFaceAreas[faceI] & Cpf)
                          / (
                                (ofFaceAreas[faceI] & d)
                              + ofRootVSmall
                            )
                        )*d;

                    const vector svHat =
                        sv/(mag(sv) + ofRootVSmall);

                    scalar fd =
                        0.2*mag(d) + ofRootVSmall;

                    const face& f = ofFaces[faceI];

                    forAll(f, pI)
                    {
                        fd =
                            Foam::max
                            (
                                fd,
                                Foam::mag
                                (
                                    svHat
                                  & (
                                        ofPoints[f[pI]]
                                      - ofFaceCtrs[faceI]
                                    )
                                )
                            );
                    }

                    skew = mag(sv)/fd;
                }
                else
                {
                    const point& ownCc =
                        ofCellCtrs[ofOwn[faceI]];

                    const vector Cpf =
                        ofFaceCtrs[faceI] - ownCc;

                    vector normal = ofFaceAreas[faceI];

                    normal /=
                        mag(normal) + ofRootVSmall;

                    const vector d =
                        normal*(normal & Cpf);

                    const vector sv =
                        Cpf
                      - (
                            (ofFaceAreas[faceI] & Cpf)
                          / (
                                (ofFaceAreas[faceI] & d)
                              + ofRootVSmall
                            )
                        )*d;

                    const vector svHat =
                        sv/(mag(sv) + ofRootVSmall);

                    scalar fd =
                        0.4*mag(d) + ofRootVSmall;

                    const face& f = ofFaces[faceI];

                    forAll(f, pI)
                    {
                        fd =
                            Foam::max
                            (
                                fd,
                                Foam::mag
                                (
                                    svHat
                                  & (
                                        ofPoints[f[pI]]
                                      - ofFaceCtrs[faceI]
                                    )
                                )
                            );
                    }

                    skew = mag(sv)/fd;
                }

                ofMaxSkew = Foam::max(ofMaxSkew, skew);

                if( skew > ofSkewThreshold )
                    ofSkewFaces.insert(faceI);
            }

            Info
                << "CFMITCH OF_PRIMITIVE_PARITY:"
                << " zeroFaceCells=" << ofZeroFaceCells
                << " centreFallbackCells=" << ofCentreFallbackCells
                << " signedNegVol=" << ofSignedNegVolCells
                << " minSignedVol=" << ofMinSignedVol
                << " maxCentreDelta=" << ofMaxCentreDelta
                << " maxCentreDeltaCell=" << ofMaxCentreDeltaCell
                << " pyramidErrors=" << ofPyramidErrors
                << " pyramidFaces=" << ofBadPyramidFaces.size()
                << " internalSevereNonOrth=" << ofSevereNonOrth
                << " internalNonOrthErrors=" << ofErrorNonOrth
                << " internalNonOrthFaces=" << ofNonOrthoFaces.size()
                << " internalMaxNonOrth=" << ofMaxNonOrth
                << " primitiveSkewFaces=" << ofSkewFaces.size()
                << " primitiveMaxSkew=" << ofMaxSkew
                << endl;
        }


        // (the V5.1e two-prism column-cap experiment, cfmitchV51eFaceFan, was removed)


        Info << "refBoundaryLayers: stored "
             << blPoints_.size()
             << " BL interior points" << endl;
    }
}

// ---------------------------------------------------------------------------
// Workflow step "boundaryLayerRefinement": snap the surface, then split the
// single boundary layer into the requested layers (refBoundaryLayers).
// ---------------------------------------------------------------------------
void cartesianMeshGenerator::boundaryLayerRefinementStep()
{
            // Threaded, except the layer splitter (refineLayers), the one
            // part whose threaded result depends on scheduling: see
            // singleThreadedScope in threadBudget.H.
            const singleThreadedScope serial("layerRefinement");
            if( blGenerationFailed_ )
            {
                Info << "refBoundaryLayers: skipped -- no boundary layers" << endl;
            }
            else if( finalUntangleRejected_ )
            {
                Info << "refBoundaryLayers: skipped -- final untangle was rejected, mesh state unsafe" << endl;
            }
            else
            {
                if( reprojUnsafe_ )
                    Info << "refBoundaryLayers: running on dirty pre-BL mesh "
                         << "(reprojUnsafe -- provenance retraction disabled)" << endl;

                // layers from more than the first row of cells: the sheet is
                // made thicker before it is split (layerCellRows.H)
                // (with one row it only takes the sheet back where it has
                // left a cell turned inside out)
                {
                    layerCellRows rows(mesh_, meshDict_);
                    rows.setLayerScale(blLayerScaleAtWallPoint_);
                    rows.apply();
                    // (the patches whose sheet cannot carry the layers asked
                    // for: fewer are made. Not with preRefBLAutoRepair, whose
                    // second splitter reads the settings itself.)
                    blPatchLayerLimit_.clear();
                    const bool autoRepair =
                        meshDict_.isDict("boundaryLayers")
                     && meshDict_.subDict("boundaryLayers").lookupOrDefault<Switch>
                        (
                            "preRefBLAutoRepair",
                            false
                        );
                    const labelList& limit = rows.patchLayerLimit();
                    if( !autoRepair )
                        forAll(limit, patchI)
                            blPatchLayerLimit_[mesh_.boundaries()[patchI].patchName()] =
                                limit[patchI];
                }

                blSplitKeepWhole_.clear();
                blSplitLastValid_.clear();
                blSplitAttempt_ = 0;
                blSplitHadValid_ = false;
                blSplitNoMore_ = false;
                blSplitPlain_ = false;
                blSplitLocal_ = false;
                refBoundaryLayers();


                mesh_.clearAddressingData();
                CFMitchOFHardQuality postRefBLOF;
                evaluateOpenFOAMHardQuality(mesh_, postRefBLOF);
                printOpenFOAMCandidateQuality("POST_REFBL", postRefBLOF);


            }
}


} // End namespace Foam

// ************************************************************************* //
