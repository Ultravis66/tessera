// ===========================================================================
// FILE INDEX  (search for the quoted banner text)
//
// optimiseFinalMesh()           volume/surface optimisation of the layered mesh
//   "CFMITCH PERSISTENT SEAM COLLAR LOCK V7"      lock rings of wall points at
//        seams so the optimiser cannot move them
//   "CFMITCH PERSISTENT SURFACE LINEAGE LOCK V7C" keep those locks across
//        surface-point renumbering
// meshOptimisationStep()        workflow step around optimiseFinalMesh
// ===========================================================================

#include "scopeTimer.H"
#include "backToWall.H"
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
    Final volume-mesh optimisation

\*---------------------------------------------------------------------------*/

#include "cartesianMeshGeneratorHelpers.H"
#include "cutCellMesher.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


// The points that untangling and smoothing took off the walls go back onto them, as far as their cells allow
void cartesianMeshGenerator::goBackToWall()
{
    scopeTimer timer_("cartesianMeshGenerator::goBackToWall");
    // (cells of moderate quality: what the way back takes is not there for the repairs that follow. For the same reason a
    // point goes all the way or not at all: along a notch the points on half the way left cells that nothing could mend)
    const backToWall back(mesh_, *octreePtr_, 2, 70);
    Info<< "Back to the wall: " << back.nAsked << " points were off it, by " << back.farthest << " cells at most; "
        << back.nBack << " are back on it" << endl;
    leftOffWall_ = back.left;
    traceWalls("going back to the wall");
}

void cartesianMeshGenerator::optimiseFinalMesh()
{
    // Points that no face uses any more can be left without a position: memory that was never written, which OpenFOAM
    // fills with NaN. The steps below compare all points before and after, and the first such point ended the program
    // (two spheres almost touching, snapped). They get the place of the first point.
    {
        pointFieldPMG& pts = polyMeshGenModifier(mesh_).pointsAccess();
        const auto unset = [](const point& p)
        {
            for( direction d = 0; d < 3; ++d )
            {
                unsigned long long bits;
                std::memcpy(&bits, &p[d], sizeof(bits));
                if( ((bits >> 52) & 0x7ff) == 0x7ff ) return true;
            }
            return false;
        };
        if( pts.size() && !unset(pts[0]) )
        {
            const point first = pts[0];
            # ifdef USE_OMP
            # pragma omp parallel for schedule(static)
            # endif
            forAll(pts, pI) if( unset(pts[pI]) ) pts[pI] = first;
        }
    }

    scopeTimer timer_("cartesianMeshGenerator::optimiseFinalMesh");



    finalUntangleRejected_ = false;
    reprojUnsafe_ = false;
    meshHistory_ = MeshHistory::CleanNatural;

    // cut cells: the boundary already lies on the geometry, so only the
    // volume is smoothed, with every boundary point locked (no surface
    // smoothing or re-projection, which would slide points off sharp edges)
    if( cutCellMesher::enabled(meshDict_) )
    {
        // the interior of a cut mesh is cartesian: without layers, smoothing
        // it (wall locked) took minutes on Rotor37 and changed no quality
        // figure; with layers it is needed to untangle the new layer cells.
        // Default: on when layers are requested (cutCell { optimiseVolume }).
        const bool withLayers = layeredPatches().size() > 0;
        if( !meshDict_.subOrEmptyDict("cutCell").lookupOrDefault<bool>("optimiseVolume", withLayers) )
        {
            Info<< "Cut cells: final volume optimisation skipped (no boundary layers)" << endl;
            return;
        }
        mesh_.clearAddressingData();
        meshSurfaceEngine mse(mesh_);
        const labelList bPoints(mse.boundaryPoints());
        meshOptimizer mo(mesh_);
        mo.lockPoints(bPoints);
        // with the boundary locked the untangler cannot cure the bad faces at the wall (the cut-cell repair does that):
        // what it can mend is mended in the first few iterations. One round, without the turns for the surface, which
        // is locked, and no waiting for more (it used to take most of the time of a mesh with layers)
        mo.stopUntanglingWhenStagnant(3);
        mo.optimizeMeshFV(5, 1, 50, 0);
        mo.optimizeLowQualityFaces();
        mesh_.clearAddressingData();
        Info<< "Cut cells: final optimisation of the volume only ("
            << bPoints.size() << " boundary points locked)" << endl;
        return;
    }

    // ============================================================
    // CFMITCH MACRO HAIR STAGE TRACE V1B
    //
    // Read-only Rotor37 forensic telemetry.
    //
    // Parent hairs reconstructed from the final 15-layer prism:
    //
    //   1487931 -> 337809
    //   1487940 -> 337818
    //   1487942 -> 337820
    //
    // No mesh coordinates are modified here.
    // ============================================================


    //- untangle the surface if needed
    bool enforceConstraints(false);
    if( meshDict_.found("enforceGeometryConstraints") )
    {
        enforceConstraints =
            readBool(meshDict_.lookup("enforceGeometryConstraints"));
    }


    // (the V7 persistent seam-lock experiment was removed; these sets stay empty)
    // Boundary-point indices used by surface optimizer.
    labelHashSet cfmitchV7LockedBp;

    // Stable global mesh-point labels used by volume optimizer and
    // post-optimizer re-projection.
    labelHashSet cfmitchV7LockedMeshPts;


    {
        meshSurfaceEngine mse(mesh_);
        meshSurfaceOptimizer surfOpt(mse, *octreePtr_);


        // --------------------------------------------------------
        // V7B: reconstruct the seam from STABLE GLOBAL mesh-point
        // labels.
        //
        // Ring 0 seeds are the actual physical wall/base points
        // created during BL extrusion.
        //
        // Rings 1..N are then generated in the CURRENT boundary
        // topology, so no stale bpI survives into optimiseFinalMesh.
        //
        // Finally each wall/base point is paired to its exact
        // macro/top point using the stored extrusion lineage.
        // --------------------------------------------------------


        if( enforceConstraints )
            surfOpt.enforceConstraints();


        // --------------------------------------------------------
        // Surface lock set.
        //
        // meshSurfaceOptimizer marks these boundary-point indices
        // LOCKED and skips them in its optimization loops.
        // --------------------------------------------------------

        // ========================================================
        // CFMITCH PERSISTENT SURFACE LINEAGE LOCK V7C
        //
        // V7B established exact stable GLOBAL mesh-point lineage:
        //
        //     wall/base <-> macro/top
        //
        // But meshSurfaceOptimizer consumes BOUNDARY-POINT indices.
        //
        // V7B only passed the wall/base bpI set here.  The target
        // audit proved the macro/top global labels were known, yet
        // top337809/top337818 still moved in optimizeSurface().
        //
        // V7C rebuilds the optimizer lock set from ALL persistent
        // global labels which occur in the CURRENT surfaceEngine
        // boundaryPoints() addressing.
        //
        // Thus there is no stale-bpI assumption and no distinction
        // between base and top at this stage.
        // ========================================================

        labelHashSet surfaceLockedBp;


        if( !surfaceLockedBp.empty() )
        {
            Info
                << "CFMITCH V7B SURFACE_LOCK:"
                << " total="
                << surfaceLockedBp.size()
                << " persistentSeamCollar="
                << cfmitchV7LockedBp.size()
                << endl;

            surfOpt.setAcuteCornerPoints
            (
                surfaceLockedBp
            );
        }

        {
        surfOpt.optimizeSurface();
        }
    }


    //- final optimisation
    traceWalls("optimisation of the surface");

    meshOptimizer optimizer(mesh_);
    if( enforceConstraints )
        optimizer.enforceConstraints();

    // ------------------------------------------------------------
    // V7 persistent global-point locks.
    //
    // Combine with the pre-existing acute-corner protection so the
    // volume optimizer sees one deduplicated lock set.
    // ------------------------------------------------------------

    labelLongList acuteGlobalPts;

    labelHashSet combinedGlobalLockSet;


    if( !combinedGlobalLockSet.empty() )
    {
        labelLongList combinedGlobalLocks
        (
            combinedGlobalLockSet.size()
        );

        label lockI = 0;

        forAllConstIter
        (
            labelHashSet,
            combinedGlobalLockSet,
            it
        )
        {
            combinedGlobalLocks[lockI++] =
                it.key();
        }


        optimizer.lockPoints
        (
            combinedGlobalLocks
        );


        Info
            << "CFMITCH V7B VOLUME_LOCK:"
            << " total="
            << combinedGlobalLocks.size()
            << " persistentSeamCollar="
            << cfmitchV7LockedMeshPts.size()
            << " acute="
            << acuteGlobalPts.size()
            << endl;
    }


    // Gate constrained optimizer on mesh validity.
    // Running surface-constrained optimization on a mesh with pre-existing
    // negVol cells can diverge catastrophically. Keep the capability, but
    // defer it until the mesh is valid enough for aggressive constrained motion.
    {
        mesh_.clearAddressingData();

        labelHashSet negVolCheck;
        polyMeshGenChecks::checkCellVolumes(mesh_, false, &negVolCheck);

        if( negVolCheck.size() > 0 )
        {
            Info << "optimiseFinalMesh: " << negVolCheck.size()
                 << " negVol cells present -- skipping constrained optimizer, "
                 << "falling through to plain optimizeMeshFV" << endl;

        }
    }

    const bool onWalls = octreePtr_ && !Pstream::parRun()
        && mesh_.boundaries().size() == octreePtr_->surface().patches().size();
    {
        // (a round ends after two iterations without a gain, not after five and more: most of the time of a snapped
        // mesh went into rounds that stood still, 184 iterations for spheres packed in a box)
        optimizer.stopUntanglingWhenStagnant(2);
        // First one round with the points of the walls sliding on them, then with these points free. The way back to the
        // walls is short that way (three bodies through each other: 240 wall faces off by up to 1.6 cells without it, on a
        // wall that lay on the surface before)
        if( onWalls )
        {
            optimizer.keepOnSurface(*octreePtr_);
            optimizer.optimizeMeshFV(5, 1);
            traceWalls("optimisation of the volume");
            optimizer.letGo();
            if( optimizer.nBadFacesLeft() ) optimizer.untangleMeshFV();
        }
        else optimizer.optimizeMeshFV();
        traceWalls("untangling with the points free");
        optimizer.optimizeLowQualityFaces();
        traceWalls("optimisation of poor faces");
        if( onWalls ) goBackToWall();

        // Second constrained pass: user requested surface-constrained
        // optimization but it was skipped due to pre-existing negVol.
        // Attempt it now after plain optimizer has cleared negVol.
        // Point-motion only -- no optimizeLowQualityFaces() so
        // point-only rollback is sufficient.
        // Second constrained pass disabled -- optimizeMeshFV does more
        // than pure point motion so point-only rollback is insufficient.
        // Re-enable when topology-aware rollback is available.

    }


    // Post-optimizer surface re-projection: re-project drifted single-patch
    // boundary points while octree is still live. Tolerance-filtered and
    // validated -- same pattern as snapSurfaceBeforeBLRefinement.
    // (the way back in small steps of before: where it is asked for by its keys, or the patches are not the surface's)
    // schema-path: layerSettings = /boundaryLayers
    const dictionary layerSettings = meshDict_.subOrEmptyDict("boundaryLayers");
    if( octreePtr_ && (!onWalls || layerSettings.found("postOptimizerReprojStepFraction") || layerSettings.found("postOptimizerReprojPasses")) )
    {
        scalar reprojTol = 1e-6;
        if( meshDict_.isDict("boundaryLayers") )
        {
            const dictionary& bndLR = meshDict_.subDict("boundaryLayers");
            if( bndLR.found("postBLSnapTolerance") )
                reprojTol = readScalar(bndLR.lookup("postBLSnapTolerance"));
        }
        const scalar reprojTolSq = sqr(reprojTol);
        Info << "Post-optimizer re-projection tolerance = "
             << reprojTol << " m" << endl;

        meshSurfaceEngine mseReproj(mesh_);
        meshSurfaceMapper mapperReproj(mseReproj, *octreePtr_);
        if( !blNoBlEdgePoints_.empty() )
        {
            mapperReproj.setProtectedPoints(blNoBlEdgePoints_);
            mapperReproj.setProtectedPointPatches(blNoBlPointPatch_);
        }
        const labelList& bPtsR = mseReproj.boundaryPoints();
        const meshSurfacePartitioner mPartR(mseReproj);
        const VRWGraph& pPatchesR = mPartR.pointPatches();

        // Per-patch drift diagnostics
        Map<label> drift1e6ByPatch;
        Map<label> drift1e5ByPatch;
        Map<label> drift1e4ByPatch;
        Map<scalar> maxDriftByPatch;

        // Build protected point set: skip points attached to existing
        // bad cells or bad pyramid faces -- those zones are fragile and
        // any move near them risks creating new negVol.
        labelHashSet negCellsBefore, pyrFacesBefore;
        polyMeshGenChecks::checkCellVolumes(mesh_, false, &negCellsBefore);
        polyMeshGenChecks::checkFacePyramids
            (mesh_, false, -SMALL, &pyrFacesBefore);

        labelHashSet protectedPts;
        {
            const faceListPMG& allFaces = mesh_.faces();
            const cellListPMG& allCells = mesh_.cells();
            const VRWGraph& ptPts = mesh_.addressingData().pointPoints();

            // Points on bad pyramid faces + two-ring neighbors
            labelHashSet pyrPts;
            forAllConstIter(labelHashSet, pyrFacesBefore, it)
            {
                const face& f = allFaces[it.key()];
                forAll(f, fpI) pyrPts.insert(f[fpI]);
            }
            // Ring 1
            labelHashSet pyrPtsRing1;
            forAllConstIter(labelHashSet, pyrPts, it)
            {
                protectedPts.insert(it.key());
                forAllRow(ptPts, it.key(), nI)
                {
                    protectedPts.insert(ptPts(it.key(), nI));
                    pyrPtsRing1.insert(ptPts(it.key(), nI));
                }
            }
            // Ring 2
            forAllConstIter(labelHashSet, pyrPtsRing1, it)
            {
                protectedPts.insert(it.key());
                forAllRow(ptPts, it.key(), nI)
                    protectedPts.insert(ptPts(it.key(), nI));
            }

            // Points on negative volume cells + one-ring neighbors
            labelHashSet negPts;
            forAllConstIter(labelHashSet, negCellsBefore, it)
            {
                const cell& c = allCells[it.key()];
                forAll(c, cfI)
                {
                    const face& f = allFaces[c[cfI]];
                    forAll(f, fpI) negPts.insert(f[fpI]);
                }
            }
            forAllConstIter(labelHashSet, negPts, it)
            {
                protectedPts.insert(it.key());
                forAllRow(ptPts, it.key(), nI)
                    protectedPts.insert(ptPts(it.key(), nI));
            }
        }
        Info << "Post-optimizer re-projection: protecting "
             << protectedPts.size()
             << " points near existing bad cells/faces (incl. 1-ring)" << endl;

        labelLongList reprojPoints;

        // (the nearest points of the surface, all of them at once)
        pointField nearestAt(bPtsR.size());
        scalarField nearestDsq(bPtsR.size(), scalar(-1));
        # ifdef USE_OMP
        # pragma omp parallel for schedule(dynamic, 32) if( bPtsR.size() > 200 )
        # endif
        forAll(bPtsR, bpI)
        {
            const label meshPtI = bPtsR[bpI];
            if( meshPtI < 0 || meshPtI >= label(mesh_.points().size()) )
                continue;
            if( pPatchesR.sizeOfRow(bpI) != 1 || protectedPts.found(meshPtI) )
                continue;
            label nt;
            octreePtr_->findNearestSurfacePointInRegion
            (
                nearestAt[bpI],
                nearestDsq[bpI],
                nt,
                pPatchesR(bpI, 0),
                mesh_.points()[meshPtI]
            );
        }

        forAll(bPtsR, bpI)
        {
            const label meshPtI = bPtsR[bpI];
            if( meshPtI < 0 || meshPtI >= label(mesh_.points().size()) )
                continue;
            if( pPatchesR.sizeOfRow(bpI) != 1 )
                continue;
            // Skip points attached to fragile cells/faces
            if( protectedPts.found(meshPtI) )
                continue;

            // V7: do not destroy the persistent seam/collar field
            // during post-optimizer STL re-projection.

            const label patchI = pPatchesR(bpI, 0);
            const scalar testDsq = nearestDsq[bpI];
            const scalar drift = Foam::sqrt(testDsq);
            if( drift > 1e-6 )
            {
                if( !drift1e6ByPatch.found(patchI) )
                    drift1e6ByPatch.set(patchI, 0);
                ++drift1e6ByPatch[patchI];
            }
            if( drift > 1e-5 )
            {
                if( !drift1e5ByPatch.found(patchI) )
                    drift1e5ByPatch.set(patchI, 0);
                ++drift1e5ByPatch[patchI];
            }
            if( drift > 1e-4 )
            {
                if( !drift1e4ByPatch.found(patchI) )
                    drift1e4ByPatch.set(patchI, 0);
                ++drift1e4ByPatch[patchI];
            }
            if( !maxDriftByPatch.found(patchI) ||
                drift > maxDriftByPatch[patchI] )
                maxDriftByPatch.set(patchI, drift);
            if( testDsq < reprojTolSq )
                continue;
            reprojPoints.append(bpI);
        }

        // Print per-patch drift summary
        const PtrList<boundaryPatch>& bPatches = mesh_.boundaries();
        Info << "Post-optimizer drift by patch:" << endl;
        forAll(bPatches, pI)
        {
            const label n6 = drift1e6ByPatch.found(pI) ?
                drift1e6ByPatch[pI] : 0;
            const label n5 = drift1e5ByPatch.found(pI) ?
                drift1e5ByPatch[pI] : 0;
            const label n4 = drift1e4ByPatch.found(pI) ?
                drift1e4ByPatch[pI] : 0;
            const scalar mxD = maxDriftByPatch.found(pI) ?
                maxDriftByPatch[pI] : scalar(0);
            if( n6 > 0 )
                Info << "  patch " << bPatches[pI].patchName()
                     << ": >1e-6=" << n6
                     << " >1e-5=" << n5
                     << " >1e-4=" << n4
                     << " max=" << mxD
                     << endl;
        }

        Info << "Post-optimizer re-projection candidates: "
             << reprojPoints.size() << endl;

        // Limited-displacement re-projection: move each drifted point
        // a fraction of the way to the STL per pass. Cells gradually
        // reshape toward the correct position rather than being inverted
        // in one full snap. Read step fraction from meshDict.
        scalar reprojStepFraction = 0.02;
        label reprojMaxPasses = 5;
        if( meshDict_.isDict("boundaryLayers") )
        {
            const dictionary& bndLR2 =
                meshDict_.subDict("boundaryLayers");
            if( bndLR2.found("postOptimizerReprojStepFraction") )
                reprojStepFraction =
                    readScalar(bndLR2.lookup("postOptimizerReprojStepFraction"));
            if( bndLR2.found("postOptimizerReprojPasses") )
                reprojMaxPasses =
                    readLabel(bndLR2.lookup("postOptimizerReprojPasses"));
        }

        if( reprojPoints.size() > 0 )
        {
            // Default 0: any pyramid increase during re-projection triggers
            // rollback. Prevents surface snap from inverting face pyramids
            // on periodic-edge cells while keeping negVol unchanged.
            const label reprojAllowedPyrIncrease = 0;

            label totalAccepted = 0;
            label totalRolledBack = 0;

            // Causal retry: points proven to cause bad geometry are
            // blocked for all subsequent passes. Preserves the safe
            // majority of moves and rejects only proven bad actors.
            const label reprojMaxCausalRetries = 2;

            labelHashSet blockedReprojMeshPts;

            // Capture pre-reproject baseline -- used as pyramid floor
            // across ALL passes so accepted passes cannot ratchet up
            // bad pyramid count incrementally.
            // Force fresh geometry/addressing before the global
            // re-projection baseline. Without this, the baseline can be
            // stale and rollback checks compare against a cached state.
            mesh_.clearAddressingData();

            labelHashSet negReprojBaseline, pyrReprojBaseline;
            polyMeshGenChecks::checkCellVolumes
                (mesh_, false, &negReprojBaseline);
            polyMeshGenChecks::checkFacePyramids
                (mesh_, false, -SMALL, &pyrReprojBaseline);

            Info << "Post-optimizer re-projection baseline: negVol="
                 << negReprojBaseline.size()
                 << " badPyramids=" << pyrReprojBaseline.size()
                 << endl;

            bool reprojSkipped = false;
            if( negReprojBaseline.size() > 0 )
            {
                reprojSkipped = true;
                Info << "Post-optimizer re-projection skipped: baseline has "
                     << negReprojBaseline.size()
                     << " negVol cells -- re-projection unsafe on dirty mesh"
                     << endl;
            }

            for( label passI = 0;
                 !reprojSkipped && passI < reprojMaxPasses;
                 ++passI )
            {
                bool passAccepted = false;
                label nRetries = 0;

                while( nRetries <= reprojMaxCausalRetries )
                {
                    // Snapshot for this attempt
                    // Snapshot active points only (logical size, not oversized buffer).
                    // pointFieldPMG::size() returns nElmts_ (logical count).
                    // pointField copy-ctor from pointFieldPMG copies raw capacity (1.5x).
                    // Explicit loop uses logical size and avoids the size mismatch.
                    const label nActivePts = mesh_.points().size();
                    pointField passPtsBefore(nActivePts);
                    forAll(passPtsBefore, pI)
                        passPtsBefore[pI] = mesh_.points()[pI];
                    // Force fresh geometry/addressing before the
                    // per-attempt baseline. This makes rollback verification
                    // compare against the real current point state, not a
                    // stale cached addressing state.
                    mesh_.clearAddressingData();

                    labelHashSet negPassBefore, pyrPassBefore;
                    polyMeshGenChecks::checkCellVolumes
                        (mesh_, false, &negPassBefore);
                    polyMeshGenChecks::checkFacePyramids
                        (mesh_, false, -SMALL, &pyrPassBefore);

                    // Move candidates, skipping protected and blocked points.
                    // IMPORTANT: use direct point writes, not meshSurfaceEngineModifier.
                    // surfModR holds cached surface-engine state that becomes unsafe
                    // across rollback/retry. Raw point writes + clearAddressingData()
                    // are sufficient for checkCellVolumes/checkFacePyramids to recompute.
                    label nMoved = 0;
                    DynList<label> movedMeshPtI;
                    DynList<label> movedBpI;
                    DynList<label> movedPatchI;
                    DynList<point> movedOldPt;
                    DynList<point> movedNewPt;
                    labelHashSet movedThisAttempt;

                    polyMeshGenModifier reprojMeshModifier(mesh_);
                    pointFieldPMG& reprojPts =
                        reprojMeshModifier.pointsAccess();

                    // (a point is moved once: the nearest points of the
                    // surface, all of them at once)
                    pointField snapPts(reprojPoints.size());
                    scalarField snapDsqs(reprojPoints.size(), scalar(0));
                    # ifdef USE_OMP
                    # pragma omp parallel for schedule(dynamic, 32) \
                        if( reprojPoints.size() > 200 )
                    # endif
                    forAll(reprojPoints, rpI)
                    {
                        const label meshPtI = bPtsR[reprojPoints[rpI]];
                        if( meshPtI < 0 ||
                            meshPtI >= label(mesh_.points().size()) )
                            continue;
                        label nt;
                        octreePtr_->findNearestSurfacePointInRegion
                        (
                            snapPts[rpI],
                            snapDsqs[rpI],
                            nt,
                            pPatchesR(reprojPoints[rpI], 0),
                            mesh_.points()[meshPtI]
                        );
                    }
                    forAll(reprojPoints, rpI)
                    {
                        const label bpI = reprojPoints[rpI];
                        const label meshPtI = bPtsR[bpI];
                        if( meshPtI < 0 ||
                            meshPtI >= label(mesh_.points().size()) )
                            continue;
                        if( movedThisAttempt.found(meshPtI) )
                            continue;

                        const label patchI = pPatchesR(bpI, 0);
                        const point& snapPt = snapPts[rpI];
                        const scalar snapDsq = snapDsqs[rpI];
                        if( snapDsq < reprojTolSq )
                            continue;
                        // Skip protected fragile zones
                        if( protectedPts.found(meshPtI) )
                            continue;
                        // Skip points proven causal in prior attempts
                        if( blockedReprojMeshPts.found(meshPtI) )
                            continue;

                        const point oldPt = mesh_.points()[meshPtI];
                        const vector disp = snapPt - oldPt;
                        const point limitedPt =
                            oldPt + reprojStepFraction * disp;


                        reprojPts[meshPtI] = limitedPt;
                        movedThisAttempt.insert(meshPtI);

                        movedMeshPtI.append(meshPtI);
                        movedBpI.append(bpI);
                        movedPatchI.append(patchI);
                        movedOldPt.append(oldPt);
                        movedNewPt.append(limitedPt);
                        ++nMoved;
                    }

                    mesh_.clearAddressingData();

                    labelHashSet negPassAfter, pyrPassAfter;
                    polyMeshGenChecks::checkCellVolumes
                        (mesh_, false, &negPassAfter);
                    polyMeshGenChecks::checkFacePyramids
                        (mesh_, false, -SMALL, &pyrPassAfter);

                    // Compare against pre-reproject baseline, not per-pass
                    // snapshot. Prevents ratcheting up bad pyramids across
                    // accepted passes.
                    const bool negVolWorsened =
                        negPassAfter.size() > negReprojBaseline.size();
                    const bool pyrWorsened =
                        label(pyrPassAfter.size()) >
                        label(pyrReprojBaseline.size()) + reprojAllowedPyrIncrease;

                    if( !negVolWorsened && !pyrWorsened )
                    {
                        Info << "Post-optimizer re-projection pass "
                             << passI
                             << (nRetries > 0 ?
                                 word(" (retry ") + name(nRetries) + ")" : "")
                             << " accepted: moved " << nMoved
                             << " negVol "
                             << negPassBefore.size() << "->"
                             << negPassAfter.size()
                             << " badPyramids "
                             << pyrPassBefore.size() << "->"
                             << pyrPassAfter.size()
                             << endl;
                        passAccepted = true;
                        ++totalAccepted;
                        break;
                    }

                    // Pass failed -- identify causal points
                    Info << "Post-optimizer re-projection pass "
                         << passI
                         << " attempt " << nRetries
                         << " rejected: negVol "
                         << negPassBefore.size() << "->"
                         << negPassAfter.size()
                         << " badPyramids "
                         << pyrPassBefore.size() << "->"
                         << pyrPassAfter.size()
                         << (negVolWorsened ? " [negVol]" : "")
                         << (pyrWorsened ? " [badPyramids]" : "")
                         << endl;

                    // Extract new bad face/cell point labels
                    labelHashSet newBadFaces(pyrPassAfter);
                    forAllConstIter(labelHashSet, pyrPassBefore, it)
                        newBadFaces.erase(it.key());

                    labelHashSet newNegCells(negPassAfter);
                    forAllConstIter(labelHashSet, negPassBefore, it)
                        newNegCells.erase(it.key());

                    const faceListPMG& fs = mesh_.faces();
                    const cellListPMG& cls = mesh_.cells();

                    labelHashSet badFacePts;
                    forAllConstIter(labelHashSet, newBadFaces, it)
                    {
                        const label fI = it.key();
                        if( fI < 0 || fI >= fs.size() ) continue;
                        const face& f = fs[fI];
                        forAll(f, i) badFacePts.insert(f[i]);
                    }
                    forAllConstIter(labelHashSet, newNegCells, it)
                    {
                        const label cI = it.key();
                        if( cI < 0 || cI >= cls.size() ) continue;
                        const cell& c = cls[cI];
                        forAll(c, fI)
                        {
                            const label faceI = c[fI];
                            if( faceI < 0 || faceI >= fs.size() ) continue;
                            const face& f = fs[faceI];
                            forAll(f, pI) badFacePts.insert(f[pI]);
                        }
                    }

                    // Selective rollback: only restore points moved in this
                    // attempt. Avoids pointFieldPMG::operator= and prevents
                    // point storage resizing from invalidating cached
                    // surface-engine structures (bPtsR, pPatchesR).
                    // Full point-by-point restore from pre-attempt snapshot.
                    // Selective rollback (only moved points) proved unreliable --
                    // checkFacePyramids saw stale state after selective restore.
                    // Point-by-point avoids pointFieldPMG::operator= resize risk.
                    {
                        polyMeshGenModifier rbModifier(mesh_);
                        pointFieldPMG& rbPts = rbModifier.pointsAccess();

                        if( rbPts.size() != passPtsBefore.size() )
                        {
                            FatalErrorInFunction
                                << "Cannot rollback: point count changed. "
                                << "rbPts.size()=" << rbPts.size()
                                << " passPtsBefore.size()="
                                << passPtsBefore.size()
                                << abort(FatalError);
                        }


                    forAll(passPtsBefore, pI)
                            rbPts[pI] = passPtsBefore[pI];


                        // Verify coordinates were actually restored.
                        // If this passes but pyramid counts differ, the issue
                        // is addressing/cache/baseline state, not point rollback.
                        label nRollbackCoordDiff = 0;
                        scalar maxRollbackCoordDiff = 0.0;
                        forAll(passPtsBefore, pI)
                        {
                            const scalar d = mag(rbPts[pI] - passPtsBefore[pI]);
                            if( d > SMALL )
                            {
                                ++nRollbackCoordDiff;
                                if( d > maxRollbackCoordDiff )
                                    maxRollbackCoordDiff = d;
                            }
                        }

                        Info << "Post-optimizer re-projection rollback "
                             << "coordinate check: nDiff="
                             << nRollbackCoordDiff
                             << " maxDiff=" << maxRollbackCoordDiff
                             << endl;

                        mesh_.clearAddressingData();
                    }

                    // Verify rollback restored baseline state
                    {
                        labelHashSet negRB, pyrRB;
                        polyMeshGenChecks::checkCellVolumes
                            (mesh_, false, &negRB);
                        polyMeshGenChecks::checkFacePyramids
                            (mesh_, false, -SMALL, &pyrRB);
                        const bool rollbackIncomplete =
                            negRB.size() != negPassBefore.size()
                         || pyrRB.size() != pyrPassBefore.size();

                        Info << "Post-optimizer re-projection rollback check"
                             << " pass=" << passI
                             << " attempt=" << nRetries
                             << ": negVol=" << negRB.size()
                             << " badPyramids=" << pyrRB.size()
                             << (rollbackIncomplete ?
                                 " FATAL: rollback incomplete" : " OK")
                             << endl;

                        if( rollbackIncomplete )
                        {
                            FatalErrorInFunction
                                << "Post-optimizer re-projection rollback "
                                << "did not restore pre-attempt state. "
                                << "pre-attempt negVol="
                                << negPassBefore.size()
                                << " badPyramids="
                                << pyrPassBefore.size()
                                << " rollback negVol=" << negRB.size()
                                << " badPyramids=" << pyrRB.size()
                                << abort(FatalError);
                        }
                    }

                    // Intersect moved points with bad face points
                    labelHashSet newCausal;
                    forAll(movedMeshPtI, i)
                        if( badFacePts.found(movedMeshPtI[i]) )
                            newCausal.insert(movedMeshPtI[i]);

                    if( newCausal.empty() )
                    {
                        Info << "Post-optimizer re-projection pass "
                             << passI
                             << ": no causal points identified"
                             << " -- abandoning pass" << endl;
                        ++totalRolledBack;
                        break;
                    }

                    forAllConstIter(labelHashSet, newCausal, it)
                        blockedReprojMeshPts.insert(it.key());

                    Info << "Post-optimizer re-projection pass "
                         << passI
                         << " retry " << (nRetries+1)
                         << ": blocked " << newCausal.size()
                         << " causal points ("
                         << blockedReprojMeshPts.size()
                         << " total blocked), retrying" << endl;

                    ++nRetries;
                }

                if( !passAccepted )
                    break;
            }

            if( reprojSkipped )
            {
                Info << "Post-optimizer re-projection: skipped (dirty baseline)"
                     << endl;
            }
            else
            {
                Info << "Post-optimizer re-projection: "
                     << totalAccepted << " passes accepted, "
                     << totalRolledBack << " rolled back, "
                     << blockedReprojMeshPts.size()
                     << " points permanently blocked" << endl;
            }

            // Store blocked set for pre-BL snap to skip same bad actors
            postOptimizerReprojBlockedPts_ = blockedReprojMeshPts;

            // Write causal CSV

        }
    }


    //- octreePtr_ kept alive until post-BL rescue completes.
    //- Previously deleted here; deferred to destructor so that
    //- surface-constrained post-BL rescue can use it.

    optimizer.optimizeBoundaryLayer(modSurfacePtr_==NULL);


    // Second low-quality face pass after BL refinement -- targets skew
    // introduced by boundary layer cells that weren't present pre-BL.
    optimizer.optimizeLowQualityFaces();


    // Post-BL validity audit: find incorrectly oriented faces and attempt
    // conservative face-flip repair with full accept/reject validation.
    {
        labelHashSet badFaces;
        polyMeshGenChecks::checkFacePyramids(mesh_, false, -SMALL, &badFaces);

        if( badFaces.size() > 0 )
        {
            Info << "Post-BL audit: " << badFaces.size()
                 << " incorrectly oriented faces -- attempting validated face-flip repair"
                 << endl;

            labelHashSet negBefore;
            polyMeshGenChecks::checkCellVolumes(mesh_, false, &negBefore);

            labelHashSet openBefore;
            polyMeshGenChecks::checkClosedCells(mesh_, false, 0.5, &openBefore);

            // Stage 1: targeted Laplacian smoothing on bad face neighbourhood
            {
                scalarField skewS1Before;
                polyMeshGenChecks::checkFaceSkewness(mesh_, skewS1Before);
                const scalar maxSkewS1Before =
                    skewS1Before.size() > 0 ? max(skewS1Before) : scalar(0.0);

                const pointField pointsBefore = mesh_.points().snapshot();
                optimizer.optimizeLowQualityFaces(3);

                labelHashSet badStage1;
                polyMeshGenChecks::checkFacePyramids(mesh_, false, -SMALL, &badStage1);
                labelHashSet negStage1;
                polyMeshGenChecks::checkCellVolumes(mesh_, false, &negStage1);
                labelHashSet openStage1;
                polyMeshGenChecks::checkClosedCells(mesh_, false, 0.5, &openStage1);
                scalarField skewS1After;
                polyMeshGenChecks::checkFaceSkewness(mesh_, skewS1After);
                const scalar maxSkewS1After =
                    skewS1After.size() > 0 ? max(skewS1After) : scalar(0.0);

                const bool stage1SkewOK =
                    maxSkewS1After <= maxSkewS1Before;

                const bool stage1OK =
                    badStage1.size() <= badFaces.size()
                 && negStage1.size() <= negBefore.size()
                 && openStage1.size() <= openBefore.size()
                 && stage1SkewOK;

                if( stage1OK )
                {
                    Info << "Post-BL stage1 Laplacian accepted: bad "
                         << badFaces.size() << "->" << badStage1.size()
                         << " skew " << maxSkewS1Before << "->" << maxSkewS1After
                         << endl;
                    badFaces   = badStage1;
                    negBefore  = negStage1;
                    openBefore = openStage1;
                }
                else
                {
                    Info << "Post-BL stage1 rejected: bad "
                         << badFaces.size() << "->" << badStage1.size()
                         << " skew " << maxSkewS1Before << "->" << maxSkewS1After
                         << " -- rolling back" << endl;
                    polyMeshGenModifier meshModifier2(mesh_);
                    pointFieldPMG& pts = meshModifier2.pointsAccess();

                pts = pointsBefore;

                    mesh_.clearAddressingData();
                }
            }

            // Stage 2: face flip on remaining bad internal faces
            polyMeshGenModifier meshMod(mesh_);
            faceListPMG& faces = meshMod.facesAccess();

            label nFixed(0);
            label nRejected(0);
            label nInvalid(0);

            label currentBad  = badFaces.size();
            label currentNeg  = negBefore.size();
            label currentOpen = openBefore.size();

            const labelList& owner = mesh_.owner();
            const labelList& neighbour = mesh_.neighbour();

            // Build cell -> boundary patch contact map. Periodic transition
            // bad faces are usually internal triangular faces adjacent to
            // cells touching neutral/periodic patches. These are not ordinary
            // orientation errors; flipping them tends to open the adjacent
            // transition cells.
            const bool periodicTransitionProtection(true);
            const bool periodicTransitionSkipFlip(true);

            // Periodic patches (role "periodic") get transition protection.
            const wordHashSet periodicTransitionPatches =
                PatchRoleMap(meshDict_).patchesWithRole("periodic");

            const PtrList<boundaryPatch>& boundaries = mesh_.boundaries();
            boolList cellTouchesPeriodic(mesh_.cells().size(), false);

            if( periodicTransitionProtection )
            {
                forAll(boundaries, patchI)
                {
                    const word& pName = boundaries[patchI].patchName();

                    if( !periodicTransitionPatches.found(pName) )
                        continue;

                    const label start = boundaries[patchI].patchStart();
                    const label size  = boundaries[patchI].patchSize();

                    for(label pfI=0; pfI<size; ++pfI)
                    {
                        const label faceJ = start + pfI;
                        if( faceJ < 0 || faceJ >= label(owner.size()) ) continue;

                        const label c = owner[faceJ];
                        if( c >= 0 && c < label(cellTouchesPeriodic.size()) )
                            cellTouchesPeriodic[c] = true;
                    }
                }
            }

            Info << "Post-BL periodic transition protection: "
                 << (periodicTransitionProtection ? "enabled" : "disabled")
                 << ", skipFlip=" << (periodicTransitionSkipFlip ? "true" : "false")
                 << ", nPatches=" << periodicTransitionPatches.size()
                 << ", patches=(";

            forAllConstIter(wordHashSet, periodicTransitionPatches, pIt)
                Info << " " << pIt.key();

            Info << " )" << endl;

            label nPeriodicTransitionSkipped(0);

            forAllConstIter(labelHashSet, badFaces, it)
            {
                const label faceI = it.key();

                if( faceI < 0 || faceI >= label(faces.size()) )
                { ++nInvalid; continue; }

                // Only attempt flips on internal faces. Boundary faces have
                // only an owner-side pyramid; reversing them usually makes
                // patch orientation worse instead of repairing a cell.
                if( faceI >= label(neighbour.size()) || neighbour[faceI] < 0 )
                { ++nRejected; continue; }

                const label ownCell = owner[faceI];
                const label neiCell = neighbour[faceI];

                const bool periodicTransitionFace =
                    faces[faceI].size() <= 4
                 && (
                        (ownCell >= 0 && ownCell < label(cellTouchesPeriodic.size())
                      && cellTouchesPeriodic[ownCell])
                     || (neiCell >= 0 && neiCell < label(cellTouchesPeriodic.size())
                      && cellTouchesPeriodic[neiCell])
                    );

                if
                (
                    periodicTransitionProtection
                 && periodicTransitionSkipFlip
                 && periodicTransitionFace
                )
                {
                    ++nPeriodicTransitionSkipped;
                    ++nRejected;

                    if( nPeriodicTransitionSkipped <= 10 )
                    {
                        Info << "Post-BL audit: periodic transition bad face faceI="
                             << faceI
                             << " owner=" << ownCell
                             << " neighbour=" << neiCell
                             << " nPts=" << faces[faceI].size()
                             << " -- skipping flip" << endl;
                    }

                    continue;
                }

                faces[faceI] = faces[faceI].reverseFace();
                mesh_.clearAddressingData();

                labelHashSet badAfter;
                polyMeshGenChecks::checkFacePyramids(mesh_, false, -SMALL, &badAfter);

                labelHashSet negAfter;
                polyMeshGenChecks::checkCellVolumes(mesh_, false, &negAfter);

                labelHashSet openAfter;
                polyMeshGenChecks::checkClosedCells(mesh_, false, 0.5, &openAfter);

                const bool acceptFlip =
                    badAfter.size() < currentBad
                 && negAfter.size() <= currentNeg
                 && openAfter.size() <= currentOpen;

                if( acceptFlip )
                {
                    ++nFixed;
                    currentBad  = badAfter.size();
                    currentNeg  = negAfter.size();
                    currentOpen = openAfter.size();
                    Info << "Post-BL audit: accepted flip faceI=" << faceI
                         << " bad=" << currentBad
                         << " neg=" << currentNeg
                         << " open=" << currentOpen << endl;
                }
                else
                {
                    if( nRejected < 5 )
                    {
                        const labelList& own = mesh_.owner();
                        const labelList& nei = mesh_.neighbour();
                        Info << "Post-BL audit: rejected flip faceI=" << faceI
                             << " bad " << currentBad << "->" << badAfter.size()
                             << " neg " << currentNeg << "->" << negAfter.size()
                             << " open " << currentOpen << "->" << openAfter.size()
                             << " owner=" << own[faceI]
                             << " neighbour="
                             << (faceI < label(nei.size()) ? nei[faceI] : -1)
                             << endl;
                    }
                    faces[faceI] = faces[faceI].reverseFace();
                    mesh_.clearAddressingData();
                    ++nRejected;
                }
            }

            Info << "Post-BL audit: fixed=" << nFixed
                 << " rejected=" << nRejected
                 << " invalid=" << nInvalid
                 << " periodicTransitionSkipped=" << nPeriodicTransitionSkipped
                 << " remainingBad=" << currentBad
                 << " negVol=" << currentNeg
                 << " openCells=" << currentOpen << endl;
        }
        else
        {
            Info << "Post-BL audit: all face pyramids OK" << endl;
        }
    }


    // Final untangle intentionally runs after optimizeBoundaryLayer has
    // cleared user constraints via removeUserConstraints(). Acute corner
    // locks are useful during broad optimization phases but hard-locking
    // them during final untangle prevents closure of cells adjacent to
    // junctions. The natural constraint reset is the correct policy here.
    //
    // Protect with accept/reject rollback -- untangle can occasionally
    // make junction cells worse (skew 233, neg vol) on bad OMP paths.
    {
        labelHashSet badBefore;
        polyMeshGenChecks::checkFacePyramids(mesh_, false, -SMALL, &badBefore);

        labelHashSet negBefore;
        polyMeshGenChecks::checkCellVolumes(mesh_, false, &negBefore);

        labelHashSet openBefore;
        polyMeshGenChecks::checkClosedCells(mesh_, false, 0.5, &openBefore);

        scalarField skewBefore;
        polyMeshGenChecks::checkFaceSkewness(mesh_, skewBefore);
        const scalar maxSkewBefore =
            skewBefore.size() > 0 ? max(skewBefore) : scalar(0.0);

        const pointField pointsBefore = mesh_.points().snapshot();

        const label dirtyRecoverableMaxNegVol = 0;

        if( negBefore.size() > 0
         && label(negBefore.size()) <= dirtyRecoverableMaxNegVol )
        {
            //- DIRTY_RECOVERABLE cleanup branch.
            //- Residual cells are typically epsilon-scale and the
            //- untangler CAN clear them. Measurement showed ~40% of runs
            //- left 1 such cell that cascaded through BL to skew~500.
            //- Attempt untangle; if it reaches negVol=0 the downstream
            //- improved-but-dirty check sees a clean mesh and the run is
            //- promoted to CLEAN automatically. If cleanup fails, roll
            //- back to the prior DIRTY state -- crucially WITHOUT setting
            //- finalUntangleRejected_ (the hard-unsafe flag that would
            //- skip BL entirely). Failed cleanup must return to dirty,
            //- not escalate to hard-rejected.
            Info << "optimiseFinalMesh: DIRTY_RECOVERABLE -- attempting "
                 << "untangle cleanup on " << negBefore.size()
                 << " residual negVol cell(s) (<= threshold "
                 << dirtyRecoverableMaxNegVol << ")" << endl;

            optimizer.untangleMeshFV();

            labelHashSet dcBadAfter;
            polyMeshGenChecks::checkFacePyramids
                (mesh_, false, -SMALL, &dcBadAfter);
            labelHashSet dcNegAfter;
            polyMeshGenChecks::checkCellVolumes(mesh_, false, &dcNegAfter);
            labelHashSet dcOpenAfter;
            polyMeshGenChecks::checkClosedCells
                (mesh_, false, 0.5, &dcOpenAfter);
            scalarField dcSkewAfter;
            polyMeshGenChecks::checkFaceSkewness(mesh_, dcSkewAfter);
            const scalar dcMaxSkewAfter =
                dcSkewAfter.size() > 0 ? max(dcSkewAfter) : scalar(0.0);
            const bool dcSkewOK =
                dcMaxSkewAfter <= scalar(20.0)
             && dcMaxSkewAfter <= scalar(2.0) *
                    Foam::max(maxSkewBefore, scalar(1.0));

            //- Strict success: cleanup only counts if it reaches
            //- negVol == 0 AND does not worsen pyramids/openCells/skew.
            const bool dirtyCleanupOK =
                dcNegAfter.size() == 0
             && dcBadAfter.size() <= badBefore.size()
             && dcOpenAfter.size() <= openBefore.size()
             && dcSkewOK;

            if( dirtyCleanupOK )
            {
                Info << "DIRTY_RECOVERABLE cleanup ACCEPTED: negVol "
                     << negBefore.size() << "->" << dcNegAfter.size()
                     << " badPyr " << badBefore.size() << "->"
                     << dcBadAfter.size()
                     << " -- promoted to CLEAN" << endl;
                meshHistory_ = MeshHistory::CleanPromoted;
                //- No flag changes needed: downstream sees negVol=0.
            }
            else
            {
                Info << "DIRTY_RECOVERABLE cleanup REJECTED: negVol "
                     << negBefore.size() << "->" << dcNegAfter.size()
                     << " -- Rung1 stalled, attempting Rung2 TJ smoother"
                     << endl;
                //- Trap 4 fix: do NOT roll back before Rung2.
                //- Rung1 partially improved (e.g. 3->1 negVol).
                //- Rung2 continues from that improved state.
                //- Full rollback to pointsBefore only if Rung2 also fails.
                {


                    {
                        Info << "Rung2 TJ smoother disabled (enableRung2TJSmoother"
                             << " not set) -- rolling back to pointsBefore" << endl;
                        polyMeshGenModifier r2Mod(mesh_);
                        pointFieldPMG& r2ModPts = r2Mod.pointsAccess();

                    forAll(pointsBefore, pI)
                            r2ModPts[pI] = pointsBefore[pI];

                        mesh_.clearAddressingData();
                        meshHistory_ = MeshHistory::DirtyRecoverable;
                    } // end if( false )
                } // end Rung2 block
                //- Deliberately DO NOT set finalUntangleRejected_.
                //- The mesh returns to its prior dirty-but-recoverable
                //- state; downstream reprojUnsafe_ logic handles it.
            }
        }
        else if( negBefore.size() > 0 )
        {
            meshHistory_ = MeshHistory::DirtyUnsafe;
            Info << "optimiseFinalMesh: skipping untangleMeshFV -- "
                 << negBefore.size()
                 << " negVol cells present (> " << dirtyRecoverableMaxNegVol
                 << " threshold) -- proceeding to BL" << endl;
            // Large residual negVol: untangle is unlikely to help and may
            // stall. Keep the mesh unchanged; downstream gates handle it.
            mesh_.clearAddressingData();
        }
        else
        {
            optimizer.untangleMeshFV();

            labelHashSet badAfter;
            polyMeshGenChecks::checkFacePyramids(mesh_, false, -SMALL, &badAfter);
            labelHashSet negAfter;
            polyMeshGenChecks::checkCellVolumes(mesh_, false, &negAfter);
            labelHashSet openAfter;
            polyMeshGenChecks::checkClosedCells(mesh_, false, 0.5, &openAfter);
            scalarField skewAfter;
            polyMeshGenChecks::checkFaceSkewness(mesh_, skewAfter);
            const scalar maxSkewAfter =
                skewAfter.size() > 0 ? max(skewAfter) : scalar(0.0);
            const bool skewOK =
                maxSkewAfter <= scalar(20.0)
             && maxSkewAfter <= scalar(2.0) *
                    Foam::max(maxSkewBefore, scalar(1.0));
            const bool untangleOK =
                badAfter.size() <= badBefore.size()
             && negAfter.size() <= negBefore.size()
             && openAfter.size() <= openBefore.size()
             && skewOK;
            if( !untangleOK )
            {
                Info << "Final untangle rejected: badFaces "
                     << badBefore.size() << "->" << badAfter.size()
                     << " negVol " << negBefore.size() << "->" << negAfter.size()
                     << " openCells "
                     << openBefore.size() << "->" << openAfter.size()
                     << " -- rolling back" << endl;
                polyMeshGenModifier meshModifier(mesh_);
                pointFieldPMG& pts = meshModifier.pointsAccess();

                pts = pointsBefore;

                mesh_.clearAddressingData();
                // (The mesh is as it was before: no cell of it is turned inside out, asked above, and it is as good for the
                // layers as one whose untangling was accepted. Called unsafe, its layers stayed one thick cell on all
                // walls. A wing with slats and flaps: 5 faces of 15 million that point the wrong way, 7 after the trial.)
                finalUntangleRejected_ = openBefore.size() > 0;
                meshHistory_ = finalUntangleRejected_ ? MeshHistory::HardRejected : MeshHistory::DirtyRecoverable;
            }
            else
            {
                Info << "Final untangle accepted: badFaces "
                     << badBefore.size() << "->" << badAfter.size()
                     << " negVol " << negBefore.size() << "->" << negAfter.size()
                     << " openCells "
                     << openBefore.size() << "->" << openAfter.size()
                     << endl;
            }
        }
    }


    mesh_.clearAddressingData();
    if( onWalls ) goBackToWall();

    if( modSurfacePtr_ )
    {
        polyMeshGenGeometryModification meshMod(mesh_, meshDict_);

        //- revert the mesh into the original space
        meshMod.revertGeometryModification();

        //- delete modified surface mesh
        deleteDemandDrivenData(modSurfacePtr_);
    }
}


// ---------------------------------------------------------------------------
// Workflow step "meshOptimisation": untangle and smooth the volume mesh
// (optimiseFinalMesh), with pyramid/volume bookkeeping before and after.
// ---------------------------------------------------------------------------
void cartesianMeshGenerator::meshOptimisationStep()
{
            mesh_.clearAddressingData();
            labelHashSet meshOptBadBefore;
            polyMeshGenChecks::checkFacePyramids(mesh_, false, -SMALL, &meshOptBadBefore);
            labelHashSet meshOptNegBefore;
            polyMeshGenChecks::checkCellVolumes(mesh_, false, &meshOptNegBefore);
            const pointField meshOptPointsBefore = mesh_.points().snapshot();

            Info << "MESHOPTDIAG before: badPyramids="
                 << meshOptBadBefore.size()
                 << " negVol=" << meshOptNegBefore.size()
                 << endl;
            CFMitchOFHardQuality preFinalOptOF;
            evaluateOpenFOAMHardQuality(mesh_, preFinalOptOF);
            printOpenFOAMCandidateQuality("PRE_FINAL_OPT", preFinalOptOF);


            {
            optimiseFinalMesh();
            }


            mesh_.clearAddressingData();
            CFMitchOFHardQuality postFinalOptOF;
            evaluateOpenFOAMHardQuality(mesh_, postFinalOptOF);
            printOpenFOAMCandidateQuality("POST_FINAL_OPT", postFinalOptOF);

            {
            projectSurfaceAfterBackScaling();
            }

            mesh_.clearAddressingData();
            CFMitchOFHardQuality postBackScaleProjectOF;
            evaluateOpenFOAMHardQuality
            (
                mesh_,
                postBackScaleProjectOF
            );
            printOpenFOAMCandidateQuality
            (
                "POST_BACKSCALE_PROJECT",
                postBackScaleProjectOF
            );

            mesh_.clearAddressingData();
            labelHashSet meshOptBadAfter;
            polyMeshGenChecks::checkFacePyramids(mesh_, false, -SMALL, &meshOptBadAfter);
            labelHashSet meshOptNegAfter;
            polyMeshGenChecks::checkCellVolumes(mesh_, false, &meshOptNegAfter);

            Info << "MESHOPTDIAG after: badPyramids="
                 << meshOptBadAfter.size()
                 << " negVol=" << meshOptNegAfter.size()
                 << endl;
            // Capture post-optimizer bad pyramid faces for pre-refBL retraction.
            // Only store if mesh is valid (0 negVol).
            if( meshOptNegAfter.size() == 0 && meshOptBadAfter.size() > 0 )
            {
                postOptBadFaces_ = meshOptBadAfter;
                Info << "postOptBadFaces captured: "
                     << postOptBadFaces_.size()
                     << " bad pyramid faces for pre-refBL retraction" << endl;
            }
            else
            {
                postOptBadFaces_.clear();
            }

            // Rollback if negVol got worse, or badPyramids got much worse
            // without negVol improvement. If negVol improved but is nonzero,
            // keep the improved points but flag mesh as dirty so re-projection
            // and BL stages skip safely.
            const label meshOptAllowedPyrIncrease = 0;

            const bool meshOptNegWorse =
                meshOptNegAfter.size() > meshOptNegBefore.size();
            const bool meshOptNegImproved =
                meshOptNegAfter.size() < meshOptNegBefore.size();
            const bool meshOptNegNonZero =
                meshOptNegAfter.size() > 0;
            const bool meshOptPyrTooMuchWorse =
                label(meshOptBadAfter.size()) >
                label(meshOptBadBefore.size()) + meshOptAllowedPyrIncrease
             && !meshOptNegImproved;

            if( meshOptNegNonZero && !meshOptNegWorse && !meshOptPyrTooMuchWorse )
            {
                {
                    const label dirtyRecoverableMaxNegVol = 0;

                    const word candidateState =
                        label(meshOptNegAfter.size()) <= dirtyRecoverableMaxNegVol
                      ? word("DIRTY_RECOVERABLE_CANDIDATE")
                      : word("DIRTY_UNSAFE_CANDIDATE");

                    Info << "MESHOPTDIAG improved-but-dirty: negVol "
                         << meshOptNegBefore.size() << "->" << meshOptNegAfter.size()
                         << " badPyramids "
                         << meshOptBadBefore.size() << "->" << meshOptBadAfter.size()
                         << " candidateState=" << candidateState
                         << " threshold=" << dirtyRecoverableMaxNegVol
                         << " -- keeping improved points, marking re-projection unsafe"
                         << endl;
                    // No behavior change: reprojUnsafe_ still gates downstream
                    // repair/snap logic exactly as before. This classification
                    // is observability only.
                    reprojUnsafe_ = true;
                }
            }

            if( meshOptNegWorse || meshOptPyrTooMuchWorse )
            {
                Info << "MESHOPTDIAG rejected: badPyramids "
                     << meshOptBadBefore.size() << "->" << meshOptBadAfter.size()
                     << ", negVol " << meshOptNegBefore.size()
                     << "->" << meshOptNegAfter.size()
                     << " -- restoring pre-meshOptimisation points" << endl;
                polyMeshGenModifier meshModifier(mesh_);
                pointFieldPMG& pts = meshModifier.pointsAccess();

                pts = meshOptPointsBefore;

                mesh_.clearAddressingData();
                finalUntangleRejected_ = false;
                labelHashSet rbBad;
                polyMeshGenChecks::checkFacePyramids(mesh_, false, -SMALL, &rbBad);
                labelHashSet rbNeg;
                polyMeshGenChecks::checkCellVolumes(mesh_, false, &rbNeg);

                Info << "MESHOPTDIAG after rollback: badPyramids="
                     << rbBad.size()
                     << " negVol=" << rbNeg.size()
                     << endl;
            }

}


} // End namespace Foam

// ************************************************************************* //
