#include "scopeTimer.H"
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
    Surface stages: octree/template mesh, surface preparation, projection, patch assignment, edge and corner mapping, surface optimisation

\*---------------------------------------------------------------------------*/

#include "cartesianMeshGeneratorHelpers.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


// ============================================================
// CFMITCH V10D INTERNAL SKEW STAGE TRACE
//
// Diagnostic only.
//
// Find the FIRST meshing stage at which the currently unexplained
// Foundation-13 internal skew>4 population appears.
//
// No point motion.
// No topology changes.
// No acceptance/rejection.
// ============================================================


void cartesianMeshGenerator::createCartesianMesh()
{
    scopeTimer timer_("cartesianMeshGenerator::createCartesianMesh");

    //- create polyMesh from octree boxes
    cartesianMeshExtractor cme(*octreePtr_, meshDict_, mesh_);

    if( meshDict_.found("decomposePolyhedraIntoTetsAndPyrs") )
    {
        if( readBool(meshDict_.lookup("decomposePolyhedraIntoTetsAndPyrs")) )
            cme.decomposeSplitHexes();
    }

    cme.createMesh();
}

void cartesianMeshGenerator::surfacePreparation()
{
    scopeTimer timer_("cartesianMeshGenerator::surfacePreparation");

    //- removes unnecessary cells and morph the boundary
    //- such that there is only one boundary face per cell
    //- It also checks topology of cells after morphing is performed
    bool changed;

    do
    {
        changed = false;

        checkIrregularSurfaceConnections checkConnections(mesh_);
        if( checkConnections.checkAndFixIrregularConnections() )
            changed = true;

        if( checkNonMappableCellConnections(mesh_).removeCells() )
            changed = true;

        if( checkCellConnectionsOverFaces(mesh_).checkCellGroups() )
            changed = true;
    } while( changed );

    checkBoundaryFacesSharingTwoEdges(mesh_).improveTopology();
}

void cartesianMeshGenerator::mapMeshToSurface()
{
    scopeTimer timer_("cartesianMeshGenerator::mapMeshToSurface");

    //- calculate mesh surface
    meshSurfaceEngine mse(mesh_);

    // Cache-coherency diagnostic:
    // intentionally instantiate polyMeshGenAddressing geometry at entry
    // and verify that it follows subsequent surface point motion.

    auto coordinateStep = [&](const char* tag, const std::function<void()>& run)
    {


        run();

    };

    //- pre-map mesh surface
    meshSurfaceMapper mapper(mse, *octreePtr_);
    coordinateStep("PROJECT_PREMAP",[&]{ mapper.preMapVertices(0); });

    //- map mesh surface on the geometry surface
    coordinateStep("PROJECT_SURFACE",[&]{ mapper.mapVerticesOntoSurface(); });
    tracePatchArea("projected");

    //- targeted repair of validity-rejected points before corner snap
    coordinateStep("PROJECT_REPAIR",[&]{ mapper.repairRejectedPoints(); });

    //- snap corner and edge vertices onto feature curves
    //- early pass: stabilizes features before surface optimizer runs
    // v7: narrow blade+periodic+hub/shroud triple-junction fix.
    // Resolve role -> patch-ID sets via PatchRoleMap (same local-
    // construction pattern already used elsewhere in this file for
    // BLJunctionClassifier), pass small ID sets through a setter --
    // per SOL review, deliberately NOT threading PatchRoleMap through
    // meshSurfaceMapper's constructor (too much architecture change
    // for this experiment).
    {
        PatchRoleMap tjRoles(meshDict_);
        if( tjRoles.active() )
        {
            const wordList& allPatchNames = octreePtr_->surface().patchNames();
            labelHashSet bladeIds, periodicIds, hubIds, shroudIds, flowIds;
            forAll(allPatchNames, patchI)
            {
                const word& pName = allPatchNames[patchI];
                if( tjRoles.hasRole(pName, "blade") ) bladeIds.insert(patchI);
                if( tjRoles.hasRole(pName, "periodic") ) periodicIds.insert(patchI);
                if( tjRoles.hasRole(pName, "hub") ) hubIds.insert(patchI);
                if( tjRoles.hasRole(pName, "shroud") ) shroudIds.insert(patchI);
                if( tjRoles.hasRole(pName, "inletOutlet") ) flowIds.insert(patchI);
            }
            mapper.setTripleJunctionTargetPatches
            (
                bladeIds, periodicIds, hubIds, shroudIds, flowIds
            );
            Info << "v7 TJ target patches: blade=" << bladeIds.size()
                 << " periodic=" << periodicIds.size()
                 << " hub=" << hubIds.size()
                 << " shroud=" << shroudIds.size()
                 << " inletOutlet=" << flowIds.size() << endl;


            mapper.setTripleJunctionCornerFix
            (
                false,
                word("surfaceProjection")
            );
        }
        else
        {
            Info << "v7: PatchRoleMap inactive (no patchRoles in meshDict) "
                 << "-- triple-junction fix disabled" << endl;
        }
    }
    coordinateStep("PROJECT_FEATURES",[&]{ mapper.mapCornersAndEdges(); });
    tracePatchArea("features");

    mapper.setTripleJunctionCornerFix(false);

    //- constrained surface smoothing: redistribute single-patch
    //- points around snapped features before untangling
    coordinateStep("PROJECT_SMOOTH",[&]{ mapper.smoothSinglePatchPoints(3); });

    //- untangle surface faces
    //- Keep feature-edge correction transactional during pre-BL
    //- surface repair. Failed constrained edge remaps restore the
    //- exact pre-smoothing position.
    meshSurfaceOptimizer optimizer(mse, *octreePtr_);
    optimizer.enableTransactionalFeatureOptimization();
    coordinateStep("PROJECT_UNTANGLE",[&]{ optimizer.untangleSurface(); });
    tracePatchArea("untangled");

}

void cartesianMeshGenerator::extractPatches()
{
    scopeTimer timer_("cartesianMeshGenerator::extractPatches");

    edgeExtractor extractor(mesh_, *octreePtr_);

    Info << "Extracting edges" << endl;
    extractor.extractEdges();
    extractor.improveNamedWallCoverage();

    extractor.updateMeshPatches();
}

void cartesianMeshGenerator::findLayerBorders()
{
    boundaryLayers blDetect(mesh_, meshDict_);
    blDetect.detectBLNoBlTransitionEdges();
    blNoBlEdgePoints_ = blDetect.blNoBlEdgePoints();
    blNoBlPointPatch_ = blDetect.blNoBlPointPatch();
    blNeutralEdgePoints_ = blDetect.blNeutralEdgePoints();
    blNeutralPointPatch_ = blDetect.blNeutralPointPatch();
}


void cartesianMeshGenerator::mapEdgesAndCorners()
{
    scopeTimer timer_("cartesianMeshGenerator::mapEdgesAndCorners");



    // The BL constraint sets are keyed by boundary-point index (bpI).
    // decomposeBoundaryFaces() may change topology and point addressing,
    // therefore pre-topology bpI values must not be consumed afterward.
    //
    // Stage 1: topology correction only.
    meshSurfaceEdgeExtractorNonTopo extractor
    (
        mesh_,
        *octreePtr_,
        true
    );

    // Stage 2: re-detect constraints on the POST-topology mesh.
    findLayerBorders();

    Info << "mapEdgesAndCorners: refreshed post-topology constraints:"
         << " BL/no-BL=" << blNoBlEdgePoints_.size()
         << " BL/neutral=" << blNeutralEdgePoints_.size()
         << endl;

    // Stage 3: remap using bpI sets generated from the SAME topology
    // as the fresh meshSurfaceEngine inside remapBoundaryPoints().
    extractor.remapBoundaryPoints
    (
        blNoBlEdgePoints_,
        blNoBlPointPatch_,
        blNeutralEdgePoints_,
        blNeutralPointPatch_
    );
}


void cartesianMeshGenerator::optimiseMeshSurface()
{
    scopeTimer timer_("cartesianMeshGenerator::optimiseMeshSurface");



    meshSurfaceEngine mse(mesh_);

    meshSurfaceOptimizer optimizer(mse, *octreePtr_);

    // Preserve valid feature geometry transactionally during the early
    // post-mapping surface optimization. Other optimizer call sites retain
    // legacy behaviour until independently validated.
    optimizer.enableTransactionalFeatureOptimization();

    optimizer.optimizeSurface();

}

void cartesianMeshGenerator::snapSurfaceBeforeBLRefinement()
{
    if( !meshDict_.isDict("boundaryLayers") )
        return;
    const dictionary& bndL = meshDict_.subDict("boundaryLayers");
    if( !bndL.found("postBLSnap") )
        return;
    if( !Switch(bndL.lookup("postBLSnap")) )
        return;

    Info << "Pre-BL snap: re-projecting surface after volume optimisation" << endl;

    // Rebuild octree -- deleted by optimiseFinalMesh
    meshOctree* snapOctreePtr = new meshOctree(*surfacePtr_);
    meshOctreeCreator
    (
        *snapOctreePtr,
        meshDict_
    ).createOctreeWithRefinedBoundary(20, 30);

    meshSurfaceEngine mse(mesh_);
    meshSurfaceMapper mapper(mse, *snapOctreePtr);

    // Protect BL/no-BL and BL/neutral interface points
    if( !blNoBlEdgePoints_.empty() )
    {
        mapper.setProtectedPoints(blNoBlEdgePoints_);
        mapper.setProtectedPointPatches(blNoBlPointPatch_);
    }
    if( !blNeutralEdgePoints_.empty() )
    {
        mapper.setBLNeutralPoints(blNeutralEdgePoints_);
        mapper.setBLNeutralPointPatches(blNeutralPointPatch_);
    }

    // Only snap true single-patch points -- generic nearest-surface
    // projection is safe only for pure wall-face interior points.
    // Multi-patch edges/corners/junctions need feature-aware mapping.
    const labelList& bPoints = mse.boundaryPoints();
    const meshSurfacePartitioner mPart(mse);
    const VRWGraph& pPatches = mPart.pointPatches();

    // Read snap tolerance from meshDict -- default 1e-6 m
    scalar snapTol = 1e-6;
    if( bndL.found("postBLSnapTolerance") )
        snapTol = readScalar(bndL.lookup("postBLSnapTolerance"));
    const scalar snapTolSq = sqr(snapTol);
    Info << "Pre-BL snap displacement tolerance = " << snapTol << " m" << endl;

    labelLongList snapPoints;
    label nSinglePatch = 0;
    label nAlreadyOnSurface = 0;
    label nSnapCandidates = 0;
    label nDrift1e9 = 0, nDrift1e8 = 0, nDrift1e7 = 0;
    label nDrift1e6 = 0, nDrift1e5 = 0, nDrift1e4 = 0;
    scalar maxDrift = 0.0;
    forAll(bPoints, bpI)
    {
        const label meshPtI = bPoints[bpI];
        if( meshPtI < 0 || meshPtI >= label(mesh_.points().size()) )
            continue;
        if( pPatches.sizeOfRow(bpI) != 1 )
            continue;
        // Skip points proven causal during post-optimizer re-projection.
        // Re-projecting these points again would repeat the same failure.
        if( postOptimizerReprojBlockedPts_.found(meshPtI) )
            continue;
        ++nSinglePatch;
        point testPt;
        scalar testDsq;
        label testNt;
        snapOctreePtr->findNearestSurfacePointInRegion
        (
            testPt,
            testDsq,
            testNt,
            pPatches(bpI, 0),
            mesh_.points()[meshPtI]
        );
        const scalar drift = Foam::sqrt(testDsq);
        maxDrift = Foam::max(maxDrift, drift);
        if( drift > 1e-9 ) ++nDrift1e9;
        if( drift > 1e-8 ) ++nDrift1e8;
        if( drift > 1e-7 ) ++nDrift1e7;
        if( drift > 1e-6 ) ++nDrift1e6;
        if( drift > 1e-5 ) ++nDrift1e5;
        if( drift > 1e-4 ) ++nDrift1e4;
        if( testDsq < snapTolSq )
        {
            ++nAlreadyOnSurface;
            continue;
        }
        snapPoints.append(bpI);
        ++nSnapCandidates;
    }

    Info << "Pre-BL snap drift histogram: singlePatch=" << nSinglePatch
         << " >1e-9=" << nDrift1e9
         << " >1e-8=" << nDrift1e8
         << " >1e-7=" << nDrift1e7
         << " >1e-6=" << nDrift1e6
         << " >1e-5=" << nDrift1e5
         << " >1e-4=" << nDrift1e4
         << " max=" << maxDrift
         << endl;
    Info << "Pre-BL snap candidates: singlePatch=" << nSinglePatch
         << " alreadyOnSurface=" << nAlreadyOnSurface
         << " snapCandidates=" << nSnapCandidates
         << endl;

    if( snapPoints.size() == 0 )
    {
        deleteDemandDrivenData(snapOctreePtr);
        return;
    }

    // Snapshot for rollback
    const pointField pointsBeforeSnap(mesh_.points());
    labelHashSet negBefore, pyrBefore;
    polyMeshGenChecks::checkCellVolumes(mesh_, false, &negBefore);
    polyMeshGenChecks::checkFacePyramids(mesh_, false, -SMALL, &pyrBefore);

    mapper.mapVerticesOntoSurface(snapPoints);
    mesh_.clearAddressingData();

    labelHashSet negAfter, pyrAfter;
    polyMeshGenChecks::checkCellVolumes(mesh_, false, &negAfter);
    polyMeshGenChecks::checkFacePyramids(mesh_, false, -SMALL, &pyrAfter);

    const label pyrIncrease =
        label(pyrAfter.size()) - label(pyrBefore.size());
    const label allowedPyrMin = 25;
    const scalar allowedPyrFrac = 0.001;
    const label allowedPyrIncrease =
        Foam::max
        (
            allowedPyrMin,
            label(allowedPyrFrac * Foam::max(label(1), label(pyrBefore.size())))
        );
    if( negAfter.size() > negBefore.size()
     || pyrIncrease > allowedPyrIncrease )
    {
        Info << "Pre-BL snap rejected: negVol "
             << negBefore.size() << "->" << negAfter.size()
             << " badPyramids " << pyrBefore.size() << "->" << pyrAfter.size()
             << " allowedPyrIncrease " << allowedPyrIncrease
             << " -- rolling back" << endl;
        pointField& pts = mesh_.points();

                pts = pointsBeforeSnap;

        mesh_.clearAddressingData();
    }
    else
    {
        Info << "Pre-BL snap accepted: negVol "
             << negBefore.size() << "->" << negAfter.size()
             << " badPyramids " << pyrBefore.size() << "->" << pyrAfter.size()
             << " allowedPyrIncrease " << allowedPyrIncrease
             << endl;
    }

    deleteDemandDrivenData(snapOctreePtr);
}

void cartesianMeshGenerator::projectSurfaceAfterBackScaling()
{
    // (a cut mesh went back right after the cut, with its walls on the surface)
    if( !meshDict_.found("anisotropicSources") || cutCellMesher::enabled(meshDict_) )
        return;

    deleteDemandDrivenData(octreePtr_);
    octreePtr_ = new meshOctree(*surfacePtr_);

    meshOctreeCreator
    (
        *octreePtr_,
        meshDict_
    ).createOctreeWithRefinedBoundary(20, 30);

    //- calculate mesh surface
    meshSurfaceEngine mse(mesh_);

    //- pre-map mesh surface
    meshSurfaceMapper mapper(mse, *octreePtr_);

    //- map mesh surface on the geometry surface
    mapper.mapVerticesOntoSurface();

    {
    optimiseFinalMesh();
    }
}

// ---------------------------------------------------------------------------
// Workflow step "edgeExtraction": BL/no-BL transition detection, mapping mesh
// edges and corners onto the surface features, and surface optimisation.
// ---------------------------------------------------------------------------
void cartesianMeshGenerator::edgeExtractionStep()
{
            // threaded results depend on scheduling (determinism_1 test)
            const singleThreadedScope serial("edgeExtraction");
            // Detect BL/no-BL transition edge points before any snapping
            // so all mapper instances in this block can exclude them
            // from generic nearest-surface projection.
            // Uses meshDict nLayersForPatch only -- no mesh modification.
            {
                findLayerBorders();
                Info << "Edge extraction: BL/no-BL interface points protected: "
                     << blNoBlEdgePoints_.size() << endl;
                Info << "Edge extraction: BL/neutral interface points detected: "
                     << blNeutralEdgePoints_.size() << endl;
            }

            mapEdgesAndCorners();
            tracePatchArea("edges and corners");


            optimiseMeshSurface();
            tracePatchArea("smoothing of the surface");


            // Step 1: snap corner points first (damped relaxation)
            // Single pass -- full BL/no-BL and BL/neutral protection.
            {
                const scalar cornerSnapRelax = 0.25;
                meshSurfaceEngine mse(mesh_);
                meshSurfacePartitioner mPart(mse);
                meshSurfaceMapper mapper(mse, *octreePtr_);
                mapper.setCornerSnapRelaxation(cornerSnapRelax);
                if( !blNoBlEdgePoints_.empty() )
                {
                    mapper.setProtectedPoints(blNoBlEdgePoints_);
                    mapper.setProtectedPointPatches(blNoBlPointPatch_);
                }
                if( !blNeutralEdgePoints_.empty() )
                {
                    mapper.setBLNeutralPoints(blNeutralEdgePoints_);
                    mapper.setBLNeutralPointPatches(blNeutralPointPatch_);
                }
                const labelHashSet& corners = mPart.corners();
                labelLongList cornerPts;
                forAllConstIter(labelHashSet, corners, it)
                    cornerPts.append(it.key());
                Info << "Ordered snap: snapping "
                     << cornerPts.size()
                     << " corner points (relax=" << cornerSnapRelax
                     << ")" << endl;
                {
                mapper.mapCorners(cornerPts);
                }
                tracePatchArea("corners");


            }

            // Step 2: snap non-corner edge points after corners
            {
                meshSurfaceEngine mse(mesh_);
                meshSurfacePartitioner mPart(mse);
                meshSurfaceMapper mapper(mse, *octreePtr_);
                if( !blNoBlEdgePoints_.empty() )
                {
                    mapper.setProtectedPoints(blNoBlEdgePoints_);
                    mapper.setProtectedPointPatches(blNoBlPointPatch_);
                }
                if( !blNeutralEdgePoints_.empty() )
                {
                    mapper.setBLNeutralPoints(blNeutralEdgePoints_);
                    mapper.setBLNeutralPointPatches(blNeutralPointPatch_);
                }
                const labelHashSet& edgePoints = mPart.edgePoints();
                const labelHashSet& corners = mPart.corners();
                labelLongList edgePts;
                forAllConstIter(labelHashSet, edgePoints, it)
                {
                    const label bpI = it.key();
                    if( !corners.found(bpI) )
                        edgePts.append(bpI);
                }
                Info << "Ordered snap: snapping "
                     << edgePts.size()
                     << " non-corner edge points" << endl;
                {
                mapper.mapEdgeNodes(edgePts);
                }


            }
            tracePatchArea("points on edges");
            // (with a point less the others have new numbers. A random shape crashed in the step after this one)
            if( spreadCrowdedPoints() ) findLayerBorders();
}


} // End namespace Foam

// ************************************************************************* //
