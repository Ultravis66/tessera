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

\*---------------------------------------------------------------------------*/

#include "cartesianMeshGeneratorHelpers.H"
#include "runSummary.H"
#include "cutCellMesher.H"
#include "layerCellRows.H"
#include "skewnessSmoother.H"
#include "sharpEdgeFaceSplitter.H"
#include "decomposeFaces.H"
#include "cellReplacer.H"
#include "triSurfModifier.H"
#include <sstream>
#include "triSurf.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


void cartesianMeshGenerator::replaceBoundaries()
{
    // Layer dictionaries refer to the surfaces before renaming. Carry their
    // actual destinations through the same merge used to write the mesh.
    DynamicList<label> requested;
    if( meshDict_.isDict("boundaryLayers") && cutCellMesher::enabled(meshDict_)
     && !cutCellMesher::offsetLayers(meshDict_) )
    {
        const layerCellRows::patchSizing sizing(mesh_, meshDict_.subDict("boundaryLayers"));
        if( sizing.hasTargets )
            forAll(sizing.target, p)
                if( sizing.target[p] > 0 && sizing.splitCount[p] > 1 )
                    requested.append(p);
    }
    wordList original(mesh_.boundaries().size());
    forAll(original, p) original[p] = mesh_.boundaries()[p].patchName();
    labelList oldToNew;
    renameBoundaryPatches rbp(mesh_, meshDict_, &oldToNew);
    const bool cutting = cutCellMesher::enabled(meshDict_);
    wordList destinations;
    forAll(original, p)
    {
        const auto& patch = mesh_.boundaries()[oldToNew[p]];
        if( cutting ) cutPatchDestinations_.insert(original[p], patch.patchName());
        if( patch.patchType() != "symmetryPlane" ) continue;
        if( destinations.empty() ) destinations.setSize(surfacePtr_->patches().size());
        forAll(surfacePtr_->patches(), r)
            if( surfacePtr_->patches()[r].name() == original[p] ) destinations[r] = patch.patchName();
    }
    symmetryPlanes_.fit(*surfacePtr_, destinations);
    finalHeightPatches_.clear();
    if( !requested.empty() )
    {
        boolList selected(mesh_.boundaries().size(), false);
        for( const label p : requested ) selected[oldToNew[p]] = true;
        finalHeightPatches_ = findIndices(selected, true);
    }
}

void cartesianMeshGenerator::renumberMesh()
{
    polyMeshGenModifier(mesh_).renumberMesh();
}

void cartesianMeshGenerator::generateMesh()
{
    try
    {
        // cut cells: the cells crossed by the surface are clipped by it, so
        // the boundary steps that move the mesh onto the surface are skipped
        const bool cutCells = cutCellMesher::enabled(meshDict_);
        // offsetLayers: the cut stage builds the boundary layers itself (it
        // cuts at their outer edge and extrudes back to the wall), so the
        // layer steps of the standard path are skipped
        const bool layersFromCut = cutCellMesher::offsetLayers(meshDict_);
        // legacy: the layer steps of original cfMesh, with none of this
        // fork's layer guards (cartesianMeshGeneratorLegacyLayers.C)
        const bool legacyLayers =
            selectedBoundaryLayerArchitecture(meshDict_) == "legacy";
        if( legacyLayers && cutCells )
        {
            FatalErrorIn("void cartesianMeshGenerator::generateMesh()")
                << "boundaryLayerArchitecture legacy cannot be combined with"
                << " cut cells: choose legacyEnhanced or constraintPlanner"
                << exit(FatalError);
        }

        if( controller_.runCurrentStep("templateGeneration") )
        {
            createCartesianMesh();
            if( cutCells )
            {
                // (a const reference keeps the returned dictionary alive)
                const dictionary& cutDict = meshDict_.subOrEmptyDict("cutCell");
                cutCellMesher ccm(mesh_, *octreePtr_, cutDict);
                if( layersFromCut ) ccm.setOffsetLayers(meshDict_);
                else ccm.setSheetLayers(meshDict_);
                // Tiny cut cells are merged with a neighbour (none under a
                // fifth of its grid cell) where the walls are cut and carry
                // no boundary layers: they stall a density-based solver
                // (nozzle with a shock, 2026-11-21: no convergence without,
                // the snapped mesh's answer with). With layers it is off
                // unless asked for. The default layer generator stopped on
                // the merged wall cells of the sphere test. Offset layers
                // stand on the faces of the cut, and the merge takes a third
                // of the cut cells there and fuses their faces: on a pipe
                // 33 000 uneven columns where 46 000 regular ones stood, and
                // the friction factor of a wall-resolved turbulent pipe went
                // from 3 to 12 % low (it was the default with offset layers
                // from 22 to 23 November 2026). The smallest cells of Rotor37,
                // which it was switched on for, are layer cells; it did not
                // remove them.
                if( !cutDict.found("minCellVolumeFraction") )
                    ccm.setMinVolumeFraction
                    (
                        (
                            !layersFromCut
                         && cutDict.lookupOrDefault<bool>("enabled", false)
                         && !meshDict_.found("boundaryLayers")
                        ) ? 0.2 : 0.0
                    );
                ccm.cut(modSurfacePtr_ == nullptr);
                // (a mesh without cells passes checkMesh: say what happened)
                if( mesh_.cells().size() == 0 )
                {
                    FatalErrorIn("void cartesianMeshGenerator::generateMesh()")
                        << "The cut left no cells. Either no part of the grid"
                        << " lies inside the surface (check the surface's"
                        << " orientation and the cell sizes), or the boundary"
                        << " layers asked for take up the whole domain"
                        << exit(FatalError);
                }
            }
        }

        if( controller_.runCurrentStep("surfaceTopology") && !cutCells )
        {
            surfacePreparation();


        }

        if( controller_.runCurrentStep("patchAssignment") && !cutCells )
        {
            // threaded results depend on scheduling (determinism_1 test)
            const singleThreadedScope serial("patchAssignment");
            // Patch assignment moved before surface projection so that
            // mapVerticesOntoSurface has valid patch identity available.
            // edgeExtractor uses only mesh topology + octree -- no
            // dependency on projected surface positions.
            extractPatches();

        }

        if( controller_.runCurrentStep("surfaceProjection") && !cutCells )
        {
            // threaded results depend on scheduling (determinism_1 test)
            const singleThreadedScope serial("surfaceProjection");
            mapMeshToSurface();


            // Re-run patch assignment after projection to correct any
            // misassignments that occurred on the unprojected hex mesh.
            extractPatches();

        }

        if( controller_.runCurrentStep("edgeExtraction") && !cutCells )
        {
            edgeExtractionStep();
        }


        if( controller_.runCurrentStep("boundaryLayerGeneration") && !layersFromCut )
        {
            if( legacyLayers )
                legacyGenerateBoundaryLayers();
            else
                generateBoundaryLayersSafely();
        }

        if( controller_.runCurrentStep("meshOptimisation") && !layersFromCut )
        {
            if( legacyLayers )
            {
                legacyOptimiseFinalMesh();
                legacyProjectSurfaceAfterBackScaling();
            }
            else
                meshOptimisationStep();
        }
        // optional re-projection of drifted wall points before the layers
        // are split (boundaryLayers postBLSnap; skipped on unsafe states)
        if( layersFromCut )
            Info << "Offset layers: the layers were built with the cut" << endl;
        else if( legacyLayers )
            Info << "Legacy layers: the original cfMesh layer steps" << endl;
        else if( finalUntangleRejected_ )
            Info << "Pre-BL snap: skipped -- mesh state unsafe" << endl;
        else if( reprojUnsafe_ )
            Info << "Pre-BL snap: skipped -- re-projection marked unsafe" << endl;
        else
            snapSurfaceBeforeBLRefinement();
        if( controller_.runCurrentStep("boundaryLayerRefinement") && !layersFromCut )
        {
            if( legacyLayers )
                legacyRefBoundaryLayers();
            else
                boundaryLayerRefinementStep();
        }
        // legacy: renumber and rename only, as the original did (with this
        // fork's addressing audits); the fork's layer repairs are left out
        if( legacyLayers )
            renumberAndRenameBoundaries();
        else
            finaliseMesh();
        controller_.workflowCompleted();

    }
    catch(const std::string& message)
    {
        Info << message << endl;
    }
    catch(...)
    {
        WarningIn
        (
            "void cartesianMeshGenerator::generateMesh()"
        ) << "Meshing process terminated!" << endl;
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

cartesianMeshGenerator::cartesianMeshGenerator(const Time& time)
:
    cartesianMeshGenerator(time, dictionary())
{}


cartesianMeshGenerator::cartesianMeshGenerator
(
    const Time& time,
    const dictionary& extraRefinements
)
:
    cartesianMeshGenerator(time, extraRefinements, true)
{}

cartesianMeshGenerator::cartesianMeshGenerator
(
    const Time& time,
    const dictionary& extraRefinements,
    const bool allowLocalRepair
)
:
    db_(time),
    surfacePtr_(NULL),
    modSurfacePtr_(NULL),
    meshDict_
    (
        IOobject
        (
            "meshDict",
            db_.system(),
            db_,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    ),
    octreePtr_(NULL),
    mesh_(time),
    controller_(mesh_),
    nPointsBeforeBL_(0),
    finalUntangleRejected_(false)
{
    if( !allowLocalRepair && meshDict_.isDict("boundaryLayers") )
        meshDict_.subDict("boundaryLayers").remove("localLayerRepair");

    // cut cells need the cells crossed by the surface
    if( cutCellMesher::enabled(meshDict_) )
        meshDict_.set("keepCellsIntersectingBoundary", true);


    // Refinements requested by the quality loop live only in memory.
    if( extraRefinements.size() )
    {
        if( !meshDict_.isDict("objectRefinements") )
            meshDict_.add("objectRefinements", dictionary());
        meshDict_.subDict("objectRefinements").merge(extraRefinements);
    }

    // per-item diagnostics in the log (DiagInfo) only on request
    diagnosticLog::verbose() = meshDict_.lookupOrDefault<bool>("verboseLog", false);
    surfaceMappingSettings::moveStrandedEdgeVertices() = meshDict_.lookupOrDefault<bool>("moveStrandedEdgeVertices", true);

    checkMeshDict cmd(meshDict_);

    fileName surfaceFile = meshDict_.lookup("surfaceFile");
    if( Pstream::parRun() )
        surfaceFile = ".."/surfaceFile;

    surfacePtr_ = new triSurf(db_.path()/surfaceFile);


    //- save meta data with the mesh (surface mesh + its topology info)
    {
        triSurfaceMetaData sMetaData(*surfacePtr_);
        mesh_.metaData().add("surfaceFile", surfaceFile, true);
        mesh_.metaData().add("surfaceMeta", sMetaData.metaData(), true);
    }

    // schema-path: cutCell = /cutCell
    const dictionary& cutCell = meshDict_.isDict("cutCell")
        ? meshDict_.subDict("cutCell") : dictionary::null;
    const word closedWall = cutCell.lookupOrDefault<word>("recoverClosedWall", word());
    if( !closedWall.empty() )
    {
        if( findIndex(surfacePtr_->patchNames(), closedWall) < 0 )
            throw std::runtime_error("Unknown closed wall region: " + std::string(closedWall));
        closedWallParts_ = wordList(1, closedWall);
    }

    if( surfacePtr_->featureEdges().size() != 0 )
    {
        //- create surface patches based on the feature edges
        //- and update the meshDict based on the given data
        triSurfacePatchManipulator manipulator(*surfacePtr_);

        const triSurf* surfaceWithPatches =
            manipulator.surfaceWithPatches(&meshDict_);

        if( !closedWall.empty() )
        {
            // Follow the actual triangle-to-region map through the split.
            // Generated names and user-supplied names can share a prefix.
            VRWGraph facets;
            manipulator.detectedSurfaceRegions(facets);
            const label selected = findIndex(surfacePtr_->patchNames(), closedWall);
            DynamicList<word> parts;
            forAll(facets, r)
            {
                bool included = false, excluded = false;
                forAllRow(facets, r, i)
                {
                    if( (*surfacePtr_)[facets(r,i)].region() == selected ) included = true;
                    else excluded = true;
                }
                if( included && excluded )
                    throw std::runtime_error("Feature splitting merged the selected wall with another region.");
                if( included ) parts.append(surfaceWithPatches->patches()[r].name());
            }
            closedWallParts_ = parts;
        }

        //- delete the old surface and assign the new one
        deleteDemandDrivenData(surfacePtr_);
        surfacePtr_ = surfaceWithPatches;
    }

    // Geometry preprocessing
    // Controls: active, reportOnly, weldNearPoints, weldTolerance,
    //   autoScaleWithCellSize, minFeatureToCellRatio, writeDiagnostics
    if( meshDict_.isDict("geometryPreprocessing") )
    {
        const dictionary& preProcDict =
            meshDict_.subDict("geometryPreprocessing");
        const bool active =
            preProcDict.found("active") ?
            bool(Switch(preProcDict.lookup("active"))) : false;
        if( active )
        {
            const bool reportOnly =
                preProcDict.found("reportOnly") ?
                bool(Switch(preProcDict.lookup("reportOnly"))) : false;
            const bool weldNearPoints =
                preProcDict.found("weldNearPoints") ?
                bool(Switch(preProcDict.lookup("weldNearPoints"))) : true;
            const bool autoScale =
                preProcDict.found("autoScaleWithCellSize") ?
                bool(Switch(preProcDict.lookup("autoScaleWithCellSize"))) : false;
            const scalar minRatio =
                preProcDict.found("minFeatureToCellRatio") ?
                readScalar(preProcDict.lookup("minFeatureToCellRatio")) : 0.20;
            const bool writeDiag =
                preProcDict.found("writeDiagnostics") ?
                bool(Switch(preProcDict.lookup("writeDiagnostics"))) : false;
            scalar weldTol =
                preProcDict.found("weldTolerance") ?
                readScalar(preProcDict.lookup("weldTolerance")) : 1e-4;
            // Auto-scale: weldTol = min(specified, ratio*minCellSize)
            if( autoScale )
            {
                scalar minCellSize = GREAT;
                if( meshDict_.found("minCellSize") )
                    minCellSize = readScalar(meshDict_.lookup("minCellSize"));
                else if( meshDict_.found("maxCellSize") )
                    minCellSize = readScalar(meshDict_.lookup("maxCellSize"));
                const scalar autoTol = minRatio * minCellSize;
                weldTol = Foam::min(weldTol, autoTol);
                Info << "Geometry preprocessing: autoScaleWithCellSize"
                     << " minCellSize=" << minCellSize
                     << " ratio=" << minRatio
                     << " => weldTolerance=" << weldTol << " m" << endl;
            }
            const label nPtsBefore = surfacePtr_->points().size();
            const label nTriBefore = surfacePtr_->size();
            Info << "Geometry preprocessing:" << endl;
            Info << "  Surface: " << nPtsBefore << " points, "
                 << nTriBefore << " facets" << endl;
            Info << "  weldTolerance: " << weldTol << " m" << endl;
            if( reportOnly )
            {
                // Non-mutating scan -- no geometry modification
                meshOctree* scanOctree = new meshOctree(*surfacePtr_);
                meshOctreeCreator
                (
                    *scanOctree,
                    meshDict_
                ).createOctreeBoxes();
                const label nFound = scanNearCoincidentPoints
                (
                    *surfacePtr_,
                    *scanOctree,
                    weldTol,
                    meshDict_,
                    writeDiag
                );
                deleteDemandDrivenData(scanOctree);
                Info << "  Near-coincident pairs found: " << nFound << endl;
                Info << "  No geometry modified (reportOnly true)" << endl;
            }
            else if( weldNearPoints )
            {
                const bool selectiveWeld =
                    preProcDict.found("selectiveWeld") ?
                    bool(Switch(preProcDict.lookup("selectiveWeld"))) : false;

                if( selectiveWeld )
                {
                    // Phase 2C: selective weld -- direct point scan, no octree.
                    // Building a temporary octree here triggers OMP-parallel lazy
                    // cache population on surfacePtr_ mutable members, racing with
                    // the main octree build and corrupting mesh quality.
                    Info << "  selectiveWeld: building approved pair list" << endl;

                    const pointField& pts = surfacePtr_->points();
                    const wordList pNames = surfacePtr_->patchNames();

                    // Build BL patch index set -- honor both per-patch and global nLayers
                    labelHashSet blPatchIdx;
                    if( meshDict_.isDict("boundaryLayers") )
                    {
                        const dictionary& bndL = meshDict_.subDict("boundaryLayers");
                        if( bndL.isDict("patchBoundaryLayers") )
                        {
                            const dictionary& pbl = bndL.subDict("patchBoundaryLayers");
                            forAll(pNames, pi)
                            {
                                if( pbl.isDict(pNames[pi]) )
                                {
                                    const dictionary& pd = pbl.subDict(pNames[pi]);
                                    const label nL = pd.found("nLayers") ?
                                        readLabel(pd.lookup("nLayers")) : 0;
                                    if( nL > 0 ) blPatchIdx.insert(pi);
                                }
                            }
                        }
                        // Global nLayers fallback -- mark all non-explicitly-zero patches as BL
                        if( bndL.found("nLayers") )
                        {
                            const label globalN = readLabel(bndL.lookup("nLayers"));
                            if( globalN > 0 )
                            {
                                forAll(pNames, pi)
                                {
                                    bool explicitlyZero = false;
                                    if( bndL.isDict("patchBoundaryLayers") )
                                    {
                                        const dictionary& pbl =
                                            bndL.subDict("patchBoundaryLayers");
                                        if( pbl.isDict(pNames[pi]) )
                                        {
                                            const dictionary& pd =
                                                pbl.subDict(pNames[pi]);
                                            if( pd.found("nLayers")
                                             && readLabel(pd.lookup("nLayers")) == 0 )
                                                explicitlyZero = true;
                                        }
                                    }
                                    if( !explicitlyZero )
                                        blPatchIdx.insert(pi);
                                }
                            }
                        }
                    }

                    // Build point-to-patch membership
                    List<labelHashSet> ptPatches(surfacePtr_->nPoints());
                    forAll(*surfacePtr_, triI)
                    {
                        const labelledTri& tri = (*surfacePtr_)[triI];
                        forAll(tri, vi)
                            if( tri[vi] >= 0 && tri[vi] < label(ptPatches.size()) )
                                ptPatches[tri[vi]].insert(tri.region());
                    }

                    // Build edge-adjacency set: pairs sharing a triangle edge must never weld
                    std::set<std::pair<label,label>> adjacentPairs;
                    forAll(*surfacePtr_, triI)
                    {
                        const labelledTri& tri = (*surfacePtr_)[triI];
                        for(label i=0; i<3; ++i)
                        {
                            const label v0 = tri[i];
                            const label v1 = tri[(i+1)%3];
                            if( v0 < 0 || v1 < 0 ) continue;
                            const label va = Foam::min(v0, v1);
                            const label vb = Foam::max(v0, v1);
                            if( va != vb )
                                adjacentPairs.insert(std::make_pair(va,vb));
                        }
                    }
                    Info << "  selectiveWeld: adjacency set built, "
                         << label(adjacentPairs.size()) << " edges" << endl;

                    // Build termination patch set once
                    wordHashSet termPatches;
                    if( meshDict_.isDict("boundaryLayers") )
                    {
                        const dictionary& bndL = meshDict_.subDict("boundaryLayers");
                        if( bndL.found("terminationPatches") )
                        {
                            wordList tp(bndL.lookup("terminationPatches"));
                            forAll(tp, i) termPatches.insert(tp[i]);
                        }
                    }

                    labelLongList newPointLabel(surfacePtr_->nPoints());
                    forAll(newPointLabel, pI) newPointLabel[pI] = pI;

                    label nFound = 0;
                    label nAdjacencyRejected = 0;
                    label nNeutralRejected = 0;
                    label nCrossPatchRejected = 0;

                    // Direct O(n^2) scan -- safe, deterministic, no octree needed
                    // At typical surface sizes (~5000 pts) this is <10M comparisons
                    for(label pI=0; pI<label(pts.size()); ++pI)
                    {
                        for(label pJ=pI+1; pJ<label(pts.size()); ++pJ)
                        {
                            if( magSqr(pts[pI]-pts[pJ]) >= sqr(weldTol) ) continue;

                            ++nFound;
                            const label a = pI;
                            const label b = pJ;

                            DynList<word> pNA, pNB;
                            forAllConstIter(labelHashSet, ptPatches[a], it2)
                            {
                                const label r = it2.key();
                                if( r >= 0 && r < label(pNames.size()) )
                                    pNA.append(pNames[r]);
                            }
                            forAllConstIter(labelHashSet, ptPatches[b], it2)
                            {
                                const label r = it2.key();
                                if( r >= 0 && r < label(pNames.size()) )
                                    pNB.append(pNames[r]);
                            }

                            const scalar ratio = mag(pts[pI]-pts[pJ]) / weldTol;

                            // Reject if points share a triangle edge
                            const bool adjacent =
                                adjacentPairs.count(std::make_pair(a,b)) > 0;
                            if( adjacent ) { ++nAdjacencyRejected; continue; }

                            // Reject neutral/termination patch touches
                            bool touchesNeutral = false;
                            forAll(pNA, pi)
                            {
                                bool isBLorTerm = false;
                                forAll(pNames, ni)
                                    if( pNames[ni] == pNA[pi] )
                                        if( blPatchIdx.found(ni) || termPatches.found(pNA[pi]) )
                                            isBLorTerm = true;
                                if( !isBLorTerm ) touchesNeutral = true;
                            }
                            forAll(pNB, pi)
                            {
                                bool isBLorTerm = false;
                                forAll(pNames, ni)
                                    if( pNames[ni] == pNB[pi] )
                                        if( blPatchIdx.found(ni) || termPatches.found(pNB[pi]) )
                                            isBLorTerm = true;
                                if( !isBLorTerm ) touchesNeutral = true;
                            }
                            if( touchesNeutral )
                            {
                                ++nNeutralRejected;
                                continue;
                            }

                            // Require at least one shared BL patch.
                            // Identical-patch-set is too strict for triple-junction
                            // points (blade/hub/periodic) where the two near-coincident
                            // points legitimately have different patch memberships.
                            // Neutral/termination touches already rejected above.
                            bool sharedBLPatch = false;
                            forAllConstIter(labelHashSet, ptPatches[a], iterA)
                            {
                                if( blPatchIdx.found(iterA.key())
                                 && ptPatches[b].found(iterA.key()) )
                                {
                                    sharedBLPatch = true;
                                    break;
                                }
                            }
                            if( !sharedBLPatch )
                            {
                                ++nCrossPatchRejected;
                                continue;
                            }

                            if( !pNA.size() || !pNB.size() ) continue;

                            if( ratio < 0.50 )
                            {
                                newPointLabel[b] = a;
                                Info << "  Approved weld pair: " << a
                                     << " " << b
                                     << " ratio=" << ratio << endl;
                            }
                        }
                    }

                    Info << "  selectiveWeld: " << nFound << " pairs scanned" << endl;
                    Info << "  selectiveWeld: adjacency-rejected = "
                         << nAdjacencyRejected << endl;
                    Info << "  selectiveWeld: neutral-rejected = "
                         << nNeutralRejected << endl;
                    Info << "  selectiveWeld: cross-patch-rejected = "
                         << nCrossPatchRejected << endl;

                    bool anyApproved = false;
                    forAll(newPointLabel, pI)
                        if( newPointLabel[pI] != pI ) { anyApproved = true; break; }

                    if( anyApproved )
                    {
                        triSurfaceCleanupDuplicates cleaner(*surfacePtr_, weldTol);
                        cleaner.mergeApprovedPairs(newPointLabel);
                    }
                    else
                    {
                        Info << "  selectiveWeld: no approved pairs -- surface unchanged" << endl;
                    }
                }
                else
                {
                    // Full weld â proven safe path
                    meshOctree* preprocOctree = new meshOctree(*surfacePtr_);
                    meshOctreeCreator
                    (
                        *preprocOctree,
                        meshDict_
                    ).createOctreeBoxes();
                    triSurfaceCleanupDuplicates cleaner(*preprocOctree, weldTol);
                    cleaner.mergeIdentities();
                    deleteDemandDrivenData(preprocOctree);
                }
                const label nPtsAfter = surfacePtr_->points().size();
                const label nTriAfter = surfacePtr_->size();
                Info << "  After:  " << nPtsAfter << " points, "
                     << nTriAfter << " facets" << endl;
                Info << "  Welded: " << (nPtsBefore - nPtsAfter)
                     << " points, removed "
                     << (nTriBefore - nTriAfter)
                     << " degenerate facets" << endl;
                if( writeDiag )
                    Info << "  writeDiagnostics: VTK output not yet implemented" << endl;
            }
        }
    }

    if( meshDict_.found("anisotropicSources") )
    {
        surfaceMeshGeometryModification surfMod(*surfacePtr_, meshDict_);

        modSurfacePtr_ = surfMod.modifyGeometry();

        octreePtr_ = new meshOctree(*modSurfacePtr_);
    }
    else
    {
        octreePtr_ = new meshOctree(*surfacePtr_);
    }

    meshOctreeCreator(*octreePtr_, meshDict_).createOctreeBoxes();

    generateMesh();
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

cartesianMeshGenerator::~cartesianMeshGenerator()
{
    deleteDemandDrivenData(surfacePtr_);
    deleteDemandDrivenData(modSurfacePtr_);
    deleteDemandDrivenData(octreePtr_);
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// Mesh quality alone cannot detect a wall that was absent from the first pass.
word cartesianMeshGenerator::missingRequiredCutWall() const
{
    if( !cutCellMesher::enabled(meshDict_) ) return word();

    HashTable<label> written;
    const auto& patches = mesh_.boundaries();
    forAll(patches, p) written.insert(patches[p].patchName(), p);

    // The usual case only needs patch metadata. Inspect source triangles
    // when a wall destination is empty: unused region declarations are legal.
    const auto& source = surfacePtr_->patches();
    boolList missing(source.size(), false);
    bool anyMissing = false;
    forAll(source, r)
    {
        const word& name = source[r].name();
        const auto mapped = cutPatchDestinations_.find(name);
        const word& destination = mapped == cutPatchDestinations_.end() ? name : mapped();
        const auto found = written.find(destination);
        const bool absent = found == written.end();
        if( !absent && patches[found()].patchSize() ) continue;
        if( (absent ? source[r].geometricType() : patches[found()].patchType()) != "wall" ) continue;
        missing[r] = true;
        anyMissing = true;
    }
    if( !anyMissing ) return word();

    // schema-path: cutCell = /cutCell
    const dictionary& cutCell = meshDict_.subOrEmptyDict("cutCell");
    const wordList optional = cutCell.lookupOrDefault<wordList>("optionalWallPatches", wordList());
    // (a wall with every triangle past the boundary of the domain has no faces to lose)
    const wordList& past = cutCellMesher::lastPatchesPastBoundary();
    forAll(source, r)
        if( missing[r]
         && (findIndex(optional, source[r].name()) >= 0 || findIndex(past, source[r].name()) >= 0) )
            missing[r] = false;
    forAll(*surfacePtr_, t)
    {
        const auto& tri = (*surfacePtr_)[t];
        const label r = tri.region();
        if( r >= 0 && r < missing.size() && missing[r]
         && mag(tri.area(surfacePtr_->points())) > VSMALL )
            return source[r].name();
    }
    return word();
}


void cartesianMeshGenerator::writeMesh() const
{
    runSummary::cells(mesh_.cells().size());

    // CFMitch V4.8
    //
    // OpenFOAM's default ASCII precision can be only six significant
    // digits.  That is insufficient for thin boundary layers and can
    // turn an in-memory valid pyramid into an invalid solver-read
    // pyramid during serialization.
    //
    // Preserve the requested file format, but guarantee enough decimal
    // digits for an exact scalar round trip.  Binary output is unaffected.
    const unsigned int requestedPrecision =
        IOstream::defaultPrecision();

    const unsigned int losslessPrecision =
        std::numeric_limits<scalar>::max_digits10;

    const unsigned int effectivePrecision =
        requestedPrecision < losslessPrecision
      ? losslessPrecision
      : requestedPrecision;

    IOstream::defaultPrecision(effectivePrecision);

    Info
        << "CFMITCH V4.8 LOSSLESS MESH WRITE:"
        << " requestedPrecision=" << requestedPrecision
        << " effectivePrecision=" << effectivePrecision
        << " scalarBytes=" << sizeof(scalar)
        << " upgraded="
        << (
               effectivePrecision != requestedPrecision
             ? "yes"
             : "no"
           )
        << endl;


    mesh_.write();

    // Do not change precision globally for any later application output.
    IOstream::defaultPrecision(requestedPrecision);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


}// End namespace Foam

// ************************************************************************* //
