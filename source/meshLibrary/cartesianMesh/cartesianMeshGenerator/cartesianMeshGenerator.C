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
#include "conformSurfaceEdges.H"
#include "facetIslands.H"
#include "flatFaces.H"
#include "meshQualitySettings.H"
#include "raggedPatches.H"
#include "cutCellMesher.H"
#include "narrowGaps.H"
#include "crossingParts.H"
#include "meshOctreeAddressing.H"
#include "polyMeshGenModifier.H"
#include "threadBudget.H"
#include "layerCellRows.H"
#include "skewnessSmoother.H"
#include "sharpEdgeFaceSplitter.H"
#include "decomposeFaces.H"
#include "cellReplacer.H"
#include "triSurfModifier.H"
#include <sstream>
#include "triSurf.H"
#include "snappedPatchFidelity.H"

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
    // The feature splitter may already have expanded the layer
    // dictionary to blade_0, blade_1, ... . Resolve it before the
    // write-time rename, while the source labels still match.
    const labelHashSet layerSources=layeredPatches();
    boolList populated(mesh_.boundaries().size(),false);
    forAll(populated,p) populated[p]=mesh_.boundaries()[p].patchSize()>0;
    wordList original(mesh_.boundaries().size());
    forAll(original, p) original[p] = mesh_.boundaries()[p].patchName();
    labelList oldToNew;
    renameBoundaryPatches rbp(mesh_, meshDict_, &oldToNew);
    wordHashSet unlayered;
    finalLayerNames_.clear();
    patchDestinations_.clear();
    wordList destinations;
    forAll(original, p)
    {
        const auto& patch = mesh_.boundaries()[oldToNew[p]];
        patchDestinations_.insert(original[p], patch.patchName());
        if( populated[p] )
        {
            if( layerSources.found(p) ) finalLayerNames_.insert(patch.patchName());
            else unlayered.insert(patch.patchName());
        }
        if( patch.patchType() != "symmetryPlane" ) continue;
        if( destinations.empty() ) destinations.setSize(surfacePtr_->patches().size());
        forAll(surfacePtr_->patches(), r)
            if( surfacePtr_->patches()[r].name() == original[p] ) destinations[r] = patch.patchName();
    }
    // A destination shared with an unlayered region has no
    // unambiguous layer policy for its individual faces.
    forAllConstIter(wordHashSet,unlayered,it) finalLayerNames_.erase(it.key());
    symmetryPlanes_.fit(*surfacePtr_, destinations);
    // A symmetryPlane patch must lie in one plane. Both sides of a tunnel in
    // one patch do not: that is what the type symmetry is for. (The mesh was
    // refused at the very end for it.)
    forAll(mesh_.boundaries(), p)
    {
        const word name = mesh_.boundaries()[p].patchName();
        if( mesh_.boundaries()[p].patchType() != "symmetryPlane" || !mesh_.boundaries()[p].patchSize()
         || symmetryPlanes_.single(name) ) continue;
        polyMeshGenModifier(mesh_).boundariesAccess()[p].patchType() = "symmetry";
        Info<< "Symmetry planes: patch " << name << " lies in more than one plane, which the type symmetryPlane"
            << " does not allow; it is written with the type symmetry (use that in the fields too, or give each"
            << " plane its own patch)" << endl;
    }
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
            if( cutCells && cutCellMesher::window().active() )
            {
                // (a round of the retreat: only the grid cells round the places where the last mesh failed)
                const cutCellMesher::remeshWindow& window = cutCellMesher::window();
                meshOctreeAddressing::leafFilter() = [&window](const point& x) { return window.inOuter(x); };
                createCartesianMesh();
                meshOctreeAddressing::leafFilter() = nullptr;
                Info<< "Remesh window: " << label(mesh_.cells().size()) << " grid cells, round "
                    << window.size() << " places" << endl;
            }
            else createCartesianMesh();
            if( cutCells )
            {
                if( !cutCellMesher::window().active() && label(mesh_.cells().size()) >= 100000 )
                    cutCellMesher::localRepairRounds() = true;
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
                if( modSurfacePtr_ == nullptr )
                {
                    bareTaper_ = ccm.bareTaper();
                    taperTips_ = ccm.taperTips();
                }
                else
                {
                    // anisotropicSources: the surface was squeezed and cut like that. The mesh goes back to the true
                    // coordinates here, before the layers and the repairs, and what follows measures against the true
                    // surface. (It was only done at the end of the smoothing of a snapped mesh, which a cut mesh does
                    // not come to: an orifice stretched twofold along its axis was written half as long as it is.)
                    polyMeshGenGeometryModification(mesh_, meshDict_).revertGeometryModification();
                    mesh_.clearAddressingData();
                    deleteDemandDrivenData(modSurfacePtr_);
                    deleteDemandDrivenData(octreePtr_);
                    octreePtr_ = new meshOctree(*surfacePtr_);
                    meshOctreeCreator(*octreePtr_, meshDict_).createOctreeWithRefinedBoundary(20, 30);
                    Info<< "Cut cells: the mesh is stretched back to the surface's own coordinates (anisotropicSources)" << endl;
                }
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
                if
                (
                    cutCellMesher::stopEarly().missingWall && cutCellMesher::mayKeepThinParts(meshDict_)
                 && !cutCellMesher::window().active() && cutLeftOutWall()
                )
                {
                    stoppedEarly_ = true;
                    return;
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
            tracePatchArea("assigned");
        }

        if( controller_.runCurrentStep("surfaceProjection") && !cutCells )
        {
            // threaded results depend on scheduling (determinism_1 test)
            const singleThreadedScope serial("surfaceProjection");
            mapMeshToSurface();


            // Re-run patch assignment after projection to correct any
            // misassignments that occurred on the unprojected hex mesh.
            extractPatches();
            tracePatchArea("reassigned");
        }

        if( controller_.runCurrentStep("edgeExtraction") && !cutCells )
        {
            edgeExtractionStep();
            tracePatchArea("edges");
            traceWalls("edges");
        }


        if( controller_.runCurrentStep("boundaryLayerGeneration") && !layersFromCut )
        {
            if( legacyLayers )
                legacyGenerateBoundaryLayers();
            else
            {
                if( cutCells && !repairBeforeLayers() )
                {
                    stoppedEarly_ = true;
                    return;
                }
                generateBoundaryLayersSafely();
            }
            if( !cutCells ) tracePatchArea("layers");
            traceWalls("layers");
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
            traceWalls("optimisation");
        }
        // optional re-projection of drifted wall points before the layers
        // are split (boundaryLayers postBLSnap; skipped on unsafe states)
        if( layersFromCut )
            Info << "Offset layers: the layers were built with the cut" << endl;
        else if( legacyLayers )
            Info << "Legacy layers: the original cfMesh layer steps" << endl;
        else
            snapBeforeLayerSplit();
        if( controller_.runCurrentStep("boundaryLayerRefinement") && !layersFromCut )
        {
            if( legacyLayers )
                legacyRefBoundaryLayers();
            else
            {
                // The wall points that the untangling took off the surface go back while the layers are one cell yet, with
                // room to move. In the thin cells of a finished stack a third of such places could not be mended any more.
                layersWhole_ = true;
                if( !cutCells )
                {
                    mendSnappedWalls();
                    withoutLayersWhereWallIsOff();
                }
                layersWhole_ = false;
                beforeLayers_.reset();
                traceWalls("mending the wall under the sheet");
                boundaryLayerRefinementStep();
            }
            traceWalls("layer refinement");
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

// The surface and the octree of the mesher before, for the next one with the same settings: the rounds at the
// places where the layers failed normally change neither. Thin-part refinement at a tapered edge
// is an exception because the octree builder uses the locations of the failed stacks.
namespace
{
    struct surfaceAndOctree
    {
        bool keep = false;
        std::string madeFrom;                   // (the settings as they were before the surface was read)
        dictionary meshDict, metaData;
        wordList closedWallParts;
        const triSurf* surface = nullptr;
        meshOctree* octree = nullptr;
        // The surface alone does for a round that only asks for finer cells somewhere. Reading a car of 8.5
        // million triangles and dividing it into its 558 patches took 7.6 s of every round, on one thread.
        std::string surfaceFrom;                // (the settings without objectRefinements, where rounds add theirs)
        dictionary surfaceDict;                 // those settings with the names of the divided patches
        // The octree does as well if that round asks for what this one had and more: it is refined further
        // (made again it took 14 of the 24 s of the car's shorter rounds).
        label globalLevel = -1;                 // the level of its largest cells, -1: not known
        bool taper = false;                     // it was refined at places where layers failed
        bool asksForMore(const dictionary& now) const
        {
            // schema-path: now = /
            const auto text = [](const entry& e) { OStringStream s; s.precision(std::numeric_limits<scalar>::max_digits10); s << e; return s.str(); };
            const dictionary before = meshDict.subOrEmptyDict("objectRefinements");
            if( meshDict.found("objectRefinements") && !meshDict.isDict("objectRefinements") ) return false;
            if( !now.isDict("objectRefinements") ) return before.empty();
            const dictionary& wanted = now.subDict("objectRefinements");
            // (layers of boxes round an object are counted from the boxes there are: not the same a second time)
            forAllConstIter(dictionary, wanted, iter)
            {
                if( !iter().isDict() ) continue;
                // schema-path: object = /objectRefinements/<name>
                const dictionary& object = iter().dict();
                if( object.found("refinementThickness") ) return false;
            }
            forAllConstIter(dictionary, before, iter)
            {
                const word& name = iter().keyword();
                if( !wanted.found(name, false, false) || text(wanted.lookupEntry(name, false, false)) != text(iter()) ) return false;
            }
            return true;
        }
        void clearOctree() { deleteDemandDrivenData(octree); madeFrom.clear(); }
        void clear() { clearOctree(); deleteDemandDrivenData(surface); surfaceFrom.clear(); }
    };
    surfaceAndOctree& lastOctree() { static surfaceAndOctree s; return s; }
}

void cartesianMeshGenerator::keepOctree(const bool yes)
{
    lastOctree().keep = yes;
    if( !yes ) lastOctree().clear();
}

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
    const bool allowLocalRepair,
    const bool standardSheet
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

    // A paired comparison must first produce the same ordinary mesh as
    // if recovery had never been requested. In particular this preserves
    // patch limits, child checks and the normal keep-whole retries. Only
    // the optional final candidate reads the original switches from disk.
    if( cutCellMesher::snappedOffsetLayers(meshDict_) ) cutCellMesher::offsetLayersFromSheet(meshDict_);
    if( cutCellMesher::sheetLayersPlanned() && meshDict_.isDict("boundaryLayers")
     && selectedBoundaryLayerArchitecture(meshDict_) == "legacyEnhanced" )
        meshDict_.subDict("boundaryLayers").set("boundaryLayerArchitecture", word("constraintPlanner"));
    if( !cutCellMesher::offsetLayersInstead().empty() && meshDict_.isDict("boundaryLayers") && cutCellMesher::enabled(meshDict_) )
        meshDict_.subDict("boundaryLayers").set("boundaryLayerArchitecture", word("offsetLayers"));
    if( standardSheet && meshDict_.isDict("boundaryLayers") )
    {
        dictionary& bl=meshDict_.subDict("boundaryLayers");
        bl.remove("preRefBLAutoRepair");
        bl.remove("heightFirstQualityRepair");
    }

    // cut cells need the cells crossed by the surface
    if( cutCellMesher::enabled(meshDict_) )
        meshDict_.set("keepCellsIntersectingBoundary", true);


    zonesAsked_ = meshDict_.isDict("objectRefinements") ? dictionary(meshDict_.subDict("objectRefinements")) : dictionary();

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

    {
        OStringStream settings;
        settings.precision(std::numeric_limits<scalar>::max_digits10);
        settings << static_cast<const dictionary&>(meshDict_);
        // meshOctreeCreator::createOctreeBoxes can call failedLayerEdges.
        // partFraction also depends on the active fallback stage. The dictionary
        // alone then misses refinements near a retreat (NACA sharp taper).
        const auto& spots=cutCellMesher::layerRetreatSpots();
        const scalar fraction=!spots.empty() && cutCellMesher::offsetLayers(meshDict_)
            ? cutCellMesher::partFraction(meshDict_.subOrEmptyDict("boundaryLayers")) : 0;
        const bool reusable=!(fraction>0 && spots.size()>4096);
        if( reusable && fraction>0 )
        {
            settings << "\ntaper " << fraction << ' ';
            for( const auto& spot : spots )
                settings << spot.at << ' ' << spot.full << ' ' << spot.depth << ' ' << spot.h << ' ';
        }
        if( reusable ) madeFrom_ = settings.str();
        surfaceAndOctree& last = lastOctree();
        if( reusable && last.octree && last.madeFrom == madeFrom_ )
        {
            Info<< "Remesh window: reused the unchanged surface and octree" << endl;
            static_cast<dictionary&>(meshDict_) = last.meshDict;
            mesh_.metaData().merge(last.metaData);
            closedWallParts_ = last.closedWallParts;
            surfacePtr_ = last.surface; last.surface = nullptr;
            octreePtr_ = last.octree; last.octree = nullptr;
            globalLevel_ = last.globalLevel; madeWithTaper_ = last.taper;
            surfaceFrom_ = last.surfaceFrom;            // (for the round after this one)
            generateMesh();
            return;
        }
        madeWithTaper_ = fraction > 0;
        // (a surface that is changed once more on the way to the octree is read again)
        if
        (
            cutCellMesher::enabled(meshDict_) && !Pstream::parRun() && !meshDict_.found("anisotropicSources")
         && !meshDict_.subOrEmptyDict("geometryPreprocessing").lookupOrDefault<bool>("active", false)
         && !meshDict_.subOrEmptyDict("geometryPreprocessing").lookupOrDefault<bool>("reportOnly", false)
        )
        {
            dictionary without(static_cast<const dictionary&>(meshDict_));
            without.remove("objectRefinements");
            OStringStream s;
            s.precision(std::numeric_limits<scalar>::max_digits10);
            s << without;
            surfaceFrom_ = s.str();
        }
    }

    checkMeshDict cmd(meshDict_);

    if( !surfaceFrom_.empty() && lastOctree().surface && lastOctree().surfaceFrom == surfaceFrom_ )
    {
        surfaceAndOctree& last = lastOctree();
        Info<< "Reused the surface of the round before" << endl;
        dictionary settings(last.surfaceDict);
        if( meshDict_.isDict("objectRefinements") ) settings.add("objectRefinements", dictionary(meshDict_.subDict("objectRefinements")));
        static_cast<dictionary&>(meshDict_) = settings;
        mesh_.metaData().merge(last.metaData);
        closedWallParts_ = last.closedWallParts;
        surfacePtr_ = last.surface; last.surface = nullptr;
        if( !std::getenv("CFMESH_FRESH_OCTREE") && last.octree && last.globalLevel >= 0 && !last.taper && !madeWithTaper_ && last.asksForMore(meshDict_) )
        {
            Info<< "Reused the octree of the round before, refined further" << endl;
            octreePtr_ = last.octree; last.octree = nullptr;
            globalLevel_ = last.globalLevel;
            scopeTimer timer_("start: octree refined further");
            meshOctreeCreator(*octreePtr_, meshDict_).refineFurther(globalLevel_);
        }
        else
        {
            last.clearOctree();
            { scopeTimer timer_("start: octree root"); octreePtr_ = new meshOctree(*surfacePtr_); }
            scopeTimer timer_("start: octree");
            meshOctreeCreator creator(*octreePtr_, meshDict_);
            creator.createOctreeBoxes();
            globalLevel_ = creator.globalLevel();
        }
        generateMesh();
        return;
    }
    lastOctree().clear();
    globalLevel_ = -1;

    fileName surfaceFile = meshDict_.lookup("surfaceFile");
    if( Pstream::parRun() )
        surfaceFile = ".."/surfaceFile;

    triSurf* inputSurface = nullptr;
    { scopeTimer timer_("start: reading the surface"); inputSurface = new triSurf(db_.path()/surfaceFile); }
    surfacePtr_ = inputSurface;
    const bool reportOnlySurface=meshDict_.isDict("geometryPreprocessing")
        && meshDict_.subDict("geometryPreprocessing").lookupOrDefault<bool>("reportOnly",false);
    // (before anything is made from the surface; the parts still have no points in common where they only touch)
    if( !reportOnlySurface && !Pstream::parRun() )
    {
        narrowGaps::joinTouching(*inputSurface);
        // (cut cells know which side of which part they are on; a snapped mesh needs an edge where two parts cross)
        if( !cutCellMesher::enabled(meshDict_) && meshDict_.lookupOrDefault<bool>("trimCrossingParts", true) )
            crossingParts::trim(*inputSurface, meshDict_);
    }
    if( !reportOnlySurface )
    {
        scopeTimer timer_("start: edges of the surface that meet");
        const label count=conformSurfaceEdges(*inputSurface);
        runSummary::set("conformedSurfaceEdges",double(count));
        if( count ) Info<< "Surface reconstruction: subdivided " << count
            << " edges at existing vertices without moving points" << endl;
        const label nSeam = conformPatchSeams(*inputSurface);
        runSummary::set("seamPointsBetweenPatches", double(nSeam));
        if( nSeam ) Info<< "Seams between patches: " << nSeam << " points of one put into the edges of another that they lie on" << endl;
    }


    //- save meta data with the mesh (surface mesh + its topology info)
    {
        scopeTimer timer_("start: surface meta data");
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

    markSharpEdges();

    labelList cutFrom;                  // the patch of the input that each piece between the sharp edges is of
    if( surfacePtr_->featureEdges().size() != 0 )
    {
        scopeTimer timer_("start: patches from the feature edges");
        //- create surface patches based on the feature edges
        //- and update the meshDict based on the given data
        triSurfacePatchManipulator manipulator(*surfacePtr_);

        const triSurf* surfaceWithPatches =
            manipulator.surfaceWithPatches(&meshDict_);

        {
            // (the triangles of the new surface are in another order)
            VRWGraph facets;
            manipulator.detectedSurfaceRegions(facets);
            cutFrom.setSize(facets.size(), -1);
            forAll(facets, r) if( facets.sizeOfRow(r) ) cutFrom[r] = (*surfacePtr_)[facets(r, 0)].region();
        }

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

    if( !surfaceFrom_.empty() )
    {
        lastOctree().surfaceDict = meshDict_;
        lastOctree().surfaceDict.remove("objectRefinements");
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
        scopeTimer timer_("start: octree root");
        octreePtr_ = new meshOctree(*surfacePtr_);
    }

    // The named domains and feature splits must be final before adding
    // transient patch sizing to the same dictionary the octree consumes.
    if( !cutCellMesher::enabled(meshDict_) && !Pstream::parRun()
     && meshDict_.lookupOrDefault<bool>("protectNarrowPatches", true) )
        snappedPatchFidelity::protect(*surfacePtr_, meshDict_);

    narrowGaps::lastSealed() = narrowGaps::sealing();
    const bool seals = !Pstream::parRun() && !modSurfacePtr_
        && narrowGaps::read(meshDict_, cutCellMesher::smallestRefinedCell()).seal;
    if( seals ) narrowGaps::markTouching(*surfacePtr_);
    bool divided = Pstream::parRun() || modSurfacePtr_;
    for( label round = 0; ; ++round )
    {
        meshOctreeCreator creator(*octreePtr_, meshDict_);
        { scopeTimer timer_("start: octree"); creator.setSizes(); }
        // (large triangles that face a gap in part have one width for all of it: small ones there, and the sizes once more)
        if( !divided )
        {
            divided = true;
            const narrowGaps::settings gaps = narrowGaps::read(meshDict_, cutCellMesher::smallestRefinedCell());
            triSurf& surface = const_cast<triSurf&>(*surfacePtr_);
            if( (gaps.seal || (gaps.below > 0 && gaps.levels > 0)) && narrowGaps::divide(surface, narrowGaps::last()) )
            {
                narrowGaps::lastSealed() = narrowGaps::sealing();
                if( seals ) narrowGaps::markTouching(*surfacePtr_);
                deleteDemandDrivenData(octreePtr_);
                octreePtr_ = new meshOctree(*surfacePtr_);
                --round;
                continue;
            }
        }
        // Gaps still narrower than the cells there will be are filled, and the sizes set again for the new surface. (Once:
        // what is left after that are slits under half a cell wide, at the ends of the filling. Filled as well, they left more.)
        if( seals && round < 1 && narrowGaps::last().nToSeal )
        {
            triSurf& surface = const_cast<triSurf&>(*surfacePtr_);
            if( narrowGaps::seal(surface, narrowGaps::read(meshDict_, cutCellMesher::smallestRefinedCell()), narrowGaps::last()) )
            {
                // (CFMESH_TRACE_GAPS=2: the surface after each round, to look at)
                if( std::getenv("CFMESH_TRACE_GAPS") && std::string(std::getenv("CFMESH_TRACE_GAPS")) == "2" )
                    surface.writeSurface(db_.path()/("sealed" + std::to_string(round) + ".ftr"));
                deleteDemandDrivenData(octreePtr_);
                octreePtr_ = new meshOctree(*surfacePtr_);
                continue;
            }
        }
        narrowGaps::reportSealed();
        { scopeTimer timer_("start: octree"); creator.createOctreeBoxes(); }
        globalLevel_ = creator.globalLevel();
        break;
    }

    // (the pieces that may be meshed as one: those of one patch, and of patches nothing different is asked for)
    labelList kind;
    joinRaggedPatches(cutFrom, kind);
    // (now that the size of the cells is known. The layers of the original stay as they were, unless the key is there)
    if( (cutFrom.size() || kind.size()) && !modSurfacePtr_ && !Pstream::parRun() && !cutCellMesher::enabled(meshDict_) )
    {
        // schema-path: bl = /boundaryLayers
        const dictionary& bl = meshDict_.isDict("boundaryLayers") ? meshDict_.subDict("boundaryLayers") : dictionary::null;
        const bool original = bl.lookupOrDefault<word>("boundaryLayerArchitecture", word()) == "legacy";
        if( meshDict_.lookupOrDefault<bool>("joinFacetIslands", !original) )
        {
            scopeTimer timer_("start: pieces of the surface that no cell fits on");
            // (pieces that came later, by the filling of gaps, are left alone)
            const label nBefore = cutFrom.size(), nNow = surfacePtr_->patches().size();
            if( kind.size() != nNow )
            {
                cutFrom.setSize(nNow);
                for( label r = nBefore; r < nNow; ++r ) cutFrom[r] = -1;
                kind = cutFrom;
            }
            const std::vector<label> was(namedRegion_.empty() ? size_t(surfacePtr_->size()) : size_t(0));
            std::vector<label>& named = namedRegion_;
            if( named.empty() )
            {
                named.resize(surfacePtr_->size());
                forAll(*surfacePtr_, t) named[t] = (*surfacePtr_)[t].region();
            }
            const label nJoined = facetIslands::join
            (
                const_cast<triSurf&>(*surfacePtr_), kind, [&](const point& p) { return octreeCellSizeAt(p); }
            );
            // (names to give back at the end only where a piece went to another patch)
            if( was.size() )
            {
                bool other = false;
                forAll(*surfacePtr_, t)
                    other = other || (named[t] != (*surfacePtr_)[t].region() && nameOfInput(named[t]) != nameOfInput((*surfacePtr_)[t].region()));
                if( !other ) std::vector<label>().swap(named);
            }
            runSummary::set("facetIslandsJoined", double(nJoined));
            if( nJoined )
                Info<< "Sharp edges: " << nJoined << " pieces of the surface between them are narrower than the cells there;"
                    << " each is meshed as part of the wall beside it (joinFacetIslands no: every piece by itself)" << endl;
        }
    }
    // (2: the surface with the pieces that are meshed each by itself, to look at)
    if( std::getenv("CFMESH_TRACE_PATCHES") && std::string(std::getenv("CFMESH_TRACE_PATCHES")) == "2" )
        surfacePtr_->writeSurface(db_.path()/"pieces.ftr");

    generateMesh();
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

cartesianMeshGenerator::~cartesianMeshGenerator()
{
    // (cut cells only: the snapped mesher makes its octree again on the way, from a surface it has changed)
    surfaceAndOctree& last = lastOctree();
    const bool keepBoth = !madeFrom_.empty() && octreePtr_;
    if( last.keep && (keepBoth || !surfaceFrom_.empty()) && surfacePtr_ && !modSurfacePtr_ && cutCellMesher::enabled(meshDict_) )
    {
        last.clear();
        last.surfaceFrom = surfaceFrom_;
        last.madeFrom = madeFrom_;
        last.meshDict = meshDict_;
        last.metaData = dictionary();
        for( const word& name : {word("surfaceFile"), word("surfaceMeta")} )
            if( mesh_.metaData().found(name) ) last.metaData.add(mesh_.metaData().lookupEntry(name, false, false));
        last.closedWallParts = closedWallParts_;
        last.surface = surfacePtr_; surfacePtr_ = nullptr;
        if( keepBoth ) { last.octree = octreePtr_; octreePtr_ = nullptr; last.globalLevel = globalLevel_; last.taper = madeWithTaper_; }
        // (the octree refers to the surface: it goes first)
        deleteDemandDrivenData(octreePtr_);
    }
    deleteDemandDrivenData(surfacePtr_);
    deleteDemandDrivenData(modSurfacePtr_);
    deleteDemandDrivenData(octreePtr_);
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// A snapped mesh follows an edge of the surface only where the surface says that it is one: an .fms file has them, an STL
// has none, and there the mesh cut every edge off by up to half a cell and nothing said so. (A cube of ten cells a side:
// 15 % of its faces' area and 8 % of its volume gone.) So the edges of a surface without any are found here, by their angle.
// Cut cells find them on their own.
void cartesianMeshGenerator::markSharpEdges()
{
    if( !surfacePtr_ || surfacePtr_->featureEdges().size() || cutCellMesher::enabled(meshDict_) || Pstream::parRun() ) return;
    // (the layers of the original stay as they were, unless the key is there)
    // schema-path: bl = /boundaryLayers
    const dictionary& bl = meshDict_.isDict("boundaryLayers") ? meshDict_.subDict("boundaryLayers") : dictionary::null;
    const bool original = bl.lookupOrDefault<word>("boundaryLayerArchitecture", word()) == "legacy";
    // schema-path: meshDict_ = /
    const scalar angle = meshDict_.lookupOrDefault<scalar>("featureAngle", original ? 0 : 45);
    if( angle <= 0 || angle >= 180 ) return;
    scopeTimer timer_("start: sharp edges of the surface");
    triSurf& surf = const_cast<triSurf&>(*surfacePtr_);
    // How many pieces they part the surface into. A surface that is rough all over has no edges to follow. (Pieces of the
    // wall, whatever patches it has: a propeller of 87 for each blade was taken for rough because the ragged border of two
    // of its patches parted it into 3361, and the edges of its blades were cut off)
    const VRWGraph& edgeFacets = surf.edgeFacets();
    const vectorField& normals = surf.facetNormals();
    const scalar least = Foam::cos(angle*constant::mathematical::pi/180);
    std::vector<label> with(surf.size());
    for( size_t i = 0; i < with.size(); ++i ) with[i] = label(i);
    const auto top = [&](label i) { while( with[i] != i ) i = with[i] = with[with[i]]; return i; };
    label nSharp = 0;
    forAll(edgeFacets, e)
    {
        if( edgeFacets.sizeOfRow(e) != 2 ) continue;
        const label a = edgeFacets(e, 0), b = edgeFacets(e, 1);
        if( (normals[a] & normals[b]) < least*mag(normals[a])*mag(normals[b]) ) { nSharp += surf[a].region() == surf[b].region(); continue; }
        const label x = top(a), y = top(b);
        if( x != y ) with[max(x, y)] = min(x, y);
    }
    if( !nSharp ) return;
    label nPieces = 0;
    for( size_t i = 0; i < with.size(); ++i ) nPieces += with[i] == label(i);
    const label most = 1000 + 4*surf.patches().size();
    if( nPieces > most )
    {
        Info<< "Snapped mesh: the edges of the surface sharper than " << angle << " degrees part it into " << nPieces
            << " pieces, more than " << most << ": they are not followed, and the mesh cuts them off by up to half a cell"
            << " (featureAngle sets the angle)" << endl;
        return;
    }
    triSurfaceDetectFeatureEdges(surf, angle).detectFeatureEdges();
    Info<< "Snapped mesh: the surface names no sharp edges; " << nSharp << " found in it, sharper than " << angle
        << " degrees, are followed (featureAngle, 0 switches this off)" << endl;
}


// Patches of one wall whose border no line of the mesh can follow (raggedPatches.H) are meshed as one from here on.
// (the regions of a patch that was cut along its sharp edges are named <patch>_<number>)
word cartesianMeshGenerator::nameOfInput(const label region) const
{
    const word& name = surfacePtr_->patches()[region].name();
    const dictionary& renamed = meshDict_.subOrEmptyDict("renameBoundary").subOrEmptyDict("newPatchNames");
    return renamed.isDict(name) ? renamed.subDict(name).lookupOrDefault<word>("newName", name) : name;
}


void cartesianMeshGenerator::joinRaggedPatches(labelList& cutFrom, labelList& kind)
{
    namedRegion_.clear();
    if( modSurfacePtr_ || Pstream::parRun() || cutCellMesher::enabled(meshDict_) || !surfacePtr_ || !octreePtr_ ) return;
    // (the layers of the original stay as they were, unless the key is there)
    // schema-path: bl = /boundaryLayers
    const dictionary& bl = meshDict_.isDict("boundaryLayers") ? meshDict_.subDict("boundaryLayers") : dictionary::null;
    const bool original = bl.lookupOrDefault<word>("boundaryLayerArchitecture", word()) == "legacy";
    // schema-path: meshDict_ = /
    if( !meshDict_.lookupOrDefault<bool>("joinRaggedPatches", !original) ) return;
    scopeTimer timer_("start: patches with a ragged border");
    triSurf& surface = const_cast<triSurf&>(*surfacePtr_);
    const label nRegions = surface.patches().size();
    // (pieces that came later, by the filling of gaps, are left alone)
    if( cutFrom.size() )
    {
        const label nBefore = cutFrom.size();
        cutFrom.setSize(nRegions);
        for( label r = nBefore; r < nRegions; ++r ) cutFrom[r] = -1;
    }
    // Two pieces may be meshed as one wall if they are walls and nothing is asked for the one that is not for the other
    const dictionary& renamed = meshDict_.subOrEmptyDict("renameBoundary").subOrEmptyDict("newPatchNames");
    std::vector<std::string> wants(nRegions);
    {
        std::map<word, std::string> lists;
        forAllConstIter(dictionary, bl, it)
        {
            if( it().isDict() ) continue;
            const ITstream& is = it().stream();
            forAll(is, i) if( is[i].isWord() ) lists[is[i].wordToken()] += std::string(it().keyword()) + ' ';
        }
        for( label r = 0; r < nRegions; ++r )
        {
            const word& name = surface.patches()[r].name();
            word type = surface.patches()[r].geometricType();
            if( renamed.isDict(name) ) type = renamed.subDict(name).lookupOrDefault<word>("type", type);
            if( type != "wall" ) continue;
            OStringStream s;
            s << type;
            if( bl.isDict("patchBoundaryLayers") )
            {
                const dictionary& per = bl.subDict("patchBoundaryLayers");
                if( per.found(name, false, true) && per.isDict(name) ) s << per.subDict(name);
            }
            const auto at = lists.find(name);
            wants[r] = s.str() + (at == lists.end() ? std::string() : at->second);
        }
    }
    kind.setSize(nRegions);
    {
        std::map<std::string, label> number;
        forAll(kind, r)
        {
            const label own = cutFrom.size() ? cutFrom[r] : r;
            kind[r] = own < 0 ? -1 : wants[r].empty() ? own : nRegions + number.insert(std::make_pair(wants[r], label(number.size()))).first->second;
        }
    }
    // (a pass with finer cells somewhere joins what the one before it joined)
    static std::set<std::pair<word, word>> before;
    static std::string beforeOf;
    const std::string file = std::string(db_.path()) + ' ' + std::string(fileName(meshDict_.lookup("surfaceFile")));
    if( beforeOf != file ) before.clear();
    beforeOf = file;
    const auto borders = raggedPatches::join
    (
        surface, cutFrom, [&](const point& p) { return octreeCellSizeAt(p); },
        [&](const label a, const label b) { return !wants[a].empty() && wants[a] == wants[b]; }, before, namedRegion_
    );
    label nJoined = 0;
    for( const auto& b : borders )
    {
        if( std::getenv("CFMESH_TRACE_PATCHES") )
            Info<< "Patch border " << b.nameA << " - " << b.nameB << ": smooth " << b.smooth << " m, sharp " << b.sharp
                << " m, through cells of " << b.cells << " m, " << b.ragged() << ", beside itself " << b.beside << " m, " << b.besideCells << " cells" << (b.joined ? " joined" : "") << endl;
        if( !b.joined ) continue;
        ++nJoined;
        before.insert(std::make_pair(b.nameA, b.nameB));
        Info<< "Snapped mesh: the border between " << b.nameA << " and " << b.nameB << " runs to and fro ("
            << b.smooth + b.sharp << " m of it, " << b.ragged() << " times through each of its cells); they are meshed as one wall"
            << " and named again at the end (joinRaggedPatches no: every border is followed)" << endl;
    }
    runSummary::set("raggedBordersJoined", double(nJoined));
}


// The faces on the patches that were meshed as one get the names of the input: each that of the triangle at its middle.
void cartesianMeshGenerator::nameFacesAsInput()
{
    if( namedRegion_.empty() || !surfacePtr_ || !octreePtr_ || &octreePtr_->surface() != surfacePtr_
     || label(namedRegion_.size()) != surfacePtr_->size() || mesh_.procBoundaries().size() ) return;
    scopeTimer timer_("cartesianMeshGenerator::nameFacesAsInput");
    triSurf& surface = const_cast<triSurf&>(*surfacePtr_);
    const label nRegions = surface.patches().size();
    std::vector<label> named;
    named.swap(namedRegion_);
    const PtrList<boundaryPatch>& bnd = mesh_.boundaries();
    wordList names(bnd.size()), types(bnd.size());
    HashTable<label> patchNamed;
    forAll(bnd, p)
    {
        names[p] = bnd[p].patchName();
        types[p] = bnd[p].patchType();
        patchNamed.insert(names[p], p);
    }
    // the patch of the mesh that each region is written to
    const std::vector<std::vector<label>> regions = surfaceRegionsByPatch();
    std::vector<label> patchOf(nRegions, -1);
    std::vector<char> mixed(bnd.size(), 0);
    for( size_t p = 0; p < regions.size(); ++p ) for( const label r : regions[p] ) patchOf[r] = label(p);
    forAll(surface, t)
        if( named[t] != surface[t].region() && patchOf[surface[t].region()] >= 0 ) mixed[patchOf[surface[t].region()]] = 1;
    const label nBefore = bnd.size();
    for( const label r : std::set<label>(named.begin(), named.end()) )
    {
        if( r < 0 || patchOf[r] >= 0 ) continue;
        const word& name = surface.patches()[r].name();
        const auto to = patchDestinations_.find(name);
        const word& want = to == patchDestinations_.end() ? name : to();
        if( !patchNamed.found(want) )
        {
            patchNamed.insert(want, names.size());
            names.append(want);
            types.append(word("wall"));
        }
        patchOf[r] = patchNamed[want];
    }
    const label start = mesh_.nInternalFaces(), n = mesh_.faces().size() - start;
    const faceListPMG& faces = mesh_.faces();
    const pointFieldPMG& points = mesh_.points();
    const labelList& own = mesh_.owner();
    labelLongList patches(n), owners(n);
    std::vector<char> loose(n, 0);
    const meshOctreeSearchTreeScope searchTree_(*octreePtr_);
    for( label p = 0; p < nBefore; ++p )
    {
        boolList regionsOfPatch(nRegions, false);
        if( mixed[p] ) for( const label r : regions[p] ) regionsOfPatch[r] = true;
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256)
        # endif
        for( label f = bnd[p].patchStart(); f < bnd[p].patchStart() + bnd[p].patchSize(); ++f )
        {
            patches[f - start] = p;
            owners[f - start] = own[f];
            if( !mixed[p] ) continue;
            loose[f - start] = 1;
            point centre(vector::zero);
            for( const label v : faces[f] ) centre += points[v];
            centre /= faces[f].size();
            point q; scalar d2; label t = -1, r = -1;
            octreePtr_->findNearestSurfacePoint(q, d2, t, r, centre, 10, true, &regionsOfPatch);
            if( r >= 0 && t >= 0 && patchOf[named[t]] >= 0 ) patches[f - start] = patchOf[named[t]];
        }
    }
    // A face with none of its own beside it takes the name of most of those round it: single faces of a sliver
    {
        VRWGraph pointFaces;
        pointFaces.setSize(points.size());
        for( label f = 0; f < n; ++f ) if( loose[f] ) for( const label v : faces[start + f] ) pointFaces.append(v, f);
        for( label round = 0; round < 3; ++round )
        {
            std::vector<std::pair<label, label>> change;
            for( label f = 0; f < n; ++f )
            {
                if( !loose[f] ) continue;
                const face& fc = faces[start + f];
                std::map<label, label> beside;
                forAll(fc, i)
                    forAllRow(pointFaces, fc[i], k)
                    {
                        const label g = pointFaces(fc[i], k);
                        if( g != f && pointFaces.contains(fc.nextLabel(i), g) ) ++beside[patches[g]];
                    }
                const auto mine = beside.find(patches[f]);
                const label nMine = mine == beside.end() ? 0 : mine->second;
                label best = -1, nBest = 0;
                for( const auto& b : beside ) if( b.first != patches[f] && b.second > nBest ) { best = b.first; nBest = b.second; }
                if( best >= 0 && (!nMine || nBest >= 3*nMine) ) change.push_back(std::make_pair(f, best));
            }
            for( const auto& c : change ) patches[c.first] = c.second;
            if( change.empty() ) break;
        }
    }
    VRWGraph rows;
    for( label f = 0; f < n; ++f ) rows.appendList(faces[start + f]);
    label nNamed = 0;
    for( label p = 0; p < nBefore; ++p )
        for( label f = bnd[p].patchStart(); f < bnd[p].patchStart() + bnd[p].patchSize(); ++f ) nNamed += patches[f - start] != p;
    polyMeshGenModifier modifier(mesh_);
    modifier.replaceBoundary(names, rows, owners, patches);
    PtrList<boundaryPatch>& made = modifier.boundariesAccess();
    forAll(made, p) made[p].patchType() = types[p];
    modifier.clearAll();
    LongList<labelledTri>& facets = triSurfModifier(surface).facetsAccess();
    forAll(facets, t) facets[t].region() = named[t];
    Info<< "Snapped mesh: " << nNamed << " faces of the walls that were meshed as one have the names of the input again" << endl;
}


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
        const auto mapped = patchDestinations_.find(name);
        const word& destination = mapped == patchDestinations_.end() ? name : mapped();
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


void cartesianMeshGenerator::writeMesh()
{
    runSummary::cells(mesh_.cells().size());
    // (whatever a step behind the last quality check has left, or all of them where there was none)
    if( flatFaces::fold(mesh_, "the last step", meshQualitySettings(meshDict_).targetMaxSkewness) ) symmetryPlanes_.apply(mesh_, true);
    if( !Pstream::parRun() )
    {
        // Every step that adds or takes away cells puts the faces in order again. Should one not do so, the mesh is
        // whole, but checkMesh rejects it: "Faces not in upper triangular order".
        const labelList& own = mesh_.owner();
        const labelList& nei = mesh_.neighbour();
        const label nInternal = mesh_.nInternalFaces();
        label nOut = 0;
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static) reduction(+ : nOut) if( nInternal > 100000 )
        # endif
        for( label f = 1; f < nInternal; ++f )
            if( own[f] < own[f - 1] || (own[f] == own[f - 1] && nei[f] < nei[f - 1]) ) ++nOut;
        if( nOut )
        {
            Info<< "Writing the mesh: " << nOut << " faces were out of order; renumbered" << endl;
            polyMeshGenModifier(mesh_).renumberMesh();
            mesh_.clearAddressingData();
        }
    }
    nameFacesAsInput();
    if( !Pstream::parRun() )
    {
        runSummary::set("sealAskedFor", meshDict_.subOrEmptyDict("narrowGaps").found("seal") ? 1.0 : 0.0);
        narrowGaps::reportSealed(&mesh_);
    }
    if( !cutCellMesher::enabled(meshDict_) && !Pstream::parRun() )
    {
        // (for the summary: nothing of it is left for the next pass)
        measureSnappedWalls(true);
        cutCellMesher::lastWallDamage() = cutCellMesher::wallDamage();
    }
    checkShape();

    {
        scopeTimer timer_("cartesianMeshGenerator::writeMesh: write");
        mesh_.write();
    }
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


}// End namespace Foam

// ************************************************************************* //
