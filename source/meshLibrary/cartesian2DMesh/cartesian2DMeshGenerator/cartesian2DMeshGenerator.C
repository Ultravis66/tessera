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

#include "cartesian2DMeshGenerator.H"
#include "triSurface2DCheck.H"
#include "polyMeshGen2DEngine.H"
#include "triSurf.H"
#include "triSurfacePatchManipulator.H"
#include "triSurfaceCleanupDuplicateTriangles.H"
#include "demandDrivenData.H"
#include "meshOctreeCreator.H"
#include "cartesianMeshExtractor.H"
#include "meshSurfaceEngine.H"
#include "meshSurfaceMapper2D.H"
#include "meshSurfaceEdgeExtractor2D.H"
#include "meshSurfaceOptimizer.H"
#include "topologicalCleaner.H"
#include "boundaryLayers.H"
#include "refineBoundaryLayers.H"
#include "renameBoundaryPatches.H"
#include "checkMeshDict.H"
#include "checkCellConnectionsOverFaces.H"
#include "checkIrregularSurfaceConnections.H"
#include "checkNonMappableCellConnections.H"
#include "checkBoundaryFacesSharingTwoEdges.H"
#include "triSurfaceMetaData.H"
#include "polyMeshGenGeometryModification.H"
#include "surfaceMeshGeometryModification.H"

//#define DEBUG

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * Private member functions  * * * * * * * * * * * * //

void cartesian2DMeshGenerator::createCartesianMesh()
{
    //- create polyMesh from octree boxes
    cartesianMeshExtractor cme(*octreePtr_, meshDict_, mesh_);

    if( meshDict_.found("decomposePolyhedraIntoTetsAndPyrs") )
    {
        if( readBool(meshDict_.lookup("decomposePolyhedraIntoTetsAndPyrs")) )
            cme.decomposeSplitHexes();
    }

    cme.createMesh();
}

void cartesian2DMeshGenerator::surfacePreparation()
{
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

void cartesian2DMeshGenerator::mapMeshToSurface()
{
    //- calculate mesh surface
    meshSurfaceEngine* msePtr = new meshSurfaceEngine(mesh_);

    //- pre-map mesh surface
    meshSurfaceMapper2D mapper(*msePtr, *octreePtr_);

    mapper.adjustZCoordinates();

    mapper.preMapVertices();

    //- map mesh surface on the geometry surface
    mapper.mapVerticesOntoSurface();

    deleteDemandDrivenData(msePtr);
}

void cartesian2DMeshGenerator::extractPatches()
{
    meshSurfaceEdgeExtractor2D(mesh_, *octreePtr_).distributeBoundaryFaces();
}

void cartesian2DMeshGenerator::mapEdgesAndCorners()
{
    meshSurfaceEdgeExtractor2D(mesh_, *octreePtr_).remapBoundaryPoints();
}

void cartesian2DMeshGenerator::optimiseMeshSurface()
{
    meshSurfaceEngine mse(mesh_);
    meshSurfaceOptimizer optimizer(mse, *octreePtr_);
    optimizer.optimizeSurface2D();
    optimizer.untangleSurface2D();
}

void cartesian2DMeshGenerator::generateBoundaryLayers()
{
    // No layers asked for: make none. (Run without a boundaryLayers
    // dictionary the layer generator also treated the two empty planes and
    // left the mesh no longer two-dimensional: "the number of points at
    // smallest z coordinate is not half of the total number of points".)
    // before the layer of cells is made: it is made differently where the
    // patches on the two sides of a flat edge have different settings
    continueLayersOntoCoplanarPatches();

    if( meshDict_.found("boundaryLayers") )
    {
        boundaryLayers bl(mesh_, meshDict_);

        bl.activate2DMode();

        bl.addLayerForAllPatches();
    }

    if( modSurfacePtr_ )
    {
        polyMeshGenGeometryModification meshMod(mesh_, meshDict_);

        //- revert the mesh into the original space
        meshMod.revertGeometryModification();

        //- delete modified surface mesh
        deleteDemandDrivenData(modSurfacePtr_);

        //- delete the octree
        deleteDemandDrivenData(octreePtr_);

        //- contruct a new octree from the input surface
        octreePtr_ = new meshOctree(*surfacePtr_, true);
        meshOctreeCreator(*octreePtr_).createOctreeWithRefinedBoundary(20);

        mapEdgesAndCorners();

        optimiseMeshSurface();
    }
}

void cartesian2DMeshGenerator::continueLayersOntoCoplanarPatches()
{
    // Every patch has one layer of cells (generateBoundaryLayers); the
    // refinement then divides it into the layers asked for, patch by patch.
    // Where a patch with several layers runs on, in the same plane, into a
    // patch with fewer, the refinement ends the layers as it does at a
    // corner: it bends them into the boundary of the neighbour, and on a
    // flat boundary that leaves cells one layer wide lying along it (flat
    // plate behind a run-in strip: 8 faces of skewness 32, a failed mesh).
    // A stack cannot end on a flat boundary here, so it is continued: the
    // neighbour takes the same layers, on to the next corner. Done in the
    // settings held in memory, before they are read; the file is not
    // touched.
    if( !meshDict_.isDict("boundaryLayers") ) return;
    // schema-path: bl = /boundaryLayers
    dictionary& bl = meshDict_.subDict("boundaryLayers");
    if( !bl.lookupOrDefault<bool>("continueOntoCoplanarPatches", true) ) return;
    if( !bl.isDict("patchBoundaryLayers") ) return;
    dictionary& perPatch = bl.subDict("patchBoundaryLayers");
    const label everywhere = bl.lookupOrDefault<label>("nLayers", 1);

    const PtrList<boundaryPatch>& boundaries = mesh_.boundaries();
    labelList nLayers(boundaries.size(), everywhere);
    wordList entryOf(boundaries.size(), word::null);
    const wordList keys = perPatch.toc();
    forAll(keys, i)
    {
        if( !perPatch.isDict(keys[i]) ) continue;
        labelList ids = mesh_.findPatches(keys[i]);
        if( ids.size() == 0 )
            forAll(boundaries, patchI)
                if( boundaries[patchI].patchName() == keys[i] ) { ids.setSize(1); ids[0] = patchI; }
        forAll(ids, j)
        {
            entryOf[ids[j]] = keys[i];
            nLayers[ids[j]] = perPatch.subDict(keys[i]).lookupOrDefault<label>("nLayers", everywhere);
        }
    }

    // the pairs of patches that meet in one plane (under 20 degrees
    // between the faces on the two sides of a shared edge)
    const meshSurfaceEngine mse(mesh_);
    const VRWGraph& eFaces = mse.edgeFaces();
    const labelList& facePatch = mse.boundaryFacePatches();
    const vectorField& fN = mse.faceNormals();
    const scalar cosSame = Foam::cos(20.0*M_PI/180.0);
    DynList<labelPair> flat;
    forAll(eFaces, eI)
    {
        if( eFaces.sizeOfRow(eI) != 2 ) continue;
        const label f = eFaces(eI, 0), g = eFaces(eI, 1);
        const label p = facePatch[f], q = facePatch[g];
        if( p == q ) continue;
        const scalar a = mag(fN[f]), b = mag(fN[g]);
        if( a < VSMALL || b < VSMALL || (fN[f] & fN[g]) < cosSame*a*b ) continue;
        const labelPair pq(min(p, q), max(p, q));
        if( !flat.contains(pq) ) flat.append(pq);
    }

    // the names as given: every patch of the surface is <name>_<number>
    // at this stage (divided at its sharp edges) and gets its name back
    // at the end
    wordList given(boundaries.size());
    forAll(boundaries, patchI)
    {
        given[patchI] = boundaries[patchI].patchName();
        const word& full = given[patchI];
        const std::string::size_type at = full.rfind('_');
        if( at == std::string::npos || at + 1 >= full.size() ) continue;
        bool digits = true;
        for( std::string::size_type k = at + 1; k < full.size(); ++k ) if( !isdigit(full[k]) ) digits = false;
        if( !digits ) continue;
        given[patchI] = word(full.substr(0, at));
    }

    // carried on from patch to patch as far as the plane goes
    bool changed = true;
    while( changed )
    {
        changed = false;
        forAll(flat, i)
        {
            for( label way = 0; way < 2; ++way )
            {
                const label from = way ? flat[i].second() : flat[i].first();
                const label to = way ? flat[i].first() : flat[i].second();
                if( nLayers[from] <= 1 || nLayers[to] >= nLayers[from] || entryOf[from] == word::null ) continue;
                const word name = boundaries[to].patchName();
                const dictionary settings(perPatch.subDict(entryOf[from]));
                Info<< "Layers: WARNING: patch " << given[to] << " has " << nLayers[to] << (nLayers[to] == 1 ? " layer" : " layers")
                    << " and lies in the plane of patch " << given[from] << ", which has " << nLayers[from]
                    << ". The 2D mesher cannot end a layer stack on a flat boundary (it would bend the layers into the boundary"
                    << " and leave cells one layer wide along it), so the layers are continued onto " << given[to]
                    << " with the settings of " << given[from]
                    << ", as far as the next corner. boundaryLayers/continueOntoCoplanarPatches no; leaves the patches as given." << endl;
                perPatch.set(name, settings);
                nLayers[to] = nLayers[from];
                entryOf[to] = name;
                changed = true;
            }
        }
    }
}

void cartesian2DMeshGenerator::refBoundaryLayers()
{
    // again, for a run restarted at this step (nothing to do otherwise)
    continueLayersOntoCoplanarPatches();

    if( meshDict_.isDict("boundaryLayers") )
    {
        refineBoundaryLayers refLayers(mesh_);

        refineBoundaryLayers::readSettings(meshDict_, refLayers);

        refLayers.activate2DMode();

        refLayers.refineLayers();

        meshSurfaceEngine mse(mesh_);
        meshSurfaceOptimizer optimizer(mse, *octreePtr_);

        optimizer.untangleSurface2D();
    }
}

void cartesian2DMeshGenerator::replaceBoundaries()
{
    renameBoundaryPatches rbp(mesh_, meshDict_);
}

void cartesian2DMeshGenerator::renumberMesh()
{
    polyMeshGenModifier(mesh_).renumberMesh();
}

void cartesian2DMeshGenerator::generateMesh()
{
    try
    {
        if( controller_.runCurrentStep("templateGeneration") )
        {
            createCartesianMesh();
        }

        if( controller_.runCurrentStep("surfaceTopology") )
        {
            surfacePreparation();
        }

        if( controller_.runCurrentStep("surfaceProjection") )
        {
            mapMeshToSurface();
        }

        if( controller_.runCurrentStep("patchAssignment") )
        {
            extractPatches();
        }

        if( controller_.runCurrentStep("edgeExtraction") )
        {
            mapEdgesAndCorners();

            optimiseMeshSurface();
        }

        if( controller_.runCurrentStep("boundaryLayerGeneration") )
        {
            generateBoundaryLayers();
        }

        if( controller_.runCurrentStep("meshOptimisation") )
        {
            optimiseMeshSurface();
        }

        if( controller_.runCurrentStep("boundaryLayerRefinement") )
        {
            refBoundaryLayers();
        }

        renumberMesh();

        replaceBoundaries();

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
            "void cartesian2DMeshGenerator::generateMesh()"
        ) << "Meshing process terminated!" << endl;
        throw;
    }
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

cartesian2DMeshGenerator::cartesian2DMeshGenerator(const Time& time)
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
    controller_(mesh_)
{
    if( true )
    {
        checkMeshDict cmd(meshDict_);
    }

    fileName surfaceFile = meshDict_.lookup("surfaceFile");
    if( Pstream::parRun() )
        surfaceFile = ".."/surfaceFile;

    surfacePtr_ = new triSurf(db_.path()/surfaceFile);

    if( true )
    {
        //- save meta data with the mesh (surface mesh + its topology info)
        triSurfaceMetaData sMetaData(*surfacePtr_);
        const dictionary& surfMetaDict = sMetaData.metaData();

        mesh_.metaData().add("surfaceFile", surfaceFile, true);
        mesh_.metaData().add("surfaceMeta", surfMetaDict, true);

        triSurface2DCheck surfCheck(*surfacePtr_);
        if( !surfCheck.is2DSurface() )
        {
            surfCheck.createSubsets();

            Info << "Writting surface with subsets to file "
                 << "badSurfaceWithSubsets.fms" << endl;
            surfacePtr_->writeSurface("badSurfaceWithSubsets.fms");
        }
    }

    if( surfacePtr_->featureEdges().size() != 0 )
    {
        //- get rid of duplicate triangles as they cause strange problems
        triSurfaceCleanupDuplicateTriangles(const_cast<triSurf&>(*surfacePtr_));

        //- create surface patches based on the feature edges
        //- and update the meshDict based on the given data
        triSurfacePatchManipulator manipulator(*surfacePtr_);

        const triSurf* surfaceWithPatches =
            manipulator.surfaceWithPatches(&meshDict_);

        //- delete the old surface and assign the new one
        deleteDemandDrivenData(surfacePtr_);
        surfacePtr_ = surfaceWithPatches;
    }

    if( meshDict_.found("anisotropicSources") )
    {
        surfaceMeshGeometryModification surfMod(*surfacePtr_, meshDict_);

        modSurfacePtr_ = surfMod.modifyGeometry();

        octreePtr_ = new meshOctree(*modSurfacePtr_, true);
    }
    else
    {
        octreePtr_ = new meshOctree(*surfacePtr_, true);
    }

    meshOctreeCreator(*octreePtr_, meshDict_).createOctreeBoxes();

    generateMesh();
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

cartesian2DMeshGenerator::~cartesian2DMeshGenerator()
{
    deleteDemandDrivenData(surfacePtr_);
    deleteDemandDrivenData(modSurfacePtr_);
    deleteDemandDrivenData(octreePtr_);
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

void cartesian2DMeshGenerator::writeMesh() const
{
    mesh_.write();
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
