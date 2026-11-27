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

    Modified for Tessera: Copyright (C) 2026 Mitchell Stolk; see CHANGELOG.md
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
    cartesianMeshGenerator: final stages after boundary-layer refinement
    (split from cartesianMeshGenerator.C; see docs/ARCHITECTURE.md)
\*---------------------------------------------------------------------------*/

// ===========================================================================
// FILE INDEX
//
// finaliseMesh() runs, in order:
//   splitEdgeGeometryPass          V10 split-edge geometry restore (transaction)
//   validateBeforeRenumber         validity counts
//   mergePeriodicFaceFans          V9C proof / V9D commit on periodic patches
//   renumberAndRenameBoundaries    renumber, renameBoundary, addressing audits
//   postRenameNegativeCellRescue   late negative-cell rescue (postBLRescue*)
//   reportLayerCoverage            layer coverage per wall
// auditFinalAddressing(stage)      owner/neighbour rebuild and check (V4.6)
// ===========================================================================

#include "cartesianMeshGenerator.H"
#include "legacyBoundaryLayers.H"
#include "legacyRefineBoundaryLayers.H"
#include "meshSurfaceEngine.H"
#include "meshSurfaceMapper.H"
#include "meshSurfaceOptimizer.H"
#include "meshOptimizer.H"
#include "meshOctree.H"
#include "meshOctreeCreator.H"
#include "polyMeshGenGeometryModification.H"
#include "labelLongList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// ---------------------------------------------------------------------------
// boundaryLayers { boundaryLayerArchitecture legacy; }
//
// The layer steps of original cfMesh, in their original order. The layer
// classes are the original ones (utilities/boundaryLayers/legacy, class names
// prefixed with "legacy"; their logic is not changed). The three functions
// below are the original cartesianMeshGenerator functions of the same names.
// None of this fork's layer guards, repairs or planning take part.
// ---------------------------------------------------------------------------

void cartesianMeshGenerator::legacyGenerateBoundaryLayers()
{
    //- add boundary layers
    legacyBoundaryLayers bl(mesh_);
    bl.addLayerForAllPatches();
}

void cartesianMeshGenerator::legacyOptimiseFinalMesh()
{
    //- untangle the surface if needed
    bool enforceConstraints(false);
    if( meshDict_.found("enforceGeometryConstraints") )
    {
        enforceConstraints =
            readBool(meshDict_.lookup("enforceGeometryConstraints"));
    }

    if( true )
    {
        meshSurfaceEngine mse(mesh_);
        meshSurfaceOptimizer surfOpt(mse, *octreePtr_);

        if( enforceConstraints )
            surfOpt.enforceConstraints();

        surfOpt.optimizeSurface();
    }

    // (the original deleted the octree here; this fork keeps it for the
    // steps that follow the layers)

    //- final optimisation
    meshOptimizer optimizer(mesh_);
    if( enforceConstraints )
        optimizer.enforceConstraints();

    optimizer.optimizeMeshFV();
    optimizer.optimizeLowQualityFaces();
    optimizer.optimizeBoundaryLayer(modSurfacePtr_==NULL);
    optimizer.untangleMeshFV();

    mesh_.clearAddressingData();

    if( modSurfacePtr_ )
    {
        polyMeshGenGeometryModification meshMod(mesh_, meshDict_);

        //- revert the mesh into the original space
        meshMod.revertGeometryModification();

        //- delete modified surface mesh
        deleteDemandDrivenData(modSurfacePtr_);
    }
}

void cartesianMeshGenerator::legacyProjectSurfaceAfterBackScaling()
{
    if( !meshDict_.found("anisotropicSources") )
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

    legacyOptimiseFinalMesh();
}

void cartesianMeshGenerator::legacyRefBoundaryLayers()
{
    if( meshDict_.isDict("boundaryLayers") )
    {
        legacyRefineBoundaryLayers refLayers(mesh_);

        legacyRefineBoundaryLayers::readSettings(meshDict_, refLayers);

        refLayers.refineLayers();

        labelLongList pointsInLayer;
        refLayers.pointsInBndLayer(pointsInLayer);

        meshOptimizer mOpt(mesh_);
        mOpt.lockPoints(pointsInLayer);
        mOpt.untangleBoundaryLayer();
    }
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
