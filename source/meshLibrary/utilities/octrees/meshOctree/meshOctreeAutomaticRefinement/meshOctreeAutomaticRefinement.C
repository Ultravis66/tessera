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

#include "meshOctreeAutomaticRefinement.H"
#include "demandDrivenData.H"
#include "triSurfacePartitioner.H"
#include "triSurfaceCurvatureEstimator.H"
#include "meshOctreeAddressing.H"
#include "IOdictionary.H"
#include "triSurf.H"

// #define DEBUGSearch

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

void meshOctreeAutomaticRefinement::createOctreeAddressing() const
{
    octreeAddressingPtr_ =
        new meshOctreeAddressing(octree_, meshDict_, useDATABoxes_);
}

const meshOctreeAddressing& meshOctreeAutomaticRefinement::octreeAddressing()
const
{
    if( !octreeAddressingPtr_ )
    {
        # ifdef USE_OMP
        if( omp_in_parallel() )
            FatalErrorIn
            (
                "const meshOctreeAddressing& meshOctreeAutomaticRefinement"
                "::octreeAddressing() const"
            ) << "Cannot calculate addressing!" << abort(FatalError);
        # endif

        createOctreeAddressing();
    }

    return *octreeAddressingPtr_;
}

void meshOctreeAutomaticRefinement::createSurfacePartitioner() const
{
    partitionerPtr_ = new triSurfacePartitioner(octree_.surface());
}

const triSurfacePartitioner& meshOctreeAutomaticRefinement::partitioner() const
{
    if( !partitionerPtr_ )
    {
        # ifdef USE_OMP
        if( omp_in_parallel() )
            FatalErrorIn
            (
                "const triSurfacePartitioner& meshOctreeAutomaticRefinement"
                "::partitioner() const"
            ) << "Cannot calculate addressing!" << abort(FatalError);
        # endif

        createSurfacePartitioner();
    }

    return *partitionerPtr_;
}

void meshOctreeAutomaticRefinement::createCurvatureEstimator() const
{
    curvaturePtr_ = new triSurfaceCurvatureEstimator(octree_.surface());
}

const triSurfaceCurvatureEstimator& meshOctreeAutomaticRefinement::curvature()
const
{
    if( !curvaturePtr_ )
    {
        # ifdef USE_OMP
        if( omp_in_parallel() )
            FatalErrorIn
            (
                "const triSurfaceCurvatureEstimator& "
                "meshOctreeAutomaticRefinement::curvature() const"
            ) << "Cannot calculate addressing!" << abort(FatalError);
        # endif

        createCurvatureEstimator();
    }

    return *curvaturePtr_;
}

void meshOctreeAutomaticRefinement::setMaxRefLevel()
{
    const boundBox& rootBox = octree_.rootBox();
    const scalar size = rootBox.max().x() - rootBox.min().x();
    maxRefLevel_ = 0;

    if( meshDict_.found("minCellSize") )
    {
        const scalar maxSize(readScalar(meshDict_.lookup("maxCellSize")));
        scalar cs(readScalar(meshDict_.lookup("minCellSize")));
        cs *= (1.0 + SMALL);

        if( cs > maxSize )
            return;

        bool finished;
        do
        {
            finished = false;

            const scalar lSize = size / pow(2, label(maxRefLevel_));

            if( lSize < cs )
            {
                finished = true;
            }
            else
            {
                ++maxRefLevel_;
            }
        } while( !finished );

        useDATABoxes_ = true;

        Info << "Requested min cell size corresponds to octree level "
            << label(maxRefLevel_) << endl;

        // a patch may have its own minimum: automatic refinement of boxes
        // that hold only that patch's triangles stops there
        patchMaxRefLevel_.clear();
        if( meshDict_.isDict("localRefinement") )
        {
            const dictionary& lr = meshDict_.subDict("localRefinement");
            const geometricSurfacePatchList& patches =
                octree_.surface().patches();

            forAll(patches, patchI)
            {
                const word& pName = patches[patchI].name();
                if( !lr.isDict(pName) )
                    continue;
                const dictionary& pDict = lr.subDict(pName);
                if( !pDict.found("minCellSize") )
                    continue;

                if( patchMaxRefLevel_.empty() )
                {
                    patchMaxRefLevel_.setSize(patches.size());
                    patchMaxRefLevel_ = maxRefLevel_;
                }

                const scalar pcs =
                    readScalar(pDict.lookup("minCellSize")) * (1.0 + SMALL);

                // the first level whose box is smaller than the size, as
                // for the global minimum
                direction lvl = 0;
                while( (size / pow(2, label(lvl)) >= pcs) && (lvl < 60) )
                    ++lvl;
                patchMaxRefLevel_[patchI] = lvl;

                Info << "Patch " << pName << ": its min cell size corresponds"
                    << " to octree level " << label(lvl) << endl;
            }
        }
    }
}

direction meshOctreeAutomaticRefinement::leafMaxRefLevel
(
    const label leafI
) const
{
    if( patchMaxRefLevel_.empty() || !octree_.hasContainedTriangles(leafI) )
        return maxRefLevel_;

    DynList<label> trias;
    octree_.containedTriangles(leafI, trias);

    const triSurf& surf = octree_.surface();
    direction lvl = 0;
    forAll(trias, i)
        lvl = Foam::max(lvl, patchMaxRefLevel_[surf[trias[i]].region()]);

    return lvl;
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

// Construct from surface and IOdictionary
meshOctreeAutomaticRefinement::meshOctreeAutomaticRefinement
(
    meshOctree& mo,
    const IOdictionary& dict,
    bool useDATABoxes
)
:
    octree_(mo),
    meshDict_(dict),
    useDATABoxes_(useDATABoxes),
    hexRefinement_(false),
    octreeAddressingPtr_(NULL),
    partitionerPtr_(NULL),
    curvaturePtr_(NULL),
    maxRefLevel_(0)
{
    if( !useDATABoxes_ && dict.found("keepCellsIntersectingBoundary") )
    {
        useDATABoxes_ = readBool(dict.lookup("keepCellsIntersectingBoundary"));
    }

    //- calculate maximum allowed refinement level from the minimum cell size
    setMaxRefLevel();
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

meshOctreeAutomaticRefinement::~meshOctreeAutomaticRefinement()
{
    deleteDemandDrivenData(octreeAddressingPtr_);
    deleteDemandDrivenData(curvaturePtr_);
    deleteDemandDrivenData(partitionerPtr_);
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
