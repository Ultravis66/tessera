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

#include "meshOctreeCreator.H"
#include "triSurf.H"
#include "edgeMesh.H"
#include "boundBox.H"
#include "demandDrivenData.H"
#include "objectRefinementList.H"
#include "VRWGraph.H"
#include "meshOctreeModifier.H"
#include "helperFunctions.H"
#include <algorithm>
#include <vector>
#include "HashSet.H"

#include "coordinateModifier.H"
#include "surfaceMeshGeometryModification.H"
#include "edgeMeshGeometryModification.H"

# ifdef USE_OMP
#include <omp.h>
# endif

//#define OCTREETiming
//#define DEBUGSearch

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace
{
    //- The objects that may hold a point, found down a tree of their boxes.
    //  Every leaf was tested against every object, at every level of the
    //  refinement: with the 1390 spheres round the places where a wing's
    //  layers failed, 20 of the 25 seconds each further mesh began with.
    class objectTree
    {
        struct node { point lo, hi; label first, count, right; };
        std::vector<point> lo_, hi_;
        std::vector<label> item_;
        std::vector<node> node_;

        label build(const label first, const label count)
        {
            const label me = node_.size();
            node nd;
            nd.lo = point(VGREAT, VGREAT, VGREAT);
            nd.hi = -nd.lo;
            nd.first = first; nd.count = count; nd.right = -1;
            for( label i = first; i < first + count; ++i )
            {
                nd.lo = Foam::min(nd.lo, lo_[item_[i]]);
                nd.hi = Foam::max(nd.hi, hi_[item_[i]]);
            }
            node_.push_back(nd);
            if( count <= 4 )
                return me;
            direction k(0);
            for( direction i = 1; i < 3; ++i )
                if( nd.hi[i] - nd.lo[i] > nd.hi[k] - nd.lo[k] )
                    k = i;
            const label half = count/2;
            std::nth_element
            (
                item_.begin() + first, item_.begin() + first + half, item_.begin() + first + count,
                [&](const label a, const label b)
                {
                    const scalar x = lo_[a][k] + hi_[a][k], y = lo_[b][k] + hi_[b][k];
                    return x < y || (x == y && a < b);
                }
            );
            build(first, half);
            const label r = build(first + half, count - half);
            node_[me].right = r;
            node_[me].count = 0;
            return me;
        }

        static bool holds(const point& lo, const point& hi, const point& p)
        {
            return p.x() >= lo.x() && p.x() <= hi.x() && p.y() >= lo.y() && p.y() <= hi.y()
                && p.z() >= lo.z() && p.z() <= hi.z();
        }

    public:

        //- the objects without a box, which are asked every time
        std::vector<label> others;

        objectTree(const objectRefinementList& objects)
        :
            lo_(objects.size()),
            hi_(objects.size())
        {
            forAll(objects, oI)
                if( objects[oI].centreBounds(lo_[oI], hi_[oI]) ) item_.push_back(oI);
                else others.push_back(oI);
            if( item_.size() )
                build(0, item_.size());
        }

        template<class Visit>
        void at(const point& p, const Visit& visit, const label n = 0) const
        {
            if( node_.empty() || !holds(node_[n].lo, node_[n].hi, p) )
                return;
            const node& nd = node_[n];
            for( label i = nd.first; i < nd.first + nd.count; ++i )
                if( holds(lo_[item_[i]], hi_[item_[i]], p) )
                    visit(item_[i]);
            if( nd.right < 0 )
                return;
            at(p, visit, n + 1);
            at(p, visit, nd.right);
        }
    };
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

void meshOctreeCreator::refineBoundary()
{
    meshOctreeModifier octreeModifier(octree_);
    const LongList<meshOctreeCube*>& leaves = octreeModifier.leavesAccess();

    //- refine DATA boxes to the given level
    Info << "Refining boundary boxes to the given size" << endl;

    // one line per refinement step: this stage can take long on a large
    // surface refined to a small size, and the box count shows where it heads
    label refinementStep = 0;

    bool changed;
    do
    {
        changed = false;

        # ifdef OCTREETiming
        const scalar startIter = omp_get_wtime();
        # endif

        labelList refineCubes(leaves.size(), 0);
        scalarList rThickness(leaves.size(), 0.0);
        bool useNLayers(false);

        //- select boxes which need to be refined
        # ifdef USE_OMP
        # pragma omp parallel for schedule(dynamic, 100)
        # endif
        forAll(leaves, leafI)
        {
            const meshOctreeCube& oc = *leaves[leafI];
            # ifdef DEBUGSearch
            Info << "Checking leaf " << oc << endl;
            Info << "Leaf has elements " << oc.hasContainedElements() << endl;
            # endif

            if( oc.hasContainedElements() )
            {
                const label elRowI = oc.containedElements();
                const VRWGraph& containedTriangles =
                    oc.slotPtr()->containedTriangles_;

                bool refine(false);
                direction minRequestedLevel(255);
                scalar maxThicknessForLevel(0.0);
                forAllRow(containedTriangles, elRowI, tI)
                {
                    const label triI = containedTriangles(elRowI, tI);
                    DynList<std::pair<direction, scalar> >& refRequests =
                        surfRefLevel_[triI];

                    forAllReverse(refRequests, i)
                    {
                        const std::pair<direction, scalar>& rp = refRequests[i];
                        if( rp.first <= oc.level() )
                        {
                            continue;
                        }

                        if( rp.first < minRequestedLevel )
                        {
                            refine = true;
                            minRequestedLevel = rp.first;
                            maxThicknessForLevel = rp.second;
                        }
                        else if
                        (
                            (rp.first == minRequestedLevel) &&
                            (rp.second > maxThicknessForLevel)
                        )
                        {
                            maxThicknessForLevel = rp.second;
                        }
                    }
                }

                if( refine )
                {
                    refineCubes[leafI] = 1;

                    if( maxThicknessForLevel > VSMALL )
                    {
                        rThickness[leafI] = maxThicknessForLevel;
                        useNLayers = true;
                    }

                    changed = true;
                }
            }
        }

        //- mark additional boxes for refinement to achieve
        //- correct refinement distance
        reduce(useNLayers, maxOp<label>());
        reduce(changed, maxOp<bool>());
        if( useNLayers && changed )
        {
            octreeModifier.refineSelectedBoxesAndAdditionalLayers
            (
                refineCubes,
                rThickness
            );
        }
        else if( changed )
        {
            //- refine boxes
            octreeModifier.refineSelectedBoxes(refineCubes, hexRefinement_);
        }

        # ifdef OCTREETiming
        const scalar refTime = omp_get_wtime();
        Info << "Time for refinement " << (refTime-startIter) << endl;
        # endif

        if( changed )
        {
            Info << "  refinement step " << ++refinementStep << ": "
                 << returnReduce(label(leaves.size()), sumOp<label>())
                 << " octree boxes" << endl;
        }

        if( Pstream::parRun() )
        {
            if( changed )
            {
                octreeModifier.distributeLeavesToProcessors();

                # ifdef OCTREETiming
                const scalar distTime = omp_get_wtime();
                Info << "Time for distributing data to processors "
                     << (distTime-refTime) << endl;
                # endif

                loadDistribution();

                # ifdef OCTREETiming
                Info << "Time for load distribution "
                    << (omp_get_wtime()-distTime) << endl;
                # endif
            }
        }

    } while( changed );

    Info << "Finished refining boundary boxes" << endl;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

void meshOctreeCreator::refineBoxesContainedInObjects()
{
    if( !meshDictPtr_ || !meshDictPtr_->found("objectRefinements") )
    {
        return;
    }

    Info << "Refining boxes inside objects" << endl;
    objectRefinementList refObjects;

    // Read objects
    if( meshDictPtr_->isDict("objectRefinements") )
    {
        const dictionary& dict = meshDictPtr_->subDict("objectRefinements");
        const wordList objectNames = dict.toc();

        refObjects.setSize(objectNames.size());

        forAll(refObjects, objectI)
        {
            const entry& objectEntry =
                dict.lookupEntry(objectNames[objectI], false, false);

            refObjects.set
            (
                objectI,
                objectRefinement::New
                (
                    objectEntry.keyword(),
                    objectEntry.dict()
                )
            );
        }
    }
    else
    {
        Istream& is = meshDictPtr_->lookup("objectRefinements");

        PtrList<entry> objectEntries(is);
        refObjects.setSize(objectEntries.size());

        forAll(refObjects, objectI)
        {
            refObjects.set
            (
                objectI,
                objectRefinement::New
                (
                    objectEntries[objectI].keyword(),
                    objectEntries[objectI].dict()
                )
            );
        }

        objectEntries.clear();
    }

    coordinateModifier* cModPtr = NULL;

    if( meshDictPtr_->found("anisotropicSources") )
    {
        cModPtr =
            new coordinateModifier
            (
                meshDictPtr_->subDict("anisotropicSources")
            );
    }

    //- calculate refinement levels
    const scalar s(readScalar(meshDictPtr_->lookup("maxCellSize")));

    List<direction> refLevels(refObjects.size(), globalRefLevel_);

    forAll(refObjects, oI)
    {
        //- calculate additional refinement levels from cell size
        refObjects[oI].calculateAdditionalRefLevels(s);

        refLevels[oI] += refObjects[oI].additionalRefinementLevels();
    }

    //- read refinement thickness
    scalarList refThickness(refObjects.size(), 0.0);

    forAll(refThickness, oI)
        refThickness[oI] = refObjects[oI].refinementThickness();

    forAll(refLevels, i)
        Info << "Ref level for object " << refObjects[i].name()
            << " is " << label(refLevels[i])
            << " refinement thickness " << refThickness[i] << endl;

    if( octree_.neiProcs().size() )
        forAll(refObjects, oI)
        {
            label l = refLevels[oI];
            reduce(l, maxOp<label>());
            refLevels[oI] = l;
        }

    const objectTree tree(refObjects);

    //- start refining boxes inside the objects
    const boundBox& rootBox = octree_.rootBox();
    meshOctreeModifier octreeModifier(octree_);
    const LongList<meshOctreeCube*>& leaves = octreeModifier.leavesAccess();
    std::vector<const meshOctreeCube*> before;
    if( further_ )
    {
        before.resize(leaves.size());
        # ifdef USE_OMP
        # pragma omp parallel for schedule(static)
        # endif
        forAll(leaves, leafI) before[leafI] = leaves[leafI];
    }

    bool changed;
    do
    {
        # ifdef OCTREETiming
        const scalar startIter = omp_get_wtime();
        # endif

        changed = false;

        labelList refineCubes(leaves.size(), 0);
        scalarList rThickness(leaves.size(), 0.0);
        bool useNLayers(false);

        //- select boxes which need to be refined
        # ifdef USE_OMP
        # pragma omp parallel for if( leaves.size() > 1000 ) \
        schedule(dynamic, 20)
        # endif
        forAll(leaves, leafI)
        {
            const meshOctreeCube& oc = *leaves[leafI];

            if( oc.cubeType() & meshOctreeCubeBasic::OUTSIDE )
                continue;

            boundBox bb;
            oc.cubeBox(rootBox, bb.min(), bb.max());

            if( cModPtr )
            {
                //- transform bounding boxes into non-modified coordinates
                bb.min() = cModPtr->backwardModifiedPoint(bb.min());
                bb.max() = cModPtr->backwardModifiedPoint(bb.max());
            }

            bool refine(false);
            const auto look = [&](const label oI)
            {
                //- (nothing to gain from an object that asks for no more)
                if( oc.level() >= refLevels[oI] && refThickness[oI] <= VSMALL )
                    return;

                if( refObjects[oI].intersectsObject(bb) )
                {
                    # ifdef DEBUGSearch
                    Info << "Marking leaf " << leafI
                        << " for refinement" << endl;
                    # endif

                    if( oc.level() < refLevels[oI] )
                        refine = true;

                    if( refThickness[oI] > VSMALL )
                    {
                        rThickness[leafI] =
                            Foam::max(rThickness[leafI], refThickness[oI]);

                        useNLayers = true;
                    }
                }
            };
            for( const label oI : tree.others )
                look(oI);
            tree.at((bb.max() + bb.min()) / 2.0, look);

            if( refine )
            {
                refineCubes[leafI] = 1;
                changed = true;
            }
        }
        // An object smaller than the box it lies in can miss the box's middle, and then it asked for nothing: the box
        // that holds the middle of the object is divided too. (A sphere of the quality loop round one bad cell, in a
        // box that only a later step made finer: the next mesh was the same.)
        if( !cModPtr && !octree_.neiProcs().size() )
            forAll(refObjects, oI)
            {
                point lo, hi;
                if( !refObjects[oI].centreBounds(lo, hi) ) continue;
                const point c = 0.5*(lo + hi);
                if( !rootBox.contains(c) || !refObjects[oI].intersectsObject(boundBox(c, c)) ) continue;
                const label leafI = octree_.findLeafContainingVertex(c);
                if( leafI < 0 || leafI >= leaves.size() || refineCubes[leafI] ) continue;
                const meshOctreeCube& oc = *leaves[leafI];
                if( (oc.cubeType() & meshOctreeCubeBasic::OUTSIDE) || oc.level() >= refLevels[oI] ) continue;
                refineCubes[leafI] = 1;
                changed = true;
            }

        //- mark additional boxes for refinement to achieve
        //- correct refinement distance
        reduce(useNLayers, maxOp<label>());
        reduce(changed, maxOp<bool>());
        if( useNLayers && changed )
        {
            octreeModifier.refineSelectedBoxesAndAdditionalLayers
            (
                refineCubes,
                rThickness
            );
        }
        else if( changed )
        {
            //- refine boxes
            octreeModifier.refineSelectedBoxes(refineCubes, hexRefinement_);
        }

        # ifdef OCTREETiming
        const scalar refTime = omp_get_wtime();
        Info << "Time for refinement " << (refTime-startIter) << endl;
        # endif

        if( octree_.neiProcs().size() != 0 )
        {
            if( changed )
            {
                octreeModifier.distributeLeavesToProcessors();

                # ifdef OCTREETiming
                const scalar distTime = omp_get_wtime();
                Info << "Time for distributing data to processors "
                << (distTime-refTime) << endl;
                # endif

                loadDistribution(false);

                # ifdef OCTREETiming
                Info << "Time for load distribution "
                << (omp_get_wtime()-distTime) << endl;
                # endif
            }
        }

    } while( changed );

    if( further_ )
    {
        //- (the leaves stand in the order of the tree: those of a divided box take its place in the list)
        askedFor_.assign(leaves.size(), 0);
        size_t j = 0;
        forAll(leaves, leafI)
        {
            while( j < before.size() && !before[j]->isLeaf() ) ++j;
            if( j < before.size() && before[j] == leaves[leafI] ) ++j;
            else askedFor_[leafI] = 1;
        }
        //- A leaf that was there already, made for a finer neighbour, may be one that an object asks for now
        # ifdef USE_OMP
        # pragma omp parallel for schedule(dynamic, 1000)
        # endif
        forAll(leaves, leafI)
        {
            const meshOctreeCube& oc = *leaves[leafI];
            if( askedFor_[leafI] || !oc.level() || !oc.hasContainedElements() ) continue;
            boundBox bb;
            oc.reduceLevelBy(1).cubeBox(rootBox, bb.min(), bb.max());
            if( cModPtr )
            {
                bb.min() = cModPtr->backwardModifiedPoint(bb.min());
                bb.max() = cModPtr->backwardModifiedPoint(bb.max());
            }
            bool asked = false;
            const auto look = [&](const label oI)
            {
                if( !asked && refLevels[oI] >= oc.level() && refObjects[oI].intersectsObject(bb) ) asked = true;
            };
            for( const label oI : tree.others ) look(oI);
            tree.at((bb.max() + bb.min()) / 2.0, look);
            if( asked ) askedFor_[leafI] = 1;
        }
    }

    //- delete coordinate modifier if it exists
    deleteDemandDrivenData(cModPtr);

    Info << "Finished refinement of boxes inside objects" << endl;

    //- set up inside-outside information
    createInsideOutsideInformation();
}

void meshOctreeCreator::refineBoxesIntersectingSurfaces()
{
    if( !meshDictPtr_ || !meshDictPtr_->found("surfaceMeshRefinement") )
    {
        return;
    }

    Info << "Refining boxes intersecting surface meshes" << endl;

    label nMarked;

    //- read surface meshes and calculate the refinement level for each
    //- surface mesh
    const dictionary& surfDict = meshDictPtr_->subDict("surfaceMeshRefinement");
    const wordList surfaces = surfDict.toc();
    PtrList<const triSurf> surfaceMeshesPtr(surfaces.size());
    List<direction> refLevels(surfaces.size(), globalRefLevel_);
    scalarList refThickness(surfaces.size(), 0.0);

    //- load surface meshes into memory
    forAll(surfaces, surfI)
    {
        const dictionary& dict = surfDict.subDict(surfaces[surfI]);

        const fileName fName(dict.lookup("surfaceFile"));

        if( meshDictPtr_->found("anisotropicSources") )
        {
            triSurf origSurf(fName);
            surfaceMeshGeometryModification surfMod(origSurf, *meshDictPtr_);

            surfaceMeshesPtr.set(surfI, surfMod.modifyGeometry());
        }
        else
        {
            surfaceMeshesPtr.set(surfI, new triSurf(fName));
        }

        direction addLevel(0);
        if( dict.found("cellSize") )
        {
            scalar s(readScalar(meshDictPtr_->lookup("maxCellSize")));

            const scalar cs = readScalar(dict.lookup("cellSize"));

            do
            {
                nMarked = 0;
                //- one more level while the cells are still larger than the
                //- size asked for. (The stock test, cs <= s, also refined when
                //- the cells already had exactly that size: a size that is a
                //- halving of maxCellSize came out one level, 8 times the
                //- cells, finer than asked.)
                if( cs * (1.+1e-9) < s )
                {
                    ++nMarked;
                    ++addLevel;
                }

                s /= 2.0;

            } while( nMarked != 0 );
        }
        else if( dict.found("additionalRefinementLevels") )
        {
            addLevel =
                readLabel(dict.lookup("additionalRefinementLevels"));
        }

        if( dict.found("refinementThickness") )
        {
            refThickness[surfI] =
                readScalar(dict.lookup("refinementThickness"));
        }

        //- set the refinement level for the current surface
        refLevels[surfI] += addLevel;
    }

    if( octree_.neiProcs().size() )
        forAll(refLevels, oI)
        {
            label l = refLevels[oI];
            reduce(l, maxOp<label>());
            refLevels[oI] = l;
        }

    //- start refining boxes intersecting triangles in each refinement surface
    const boundBox& rootBox = octree_.rootBox();
    const vector tol = SMALL * rootBox.span();
    meshOctreeModifier octreeModifier(octree_);
    const LongList<meshOctreeCube*>& leaves = octreeModifier.leavesAccess();
    DynList<label> leavesInBox;

    bool changed;
    do
    {
        # ifdef OCTREETiming
        const scalar startIter = omp_get_wtime();
        # endif

        changed = false;

        labelList refineCubes(leaves.size(), 0);
        labelList nLayers(leaves.size(), 0);
        scalarField rThickness(leaves.size(), 0.0);
        bool useNLayers(false);

        //- select boxes that need to be refined
        forAll(surfaceMeshesPtr, surfI)
        {
            const triSurf& surf = surfaceMeshesPtr[surfI];
            const pointField& points = surf.points();

            const direction surfLevel = refLevels[surfI];
            const scalar sThickness = refThickness[surfI];

            # ifdef USE_OMP
            # pragma omp parallel for \
            reduction( + : nMarked) schedule(dynamic, 10) private(leavesInBox)
            # endif
            forAll(surf, triI)
            {
                //- find the bounding box of the current triangle
                const labelledTri& tri = surf[triI];

                boundBox triBB(points[tri[0]], points[tri[0]]);
                for(label pI=1;pI<3;++pI)
                {
                    triBB.min() = Foam::min(triBB.min(), points[tri[pI]]);
                    triBB.max() = Foam::max(triBB.max(), points[tri[pI]]);
                }

                triBB.min() -= tol;
                triBB.max() += tol;

                //- find octree leaves inside the bounding box
                leavesInBox.clear();
                octree_.findLeavesContainedInBox(triBB, leavesInBox);

                //- check which of the leaves are intersected by the triangle
                forAll(leavesInBox, i)
                {
                    const label leafI = leavesInBox[i];

                    const meshOctreeCube& oc = *leaves[leafI];

                    if( oc.intersectsTriangleExact(surf, rootBox, triI) )
                    {
                        # ifdef DEBUGSearch
                        Info << "Marking leaf " << leafI
                            << " with coordinates " << oc
                            << " for refinement" << endl;
                        # endif

                        if( oc.level() < surfLevel )
                        {
                            //- mark boxes for refinement
                            changed = true;
                            refineCubes[leafI] = 1;
                        }

                        if( sThickness > VSMALL )
                        {
                            useNLayers = true;

                            const scalar cs = oc.size(rootBox);
                            const label numLayers =
                                ceil(sThickness / cs);

                            nLayers[leafI] =
                                Foam::max
                                (
                                    nLayers[leafI],
                                    Foam::max(numLayers, 1)
                                );

                            rThickness[leafI] =
                                max(rThickness[leafI], sThickness);

                        }
                    }
                }
            }
        }

        //- mark additional boxes for refinement to achieve
        //- correct refinement distance
        reduce(useNLayers, maxOp<label>());
        reduce(changed, maxOp<bool>());

        if( useNLayers && changed )
        {
            octreeModifier.refineSelectedBoxesAndAdditionalLayers
            (
                refineCubes,
                rThickness
            );
        }
        else if( changed )
        {
            //- refine boxes
            octreeModifier.refineSelectedBoxes(refineCubes, hexRefinement_);
        }

        # ifdef OCTREETiming
        const scalar refTime = omp_get_wtime();
        Info << "Time for refinement " << (refTime-startIter) << endl;
        # endif

        if( octree_.neiProcs().size() != 0 )
        {
            reduce(changed, maxOp<bool>());
            if( changed )
            {
                octreeModifier.distributeLeavesToProcessors();

                # ifdef OCTREETiming
                const scalar distTime = omp_get_wtime();
                Info << "Time for distributing data to processors "
                << (distTime-refTime) << endl;
                # endif

                loadDistribution(false);

                # ifdef OCTREETiming
                Info << "Time for load distribution "
                << (omp_get_wtime()-distTime) << endl;
                # endif
            }
        }
    } while( changed );

    Info << "Finished refinement of boxes intersecting surface meshes" << endl;
}

void meshOctreeCreator::refineBoxesIntersectingEdgeMeshes()
{
    if( !meshDictPtr_ || !meshDictPtr_->found("edgeMeshRefinement") )
    {
        return;
    }

    Info << "Refining boxes intersecting edge meshes" << endl;

    //- read edge meshes and calculate the refinement level for each
    //- edge mesh
    const dictionary& edgeDict = meshDictPtr_->subDict("edgeMeshRefinement");
    const wordList edgeMeshNames = edgeDict.toc();

    PtrList<const edgeMesh> edgeMeshesPtr(edgeMeshNames.size());
    List<direction> refLevels(edgeMeshNames.size(), globalRefLevel_);
    scalarList refThickness(edgeMeshNames.size(), 0.0);

    //- load edge meshes into memory
    forAll(edgeMeshNames, emI)
    {
        const dictionary& dict = edgeDict.subDict(edgeMeshNames[emI]);

        const fileName fName(dict.lookup("edgeFile"));

        if( meshDictPtr_->found("anisotropicSources") )
        {
            edgeMesh origEdgeMesh(fName);
            edgeMeshGeometryModification edgeMod(origEdgeMesh, *meshDictPtr_);

            edgeMeshesPtr.set(emI, edgeMod.modifyGeometry());
        }
        else
        {
            edgeMeshesPtr.set(emI, new edgeMesh(fName));
        }

        label nMarked;
        direction addLevel(0);
        if( dict.found("cellSize") )
        {
            scalar s(readScalar(meshDictPtr_->lookup("maxCellSize")));

            const scalar cs = readScalar(dict.lookup("cellSize"));

            do
            {
                nMarked = 0;
                //- one more level while the cells are still larger than the
                //- size asked for. (The stock test, cs <= s, also refined when
                //- the cells already had exactly that size: a size that is a
                //- halving of maxCellSize came out one level, 8 times the
                //- cells, finer than asked.)
                if( cs * (1.+1e-9) < s )
                {
                    ++nMarked;
                    ++addLevel;
                }

                s /= 2.0;

            } while( nMarked != 0 );
        }
        else if( dict.found("additionalRefinementLevels") )
        {
            addLevel =
                readLabel(dict.lookup("additionalRefinementLevels"));
        }

        if( dict.found("refinementThickness") )
        {
            refThickness[emI] =
                readScalar(dict.lookup("refinementThickness"));
        }

        //- set the refinement level for the current mesh
        refLevels[emI] += addLevel;
    }

    if( octree_.neiProcs().size() )
        forAll(refLevels, oI)
        {
            label l = refLevels[oI];
            reduce(l, maxOp<label>());
            refLevels[oI] = l;
        }

    //- start refining boxes intersecting triangles in each refinement surface
    const boundBox& rootBox = octree_.rootBox();
    const vector tol = SMALL * rootBox.span();
    meshOctreeModifier octreeModifier(octree_);
    const LongList<meshOctreeCube*>& leaves = octreeModifier.leavesAccess();
    DynList<label> leavesInBox, intersectedLeaves;

    bool changed;
    do
    {
        changed = false;

        # ifdef OCTREETiming
        const scalar startIter = omp_get_wtime();
        # endif

        labelList refineCubes(leaves.size(), 0);
        scalarList rThickness(leaves.size(), 0.0);
        bool useNLayers(false);

        //- select boxes which need to be refined
        forAll(edgeMeshNames, emI)
        {
            const edgeMesh& edgeMesh = edgeMeshesPtr[emI];
            const pointField& points = edgeMesh.points();
            const edgeList& edges = edgeMesh.edges();

            # ifdef USE_OMP
            # pragma omp parallel for schedule(dynamic, 10) \
            private(leavesInBox,intersectedLeaves)
            # endif
            forAll(edges, edgeI)
            {
                //- find the bounding box of the current triangle
                const edge& e = edges[edgeI];

                const point& sp = points[e.start()];
                const point& ep = points[e.end()];

                boundBox edgeBB(min(sp, ep), max(sp, ep));

                edgeBB.min() -= tol;
                edgeBB.max() += tol;

                //- find octree leaves inside the bounding box
                leavesInBox.clear();
                octree_.findLeavesContainedInBox(edgeBB, leavesInBox);

                //- check which of the leaves are intersected by the triangle
                intersectedLeaves.clear();
                forAll(leavesInBox, i)
                {
                    const label leafI = leavesInBox[i];

                    const meshOctreeCube& oc = *leaves[leafI];

                    if( oc.intersectsLine(rootBox, sp, ep) )
                    {
                        intersectedLeaves.append(leafI);

                        if( oc.level() < refLevels[emI] )
                        {
                            # ifdef DEBUGSearch
                            Info << "Marking leaf " << leafI
                                << " with coordinates " << oc
                                << " for refinement" << endl;
                            # endif

                            refineCubes[leafI] = 1;
                            changed = true;
                        }
                    }
                }

                if( refThickness[emI] > VSMALL )
                {
                    useNLayers = true;

                    forAll(intersectedLeaves, i)
                    {
                        const label leafI = intersectedLeaves[i];

                        rThickness[leafI] =
                            Foam::max(rThickness[leafI], refThickness[emI]);
                    }
                }
            }
        }

        //- mark additional boxes for refinement to achieve
        //- correct refinement distance
        reduce(useNLayers, maxOp<label>());
        reduce(changed, maxOp<bool>());
        if( useNLayers && changed )
        {
            octreeModifier.refineSelectedBoxesAndAdditionalLayers
            (
                refineCubes,
                rThickness
            );
        }
        else if( changed )
        {
            //- refine boxes
            octreeModifier.refineSelectedBoxes(refineCubes, hexRefinement_);
        }

        # ifdef OCTREETiming
        const scalar refTime = omp_get_wtime();
        Info << "Time for refinement " << (refTime-startIter) << endl;
        # endif

        if( octree_.neiProcs().size() != 0 )
        {
            if( changed )
            {
                octreeModifier.distributeLeavesToProcessors();

                # ifdef OCTREETiming
                const scalar distTime = omp_get_wtime();
                Info << "Time for distributing data to processors "
                << (distTime-refTime) << endl;
                # endif

                loadDistribution(false);

                # ifdef OCTREETiming
                Info << "Time for load distribution "
                << (omp_get_wtime()-distTime) << endl;
                # endif
            }
        }
    } while( changed );

    Info << "Finished refinement of boxes intersecting edge meshes" << endl;
}

void meshOctreeCreator::refineBoxesNearDataBoxes(const label nLayers)
{
    # ifdef OCTREETiming
    const scalar startTime = omp_get_wtime();
    # endif

    const FixedList<meshOctreeCubeCoordinates, 26>& rp =
        octree_.regularityPositions();

    Info << "Refining boxes near DATA boxes" << endl;

    //- ensure one to one matching with unknown boxes
    meshOctreeModifier octreeModifier(octree_);
    const LongList<meshOctreeCube*>& leaves = octreeModifier.leavesAccess();

    # ifdef DEBUGSearch
    forAll(leaves, leafI)
        Info << "Leaf " << leafI << " is " << *leaves[leafI]
            << " type " << label(leaves[leafI]->cubeType()) << endl;
    # endif

    labelList refineBox(leaves.size(), 0);
    //- An octree refined further has been through here before. Looked at everywhere once more, the finer boxes would
    //- spread by a row wherever the size changes along the surface, over the whole of it and in every round.
    const bool only = further_ && label(askedFor_.size()) == leaves.size();

    labelHashSet transferCoordinates;
    LongList<meshOctreeCubeCoordinates> checkCoordinates;

    # ifdef USE_OMP
    # pragma omp parallel for if( leaves.size() > 1000 ) \
    schedule(dynamic, 20)
    # endif
    forAll(leaves, leafI)
    {
        if( leaves[leafI]->hasContainedElements() && (!only || askedFor_[leafI]) )
        {
            const meshOctreeCube& oc = *leaves[leafI];

            # ifdef DEBUGSearch
            Info << "Refining boxes near box " << leafI
                << " with coordinates " << oc << endl;
            # endif

            for(label k=0;k<26;++k)
            {
                const label neiLabel =
                    octree_.findLeafLabelForPosition
                    (
                        oc.coordinates() + rp[k]
                    );

                if( neiLabel == meshOctreeCube::OTHERPROC )
                {
                    # ifdef USE_OMP
                    # pragma omp critical
                    # endif
                    {
                        if( !transferCoordinates.found(leafI) )
                        {
                            transferCoordinates.insert(leafI);
                            checkCoordinates.append(oc.coordinates());
                        }
                    }

                    continue;
                }

                if( neiLabel == -1 )
                    continue;

                const meshOctreeCube* nei = leaves[neiLabel];
                if( nei->level() == oc.level() )
                    continue;
                if( nei->cubeType() & meshOctreeCubeBasic::OUTSIDE )
                    continue;

                # ifdef DEBUGSearch
                Info << "Adding neighbour " << *nei << " of type"
                    << label(nei->cubeType()) << endl;
                # endif

                refineBox[nei->cubeLabel()] = 1;
            }
        }
    }

    if( octree_.neiProcs().size() )
    {
        LongList<meshOctreeCubeCoordinates> receivedCoordinates;
        octree_.exchangeRequestsWithNeighbourProcessors
        (
            checkCoordinates,
            receivedCoordinates
        );

        # ifdef USE_OMP
        # pragma omp parallel for if( receivedCoordinates.size() > 1000 ) \
        schedule(dynamic, 20)
        # endif
        forAll(receivedCoordinates, ccI)
        {
            const meshOctreeCubeCoordinates& cc = receivedCoordinates[ccI];
            for(label k=0;k<26;++k)
            {
                const label neiLabel =
                    octree_.findLeafLabelForPosition(cc + rp[k]);

                if( neiLabel < 0 )
                    continue;

                const meshOctreeCube* nei = leaves[neiLabel];
                if( nei->level() == cc.level() )
                    continue;
                if( nei->cubeType() & meshOctreeCubeBasic::OUTSIDE )
                    continue;

                # ifdef DEBUGSearch
                Info << "Adding neighbour " << *nei << " of type"
                    << label(nei->cubeType()) << endl;
                # endif

                refineBox[nei->cubeLabel()] = 1;
            }
        }
    }

    for(label i=1;i<nLayers;i++)
    {
        if( Pstream::parRun() )
        {
            checkCoordinates.clear();
            transferCoordinates.clear();
        }

        # ifdef USE_OMP
        # pragma omp parallel for if( leaves.size() > 1000 ) \
        schedule(dynamic, 20)
        # endif
        forAll(leaves, leafI)
        {
            if( refineBox[leafI] == i )
            {
                const meshOctreeCube& oc = *leaves[leafI];

                # ifdef DEBUGSearch
                Info << "Refining boxes near box " << leafI
                    << " with coordinates " << oc << endl;
                # endif

                for(label k=0;k<26;++k)
                {
                    const label neiLabel =
                        octree_.findLeafLabelForPosition
                        (
                            oc.coordinates() + rp[k]
                        );

                    if( neiLabel == meshOctreeCube::OTHERPROC )
                    {
                        # ifdef USE_OMP
                        # pragma omp critical
                        # endif
                        {
                            if( !transferCoordinates.found(leafI) )
                            {
                                transferCoordinates.insert(leafI);
                                checkCoordinates.append(oc.coordinates());
                            }
                        }

                        continue;
                    }

                    if( neiLabel == -1 )
                        continue;

                    const meshOctreeCube* nei = leaves[neiLabel];
                    if( nei->level() == oc.level() )
                        continue;
                    if( nei->cubeType() & meshOctreeCubeBasic::OUTSIDE )
                        continue;

                    # ifdef DEBUGSearch
                    Info << "Layer " << label(i) << endl;
                    Info << "Adding neighbour " << *nei << " of type"
                        << label(nei->cubeType()) << endl;
                    # endif

                    refineBox[nei->cubeLabel()] = i + 1;
                }
            }
        }

        if( octree_.neiProcs().size() )
        {
            LongList<meshOctreeCubeCoordinates> receivedCoordinates;
            octree_.exchangeRequestsWithNeighbourProcessors
            (
                checkCoordinates,
                receivedCoordinates
            );

            # ifdef USE_OMP
            # pragma omp parallel for if( receivedCoordinates.size() > 1000 ) \
            schedule(dynamic, 20)
            # endif
            forAll(receivedCoordinates, ccI)
            {
                const meshOctreeCubeCoordinates& cc = receivedCoordinates[ccI];

                for(label k=0;k<26;++k)
                {
                    const label neiLabel =
                        octree_.findLeafLabelForPosition(cc + rp[k]);

                    if( neiLabel < 0 )
                        continue;

                    const meshOctreeCube* nei = leaves[neiLabel];
                    if( nei->level() == cc.level() )
                        continue;
                    if( nei->cubeType() & meshOctreeCubeBasic::OUTSIDE )
                        continue;

                    # ifdef DEBUGSearch
                    Info << "Adding neighbour " << *nei << " of type"
                        << label(nei->cubeType()) << endl;
                    # endif

                    refineBox[nei->cubeLabel()] = i + 1;
                }
            }
        }
    }

    //- refine cubes
    octreeModifier.refineSelectedBoxes(refineBox, hexRefinement_);

    # ifdef OCTREETiming
    const scalar refTime = omp_get_wtime();
    Info << "Time for refinement " << (refTime-startTime) << endl;
    # endif

    if( Pstream::parRun() )
    {
        octreeModifier.distributeLeavesToProcessors();
        loadDistribution();
    }

    # ifdef OCTREETiming
    const scalar distTime = omp_get_wtime();
    Info << "Time for load balancing " << (distTime-refTime) << endl;
    # endif

    //- set up inside-outside information
    createInsideOutsideInformation();

    # ifdef OCTREETiming
    Info << "Time for calculation of inside/outside information "
        << (omp_get_wtime()-distTime) << endl;
    # endif

    Info << "Finished refining boxes near DATA boxes" << endl;
}

void meshOctreeCreator::refineBoxes
(
    const direction refLevel,
    const direction cubeType
)
{
    label nRefined;
    meshOctreeModifier octreeMod(octree_);

    do
    {
        # ifdef OCTREETiming
        const scalar startIter = omp_get_wtime();
        # endif

        nRefined = 0;

        const LongList<meshOctreeCube*>& leaves = octreeMod.leavesAccess();

        labelList refineCubes(leaves.size(), direction(0));

        # ifdef USE_OMP
        # pragma omp parallel for if( leaves.size() > 1000 ) \
        reduction(+ : nRefined) schedule(dynamic, 20)
        # endif
        forAll(leaves, leafI)
        {
            const meshOctreeCube& oc = *leaves[leafI];

            if( (oc.cubeType() & cubeType) && (oc.level() < refLevel) )
            {
                refineCubes[leafI] = 1;
                ++nRefined;
            }
        }

        //- refine selected cubes
        octreeMod.refineSelectedBoxes(refineCubes, hexRefinement_);

        # ifdef OCTREETiming
        const scalar refTime = omp_get_wtime();
        Info << "Time for refinement " << (refTime-startIter) << endl;
        # endif

        if( Pstream::parRun() )
        {
            reduce(nRefined, sumOp<label>());
            if( nRefined )
            {
                octreeMod.distributeLeavesToProcessors();

                # ifdef OCTREETiming
                const scalar distTime = omp_get_wtime();
                Info << "Time for distributing data to processors "
                    << (distTime-refTime) << endl;
                # endif

                loadDistribution();

                # ifdef OCTREETiming
                Info << "Time for load distribution "
                    << (omp_get_wtime()-distTime) << endl;
                # endif
            }
        }

    } while( nRefined != 0 );
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
