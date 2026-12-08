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

#include "meshOctree.H"
#include "triSurf.H"
#include "demandDrivenData.H"
#include "helperFunctions.H"
#include "HashSet.H"

// #define DEBUGSearch

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include <vector>
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdlib>

// * * * * * * * * * * * * * * * * Local helpers * * * * * * * * * * * * * * //

namespace
{

//- Marks the triangles already evaluated in the current search. One per
//- thread; a search starts with next(), and seen(t) is true from the second
//- time triangle t comes up. A large triangle lies in many octree leaves, so
//- without this its nearest point was computed once per leaf.
class triangleStamp
{
    std::vector<unsigned> stamp_;
    unsigned current_;

public:

    triangleStamp() : stamp_(), current_(0) {}

    void next(const Foam::label nTriangles)
    {
        if( stamp_.size() < std::size_t(nTriangles) )
            stamp_.assign(nTriangles, 0u);

        if( ++current_ == 0u )
        {
            std::fill(stamp_.begin(), stamp_.end(), 0u);
            current_ = 1u;
        }
    }

    bool seen(const Foam::label t)
    {
        if( stamp_[t] == current_ ) return true;
        stamp_[t] = current_;
        return false;
    }
};

triangleStamp& threadStamp()
{
    static thread_local triangleStamp s;
    return s;
}

}

namespace Foam
{

namespace
{
    //- Limit noisy nearest-surface boundary-region warnings.
    //- These can fire thousands of times during BL/contact projection.
    static label nBoundaryRegionWarnings = 0;
    static const label maxBoundaryRegionWarnings = 5;
}

// * * * * * * * * * * * * * Boxes with many leaves  * * * * * * * * * * * * //
//
// A search for the nearest triangle collects the leaves of the octree in a
// box round the point and looks at the triangles kept in them. The list of
// leaves stops at meshOctreeCube::maxLeavesInBox, in the order the tree is
// walked, so a box that holds more leaves gave the nearest of the triangles
// in a part of the box: not the nearest, and no word of it. A grid point in
// a coarse cell next to a finely resolved surface has such a box (a
// propeller with cells of 3.1 mm on its blades and of 1.6 mm at the blade
// roots: 89 grid points of that mesh had one, and one of them, 0.19 m
// behind a blade in a cell of 50 mm, was given a triangle of the blade's
// far side, 2.6 mm farther than the nearest, and with it the wrong side of
// the surface; a spike of wall faces stood on the blade, its tip 0.19 m off
// the surface, on a mesh that passes the mesh check). Where the list
// reached that number the searches below go down the tree instead: no list,
// so none cut short. tests/regression/check_nearest_many_leaves.sh builds
// such a box and compares each search with every triangle.

namespace
{
    //- box searches whose list of leaves was cut short, those made up for
    //- by a search down the tree, and what the check of them found
    std::atomic<label> nCutShort(0), nByTree(0), nTreeChecked(0), nTreeWrong(0);

    //- may the list of leaves of a box search lack leaves? (a parallel run
    //- lists cubes of other processors too and reads its list as it is)
    inline bool cutShort(const DynList<const meshOctreeCube*, 256>& leaves)
    {
        return
            leaves.size() > meshOctreeCube::maxLeavesInBox
         && !Pstream::parRun();
    }

    //- debugging: compare every search down the tree with all triangles
    inline bool nearestCheck()
    {
        static const bool on = std::getenv("CFMESH_NEAREST_CHECK") != nullptr;
        return on;
    }

    //- The triangles below a cube: those nearer to p than distSq, the
    //- nearest of them kept. A cube is left out when it holds no triangle,
    //- when its box is not nearer than the best found so far, or when it
    //- lies outside the box `within` (where one is given); the cubes of a
    //- level are taken nearest first. Only triangles of the regions of the
    //- mask, or of the one region (>= 0), as the caller asks. A triangle
    //- kept in a leaf has a point in that leaf, so a leaf that is not
    //- nearer than the best holds no nearer triangle that is not also kept
    //- in a nearer leaf: nothing is missed.
    void nearestBelow
    (
        const meshOctreeCube& cube,
        const boundBox& rootBox,
        const triSurf& surface,
        const boundBox* within,
        const boolList* regionMask,
        const label oneRegion,
        const point& p,
        triangleStamp& stamp,
        point& nearest,
        scalar& distSq,
        label& nearestTriangle,
        label& region,
        bool& found
    )
    {
        if( !cube.hasContainedElements() )
            return;

        if( cube.isLeaf() )
        {
            const VRWGraph& ct = cube.slotPtr()->containedTriangles_;
            const constRow el = ct[cube.containedElements()];
            forAll(el, tI)
            {
                //- each triangle once per search
                if( stamp.seen(el[tI]) )
                    continue;

                const label r = surface[el[tI]].region();
                if( regionMask && !(*regionMask)[r] )
                    continue;
                if( oneRegion >= 0 && r != oneRegion )
                    continue;

                const point p0 =
                    help::nearestPointOnTheTriangle(el[tI], surface, p);

                const scalar dSq = Foam::magSqr(p0 - p);
                if( dSq < distSq )
                {
                    distSq = dSq;
                    nearest = p0;
                    nearestTriangle = el[tI];
                    region = r;
                    found = true;
                }
            }

            return;
        }

        //- the cubes below, nearest first
        const meshOctreeCube* sub[8];
        scalar subDistSq[8];
        label nSub(0);
        for(label scI=0;scI<8;++scI)
        {
            const meshOctreeCube* scPtr = cube.subCube(scI);

            if( !scPtr || scPtr == &cube || !scPtr->hasContainedElements() )
                continue;

            boundBox bb;
            scPtr->cubeBox(rootBox, bb.min(), bb.max());

            if( within && !bb.overlaps(*within) )
                continue;

            scalar dSq(0.0);
            for(direction k=0;k<3;++k)
            {
                const scalar a =
                    Foam::max
                    (
                        Foam::max(bb.min()[k] - p[k], p[k] - bb.max()[k]),
                        scalar(0)
                    );
                dSq += a * a;
            }

            label i = nSub++;
            while( i > 0 && subDistSq[i-1] > dSq )
            {
                sub[i] = sub[i-1];
                subDistSq[i] = subDistSq[i-1];
                --i;
            }
            sub[i] = scPtr;
            subDistSq[i] = dSq;
        }

        for(label i=0;i<nSub;++i)
        {
            //- (the cubes after this one are no nearer)
            if( subDistSq[i] >= distSq )
                break;

            nearestBelow
            (
                *sub[i],
                rootBox,
                surface,
                within,
                regionMask,
                oneRegion,
                p,
                stamp,
                nearest,
                distSq,
                nearestTriangle,
                region,
                found
            );
        }
    }

    //- The same from the top of the tree: what the list of every leaf in
    //- the box `within` would give, or with no box the nearest triangle of
    //- the surface that is nearer than distSq
    void nearestByTree
    (
        const meshOctreeCube& top,
        const boundBox& rootBox,
        const triSurf& surface,
        const boundBox* within,
        const boolList* regionMask,
        const label oneRegion,
        const point& p,
        triangleStamp& stamp,
        point& nearest,
        scalar& distSq,
        label& nearestTriangle,
        label& region,
        bool& found
    )
    {
        ++nByTree;

        if( within )
        {
            boundBox bb;
            top.cubeBox(rootBox, bb.min(), bb.max());
            if( !bb.overlaps(*within) )
                return;
        }

        nearestBelow
        (
            top,
            rootBox,
            surface,
            within,
            regionMask,
            oneRegion,
            p,
            stamp,
            nearest,
            distSq,
            nearestTriangle,
            region,
            found
        );
    }
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

void meshOctree::noteBoxSearchCutShort()
{
    ++nCutShort;
}

label meshOctree::boxSearchesCutShort()
{
    return nCutShort;
}

label meshOctree::boxSearchesByTree()
{
    return nByTree;
}

label meshOctree::treeSearchesChecked()
{
    return nTreeChecked;
}

label meshOctree::treeSearchesWrong()
{
    return nTreeWrong;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

void meshOctree::findNearestSurfacePoint
(
    point& nearest,
    scalar& distSq,
    label& nearestTriangle,
    label& region,
    const point& p,
    const label maxWidenings,
    const bool exact,
    const boolList* regionMask
) const
{
    region = -1;
    nearestTriangle = 1;

    const label cLabel = findLeafContainingVertex(p);
    vector sizeVec;
    if( cLabel < 0 )
    {
        sizeVec.x() = sizeVec.y() = sizeVec.z() = searchRange_;
    }
    else
    {
        const scalar s = 0.75 * leaves_[cLabel]->size(rootBox_);
        sizeVec.x() = sizeVec.y() = sizeVec.z() = s;
    }

    //- find nearest surface vertex to the point p
    bool found(false);
    label iterationI(0);
    DynList<const meshOctreeCube*, 256> neighbours;

    distSq = VGREAT;

    triangleStamp& stamp = threadStamp();

    //- did a box hold more leaves than its list? (see above)
    bool byTree(false);

    do
    {
        const boundBox bb(p - sizeVec, p + sizeVec);

        stamp.next(surface_.size());
        neighbours.clear();
        findDataLeavesContainedInBox(bb, neighbours);

        if( cutShort(neighbours) )
        {
            //- the nearest of the triangles in the leaves of this box, by
            //- a search down the tree (nothing is left for the loop below)
            byTree = true;
            nearestByTree
            (
                *initialCubePtr_,
                rootBox_,
                surface_,
                &bb,
                regionMask,
                -1,
                p,
                stamp,
                nearest,
                distSq,
                nearestTriangle,
                region,
                found
            );
            neighbours.clear();
        }

        //- find nearest projection
        forAll(neighbours, neiI)
        {
            if( !neighbours[neiI]->hasContainedElements() )
                continue;

            const VRWGraph& ct =
                neighbours[neiI]->slotPtr()->containedTriangles_;
            const constRow el = ct[neighbours[neiI]->containedElements()];
            forAll(el, tI)
            {
                //- each triangle once per pass
                if( stamp.seen(el[tI]) )
                    continue;

                //- only the regions asked for
                if( regionMask && !(*regionMask)[surface_[el[tI]].region()] )
                    continue;

                const point p0 =
                    help::nearestPointOnTheTriangle(el[tI], surface_, p);

                const scalar dSq = Foam::magSqr(p0 - p);
                if( dSq < distSq )
                {
                    distSq = dSq;
                    nearest = p0;
                    nearestTriangle = el[tI];
                    region = surface_[el[tI]].region();
                    found = true;
                }
            }
        }

        if( !found )
            sizeVec *= 2.0;

    } while( !found && (iterationI++ < maxWidenings) );

    if( exact && found && distSq > sqr(sizeVec.x()) )
    {
        //- a triangle outside the box can be closer: search the whole
        //- sphere of the distance found
        const scalar d = Foam::sqrt(distSq);
        const vector dVec(d, d, d);
        const boundBox bb(p - dVec, p + dVec);

        stamp.next(surface_.size());
        neighbours.clear();
        findDataLeavesContainedInBox(bb, neighbours);

        if( cutShort(neighbours) )
        {
            //- any triangle nearer than the one found, wherever it lies
            byTree = true;
            nearestByTree
            (
                *initialCubePtr_,
                rootBox_,
                surface_,
                nullptr,
                regionMask,
                -1,
                p,
                stamp,
                nearest,
                distSq,
                nearestTriangle,
                region,
                found
            );
            neighbours.clear();
        }

        forAll(neighbours, neiI)
        {
            if( !neighbours[neiI]->hasContainedElements() )
                continue;

            const VRWGraph& ct =
                neighbours[neiI]->slotPtr()->containedTriangles_;
            const constRow el = ct[neighbours[neiI]->containedElements()];
            forAll(el, tI)
            {
                //- each triangle once per pass
                if( stamp.seen(el[tI]) )
                    continue;

                //- only the regions asked for
                if( regionMask && !(*regionMask)[surface_[el[tI]].region()] )
                    continue;

                const point p0 =
                    help::nearestPointOnTheTriangle(el[tI], surface_, p);

                const scalar dSq = Foam::magSqr(p0 - p);
                if( dSq < distSq )
                {
                    distSq = dSq;
                    nearest = p0;
                    nearestTriangle = el[tI];
                    region = surface_[el[tI]].region();
                }
            }
        }
    }

    if
    (
        byTree && found && nearestCheck()
     && (exact || distSq <= sqr(sizeVec.x()))
    )
    {
        //- debugging: the result is the nearest triangle of the surface
        //- (of the regions asked for); compare with every one of them
        scalar best(VGREAT);
        forAll(surface_, triI)
        {
            if( regionMask && !(*regionMask)[surface_[triI].region()] )
                continue;

            best =
                Foam::min
                (
                    best,
                    Foam::magSqr
                    (
                        help::nearestPointOnTheTriangle(triI, surface_, p) - p
                    )
                );
        }

        ++nTreeChecked;
        if( mag(best - distSq) > 1e-12 * Foam::max(best, distSq) )
        {
            if( ++nTreeWrong <= 5 )
            {
                # ifdef USE_OMP
                # pragma omp critical(meshOctreeNearestCheck)
                # endif
                Info<< "Nearest search down the tree: at " << p
                    << " distance " << Foam::sqrt(distSq)
                    << ", by every triangle " << Foam::sqrt(best) << endl;
            }
        }
    }

    # ifdef DEBUGSearch
    forAll(surface_, triI)
    {
        const point pp = help::nearestPointOnTheTriangle(triI, surface_, p);

        if( distSq - magSqr(pp - p) > SMALL )
            Pout << "Point " << p << " current nearest " << nearest
                 << " closer point " << pp << endl;
    }
    # endif

    if( (!found || (region < 0)) && !Pstream::parRun() )
    {
        if( nBoundaryRegionWarnings < maxBoundaryRegionWarnings )
        {
            Warning << "Could not find a boundary region for vertex "
                    << p << endl;
            Warning << "Found " << found << " and region "
                    << region << endl;
            ++nBoundaryRegionWarnings;
            if( nBoundaryRegionWarnings == maxBoundaryRegionWarnings )
                Warning << "(further boundary-region warnings suppressed)"
                        << endl;
        }
    }
}

void meshOctree::findNearestSurfacePointWithin
(
    point& nearest,
    scalar& distSq,
    label& nearestTriangle,
    label& region,
    const point& p,
    const scalar range,
    const boolList* regionMask
) const
{
    //- the nearest surface point no farther than range, in one box search.
    //- For callers that only act on a surface closer than a known distance:
    //- the widening search above goes on doubling its box (to the whole
    //- domain) when the regions asked for are far away
    region = -1;
    nearestTriangle = 1;
    distSq = VGREAT;

    if( range <= 0 )
        return;

    const vector sizeVec(range, range, range);
    const boundBox bb(p - sizeVec, p + sizeVec);

    DynList<const meshOctreeCube*, 256> neighbours;
    findDataLeavesContainedInBox(bb, neighbours);

    triangleStamp& stamp = threadStamp();
    stamp.next(surface_.size());

    const scalar rangeSq = sqr(range);

    if( cutShort(neighbours) )
    {
        //- more leaves in the box than the list holds: down the tree, for
        //- a triangle no farther than range (as below: one at exactly the
        //- range counts)
        scalar best(std::nextafter(rangeSq, VGREAT));
        bool found(false);
        nearestByTree
        (
            *initialCubePtr_,
            rootBox_,
            surface_,
            &bb,
            regionMask,
            -1,
            p,
            stamp,
            nearest,
            best,
            nearestTriangle,
            region,
            found
        );
        if( found )
            distSq = best;

        return;
    }

    forAll(neighbours, neiI)
    {
        if( !neighbours[neiI]->hasContainedElements() )
            continue;

        const VRWGraph& ct =
            neighbours[neiI]->slotPtr()->containedTriangles_;
        const constRow el = ct[neighbours[neiI]->containedElements()];
        forAll(el, tI)
        {
            if( stamp.seen(el[tI]) )
                continue;

            if( regionMask && !(*regionMask)[surface_[el[tI]].region()] )
                continue;

            const point p0 =
                help::nearestPointOnTheTriangle(el[tI], surface_, p);

            const scalar dSq = Foam::magSqr(p0 - p);
            if( dSq < distSq && dSq <= rangeSq )
            {
                distSq = dSq;
                nearest = p0;
                nearestTriangle = el[tI];
                region = surface_[el[tI]].region();
            }
        }
    }
}

void meshOctree::findNearestSurfacePointInRegion
(
    point& nearest,
    scalar& distSq,
    label& nearestTriangle,
    const label region,
    const point& p
) const
{
    if( region < 0 )
    {
        WarningIn
        (
            "void meshOctree::findNearestSurfacePointInRegion(point&, scalar&,"
            "label&, const label, const point&) const"
        ) << "Region " << region << " is not valid!" << endl;

        return;
    }
    const label cLabel = findLeafContainingVertex(p);
    vector sizeVec;
    if( cLabel < 0 )
    {
        sizeVec.x() = sizeVec.y() = sizeVec.z() = searchRange_;
    }
    else
    {
        const scalar s = 0.75 * leaves_[cLabel]->size(rootBox_);
        sizeVec.x() = sizeVec.y() = sizeVec.z() = s;
    }

    //- find nearest surface vertex to the point p
    bool found(false);
    label iterationI(0);
    DynList<const meshOctreeCube*, 256> neighbours;
    nearestTriangle = -1;

    distSq = VGREAT;

    do
    {
        const boundBox bb(p - sizeVec, p + sizeVec);

        neighbours.clear();
        findDataLeavesContainedInBox(bb, neighbours);

        if( cutShort(neighbours) )
        {
            //- more leaves in the box than the list holds: down the tree
            //- (nothing is left for the loop below)
            triangleStamp& stamp = threadStamp();
            stamp.next(surface_.size());
            label r(-1);
            nearestByTree
            (
                *initialCubePtr_,
                rootBox_,
                surface_,
                &bb,
                nullptr,
                region,
                p,
                stamp,
                nearest,
                distSq,
                nearestTriangle,
                r,
                found
            );
            neighbours.clear();
        }

        //- find nearest projection
        forAll(neighbours, neiI)
        {
            if( !neighbours[neiI]->hasContainedElements() )
                continue;

            const VRWGraph& ct =
                neighbours[neiI]->slotPtr()->containedTriangles_;
            const constRow el =
                ct[neighbours[neiI]->containedElements()];
            forAll(el, tI)
            {
                if( surface_[el[tI]].region() != region )
                    continue;

                const point p0 =
                    help::nearestPointOnTheTriangle(el[tI], surface_, p);

                const scalar dSq = Foam::magSqr(p0 - p);
                if( dSq < distSq )
                {
                    distSq = dSq;
                    nearest = p0;
                    nearestTriangle = el[tI];
                    found = true;
                }
            }
        }

        if( !found )
            sizeVec *= 2.0;

    } while( !found && (iterationI++ < 5) );

    if( (!found || (region < 0)) && !Pstream::parRun() )
    {
        if( nBoundaryRegionWarnings < maxBoundaryRegionWarnings )
        {
            Warning << "Could not find a boundary region for vertex "
                    << p << endl;
            ++nBoundaryRegionWarnings;
            if( nBoundaryRegionWarnings == maxBoundaryRegionWarnings )
                Warning << "(further boundary-region warnings suppressed)"
                        << endl;
        }
    }
}

bool meshOctree::regionWithinDistance
(
    const point& p,
    const label region,
    const scalar dist
) const
{
    if( region < 0 || dist <= 0 )
        return false;

    const vector sizeVec(dist, dist, dist);
    const boundBox bb(p - sizeVec, p + sizeVec);

    DynList<const meshOctreeCube*, 256> neighbours;
    findDataLeavesContainedInBox(bb, neighbours);

    const scalar distSq = sqr(dist);

    if( cutShort(neighbours) )
    {
        //- more leaves in the box than the list holds: down the tree
        triangleStamp& stamp = threadStamp();
        stamp.next(surface_.size());
        point q(p);
        scalar best(distSq);
        label t(-1), r(-1);
        bool found(false);
        nearestByTree
        (
            *initialCubePtr_,
            rootBox_,
            surface_,
            &bb,
            nullptr,
            region,
            p,
            stamp,
            q,
            best,
            t,
            r,
            found
        );

        return found;
    }

    forAll(neighbours, neiI)
    {
        if( !neighbours[neiI]->hasContainedElements() )
            continue;

        const VRWGraph& ct =
            neighbours[neiI]->slotPtr()->containedTriangles_;
        const constRow el = ct[neighbours[neiI]->containedElements()];
        forAll(el, tI)
        {
            if( surface_[el[tI]].region() != region )
                continue;

            const point p0 =
                help::nearestPointOnTheTriangle(el[tI], surface_, p);

            if( Foam::magSqr(p0 - p) < distSq )
                return true;
        }
    }

    return false;
}

bool meshOctree::findNearestEdgePoint
(
    point& edgePoint,
    scalar& distSq,
    label& nearestEdge,
    const point& p,
    const DynList<label>& regions
) const
{
    //- find the estimate for the searching range
    const label cLabel = findLeafContainingVertex(p);
    vector sizeVec;
    if( cLabel < 0 )
    {
        sizeVec.x() = sizeVec.y() = sizeVec.z() = searchRange_;
    }
    else
    {
        const scalar s = 0.75 * leaves_[cLabel]->size(rootBox_);
        sizeVec.x() = sizeVec.y() = sizeVec.z() = s;
    }

    DynList<const meshOctreeCube*, 256> neighbours;

    const pointField& sPoints = surface_.points();
    const edgeLongList& edges = surface_.edges();
    const VRWGraph& edgeFaces = surface_.edgeFacets();

    edgePoint = p;
    bool foundAnEdge(false);
    label iterationI(0);

    distSq = VGREAT;
    nearestEdge = -1;

//    Info << "Finding nearest point for " << p << " size vec " << sizeVec << endl;

    do
    {
        const boundBox bb(p - sizeVec, p + sizeVec);

        neighbours.clear();
        findDataLeavesContainedInBox(bb, neighbours);

//        Info << "Iteration " << iterationI << " nu found boxes "
//             << neighbours.size() << endl;

        forAll(neighbours, neiI)
        {
            if( !neighbours[neiI]->hasContainedEdges() )
                continue;

            const VRWGraph& containedEdges =
                neighbours[neiI]->slotPtr()->containedEdges_;
            const constRow ce =
                containedEdges[neighbours[neiI]->containedEdges()];

//            Info << "Number of contained edges in box "
//                 << neighbours[neiI]->cubeLabel()
//                 << " are " << ce.size() << endl;

            forAll(ce, eI)
            {
                const label edgeI = ce[eI];

                //- find if the edge is in correct patches
                bool correctPatches(true);

                forAllRow(edgeFaces, edgeI, efI)
                {
                    const label facetI = edgeFaces(edgeI, efI);

                    if( !regions.contains(surface_[facetI].region()) )
                    {
                        correctPatches = false;
                        break;
                    }
                }

                if( !correctPatches )
                    continue;

                const edge& e = edges[edgeI];
                const point& sp = sPoints[e.start()];
                const point& ep = sPoints[e.end()];
                const point np = help::nearestPointOnTheEdgeExact(sp, ep, p);
                const scalar dSq = Foam::magSqr(np - p);

                if( dSq < distSq )
                {
                    distSq = dSq;
                    edgePoint = np;
                    nearestEdge = ce[eI];
                    foundAnEdge = true;
                }
            }
        }

        if( !foundAnEdge )
            sizeVec *= 2.0;

    } while( !foundAnEdge && (++iterationI < 3) );

    return foundAnEdge;
}

bool meshOctree::findNearestPointToEdge
(
    point& nearest,
    scalar& distSq,
    label& nearestEdge,
    const FixedList<point, 2>& edgePoints,
    const FixedList<label, 2>& edgePointRegions
) const
{
    const point c = 0.5 * (edgePoints[0] + edgePoints[1]);
    const scalar dst = mag(edgePoints[0] - edgePoints[1]);
    vector sizeVec(dst, dst, dst);

    boundBox bb(c - 0.75 * sizeVec, c + 0.75 * sizeVec);

    DynList<const meshOctreeCube*, 256> leavesInBox;
    findDataLeavesContainedInBox(bb, leavesInBox);

    const VRWGraph& edgeFaces = surface_.edgeFacets();
    const pointField& points = surface_.points();
    const edgeLongList& surfaceEdges = surface_.edges();

    distSq = VGREAT;
    nearestEdge = -1;

    bool found(false);

    forAll(leavesInBox, leafI)
    {
        if( !leavesInBox[leafI]->hasContainedEdges() )
            continue;

        const VRWGraph& containedEdges =
            leavesInBox[leafI]->slotPtr()->containedEdges_;
        const constRow edges =
            containedEdges[leavesInBox[leafI]->containedEdges()];

        forAll(edges, eI)
        {
            const constRow ef = edgeFaces[edges[eI]];
            if( ef.size() != 2 )
                continue;

            if(
                (
                    (surface_[ef[0]].region() == edgePointRegions[0]) &&
                    (surface_[ef[1]].region() == edgePointRegions[1])
                ) ||
                (
                    (surface_[ef[1]].region() == edgePointRegions[0]) &&
                    (surface_[ef[0]].region() == edgePointRegions[1])
                )
            )
            {
                const edge& edg = surfaceEdges[edges[eI]];

                point nearestOnEdge, nearestOnLine;
                if(
                    help::nearestEdgePointToTheLine
                    (
                        points[edg[0]],
                        points[edg[1]],
                        edgePoints[0],
                        edgePoints[1],
                        nearestOnEdge,
                        nearestOnLine
                    )
                )
                {
                    if( magSqr(nearestOnEdge - nearestOnLine) < distSq )
                    {
                        nearest = nearestOnEdge;
                        nearestEdge = edges[eI];
                        distSq = magSqr(nearestOnEdge - nearestOnLine);
                        found = true;
                    }
                }
            }
        }
    }

    return found;
}

bool meshOctree::findNearestCorner
(
    point& nearest,
    scalar& distSq,
    label& nearestPoint,
    const point& p,
    const DynList<label>& patches
) const
{


    const label cLabel = findLeafContainingVertex(p);
    vector sizeVec;
    if( cLabel < 0 )
    {
        sizeVec.x() = sizeVec.y() = sizeVec.z() = searchRange_;
    }
    else
    {
        const scalar s = 0.75 * leaves_[cLabel]->size(rootBox_);
        sizeVec.x() = sizeVec.y() = sizeVec.z() = s;
    }

    //- find nearest surface vertex to the point p
    bool found(false);
    label iterationI(0);
    DynList<const meshOctreeCube*, 256> neighbours;

    const pointField& points = surface_.points();
    const VRWGraph& pEdges = surface_.pointEdges();
    const VRWGraph& eFacets = surface_.edgeFacets();

    distSq = VGREAT;
    nearestPoint = -1;

    do
    {
        const boundBox bb(p - sizeVec, p + sizeVec);

        neighbours.clear();
        findDataLeavesContainedInBox(bb, neighbours);
        labelHashSet checkedPoint;

        //- find nearest projection
        forAll(neighbours, neiI)
        {
            if( !neighbours[neiI]->hasContainedElements() )
                continue;

            const VRWGraph& ct =
                neighbours[neiI]->slotPtr()->containedTriangles_;
            const constRow el = ct[neighbours[neiI]->containedElements()];
            forAll(el, tI)
            {
                const labelledTri& tri = surface_[el[tI]];

                forAll(tri, pI)
                {
                    const label spI = tri[pI];

                    if( checkedPoint.found(spI) )
                        continue;

                    checkedPoint.insert(spI);

                    DynList<label> nodePatches;
                    label nEdges(0);

                    forAllRow(pEdges, spI, i)
                    {
                        const label eI = pEdges(spI, i);

                        if( eFacets.sizeOfRow(eI) != 2 )
                            break;

                        if(
                            surface_[eFacets(eI, 0)].region() !=
                            surface_[eFacets(eI, 1)].region()
                        )
                        {
                            //- found an edge attached to this vertex
                            ++nEdges;
                            nodePatches.appendIfNotIn
                            (
                                surface_[eFacets(eI, 0)].region()
                            );
                            nodePatches.appendIfNotIn
                            (
                                surface_[eFacets(eI, 1)].region()
                            );
                        }
                    }

                    if( nEdges > 2 )
                    {
                        //- check if all required patches
                        //- are present at this corner
                        nEdges = 0;
                        forAll(patches, i)
                        {
                            if( nodePatches.contains(patches[i]) )
                                ++nEdges;
                        }

                        if( nEdges >= patches.size() )
                        {
                            //- all patches are present, check the distance
                            const scalar dSq = Foam::magSqr(points[spI] - p);

                            if( dSq < distSq )
                            {
                                distSq = dSq;
                                found = true;
                                nearest = points[spI];
                                nearestPoint = spI;
                            }
                        }
                    }
                }
            }
        }

        if( !found )
            sizeVec *= 2.0;

    } while( !found && (iterationI++ < 3) );

    return found;
}

bool meshOctree::findNearestPointToPatches
(
    point& nearest,
    scalar& distSq,
    const point& p,
    const DynList<label>& patches,
    const scalar tol
) const
{
    if( patches.size() == 0 )
        return false;

    nearest = p;
    scalar distSqApprox;
    label iter(0);
    while( iter++ < 5 )
    {
        point newP(vector::zero);
        forAll(patches, patchI)
        {
            point np;
            label nearestTri;
            this->findNearestSurfacePointInRegion
            (
                np,
                distSqApprox,
                nearestTri,
                patches[patchI],
                nearest
            );

            newP += np;
        }

        newP /= patches.size();
        distSq = magSqr(newP - p);

        if( Foam::magSqr(newP - nearest) < tol * distSq )
            break;

        nearest = newP;
    }

    return true;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
