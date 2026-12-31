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
#include "threadBudget.H"
#include "scopeTimer.H"
#include "mathematicalConstants.H"
#include "HashSet.H"

// #define DEBUGSearch

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include <vector>
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <limits>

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
    // Searches run concurrently during layer projection and repair.
    // Once the limit is reached, even frequent misses avoid the lock.
    void warnBoundaryRegion(const point& p,bool found,label region,bool details)
    {
        static std::atomic<label> count{0};
        constexpr label limit=5;
        if( count.load(std::memory_order_relaxed)>=limit ) return;
        # ifdef USE_OMP
        # pragma omp critical(meshOctreeBoundaryWarning)
        # endif
        {
            const label n=count.load(std::memory_order_relaxed);
            if( n<limit )
            {
                Warning << "Could not find a boundary region for vertex "
                        << p << endl;
                if( details )
                    Warning << "Found " << found << " and region "
                            << region << endl;
                if( n+1==limit )
                    Warning << "(further boundary-region warnings suppressed)"
                            << endl;
                count.store(n+1,std::memory_order_relaxed);
            }
        }
    }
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

    //- How far the point nearestPointOnTheTriangle gives may lie outside
    //- the triangle's bounding box: rounding, far less than this
    inline scalar boxTolerance(const boundBox& rootBox)
    {
        return 1e-9*Foam::max(cmptMax(cmptMag(rootBox.min())), cmptMax(cmptMag(rootBox.max())));
    }

    //- Is the triangle degenerate, or near enough that
    //- nearestPointOnTheTriangle may take it for one? Its nearest point is
    //- then taken on the line through an edge, which can lie off its box.
    //- (det as there; the room is far more than its rounding)
    inline bool mayBeDegenerate(const point& a, const point& b, const point& c)
    {
        const vector v0 = b - a;
        const vector v1 = c - a;
        const scalar d00 = (v0 & v0);
        const scalar d11 = (v1 & v1);
        const scalar d01 = (v0 & v1);
        return
            d00 * d11 < 1e-200
         || Foam::mag(d00 * d11 - d01 * d01) <= 1e-6 * d00 * d11;
    }

    //- The point of a triangle nearest to p, inside the triangle's box
    //- whatever its shape. (nearestPointOnTheTriangle takes the edge that
    //- the plane of the triangle says, and next to an obtuse corner the
    //- nearest point can lie on the other one: it gave the corner, too far.
    //- And the nearest point of a sliver could lie off its box, so that every
    //- search had to look at every sliver.)
    inline point nearestOnTriangle(const point& a, const point& b, const point& c, const point& p)
    {
        const vector ab = b - a, ac = c - a, ap = p - a;
        if( mayBeDegenerate(a, b, c) )
        {
            //- the nearest of its edges, or of its inside where that can be told
            point best(a);
            scalar least(Foam::magSqr(ap));
            const auto take = [&](const point& q)
            {
                const scalar dSq = Foam::magSqr(q - p);
                if( dSq < least ) { least = dSq; best = q; }
            };
            const auto edge = [&](const point& from, const vector& e)
            {
                const scalar eSq = (e & e);
                const scalar u = eSq > VSMALL ? ((p - from) & e)/eSq : scalar(0);
                take(from + Foam::max(scalar(0), Foam::min(scalar(1), u))*e);
            };
            edge(a, ab);
            edge(a, ac);
            edge(b, c - b);
            const scalar d00 = (ab & ab), d11 = (ac & ac), d01 = (ab & ac);
            const scalar d02 = (ab & ap), d12 = (ac & ap), det = d00*d11 - d01*d01;
            if( det > 1e-14*d00*d11 && det > VSMALL )
            {
                const scalar u = (d11*d02 - d01*d12)/det, v = (d00*d12 - d01*d02)/det;
                if( u >= 0 && v >= 0 && u + v <= 1 ) take(a + u*ab + v*ac);
            }
            return best;
        }

        const scalar d1 = (ab & ap), d2 = (ac & ap);
        if( d1 <= 0 && d2 <= 0 ) return a;
        const vector bp = p - b;
        const scalar d3 = (ab & bp), d4 = (ac & bp);
        if( d3 >= 0 && d4 <= d3 ) return b;
        const scalar vc = d1*d4 - d3*d2;
        if( vc <= 0 && d1 >= 0 && d3 <= 0 ) return a + (d1/(d1 - d3))*ab;
        const vector cp = p - c;
        const scalar d5 = (ab & cp), d6 = (ac & cp);
        if( d6 >= 0 && d5 <= d6 ) return c;
        const scalar vb = d5*d2 - d1*d6;
        if( vb <= 0 && d2 >= 0 && d6 <= 0 ) return a + (d2/(d2 - d6))*ac;
        const scalar va = d3*d6 - d5*d4;
        if( va <= 0 && d4 - d3 >= 0 && d5 - d6 >= 0 )
            return b + ((d4 - d3)/((d4 - d3) + (d5 - d6)))*(c - b);
        const scalar all = 1/(va + vb + vc);
        return a + (vb*all)*ab + (vc*all)*ac;
    }

    inline point nearestOnTriangle(const triSurf& surface, const label t, const point& p)
    {
        const pointField& pts = surface.points();
        const labelledTri& tri = surface[t];
        return nearestOnTriangle(pts[tri[0]], pts[tri[1]], pts[tri[2]], p);
    }

    //- Can triangle tI be nearer to p than limitSq? Not when its bounding
    //- box, widened by tol, is not nearer. Only a triangle strictly nearer
    //- than the best replaces it, so one passed over here would not have
    //- been taken: the result is the same, without the cost of its nearest
    //- point. (A degenerate triangle is always looked at: its nearest point
    //- is taken on the line through an edge, which can lie off the box.)
    inline bool mayBeNearer
    (
        const triSurf& surface,
        const label tI,
        const point& p,
        const scalar tol,
        const scalar limitSq
    )
    {
        const pointField& pts = surface.points();
        const labelledTri& tri = surface[tI];
        const point& a = pts[tri[0]];
        const point& b = pts[tri[1]];
        const point& c = pts[tri[2]];

        scalar dSq(0.0);
        for(direction k=0;k<3;++k)
        {
            const scalar lo = Foam::min(a[k], Foam::min(b[k], c[k])) - tol;
            const scalar hi = Foam::max(a[k], Foam::max(b[k], c[k])) + tol;
            const scalar g =
                Foam::max(Foam::max(lo - p[k], p[k] - hi), scalar(0));
            dSq += g * g;
        }
        if( dSq * (1.0 - 1e-12) < limitSq )
            return true;

        return mayBeDegenerate(a, b, c);
    }

    //- the same for nearestOnTriangle, which never leaves the triangle's box;
    //- one as far as the limit counts as well
    inline bool mayBeAsNear
    (
        const triSurf& surface,
        const label tI,
        const point& p,
        const scalar tol,
        const scalar limitSq
    )
    {
        const pointField& pts = surface.points();
        const labelledTri& tri = surface[tI];
        const point& a = pts[tri[0]];
        const point& b = pts[tri[1]];
        const point& c = pts[tri[2]];

        scalar dSq(0.0);
        for(direction k=0;k<3;++k)
        {
            const scalar lo = Foam::min(a[k], Foam::min(b[k], c[k])) - tol;
            const scalar hi = Foam::max(a[k], Foam::max(b[k], c[k])) + tol;
            const scalar g =
                Foam::max(Foam::max(lo - p[k], p[k] - hi), scalar(0));
            dSq += g * g;
        }
        return dSq * (1.0 - 1e-12) <= limitSq;
    }


    //- the regions of a mask as the bits of searchNode::regions
    inline unsigned long long regionBits(const boolList* regionMask)
    {
        if( !regionMask )
            return ~0ULL;

        //- (64 regions at a time: a car has 550, and this is asked before
        //- every search)
        const boolList& mask = *regionMask;
        const label n = mask.size(), whole = n - n%64;
        unsigned char any[64] = {0};
        for(label r=0;r<whole;r+=64)
            for(label i=0;i<64;++i)
                any[i] |= mask.begin()[r + i];
        for(label r=whole;r<n;++r)
            any[r - whole] |= mask[r];

        unsigned long long bits(0);
        for(label i=0;i<64;++i)
            bits |= (unsigned long long)(any[i] != 0) << i;

        return bits;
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

// * * * * * * * * * * * * * * * Kept cubes  * * * * * * * * * * * * * * * * //
//
// The cubes that hold triangles, each with the bounds and the regions of what
// lies in it: a search for the nearest triangle goes down these and leaves out
// all that is farther than the best so far. The bounds are those of the
// triangles within the cube, not of the whole triangles: a flat wall of two
// triangles lies in thousands of cubes, and each of them had the size of the
// wall. The nearest point of a triangle lies in one of the cubes that hold it.

void meshOctree::keepSearchTree(const bool on) const
{
    static std::atomic<unsigned long long> nTrees(0);
    std::vector<searchNode>().swap(searchNodes_);
    searchTreeNumber_ = ++nTrees;

    if
    (
        !on || Pstream::parRun() || !initialCubePtr_
     || !initialCubePtr_->hasContainedElements()
    )
        return;

    scopeTimer timer_("octree: cubes for the searches");
    const pointField& pts = surface_.points();
    std::vector<searchNode>& nodes = searchNodes_;
    const scalar room = boxTolerance(rootBox_) + 1e-9*mag(rootBox_.max() - rootBox_.min());

    auto newNode = [](std::vector<searchNode>& to, const meshOctreeCube* c)
    {
        searchNode nd;
        nd.cube = c;
        nd.regions = 0;
        nd.region = -1;
        for(direction k=0;k<3;++k)
        {
            nd.lo[k] = std::numeric_limits<float>::infinity();
            nd.hi[k] = -std::numeric_limits<float>::infinity();
        }
        nd.child = -1;
        nd.nLeaves = 0;
        nd.nChildren = 0;
        to.push_back(nd);
    };

    //- the triangles of a leaf
    auto fillLeaf = [&](searchNode& nd)
    {
        const meshOctreeCube* c = nd.cube;
        nd.nLeaves = 1;

        point lo(VGREAT, VGREAT, VGREAT), hi(-VGREAT, -VGREAT, -VGREAT);
        boundBox box;
        c->cubeBox(rootBox_, box.min(), box.max());
        const VRWGraph& ct = c->slotPtr()->containedTriangles_;
        const constRow el = ct[c->containedElements()];
        forAll(el, i)
        {
            const labelledTri& tri = surface_[el[i]];
            nd.regions |= 1ULL << (tri.region() & 63);
            nd.region = i == 0 || nd.region == tri.region() ? label(tri.region()) : label(-1);
            for(label k=0;k<3;++k)
            {
                lo = Foam::min(lo, pts[tri[k]]);
                hi = Foam::max(hi, pts[tri[k]]);
            }
        }

        for(direction k=0;k<3;++k)
        {
            //- (what lies in the cube; all of it where the octree ends, and in
            //- the direction across a flat one)
            if( !(isQuadtree_ && k == 2) )
            {
                if( box.min()[k] > rootBox_.min()[k] + room ) lo[k] = Foam::max(lo[k], box.min()[k] - room);
                if( box.max()[k] < rootBox_.max()[k] - room ) hi[k] = Foam::min(hi[k], box.max()[k] + room);
            }
            if( lo[k] <= hi[k] )
            {
                nd.lo[k] = std::nextafter
                (
                    float(lo[k]), -std::numeric_limits<float>::infinity()
                );
                nd.hi[k] = std::nextafter
                (
                    float(hi[k]), std::numeric_limits<float>::infinity()
                );
            }
        }
    };

    //- the cubes below one follow each other, in the order of
    //- dataLeavesInBox: those that hold triangles, but not the cube itself
    auto open = [&](std::vector<searchNode>& in, const label n)
    {
        const meshOctreeCube* c = in[n].cube;
        const label first = label(in.size());
        for(label scI=0;scI<8;++scI)
        {
            const meshOctreeCube* sub = c->subCube(scI);
            if( sub && sub != c && sub->hasContainedElements() )
                newNode(in, sub);
        }
        in[n].child = first;
        in[n].nChildren = label(in.size()) - first;
    };

    auto gather = [](std::vector<searchNode>& in, const label n)
    {
        searchNode& nd = in[n];
        for(label i=0;i<nd.nChildren;++i)
        {
            const searchNode& kid = in[nd.child + i];
            nd.regions |= kid.regions;
            nd.region = i == 0 || nd.region == kid.region ? kid.region : label(-1);
            nd.nLeaves += kid.nLeaves;
            for(direction k=0;k<3;++k)
            {
                nd.lo[k] = Foam::min(nd.lo[k], kid.lo[k]);
                nd.hi[k] = Foam::max(nd.hi[k], kid.hi[k]);
            }
        }
    };

    //- the cubes from the top down until there are enough of them to share
    //- out; what lies below each is made by one thread, and put after them in
    //- their order: the same tree with any number of threads. (Made by one
    //- thread, 0.35 s for a car of 2.4 million triangles, and it is made for
    //- each cut and each check of the wall: 53 times in one mesh.)
    //- A cube always comes after the one it lies in.
    newNode(nodes, initialCubePtr_);
    label nOpened(0);
    for(;nOpened<label(nodes.size()) && nodes.size() < 2048;++nOpened)
        if( !nodes[nOpened].cube->isLeaf() )
            open(nodes, nOpened);

    const label nTop = label(nodes.size());
    std::vector<std::vector<searchNode>> below(nTop - nOpened);
    std::vector<size_t> start(nTop - nOpened + 1, 0);
    # ifdef USE_OMP
    # pragma omp parallel num_threads(threadBudget::requested()) if( nTop > 256 )
    # endif
    {
        # ifdef USE_OMP
        # pragma omp for schedule(dynamic, 8)
        # endif
        for(label n=0;n<nTop;++n)
        {
            if( nodes[n].cube->isLeaf() )
            {
                fillLeaf(nodes[n]);
                continue;
            }
            if( n < nOpened )
                continue;

            std::vector<searchNode>& own = below[n - nOpened];
            own.push_back(nodes[n]);
            for(label i=0;i<label(own.size());++i)
            {
                if( own[i].cube->isLeaf() )
                    fillLeaf(own[i]);
                else
                    open(own, i);
            }
            for(label i=label(own.size())-1;i>=0;--i)
                if( own[i].child >= 0 )
                    gather(own, i);
        }

        # ifdef USE_OMP
        # pragma omp single
        # endif
        {
            start[0] = nodes.size();
            for(size_t i=0;i<below.size();++i)
                start[i + 1] = start[i] + (below[i].empty() ? 0 : below[i].size() - 1);
            nodes.resize(start.back());
        }

        # ifdef USE_OMP
        # pragma omp for schedule(dynamic, 8)
        # endif
        for(label b=0;b<label(below.size());++b)
        {
            std::vector<searchNode>& own = below[b];
            if( own.empty() )
                continue;
            for(size_t i=0;i<own.size();++i)
            {
                if( own[i].child >= 0 )
                    own[i].child += label(start[b]) - 1;
                nodes[i ? start[b] + i - 1 : size_t(nOpened + b)] = own[i];
            }
            std::vector<searchNode>().swap(own);
        }
    }
    for(label n=nOpened-1;n>=0;--n)
        if( nodes[n].child >= 0 )
            gather(nodes, n);
}

scalar meshOctree::nearestLeafDistance
(
    const point& p,
    const boolList* regionMask,
    const unsigned long long maskBits
) const
{
    label n(0);
    while( searchNodes_[n].child >= 0 )
    {
        const searchNode& nd = searchNodes_[n];
        label next(-1);
        scalar least(VGREAT);
        for(label i=0;i<nd.nChildren;++i)
        {
            const searchNode& kid = searchNodes_[nd.child + i];
            if( kid.holdsNone(regionMask, maskBits) )
                continue;
            scalar dSq(0.0);
            for(direction k=0;k<3;++k)
            {
                const scalar g =
                    Foam::max
                    (
                        Foam::max(scalar(kid.lo[k]) - p[k], p[k] - scalar(kid.hi[k])),
                        scalar(0)
                    );
                dSq += g * g;
            }
            if( next < 0 || dSq < least )
            {
                next = nd.child + i;
                least = dSq;
            }
        }
        if( next < 0 )
            return VGREAT;
        n = next;
    }

    const meshOctreeCube& leaf = *searchNodes_[n].cube;
    const scalar tol = boxTolerance(rootBox_);
    scalar best(VGREAT);
    const VRWGraph& ct = leaf.slotPtr()->containedTriangles_;
    const constRow el = ct[leaf.containedElements()];
    forAll(el, tI)
    {
        if( regionMask && !(*regionMask)[surface_[el[tI]].region()] )
            continue;
        if( mayBeAsNear(surface_, el[tI], p, tol, best) )
            best = Foam::min(best, Foam::magSqr(nearestOnTriangle(surface_, el[tI], p) - p));
    }

    return best;
}

// * * * * * * * * * * * * * * Which way they face * * * * * * * * * * * * * //
//
// Is anything near a triangle that faces it? Asked for each triangle of the
// walls with layers, by up to 15 searches for the nearest triangle from points
// above it, though next to nearly all of them there is nothing but the wall
// they lie on. The directions are put in 54 groups, nine to each side of a cube.

namespace
{
    struct facingGroups
    {
        vector at[54];
        scalar radius[54];

        facingGroups()
        {
            for(label side=0;side<6;++side)
                for(label i=0;i<3;++i)
                    for(label j=0;j<3;++j)
                    {
                        const auto dir = [&](const scalar u, const scalar v)
                        {
                            vector d;
                            d[side/2] = side%2 ? -1 : 1;
                            d[(side/2 + 1)%3] = u;
                            d[(side/2 + 2)%3] = v;
                            return vector(d/mag(d));
                        };
                        const label g = 9*side + 3*i + j;
                        const scalar u = (2*i - 2)/3.0, v = (2*j - 2)/3.0;
                        at[g] = dir(u, v);
                        radius[g] = 0;
                        for(label c=0;c<4;++c)
                            radius[g] = Foam::max
                            (
                                radius[g],
                                std::acos(Foam::min(scalar(1), at[g] & dir(u + (c%2 ? 1 : -1)/3.0, v + (c/2 ? 1 : -1)/3.0)))
                            );
                        radius[g] += 1e-6;
                    }
        }

        static label of(const vector& n)
        {
            label k(0);
            if( mag(n[1]) > mag(n[k]) ) k = 1;
            if( mag(n[2]) > mag(n[k]) ) k = 2;
            const scalar m = mag(n[k]);
            const auto third = [&](const scalar x)
            {
                return Foam::max(label(0), Foam::min(label(2), label(1.5*(x/m + 1))));
            };
            return 9*(2*k + (n[k] < 0 ? 1 : 0)) + 3*third(n[(k + 1)%3]) + third(n[(k + 2)%3]);
        }
    };

    const facingGroups& facing()
    {
        static const facingGroups groups;
        return groups;
    }
}

void meshOctree::searchTreeFacing
(
    const std::vector<vector>& normals,
    std::vector<unsigned long long>& groups
) const
{
    const label nNodes = label(searchNodes_.size());
    groups.assign(nNodes, 0);

    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256)
    # endif
    for(label n=0;n<nNodes;++n)
    {
        const searchNode& nd = searchNodes_[n];
        if( nd.child >= 0 )
            continue;
        const VRWGraph& ct = nd.cube->slotPtr()->containedTriangles_;
        const constRow el = ct[nd.cube->containedElements()];
        forAll(el, i)
            if( el[i] < label(normals.size()) && mag(normals[el[i]]) >= VSMALL )
                groups[n] |= 1ULL << facingGroups::of(normals[el[i]]);
    }

    //- (a cube comes after the one it lies in)
    for(label n=nNodes-1;n>=0;--n)
        for(label i=0;i<searchNodes_[n].nChildren;++i)
            groups[n] |= groups[searchNodes_[n].child + i];
}

unsigned long long meshOctree::facingGroupsAgainst(const vector& n, const scalar cosMost)
{
    const facingGroups& all = facing();
    const scalar cone = std::acos(cosMost);
    unsigned long long groups(0);
    for(label g=0;g<54;++g)
        if( cone + all.radius[g] >= constant::mathematical::pi || (all.at[g] & n) <= -std::cos(cone + all.radius[g]) )
            groups |= 1ULL << g;
    return groups;
}

bool meshOctree::mayFace
(
    const boundBox& bb,
    const point& from,
    const vector& n,
    const std::vector<unsigned long long>& groups,
    const unsigned long long wanted,
    const boolList* regionMask,
    const unsigned long long regionMaskBits
) const
{
    if( searchNodes_.empty() || groups.size() != searchNodes_.size() )
        return true;

    DynList<label, 256> stack;
    stack.append(0);
    while( stack.size() )
    {
        const label at = stack.removeLastElement();
        const searchNode& nd = searchNodes_[at];
        if( !(groups[at] & wanted) || nd.holdsNone(regionMask, regionMaskBits) )
            continue;

        //- (nothing of it in the box, or ahead)
        bool apart(false);
        scalar ahead(0);
        for(direction k=0;k<3;++k)
        {
            const scalar lo = nd.lo[k], hi = nd.hi[k];
            if( lo > bb.max()[k] || hi < bb.min()[k] )
                apart = true;
            ahead += Foam::max((lo - from[k])*n[k], (hi - from[k])*n[k]);
        }
        if( apart || ahead < 0 )
            continue;

        if( nd.child < 0 )
            return true;

        for(label i=nd.nChildren-1;i>=0;--i)
            stack.append(nd.child + i);
    }

    return false;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * One walk down the kept cubes * * * * * * * * * * //
//
// The triangle nearest to p wherever it lies, but none farther than the root of
// limitSq. Of several equally near (a point over an edge) the one with the
// lowest number: the answer depends neither on the way down the tree nor on the
// bound the walk begins with. So any triangle at hand may give that bound: the
// last one this thread found, for the points asked about in turn lie next to
// each other (some five on every edge the cut crosses).

void meshOctree::findNearestDownTree
(
    point& nearest,
    scalar& distSq,
    label& nearestTriangle,
    label& region,
    const point& p,
    const scalar limitSq,
    const boolList* regionMask
) const
{
    struct foundLast
    {
        unsigned long long tree = 0;
        label triangle = -1;
        point p = point::zero;
        scalar cube = 0;
    };
    static thread_local foundLast mine;
    foundLast& last = mine;

    const unsigned long long maskBits = regionBits(regionMask);
    const scalar tol = boxTolerance(rootBox_);
    scalar best(limitSq);

    bool bounded(false);
    if
    (
        last.tree == searchTreeNumber_
     && (!regionMask || (*regionMask)[surface_[last.triangle].region()])
    )
    {
        best = Foam::min(best, Foam::magSqr(nearestOnTriangle(surface_, last.triangle, p) - p));
        bounded = Foam::magSqr(p - last.p) < sqr(last.cube);
    }
    if( !bounded )
        best = Foam::min(best, nearestLeafDistance(p, regionMask, maskBits));

    const auto away = [&](const searchNode& nd)
    {
        scalar dSq(0.0);
        for(direction k=0;k<3;++k)
        {
            const scalar g = Foam::max
            (
                Foam::max(scalar(nd.lo[k]) - p[k], p[k] - scalar(nd.hi[k])),
                scalar(0)
            );
            dSq += g * g;
        }
        return dSq * (1.0 - 1e-12);
    };

    label taken(-1), foundIn(-1);
    for(label attempt=0;attempt<2 && taken<0;++attempt)
    {
        //- (the bound came from a triangle, so one is found. Should the cube
        //- that holds its nearest point not list it: again, without it)
        if( attempt )
            best = limitSq;

        //- a wall of large triangles is met again in every cube: the last few
        //- looked at are known
        label seen[16];
        for(label i=0;i<16;++i)
            seen[i] = -1;

        //- (the nearer of two cubes first. Seven stay behind at each level, and
        //- there are 31 at the most)
        struct waiting { label node; scalar dSq; };
        waiting stack[256];
        label nWaiting(0);
        if( !searchNodes_[0].holdsNone(regionMask, maskBits) )
            stack[nWaiting++] = waiting{0, 0.0};
        while( nWaiting )
        {
            const waiting w = stack[--nWaiting];
            if( w.dSq > best )
                continue;
            const searchNode& nd = searchNodes_[w.node];

            if( nd.child >= 0 )
            {
                label nearestKid(-1);
                for(label i=nd.child;i<nd.child+nd.nChildren;++i)
                {
                    const searchNode& kid = searchNodes_[i];
                    if( kid.holdsNone(regionMask, maskBits) )
                        continue;
                    const scalar dSq = away(kid);
                    if( dSq > best )
                        continue;
                    stack[nWaiting] = waiting{i, dSq};
                    if( nearestKid < 0 || dSq < stack[nearestKid].dSq )
                        nearestKid = nWaiting;
                    ++nWaiting;
                }
                if( nearestKid >= 0 )
                    std::swap(stack[nearestKid], stack[nWaiting - 1]);
                continue;
            }

            const VRWGraph& ct = nd.cube->slotPtr()->containedTriangles_;
            const constRow el = ct[nd.cube->containedElements()];
            forAll(el, tI)
            {
                const label t = el[tI];
                if( seen[t & 15] == t )
                    continue;
                seen[t & 15] = t;
                if( regionMask && nd.region < 0 && !(*regionMask)[surface_[t].region()] )
                    continue;
                if( !mayBeAsNear(surface_, t, p, tol, best) )
                    continue;

                const point q = nearestOnTriangle(surface_, t, p);
                const scalar dSq = Foam::magSqr(q - p);
                if( dSq < best || (dSq == best && (taken < 0 || t < taken)) )
                {
                    best = dSq;
                    nearest = q;
                    taken = t;
                    foundIn = w.node;
                }
            }
        }
        if( best == limitSq && taken < 0 )
            break;
    }

    if( taken < 0 )
        return;

    distSq = best;
    nearestTriangle = taken;
    region = surface_[taken].region();

    if( nearestCheck() )
    {
        //- debugging: compare with every triangle of the regions asked for
        scalar least(VGREAT);
        label first(-1);
        forAll(surface_, t)
            if( !regionMask || (*regionMask)[surface_[t].region()] )
            {
                const scalar dSq = Foam::magSqr(nearestOnTriangle(surface_, t, p) - p);
                if( dSq < least ) { least = dSq; first = t; }
            }
        ++nTreeChecked;
        if( least != distSq || first != taken )
        {
            if( ++nTreeWrong <= 5 )
            {
                # ifdef USE_OMP
                # pragma omp critical(meshOctreeNearestCheck)
                # endif
                Info<< "Nearest search down the tree: at " << p
                    << " distance " << Foam::sqrt(distSq) << " to " << taken
                    << ", by every triangle " << Foam::sqrt(least) << " to " << first << endl;
            }
        }
    }

    if( last.tree != searchTreeNumber_ || last.triangle != taken )
    {
        last.tree = searchTreeNumber_;
        last.triangle = taken;
        last.cube = searchNodes_[foundIn].cube->size(rootBox_);
    }
    last.p = p;
}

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
    //- (with the cubes kept the nearest of all costs less than one of the
    //- boxes below. Ten widenings of the box reach a thousand cells out; with
    //- fewer nothing outside the last box is asked for)
    if( !searchNodes_.empty() )
    {
        region = -1;
        nearestTriangle = 1;
        distSq = VGREAT;
        scalar limitSq(VGREAT);
        if( maxWidenings < 10 )
        {
            const label leaf = findLeafContainingVertex(p);
            const scalar half =
                (leaf < 0 ? searchRange_ : 0.75*leaves_[leaf]->size(rootBox_))
               *std::pow(2.0, Foam::max(maxWidenings, label(0)));
            limitSq = 3.0*sqr(half);
        }
        findNearestDownTree(nearest, distSq, nearestTriangle, region, p, limitSq, regionMask);
        if( region < 0 )
            warnBoundaryRegion(p, false, region, true);
        return;
    }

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
    const scalar tol = boxTolerance(rootBox_);

    //- did a box hold more leaves than its list? (see above)
    bool byTree(false);

    //- the triangles of a leaf, each once per pass: one strictly nearer
    //- than the best replaces it
    auto lookAt = [&](const meshOctreeCube& leaf, const bool firstPass)
    {
        const VRWGraph& ct = leaf.slotPtr()->containedTriangles_;
        const constRow el = ct[leaf.containedElements()];
        forAll(el, tI)
        {
            if( stamp.seen(el[tI]) )
                continue;

            //- only the regions asked for
            if( regionMask && !(*regionMask)[surface_[el[tI]].region()] )
                continue;

            if( !mayBeNearer(surface_, el[tI], p, tol, distSq) )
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
                if( firstPass )
                    found = true;
            }
        }
    };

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

            lookAt(*neighbours[neiI], true);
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

        //- (the triangles of the last pass stay marked: none of them is
        //- nearer than the one it gave, so they need no second look)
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

            lookAt(*neighbours[neiI], false);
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
        warnBoundaryRegion(p,found,region,true);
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

    if( !searchNodes_.empty() )
    {
        findNearestDownTree
        (
            nearest, distSq, nearestTriangle, region, p,
            sqr(range), regionMask
        );
        return;
    }

    const vector sizeVec(range, range, range);
    const boundBox bb(p - sizeVec, p + sizeVec);

    triangleStamp& stamp = threadStamp();
    const scalar rangeSq = sqr(range);

    //- (taken: nearer than the best and no farther than range)
    const scalar tol = boxTolerance(rootBox_);
    const scalar rangeLimitSq = std::nextafter(rangeSq, VGREAT);

    auto lookAt = [&](const meshOctreeCube& leaf)
    {
        const VRWGraph& ct = leaf.slotPtr()->containedTriangles_;
        const constRow el = ct[leaf.containedElements()];
        forAll(el, tI)
        {
            if( stamp.seen(el[tI]) )
                continue;

            if( regionMask && !(*regionMask)[surface_[el[tI]].region()] )
                continue;

            if
            (
                !mayBeNearer
                (
                    surface_, el[tI], p, tol, Foam::min(distSq, rangeLimitSq)
                )
            )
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
    };

    DynList<const meshOctreeCube*, 256> neighbours;
    findDataLeavesContainedInBox(bb, neighbours);

    stamp.next(surface_.size());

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

        lookAt(*neighbours[neiI]);
    }
}

bool meshOctree::findNearestInRegions
(
    point& nearest,
    scalar& distSq,
    label& nearestTriangle,
    label& region,
    const point& p,
    const boolList& regionMask
) const
{
    distSq = VGREAT;
    nearestTriangle = -1;
    region = -1;
    if( !searchNodes_.empty() )
    {
        findNearestDownTree(nearest, distSq, nearestTriangle, region, p, VGREAT, &regionMask);
        return region >= 0;
    }

    triangleStamp& stamp = threadStamp();
    stamp.next(surface_.size());
    bool found(false);
    nearestByTree
    (
        *initialCubePtr_,
        rootBox_,
        surface_,
        nullptr,
        &regionMask,
        -1,
        p,
        stamp,
        nearest,
        distSq,
        nearestTriangle,
        region,
        found
    );

    return found;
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
        warnBoundaryRegion(p,found,region,false);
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
