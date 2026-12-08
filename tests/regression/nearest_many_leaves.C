/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/

#include "meshOctree.H"
#include "meshOctreeModifier.H"
#include "triSurf.H"

#include <iostream>

// A plate of two triangles (patch 0) and, a little above each of its four
// corners, one small triangle (patch 1). The octree is refined at the surface
// until more leaves hold triangles than a search for the leaves in a box
// collects (meshOctreeCube::maxLeavesInBox). Seen from high above a corner
// the small triangle there is the nearest of the surface, and for at least
// one corner the leaf that holds it comes up in the walk through the tree
// after the list of leaves is full. A search that reads the list misses it
// and gives the plate, or the small triangle of another corner; the searches
// for the nearest triangle have to find it all the same, and every answer is
// compared with all triangles of the surface.
//
// With NEAREST_PROBE_OLD_LIBRARY defined the probe leaves out the counters
// that came with the search down the tree, and so compiles against a build
// from before it (which it fails).

namespace
{
// the point of triangle (a, b, c) nearest to p (Ericson, Real-Time Collision
// Detection, 5.1.5): the probe's own, so that the comparison does not lean on
// the library it tests
Foam::point nearestOnTriangle(const Foam::point& p, const Foam::point& a, const Foam::point& b, const Foam::point& c)
{
    using Foam::scalar;
    const Foam::vector ab = b - a, ac = c - a, ap = p - a;
    const scalar d1 = ab & ap, d2 = ac & ap;
    if( d1 <= 0 && d2 <= 0 ) return a;
    const Foam::vector bp = p - b;
    const scalar d3 = ab & bp, d4 = ac & bp;
    if( d3 >= 0 && d4 <= d3 ) return b;
    const scalar vc = d1*d4 - d3*d2;
    if( vc <= 0 && d1 >= 0 && d3 <= 0 ) return a + ab*(d1/(d1 - d3));
    const Foam::vector cp = p - c;
    const scalar d5 = ab & cp, d6 = ac & cp;
    if( d6 >= 0 && d5 <= d6 ) return c;
    const scalar vb = d5*d2 - d1*d6;
    if( vb <= 0 && d2 >= 0 && d6 <= 0 ) return a + ac*(d2/(d2 - d6));
    const scalar va = d3*d6 - d5*d4;
    if( va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0 ) return b + (c - b)*((d4 - d3)/((d4 - d3) + (d5 - d6)));
    const scalar den = 1.0/(va + vb + vc);
    return a + ab*(vb*den) + ac*(vc*den);
}
}

int main()
{
    using namespace Foam;

    # ifdef NEAREST_PROBE_OLD_LIBRARY
    const label maxLeaves = 50000;
    # else
    const label maxLeaves = meshOctreeCube::maxLeavesInBox;
    # endif

    const scalar zPlate = 0.013, zSmall = 0.1, w = 0.004;
    const scalar corner[4][2] = {{0.03, 0.03}, {0.97, 0.03}, {0.97, 0.97}, {0.03, 0.97}};
    pointField points(16);
    points[0] = point(0, 0, zPlate);
    points[1] = point(1, 0, zPlate);
    points[2] = point(1, 1, zPlate);
    points[3] = point(0, 1, zPlate);
    LongList<labelledTri> triangles;
    triangles.append(labelledTri(0, 1, 2, 0));
    triangles.append(labelledTri(0, 2, 3, 0));
    for( label c = 0; c < 4; ++c )
    {
        points[4 + 3*c] = point(corner[c][0], corner[c][1], zSmall);
        points[5 + 3*c] = point(corner[c][0] + w, corner[c][1], zSmall);
        points[6 + 3*c] = point(corner[c][0], corner[c][1] + w, zSmall);
        triangles.append(labelledTri(4 + 3*c, 5 + 3*c, 6 + 3*c, 1));
    }
    geometricSurfacePatchList patches(2);
    patches[0] = geometricSurfacePatch("wall", "plate", 0);
    patches[1] = geometricSurfacePatch("wall", "small", 1);
    const triSurf surface(triangles, patches, edgeLongList(), points);

    meshOctree octree(surface);
    meshOctreeModifier modifier(octree);
    modifier.rootBoxAccess() = boundBox(point(-2, -2, -2), point(2, 2, 2));
    // two levels everywhere (leaves of 1 m), then eight more at the surface
    // (leaves of 3.9 mm: the plate alone lies in 256 x 256 of them)
    for( label level = 0; level < 10; ++level )
    {
        labelList selected(modifier.leavesAccess().size(), 0);
        forAll(selected, leafI)
            if( level < 2 || octree.hasContainedTriangles(leafI) ) selected[leafI] = 1;
        modifier.refineSelectedBoxes(selected);
    }
    label nHolding = 0;
    for( label leafI = 0; leafI < octree.numberOfLeaves(); ++leafI )
        if( octree.hasContainedTriangles(leafI) ) ++nHolding;
    if( nHolding <= maxLeaves )
    {
        std::cerr << "Only " << nHolding << " leaves hold triangles: no more than a box search collects, nothing is tested\n";
        return 1;
    }

    label nWrong = 0;
    for( label c = 0; c < 4; ++c )
    {
        const point probe(corner[c][0], corner[c][1], 1.3);
        // every triangle: the nearest of all, and of the small ones
        scalar bestSq = VGREAT, bestSmallSq = VGREAT;
        label bestRegion = -1;
        forAll(surface, triI)
        {
            const labelledTri& t = surface[triI];
            const scalar dSq = magSqr(nearestOnTriangle(probe, points[t[0]], points[t[1]], points[t[2]]) - probe);
            if( dSq < bestSq ) { bestSq = dSq; bestRegion = surface[triI].region(); }
            if( surface[triI].region() == 1 && dSq < bestSmallSq ) bestSmallSq = dSq;
        }
        if( bestRegion != 1 || mag(bestSq - sqr(scalar(1.2))) > 1e-9 )
        {
            std::cerr << "The probe is not set up as meant: nearest patch " << bestRegion << " at " << std::sqrt(bestSq) << "\n";
            return 1;
        }
        auto wrong = [&](const char* what, const label region, const scalar distSq, const scalar wantSq)
        {
            if( region == 1 && mag(distSq - wantSq) <= 1e-12*wantSq ) return;
            std::cerr << "corner " << c << ": " << what << " gave patch " << region << " at " << std::sqrt(distSq)
                      << ", the nearest triangle is the small one at " << std::sqrt(wantSq) << "\n";
            ++nWrong;
        };
        point nearest;
        scalar distSq;
        label triangle, region;
        // the widening search, with and without the pass over the distance found
        octree.findNearestSurfacePoint(nearest, distSq, triangle, region, probe, 10, true);
        wrong("findNearestSurfacePoint (exact)", region, distSq, bestSq);
        octree.findNearestSurfacePoint(nearest, distSq, triangle, region, probe, 10, false);
        wrong("findNearestSurfacePoint", region, distSq, bestSq);
        // within a range that reaches the plate too (1.287 m below the probe)
        octree.findNearestSurfacePointWithin(nearest, distSq, triangle, region, probe, 1.29);
        wrong("findNearestSurfacePointWithin", region, distSq, bestSq);
        if( !octree.regionWithinDistance(probe, 1, 1.29) )
        {
            std::cerr << "corner " << c << ": regionWithinDistance does not see the small triangle 1.2 m away\n";
            ++nWrong;
        }
        // among the small triangles only
        octree.findNearestSurfacePointInRegion(nearest, distSq, triangle, 1, probe);
        wrong("findNearestSurfacePointInRegion", 1, distSq, bestSmallSq);
    }

    # ifndef NEAREST_PROBE_OLD_LIBRARY
    const label nShort = meshOctree::boxSearchesCutShort(), nTree = meshOctree::boxSearchesByTree();
    if( !nShort || nTree != nShort )
    {
        std::cerr << nShort << " box searches held more leaves than their list, " << nTree
                  << " went down the tree: expected some, and all of them\n";
        return 1;
    }
    std::cout << nHolding << " leaves hold triangles; " << nShort << " box searches held more than "
              << maxLeaves << " and went down the tree. ";
    # endif
    if( nWrong )
    {
        std::cerr << nWrong << " answers are not the nearest triangle\n";
        return 1;
    }
    std::cout << "Every search gave the nearest triangle, as found by looking at all of them\n";
    return 0;
}
