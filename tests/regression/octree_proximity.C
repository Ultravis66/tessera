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

int main()
{
    using namespace Foam;

    // The first widening box around (0.2, 0.2, 0.2) reaches 0.95 m
    // along each axis. It includes the diagonal triangle but misses the
    // supporting triangle 0.9 m away in the adjacent leaf.
    const pointField points(List<point>
    {
        {0.85, 0.85, 0.90}, {0.95, 0.85, 0.90}, {0.90, 0.95, 0.90},
        {1.10, 0.15, 0.15}, {1.10, 0.25, 0.15}, {1.10, 0.20, 0.25}
    });
    LongList<labelledTri> triangles;
    triangles.append(labelledTri(0, 1, 2, 0));
    triangles.append(labelledTri(3, 4, 5, 1));
    geometricSurfacePatchList patches(2);
    patches[0] = geometricSurfacePatch("wall", "diagonal", 0);
    patches[1] = geometricSurfacePatch("wall", "support", 1);
    const triSurf surface(triangles, patches, edgeLongList(), points);
    meshOctree octree(surface);
    meshOctreeModifier modifier(octree);
    modifier.rootBoxAccess() = boundBox(point(-2, -2, -2), point(2, 2, 2));
    for( label level = 0; level < 2; ++level )
    {
        labelList selected(modifier.leavesAccess().size(), 1);
        modifier.refineSelectedBoxes(selected);
    }

    const point probe(0.2, 0.2, 0.2);
    const scalar radius = 1;
    point nearest;
    scalar distSq;
    label triangle, region;
    octree.findNearestSurfacePoint(nearest, distSq, triangle, region, probe);
    if( region != 0 || distSq <= sqr(radius) )
    {
        std::cerr << "Expected widening search to stop at the farther triangle\n";
        return 1;
    }

    octree.findNearestSurfacePointWithin(nearest, distSq, triangle, region, probe, radius);
    if( region != 1 || mag(distSq - sqr(scalar(0.9))) > 1e-12 )
    {
        std::cerr << "Bounded search missed the supporting triangle\n";
        return 1;
    }
    if( !octree.regionWithinDistance(probe, 1, radius) || octree.regionWithinDistance(probe, 0, radius) )
    {
        std::cerr << "Per-patch bounded search disagreed with the support distances\n";
        return 1;
    }

    octree.findNearestSurfacePointWithin(nearest, distSq, triangle, region, probe, 0.1);
    if( region >= 0 )
    {
        std::cerr << "Bounded miss did not clear the returned region\n";
        return 1;
    }

    std::cout << "Bounded surface queries found the nearby patch and reported a miss at shorter range\n";
    return 0;
}
