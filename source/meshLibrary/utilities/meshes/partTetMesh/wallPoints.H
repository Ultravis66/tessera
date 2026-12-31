// Copyright (C) 2026 Mitchell Stolk
// SPDX-License-Identifier: GPL-3.0-or-later
// The points of the walls while the volume is smoothed and untangled: a point may slide on its own patch, a point between
// two patches along the line where they meet, and a corner stays. Without this the untangler took wall points off the
// surface wherever a cell beside them was inverted (three bodies through each other: 263 of 9000 wall faces by up to 1.6
// cells, on a wall that lay on the surface to the last digit before).
#ifndef wallPoints_H
#define wallPoints_H

#include "DynList.H"
#include "VRWGraph.H"
#include "labelList.H"
#include "meshOctree.H"
#include "meshSurfaceEngine.H"
#include "meshSurfacePartitioner.H"

namespace Foam
{
struct wallPoints
{
    const meshOctree& octree;
    labelList number;                   // of the boundary point, for each point of the mesh; -1: not at the boundary
    VRWGraph patches;                   // of each boundary point

    wallPoints(polyMeshGen& mesh, const meshOctree& o)
    :
        octree(o)
    {
        const meshSurfaceEngine mse(mesh);
        number = mse.bp();
        patches = meshSurfacePartitioner(mse).pointPatches();
    }

    //- the place of a point's own patch nearest to x, or of the line between its two patches; false: none, or a corner
    bool nearest(const label pointI, const point& x, point& at) const
    {
        const label b = pointI < number.size() ? number[pointI] : -1;
        if( b < 0 || b >= label(patches.size()) ) return false;
        const label n = patches.sizeOfRow(b);
        scalar d2 = VGREAT;
        label which = -1;
        if( n == 1 )
        {
            octree.findNearestSurfacePointInRegion(at, d2, which, patches(b, 0), x);
            return which >= 0;
        }
        if( n != 2 ) return false;
        DynList<label> both;
        both.append(patches(b, 0));
        both.append(patches(b, 1));
        return octree.findNearestEdgePoint(at, d2, which, x, both);
    }

    //- where a point goes that is asked to move from old to wanted (safe on many threads)
    point held(const label pointI, const point& old, const point& wanted) const
    {
        if( pointI >= number.size() || number[pointI] < 0 ) return wanted;
        point at(old);
        const scalar moved = magSqr(wanted - old);
        // (the wall is farther off than the point went: it was not on its patch before either, and stays)
        return moved > 0 && nearest(pointI, wanted, at) && magSqr(at - wanted) <= 4*moved ? at : old;
    }
};
} // End namespace Foam

#endif
