/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------Description
    The nearest point of several pieces of the surface (the regions that make
    up a patch). Looked for one region after the other, every one was searched
    for every point, the far ones in a box that doubles up to five times: on a
    high-lift wing of 1078 pieces the split of the wall faces took ten minutes
    of twenty threads. A region whose bounding box is farther off than the
    nearest point found so far cannot hold a nearer one, and is left out. The
    result is that of searching them all, in their order.

\*---------------------------------------------------------------------------*/

#ifndef nearestOfRegions_H
#define nearestOfRegions_H

#include "meshOctree.H"
#include "triSurf.H"
#include <vector>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class nearestOfRegions
{
    const meshOctree& octree_;
    std::vector<point> lo_, hi_;

    scalar boxDistSq(const label region, const point& p) const
    {
        scalar d = 0;
        for( direction i = 0; i < 3; ++i )
        {
            const scalar e = max(scalar(0), max(lo_[region][i] - p[i], p[i] - hi_[region][i]));
            d += e*e;
        }
        return d;
    }

public:

    nearestOfRegions(const meshOctree& octree)
    :
        octree_(octree)
    {
        const triSurf& surf = octree.surface();
        lo_.assign(surf.patches().size(), point(GREAT, GREAT, GREAT));
        hi_.assign(surf.patches().size(), point(-GREAT, -GREAT, -GREAT));
        for( label t = 0; t < surf.size(); ++t )
        {
            const label r = surf[t].region();
            if( r < 0 || r >= label(lo_.size()) ) continue;
            for( direction i = 0; i < 3; ++i )
            {
                lo_[r] = min(lo_[r], surf.points()[surf[t][i]]);
                hi_[r] = max(hi_[r], surf.points()[surf[t][i]]);
            }
        }
    }

    //- the region nearest to p of those given (-1: none was found), its
    //- nearest point and the square of the distance. Read only: for any
    //- number of threads at once
    label find(const std::vector<label>& regions, const point& p, point& nearest, scalar& distSq) const
    {
        // One walk down the tree for all the regions together. A search of
        // its own for each, below, grows a box until the region is met: a
        // long region bent round p has p inside its bounds and no triangle
        // near, and its box took in the leaves of every other surface there
        // (on the CRM-HL wing up to 50 000 a search).
        if( !Pstream::parRun() )
        {
            static thread_local boolList mask;
            if( mask.size() != label(lo_.size()) )
            {
                mask.setSize(lo_.size());
                mask = false;
            }
            for( const label r : regions ) if( r >= 0 && r < mask.size() ) mask[r] = true;
            label tri = -1, region = -1;
            point q(p);
            scalar dSq = GREAT;
            const bool found = octree_.findNearestInRegions(q, dSq, tri, region, p, mask);
            for( const label r : regions ) if( r >= 0 && r < mask.size() ) mask[r] = false;
            distSq = found ? dSq : GREAT;
            if( found ) nearest = q;
            return region;
        }
        return findEach(regions, p, nearest, distSq);
    }

    //- the same by a search for each region (on several processors)
    label findEach(const std::vector<label>& regions, const point& p, point& nearest, scalar& distSq) const
    {
        label best = -1;
        distSq = GREAT;
        // the region whose box is nearest sets the first bound
        label seed = -1;
        scalar seedBox = GREAT;
        for( const label r : regions )
        {
            const scalar d = boxDistSq(r, p);
            if( d < seedBox ) { seedBox = d; seed = r; }
        }
        if( seed < 0 ) return -1;
        point seedPoint(p);
        scalar seedSq = GREAT;
        label seedTri = -1;
        octree_.findNearestSurfacePointInRegion(seedPoint, seedSq, seedTri, seed, p);
        // (a hair wider, for the rounding of the two distances)
        scalar bound = seedTri >= 0 ? seedSq*(1 + 1e-9) : GREAT;
        for( const label r : regions )
        {
            point q(p);
            scalar dSq = GREAT;
            label tri = -1;
            if( r == seed ) { q = seedPoint; dSq = seedSq; tri = seedTri; }
            else
            {
                if( boxDistSq(r, p) > bound ) continue;
                octree_.findNearestSurfacePointInRegion(q, dSq, tri, r, p);
            }
            if( tri >= 0 && dSq < distSq )
            {
                distSq = dSq;
                nearest = q;
                best = r;
                bound = min(bound, dSq*(1 + 1e-9));
            }
        }
        return best;
    }
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
