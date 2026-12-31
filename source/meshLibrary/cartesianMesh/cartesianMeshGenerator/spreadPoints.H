/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/
// Two neighbouring points of a wall in one place, or all but in one, are moved apart along the wall.
//
// A point between two patches goes to the place of the line between them that is nearest to it, and where that line has a
// corner, all points on its outer side go to that corner. The cells between them have an edge of no length there. Without
// layers that is one poor cell; layers divided on such an edge are squeezed into nothing. (A propeller with a thin strip
// along the tip of its blades as a patch of its own: 45 such edges at 12 places. In one of them stood 280 of the 290
// faces above the skewness limit, the worst 70.)
//
// One of the two goes a part of the way to its next neighbour: a point between two patches along their line, a point of one
// patch on that patch; a corner stays. Only where no cell round it becomes worse than it may be. One after the other, in the
// order of their numbers.
#ifndef spreadPoints_H
#define spreadPoints_H

#include "backToWall.H"
#include "crowdedPoints.H"

namespace Foam
{
class spreadPoints : roundPoints
{
    struct worst { label invalid = 0, bad = 0; float skew = 0, angle = 0; };

    void number(const label c)
    {
        if( number_[c] >= 0 ) return;
        number_[c] = label(centres_.size());
        centres_.push_back(point(vector::zero));
        volumes_.push_back(0);
        measureCell(c);
    }

    //- the faces of the cells round a point, as they are now
    worst look(const std::vector<label>& cs, const std::vector<label>& fs)
    {
        for( const label c : cs ) measureCell(c);
        worst w;
        for( const label f : fs )
        {
            const state s = measure(f);
            w.invalid += s.invalid;
            w.bad += s.bad;
            w.skew = max(w.skew, s.skew);
            w.angle = max(w.angle, s.angle);
        }
        return w;
    }

public:

    label nFound = 0, nMoved = 0;               // the edges found, and the points moved
    std::vector<std::pair<label, label>> left;  // the points of those that are left (points of the mesh)

    //- share: an edge shorter than this share of those beside it; apart: what it, and every edge at the point moved, has at
    //  least afterwards
    spreadPoints
    (
        polyMeshGen& mesh, const meshOctree& octree, const scalar skewness, const scalar nonOrtho,
        const scalar share = 0.1, const scalar apart = 0.2
    )
    :
        roundPoints(mesh)
    {
        const meshSurfaceEngine mse(mesh);
        std::vector<crowdedPoints::pair> pairs = crowdedPoints::find(mse, share);
        nFound = label(pairs.size());
        if( pairs.empty() ) return;
        const wallPoints wall(mesh, octree);
        const labelList& at = mse.boundaryPoints();
        const edgeList& edges = mse.edges();
        const VRWGraph& edgesAt = mse.boundaryPointEdges();
        number_.assign(cells_.size(), -1);
        const auto neighbours = [&](const label b)
        {
            std::vector<label> its;
            forAllRow(edgesAt, b, i) its.push_back(edges[edgesAt(b, i)].otherVertex(at[b]));
            return its;
        };
        const auto ofAll = [&](const label b, const label pointI)       // is that point on every patch of b?
        {
            const label o = wall.number[pointI];
            if( o < 0 ) return false;
            forAllRow(wall.patches, b, i) if( !wall.patches.contains(o, wall.patches(b, i)) ) return false;
            return true;
        };
        for( label round = 0; round < 12 && !pairs.empty(); ++round )
        {
            label nNow = 0;
            for( const crowdedPoints::pair& it : pairs )
            {
                const label pa = at[it.a], pb = at[it.b];
                if( mag(pts_[pa] - pts_[pb]) >= share*it.size ) continue;       // (moved with one before)
                struct place { label p; point x; scalar room; };
                std::vector<place> places;
                for( const label b : {it.a, it.b} )
                {
                    const label p = at[b], other = p == pa ? pb : pa;
                    if( wall.patches.sizeOfRow(b) > 2 ) continue;
                    const std::vector<label> its = neighbours(b);
                    for( const label n : its )
                    {
                        if( n == other || !ofAll(b, n) || mag(pts_[n] - pts_[p]) < 2*apart*it.size ) continue;
                        for( const scalar k : {0.5, 0.35, 0.25} )
                        {
                            const point wanted = pts_[p] + k*(pts_[n] - pts_[p]);
                            point x;
                            if( !wall.nearest(p, wanted, x) || mag(x - wanted) > 0.5*mag(pts_[n] - pts_[p]) ) continue;
                            scalar room = mag(x - pts_[other]);
                            bool closer = false;
                            for( const label m : its )
                            {
                                const scalar d = mag(x - pts_[m]);
                                room = min(room, max(d, m == other ? scalar(0) : min(d, mag(pts_[p] - pts_[m]))));
                                closer = closer || (d < apart*it.size && d < 0.999*mag(pts_[p] - pts_[m]));
                            }
                            if( !closer && mag(x - pts_[other]) >= apart*it.size ) places.push_back(place{p, x, room});
                        }
                    }
                }
                std::stable_sort(places.begin(), places.end(), [](const place& x, const place& y) { return x.room > y.room; });
                for( const place& to : places )
                {
                    const std::vector<label> cs = cellsOf(std::vector<label>(1, to.p)), fs = facesOf(cs);
                    for( const label f : fs ) { number(own_[f]); if( f < nInternal_ ) number(nei_[f]); }
                    const point from = pts_[to.p];
                    const worst before = look(cs, fs);
                    pts_[to.p] = to.x;
                    const worst now = look(cs, fs);
                    if( now.invalid <= before.invalid && now.bad <= before.bad && now.skew <= max(float(skewness), before.skew)
                     && now.angle <= max(float(nonOrtho), before.angle) )
                    {
                        ++nNow;
                        break;
                    }
                    pts_[to.p] = from;
                    for( const label c : cs ) measureCell(c);
                }
            }
            nMoved += nNow;
            pairs = crowdedPoints::find(mse, share);
            if( !nNow ) break;
        }
        for( const crowdedPoints::pair& it : pairs ) left.emplace_back(at[it.a], at[it.b]);
        if( nMoved ) mesh_.clearAddressingData();
    }
};
} // End namespace Foam

#endif
