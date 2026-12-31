// Copyright (C) 2026 Mitchell Stolk
// SPDX-License-Identifier: GPL-3.0-or-later
// Two neighbouring points of a wall in one place, or all but in one.
#ifndef crowdedPoints_H
#define crowdedPoints_H

#include "meshSurfaceEngine.H"
#include "meshSurfacePartitioner.H"
#include <algorithm>
#include <vector>

namespace Foam
{
namespace crowdedPoints
{
//- an edge of the walls far shorter than those beside it: its two points (boundary points), its length and theirs
struct pair { label a, b; scalar length, size; };

//- the edges of the walls shorter than share of the middle one of the edges beside them, in the order of their numbers
inline std::vector<pair> find(const meshSurfaceEngine& mse, const scalar share)
{
    const edgeList& edges = mse.edges();
    const VRWGraph& edgesAt = mse.boundaryPointEdges();
    const labelList& bp = mse.bp();
    const pointFieldPMG& points = mse.points();
    std::vector<scalar> length(edges.size());
    # ifdef USE_OMP
    # pragma omp parallel for schedule(static)
    # endif
    forAll(edges, e) length[e] = mag(points[edges[e][0]] - points[edges[e][1]]);
    const auto beside = [&](const label e, const label b)
    {
        std::vector<scalar> of;
        forAllRow(edgesAt, b, i) if( edgesAt(b, i) != e ) of.push_back(length[edgesAt(b, i)]);
        if( of.empty() ) return scalar(0);
        std::nth_element(of.begin(), of.begin() + of.size()/2, of.end());
        return of[of.size()/2];
    };
    std::vector<pair> found;
    # ifdef USE_OMP
    # pragma omp parallel
    # endif
    {
        std::vector<pair> mine;
        # ifdef USE_OMP
        # pragma omp for schedule(static) nowait
        # endif
        forAll(edges, e)
        {
            const label a = bp[edges[e][0]], b = bp[edges[e][1]];
            // (a point has four edges, seldom more than six: the median only where the edge is short beside one of them)
            scalar longest = 0;
            forAllRow(edgesAt, a, i) longest = max(longest, length[edgesAt(a, i)]);
            forAllRow(edgesAt, b, i) longest = max(longest, length[edgesAt(b, i)]);
            if( length[e] >= share*longest ) continue;
            const scalar size = max(beside(e, a), beside(e, b));
            if( length[e] < share*size ) mine.push_back(pair{a, b, length[e], size});
        }
        # ifdef USE_OMP
        # pragma omp critical(crowdedPointsFind)
        # endif
        found.insert(found.end(), mine.begin(), mine.end());
    }
    std::sort(found.begin(), found.end(), [](const pair& x, const pair& y) { return x.a != y.a ? x.a < y.a : x.b < y.b; });
    return found;
}
}
}

#endif
