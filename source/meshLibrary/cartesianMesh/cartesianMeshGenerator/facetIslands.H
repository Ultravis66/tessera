/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
-------------------------------------------------------------------------------
License
    This file is part of Tessera.

    Tessera is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version.

    Tessera is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with Tessera.  If not, see <http://www.gnu.org/licenses/>.
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
    facetIslands: pieces of a wall that no cell fits on

    A snapped mesh gives every piece of the surface between the marked edges
    faces, edges and corners of its own. Where a round edge is drawn with
    coarse triangles (the leading edge of a blade), many of them meet at more
    than the angle that marks an edge, and a few triangles at a time are cut
    off from the wall round them: a propeller of 12 patches came to 1184
    pieces. The points of one cell then go to several corners, and the wall
    faces are squashed between them before there is any layer.

    A piece narrower than the cells on it becomes part of the piece of the
    same patch it has most of its border with, over edges that are not really
    sharp. Two pieces that meet mostly at sharp edges stay two, unless one is
    a sliver, which no wall face can lie on whatever its edges are: that one
    goes to the neighbour it has most of its border with, and the sharp edge
    on its other side is left.
\*---------------------------------------------------------------------------*/

#ifndef facetIslands_H
#define facetIslands_H

#include <algorithm>
#include <map>
#include <set>
#include <vector>
#include "triSurf.H"
#include "triSurfModifier.H"
#include "VRWGraph.H"
#include "mathematicalConstants.H"

namespace Foam
{

namespace facetIslands
{

//- from: a number for each region, the same for those that may be joined (-1: leave it alone); cellSizeAt: the grid cells at a point (0: not known).
//- narrow: how wide a piece has to be, in cells. Edges of more than sharpAngle degrees stay, but not round a piece
//- narrower than sliver cells. Returns the pieces joined
template<class CellSizeAt>
label join
(
    triSurf& surface, const labelList& from, const CellSizeAt& cellSizeAt,
    const scalar narrow = 0.75, const scalar sharpAngle = 60, const scalar sliver = 0.1
)
{
    const label nRegions = surface.patches().size();
    if( from.size() != nRegions ) return 0;
    label nKinds = 0;
    forAll(from, r) nKinds = max(nKinds, from[r] + 1);
    std::vector<label> pieces(nKinds, 0);
    forAll(from, r) if( from[r] >= 0 ) ++pieces[from[r]];
    const auto cut = [&](const label r) { return from[r] >= 0 && pieces[from[r]] > 1; };
    bool any = false;
    forAll(from, r) any = any || cut(r);
    if( !any ) return 0;

    struct piece { scalar area = 0, border = 0, sizes = 0; };
    struct side { scalar blunt = 0, sharp = 0; };
    std::vector<piece> all(nRegions);
    std::vector<std::map<label, side>> beside(nRegions);
    const VRWGraph& edgeFacets = surface.edgeFacets();
    const edgeLongList& edges = surface.edges();
    const pointField& points = surface.points();
    const vectorField& normals = surface.facetNormals();
    forAll(edgeFacets, e)
    {
        const scalar length = edges[e].mag(points);
        if( edgeFacets.sizeOfRow(e) != 2 )
        {
            forAllRow(edgeFacets, e, i) all[surface[edgeFacets(e, i)].region()].border += length;
            continue;
        }
        const label a = edgeFacets(e, 0), b = edgeFacets(e, 1), ra = surface[a].region(), rb = surface[b].region();
        if( ra == rb ) continue;
        all[ra].border += length;
        all[rb].border += length;
        if( from[ra] != from[rb] || !cut(ra) ) continue;
        const bool sharp = (normals[a] & normals[b])
            < Foam::cos(sharpAngle*constant::mathematical::pi/180)*mag(normals[a])*mag(normals[b]);
        for( const auto& ab : {std::make_pair(ra, rb), std::make_pair(rb, ra)} )
        {
            side& s = beside[ab.first][ab.second];
            (sharp ? s.sharp : s.blunt) += length;
        }
    }
    forAll(surface, t)
    {
        const labelledTri& tri = surface[t];
        const label r = tri.region();
        if( !cut(r) ) continue;
        const point &a = points[tri[0]], &b = points[tri[1]], &c = points[tri[2]];
        const scalar area = 0.5*mag((b - a)^(c - a));
        all[r].area += area;
        all[r].sizes += area*cellSizeAt((a + b + c)/3);
    }

    // The smallest first; a piece that has grown is looked at again.
    const auto narrower = [&](const label r, const scalar cells)
    {
        const piece& p = all[r];
        return cut(r) && p.border > VSMALL && (p.area < VSMALL || 2*p.area/p.border < cells*p.sizes/p.area);
    };
    const auto tooNarrow = [&](const label r) { return narrower(r, narrow); };
    std::set<std::pair<scalar, label>> todo;
    for( label r = 0; r < nRegions; ++r ) if( tooNarrow(r) ) todo.insert(std::make_pair(all[r].area, r));
    std::vector<label> now(nRegions);
    for( label r = 0; r < nRegions; ++r ) now[r] = r;
    label nJoined = 0;
    while( !todo.empty() )
    {
        const label r = todo.begin()->second;
        todo.erase(todo.begin());
        label to = -1;
        scalar most = 0;
        for( const auto& b : beside[r] )
            // (a short stretch of a sharp edge along a sliver does not make it a wall. A thin trailing edge is sharp all along)
            if( b.second.blunt > most && b.second.sharp < 0.5*b.second.blunt ) { most = b.second.blunt; to = b.first; }
        if( to < 0 && narrower(r, sliver) )
            for( const auto& b : beside[r] )
                if( b.second.blunt + b.second.sharp > most ) { most = b.second.blunt + b.second.sharp; to = b.first; }
        if( to < 0 ) continue;
        todo.erase(std::make_pair(all[to].area, to));
        const side between = beside[r][to];
        all[to].border += all[r].border - 2*(between.blunt + between.sharp);
        all[to].area += all[r].area;
        all[to].sizes += all[r].sizes;
        for( const auto& b : beside[r] )
        {
            beside[b.first].erase(r);
            if( b.first == to ) continue;
            for( const auto& ab : {std::make_pair(to, b.first), std::make_pair(b.first, to)} )
            {
                side& s = beside[ab.first][ab.second];
                s.blunt += b.second.blunt;
                s.sharp += b.second.sharp;
            }
        }
        beside[r].clear();
        now[r] = to;
        ++nJoined;
        if( tooNarrow(to) ) todo.insert(std::make_pair(all[to].area, to));
    }
    if( !nJoined ) return 0;
    for( label r = 0; r < nRegions; ++r )
    {
        label to = r;
        while( now[to] != to ) to = now[to];
        now[r] = to;
    }
    LongList<labelledTri>& facets = triSurfModifier(surface).facetsAccess();
    forAll(facets, t) facets[t].region() = now[facets[t].region()];
    return nJoined;
}

} // End namespace facetIslands

} // End namespace Foam

#endif
