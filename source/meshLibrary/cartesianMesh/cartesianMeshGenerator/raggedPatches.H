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
    raggedPatches: patches with a border that no line of the mesh can follow

    A snapped mesh puts points and edges on the border between two patches,
    as if it were an edge of the body. Where a smooth wall was divided
    triangle by triangle (the thin edges of a blade, given a name of their
    own for finer cells there), the border runs to and fro along slivers
    narrower than any cell: 3 m of it round a blade with 0.8 m of edges. Every
    sliver got corners and edges of its own, the wall faces were squashed
    between them or stood off the wall in spikes, and the layers failed there.

    Such patches are meshed as one: the length of the border in the cells it
    runs through tells them. The cell sizes have been given out before that,
    by the names, and the faces get their names back when the mesh is done.
\*---------------------------------------------------------------------------*/

#ifndef raggedPatches_H
#define raggedPatches_H

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <set>
#include <vector>
#include "triSurf.H"
#include "triSurfModifier.H"
#include "VRWGraph.H"
#include "mathematicalConstants.H"

namespace Foam
{

namespace raggedPatches
{

//- Two patches of the input that touch: their border where the wall goes on smoothly, that at an edge of the body,
//- and the size of the cells the first runs through, added up
struct border
{
    label a = -1, b = -1;
    word nameA, nameB;
    scalar smooth = 0, sharp = 0, cells = 0;
    //- how much of the smooth part has another stretch of it beside it, closer than a cell and a half
    scalar beside = 0, besideCells = 0;
    bool joined = false;
    //- how often it runs through each cell. (A straight line comes to 1 at most, a staircase of triangles to 1.4)
    scalar ragged() const { return cells > VSMALL ? smooth/cells : 0; }
};

//- from: the patch of the input that each region was cut from (-1: leave it alone); empty: every region is a patch.
//- cellSizeAt: the grid cells at a point (0: not known). alike: whether two regions may be meshed as one wall.
//- before: patches that were joined by an earlier pass stay joined (pairs of names).
//- named: the region of every triangle as it was, if any were joined.
//- Returns the borders between patches of one kind
template<class CellSizeAt, class Alike>
std::vector<border> join
(
    triSurf& surface, labelList& from, const CellSizeAt& cellSizeAt, const Alike& alike,
    const std::set<std::pair<word, word>>& before, std::vector<label>& named,
    const scalar most = 1.5, const scalar sharpAngle = 45
)
{
    named.clear();
    std::vector<border> borders;
    const label nRegions = surface.patches().size();
    labelList of(from);
    if( of.empty() )
    {
        of.setSize(nRegions);
        forAll(of, r) of[r] = r;
    }
    if( of.size() != nRegions || nRegions < 2 ) return borders;

    const VRWGraph& edgeFacets = surface.edgeFacets();
    const edgeLongList& edges = surface.edges();
    const pointField& points = surface.points();
    const vectorField& normals = surface.facetNormals();
    const scalar least = Foam::cos(sharpAngle*constant::mathematical::pi/180);
    const auto sharp = [&](const label a, const label b)
    {
        return (normals[a] & normals[b]) < least*mag(normals[a])*mag(normals[b]);
    };
    typedef std::pair<label, label> two;
    std::map<two, label> which;
    std::vector<std::set<std::array<label, 4>>> cells;
    struct step { point at; scalar h, length; };
    std::vector<std::vector<step>> steps;           // the smooth part of every border, in steps of half a cell and less
    std::vector<two> smoothOver;                    // the regions on both sides of a smooth border
    forAll(edgeFacets, e)
    {
        if( edgeFacets.sizeOfRow(e) != 2 ) continue;
        const label t = edgeFacets(e, 0), u = edgeFacets(e, 1), ra = surface[t].region(), rb = surface[u].region();
        if( ra == rb || ra < 0 || rb < 0 || of[ra] < 0 || of[rb] < 0 || of[ra] == of[rb] || !alike(ra, rb) ) continue;
        const two key(Foam::min(of[ra], of[rb]), Foam::max(of[ra], of[rb]));
        const auto put = which.insert(std::make_pair(key, label(borders.size())));
        if( put.second )
        {
            borders.push_back(border());
            borders.back().a = key.first;
            borders.back().b = key.second;
            cells.push_back(std::set<std::array<label, 4>>());
            steps.push_back(std::vector<step>());
        }
        const label i = put.first->second;
        const point &a = points[edges[e].start()], &b = points[edges[e].end()];
        const scalar length = mag(b - a);
        if( sharp(t, u) ) { borders[i].sharp += length; continue; }
        borders[i].smooth += length;
        smoothOver.push_back(two(Foam::min(ra, rb), Foam::max(ra, rb)));
        // the cells it runs through, each counted once (boxes of their size, not the cells themselves)
        for( scalar s = 0; s < length; )
        {
            const point x = a + (s/length)*(b - a);
            const scalar h = cellSizeAt(x);
            if( h <= VSMALL ) break;
            const label level = label(std::lround(16*std::log2(h)));
            const std::array<label, 4> box{{level, label(std::floor(x.x()/h)), label(std::floor(x.y()/h)), label(std::floor(x.z()/h))}};
            if( cells[i].insert(box).second ) borders[i].cells += h;
            const scalar ds = Foam::min(0.5*h, length - s);
            steps[i].push_back(step{x + (0.5*ds/length)*(b - a), h, ds});
            s += 0.5*h;
        }
    }
    // Where a border turns back along itself: more of it round a point than a line has there
    const scalar reach = 1.5, line = 1.35;
    for( size_t i = 0; i < borders.size(); ++i )
    {
        const std::vector<step>& of = steps[i];
        scalar h = 0;
        for( const step& s : of ) h = Foam::max(h, s.h);
        if( h <= VSMALL ) continue;
        typedef std::array<label, 3> box;
        const auto boxOf = [&](const point& x)
        {
            return box{{label(std::floor(x.x()/(reach*h))), label(std::floor(x.y()/(reach*h))), label(std::floor(x.z()/(reach*h)))}};
        };
        std::map<box, std::vector<label>> in;
        for( size_t k = 0; k < of.size(); ++k ) in[boxOf(of[k].at)].push_back(label(k));
        for( const step& s : of )
        {
            const box b = boxOf(s.at);
            scalar sum = 0;
            for( label x = -1; x <= 1; ++x ) for( label y = -1; y <= 1; ++y ) for( label z = -1; z <= 1; ++z )
            {
                const auto found = in.find(box{{b[0] + x, b[1] + y, b[2] + z}});
                if( found == in.end() ) continue;
                for( const label k : found->second )
                    if( magSqr(of[k].at - s.at) < sqr(reach*s.h) ) sum += of[k].length;
            }
            if( sum > line*2*reach*s.h ) { borders[i].beside += s.length; borders[i].besideCells += s.length/s.h; }
        }
    }

    std::vector<label> group(nRegions);             // by patch of the input
    for( label p = 0; p < nRegions; ++p ) group[p] = p;
    const auto root = [](std::vector<label>& up, label x)
    {
        while( up[x] != x ) x = up[x] = up[up[x]];
        return x;
    };
    const auto nameOf = [&](const label p) -> word
    {
        // (the regions of a patch are named <patch>_<number>)
        word name;
        forAll(of, r) if( of[r] == p ) { name = surface.patches()[r].name(); break; }
        if( from.empty() ) return name;
        const auto at = name.rfind('_');
        return at == std::string::npos ? name : word(name.substr(0, at));
    };
    bool any = false;
    for( border& b : borders )
    {
        b.nameA = nameOf(b.a);
        b.nameB = nameOf(b.b);
        b.joined = before.count(std::make_pair(b.nameA, b.nameB))
            || ((b.ragged() > most || (b.beside > 0.05*b.smooth && b.besideCells > 20)) && b.sharp < b.smooth);
        if( !b.joined ) continue;
        any = true;
        const label i = root(group, b.a), j = root(group, b.b);
        if( i != j ) group[Foam::max(i, j)] = Foam::min(i, j);
    }
    if( !any ) return borders;

    // the regions of a group that meet over a smooth border are one, under the name of the largest
    std::sort(smoothOver.begin(), smoothOver.end());
    smoothOver.erase(std::unique(smoothOver.begin(), smoothOver.end()), smoothOver.end());
    std::vector<label> now(nRegions);
    for( label r = 0; r < nRegions; ++r ) now[r] = r;
    for( const two& s : smoothOver )
    {
        if( root(group, of[s.first]) != root(group, of[s.second]) ) continue;
        const label i = root(now, s.first), j = root(now, s.second);
        if( i != j ) now[Foam::max(i, j)] = Foam::min(i, j);
    }
    std::vector<scalar> area(nRegions, 0), patchArea(nRegions, 0);
    forAll(surface, t)
    {
        const label r = surface[t].region();
        if( r < 0 ) continue;
        const labelledTri& tri = surface[t];
        const scalar a = 0.5*mag((points[tri[1]] - points[tri[0]]) ^ (points[tri[2]] - points[tri[0]]));
        area[r] += a;
        if( of[r] >= 0 ) patchArea[of[r]] += a;
    }
    std::vector<label> largest(nRegions, -1), main(nRegions, -1);
    for( label r = 0; r < nRegions; ++r )
    {
        label& l = largest[root(now, r)];
        if( l < 0 || area[r] > area[l] ) l = r;
        label& p = main[root(group, r)];
        if( p < 0 || patchArea[r] > patchArea[p] ) p = r;
    }
    named.resize(surface.size());
    LongList<labelledTri>& facets = triSurfModifier(surface).facetsAccess();
    forAll(facets, t)
    {
        const label r = named[t] = facets[t].region();
        if( r >= 0 ) facets[t].region() = largest[root(now, r)];
    }
    from = of;
    forAll(from, r) if( from[r] >= 0 ) from[r] = main[root(group, of[r])];
    return borders;
}

} // End namespace raggedPatches

} // End namespace Foam

#endif
