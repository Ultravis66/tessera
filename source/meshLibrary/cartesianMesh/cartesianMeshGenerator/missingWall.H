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
// The wall check the other way round. wallCheck measures how far the wall of the mesh stands from the input
// surface: an edge that the mesh cuts off passes it, since the blunt end that is left lies on or near the
// surface with every point. (The duct of the JBC hull, 0.2 to 0.6 mm thick at its edge in cells of 1 mm:
// 8 % of the edge more than a quarter of a cell from any wall face, in 39 places; none of them was counted.)
//
// The walls of the input are sampled every half cell, their sharp edges on the edge itself, and the nearest
// boundary face of the mesh is looked for within three cells. A sample farther from it than "most" cells, on the
// side of the flow, is wall that is not in the mesh. One on the other side lies in the solid (an edge buried in
// another body, beyond a boundary of the domain, in a gap that the mesh closes) and says nothing.
//
// On a part thinner than its cells, half as much is wall missing where finer cells can still bring it back
// (strips: which triangles, and whether that is so). Where they are as fine as they may be, or the layers many of
// the finer cells thick, the whole distance counts, as elsewhere. Samples lie along every edge of its triangles there, sharp or not: the
// rim of that duct is round, a quarter of a cell wide, and samples every half cell stepped over its outermost line,
// the part that was cut off, nearly all the way round.
//
// A hole through a part thinner than its cells is wall that is missing too, though every sample in it has the wall round it
// within a cell: a sample with the flow there and on the straight way through the part, and wall of the mesh on all sides
// of it. (A plate of 8 mm in cells of 10.8 mm was a sieve, 39 % of it gone, and passed every check.)
//
// All of it runs on every thread; the result is in the order of the samples, whatever the number of threads.
#ifndef missingWall_H
#define missingWall_H

#include "partsAround.H"
#include "polyMeshGen.H"
#include "meshOctree.H"
#include "triSurf.H"
#include "threadBudget.H"
#include "cutCellMesher.H"
#include "narrowGaps.H"
#include "mathematicalConstants.H"
#include <algorithm>
#include <cmath>
#include <functional>
#include <map>
#include <unordered_map>
#include <vector>
#ifdef USE_OMP
#include <omp.h>
#endif

namespace Foam
{
struct missingWall
{
    label samples = 0, missing = 0;
    label holes = 0;                                // of the samples that are missing, those in a hole
    scalar cells = 0, depth = 0;                    // the farthest sample, in cells and in metres
    point at = point(0, 0, 0);
    label region = -1;                              // the surface region it lies in
    std::vector<cutCellMesher::layerRetreat> places;    // one for each stretch of about a cell and a half
    std::vector<label> placeRegion;                 // the surface region of each
    std::vector<char> placeInHole;                  // and whether a hole through a thin part is there

    //- For each region of the surface that is asked for: how many of its samples have a boundary face of the mesh
    //- lying on them (seen), one of the region's own patch (own), and how many have no boundary face within three
    //- cells and yet the flow on a side of them (gone: a plate that vanished, a slab thinner than its cells). What is
    //- none of these is not in the domain: the part of a body beyond a boundary, the foot of a block on the floor.
    //- (Compared by area, those were losses.)
    struct naming
    {
        std::vector<label> patchOf;                 // the mesh patch of each region, -1: not asked for
        std::vector<label> seen, own, gone;
        //- The places of the last, one for each stretch of a cell and a half: the size of the cells there, and
        //- of cells that fit three times between this wall and the one across from it (or half the size)
        struct gonePlace { point at; scalar h, fits; };
        std::vector<gonePlace> places;
        //- Ask it too of a patch with hardly a sample seen or gone. (A pocket behind an opening narrower than the cells:
        //- no face in it, and as the lid is within three cells of it, none of it was gone. It passed as not in the domain.)
        bool hidden = false;
    };

    //- The other question (shapeCheck.H): which wall of the input has no face of the mesh near it although the flow is
    //- open in front of it, on whichever side of the mesh it lies. (Wall behind a gap that the mesh closed looks like
    //- wall in the solid from the mesh; the surface knows better.) With this nothing else is looked for.
    struct inOpenFlow
    {
        struct sample { point x; scalar h, off; label tri; bool beyond; };  // beyond: no face within three cells
        std::function<scalar(const label, const point&)> sizeAsked;     // the size of a cell on a region, at a point
        std::vector<char> ofDomain;                 // regions of a type that only the boundary of a domain has (an inlet)
        std::vector<sample> found;
        label apart = 0;                            // those in a pocket that no open way leads to from the mesh
    };

    //- Which points lie in the flow: in the same pieces of the surface as the cells of the mesh do. Asked of cells here and
    //- there, as there can be several domains. (A thin one on a wall may have its middle in the body, or in another one where
    //- two overlap: large ones without a wall, and never one answer alone among many.)
    struct flowPieces
    {
        std::map<std::vector<label>, label> sets;
        label nAsked, least;
        std::vector<point> at;
        std::vector<std::vector<label>> of;         // by point

        flowPieces(const polyMeshGen& mesh, const triSurf& surf, const std::vector<point>& points, const label nt)
        {
            const cellListPMG& cells = mesh.cells();
            const faceListPMG& faces = mesh.faces();
            const pointFieldPMG& pts = mesh.points();
            const label nInternal = mesh.nInternalFaces(), some = min(label(64), label(cells.size()));
            for( label k = 0; k < some; ++k )
            {
                const label from = label(k*(double(cells.size())/some)), to = max(from + 1, label((k + 1)*(double(cells.size())/some)));
                // the largest of a number of them that have no wall, or the largest if all have one
                point middle(point::zero);
                scalar largest = -1;
                for( label pass = 0; pass < 2 && largest < 0; ++pass )
                    for( label c = from; c < min(to, from + 256); ++c )
                    {
                        const cell& own = cells[c];
                        bool inside = own.size() > 0;
                        vector sum(vector::zero);
                        label n = 0;
                        forAll(own, j)
                        {
                            inside = inside && (pass || own[j] < nInternal);
                            forAll(faces[own[j]], i) { sum += pts[faces[own[j]][i]]; ++n; }
                        }
                        if( !inside || !n ) continue;
                        const point x = sum/scalar(n);
                        scalar volume = 0;
                        forAll(own, j)
                        {
                            const face& g = faces[own[j]];
                            for( label i = 1; i + 1 < g.size(); ++i )
                                volume += mag((pts[g[0]] - x) & ((pts[g[i]] - x) ^ (pts[g[i + 1]] - x)));
                        }
                        if( volume > largest ) { largest = volume; middle = x; }
                    }
                if( largest >= 0 ) at.push_back(middle);
            }
            nAsked = label(at.size());
            least = nAsked > 32 ? 3 : 1;
            at.insert(at.end(), points.begin(), points.end());
            const partsAround within(surf, at, nt);
            for( label k = 0; k < nAsked; ++k ) ++sets[within(k)];
            for( label k = nAsked; k < label(at.size()); ++k ) of.push_back(within(k));
        }
        bool in(const label n) const
        {
            const auto f = sets.find(of[n]);
            return f != sets.end() && f->second >= least;
        }
    };

    //- walls: the regions of the surface that are walls of the mesh. most: the distance allowed, in cells.
    //- keep: which points count (a window's core). strips: on(triangle), refinesWell(triangle, cell size)
    template<class Keep, class Strips>
    missingWall
    (
        const polyMeshGen& mesh, const meshOctree& octree, const boolList& walls,
        const scalar most, const Keep& keep, const Strips& strips, naming* names = nullptr, inOpenFlow* open_ = nullptr
    )
    {
        const triSurf& surf = octree.surface();
        const pointField& sp = surf.points();
        const VRWGraph& edgeFacets = surf.edgeFacets();
        const auto& edges = surf.edges();
        const auto& normals = surf.facetNormals();
        const int nt = threadBudget::requested();
        const point origin = octree.rootBox().min();

        struct sample { point x; scalar h; label tri; bool edge; };
        // (a wall that lies in a part since a gap was sealed is none)
        const narrowGaps::sealing& sealed = narrowGaps::sealedIn(surf);
        const auto wall = [&](const label t) { const label r = surf[t].region(); return r >= 0 && r < walls.size() && walls[r] && !sealed.buried(t); };
        const auto sizeAt = [&](const point& x, const label t)
        {
            const label leaf = octree.findLeafContainingVertex(x);
            return leaf < 0 ? scalar(0) : open_ ? open_->sizeAsked(surf[t].region(), x) : octree.returnLeaf(leaf).size(octree.rootBox());
        };
        // The size as a whole number (the grid's cells halve), and the bin of a point in bins of g
        const scalar root = octree.rootBox().max().x() - origin.x();
        const auto levelOf = [&](const scalar h) { return label(std::floor(std::log2(max(root/h, scalar(1))) + 0.5)); };
        const auto key = [](const label k, const long a, const long b, const long c) -> unsigned long long
        {
            unsigned long long v = static_cast<unsigned long long>(k) + 1;
            for( const long x : {a, b, c} )
            {
                v = (v ^ static_cast<unsigned long long>(x + (1L << 40)))*0x9E3779B97F4A7C15ULL;
                v ^= v >> 29;
            }
            return v;
        };
        const auto binOf = [&](const point& x, const scalar g, long* b)
        {
            for( direction d = 0; d < 3; ++d ) b[d] = long(std::floor((x[d] - origin[d])/g));
        };
        const auto place = [&](const sample& s)
        {
            // (each region its own where they are asked about: the four sides of a slab thinner than a cell share
            // their half cells with its front, and had no sample left)
            const label k = levelOf(s.h) + (strips.on(s.tri) ? 2 : 0) + (names || open_ ? 128*(surf[s.tri].region() + 1) : 0);
            long b[3];
            binOf(s.x, 0.5*root/scalar(1L << (k%128)), b);
            return key(k, b[0], b[1], b[2]);
        };
        const auto wallAlong = [&](const point& x, const vector& way, const scalar from) -> scalar
        {
            // the nearest crossing of the surface from x along way, as a share of its length: past "from", or GREAT
            // (a cube: that is what the search takes the box for)
            const scalar half = 0.501*mag(way);
            const vector side(half, half, half);
            DynList<label> here;
            octree.findTrianglesInBox(boundBox(x + 0.5*way - side, x + 0.5*way + side), here);
            scalar nearest = GREAT;
            forAll(here, k)
            {
                const labelledTri& t = surf[here[k]];
                const vector ab = sp[t[1]] - sp[t[0]], ac = sp[t[2]] - sp[t[0]], p = way ^ ac;
                const scalar det = ab & p;
                if( mag(det) <= 1e-12*mag(ab)*mag(ac)*mag(way) ) continue;
                const vector o = x - sp[t[0]], q = o ^ ab;
                const scalar u = (o & p)/det, v = (way & q)/det, at = (ac & q)/det;
                if( u >= 0 && v >= 0 && u + v <= 1 && at <= 1 && at > from ) nearest = min(nearest, at);
            }
            return nearest;
        };
        // (does another region lie on this one here?)
        const auto inContact = [&](const sample& s)
        {
            const scalar eps = 0.01*s.h;
            const vector side(eps, eps, eps), &n = normals[s.tri];
            DynList<label> here;
            octree.findTrianglesInBox(boundBox(s.x - side, s.x + side), here);
            forAll(here, k)
                if( surf[here[k]].region() != surf[s.tri].region()
                 && mag(normals[here[k]] & n) > 0.99*mag(normals[here[k]])*mag(n) ) return true;
            return false;
        };
        // (the distance to look for first)
        const auto allowed = [&](const sample& s) { return (strips.on(s.tri) ? 0.5*most : most)*s.h; };
        std::vector<sample> all;
        {
            // in blocks, put together in their order: first the sharp edges, then the triangles
            const label nE = edges.size(), nT = surf.size(), block = 2048;
            const label nEdgeBlocks = (nE + block - 1)/block, nBlocks = nEdgeBlocks + (nT + block - 1)/block;
            std::vector<std::vector<sample>> parts(nBlocks);
            const auto add = [&](const point& x, const scalar h, const label t, std::vector<sample>& out)
            {
                if( keep(x) ) out.push_back(sample{x, h, t, false});
            };
            // (a surface finer than the cells: one sample in each half cell, the first)
            const auto thinOut = [&](std::vector<sample>& list)
            {
                std::vector<std::pair<unsigned long long, label>> seen(list.size());
                for( size_t i = 0; i < list.size(); ++i ) seen[i] = std::make_pair(place(list[i]), label(i));
                std::sort(seen.begin(), seen.end());
                std::vector<label> first;
                for( size_t i = 0; i < seen.size(); ++i )
                    if( !i || seen[i].first != seen[i - 1].first ) first.push_back(seen[i].second);
                std::sort(first.begin(), first.end());
                for( size_t i = 0; i < first.size(); ++i ) list[i] = list[first[i]];
                list.resize(first.size());
            };
            // A triangle halved across its longest side until that is four cells: visit(piece, h, true). One much
            // larger is only divided to "pieces" half cells, for another thread to go on: visit(.., false)
            struct corner3 { point a, b, c; label tri; };
            const scalar outside = 0.002*mag(octree.rootBox().max() - origin);
            const auto divide = [&](const corner3& whole, const scalar pieces, std::vector<corner3>& todo, const auto& visit)
            {
                const auto longest = [](const corner3& q) { return max(magSqr(q.b - q.a), max(magSqr(q.c - q.b), magSqr(q.a - q.c))); };
                bool big = false;
                todo.assign(1, whole);
                while( !todo.empty() )
                {
                    const corner3 q = todo.back();
                    todo.pop_back();
                    const point x = (q.a + q.b + q.c)/3.0;
                    const scalar h = sizeAt(x, q.tri), l2 = longest(q);
                    const scalar small = h > 0 ? 0.5*h : outside;
                    if( l2 <= sqr(8*small) )
                    {
                        if( h > 0 ) visit(q, h, true);
                        continue;
                    }
                    if( pieces > 0 && l2 > sqr(pieces*small) ) big = true;
                    else if( big ) { visit(q, h, false); continue; }
                    if( magSqr(q.b - q.a) == l2 )
                    {
                        const point m = 0.5*(q.a + q.b);
                        todo.push_back(corner3{q.a, m, q.c, q.tri}); todo.push_back(corner3{m, q.b, q.c, q.tri});
                    }
                    else if( magSqr(q.c - q.b) == l2 )
                    {
                        const point m = 0.5*(q.b + q.c);
                        todo.push_back(corner3{q.a, q.b, m, q.tri}); todo.push_back(corner3{q.a, m, q.c, q.tri});
                    }
                    else
                    {
                        const point m = 0.5*(q.c + q.a);
                        todo.push_back(corner3{q.a, q.b, m, q.tri}); todo.push_back(corner3{m, q.b, q.c, q.tri});
                    }
                }
            };
            // The samples of a piece: the points of one lattice of half a cell, the same for every triangle, that lie
            // in its shadow along the axis nearest its normal. (Long triangles far thinner than a cell, an extruded
            // airfoil, have a sample only here and there: divided to half a cell each took 200 times as many.)
            const auto sampleIn = [&](const corner3& q, const scalar h, std::vector<sample>& out)
            {
                const vector n = (q.b - q.a) ^ (q.c - q.a);
                const direction w = mag(n.x()) >= mag(n.y()) && mag(n.x()) >= mag(n.z()) ? 0 : mag(n.y()) >= mag(n.z()) ? 1 : 2;
                if( mag(n[w]) < VSMALL ) return;
                const direction u = (w + 1)%3, v = (w + 2)%3;
                const scalar g = 0.5*h;
                const auto from = [&](const direction d) { return long(std::ceil((min(q.a[d], min(q.b[d], q.c[d])) - origin[d])/g - 0.5)); };
                const auto to = [&](const direction d) { return long(std::floor((max(q.a[d], max(q.b[d], q.c[d])) - origin[d])/g - 0.5)); };
                const auto part = [&](const point& a, const point& b, const scalar pu, const scalar pv)
                {
                    return ((a[u] - pu)*(b[v] - pv) - (a[v] - pv)*(b[u] - pu))/n[w];
                };
                const long u1 = to(u), v0 = from(v), v1 = to(v);
                for( long i = from(u); i <= u1; ++i )
                    for( long j = v0; j <= v1; ++j )
                    {
                        const scalar pu = origin[u] + (i + 0.5)*g, pv = origin[v] + (j + 0.5)*g;
                        const scalar a = part(q.b, q.c, pu, pv), b = part(q.c, q.a, pu, pv), c = 1 - a - b;
                        if( a < 0 || b < 0 || c < 0 ) continue;
                        const point x = a*q.a + b*q.b + c*q.c;
                        const scalar here = sizeAt(x, q.tri);
                        if( here > 0 ) add(x, here, q.tri, out);
                    }
            };
            std::vector<std::vector<corner3>> large(nBlocks);
            # ifdef USE_OMP
            # pragma omp parallel num_threads(nt)
            # endif
            {
                std::vector<corner3> todo;
                # ifdef USE_OMP
                # pragma omp for schedule(dynamic, 1)
                # endif
                for( label n = 0; n < nBlocks; ++n )
                {
                    if( n < nEdgeBlocks )
                    {
                        for( label e = n*block; e < min(nE, (n + 1)*block); ++e )
                        {
                            if( edgeFacets.sizeOfRow(e) != 2 ) continue;
                            const label t = edgeFacets(e, 0), u = edgeFacets(e, 1);
                            if( !wall(t) || !wall(u) ) continue;
                            const scalar m = mag(normals[t])*mag(normals[u]);
                            const label on = strips.on(t) ? t : strips.on(u) ? u : -1;
                            if( on < 0 && (m < VSMALL || (normals[t] & normals[u]) > 0.64*m) ) continue;
                            const point& a = sp[edges[e].start()];
                            const point& b = sp[edges[e].end()];
                            const scalar len = mag(b - a);
                            for( scalar at = 0; at <= len; )
                            {
                                const point x = len > VSMALL ? point(a + (at/len)*(b - a)) : a;
                                const scalar h = sizeAt(x, on < 0 ? t : on);
                                if( h > 0 && keep(x) ) parts[n].push_back(sample{x, h, on < 0 ? t : on, true});
                                at += h > 0 ? 0.5*h : max(0.01*len, VSMALL);
                            }
                        }
                        thinOut(parts[n]);
                        continue;
                    }
                    for( label t = (n - nEdgeBlocks)*block; t < min(nT, (n - nEdgeBlocks + 1)*block); ++t )
                    {
                        if( !wall(t) ) continue;
                        divide(corner3{sp[surf[t][0]], sp[surf[t][1]], sp[surf[t][2]], t}, 64, todo,
                               [&](const corner3& q, const scalar h, const bool done)
                        {
                            if( done ) sampleIn(q, h, parts[n]);
                            else large[n].push_back(q);
                        });
                    }
                    thinOut(parts[n]);
                }
            }
            // (the pieces of the large ones after the rest)
            std::vector<corner3> pieces;
            for( auto& p : large ) { pieces.insert(pieces.end(), p.begin(), p.end()); std::vector<corner3>().swap(p); }
            const label few = 16, nMore = (label(pieces.size()) + few - 1)/few, nParts = nBlocks + nMore;
            parts.resize(nParts);
            # ifdef USE_OMP
            # pragma omp parallel num_threads(nt)
            # endif
            {
                std::vector<corner3> todo;
                # ifdef USE_OMP
                # pragma omp for schedule(dynamic, 1)
                # endif
                for( label n = 0; n < nMore; ++n )
                {
                    for( label i = n*few; i < min(label(pieces.size()), (n + 1)*few); ++i )
                        divide(pieces[i], 0, todo, [&](const corner3& q, const scalar h, const bool)
                        {
                            sampleIn(q, h, parts[nBlocks + n]);
                        });
                    thinOut(parts[nBlocks + n]);
                }
            }
            std::vector<label> from(nParts + 1, 0);
            for( label n = 0; n < nParts; ++n ) from[n + 1] = from[n] + label(parts[n].size());
            std::vector<sample> some(from[nParts]);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nt) schedule(dynamic, 16)
            # endif
            for( label n = 0; n < nParts; ++n )
            {
                std::copy(parts[n].begin(), parts[n].end(), some.begin() + from[n]);
                std::vector<sample>().swap(parts[n]);
            }
            // (and once more over the borders of the blocks)
            const table once(label(some.size()), nt, [&](const label i, const auto& put) { put(place(some[i]), i); });
            std::vector<char> stays(some.size(), 0);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nt) schedule(dynamic, 8)
            # endif
            for( label b = 0; b < table::nBuckets; ++b )
                for( size_t i = 0; i < once.of[b].size(); ++i )
                    if( !i || once.of[b][i].first != once.of[b][i - 1].first ) stays[once.of[b][i].second] = 1;
            for( size_t i = 0; i < some.size(); ++i ) if( stays[i] ) all.push_back(some[i]);
        }
        samples = label(all.size());
        if( names )
        {
            for( auto* n : {&names->seen, &names->own, &names->gone} ) n->assign(names->patchOf.size(), 0);
            names->places.clear();
        }
        if( all.empty() ) return;
        const auto asked = [&](const label i) { return names && names->patchOf[surf[all[i].tri].region()] >= 0; };
        std::vector<label> patchAt(names ? mesh.boundaries().size() : 0);
        forAll(patchAt, p) patchAt[p] = mesh.boundaries()[p].patchStart();

        label least = 64, largest = 0;
        for( const sample& s : all ) { const label k = levelOf(s.h); least = min(least, k); largest = max(largest, k); }

        const pointFieldPMG& pts = mesh.points();
        const faceListPMG& faces = mesh.faces();
        const label first = mesh.nInternalFaces(), nBnd = faces.size() - first;
        // the boundary faces, of every patch, in bins of "wide" cells of each size, only the bins asked for
        const auto binned = [&](const table& wanted, const scalar wide)
        {
            return table(nBnd, nt, [&](const label i, const auto& put)
            {
                const face& g = faces[first + i];
                if( g.size() < 3 ) return;
                point lo = pts[g[0]], hi = lo;
                forAll(g, j) { lo = Foam::min(lo, pts[g[j]]); hi = Foam::max(hi, pts[g[j]]); }
                for( label k = least; k <= largest; ++k )
                {
                    long a[3], b[3];
                    const scalar w = wide*root/scalar(1L << k);
                    binOf(lo, w, a);
                    binOf(hi, w, b);
                    // (a face so many cells of that size wide is no wall beside such a sample)
                    if( scalar(b[0] - a[0] + 1)*scalar(b[1] - a[1] + 1)*scalar(b[2] - a[2] + 1) > 4096 ) continue;
                    for( long x = a[0]; x <= b[0]; ++x )
                        for( long y = a[1]; y <= b[1]; ++y )
                            for( long z = a[2]; z <= b[2]; ++z )
                            {
                                const unsigned long long v = key(k, x, y, z);
                                if( wanted.has(v) ) put(v, first + i);
                            }
                }
            });
        };

        // Does the line through x along n meet the face, from "from" to "to"? least: only one that lies as the surface does
        // there, by the square of the cosine between their normals
        const auto over = [&](const point& x, const vector& n, const scalar from, const scalar to, const scalar least, const label f)
        {
            const face& g = faces[f];
            const point& a = pts[g[0]];
            for( label j = 1; j + 1 < g.size(); ++j )
            {
                const vector ab = pts[g[j]] - a, ac = pts[g[j + 1]] - a, m = ab ^ ac;
                const scalar mn = m & n, mm = magSqr(m);
                if( sqr(mn) <= least*mm || mm <= VSMALL*VSMALL ) continue;
                const scalar s = ((a - x) & m)/mn;
                if( s < from || s > to ) continue;
                const vector ay = x + s*n - a;
                const scalar v = ((ab ^ ay) & m)/mm, u = ((ay ^ ac) & m)/mm;
                if( u >= -1e-3 && v >= -1e-3 && u + v <= 1 + 1e-3 ) return true;
            }
            return false;
        };

        // Nearly every sample has a face of the mesh in its own cell: those are done with that.
        std::vector<label> rest, bare;
        {
            const auto own = [&](const label i)
            {
                const label k = levelOf(all[i].h);
                long b[3];
                binOf(all[i].x, root/scalar(1L << k), b);
                return key(k, b[0], b[1], b[2]);
            };
            const table wanted(samples, nt, [&](const label i, const auto& put) { put(own(i), 0); }, true);
            const table bins = binned(wanted, 1);
            std::vector<char> open(samples, 0), uncovered(names || open_ ? 0 : samples, 0);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nt) schedule(dynamic, 256)
            # endif
            for( label i = 0; i < samples; ++i )
            {
                const point& x = all[i].x;
                const scalar near = sqr(allowed(all[i]));
                bool found = false;
                const auto r = bins.range(own(i));
                for( const auto* p = r.first; p != r.second && !found; ++p )
                {
                    const face& g = faces[p->second];
                    for( label j = 1; j + 1 < g.size() && !found; ++j )
                        found = magSqr(x - nearestOn(x, pts[g[0]], pts[g[j]], pts[g[j + 1]])) <= near;
                }
                open[i] = !found;
                const scalar l = mag(normals[all[i].tri]);
                if( !found || names || open_ || all[i].edge || l < VSMALL || sealed.cap(all[i].tri) ) continue;
                bool covered = false;
                for( const auto* p = r.first; p != r.second && !covered; ++p )
                    covered = over(x, normals[all[i].tri]/l, -all[i].h, all[i].h, 0.09, p->second);
                uncovered[i] = !covered;
            }
            for( label i = 0; i < samples; ++i ) if( open[i] ) rest.push_back(i);
            for( size_t i = 0; i < uncovered.size(); ++i ) if( uncovered[i] ) bare.push_back(label(i));
            if( names )
            {
                // (1: a face lies on the sample, parallel to the surface and straight above or below it. 2: one of
                // its own patch)
                std::vector<char> on(samples, 0);
                # ifdef USE_OMP
                # pragma omp parallel for num_threads(nt) schedule(dynamic, 256)
                # endif
                for( label i = 0; i < samples; ++i )
                {
                    if( !asked(i) ) continue;
                    const point& x = all[i].x;
                    const scalar h = all[i].h;
                    const vector n = normals[all[i].tri]/max(mag(normals[all[i].tri]), VSMALL);
                    const label mine = names->patchOf[surf[all[i].tri].region()];
                    const auto r = bins.range(own(i));
                    for( const auto* p = r.first; p != r.second && on[i] < 2; ++p )
                    {
                        const face& g = faces[p->second];
                        for( label j = 1; j + 1 < g.size(); ++j )
                        {
                            const vector m = (pts[g[j]] - pts[g[0]]) ^ (pts[g[j + 1]] - pts[g[0]]);
                            if( mag(m & n) < 0.5*mag(m) ) continue;
                            const vector d = x - nearestOn(x, pts[g[0]], pts[g[j]], pts[g[j + 1]]);
                            const scalar l = mag(d);
                            if( l > 0.6*h || (l > 0.01*h && mag(d & n) < 0.7*l) ) continue;
                            const auto next = std::upper_bound(patchAt.begin(), patchAt.end(), p->second);
                            on[i] = label(next - patchAt.begin()) - 1 == mine ? 2 : 1;
                            break;
                        }
                    }
                    // (a face of the region that lies on this one there, at the rim of a foot on the floor)
                    if( on[i] == 1 && inContact(all[i]) ) on[i] = 0;
                }
                for( label i = 0; i < samples; ++i )
                    if( on[i] )
                    {
                        const label r = surf[all[i].tri].region();
                        ++names->seen[r];
                        if( on[i] == 2 ) ++names->own[r];
                    }
            }
        }

        // The others: the nearest face within three cells
        std::vector<scalar> off(samples, 0);
        std::vector<char> alone(names ? samples : 0, 0);
        if( !rest.empty() )
        {
            const auto around = [&](const label i, const auto& visit)
            {
                const label k = levelOf(all[i].h);
                long b[3];
                binOf(all[i].x, 3*root/scalar(1L << k), b);
                for( long x = b[0] - 1; x <= b[0] + 1; ++x )
                    for( long y = b[1] - 1; y <= b[1] + 1; ++y )
                        for( long z = b[2] - 1; z <= b[2] + 1; ++z ) visit(key(k, x, y, z));
            };
            const table wanted(label(rest.size()), nt, [&](const label i, const auto& put)
            {
                around(rest[i], [&](const unsigned long long v) { put(v, 0); });
            }, true);
            const table bins = binned(wanted, 3);
            # ifdef USE_OMP
            # pragma omp parallel num_threads(nt)
            # endif
            {
                std::vector<label> tried;
                # ifdef USE_OMP
                # pragma omp for schedule(dynamic, 64)
                # endif
                for( label n = 0; n < label(rest.size()); ++n )
                {
                    const label i = rest[n];
                    const point& x = all[i].x;
                    const scalar near = sqr(allowed(all[i]));
                    scalar best = sqr(3*all[i].h);
                    vector side(vector::zero);
                    point q = x;
                    tried.clear();
                    around(i, [&](const unsigned long long v)
                    {
                        const auto r = bins.range(v);
                        for( const auto* p = r.first; p != r.second; ++p ) tried.push_back(p->second);
                    });
                    // (a face can lie in several bins: each once, in their order)
                    std::sort(tried.begin(), tried.end());
                    tried.erase(std::unique(tried.begin(), tried.end()), tried.end());
                    for( const label f : tried )
                    {
                        const face& g = faces[f];
                        for( label j = 1; j + 1 < g.size(); ++j )
                        {
                            const point& a = pts[g[0]];
                            const vector m = (pts[g[j]] - a) ^ (pts[g[j + 1]] - a);
                            const scalar area = mag(m);
                            if( area < VSMALL ) continue;
                            const point y = nearestOn(x, a, pts[g[j]], pts[g[j + 1]]);
                            const scalar d2 = magSqr(x - y);
                            // (faces that share the nearest point: their normals together)
                            if( d2 < best*(1 - 1e-9) ) { best = d2; side = m/area; q = y; }
                            else if( d2 <= best*(1 + 1e-9) ) side += m/area;
                        }
                        if( best <= near ) break;
                    }
                    // (nothing within three cells, or near enough, or not on the side of the flow: a boundary
                    // face looks out of it)
                    if( names && side == vector::zero && asked(i) ) alone[i] = 1;
                    if( open_ && best > near ) { off[i] = std::sqrt(best); continue; }
                    if( best <= near || side == vector::zero ) continue;
                    const scalar d = std::sqrt(best);
                    if( ((x - q) & side) < -0.3*d*mag(side) ) off[i] = d;
                }
            }
            if( open_ )
            {
                keepThoseInOpenFlow(mesh, surf, all, rest, off, most, nt, wallAlong, [&](const label i, std::vector<label>& near)
                {
                    near.clear();
                    around(i, [&](const unsigned long long v)
                    {
                        const auto r = bins.range(v);
                        for( const auto* p = r.first; p != r.second; ++p ) near.push_back(p->second);
                    });
                    std::sort(near.begin(), near.end());
                    near.erase(std::unique(near.begin(), near.end()), near.end());
                }, octree, *open_);
            }
        }
        if( open_ ) return;

        // Those with none over them in their own cell, on a part thinner than a cell and a half: holes?
        std::vector<char> inHole(samples, 0);
        if( !bare.empty() )
        {
            const auto unit = [&](const label i) { return normals[all[i].tri]/mag(normals[all[i].tri]); };
            // (how thick the part is there, on the side away from the flow)
            narrowGaps::sides sd;
            narrowGaps::fluidSides(surf, sd);
            std::vector<scalar> thick(bare.size(), GREAT);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nt) schedule(dynamic, 64)
            # endif
            for( label n = 0; n < label(bare.size()); ++n )
            {
                const sample& s = all[bare[n]];
                const vector way = (-1.5*s.h*sd.fluid[s.tri])*unit(bare[n]);
                if( sd.fluid[s.tri] ) thick[n] = 1.5*s.h*wallAlong(s.x, way, 0.003);
            }
            label nThin = 0;
            for( size_t n = 0; n < bare.size(); ++n )
                if( thick[n] <= 1.5*all[bare[n]].h ) { bare[nThin] = bare[n]; thick[nThin++] = thick[n]; }
            bare.resize(nThin);
            const auto around = [&](const label i, const auto& visit)
            {
                const label k = levelOf(all[i].h);
                long b[3];
                binOf(all[i].x, 3*root/scalar(1L << k), b);
                for( long x = b[0] - 1; x <= b[0] + 1; ++x )
                    for( long y = b[1] - 1; y <= b[1] + 1; ++y )
                        for( long z = b[2] - 1; z <= b[2] + 1; ++z ) visit(key(k, x, y, z));
            };
            const table wanted(nThin, nt, [&](const label n, const auto& put)
            {
                around(bare[n], [&](const unsigned long long v) { put(v, 0); });
            }, true);
            const table bins = binned(wanted, 3);
            # ifdef USE_OMP
            # pragma omp parallel num_threads(nt)
            # endif
            {
                std::vector<label> tried;
                # ifdef USE_OMP
                # pragma omp for schedule(dynamic, 16)
                # endif
                for( label k = 0; k < nThin; ++k )
                {
                    const label i = bare[k];
                    const point& x = all[i].x;
                    const scalar h = all[i].h;
                    const vector n = unit(i);
                    tried.clear();
                    around(i, [&](const unsigned long long v)
                    {
                        const auto r = bins.range(v);
                        for( const auto* p = r.first; p != r.second; ++p ) tried.push_back(p->second);
                    });
                    std::sort(tried.begin(), tried.end());
                    tried.erase(std::unique(tried.begin(), tried.end()), tried.end());
                    const auto covered = [&](const point& y)
                    {
                        for( const label f : tried ) if( over(y, n, -h, h, 0.09, f) ) return true;
                        return false;
                    };
                    // the way through the part, from half a cell before it to half a cell behind it, meets no wall at all
                    // (a dent in it does have a bottom)
                    const vector in = -scalar(sd.fluid[all[i].tri])*n;
                    bool through = true;
                    for( size_t j = 0; j < tried.size() && through; ++j ) through = !over(x, in, -0.5*h, thick[k] + 0.5*h, 1e-8, tried[j]);
                    if( !through ) continue;
                    // the flow is there: the nearest face looks away from it
                    scalar best = GREAT;
                    vector side(vector::zero);
                    point q = x;
                    for( const label f : tried )
                    {
                        const face& g = faces[f];
                        for( label j = 1; j + 1 < g.size(); ++j )
                        {
                            const point& a = pts[g[0]];
                            const vector m = (pts[g[j]] - a) ^ (pts[g[j + 1]] - a);
                            const scalar area = mag(m);
                            if( area < VSMALL ) continue;
                            const point y = nearestOn(x, a, pts[g[j]], pts[g[j + 1]]);
                            const scalar d2 = magSqr(x - y);
                            if( d2 < best*(1 - 1e-9) ) { best = d2; side = m/area; q = y; }
                            else if( d2 <= best*(1 + 1e-9) ) side += m/area;
                        }
                    }
                    const scalar d = std::sqrt(best);
                    if( side == vector::zero || ((x - q) & side) >= -0.3*d*mag(side) ) continue;
                    // the wall in eight directions, a cell and a half away: no more than two of them running are without
                    const direction w = mag(n.x()) <= mag(n.y()) && mag(n.x()) <= mag(n.z()) ? 0 : mag(n.y()) <= mag(n.z()) ? 1 : 2;
                    vector e(vector::zero);
                    e[w] = 1;
                    e -= (e & n)*n;
                    e /= mag(e);
                    const vector t = n ^ e;
                    label run = 0, longest = 0;
                    bool on[8];
                    for( label j = 0; j < 8; ++j )
                    {
                        const scalar angle = j*constant::mathematical::pi/4;
                        on[j] = covered(x + (1.5*h)*(std::cos(angle)*e + std::sin(angle)*t));
                    }
                    for( label j = 0; j < 16; ++j ) { run = on[j%8] ? 0 : run + 1; longest = max(longest, run); }
                    if( longest > 2 ) continue;
                    // the part goes on for a cell and a half on every side: a chip out of its edge is no hole. (The sharp
                    // edge of a propeller's blade, cut back by a cell here and there. A crack two cells deep is one.)
                    bool atEdge = false;
                    for( label r = 1; r <= 3 && !atEdge; ++r )
                        for( label j = 0; j < 16 && !atEdge; ++j )
                        {
                            const scalar angle = j*constant::mathematical::pi/8;
                            const point y = x + (0.5*r*h)*(std::cos(angle)*e + std::sin(angle)*t);
                            atEdge = wallAlong(y - (1.5*h)*n, (3*h)*n, 0) > 1;
                        }
                    if( atEdge ) continue;
                    inHole[i] = 1;
                    off[i] = d;
                }
            }
        }

        // (a mesh put together from windows: in the cells it was made with there, not those of the octree at hand.
        // See wallCheck)
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nt) schedule(dynamic, 64)
        # endif
        for( label n = 0; n < label(rest.size()); ++n )
        {
            const label i = rest[n];
            if( off[i] <= 0 ) continue;
            for( const cutCellMesher::layerRetreat& s : cutCellMesher::wallCheckSizes() )
                if( s.h > all[i].h && magSqr(all[i].x - s.at) < sqr(4*s.h) ) all[i].h = s.h;
            if( off[i] <= most*all[i].h
             && (off[i] <= allowed(all[i]) || !strips.refinesWell(all[i].tri, all[i].h)) ) off[i] = 0;
        }

        // Of those with nothing within three cells the ones that have the flow on a side: there a point lies in the
        // same pieces of the surface as the largest cell of the mesh. (Not by the marks of the octree: round a slab
        // thinner than its cells no box is inside, and an airfoil's box lost 95 % of its volume and all four of its
        // outer boundaries that way.)
        if( names && names->hidden )
        {
            const label nPatches = mesh.boundaries().size(), nRegions = label(names->patchOf.size());
            // (several regions can make one patch; one that has no patch in the mesh stands for itself)
            const auto patchFor = [&](const label r) { return names->patchOf[r] == nPatches ? nPatches + r : names->patchOf[r]; };
            std::vector<label> known(nPatches + nRegions, 0), having(nPatches + nRegions, 0);
            for( label r = 0; r < nRegions; ++r ) if( names->patchOf[r] >= 0 ) known[patchFor(r)] += names->seen[r];
            for( size_t i = 0; i < alone.size(); ++i )
            {
                if( !asked(label(i)) ) continue;
                const label p = patchFor(surf[all[i].tri].region());
                ++having[p];
                if( alone[i] ) ++known[p];
            }
            // (also those with a face of another patch near them)
            for( size_t i = 0; i < alone.size(); ++i )
            {
                if( !asked(label(i)) ) continue;
                const label p = patchFor(surf[all[i].tri].region());
                if( 10*known[p] < having[p] ) alone[i] = 1;
            }
        }
        std::vector<label> lone;
        for( size_t i = 0; i < alone.size(); ++i ) if( alone[i] && mag(normals[all[i].tri]) > VSMALL ) lone.push_back(label(i));
        std::fill(alone.begin(), alone.end(), 0);
        if( !lone.empty() && mesh.cells().size() )
        {
            const vectorField& centres = mesh.addressingData().cellCentres();
            const scalarField& volumes = mesh.addressingData().cellVolumes();
            label largest = 0;
            forAll(volumes, c) if( volumes[c] > volumes[largest] ) largest = c;
            std::vector<point> at(2*lone.size() + 1, centres[largest]);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nt) schedule(dynamic, 256)
            # endif
            for( label n = 0; n < label(lone.size()); ++n )
            {
                const sample& s = all[lone[n]];
                for( label k = 0; k < 2; ++k )
                {
                    // (a quarter of a cell off, or half way to the next wall)
                    const vector way = ((k ? -0.5 : 0.5)*s.h/mag(normals[s.tri]))*normals[s.tri];
                    at[2*n + k + 1] = s.x + 0.5*min(scalar(1), wallAlong(s.x, way, 0.003))*way;
                }
            }
            const partsAround within(surf, at, nt);
            const std::vector<label> flow = within(0);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nt) schedule(dynamic, 256)
            # endif
            for( label n = 0; n < label(lone.size()); ++n )
                if( within(2*n + 1) == flow || within(2*n + 2) == flow ) alone[lone[n]] = 1;
            for( const label i : lone ) if( alone[i] ) ++names->gone[surf[all[i].tri].region()];
        }
        if( names )
        {
            std::unordered_map<unsigned long long, label> placed;
            for( size_t i = 0; i < alone.size(); ++i )
            {
                if( !alone[i] ) continue;
                const sample& s = all[i];
                const label k = levelOf(s.h);
                long b[3];
                binOf(s.x, 1.5*root/scalar(1L << k), b);
                const vector m = (3*s.h/max(mag(normals[s.tri]), VSMALL))*normals[s.tri];
                const scalar across = min(wallAlong(s.x, m, 0.003), wallAlong(s.x, -m, 0.003));
                const scalar fits = max(min(0.5, across), 1.0/64)*s.h;
                const auto it = placed.insert(std::make_pair(key(k, b[0], b[1], b[2]), label(names->places.size())));
                if( it.second ) names->places.push_back(naming::gonePlace{s.x, s.h, fits});
                else names->places[it.first->second].fits = min(names->places[it.first->second].fits, fits);
            }
        }

        // Where another part lies on the wall, or less than a quarter of a cell from it, there is no flow for a cell to be
        // in, and no wall is missing. (A bolt pressed into its hole.) A quarter of a cell off the wall into the flow, the
        // point lies in a part then. Asked of the largest cell of the mesh too, which tells what lies round the flow.
        narrowGaps::sides sd;
        for( size_t i = 0; i < inHole.size(); ++i ) if( inHole[i] ) rest.push_back(label(i));
        for( const label i : rest ) if( off[i] > 0 ) { narrowGaps::fluidSides(surf, sd); break; }
        std::vector<label> doubted;
        for( const label i : rest ) if( off[i] > 0 && sd.fluid[all[i].tri] && mag(normals[all[i].tri]) > VSMALL ) doubted.push_back(i);
        if( !doubted.empty() )
        {
            const vectorField& centres = mesh.addressingData().cellCentres();
            const scalarField& volumes = mesh.addressingData().cellVolumes();
            label largest = 0;
            forAll(volumes, c) if( volumes[c] > volumes[largest] ) largest = c;
            std::vector<point> at(1, centres[largest]);
            for( const label i : doubted )
                at.push_back(all[i].x + (0.25*all[i].h*sd.fluid[all[i].tri]/mag(normals[all[i].tri]))*normals[all[i].tri]);
            const partsAround within(surf, at, nt);
            const std::vector<label> flow = within(0);
            for( size_t n = 0; n < doubted.size(); ++n ) if( within(label(n) + 1) != flow ) off[doubted[n]] = 0;
        }

        // A hole is as wide as a cell or as long as one: three samples in it within a cell of each other, or one half a cell
        // from the wall round it. (The foot of a bracket on a car's exhaust pipe, a notch of a quarter of a cell: one sample,
        // the same through five stages of repair.) What stands off by less than half a cell is no damage elsewhere either.
        {
            const auto level = [&](const label i) { return levelOf(all[i].h); };
            std::unordered_map<unsigned long long, std::vector<label>> there;
            std::vector<label> found;
            for( label i = 0; i < samples; ++i )
                if( inHole[i] && off[i] > 0 )
                {
                    found.push_back(i);
                    long b[3];
                    binOf(all[i].x, 1.1*root/scalar(1L << level(i)), b);
                    there[key(level(i), b[0], b[1], b[2])].push_back(i);
                }
            std::vector<label> tiny;
            for( const label i : found )
            {
                if( off[i] >= 0.5*all[i].h ) continue;
                const scalar g = 1.1*root/scalar(1L << level(i));
                long b[3];
                binOf(all[i].x, g, b);
                label n = 0;
                for( long x = b[0] - 1; x <= b[0] + 1 && n < 3; ++x )
                    for( long y = b[1] - 1; y <= b[1] + 1 && n < 3; ++y )
                        for( long z = b[2] - 1; z <= b[2] + 1 && n < 3; ++z )
                        {
                            const auto it = there.find(key(level(i), x, y, z));
                            if( it == there.end() ) continue;
                            for( const label j : it->second ) n += magSqr(all[j].x - all[i].x) < sqr(g);
                        }
                if( n < 3 ) tiny.push_back(i);
            }
            for( const label i : tiny ) { inHole[i] = 0; off[i] = 0; }
        }

        std::unordered_map<unsigned long long, std::vector<label>> placed;
        for( label i = 0; i < samples; ++i )
        {
            if( off[i] <= 0 ) continue;
            ++missing;
            holes += inHole[i];
            const sample& s = all[i];
            if( off[i] > cells*s.h ) { cells = off[i]/s.h; depth = off[i]; at = s.x; region = surf[s.tri].region(); }
            const label k = levelOf(s.h);
            const scalar g = 1.5*root/scalar(1L << k);
            long b[3];
            binOf(s.x, g, b);
            bool near = false;
            for( long x = b[0] - 1; x <= b[0] + 1 && !near; ++x )
                for( long y = b[1] - 1; y <= b[1] + 1 && !near; ++y )
                    for( long z = b[2] - 1; z <= b[2] + 1 && !near; ++z )
                    {
                        const auto it = placed.find(key(k, x, y, z));
                        if( it == placed.end() ) continue;
                        for( const label p : it->second )
                            if( magSqr(places[p].at - s.x) < sqr(g) )
                            {
                                places[p].depth = max(places[p].depth, off[i]);
                                if( inHole[i] ) placeInHole[p] = 1;
                                near = true;
                                break;
                            }
                    }
            if( near ) continue;
            cutCellMesher::layerRetreat place{s.x, off[i], scalar(0)};
            place.h = s.h;
            place.lost = true;
            placed[key(k, b[0], b[1], b[2])].push_back(label(places.size()));
            places.push_back(place);
            placeRegion.push_back(surf[s.tri].region());
            placeInHole.push_back(inHole[i]);
        }
    }

private:

    //- Of the samples far from every face of the mesh those with open flow before them: no other wall within a cell
    //- straight ahead, in the same pieces of the surface as the cells of the mesh, and with an open way to the mesh,
    //- straight or past others of them. (A pocket that the mesher leaves out lies in the same pieces.)
    template<class Sample, class Along, class Near>
    static void keepThoseInOpenFlow
    (
        const polyMeshGen& mesh, const triSurf& surf, std::vector<Sample>& all, const std::vector<label>& rest,
        const std::vector<scalar>& off, const scalar most, const int nt, const Along& wallAlong, const Near& facesNear,
        const meshOctree& octree, inOpenFlow& out
    )
    {
        const auto& normals = surf.facetNormals();
        const pointFieldPMG& pts = mesh.points();
        const faceListPMG& faces = mesh.faces();
        const narrowGaps::sealing& sealed = narrowGaps::sealedIn(surf);
        std::vector<label> far;
        std::vector<char> beyond;
        for( const label i : rest )
        {
            if( off[i] <= 0 || sealed.cap(all[i].tri) || mag(normals[all[i].tri]) < VSMALL ) continue;
            const bool none = off[i] >= 2.999*all[i].h;
            if( off[i] > most*all[i].h ) { far.push_back(i); beyond.push_back(none); }
        }
        if( far.empty() || !mesh.cells().size() ) return;
        narrowGaps::sides sd;
        narrowGaps::fluidSides(surf, sd);

        // One cell of flow ahead. (On an edge along the normal of one of the walls that meet there, from a point just off it:
        // all there is of the floor of a slot narrower than a cell are samples on its edges, and only upwards is it open.)
        std::vector<point> ahead(far.size());
        std::vector<char> good(far.size(), 0);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nt) schedule(dynamic, 64)
        # endif
        for( label n = 0; n < label(far.size()); ++n )
        {
            const Sample& s = all[far[n]];
            if( !sd.fluid[s.tri] ) continue;        // (a piece that is not closed)
            DynList<vector> ways;
            ways.append((sd.fluid[s.tri]/mag(normals[s.tri]))*normals[s.tri]);
            vector out(ways[0]);
            if( s.edge )
            {
                const scalar eps = 0.01*s.h;
                const vector side(eps, eps, eps);
                DynList<label> here;
                octree.findTrianglesInBox(boundBox(s.x - side, s.x + side), here);
                forAll(here, k)
                {
                    const label t = here[k];
                    if( sd.piece[t] != sd.piece[s.tri] || !sd.fluid[t] || mag(normals[t]) < VSMALL ) continue;
                    const vector way = (sd.fluid[t]/mag(normals[t]))*normals[t];
                    bool had = false;
                    forAll(ways, j) if( (ways[j] & way) > 0.99 ) had = true;
                    if( had ) continue;
                    ways.append(way);
                    out += way;
                }
                if( mag(out) < 0.05 ) continue;
                out /= mag(out);
            }
            const point from = s.edge ? point(s.x + 0.02*s.h*out) : s.x;
            // (in a slit narrower than that step it would be on the far side of the other wall)
            if( s.edge && wallAlong(s.x, 0.02*s.h*out, 1e-4) <= 1 ) continue;
            bool clear = false;
            forAll(ways, j) clear = clear || wallAlong(from, s.h*ways[j], s.edge ? 0 : 0.003) > 1;
            if( !clear ) continue;
            ahead[n] = from + 0.5*s.h*(s.edge ? out : ways[0]);
            // (nor is there room in a slit that opens at the edge: the way goes along between its walls)
            bool room = true;
            if( s.edge )
                for( label k = 0; k < 6 && room; ++k )
                {
                    vector way(vector::zero);
                    way[k/2] = k % 2 ? 0.1*s.h : -0.1*s.h;
                    room = wallAlong(ahead[n], way, -0.5) > 1;
                }
            good[n] = room;
        }
        {
            size_t n = 0;
            for( size_t i = 0; i < far.size(); ++i ) if( good[i] ) { far[n] = far[i]; beyond[n] = beyond[i]; ahead[n++] = ahead[i]; }
            far.resize(n);
            ahead.resize(n);
        }
        if( far.empty() ) return;

        const flowPieces flow(mesh, surf, ahead, nt);
        // (Is the whole domain missing? The mesher takes the largest closed piece with flow in it for the domain, and that can
        // be a body beside it: a cone next to the box round a building was meshed inside, and none of the box was there.)
        const bool elsewhere = [&]()
        {
            if( sd.enclosing < 0 || out.ofDomain.empty() ) return false;
            for( const auto& f : flow.sets )
                for( const label t : f.first ) if( sd.piece[t] == sd.enclosing ) return false;
            forAll(surf, t) if( sd.piece[t] == sd.enclosing && surf[t].region() >= 0 && out.ofDomain[surf[t].region()] ) return true;
            return false;
        }();
        std::vector<char> seen(far.size(), 0);
        # ifdef USE_OMP
        # pragma omp parallel num_threads(nt)
        # endif
        {
            std::vector<label> tried;
            struct foot { scalar d2; point x; bool behind; };
            std::vector<foot> feet;
            # ifdef USE_OMP
            # pragma omp for schedule(dynamic, 16)
            # endif
            for( label n = 0; n < label(far.size()); ++n )
            {
                good[n] = flow.in(n);
                if( elsewhere && sd.piece[all[far[n]].tri] == sd.enclosing ) good[n] = seen[n] = 1;
                if( !good[n] || seen[n] ) continue;
                // is a face of the mesh in sight?
                facesNear(far[n], tried);
                feet.clear();
                for( const label q : tried )
                {
                    const face& g = faces[q];
                    scalar best = GREAT;
                    point at(ahead[n]);
                    for( label j = 1; j + 1 < g.size(); ++j )
                    {
                        const point y = nearestOn(ahead[n], pts[g[0]], pts[g[j]], pts[g[j + 1]]);
                        if( magSqr(y - ahead[n]) < best ) { best = magSqr(y - ahead[n]); at = y; }
                    }
                    if( best < GREAT ) feet.push_back(foot{best, at, ((ahead[n] - at) & g.normal(pts)) > 0});
                }
                std::stable_sort(feet.begin(), feet.end(),
                    [](const foot& a, const foot& b) { return a.d2 < b.d2; });
                // (The way ends short of the face: it may lie on a wall. Seen from its back it must not: a pocket behind a
                // sealed gap sees the mesh on the other side of the seal. A face across a gap left open lies on nothing.)
                for( size_t j = 0; j < feet.size() && j < 48 && !seen[n]; ++j )
                {
                    const vector way = feet[j].x - ahead[n];
                    const scalar far_ = std::sqrt(feet[j].d2), on = 0.05*all[far[n]].h;
                    seen[n] = feet[j].d2 < VSMALL
                        || (wallAlong(ahead[n], 0.98*way, 0) > 1 && (!feet[j].behind || wallAlong(ahead[n], ((far_ + on)/far_)*way, 0) > 1));
                }
            }
        }
        // on from those to the ones beside them
        const scalar root = octree.rootBox().max().x() - octree.rootBox().min().x();
        const auto level = [&](const label n) { return label(std::floor(std::log2(max(root/all[far[n]].h, scalar(1))) + 0.5)); };
        const auto key = [](const label k, const long a, const long b, const long c) -> unsigned long long
        {
            unsigned long long v = static_cast<unsigned long long>(k) + 1;
            for( const long x : {a, b, c} )
            {
                v = (v ^ static_cast<unsigned long long>(x + (1L << 40)))*0x9E3779B97F4A7C15ULL;
                v ^= v >> 29;
            }
            return v;
        };
        std::map<label, scalar> sizes;              // by level: how far one is looked for
        for( label n = 0; n < label(far.size()); ++n ) if( good[n] ) sizes[level(n)] = 2.5*root/scalar(1L << level(n));
        std::unordered_map<unsigned long long, std::vector<label>> there;
        const auto each = [&](const label n, const scalar g, const auto& visit)
        {
            const point& x = ahead[n];
            const long a = long(std::floor(x.x()/g)), b = long(std::floor(x.y()/g)), c = long(std::floor(x.z()/g));
            for( long i = a - 1; i <= a + 1; ++i ) for( long j = b - 1; j <= b + 1; ++j ) for( long k = c - 1; k <= c + 1; ++k )
                visit(i, j, k);
        };
        for( label n = 0; n < label(far.size()); ++n )
        {
            if( !good[n] || seen[n] ) continue;
            const scalar g = sizes[level(n)];
            const point& x = ahead[n];
            there[key(level(n), long(std::floor(x.x()/g)), long(std::floor(x.y()/g)), long(std::floor(x.z()/g)))].push_back(n);
        }
        std::vector<label> todo;
        for( label n = 0; n < label(far.size()); ++n ) if( good[n] && seen[n] ) todo.push_back(n);
        while( !there.empty() && !todo.empty() )
        {
            const label n = todo.back();
            todo.pop_back();
            for( const auto& size : sizes )
                each(n, size.second, [&](const long i, const long j, const long k)
                {
                    const auto it = there.find(key(size.first, i, j, k));
                    if( it == there.end() ) return;
                    std::vector<label>& list = it->second;
                    size_t left = 0;
                    for( const label m : list )
                    {
                        const vector way = ahead[m] - ahead[n];
                        if( magSqr(way) < sqr(size.second) && (magSqr(way) < VSMALL || wallAlong(ahead[n], way, 0) > 1) )
                            { seen[m] = 1; todo.push_back(m); }
                        else list[left++] = m;
                    }
                    list.resize(left);
                    if( list.empty() ) there.erase(it);
                });
        }
        for( label n = 0; n < label(far.size()); ++n )
        {
            if( !good[n] ) continue;
            if( !seen[n] ) { ++out.apart; continue; }
            const Sample& s = all[far[n]];
            out.found.push_back(inOpenFlow::sample{s.x, s.h, off[far[n]], s.tri, bool(beyond[n])});
        }
    }

    //- numbers under keys, each key's together and in rising order: put together by all threads, the same for any
    //- number of them
    struct table
    {
        typedef std::pair<unsigned long long, label> entry;
        static const label nBuckets = 1024;
        std::vector<std::vector<entry>> of;

        static label bucket(const unsigned long long v) { return label(v >> 54); }

        //- give(i, put) calls put(key, number) for each i of n. once: the same entry only once
        template<class Give>
        table(const label n, const int nt, const Give& give, const bool once = false) : of(nBuckets)
        {
            std::vector<std::vector<std::vector<entry>>> mine(nt, std::vector<std::vector<entry>>(nBuckets));
            # ifdef USE_OMP
            # pragma omp parallel num_threads(nt)
            # endif
            {
                # ifdef USE_OMP
                auto& to = mine[omp_get_thread_num()];
                # pragma omp for schedule(dynamic, 1024)
                # else
                auto& to = mine[0];
                # endif
                for( label i = 0; i < n; ++i )
                    give(i, [&](const unsigned long long v, const label x) { to[bucket(v)].push_back(entry(v, x)); });
                # ifdef USE_OMP
                # pragma omp for schedule(dynamic, 8)
                # endif
                for( label b = 0; b < nBuckets; ++b )
                {
                    size_t total = 0;
                    for( const auto& m : mine ) total += m[b].size();
                    of[b].reserve(total);
                    for( auto& m : mine )
                    {
                        of[b].insert(of[b].end(), m[b].begin(), m[b].end());
                        std::vector<entry>().swap(m[b]);
                    }
                    std::sort(of[b].begin(), of[b].end());
                    if( once ) of[b].erase(std::unique(of[b].begin(), of[b].end()), of[b].end());
                }
            }
        }

        std::pair<const entry*, const entry*> range(const unsigned long long v) const
        {
            const auto& list = of[bucket(v)];
            const entry* end = list.data() + list.size();
            const entry* a = std::lower_bound(list.data(), end, v,
                [](const entry& e, const unsigned long long k) { return e.first < k; });
            const entry* b = a;
            while( b != end && b->first == v ) ++b;
            return std::make_pair(a, b);
        }
        bool has(const unsigned long long v) const { const auto r = range(v); return r.first != r.second; }
    };

public:

    static point nearestOn(const point& p, const point& a, const point& b, const point& c)
    {
        const vector ab = b - a, ac = c - a, ap = p - a;
        const scalar d1 = ab & ap, d2 = ac & ap;
        if( d1 <= 0 && d2 <= 0 ) return a;
        const vector bp = p - b;
        const scalar d3 = ab & bp, d4 = ac & bp;
        if( d3 >= 0 && d4 <= d3 ) return b;
        const scalar vc = d1*d4 - d3*d2;
        if( vc <= 0 && d1 >= 0 && d3 <= 0 ) return a + (d1/max(d1 - d3, VSMALL))*ab;
        const vector cp = p - c;
        const scalar d5 = ab & cp, d6 = ac & cp;
        if( d6 >= 0 && d5 <= d6 ) return c;
        const scalar vb = d5*d2 - d1*d6;
        if( vb <= 0 && d2 >= 0 && d6 <= 0 ) return a + (d2/max(d2 - d6, VSMALL))*ac;
        const scalar va = d3*d6 - d5*d4;
        if( va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0 )
            return b + ((d4 - d3)/max((d4 - d3) + (d5 - d6), VSMALL))*(c - b);
        const scalar den = 1/max(va + vb + vc, VSMALL);
        return a + ab*(vb*den) + ac*(vc*den);
    }
};
} // End namespace Foam

#endif
