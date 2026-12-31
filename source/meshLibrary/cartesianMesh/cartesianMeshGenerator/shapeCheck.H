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
// Does the finished mesh have the shape of its input? Two things are looked for, on every patch, in units of the cells there:
// - a boundary face with its middle farther than "mostExtra" from the whole surface: a wall where the input has none;
// - a place of the surface farther than "most" from every boundary face, though a cell of flow fits in front of it: a wall of
//   the input that is not in the mesh (missingWall::inOpenFlow says how that is told from wall in the solid).
// The checks before it miss both where the mesh closes a gap: its faces run from one side to the other, each point on a
// surface, and the wall behind them looks buried. Between a body and an inlet, a symmetry plane or the outer boundary nothing
// else looks. (Of 233 random snapped shapes with a good verdict 14 had such a place, 10 of them without a word.) A cell is one
// of the size asked for on the patch or in a refinement zone, not one that the mesher made smaller there by itself.
//
// It changes nothing: the numbers go into the log and the summary (wallShape), and mesh_verdict.py makes REVIEW(shape) of them.
// Gaps that were sealed on purpose (narrowGaps) are closed in the surface at hand too, and are not found again.
#ifndef shapeCheck_H
#define shapeCheck_H

#include "missingWall.H"
#include "crossingParts.H"
#include <array>
#include <functional>
#include <numeric>
#include <string>

namespace Foam
{
struct shapeCheck
{
    //- How far a wall of the input may be from every face, in cells. Snapped edges and cut slivers stay within about half a
    //- cell; from one whole cell on a gap is closed or a part has lost its edge.
    static scalar most() { return 1; }
    //- And the middle of a face from the surface. A face across a closed gap is off by half its width at most, 0.8 for a gap
    //- of 1.6 cells. (Of 537 random shapes with cut cells that passed none had a face more than 0.6 off.)
    static scalar mostExtra() { return 0.8; }

    struct place
    {
        point at;                                   // the worst point: on the surface for a wall that is missing
        scalar cells, metres;
        bool missing;                               // wall of the input without a face; else a face without a wall
        label samples = 0, faces = 0;
        std::vector<label> regions;                 // of the surface, the one with most of it first
    };
    std::vector<place> places;                      // the worst first
    label samples = 0, missing = 0;                 // points of the surface looked at, and those without a wall
    label faces = 0, standing = 0;                  // boundary faces looked at, and those off the surface
    label apart = 0;                                // points in pockets that have no open way to the mesh
    label openPieces = 0;                           // pieces of the surface that are not closed: their walls are not looked for
    std::string why;                                // why nothing was measured

    //- sizeAsked: the size of a cell on a region of the surface, at a point (the names in crossingParts::leftOut follow after
    //- the regions, here and in nameOf). ofDomain: see missingWall::inOpenFlow
    shapeCheck
    (
        const polyMeshGen& mesh, const meshOctree& octree,
        const std::function<scalar(const label, const point&)>& sizeAsked, const std::vector<char>& ofDomain
    )
    {
        const triSurf& surf = octree.surface();
        const int nt = threadBudget::requested();
        {
            narrowGaps::sides sd;
            narrowGaps::fluidSides(surf, sd);
            openPieces = sd.nOpen;
            if( sd.enclosing < 0 ) { why = "the surface is not closed"; return; }
            // (what lies round the domain can be open while a body in it is closed: that would pass for the domain)
            const pointField& sp = surf.points();
            point lo(GREAT, GREAT, GREAT), hi(-lo), all0(lo), all1(hi);
            forAll(surf, t)
                forAll(surf[t], k)
                {
                    const point& x = sp[surf[t][k]];
                    all0 = Foam::min(all0, x); all1 = Foam::max(all1, x);
                    if( sd.piece[t] == sd.enclosing ) { lo = Foam::min(lo, x); hi = Foam::max(hi, x); }
                }
            if( sd.nOpen && mag(hi - lo) < 0.9*mag(all1 - all0) ) { why = "the surface round the domain is not closed"; return; }
        }
        const scalar root = octree.rootBox().max().x() - octree.rootBox().min().x();

        struct item { point x; scalar h, off; label region; bool missing, beyond; };
        std::vector<item> items;

        // ---- faces with their middle off the surface (the mean of the points: the centre by area flies off a folded face)
        const pointFieldPMG& pts = mesh.points();
        const faceListPMG& meshFaces = mesh.faces();
        const label first = mesh.nInternalFaces();
        faces = meshFaces.size() - first;
        const auto middle = [&](const label f)
        {
            point c(point::zero);
            forAll(meshFaces[f], k) c += pts[meshFaces[f][k]];
            return point(c/scalar(max(label(1), meshFaces[f].size())));
        };
        {
            const meshOctreeSearchTreeScope searchTree_(octree);
            std::vector<item> each(faces);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nt) schedule(dynamic, 256)
            # endif
            for( label i = 0; i < faces; ++i )
            {
                item& m = each[i];
                m.off = 0;
                if( meshFaces[first + i].size() < 3 ) continue;
                const point c = middle(first + i);
                point q; scalar d2; label t, r = -1;
                octree.findNearestSurfacePoint(q, d2, t, r, c, 10, true);
                if( r < 0 || !std::isfinite(d2) || d2 <= 0 ) continue;
                const scalar h = sizeAsked(r, q);
                if( h > 0 && d2 > sqr(mostExtra()*h) ) m = item{c, h, std::sqrt(d2), r, false, false};
            }
            for( const item& m : each ) if( m.off > 0 ) items.push_back(m);
            standing = label(items.size());
        }

        // ---- places of the surface without a face
        {
            struct { bool on(const label) const { return false; } bool refinesWell(const label, const scalar) const { return false; } } none;
            missingWall::inOpenFlow lost;
            lost.sizeAsked = sizeAsked;
            lost.ofDomain = ofDomain;
            const missingWall looked(mesh, octree, boolList(surf.patches().size(), true), most(), [](const point&) { return true; },
                                     none, nullptr, &lost);
            samples = looked.samples;
            missing = label(lost.found.size());
            apart = lost.apart;
            // (none within three cells: how far is it? Asked of the whole boundary, for some of them where there are many)
            std::vector<label> beyond;
            for( const auto& s : lost.found )
            {
                if( s.beyond ) beyond.push_back(label(items.size()));
                items.push_back(item{s.x, s.h, s.off, surf[s.tri].region(), true, s.beyond});
            }
            // (bodies that are not in the surface at hand any more, though they lie in the flow)
            const std::vector<crossingParts::triangle>& gone = crossingParts::leftOut().triangles;
            if( !gone.empty() )
            {
                std::vector<point> at;
                for( const crossingParts::triangle& t : gone ) at.push_back((t.a + t.b + t.c)/3.0);
                const missingWall::flowPieces flow(mesh, surf, at, nt);
                for( size_t i = 0; i < at.size(); ++i )
                {
                    if( !flow.in(label(i)) ) continue;
                    const label r = surf.patches().size() + gone[i].patch;
                    ++missing;
                    beyond.push_back(label(items.size()));
                    items.push_back(item{at[i], sizeAsked(r, at[i]), 0, r, true, true});
                }
            }
            if( !beyond.empty() )
            {
                const label step = 1 + label(beyond.size())/2000;
                std::vector<point> centre(faces);
                std::vector<scalar> reach(faces, 0);
                # ifdef USE_OMP
                # pragma omp parallel num_threads(nt)
                # endif
                {
                    # ifdef USE_OMP
                    # pragma omp for schedule(static)
                    # endif
                    for( label i = 0; i < faces; ++i )
                    {
                        centre[i] = middle(first + i);
                        forAll(meshFaces[first + i], k) reach[i] = max(reach[i], mag(pts[meshFaces[first + i][k]] - centre[i]));
                    }
                    # ifdef USE_OMP
                    # pragma omp for schedule(dynamic, 4)
                    # endif
                    for( label n = 0; n < label(beyond.size()); n += step )
                    {
                        item& m = items[beyond[n]];
                        scalar best = GREAT;
                        for( label i = 0; i < faces; ++i )
                        {
                            if( magSqr(m.x - centre[i]) >= sqr(best + reach[i]) ) continue;
                            const face& g = meshFaces[first + i];
                            for( label j = 1; j + 1 < g.size(); ++j )
                                best = min(best, mag(m.x - missingWall::nearestOn(m.x, pts[g[0]], pts[g[j]], pts[g[j + 1]])));
                        }
                        if( best < GREAT ) m.off = max(m.off, best);
                    }
                }
            }
            size_t n = 0;
            for( const item& m : items ) if( !m.missing || m.off > most()*m.h ) items[n++] = m;
            missing -= label(items.size() - n);
            items.resize(n);
        }
        if( items.empty() ) return;

        // ---- those within two cells of each other are one place
        const label n = label(items.size());
        std::vector<label> up(n);
        std::iota(up.begin(), up.end(), 0);
        const auto top = [&](label i) { while( up[i] != i ) i = up[i] = up[up[i]]; return i; };
        std::map<label, std::map<std::array<long, 3>, label>> bins;     // by the size of the cells: one item of each bin of a cell
        const auto level = [&](const scalar h) { return label(std::floor(std::log2(max(root/h, scalar(1))) + 0.5)); };
        const auto binOf = [&](const point& x, const scalar g)
        { return std::array<long, 3>{{long(std::floor(x.x()/g)), long(std::floor(x.y()/g)), long(std::floor(x.z()/g))}}; };
        std::vector<label> kept;
        for( label i = 0; i < n; ++i )
        {
            const label k = level(items[i].h);
            const auto put = bins[k].insert(std::make_pair(binOf(items[i].x, root/scalar(1L << k)), i));
            if( put.second ) kept.push_back(i);
            else up[top(i)] = top(put.first->second);
        }
        for( const label i : kept )
            for( const auto& b : bins )
            {
                if( b.first > level(items[i].h) ) break;                // (the finer ones look for this one)
                const scalar g = root/scalar(1L << b.first);
                const std::array<long, 3> c = binOf(items[i].x, g);
                for( long u = -2; u <= 2; ++u ) for( long v = -2; v <= 2; ++v ) for( long w = -2; w <= 2; ++w )
                {
                    const auto it = b.second.find(std::array<long, 3>{{c[0] + u, c[1] + v, c[2] + w}});
                    if( it != b.second.end() ) up[top(i)] = top(it->second);
                }
            }
        std::map<label, label> number;
        std::vector<std::map<label, label>> of;
        for( label i = 0; i < n; ++i )
        {
            const item& m = items[i];
            const auto put = number.insert(std::make_pair(top(i), label(places.size())));
            if( put.second ) { places.push_back(place{m.x, 0, 0, m.missing}); of.emplace_back(); }
            place& p = places[put.first->second];
            ++(m.missing ? p.samples : p.faces);
            ++of[put.first->second][m.region];
            if( m.off > p.cells*m.h ) { p.at = m.x; p.cells = m.off/m.h; p.metres = m.off; p.missing = m.missing; }
        }
        for( size_t i = 0; i < places.size(); ++i )
        {
            std::vector<std::pair<label, label>> list;
            for( const auto& r : of[i] ) list.push_back(std::make_pair(-r.second, r.first));
            std::sort(list.begin(), list.end());
            for( const auto& r : list ) places[i].regions.push_back(r.second);
        }
        std::stable_sort(places.begin(), places.end(), [](const place& a, const place& b) { return a.cells > b.cells; });
    }

    //- The patches of a place, each name once (the mesher divides a patch at its sharp edges)
    static std::vector<std::string> patchesOf(const place& p, const std::vector<std::string>& nameOf)
    {
        std::vector<std::string> list;
        for( const label r : p.regions )
            if( std::find(list.begin(), list.end(), nameOf[r]) == list.end() ) list.push_back(nameOf[r]);
        return list;
    }

    //- As text for the summary: the numbers, and the worst places. nameOf: the patch of each region of the surface
    std::string json(const std::vector<std::string>& nameOf, const std::function<std::string(const std::string&)>& quoted, const size_t atMost = 12) const
    {
        const auto num = [](const scalar v) { char s[32]; std::snprintf(s, sizeof(s), "%.6g", double(v)); return std::string(s); };
        if( !why.empty() ) return "{\"measured\": false, \"why\": " + quoted(why) + "}";
        std::string out = "{\"measured\": true, \"limit\": " + num(most()) + ", \"limitExtra\": " + num(mostExtra()) + ", \"places\": " + std::to_string(places.size())
            + ", \"samples\": " + std::to_string(samples) + ", \"missing\": " + std::to_string(missing)
            + ", \"faces\": " + std::to_string(faces) + ", \"standing\": " + std::to_string(standing)
            + ", \"leftOutPockets\": " + std::to_string(apart) + ", \"openPieces\": " + std::to_string(openPieces) + ", \"list\": [";
        for( size_t i = 0; i < places.size() && i < atMost; ++i )
        {
            const place& p = places[i];
            out += std::string(i ? ", " : "") + "{\"kind\": \"" + (p.missing ? "missing" : "extra") + "\", \"cells\": " + num(p.cells)
                + ", \"metres\": " + num(p.metres) + ", \"at\": [" + num(p.at.x()) + ", " + num(p.at.y()) + ", " + num(p.at.z())
                + "], \"patches\": [";
            const std::vector<std::string> list = patchesOf(p, nameOf);
            for( size_t r = 0; r < list.size() && r < 4; ++r ) out += (r ? ", " : "") + quoted(list[r]);
            out += "], \"missing\": " + std::to_string(p.samples) + ", \"faces\": " + std::to_string(p.faces) + "}";
        }
        return out + "]}";
    }
};
} // End namespace Foam

#endif
