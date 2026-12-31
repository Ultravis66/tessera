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
// Where two walls meet at a sharp angle with the flow between them, the cells of a snapped mesh end where the walls
// are about a third of a cell apart, with a blunt face from the one wall to the other. In an angle of 11 degrees that
// is 1.7 cells short of the edge, in cells of any size: finer ones do not bring it nearer. But the points of that
// face on one of the walls can go along it to the edge. The blunt face then lies on the other wall, and the cell
// behind it fills the rest of the angle.
//
// This finds those points and where each goes. wallDents moves them, as far as their cells stay good.
#ifndef sharpEnds_H
#define sharpEnds_H

#include "polyMeshGen.H"
#include "meshOctree.H"
#include "triSurf.H"
#include "threadBudget.H"
#include "wallDents.H"
#include "cutCellMesher.H"
#include "helperFunctions.H"
#include <algorithm>
#include <vector>

namespace Foam
{
struct sharpEnds
{
    // An edge of the surface where its two walls are under 60 degrees apart, and their directions
    struct sharp { point a, b; vector n[2]; };

    static void sortOut(std::vector<label>& found)
    {
        std::sort(found.begin(), found.end());
        found.erase(std::unique(found.begin(), found.end()), found.end());
    }

    //- those within reach cells of x, of h each, added to the edges of the surface already in found (in no order, see sortOut)
    static void edgesNear(const meshOctree& octree, const point& x, const scalar reach, std::vector<label>& found)
    {
        const vector half(reach, reach, reach);
        const VRWGraph& facetEdges = octree.surface().facetEdges();
        DynList<label> tris;
        octree.findTrianglesInBox(boundBox(x - half, x + half), tris);
        forAll(tris, i) forAllRow(facetEdges, tris[i], k) found.push_back(facetEdges(tris[i], k));
    }

    static std::vector<sharp> sharpOf(const triSurf& surf, const std::vector<label>& found)
    {
        const pointField& sp = surf.points();
        const auto& edges = surf.edges();
        const VRWGraph& edgeFacets = surf.edgeFacets();
        const auto& normals = surf.facetNormals();
        std::vector<sharp> lines;
        for( const label e : found )
        {
            if( edgeFacets.sizeOfRow(e) != 2 ) continue;
            vector n[2];
            for( const label k : {0, 1} )
            {
                n[k] = normals[edgeFacets(e, k)];
                n[k] /= mag(n[k]) + VSMALL;
            }
            if( (n[0] & n[1]) > -0.5 ) continue;
            // (always the same of the two walls first, along the whole of an edge: the points of one row go to it)
            const vector along(0.41, 0.63, 0.66);
            if( (n[0] & along) < (n[1] & along) ) std::swap(n[0], n[1]);
            lines.push_back(sharp{sp[edges[e].start()], sp[edges[e].end()], {n[0], n[1]}});
        }
        return lines;
    }

    //- (what a surface works out when first asked, asked for before the threads do)
    static void askFor(const triSurf& surf)
    {
        surf.facetEdges();
        surf.edgeFacets();
        surf.edges();
        surf.facetNormals();
    }

    //- How far apart the walls are on both sides of x, in cells of h, or GREAT: the mesh ends there across a narrow gap
    static scalar gapAt(const meshOctree& octree, const point& x, const scalar h)
    {
        const triSurf& surf = octree.surface();
        const vector half(2*h, 2*h, 2*h);
        DynList<label> tris;
        octree.findTrianglesInBox(boundBox(x - half, x + half), tris);
        std::vector<vector> to;
        size_t first = 0;
        forAll(tris, i)
        {
            to.push_back(help::nearestPointOnTheTriangle(tris[i], surf, x) - x);
            if( magSqr(to.back()) < magSqr(to[first]) ) first = to.size() - 1;
        }
        scalar least = GREAT;
        for( const vector& d : to )
            if( (d & to[first]) < -0.7*mag(d)*mag(to[first]) ) least = min(least, mag(d) + mag(to[first]));
        return least/(h + VSMALL);
    }

    //- How many of these places lie near such an edge, and the least angle between the walls of one, in degrees.
    //- narrow: how many of the others lie between two walls less than two and a half cells apart
    static label nearSharpEdges
    (
        const meshOctree& octree, const std::vector<cutCellMesher::layerRetreat>& places, scalar& angle, label& narrow
    )
    {
        label n = 0, nNarrow = 0;
        scalar least = 60;
        askFor(octree.surface());
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 4) if( places.size() > 32 ) \
            reduction(+ : n, nNarrow) reduction(min : least)
        # endif
        for( size_t i = 0; i < places.size(); ++i )
        {
            const auto& p = places[i];
            std::vector<label> found;
            edgesNear(octree, p.at, 12*p.h, found);
            sortOut(found);
            bool near = false;
            for( const sharp& l : sharpOf(octree.surface(), found) )
            {
                const vector d = l.b - l.a;
                const scalar s = min(max(((p.at - l.a) & d)/(magSqr(d) + VSMALL), scalar(0)), scalar(1));
                if( magSqr(l.a + s*d - p.at) > sqr(12*p.h) ) continue;
                near = true;
                least = min(least, Foam::acos(min(max(-(l.n[0] & l.n[1]), scalar(-1)), scalar(1)))*180/M_PI);
            }
            n += near;
            if( !near && p.h > 0 && p.h < GREAT && gapAt(octree, p.at, p.h) < 2.5 ) ++nNarrow;
        }
        angle = least;
        narrow = nNarrow;
        return n;
    }

    //- places: where the mesh stops short of the surface
    static std::vector<wallDents::dent> find
    (
        const polyMeshGen& mesh, const meshOctree& octree, const std::vector<cutCellMesher::layerRetreat>& places
    )
    {
        const triSurf& surf = octree.surface();
        const auto& normals = surf.facetNormals();
        // (in cells. Where the walls are two cells apart the last whole cell of the grid fits between them: at ten
        // degrees that is up to eleven cells from the edge)
        const scalar reach = 12;
        std::vector<label> found;
        askFor(surf);
        # ifdef USE_OMP
        # pragma omp parallel num_threads(threadBudget::requested()) if( places.size() > 32 )
        # endif
        {
            std::vector<label> mine;
            # ifdef USE_OMP
            # pragma omp for schedule(dynamic, 4) nowait
            # endif
            for( size_t i = 0; i < places.size(); ++i ) edgesNear(octree, places[i].at, reach*places[i].h, mine);
            sortOut(mine);
            # ifdef USE_OMP
            # pragma omp critical(sharpEndsFound)
            # endif
            found.insert(found.end(), mine.begin(), mine.end());
        }
        sortOut(found);
        const std::vector<sharp> lines(sharpOf(surf, found));
        std::vector<wallDents::dent> all;
        if( lines.empty() ) return all;

        const faceListPMG& faces = mesh.faces();
        const pointFieldPMG& points = mesh.points();
        const label start = mesh.nInternalFaces(), nFaces = faces.size();
        const int nt = threadBudget::requested();
        struct onLine { scalar h = 0; point to = point(0, 0, 0); char side = -1; vector n[2]; };
        const auto lineOf = [&](const point& x)
        {
            onLine r;
            for( const auto& p : places ) if( magSqr(p.at - x) < sqr(reach*p.h) ) r.h = max(r.h, p.h);
            if( r.h <= 0 ) return r;
            scalar best = sqr(reach*r.h);
            const sharp* of = nullptr;
            for( const sharp& l : lines )
            {
                const vector d = l.b - l.a;
                const scalar s = min(max(((x - l.a) & d)/(magSqr(d) + VSMALL), scalar(0)), scalar(1));
                const point q = l.a + s*d;
                if( magSqr(q - x) >= best ) continue;
                best = magSqr(q - x);
                r.to = q;
                of = &l;
            }
            if( !of ) return r;
            r.n[0] = of->n[0];
            r.n[1] = of->n[1];
            // the wall it lies on: that with the normal of the surface at the point (they may be curved)
            point q;
            scalar d2;
            label tri = -1, region = -1;
            octree.findNearestSurfacePoint(q, d2, tri, region, x);
            if( tri < 0 || d2 > sqr(0.15*r.h) ) return r;
            const vector n = normals[tri]/(mag(normals[tri]) + VSMALL);
            const char side = (n & r.n[0]) >= (n & r.n[1]) ? 0 : 1;
            if( (n & r.n[label(side)]) > 0.7 ) r.side = side;
            return r;
        };
        // the faces that reach from the one wall to the other, across the end of the mesh
        std::vector<std::vector<wallDents::dent>> of(nt);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nt) schedule(static, 1)
        # endif
        for( int t = 0; t < nt; ++t )
            for( label f = start + label(scalar(nFaces - start)*t/nt); f < start + label(scalar(nFaces - start)*(t + 1)/nt); ++f )
            {
                const face& g = faces[f];
                bool near = false;
                for( const auto& p : places ) if( magSqr(p.at - points[g[0]]) < sqr((reach + 1)*p.h) ) { near = true; break; }
                if( !near ) continue;
                std::vector<onLine> at(g.size());
                label on[2] = {0, 0};
                forAll(g, i)
                {
                    at[i] = lineOf(points[g[i]]);
                    if( at[i].side >= 0 ) ++on[label(at[i].side)];
                }
                if( !on[0] || !on[1] ) continue;
                // (not g.area(points): that takes the points of the mesh for the points of one polygon)
                vector a(vector::zero);
                for( label i = 1; i + 1 < g.size(); ++i )
                    a += 0.5*((points[g[i]] - points[g[0]])^(points[g[i + 1]] - points[g[0]]));
                a /= mag(a) + VSMALL;
                bool across = true;
                for( const onLine& p : at )
                    if( p.side >= 0 && (mag(a & p.n[0]) > 0.75 || mag(a & p.n[1]) > 0.75) ) across = false;
                if( !across ) continue;
                forAll(g, i)
                    if( at[i].side == 0 && magSqr(at[i].to - points[g[i]]) > sqr(0.05*at[i].h) )
                        of[t].push_back(wallDents::dent{g[i], at[i].to, mag(at[i].to - points[g[i]])/at[i].h});
            }
        for( const auto& list : of ) all.insert(all.end(), list.begin(), list.end());
        std::sort(all.begin(), all.end(), [](const wallDents::dent& a, const wallDents::dent& b) { return a.point < b.point; });
        all.erase(std::unique(all.begin(), all.end(),
            [](const wallDents::dent& a, const wallDents::dent& b) { return a.point == b.point; }), all.end());
        return all;
    }
};
} // End namespace Foam

#endif
