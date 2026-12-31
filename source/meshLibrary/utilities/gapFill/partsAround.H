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

Class
    Foam::partsAround

Description
    Which pieces of a surface (triangles joined over their edges) each of a
    number of points lies in. How often a ray from the point goes out of a
    piece less how often it comes into it tells: one ray does for a closed
    piece, exactly, wherever other pieces touch or overlap it. For an open
    piece three of six rays along the axes have to say so.

    A point of the flow lies in the piece round the domain and in no other;
    two points in the same pieces are both in the flow or both not.

\*---------------------------------------------------------------------------*/

#ifndef partsAround_H
#define partsAround_H

#include "triSurf.H"
#include "VRWGraph.H"
#include "labelLongList.H"
#include <algorithm>
#include <cmath>
#include <map>
#include <vector>

# ifdef USE_OMP
#include <omp.h>
# endif

namespace Foam
{

class partsAround
{
        typedef std::pair<label, label> crossing;       // (piece, 1 out of it, -1 into it)
        std::vector<char> open_;                        // by piece
        bool anyOpen_ = false;
        std::vector<std::vector<crossing> > found_[3][2];

    public:

        partsAround(const triSurf& surf, const std::vector<point>& at, const label nt)
        {
            const pointField& sp = surf.points();
            const VRWGraph& edgeFacets = surf.edgeFacets();
            const label nTri = surf.size(), nAsked = label(at.size());
            if( !nTri || !nAsked ) return;

            labelLongList piece(nTri);
            forAll(piece, t) piece[t] = t;
            const auto root = [&](label x)
            {
                while( piece[x] != x ) { piece[x] = piece[piece[x]]; x = piece[x]; }
                return x;
            };
            forAll(edgeFacets, e)
                for( label i = 1; i < edgeFacets.sizeOfRow(e); ++i )
                {
                    const label a = root(edgeFacets(e, 0)), b = root(edgeFacets(e, i));
                    if( a != b ) piece[max(a, b)] = min(a, b);
                }
            forAll(piece, t) piece[t] = root(t);
            open_.assign(nTri, 0);
            forAll(edgeFacets, e)
                if( edgeFacets.sizeOfRow(e) % 2 ) { open_[piece[edgeFacets(e, 0)]] = 1; anyOpen_ = true; }

            point lo = at[0], hi = at[0];
            for( const point& p : at ) { lo = Foam::min(lo, p); hi = Foam::max(hi, p); }

            // Along each axis: the triangles in columns of the plane across it, only the columns with a point in them
            for( label axis = 0; axis < (anyOpen_ ? 3 : 1); ++axis )
            {
                const label u = (axis + 1) % 3, v = (axis + 2) % 3;
                const label nCol = 1024;
                // (one point, or all of them in a line along the axis: one column. With a width of next to nothing the
                // number of the column went past the largest number there is)
                const auto width = [&](const scalar w) { return w > 1e-100 ? w/nCol : scalar(1); };
                const scalar gu = width(hi[u] - lo[u]), gv = width(hi[v] - lo[v]);
                const auto col = [&](const scalar x, const label d, const scalar g)
                {
                    return label(max(scalar(0), min(scalar(nCol - 1), std::floor((x - lo[d])/g))));
                };
                std::vector<std::pair<label, label> > order(nAsked);    // (column, point)
                for( label q = 0; q < nAsked; ++q ) order[q] = std::make_pair(col(at[q][u], u, gu)*nCol + col(at[q][v], v, gv), q);
                std::sort(order.begin(), order.end());
                std::vector<label> from(size_t(nCol)*nCol + 1, 0);
                for( const auto& o : order ) ++from[o.first + 1];
                for( size_t c = 1; c < from.size(); ++c ) from[c] += from[c - 1];
                found_[axis][0].resize(nAsked);
                found_[axis][1].resize(nAsked);
                typedef std::pair<label, crossing> hit;                 // (the point and the way, the crossing)
                std::vector<std::vector<hit> > hits(nt);
                # ifdef USE_OMP
                # pragma omp parallel num_threads(nt)
                # endif
                {
                    # ifdef USE_OMP
                    std::vector<hit>& mine = hits[omp_get_thread_num()];
                    # else
                    std::vector<hit>& mine = hits[0];
                    # endif
                    # ifdef USE_OMP
                    # pragma omp for schedule(dynamic, 2048)
                    # endif
                    for( label t = 0; t < nTri; ++t )
                    {
                        const labelledTri& tri = surf[t];
                        const point& a = sp[tri[0]];
                        const point& b = sp[tri[1]];
                        const point& c = sp[tri[2]];
                        const scalar ulo = min(a[u], min(b[u], c[u])), uhi = max(a[u], max(b[u], c[u]));
                        const scalar vlo = min(a[v], min(b[v], c[v])), vhi = max(a[v], max(b[v], c[v]));
                        if( uhi < lo[u] || ulo > hi[u] || vhi < lo[v] || vlo > hi[v] ) continue;
                        const label u0 = col(ulo, u, gu), u1 = col(uhi, u, gu), v0 = col(vlo, v, gv), v1 = col(vhi, v, gv);
                        for( label i = u0; i <= u1; ++i )
                            for( label n = from[i*nCol + v0]; n < from[i*nCol + v1 + 1]; ++n )
                            {
                                // The side of each edge the point lies on, reckoned from the end with the lower label:
                                // the triangles at an edge agree, and a ray through it crosses one of them
                                const label q = order[n].second;
                                const point& p = at[q];
                                label side[3];
                                scalar area[3];
                                for( label k = 0; k < 3; ++k )
                                {
                                    const label m = tri[(k + 1) % 3], o = tri[(k + 2) % 3];
                                    const point& x = sp[min(m, o)];
                                    const point& y = sp[max(m, o)];
                                    const scalar s = (y[u] - x[u])*(p[v] - x[v]) - (y[v] - x[v])*(p[u] - x[u]);
                                    side[k] = (s >= 0) == (m < o) ? 1 : -1;
                                    area[k] = m < o ? s : -s;
                                }
                                if( side[0] != side[1] || side[1] != side[2] ) continue;
                                const scalar sum = area[0] + area[1] + area[2];
                                if( mag(sum) < VSMALL ) continue;
                                const bool ahead = (area[0]*a[axis] + area[1]*b[axis] + area[2]*c[axis])/sum > p[axis];
                                mine.push_back(hit(2*q + ahead, crossing(piece[t], ahead ? side[0] : -side[0])));
                            }
                    }
                }
                for( const std::vector<hit>& h : hits )
                    for( const hit& x : h ) found_[axis][x.first % 2][x.first/2].push_back(x.second);
            }
        }

        //- the pieces that point q lies in, in the order of their labels
        std::vector<label> operator()(const label q) const
        {
            std::map<label, std::pair<label, label> > n;                // piece: (rays that say so, whether the first does)
            for( label axis = 0; axis < (anyOpen_ ? 3 : 1); ++axis )
                for( label way = 0; way < 2; ++way )
                {
                    if( found_[axis][way].empty() ) continue;
                    std::map<label, label> net;
                    for( const crossing& c : found_[axis][way][q] ) net[c.first] += c.second;
                    for( const auto& c : net )
                    {
                        if( !c.second ) continue;
                        std::pair<label, label>& e = n.insert(std::make_pair(c.first, std::make_pair(0, 0))).first->second;
                        ++e.first;
                        if( !axis && way ) e.second = 1;
                    }
                }
            std::vector<label> in;
            for( const auto& e : n ) if( open_[e.first] ? e.second.first >= 3 : e.second.second ) in.push_back(e.first);
            return in;
        }
};

} // End namespace Foam

#endif

// ************************************************************************* //
