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
// Where the boundary of a mesh is no closed surface: an edge that one, three or more boundary faces use
// (two cells of the flow that touch along a line only, or a slit), and a point whose boundary faces form
// more than one ring round it (two that touch in a point only). OpenFOAM's checkMesh passes both.
//
// The faces are sorted by their points once, on all threads, and only the points that fail are looked at
// further: a tenth of a second on a boundary of two million faces. The result is in the order of the points,
// whatever the number of threads.
#ifndef boundaryContacts_H
#define boundaryContacts_H

#include "polyMeshGen.H"
#include "threadBudget.H"
#include <algorithm>
#include <vector>

namespace Foam
{
struct boundaryContacts
{
    struct edge { label a, b, uses; };          // a < b; uses: its boundary faces, never two
    std::vector<edge> edges;
    std::vector<label> points;                  // whose boundary faces do not form one ring

    bool empty() const { return edges.empty() && points.empty(); }

    //- the edges of just this many boundary faces
    label nWith(const label uses) const
    {
        label n = 0;
        for( const edge& e : edges ) if( e.uses == uses ) ++n;
        return n;
    }

    explicit boundaryContacts(const polyMeshGen& mesh)
    {
        struct arc { label from, to; };
        const faceListPMG& faces = mesh.faces();
        const label first = mesh.nInternalFaces(), nFaces = faces.size(), nPoints = mesh.points().size();
        const int nt = threadBudget::requested();
        // (of each point: where its arcs begin, one for each boundary face it is in)
        std::vector<label> begin(size_t(nPoints) + 1, 0);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nt) schedule(static)
        # endif
        for( label f = first; f < nFaces; ++f )
        {
            const face& g = faces[f];
            forAll(g, i)
            {
                # ifdef USE_OMP
                # pragma omp atomic
                # endif
                ++begin[g[i] + 1];
            }
        }
        for( label p = 0; p < nPoints; ++p ) begin[p + 1] += begin[p];
        std::vector<arc> arcs(begin[nPoints]);
        {
            std::vector<label> next(begin.begin(), begin.end() - 1);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nt) schedule(static)
            # endif
            for( label f = first; f < nFaces; ++f )
            {
                const face& g = faces[f];
                forAll(g, i)
                {
                    label at;
                    # ifdef USE_OMP
                    # pragma omp atomic capture
                    # endif
                    at = next[g[i]]++;
                    arcs[at] = arc{g.prevLabel(i), g.nextLabel(i)};
                }
            }
        }
        # ifdef USE_OMP
        # pragma omp parallel num_threads(nt)
        # endif
        {
            std::vector<edge> badEdges;
            std::vector<label> badPoints, others;
            # ifdef USE_OMP
            # pragma omp for schedule(dynamic, 4096) nowait
            # endif
            for( label p = 0; p < nPoints; ++p )
            {
                const label i0 = begin[p], n = begin[p + 1] - i0;
                if( !n ) continue;
                // one ring: from arc to arc, back at the first after all of them and not before
                const arc* a = &arcs[i0];
                const label start = a[0].from;
                label at = a[0].to, seen = 1;
                bool good = true;
                while( good && at != start )
                {
                    label k = -1;
                    for( label i = 1; i < n; ++i )
                        if( a[i].from == at ) { good = k < 0; k = i; if( !good ) break; }
                    if( k < 0 || !good || ++seen > n ) { good = false; break; }
                    at = a[k].to;
                }
                if( good && seen == n ) continue;
                badPoints.push_back(p);
                others.clear();
                for( label i = 0; i < n; ++i )
                {
                    if( a[i].from > p ) others.push_back(a[i].from);
                    if( a[i].to > p ) others.push_back(a[i].to);
                }
                std::sort(others.begin(), others.end());
                for( size_t i = 0; i < others.size(); )
                {
                    size_t j = i + 1;
                    while( j < others.size() && others[j] == others[i] ) ++j;
                    if( j - i != 2 ) badEdges.push_back(edge{p, others[i], label(j - i)});
                    i = j;
                }
            }
            # ifdef USE_OMP
            # pragma omp critical(tesseraBoundaryContacts)
            # endif
            {
                edges.insert(edges.end(), badEdges.begin(), badEdges.end());
                points.insert(points.end(), badPoints.begin(), badPoints.end());
            }
        }
        std::sort(points.begin(), points.end());
        std::sort(edges.begin(), edges.end(),
                  [](const edge& x, const edge& y) { return x.a != y.a ? x.a < y.a : x.b < y.b; });
    }
};
} // End namespace Foam

#endif
