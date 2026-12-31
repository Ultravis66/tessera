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

#include "narrowGaps.H"
#include "wallsAhead.H"
#include "triSurf.H"
#include "triSurfModifier.H"
#include "threadBudget.H"
#include "scopeTimer.H"
#include "runSummary.H"
#include "polyMeshGen.H"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <unordered_map>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// A gap that no cell of the grid fits into is filled before the grid is made. The wall on one side of it is taken over to
// the other side and a little into it; from the edge of that piece of wall to where it went stand new walls, the caps at
// the mouths of the gap. The part grows by just the gap, no other wall moves, and it overlaps the part opposite, which
// the mesher takes for one body. (Its points moved instead, a wall takes all those round it along: the shaft of a turbine,
// 1.3 m long with points at its ends only, was in folds for a clamp with 0.5 mm to spare.)
//
//   before               after
//   ----+  hub           ----+  hub
//       |                    |
//   ----+                ....|      (.... the wall as it was, | the cap)
//                            |
//   ============ shaft   ----|======= shaft
//                            '  (the wall taken over ends inside the shaft)

namespace Foam
{

namespace
{

typedef unsigned long long bits;

inline bits keyOf(const label a, const label b)
{
    return (static_cast<bits>(min(a, b)) << 32) | static_cast<bits>(max(a, b));
}

inline label rootOf(std::vector<label>& up, label i)
{
    while( up[i] != i ) i = up[i] = up[up[i]];
    return i;
}

inline void joined(std::vector<label>& up, const label i, const label j)
{
    const label a = rootOf(up, i), b = rootOf(up, j);
    if( a != b ) up[max(a, b)] = min(a, b);
}

// the smallest of the three barycentric coordinates of x in a triangle: where it is largest, x lies in it
inline scalar within(const point& x, const point& a, const point& b, const point& c)
{
    const vector n = (b - a) ^ (c - a);
    const scalar m = max(magSqr(n), VSMALL);
    const scalar u = (((c - b) ^ (x - b)) & n)/m, v = (((a - c) ^ (x - c)) & n)/m;
    return min(u, min(v, 1 - u - v));
}

struct look { char in = 0, core = 0, touch = 0; scalar g = GREAT, limit = 0; label o = -1; point q; };

} // End anonymous namespace


narrowGaps::sealing& narrowGaps::lastSealed()
{
    static sealing s;
    return s;
}


const narrowGaps::sealing& narrowGaps::sealedIn(const triSurf& surf)
{
    static const sealing none;
    return label(lastSealed().flags.size()) == surf.size() ? lastSealed() : none;
}


label narrowGaps::markTouching(const triSurf& surf)
{
    scopeTimer timer_("narrow gaps: walls that lie on each other");
    const label nTri = surf.size();
    sides sd;
    fluidSides(surf, sd);
    std::vector<char> take(nTri, 0);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static)
    # endif
    for( label t = 0; t < nTri; ++t ) take[t] = sd.fluid[t] != 0;
    const wallsAhead walls(surf, sd, take, 0);
    const scalar on = walls.onEachOther();
    scalar far = 0;
    const pointField& p = surf.points();
    forAll(p, i) far = max(far, cmptMax(cmptMag(p[i])));
    std::vector<char> flag(nTri, 0);
    // (a grid point behind a wall is as far from the one on it, which faces the other way: next to such a wall, and to
    // one that is covered in part, a point asks whether it lies in the part)
    const auto ask = [&](const label t) { __atomic_store_n(&flag[t], char(1), __ATOMIC_RELAXED); };
    std::vector<char> whole(nTri, 0);
    label n = 0;
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256) reduction(+ : n)
    # endif
    for( label i = 0; i < walls.size(); ++i )
    {
        const label t = walls.triangle(i);
        const vector& nrm = walls.normalOf(i);
        const point c = centreOf(surf, t);
        bool all = true;
        point q;
        for( label k = 0; k < 4; ++k )
        {
            const label o = walls.ahead(k ? point(c + 0.98*(p[surf[t][k - 1]] - c)) : c, nrm, on, -1, true, q);
            if( o < 0 ) { all = false; continue; }
            if( sd.piece[t] == sd.piece[walls.triangle(o)] ) { ask(t); ask(walls.triangle(o)); }
        }
        if( !all ) continue;
        // Behind the other wall there is material, and the way through it comes out of a wall from behind. (Of a sheet
        // of no thickness the two faces lie on each other as well: there is fluid, and it comes to a wall, or to none.)
        label nSolid = 0;
        for( label k = 0; k < 3; ++k )
        {
            const point x = c + 0.4*(p[surf[t][k]] - c) + 2*on*nrm;
            scalar out, to;
            if( walls.along(x, nrm, 4*far, false, out) >= 0 && (walls.along(x, nrm, 4*far, true, to) < 0 || out < to) ) ++nSolid;
        }
        if( nSolid >= 2 ) { whole[t] = 1; ++n; }
    }
    if( !n ) return 0;
    {
        // (and those round them)
        const VRWGraph& at = surf.pointFacets();
        std::vector<label> some;
        for( label t = 0; t < nTri; ++t ) if( flag[t] ) some.push_back(t);
        for( const label t : some ) for( label k = 0; k < 3; ++k ) forAllRow(at, surf[t][k], j) if( take[at(surf[t][k], j)] ) flag[at(surf[t][k], j)] = 1;
        for( label t = 0; t < nTri; ++t ) if( whole[t] ) flag[t] |= 2;
    }
    sealing& s = lastSealed();
    if( label(s.flags.size()) != nTri ) s.flags.assign(nTri, 0);
    for( label t = 0; t < nTri; ++t ) s.flags[t] |= flag[t];
    scalar area = 0;
    for( label t = 0; t < nTri; ++t ) if( whole[t] ) area += 0.5*mag((p[surf[t][1]] - p[surf[t][0]]) ^ (p[surf[t][2]] - p[surf[t][0]]));
    Info<< "Touching parts: " << n << " triangles (" << area << " m2) lie on another wall with material on both sides, and are no wall of the mesh" << endl;
    return n;
}


label narrowGaps::seal(triSurf& surf, const settings& s, const plan& found)
{
    if( !s.seal || found.there.size() != surf.size() || !surf.size() ) return 0;
    scopeTimer timer_("narrow gaps: sealing");
    // Every round and pass seals the same gaps of the same surface, as long as the cells asked for at the walls stay as
    // they are: what came out is kept (a turbine: 4 s of each of six passes). Not with subsets of triangles.
    static struct { unsigned long long stamp = 0; std::vector<point> p; std::vector<labelledTri> f; std::vector<edge> e; sealing done; label n = 0; } kept;
    DynList<label> subsetsNow;
    surf.facetSubsetIndices(subsetsNow);
    const auto copyOf = [](const auto& from, auto& to)
    {
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static) if( from.size() > 16384 )
        # endif
        for( label i = 0; i < label(from.size()); ++i ) to[i] = from[i];
    };
    if( found.stamp && kept.stamp == found.stamp && !subsetsNow.size() )
    {
        {
            triSurfModifier change(surf);
            change.pointsAccess().setSize(kept.p.size());
            copyOf(kept.p, change.pointsAccess());
            change.facetsAccess().setSize(kept.f.size());
            copyOf(kept.f, change.facetsAccess());
            change.featureEdgesAccess().setSize(kept.e.size());
            copyOf(kept.e, change.featureEdgesAccess());
            surf.clearAddressing();
            surf.clearGeometry();
        }
        lastSealed() = kept.done;
        if( std::getenv("CFMESH_TRACE_GAPS") ) Info<< "Narrow gaps: sealing: as before" << endl;
        return kept.n;
    }
    const label nOld = surf.size();
    const scalarField& there = found.there;
    const int nT = threadBudget::requested();
    const sealing& before = sealedIn(surf);
    sides sd;
    fluidSides(surf, sd);
    // A gap narrower than this is sealed, and on from there to where it is half as wide again. (The flanks of a splined
    // shaft all but touch its hub, over the flats there is a gap of just one cell: with only what is narrower sealed, 30
    // slots of a cell's width were left between.) Not where finer cells would fit, though: those there are made.
    const scalar wide = narrowGaps::sealOn();
    std::vector<scalar> on(nOld, 0);                            // per triangle: how wide the gap may be there
    scalar across = 0;                                          // longer than any way through the surface
    { point lo(GREAT, GREAT, GREAT), hi(-GREAT, -GREAT, -GREAT); forAll(surf.points(), i) { lo = min(lo, surf.points()[i]); hi = max(hi, surf.points()[i]); } across = 1.01*mag(hi - lo); }
    // (the widest gap that finer cells do not fit into either)
    const auto unfit = [&](const scalar h) { return s.below > 0 ? max(s.sealBelow, s.cells*max(found.smallest, h/scalar(1L << s.levels))) : GREAT; };
    const auto limitOf = [&](const label t, const label o)
    { const scalar h = min(there[t], there[o]); return min(unfit(h), max(s.sealBelow, s.sealCells*h)); };

    // ---- the triangles a gap to be sealed lies in front of
    std::vector<char> take(nOld, 0);
    scalar sum = 0;
    label n = 0;
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nT) schedule(static) reduction(+ : sum, n)
    # endif
    for( label t = 0; t < nOld; ++t )
        if( there[t] > 0 && sd.fluid[t] && !before.buried(t) ) { take[t] = 1; sum += there[t]; ++n; }
    if( !n ) return 0;
    const wallsAhead walls(surf, sd, take, max(s.sealBelow, s.sealCells*sum/n));
    std::vector<label> indexOf(nOld, -1);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nT) schedule(static)
    # endif
    for( label i = 0; i < walls.size(); ++i ) indexOf[walls.triangle(i)] = i;

    std::vector<point> pts(surf.points().begin(), surf.points().end());
    std::vector<labelledTri> tri(nOld);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nT) schedule(static)
    # endif
    for( label t = 0; t < nOld; ++t ) tri[t] = surf[t];
    std::vector<label> from;                                    // of the triangles made, the one they are a part of
    std::unordered_map<label, std::vector<label>> parts;        // and the parts of each one divided
    const auto origin = [&](const label t) { return t < nOld ? t : from[t - nOld]; };
    const auto normalOf = [&](const label t) -> const vector& { return walls.normalOf(indexOf[origin(t)]); };
    const auto centre = [&](const label t) -> point { return (pts[tri[t][0]] + pts[tri[t][1]] + pts[tri[t][2]])/3.0; };
    const auto areaOf = [&](const label t) { return 0.5*mag((pts[tri[t][1]] - pts[tri[t][0]]) ^ (pts[tri[t][2]] - pts[tri[t][0]])); };
    const auto longestOf = [&](const label t)
    {
        scalar l = 0;
        for( label k = 0; k < 3; ++k ) l = max(l, mag(pts[tri[t][(k + 1) % 3]] - pts[tri[t][k]]));
        return l;
    };
    // (t0: the triangle of the surface as it was)
    const auto lookFrom = [&](const point& x, const label t0) -> look
    {
        look r;
        const vector& nrm = walls.normalOf(indexOf[t0]);
        const scalar most = max(on[t0], max(s.sealBelow, s.sealCells*there[t0]));
        label i = walls.ahead(x, nrm, most, sd.piece[t0], false, r.q);
        if( i >= 0 )
        {
            r.o = walls.triangle(i); r.g = mag(r.q - x); r.limit = limitOf(t0, r.o);
            r.in = r.g < max(on[t0], r.limit)*(1 - 1e-6);
            r.core = r.g < r.limit*(1 - 1e-6);
            return r;
        }
        i = walls.ahead(x, nrm, 1e-3*there[t0], sd.piece[t0], true, r.q);
        if( i >= 0 ) { r.o = walls.triangle(i); r.g = mag(r.q - x); r.limit = limitOf(t0, r.o); r.in = r.touch = 1; return r; }
        // (the same gap goes on where its walls turn, one a little after the other: the fillets of a splined shaft and its
        // hub are 60 degrees apart for a tenth of a millimetre, and each left a slot open between two sealed pieces)
        if( on[t0] <= 0 ) return r;
        i = walls.ahead(x, nrm, on[t0], sd.piece[t0], false, r.q, true);
        if( i < 0 ) return r;
        r.o = walls.triangle(i); r.g = mag(r.q - x); r.limit = limitOf(t0, r.o);
        r.in = r.g < on[t0]*(1 - 1e-6);
        return r;
    };
    // seven places on a triangle: its middle, near its corners, near the middles of its edges
    const auto placeOn = [&](const label t, const label k) -> point
    {
        const point c = centre(t);
        if( k == 0 ) return c;
        const point to = k < 4 ? pts[tri[t][k - 1]] : point(0.5*(pts[tri[t][k - 4]] + pts[tri[t][(k - 3) % 3]]));
        return c + 0.9*(to - c);
    };

    // A place on a wall: in the gap, beside it (it is a little wider there, or the wall goes on inside the other
    // part, where the two cross), or out of it
    enum placing { outOfGap, beside, inGap };
    const auto placeIs = [&](const point& x, const label t0, look& r) -> placing
    {
        r = lookFrom(x, t0);
        if( r.in ) return inGap;
        const vector& nrm = walls.normalOf(indexOf[t0]);
        const scalar l = max(s.sealBelow, s.sealCells*there[t0]);
        point q;
        if( walls.ahead(x, nrm, 1.3*max(l, on[t0]), sd.piece[t0], false, q) >= 0 ) return beside;
        scalar front = GREAT, back = GREAT;
        const point y = x + 1e-3*l*nrm;
        // (all the way through: a bolt as thick as its hole, their facets in and out of each other, is many cells thick)
        const label b = walls.along(y, nrm, across, false, back);
        if( b < 0 || sd.piece[walls.triangle(b)] == sd.piece[t0] ) return outOfGap;
        return walls.along(y, nrm, back, true, front) < 0 || back < front ? beside : outOfGap;
    };
    // hits: places known to be in the gap; faces: what the places in the gap look at
    struct candidate { label t; std::vector<point> hits; std::vector<std::pair<label, point>> faces; char any = 0, mixed = 0; };
    std::vector<candidate> active;
    {
        std::vector<char> flag(nOld, 0), core(nOld, 0);
        std::vector<std::vector<std::pair<label, point>>> seen(nT);
        label nFlagged = 0;
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nT) schedule(dynamic, 256) reduction(+ : nFlagged)
        # endif
        for( label i = 0; i < walls.size(); ++i )
        {
            const label t = walls.triangle(i);
            if( found.width[t] < GREAT && found.opposite[t] >= 0 && there[found.opposite[t]] > 0 )
            {
                const scalar l = limitOf(t, found.opposite[t]);
                if( found.width[t] < wide*l ) { flag[t] = 1; core[t] = found.width[t] < l; ++nFlagged; }
                continue;
            }
            // a large triangle may face a gap somewhere, with no small one opposite to see it
            const scalar l = longestOf(t), h = max(s.sealBelow, s.sealCells*there[t]);
            if( l <= 4*h ) continue;
            const label m = min(label(24), label(std::ceil(l/(2*h))));
            const point& a = pts[tri[t][0]];
            const vector b = pts[tri[t][1]] - a, c = pts[tri[t][2]] - a;
            # ifdef USE_OMP
            const int me = omp_get_thread_num();
            # else
            const int me = 0;
            # endif
            label nSeen = 0;
            for( label u = 0; u < m && nSeen < 32; ++u ) for( label v = 0; u + v < m && nSeen < 32; ++v )
            {
                const point x = a + ((u + 1.0/3)/m)*b + ((v + 1.0/3)/m)*c;
                const look r = lookFrom(x, t);
                if( r.in ) { ++nSeen; seen[me].push_back(std::make_pair(t, x)); }
                if( r.core ) core[t] = 1;
            }
            if( nSeen ) { flag[t] = 1; ++nFlagged; }
        }
        if( !nFlagged ) return 0;
        // with those opposite, and those round them
        const VRWGraph& at = surf.pointFacets();
        std::vector<label> list;
        for( label t = 0; t < nOld; ++t ) if( flag[t] == 1 ) list.push_back(t);
        // (only those that hang together with a place narrow enough, over the walls or across the gap)
        {
            std::vector<label> up(list.size()), at0(nOld, -1);
            for( label i = 0; i < label(list.size()); ++i ) { up[i] = i; at0[list[i]] = i; }
            for( label i = 0; i < label(list.size()); ++i )
            {
                const label o = found.width[list[i]] < GREAT ? found.opposite[list[i]] : label(-1);
                if( o >= 0 && at0[o] >= 0 ) joined(up, i, at0[o]);
                for( label k = 0; k < 3; ++k )
                {
                    label first = -1;
                    const label v = surf[list[i]][k];
                    forAllRow(at, v, j) if( at0[at(v, j)] >= 0 ) { first = at0[at(v, j)]; break; }
                    if( first >= 0 && first != i ) joined(up, i, first);
                }
            }
            std::vector<scalar> began(list.size(), 0);
            for( label i = 0; i < label(list.size()); ++i )
                if( core[list[i]] )
                {
                    const label t = list[i], o = found.width[t] < GREAT ? found.opposite[t] : t;
                    scalar& b = began[rootOf(up, i)];
                    const scalar l = limitOf(t, o);
                    b = max(b, max(l, min(wide*l, unfit(min(there[t], there[o])))));
                }
            // (the least of its group and of what the cells there are: a group may hold places far from each other)
            std::vector<label> kept;
            for( label i = 0; i < label(list.size()); ++i )
            {
                const label t = list[i];
                const scalar b = began[rootOf(up, i)];
                if( core[t] || (b > 0 && (found.width[t] >= GREAT || found.width[t] < b)) ) { kept.push_back(t); on[t] = b; }
                else flag[t] = 0;
            }
            list.swap(kept);
        }
        if( list.empty() ) return 0;
        // (and on from there where the walls turn, as far as two widths: see lookFrom)
        {
            std::vector<std::pair<label, label>> front;                 // each with the one it began at
            for( const label t : list ) front.push_back(std::make_pair(t, t));
            while( !front.empty() )
            {
                std::vector<std::pair<label, label>> next;
                for( const auto& f : front ) for( label k = 0; k < 3; ++k )
                    forAllRow(at, surf[f.first][k], j)
                    {
                        const label u = at(surf[f.first][k], j);
                        if( take[u] && !flag[u] ) { flag[u] = 3; next.push_back(std::make_pair(u, f.second)); }
                    }
                std::vector<char> goes(next.size(), 0);
                # ifdef USE_OMP
                # pragma omp parallel for num_threads(nT) schedule(dynamic, 64)
                # endif
                for( label i = 0; i < label(next.size()); ++i )
                {
                    const label u = next[i].first, t = next[i].second;
                    on[u] = on[t];
                    for( label k = 0; k < 7 && !goes[i]; ++k )
                    {
                        const point x = placeOn(u, k);
                        const look r = lookFrom(x, u);
                        goes[i] = r.in && mag(closestOnTriangle(x, pts[tri[t][0]], pts[tri[t][1]], pts[tri[t][2]]) - x) < 2*r.limit;
                    }
                }
                front.clear();
                for( size_t i = 0; i < next.size(); ++i )
                    if( goes[i] ) { flag[next[i].first] = 1; list.push_back(next[i].first); front.push_back(next[i]); }
            }
            for( label t = 0; t < nOld; ++t ) if( flag[t] == 3 ) { flag[t] = 0; on[t] = 0; }
        }
        for( size_t i = 0, e = list.size(); i < e; ++i )
        {
            const label t = list[i], o = found.opposite[t];
            if( o >= 0 && take[o] && !flag[o] ) { flag[o] = 2; list.push_back(o); on[o] = on[t]; }
            for( label k = 0; k < 3; ++k )
                forAllRow(at, surf[t][k], j)
                {
                    const label u = at(surf[t][k], j);
                    if( take[u] && !flag[u] ) { flag[u] = 2; list.push_back(u); on[u] = on[t]; }
                }
        }
        std::sort(list.begin(), list.end());
        std::unordered_map<label, label> indexIn;
        active.resize(list.size());
        for( size_t i = 0; i < list.size(); ++i ) { active[i].t = list[i]; indexIn[list[i]] = label(i); }
        for( const auto& l : seen ) for( const auto& h : l )
        {
            const auto w = indexIn.find(h.first);
            if( w != indexIn.end() ) active[w->second].hits.push_back(h.second);
        }
    }

    // ---- Triangles that face the gap in part are divided until those at its end are half a cell long. Only one of the
    // two walls is taken over in the end: a triangle stays whole where what it faces lies in the gap as a whole, or is
    // the smaller of the two and is divided itself. (A clamp on a shaft: its bore ends with it, and the shaft's wall, in
    // slivers 0.67 m long, needs no end there. With both divided a turbine's 456 000 triangles became 5 million.)
    const auto target = [&](const label t) { return 0.5*max(s.sealBelow, s.sealCells*there[origin(t)]); };
    std::unordered_map<bits, label> middle;     // of the edges divided
    label nMade = 0;
    bool full = false;
    enum kind { none, whole, large, small };        // whole: all of it in the gap; in part: large ones can be divided
    std::vector<char> is(nOld, none);
    // (slivers, of which it takes many to cover a cell, only down to two cells)
    const auto canDivide = [&](const label t)
    {
        const scalar l = longestOf(t), to = target(t);
        return l > 4*to || (l > to && areaOf(t) > 0.1*sqr(to));
    };
    // the part of an undivided triangle that x lies on
    const auto partAt = [&](const label o, const point& x) -> label
    {
        const auto p = parts.find(o);
        if( p == parts.end() ) return o;
        label best = o; scalar most = -GREAT;
        for( const label c : p->second )
        {
            const scalar d = within(x, pts[tri[c][0]], pts[tri[c][1]], pts[tri[c][2]]);
            if( d > most ) { most = d; best = c; }
        }
        return best;
    };
    for( label round = 0; round < 18 && !full; ++round )
    {
        const label nA = label(active.size());
        is.resize(tri.size(), none);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nT) schedule(dynamic, 64)
        # endif
        for( label i = 0; i < nA; ++i )
        {
            candidate& a = active[i];
            a.faces.clear();
            label nIn = 0, nOut = 0;
            const label n = 7 + label(a.hits.size());
            for( label k = 0; k < n; ++k )
            {
                look r;
                const placing w = placeIs(k < 7 ? placeOn(a.t, k) : a.hits[k - 7], origin(a.t), r);
                if( w == outOfGap ) ++nOut;
                if( w != inGap ) continue;
                ++nIn;
                if( !r.touch ) a.faces.push_back(std::make_pair(r.o, r.q));
            }
            a.any = nIn > 0;
            a.mixed = nIn && nOut;
            is[a.t] = !nIn ? none : (!nOut ? whole : (canDivide(a.t) ? large : small));
        }
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nT) schedule(dynamic, 64)
        # endif
        for( label i = 0; i < nA; ++i )
        {
            candidate& a = active[i];
            if( is[a.t] != large ) { a.mixed = 0; continue; }
            bool divide = false;
            const scalar l = longestOf(a.t);
            for( const auto& f : a.faces )
            {
                const label o = partAt(f.first, f.second);
                if( is[o] == whole || is[o] == small ) continue;
                if( is[o] == large ) { const scalar lo = longestOf(o); if( lo < l || (lo == l && o < a.t) ) continue; }
                divide = true;
                break;
            }
            a.mixed = divide;
        }
        std::unordered_map<bits, label> now;
        std::vector<candidate> still;
        still.reserve(active.size());
        for( candidate& a : active )
        {
            if( !a.any ) continue;
            if( a.mixed )
            {
                const scalar to = target(a.t);
                for( label k = 0; k < 3; ++k )
                {
                    const label u = tri[a.t][k], v = tri[a.t][(k + 1) % 3];
                    if( mag(pts[u] - pts[v]) > to ) now.emplace(keyOf(u, v), -1);
                }
            }
            still.push_back(std::move(a));
        }
        active.swap(still);
        if( getenv("CFMESH_TRACE_GAPS") )
        {
            label nMixed = 0, nLeft = 0; scalar area = 0, part = 0;
            for( const candidate& a : active ) { area += areaOf(a.t); if( a.mixed ) { ++nMixed; part += areaOf(a.t); } else if( is[a.t] == large ) ++nLeft; }
            Info<< "GAPS round " << round << ": " << label(active.size()) << " triangles looked at, " << area << " m2, " << nMixed
                 << " to divide, " << part << " m2, " << nLeft << " more in part, " << label(now.size()) << " edges to divide, "
                << nMade << " made" << endl;
        }
        if( now.empty() ) break;
        std::vector<bits> keys;
        for( const auto& e : now ) keys.push_back(e.first);
        std::sort(keys.begin(), keys.end());
        for( const bits k : keys )
        {
            const label u = label(k >> 32), v = label(k & 0xffffffffULL);
            now[k] = middle[k] = label(pts.size());
            pts.push_back(0.5*(pts[u] + pts[v]));
        }
        std::vector<std::vector<label>> cut(nT);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nT) schedule(static)
        # endif
        for( label t = 0; t < label(tri.size()); ++t )
        {
            # ifdef USE_OMP
            const int me = omp_get_thread_num();
            # else
            const int me = 0;
            # endif
            for( label k = 0; k < 3; ++k )
                if( now.count(keyOf(tri[t][k], tri[t][(k + 1) % 3])) ) { cut[me].push_back(t); break; }
        }
        std::unordered_map<label, label> where;
        for( label i = 0; i < label(active.size()); ++i ) where[active[i].t] = i;
        for( const auto& l : cut ) for( const label t : l )
        {
            const labelledTri f = tri[t];
            label m[3], nCut = 0;
            for( label k = 0; k < 3; ++k )
            {
                const auto e = now.find(keyOf(f[k], f[(k + 1) % 3]));
                m[k] = e == now.end() ? -1 : e->second;
                if( m[k] >= 0 ) ++nCut;
            }
            std::array<std::array<label, 3>, 4> to;
            label nTo = 0;
            const auto add = [&](const label a, const label b, const label c) { to[nTo++] = std::array<label, 3>{a, b, c}; };
            if( nCut == 3 )
            {
                add(f[0], m[0], m[2]); add(m[0], f[1], m[1]); add(m[2], m[1], f[2]); add(m[0], m[1], m[2]);
            }
            else if( nCut == 1 )
            {
                label k = 0; while( m[k] < 0 ) ++k;
                const label a = f[k], b = f[(k + 1) % 3], c = f[(k + 2) % 3];
                add(a, m[k], c); add(m[k], b, c);
            }
            else
            {
                label k = 0; while( m[k] >= 0 ) ++k;        // (the edge that stays: from c to a)
                const label c = f[k], a = f[(k + 1) % 3], b = f[(k + 2) % 3], ab = m[(k + 1) % 3], bc = m[(k + 2) % 3];
                add(ab, b, bc);
                if( magSqr(pts[a] - pts[bc]) < magSqr(pts[ab] - pts[c]) ) { add(a, ab, bc); add(a, bc, c); }
                else { add(a, ab, c); add(ab, bc, c); }
            }
            const label o = origin(t);
            std::vector<label>& mine = parts[o];
            if( mine.empty() ) mine.push_back(o);
            const auto w = where.find(t);
            std::vector<point> hits;
            if( w != where.end() ) hits.swap(active[w->second].hits);
            label ids[4];
            for( label k = 0; k < nTo; ++k )
            {
                const labelledTri g(to[k][0], to[k][1], to[k][2], f.region());
                if( !k ) { tri[t] = g; ids[k] = t; }
                else { ids[k] = label(tri.size()); tri.push_back(g); from.push_back(o); mine.push_back(ids[k]); ++nMade; }
                if( k && w != where.end() ) { candidate c; c.t = ids[k]; active.push_back(c); }
            }
            const label first = label(active.size()) - (nTo - 1);
            for( const point& x : hits )
            {
                label best = 0; scalar most = -GREAT;
                for( label k = 0; k < nTo; ++k )
                {
                    const scalar d = within(x, pts[to[k][0]], pts[to[k][1]], pts[to[k][2]]);
                    if( d > most ) { most = d; best = k; }
                }
                active[best ? first + best - 1 : w->second].hits.push_back(x);
            }
        }
        full = nMade > 4000000;
    }

    // ---- those sealed, each with what it faces
    struct wall { label t, opposite; scalar least, widest, limit, area; char touch, core, whole; };
    std::vector<wall> w;
    {
        std::vector<wall> all(active.size());
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nT) schedule(dynamic, 64)
        # endif
        for( label i = 0; i < label(active.size()); ++i )
        {
            wall r{active[i].t, -1, GREAT, 0, 0, areaOf(active[i].t), 1, 0, 0};
            label nIn = 0, nOut = 0;
            for( label k = 0; k < 7; ++k )
            {
                look l;
                const placing p = placeIs(placeOn(r.t, k), origin(r.t), l);
                if( p == outOfGap ) ++nOut;
                if( p != inGap ) continue;
                ++nIn;
                if( !l.touch ) r.touch = 0;
                if( l.core ) r.core = 1;
                r.least = min(r.least, l.g); r.widest = max(r.widest, l.g); r.limit = max(r.limit, l.limit);
                if( r.opposite >= 0 ) continue;
                r.opposite = partAt(l.o, l.q);
            }
            if( 2*nIn < 7 || r.area <= VSMALL || (nOut && canDivide(r.t)) ) r.t = -1;
            r.whole = nIn == 7;
            all[i] = r;
        }
        for( const wall& r : all ) if( r.t >= 0 ) w.push_back(r);
        std::sort(w.begin(), w.end(), [](const wall& a, const wall& b) { return a.t < b.t; });
    }
    if( w.empty() ) return 0;
    const label nW = label(w.size());
    std::vector<label> number(tri.size(), -1);
    for( label i = 0; i < nW; ++i ) number[w[i].t] = i;

    // ---- their edges, with every triangle on them
    std::vector<label> degree(pts.size(), 0);
    std::vector<char> near(pts.size(), 0);
    for( const wall& r : w ) for( label k = 0; k < 3; ++k ) near[tri[r.t][k]] = 1;
    struct use { bits key; label t, k; };
    std::vector<use> uses;
    {
        std::vector<std::vector<use>> mine(nT);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nT) schedule(static)
        # endif
        for( label t = 0; t < label(tri.size()); ++t )
        {
            # ifdef USE_OMP
            const int me = omp_get_thread_num();
            # else
            const int me = 0;
            # endif
            const labelledTri& f = tri[t];
            for( label k = 0; k < 3; ++k )
            {
                if( !near[f[k]] ) continue;
                # ifdef USE_OMP
                # pragma omp atomic
                # endif
                ++degree[f[k]];
                if( near[f[(k + 1) % 3]] ) mine[me].push_back(use{keyOf(f[k], f[(k + 1) % 3]), t, k});
            }
        }
        for( const auto& l : mine ) uses.insert(uses.end(), l.begin(), l.end());
        std::sort(uses.begin(), uses.end(), [](const use& a, const use& b) { return a.key < b.key || (a.key == b.key && a.t < b.t); });
    }
    // per edge of each: the triangle beyond it, or -1 where there are more than two
    std::vector<label> beyond(3*nW, -1), beyondEdge(3*nW, -1);
    for( size_t i = 0, j; i < uses.size(); i = j )
    {
        for( j = i; j < uses.size() && uses[j].key == uses[i].key; ) ++j;
        if( j - i != 2 ) continue;
        for( size_t a = i; a < j; ++a )
        {
            const label m = number[uses[a].t];
            const use& o = uses[a == i ? i + 1 : i];
            if( m >= 0 ) { beyond[3*m + uses[a].k] = o.t; beyondEdge[3*m + uses[a].k] = o.k; }
        }
    }

    // ---- pieces of wall, and which are taken over: rather one that ends at edges of the part than one whose end lies in
    // the middle of a wall (its cap then stands flush with the part), rather a small one than a large
    std::vector<label> up(nW);
    for( label i = 0; i < nW; ++i ) up[i] = i;
    for( label i = 0; i < nW; ++i ) for( label k = 0; k < 3; ++k )
        if( beyond[3*i + k] >= 0 && number[beyond[3*i + k]] >= 0 ) joined(up, i, number[beyond[3*i + k]]);
    struct part { label first; scalar area = 0, rim = 0, rough = 0, largest = 0; bool core = false; std::vector<label> of; };
    std::map<label, part> pieces;
    for( label i = 0; i < nW; ++i )
    {
        part& p = pieces[rootOf(up, i)];
        p.first = p.of.empty() || w[i].area > w[p.first].area ? i : p.first;
        p.of.push_back(i);
        p.area += w[i].area;
        p.core = p.core || w[i].core;
        for( label k = 0; k < 3; ++k )
        {
            const label b = beyond[3*i + k];
            if( b >= 0 && number[b] >= 0 ) continue;
            const scalar l = mag(pts[tri[w[i].t][(k + 1) % 3]] - pts[tri[w[i].t][k]]);
            p.rim += l;
            if( b >= 0 && indexOf[origin(b)] >= 0 && (normalOf(b) & normalOf(w[i].t)) > 0.87 ) p.rough += l;
        }
    }
    std::vector<const part*> order;
    for( const auto& p : pieces ) if( p.second.core ) order.push_back(&p.second);
    std::stable_sort(order.begin(), order.end(), [](const part* a, const part* b)
    {
        const label x = label(5*a->rough/max(a->rim, VSMALL)), y = label(5*b->rough/max(b->rim, VSMALL));
        return x < y || (x == y && a->area < b->area);
    });
    struct sheet { std::vector<label> of; scalar area = 0; vector mean = vector::zero; bool faceItself = false; };
    std::vector<sheet> sheets;
    std::vector<label> in(nW, -1);
    std::vector<char> unseen(nW, 0);                // in a gap that is left as it is: no cell sees it
    for( const part* p : order )
    {
        for( label s0 = -1; s0 < label(p->of.size()); ++s0 )
        {
            const label start = s0 < 0 ? p->first : p->of[s0];
            const label id = label(sheets.size());
            const auto covered = [&](const label i) { const label o = number[w[i].opposite]; return o >= 0 && in[o] >= 0 ? in[o] : label(-1); };
            if( in[start] != -1 || covered(start) >= 0 ) continue;
            sheet sh;
            std::vector<label> queue(1, start);
            for( size_t q = 0; q < queue.size(); ++q )
            {
                const label i = queue[q];
                if( in[i] != -1 ) continue;
                const label c = covered(i);
                if( c >= 0 ) { if( c == id ) sh.faceItself = true; continue; }
                in[i] = id; sh.of.push_back(i); sh.area += w[i].area; sh.mean += w[i].area*normalOf(w[i].t);
                for( label k = 0; k < 3; ++k )
                {
                    const label b = beyond[3*i + k];
                    if( b >= 0 && number[b] >= 0 && in[number[b]] == -1 ) queue.push_back(number[b]);
                }
            }
            // (left over between others, or not worth a cap: a strip less than half a cell wide, of which no cell sees
            // anything. A bolt as thick as its hole has hundreds, where the facets of the two are in and out of each other)
            scalar rim = 0;
            for( const label i : sh.of ) for( label k = 0; k < 3; ++k )
            {
                const label b = beyond[3*i + k];
                if( b < 0 || number[b] < 0 || in[number[b]] != id ) rim += mag(pts[tri[w[i].t][(k + 1) % 3]] - pts[tri[w[i].t][k]]);
            }
            if( sh.area < 0.25*sqr(w[start].limit) || 2*sh.area < 0.5*w[start].limit*rim ) {  for( const label i : sh.of ) unseen[i] = 1;  for( const label i : sh.of ) in[i] = -2; continue; }
            // A hole narrower than a cell faces itself. Half of it goes over to the other half, all the same way: each
            // point along its own normal, they would pass through one another.
            if( sh.faceItself && mag(sh.mean) > 0.3*sh.area )
            {
                sh.mean /= mag(sh.mean);
                std::vector<label> keep;
                for( const label i : sh.of ) if( (normalOf(w[i].t) & sh.mean) > 0.05 ) keep.push_back(i); else in[i] = -2;
                sh.of.swap(keep);
            }
            else sh.faceItself = false;
            if( sh.of.empty() ) continue;
            sheets.push_back(sh);
        }
    }
    if( sheets.empty() ) return 0;
    const auto inside = [&](const label i, const label k)
    {
        const label b = beyond[3*i + k];
        return b >= 0 && number[b] >= 0 && in[number[b]] == in[i];
    };

    // ---- An even end. Where a sheet ends in the middle of a wall, its end went from triangle to triangle in teeth up to
    // half a cell high, and the cap across the gap had them all the way: a cell there got ten skewed faces. The teeth are
    // left out, and the points at the end slide along the wall until it runs smooth. They stay in the plane of the facets
    // round them, or on the crease between two: the wall itself is not changed.
    {
        const auto goesOn = [&](const label i, const label k)
        {
            const label b = beyond[3*i + k];
            return b >= 0 && indexOf[origin(b)] >= 0 && (normalOf(b) & normalOf(w[i].t)) > 0.87;
        };
        for( label pass = 0; pass < 2; ++pass )
        {
            std::vector<char> tooth(nW, 0);
            for( const sheet& sh : sheets )
            {
                std::vector<label> teeth;
                scalar area = 0;
                for( const label i : sh.of )
                {
                    if( !parts.count(origin(w[i].t)) ) continue;    // (a facet of the part, not one made above)
                    label nEnd = 0, nOn = 0;
                    for( label k = 0; k < 3; ++k ) if( !inside(i, k) ) { ++nEnd; if( goesOn(i, k) ) ++nOn; }
                    if( nEnd < 2 || nOn < 2 ) continue;
                    teeth.push_back(i);
                    area += w[i].area;
                }
                if( area < 0.3*sh.area ) for( const label i : teeth ) tooth[i] = 1;
            }
            for( sheet& sh : sheets )
            {
                std::vector<label> keep;
                for( const label i : sh.of ) if( tooth[i] ) { in[i] = -2; sh.area -= w[i].area; } else keep.push_back(i);
                sh.of.swap(keep);
            }
        }

        // (points of the ends with one before and one after them)
        struct slider { label before = -1, after = -1, n = 0; std::vector<label> of; vector normal = vector::zero, along = vector::zero; };
        std::map<label, slider> ends;
        for( label i = 0; i < nW; ++i )
        {
            if( in[i] < 0 ) continue;
            for( label k = 0; k < 3; ++k )
            {
                if( inside(i, k) ) continue;
                const label a = tri[w[i].t][k], b = tri[w[i].t][(k + 1) % 3];
                slider& x = ends[a];
                slider& y = ends[b];
                ++x.n; x.after = b;
                ++y.n; y.before = a;
            }
        }
        std::vector<char> asked(pts.size(), 0);
        for( const auto& e : ends ) asked[e.first] = 1;
        {
            std::vector<std::vector<std::pair<label, label>>> mine(nT);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nT) schedule(static)
            # endif
            for( label t = 0; t < label(tri.size()); ++t )
            {
                # ifdef USE_OMP
                const int me = omp_get_thread_num();
                # else
                const int me = 0;
                # endif
                for( label k = 0; k < 3; ++k ) if( asked[tri[t][k]] ) mine[me].push_back(std::make_pair(tri[t][k], t));
            }
            for( const auto& l : mine ) for( const auto& p : l ) ends[p.first].of.push_back(p.second);
        }
        // (of any triangle, in the gap or not)
        const auto facing = [&](const label t) -> vector
        {
            const labelledTri& f = surf[origin(t)];
            const pointField& sp = surf.points();
            const vector m = (sp[f[1]] - sp[f[0]]) ^ (sp[f[2]] - sp[f[0]]);
            return mag(m) > VSMALL ? vector(m/mag(m)) : vector::zero;
        };
        std::vector<std::pair<label, slider*>> slide;
        for( auto& e : ends )
        {
            slider& s1 = e.second;
            if( s1.n != 2 || s1.before < 0 || s1.after < 0 ) continue;
            vector n[2] = {vector::zero, vector::zero};
            label region[2] = {-1, -1};
            bool fixed = false;
            for( const label t : s1.of )
            {
                if( areaOf(t) <= VSMALL ) { fixed = true; break; }
                const vector m = facing(t);
                if( m == vector::zero ) { fixed = true; break; }
                label g = 0;
                while( g < 2 && region[g] >= 0 && (n[g] & m) < 1 - 1e-9 ) ++g;
                if( g == 2 || (region[g] >= 0 && region[g] != tri[t].region()) ) { fixed = true; break; }
                if( region[g] < 0 ) { region[g] = tri[t].region(); n[g] = m; }
            }
            if( fixed ) continue;
            s1.normal = n[0];
            if( region[1] >= 0 ) { s1.along = n[0] ^ n[1]; if( mag(s1.along) < 1e-3 ) continue; s1.along /= mag(s1.along); }
            slide.push_back(std::make_pair(e.first, &s1));
        }
        // (how high each triangle round a point stands on its longest side, the way it faced at first)
        std::unordered_map<label, vector> faced;
        for( const auto& e : slide ) for( const label t : e.second->of ) faced[t] = facing(t);
        const auto heightOf = [&](const label t)
        {
            const labelledTri& f = tri[t];
            return (((pts[f[1]] - pts[f[0]]) ^ (pts[f[2]] - pts[f[0]])) & faced[t])/max(longestOf(t), VSMALL);
        };
        std::unordered_map<label, scalar> atFirst;
        for( const auto& e : slide ) for( const label t : e.second->of ) atFirst[t] = heightOf(t);
        for( label pass = 0; pass < 20; ++pass )
            for( const auto& e : slide )
            {
                const slider& s1 = *e.second;
                const point x = pts[e.first];
                vector d = 0.5*(0.5*(pts[s1.before] + pts[s1.after]) - x);
                d = s1.along != vector::zero ? vector((d & s1.along)*s1.along) : vector(d - (d & s1.normal)*s1.normal);
                // (no triangle round it turned over or squeezed flat: a shorter way, then, or none)
                bool good = false;
                for( label part = 0; part < 3 && !good; ++part, d *= 0.5 )
                {
                    pts[e.first] = x + d;
                    good = true;
                    for( const label t : s1.of ) if( heightOf(t) < 0.25*atFirst[t] ) { good = false; break; }
                }
                if( !good ) pts[e.first] = x;
            }
    }

    // ---- the points of each sheet, one for all triangles that hang together at it
    std::vector<label> corner(3*nW);
    for( label i = 0; i < 3*nW; ++i ) corner[i] = i;
    for( label i = 0; i < nW; ++i )
    {
        if( in[i] < 0 ) continue;
        for( label k = 0; k < 3; ++k )
        {
            if( !inside(i, k) ) continue;
            const label j = number[beyond[3*i + k]];
            for( label a = 0; a < 2; ++a )
            {
                const label v = tri[w[i].t][(k + a) % 3];
                for( label c = 0; c < 3; ++c ) if( tri[w[j].t][c] == v ) joined(corner, 3*i + (k + a) % 3, 3*j + c);
            }
        }
    }
    struct moved { label v, first, n = 0; vector d = vector::zero, aside = vector::zero; bool rim = false; point to; label id = -1; };
    std::vector<moved> over;
    std::vector<label> overOf(3*nW, -1);
    for( label i = 0; i < 3*nW; ++i )
    {
        if( in[i/3] < 0 ) continue;
        const label r = rootOf(corner, i);
        if( overOf[r] < 0 ) { overOf[r] = label(over.size()); moved m; m.v = tri[w[i/3].t][i % 3]; over.push_back(m); }
        overOf[i] = overOf[r];
    }
    std::vector<std::vector<label>> cornersOf(over.size());
    for( label i = 0; i < 3*nW; ++i )
    {
        if( overOf[i] < 0 || in[i/3] < 0 ) continue;
        moved& m = over[overOf[i]];
        ++m.n;
        cornersOf[overOf[i]].push_back(i);
        const labelledTri& f = tri[w[i/3].t];
        const vector a = pts[f[(i % 3 + 1) % 3]] - pts[f[i % 3]], b = pts[f[(i % 3 + 2) % 3]] - pts[f[i % 3]];
        const scalar angle = std::acos(max(scalar(-1), min(scalar(1), (a & b)/max(mag(a)*mag(b), VSMALL))));
        m.d += angle*normalOf(w[i/3].t);
        // (the wall beyond the edge looks into the gap: the cap goes a little into it, and not along it)
        for( const label k : {i % 3, (i % 3 + 2) % 3} )
        {
            if( inside(i/3, k) ) continue;
            m.rim = true;
            const label o = beyond[3*(i/3) + k];
            if( o >= 0 && indexOf[origin(o)] >= 0 && (normalOf(o) & normalOf(w[i/3].t)) > 0.2 && (normalOf(o) & normalOf(w[i/3].t)) < 0.87 )
                m.aside -= 0.1*w[i/3].limit*normalOf(o);
        }
    }
    label nMissed = 0, nNearest = 0;
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nT) schedule(dynamic, 64) reduction(+ : nMissed, nNearest)
    # endif
    for( label i = 0; i < label(over.size()); ++i )
    {
        moved& m = over[i];
        const sheet& sh = sheets[in[cornersOf[i][0]/3]];
        m.d = sh.faceItself ? sh.mean : vector(m.d/max(mag(m.d), VSMALL));
        scalar length = -1, into = GREAT, limit = 0;
        for( const label c : cornersOf[i] )
        {
            const wall& r = w[c/3];
            limit = max(limit, r.limit);
            const point x = pts[m.v] + 0.05*(centre(r.t) - pts[m.v]);
            scalar l, back;
            if( walls.along(x, m.d, 2.5*max(on[origin(r.t)], r.limit), true, l) < 0 ) continue;
            length = max(length, l);
            into = min(into, 0.2*r.limit);
            if( walls.along(x + l*m.d, m.d, 0.5*r.limit, false, back) >= 0 ) into = min(into, 0.5*back);
        }
        // No wall straight ahead: it ends before that (a bolt in its hole). To the nearest place on it, then: straight on,
        // the corner of the filling would stand out into the flow.
        if( length < 0 && !sh.faceItself )
        {
            scalar least = GREAT;
            point to = pts[m.v];
            for( const label c : cornersOf[i] )
            {
                const wall& r = w[c/3];
                const label t0 = origin(r.t);
                const point x = pts[m.v] + 0.05*(centre(r.t) - pts[m.v]);
                point q;
                if( walls.ahead(x, normalOf(r.t), 2*max(on[t0], r.limit), sd.piece[t0], false, q, true) < 0 ) continue;
                const scalar l = mag(q - pts[m.v]);
                if( l < least && l > VSMALL ) { least = l; to = q + (0.2*r.limit/l)*(q - pts[m.v]); }
            }
            if( least < GREAT ) { ++nNearest; m.to = to; continue; }
        }
        if( length < 0 )
        {
            ++nMissed;
            for( const label c : cornersOf[i] )
                length = max(length, 1.1*w[c/3].widest/max(scalar(0.4), m.d & normalOf(w[c/3].t)));
            into = 0.2*limit;
        }
        m.to = pts[m.v] + (length + max(into, 1e-3*limit))*m.d + m.aside;
    }

    // ---- the new surface
    const label nPtsOld = label(pts.size());
    for( moved& m : over )
    {
        // (all round it goes over: the point itself)
        if( !m.rim && m.n == degree[m.v] ) m.id = m.v;
        else { m.id = label(pts.size()); pts.push_back(m.to); }
    }
    const std::vector<point> was(pts.begin(), pts.begin() + nPtsOld);
    struct mouthEdge { label i, k, a, b, a1, b1; };
    std::vector<mouthEdge> rim;
    for( label i = 0; i < nW; ++i )
    {
        if( in[i] < 0 ) continue;
        for( label k = 0; k < 3; ++k )
            if( !inside(i, k) )
                rim.push_back(mouthEdge{i, k, tri[w[i].t][k], tri[w[i].t][(k + 1) % 3], over[overOf[3*i + k]].id, over[overOf[3*i + (k + 1) % 3]].id});
    }
    for( const moved& m : over ) pts[m.id] = m.to;
    sealing& done = lastSealed();
    std::vector<std::pair<point, point>> filled;            // the boxes of what is filled
    for( label i = 0; i < nW; ++i )
    {
        if( in[i] < 0 ) continue;
        labelledTri& f = tri[w[i].t];
        point lo(GREAT, GREAT, GREAT), hi(-GREAT, -GREAT, -GREAT);
        for( label k = 0; k < 3; ++k )
        {
            const moved& m = over[overOf[3*i + k]];
            lo = min(lo, min(was[m.v], m.to)); hi = max(hi, max(was[m.v], m.to));
        }
        filled.push_back(std::make_pair(lo, hi));
        for( label k = 0; k < 3; ++k ) f[k] = over[overOf[3*i + k]].id;
    }
    for( const mouthEdge& e : rim )
    {
        const label o = origin(w[e.i].t), region = tri[w[e.i].t].region();
        const bool one = magSqr(pts[e.a] - pts[e.b1]) < magSqr(pts[e.b] - pts[e.a1]);
        tri.push_back(one ? labelledTri(e.a, e.b, e.b1, region) : labelledTri(e.a, e.b, e.a1, region)); from.push_back(o);
        tri.push_back(one ? labelledTri(e.a, e.b1, e.a1, region) : labelledTri(e.b, e.b1, e.a1, region)); from.push_back(o);
    }

    // ---- what was sealed, for the log and the check of the mesh
    {
        std::vector<sealedPlace> list(sheets.size());
        std::vector<std::map<std::pair<label, label>, scalar>> between(sheets.size());
        for( label i = 0; i < nW; ++i )
        {
            if( in[i] < 0 ) continue;
            sealedPlace& p = list[in[i]];
            if( !w[i].touch ) { p.least = min(p.least, w[i].least); p.widest = max(p.widest, w[i].widest); }
            p.limit = max(p.limit, w[i].limit);
            p.cell = max(p.cell, min(there[origin(w[i].t)], there[origin(w[i].opposite)]));
            p.area += w[i].area; ++p.n;
            between[in[i]][std::make_pair(tri[w[i].t].region(), tri[w[i].opposite].region())] += w[i].area;
            if( sd.piece[origin(w[i].t)] == sd.piece[origin(w[i].opposite)] ) p.itself = true;
        }
        for( const mouthEdge& e : rim )
        {
            // (not between two pieces of one gap)
            const label b = beyond[3*e.i + e.k];
            if( b >= 0 && number[b] >= 0 ) continue;
            const vector along = was[e.b] - was[e.a];
            const labelledTri& f = surf[origin(w[e.i].t)];
            point c = (surf.points()[f[0]] + surf.points()[f[1]] + surf.points()[f[2]])/3.0;
            vector into = c - was[e.a];
            into -= along*((into & along)/max(magSqr(along), VSMALL));
            // (the triangle lies on the left of its edge, whichever way it faces)
            into = normalised(vector(into));
            list[in[e.i]].mouths.push_back(sealedPlace::mouth{0.25*(pts[e.a] + pts[e.b] + pts[e.a1] + pts[e.b1]), into, mag(along)});
        }
        for( label i = 0; i < label(list.size()); ++i )
        {
            sealedPlace& p = list[i];
            scalar most = -1;
            for( const auto& b : between[i] ) if( b.second > most )
            {
                most = b.second;
                p.from = surf.patches()[b.first.first].name(); p.to = surf.patches()[b.first.second].name();
            }
            // (two hundred along each are enough)
            const size_t step = p.mouths.size()/200 + 1;
            if( step > 1 )
            {
                std::vector<sealedPlace::mouth> some;
                for( size_t k = 0; k < p.mouths.size(); ++k )
                    if( k % step == 0 ) some.push_back(p.mouths[k]); else some.back().length += p.mouths[k].length;
                p.mouths.swap(some);
            }
            if( p.least >= GREAT ) p.least = 0;                 // (only touching)
            done.places.push_back(p);
        }
    }

    // ---- triangles that a part has grown over itself: a point next to one of them asks whether it lies in the part
    {
        const std::vector<char> old(done.flags);
        done.flags.assign(tri.size(), 0);
        for( label t = 0; t < label(tri.size()); ++t )
            if( origin(t) < label(old.size()) && t < nOld + label(from.size()) - label(2*rim.size()) ) done.flags[t] = old[origin(t)];
        for( label i = 0; i < nW; ++i )
        {
            const label o = number[w[i].opposite];
            if( in[i] >= 0 || (w[i].whole && ((o >= 0 && in[o] >= 0) || unseen[i] || (o >= 0 && unseen[o]))) ) done.flags[w[i].t] |= 2;
        }
        // (a cap between two pieces of one gap)
        const label first = label(tri.size() - 2*rim.size());
        for( size_t e = 0; e < rim.size(); ++e )
        {
            const label b = beyond[3*rim[e].i + rim[e].k];
            const char kind = b >= 0 && number[b] >= 0 ? 4 | 2 : 4;
            done.flags[first + 2*e] = done.flags[first + 2*e + 1] = kind;
        }
    }
    {
        std::vector<char> self(sd.nPieces, 0);
        bool any = false;
        for( label i = 0; i < nW; ++i )
            if( in[i] >= 0 && sd.piece[origin(w[i].t)] == sd.piece[origin(w[i].opposite)] ) { self[sd.piece[origin(w[i].t)]] = 1; any = true; }
        if( any )
        {
            scalar h = 0;
            for( const wall& r : w ) h = max(h, r.limit);
            std::unordered_map<bits, char> cells;
            const auto place = [&](const long i, const long j, const long k)
            { return (static_cast<bits>(i) & 0x1fffffULL) << 42 | (static_cast<bits>(j) & 0x1fffffULL) << 21 | (static_cast<bits>(k) & 0x1fffffULL); };
            const auto each = [&](const point& lo, const point& hi, const long most, const auto& f) -> bool
            {
                long a[3], b[3];
                for( direction d = 0; d < 3; ++d ) { a[d] = long(std::floor(lo[d]/h)); b[d] = long(std::floor(hi[d]/h)); }
                if( (b[0] - a[0] + 1)*(b[1] - a[1] + 1)*(b[2] - a[2] + 1) > most ) return true;
                for( long i = a[0]; i <= b[0]; ++i ) for( long j = a[1]; j <= b[1]; ++j ) for( long k = a[2]; k <= b[2]; ++k )
                    if( f(place(i, j, k)) ) return true;
                return false;
            };
            const vector m(0.5*h, 0.5*h, 0.5*h);
            for( const auto& b : filled ) each(b.first - m, b.second + m, 1000000, [&](const bits k) { cells[k] = 1; return false; });
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nT) schedule(static)
            # endif
            for( label t = 0; t < label(tri.size()); ++t )
            {
                if( !self[sd.piece[origin(t)]] ) continue;
                const point lo = min(pts[tri[t][0]], min(pts[tri[t][1]], pts[tri[t][2]])), hi = max(pts[tri[t][0]], max(pts[tri[t][1]], pts[tri[t][2]]));
                if( each(lo, hi, 4096, [&](const bits k) { return cells.count(k) > 0; }) ) done.flags[t] |= 1;
            }
        }
    }

    // ---- back into the surface
    {
        triSurfModifier change(surf);
        pointField& p = change.pointsAccess();
        p.setSize(pts.size());
        LongList<labelledTri>& f = change.facetsAccess();
        f.setSize(tri.size());
        # ifdef USE_OMP
        # pragma omp parallel num_threads(nT)
        # endif
        {
            # ifdef USE_OMP
            # pragma omp for schedule(static)
            # endif
            for( label i = 0; i < label(pts.size()); ++i ) p[i] = pts[i];
            # ifdef USE_OMP
            # pragma omp for schedule(static)
            # endif
            for( label t = 0; t < label(tri.size()); ++t ) f[t] = tri[t];
        }
        // the sharp edges given with the surface, where they were divided
        if( surf.featureEdges().size() && !middle.empty() )
        {
            edgeLongList& e = change.featureEdgesAccess();
            for( label i = 0; i < e.size(); ++i )
            {
                auto m = middle.find(keyOf(e[i].start(), e[i].end()));
                while( m != middle.end() )
                {
                    e.append(edge(m->second, e[i].end()));
                    e[i] = edge(e[i].start(), m->second);
                    m = middle.find(keyOf(e[i].start(), e[i].end()));
                }
            }
        }
        DynList<label> subsets;
        surf.facetSubsetIndices(subsets);
        if( subsets.size() )
            for( label t = nOld; t < label(tri.size()); ++t )
            {
                DynList<label> of;
                surf.facetInSubsets(origin(t), of);
                forAll(of, i) surf.addFacetToSubset(of[i], t);
            }
        surf.clearAddressing();
        surf.clearGeometry();
    }
    label nSealed = 0;
    for( const sheet& sh : sheets ) nSealed += label(sh.of.size());
    done.triangles += nSealed;
    if( full )
        Info<< "Narrow gaps: large triangles were divided into " << nMade << " more where a gap to be sealed ends, and no further" << endl;
    if( std::getenv("CFMESH_TRACE_GAPS") )
        Info<< "Narrow gaps: sealing: " << nW << " triangles face such a gap, " << label(pieces.size()) << " pieces of wall, " << nSealed
            << " triangles taken over in " << label(sheets.size()) << " places, " << nMade << " made by dividing, " << label(2*rim.size())
            << " in the caps, " << nMissed << " of " << label(over.size()) << " points with no wall straight ahead" << endl;
    kept.stamp = 0;
    if( found.stamp && !subsetsNow.size() )
    {
        kept.p.resize(surf.points().size());
        copyOf(surf.points(), kept.p);
        kept.f.resize(surf.size());
        copyOf(tri, kept.f);
        kept.e.resize(surf.featureEdges().size());
        copyOf(surf.featureEdges(), kept.e);
        kept.done = lastSealed();
        kept.n = nSealed;
        kept.stamp = found.stamp;
    }
    return nSealed;
}


void narrowGaps::reportSealed(const polyMeshGen* mesh)
{
    sealing& done = lastSealed();
    if( done.places.empty() ) return;
    const auto neat = [](const scalar x) { char text[32]; snprintf(text, sizeof(text), "%.4g", double(x)); return word(text, false); };
    const label nPlaces = label(done.places.size());

    // ---- which mouths lie in the flow: the mesh has wall within a cell and a half of them
    if( mesh )
    {
        scalar g = 0;
        std::vector<std::pair<label, label>> all;
        for( label i = 0; i < nPlaces; ++i )
        {
            g = max(g, 1.5*done.places[i].cell);
            for( label k = 0; k < label(done.places[i].mouths.size()); ++k ) all.push_back(std::make_pair(i, k));
        }
        std::unordered_map<bits, std::vector<label>> bins;
        const auto place = [&](const long i, const long j, const long k)
        { return (static_cast<bits>(i) & 0x1fffffULL) << 42 | (static_cast<bits>(j) & 0x1fffffULL) << 21 | (static_cast<bits>(k) & 0x1fffffULL); };
        const auto mouthOf = [&](const label i) -> const sealedPlace::mouth& { return done.places[all[i].first].mouths[all[i].second]; };
        for( label i = 0; i < label(all.size()); ++i )
        {
            const point& x = mouthOf(i).at;
            const long a = long(std::floor(x.x()/g)), b = long(std::floor(x.y()/g)), c = long(std::floor(x.z()/g));
            for( long u = a - 1; u <= a + 1; ++u ) for( long v = b - 1; v <= b + 1; ++v ) for( long w = c - 1; w <= c + 1; ++w )
                bins[place(u, v, w)].push_back(i);
        }
        std::vector<char> wet(all.size(), 0);
        const pointFieldPMG& pts = mesh->points();
        const faceListPMG& faces = mesh->faces();
        const label first = mesh->nInternalFaces(), nFaces = faces.size();
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static, 4096)
        # endif
        for( label f = first; f < nFaces; ++f )
        {
            const face& q = faces[f];
            if( q.size() < 3 ) continue;
            point c = point::zero;
            forAll(q, k) c += pts[q[k]];
            c /= scalar(q.size());
            const auto b = bins.find(place(long(std::floor(c.x()/g)), long(std::floor(c.y()/g)), long(std::floor(c.z()/g))));
            if( b == bins.end() ) continue;
            for( const label i : b->second )
                if( magSqr(mouthOf(i).at - c) < sqr(1.5*done.places[all[i].first].cell) )
                {
                    # ifdef USE_OMP
                    # pragma omp atomic write
                    # endif
                    wet[i] = 1;
                }
        }
        // From a mouth in the flow into the gap: how far is it to the flow again? (Not from places next to one another
        // round a corner of the end: the way goes in, within 30 degrees.) A gap that comes out within ten times its width
        // is one that flow goes through, a blade's tip clearance, the slot of a flap. A clearance round a shaft or a bolt is
        // far longer, and lets next to nothing pass.
        std::vector<label> start(nPlaces + 1, 0);
        for( const auto& a : all ) ++start[a.first + 1];
        for( label i = 0; i < nPlaces; ++i ) start[i + 1] += start[i];
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 1)
        # endif
        for( label i = 0; i < nPlaces; ++i )
        {
            sealedPlace& p = done.places[i];
            // (the end of a gap in the middle of a wall is jagged: the way in is that of the stretch around)
            std::vector<vector> into(start[i + 1] - start[i], vector::zero);
            for( label a = start[i]; a < start[i + 1]; ++a )
                for( label b = start[i]; b < start[i + 1]; ++b )
                    if( magSqr(mouthOf(a).at - mouthOf(b).at) <= sqr(2*p.cell) ) into[a - start[i]] += mouthOf(b).length*mouthOf(b).into;
            for( vector& v : into ) v /= max(mag(v), VSMALL);
            scalar open = 0, through = 0, sum = 0;
            for( label a = start[i]; a < start[i + 1]; ++a )
            {
                if( !wet[a] ) continue;
                const sealedPlace::mouth& m = mouthOf(a);
                open += m.length;
                scalar least = GREAT;
                for( label b = start[i]; b < start[i + 1]; ++b )
                {
                    // (one whose way in goes the same way lies beside it, not beyond)
                    if( !wet[b] || b == a || (into[a - start[i]] & into[b - start[i]]) > 0.3 ) continue;
                    const vector d = mouthOf(b).at - m.at;
                    const scalar l = mag(d);
                    if( l < least && (d & into[a - start[i]]) > 0.85*l ) least = l;
                }
                if( least < GREAT ) { through += m.length; sum += m.length*least; }
            }
            p.openLength = open;
            p.depth = through > 0.25*open ? sum/through : scalar(0);
            p.passage = p.depth > 0 && p.depth < 10*p.least;
        }
    }

    std::vector<const sealedPlace*> list;
    scalar area = 0;
    label nPassages = 0;
    for( const sealedPlace& p : done.places ) { list.push_back(&p); area += p.area; if( p.passage ) ++nPassages; }
    std::stable_sort(list.begin(), list.end(), [](const sealedPlace* a, const sealedPlace* b)
        { return a->passage != b->passage ? a->passage : a->area > b->area; });
    const auto where = [&](const sealedPlace& p) -> point { return p.mouths.empty() ? point::zero : p.mouths[p.mouths.size()/2].at; };
    if( !mesh )
    {
        Info<< "Sealed gaps: " << nPlaces << " places where walls face each other across a gap that the cells do not fit into were filled, "
            << neat(area) << " m2 of wall in all (narrowGaps/seal no leaves them open)" << endl;
        // by the patches, the largest first
        struct sum { label n = 0; scalar area = 0, least = GREAT, widest = 0; point at; };
        std::map<std::pair<word, word>, sum> pairs;
        for( const sealedPlace* p : list )
        {
            sum& s = pairs[p->from < p->to ? std::make_pair(p->from, p->to) : std::make_pair(p->to, p->from)];
            if( !s.n ) s.at = where(*p);
            ++s.n; s.area += p->area; s.least = min(s.least, p->least); s.widest = max(s.widest, p->widest);
        }
        std::vector<std::pair<std::pair<word, word>, sum>> by(pairs.begin(), pairs.end());
        std::stable_sort(by.begin(), by.end(), [](const std::pair<std::pair<word, word>, sum>& a, const std::pair<std::pair<word, word>, sum>& b)
            { return a.second.area > b.second.area; });
        label shown = 0;
        for( const auto& b : by )
        {
            if( ++shown > 30 ) { Info<< "Sealed gaps: and between " << label(by.size()) - 30 << " more pairs of patches" << endl; break; }
            Info<< "Sealed gaps: " << b.first.first << " and " << b.first.second << ": " << b.second.n << (b.second.n == 1 ? " place, " : " places, ")
                << neat(b.second.least) << " to " << neat(b.second.widest) << " m wide, " << neat(b.second.area) << " m2, one at ("
                << neat(b.second.at.x()) << " " << neat(b.second.at.y()) << " " << neat(b.second.at.z()) << ")" << endl;
        }
        return;
    }
    if( nPassages )
    {
        Info<< "Sealed gaps: WARNING: flow would go through " << nPassages << " of the " << nPlaces << " gaps that were sealed. Give the walls"
            << " there cells small enough (narrowGaps/maxLevels, maxAddedCells, or a smaller smallest cell), or set narrowGaps/seal yes"
            << " if they are meant to be closed" << endl;
        for( label i = 0; i < min(nPassages, label(10)); ++i )
            Info<< "Sealed gaps: closed to the flow between " << list[i]->from << " and " << list[i]->to << ", " << neat(list[i]->least) << " to "
                << neat(list[i]->widest) << " m wide, " << neat(list[i]->depth) << " m through, at (" << neat(where(*list[i]).x()) << " "
                << neat(where(*list[i]).y()) << " " << neat(where(*list[i]).z()) << ")" << endl;
    }
    std::string json = "[";
    for( label i = 0; i < min(nPlaces, label(500)); ++i )
    {
        const sealedPlace& p = *list[i];
        const point x = where(p);
        json += std::string(i ? ",\n    " : "\n    ") + "{\"from\": " + runSummary::quoted(p.from) + ", \"to\": " + runSummary::quoted(p.to)
            + ", \"narrowest\": " + neat(p.least) + ", \"widest\": " + neat(p.widest) + ", \"cells\": " + neat(p.limit) + ", \"area\": " + neat(p.area)
            + ", \"through\": " + neat(p.depth) + ", \"openLength\": " + neat(p.openLength) + ", \"passage\": " + (p.passage ? "true" : "false")
            + ", \"at\": [" + neat(x.x()) + ", " + neat(x.y()) + ", " + neat(x.z()) + "]}";
    }
    runSummary::setJson("sealedGapList", json + "]");
    runSummary::set("sealedGaps", double(nPlaces));
    runSummary::set("sealedGapArea", double(area));
    runSummary::set("sealedPassages", double(nPassages));
}

} // End namespace Foam
