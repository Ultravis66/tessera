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
#include "cutCellMesher.H"
#include "wallsAhead.H"
#include "triSurf.H"
#include "triSurfModifier.H"
#include "threadBudget.H"
#include "parallelLists.H"
#include "scopeTimer.H"
#include "runSummary.H"

#include <unordered_map>
#include <algorithm>
#include <cstdlib>
#include <array>
#include <cmath>
#include <cstring>
#include <map>

namespace Foam
{

namespace
{

inline unsigned long long mixed(unsigned long long x)
{
    x ^= x >> 33; x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL;
    return x ^ (x >> 33);
}

inline unsigned long long bitsOf(const double v)
{
    unsigned long long b;
    std::memcpy(&b, &v, sizeof(b));
    return b;
}

// a sum over the entries, each with its place: the same in any order
template<class List>
unsigned long long stampOf(const List& l)
{
    unsigned long long s = 0;
    const label n = label(l.size());
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static) reduction(+ : s) if( n >= 16384 )
    # endif
    for( label i = 0; i < n; ++i ) s += mixed(bitsOf(double(l[i])) + 0x9e3779b97f4a7c15ULL*(i + 1));
    return s;
}

} // End anonymous namespace


narrowGaps::settings narrowGaps::read(const dictionary& meshDict, const scalar smallest)
{
    settings s;
    s.smallest = smallest;
    // schema-path: gaps = /narrowGaps
    const dictionary gaps = meshDict.subOrEmptyDict("narrowGaps");
    // (Snapped walls lie at the cells that no wall crosses: of a gap three cells wide one row is left, or none. So more
    // cells are asked for, and a gap is sealed sooner.)
    const bool cut = cutCellMesher::enabled(meshDict);
    s.below = gaps.lookupOrDefault<scalar>("narrowerThan", cut ? 1 : 3);
    s.cells = max(s.below, gaps.lookupOrDefault<scalar>("cellsAcross", cut ? 2 : 4));
    s.sealCells = gaps.lookupOrDefault<scalar>("sealNarrowerThan", cut ? 1 : 3);
    s.levels = gaps.lookupOrDefault<label>("maxLevels", 4);
    s.share = gaps.lookupOrDefault<scalar>("maxAddedCells", 0.5);
    s.seal = gaps.lookupOrDefault<bool>("seal", true);
    s.sealBelow = gaps.lookupOrDefault<scalar>("sealBelow", 0);
    s.open = gaps.lookupOrDefault<wordList>("neverSeal", wordList());
    if( s.below < 0 || s.levels < 0 || s.share < 0 || s.sealBelow < 0 || s.sealCells < 0 )
        FatalErrorInFunction << "narrowGaps: narrowerThan, maxLevels, maxAddedCells, sealNarrowerThan and sealBelow must not be negative (they are "
            << s.below << ", " << s.levels << ", " << s.share << ", " << s.sealCells << " and " << s.sealBelow << ")" << exit(FatalError);
    return s;
}


unsigned long long narrowGaps::stamp(const triSurf& surf)
{
    const pointField& p = surf.points();
    unsigned long long s = mixed(p.size()) + mixed(surf.size() + 7);
    # ifdef USE_OMP
    # pragma omp parallel num_threads(threadBudget::requested())
    # endif
    {
        # ifdef USE_OMP
        # pragma omp for schedule(static) reduction(+ : s)
        # endif
        forAll(p, i)
            s += mixed(bitsOf(p[i].x()) + 0x9e3779b97f4a7c15ULL*(3*i + 1))
               + mixed(bitsOf(p[i].y()) + 0x9e3779b97f4a7c15ULL*(3*i + 2))
               + mixed(bitsOf(p[i].z()) + 0x9e3779b97f4a7c15ULL*(3*i + 3));
        # ifdef USE_OMP
        # pragma omp for schedule(static) reduction(+ : s)
        # endif
        forAll(surf, t)
        {
            const labelledTri& f = surf[t];
            s += mixed(mixed(mixed(mixed(f[0] + 1) + f[1]) + f[2]) + f.region() + 0xd6e8feb86659fd93ULL*(t + 1));
        }
    }
    return s;
}


void narrowGaps::fluidSides(const triSurf& surf, sides& out)
{
    scopeTimer timer_("narrow gaps: the fluid side of the surface");
    const label nTri = surf.size();
    const pointField& p = surf.points();
    const VRWGraph& triEdges = surf.facetEdges();
    const VRWGraph& edgeTris = surf.edgeFacets();
    const label nEdges = edgeTris.size();
    out.fluid.assign(nTri, 0);
    out.piece.assign(nTri, -1);

    // Pieces: triangles that share an edge with one other. Joined by all threads at once; a root is only ever put
    // under a lower one, so each piece ends with its lowest triangle as the root, in whatever order it went.
    std::vector<label> up(nTri);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static)
    # endif
    for( label t = 0; t < nTri; ++t ) up[t] = t;
    const auto root = [&](label t)
    {
        for( label a = __atomic_load_n(&up[t], __ATOMIC_RELAXED); a != t; a = __atomic_load_n(&up[t], __ATOMIC_RELAXED) )
        {
            const label b = __atomic_load_n(&up[a], __ATOMIC_RELAXED);
            if( b != a ) { label was = a; __atomic_compare_exchange_n(&up[t], &was, b, true, __ATOMIC_RELAXED, __ATOMIC_RELAXED); }
            t = a;
        }
        return t;
    };
    const auto upwards = [&](const label t, const label e)
    {
        label k = 0;
        while( k < 2 && triEdges(t, k) != e ) ++k;
        return surf[t][k] < surf[t][(k + 1) % 3];
    };
    label nTurned = 0;
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static, 4096) reduction(+ : nTurned)
    # endif
    for( label e = 0; e < nEdges; ++e )
    {
        if( edgeTris.sizeOfRow(e) != 2 ) continue;
        label a = edgeTris(e, 0), b = edgeTris(e, 1);
        // (two neighbours go along their edge in opposite directions, or one of them is the wrong way round)
        if( upwards(a, e) == upwards(b, e) ) ++nTurned;
        for( ;; )
        {
            a = root(a); b = root(b);
            if( a == b ) break;
            if( a < b ) std::swap(a, b);
            label was = a;
            if( __atomic_compare_exchange_n(&up[a], &was, b, false, __ATOMIC_RELAXED, __ATOMIC_RELAXED) ) break;
        }
    }
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static)
    # endif
    for( label t = 0; t < nTri; ++t ) out.piece[t] = root(t);
    label nPieces = 0;
    for( label t = 0; t < nTri; ++t ) if( out.piece[t] == t ) up[t] = nPieces++;
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static)
    # endif
    for( label t = 0; t < nTri; ++t ) out.piece[t] = up[out.piece[t]];

    // Where a body touches itself along an edge, four of its triangles meet there. (The halves of a clamp in one hub of
    // a turbine: the walk stopped at those edges, the hub came apart into nine open pieces, and its gaps were left as
    // they were.) Pieces with an odd number of triangles at such an edge go on across it: they are one. Two bodies
    // that touch have two each there, and stay two.
    std::vector<label> across;      // the edges
    {
        std::vector<label> with(nPieces);
        for( label c = 0; c < nPieces; ++c ) with[c] = c;
        const auto first = [&](label c) { while( with[c] != c ) c = with[c] = with[with[c]]; return c; };
        for( label e = 0; e < nEdges; ++e )
        {
            const label n = edgeTris.sizeOfRow(e);
            if( n < 4 || n % 2 ) continue;
            label to = -1;
            for( label i = 0; i < n; ++i )
            {
                const label c = out.piece[edgeTris(e, i)];
                label same = 0;
                for( label j = 0; j < n; ++j ) if( out.piece[edgeTris(e, j)] == c ) ++same;
                if( same % 2 == 0 ) continue;
                if( to < 0 ) { to = first(c); across.push_back(e); continue; }
                const label a = first(c), b = first(to);
                with[max(a, b)] = min(a, b);
                to = min(a, b);
            }
        }
        if( !across.empty() )
        {
            std::vector<label> number(nPieces, -1);
            label n = 0;
            for( label c = 0; c < nPieces; ++c )
            {
                label& k = number[first(c)];
                if( k < 0 ) k = n++;
                with[c] = first(c);
            }
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static)
            # endif
            for( label t = 0; t < nTri; ++t ) out.piece[t] = number[with[out.piece[t]]];
            nPieces = n;
        }
    }
    out.nPieces = nPieces;

    // the turn of each triangle against the first of its piece, where the file has some the wrong way round
    std::vector<signed char> turn(nTri, 1);
    if( nTurned )
    {
        std::vector<char> seen(nTri, 0);
        std::vector<label> stack;
        for( label s = 0; s < nTri; ++s )
        {
            if( seen[s] ) continue;
            seen[s] = 1; stack.push_back(s);
            while( !stack.empty() )
            {
                const label t = stack.back(); stack.pop_back();
                for( label k = 0; k < 3; ++k )
                {
                    const label e = triEdges(t, k);
                    if( edgeTris.sizeOfRow(e) != 2 ) continue;
                    const label o = edgeTris(e, 0) == t ? edgeTris(e, 1) : edgeTris(e, 0);
                    if( seen[o] ) continue;
                    seen[o] = 1;
                    turn[o] = upwards(o, e) == upwards(t, e) ? -turn[t] : turn[t];
                    stack.push_back(o);
                }
            }
        }
    }

    // closed or not, volume, area and bounds of each piece
    std::vector<char> open(nPieces, 0);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static, 4096)
    # endif
    for( label e = 0; e < nEdges; ++e )
    {
        // (where parts touch along an edge it has two triangles of each)
        if( edgeTris.sizeOfRow(e) == 2 ) continue;
        forAllRow(edgeTris, e, i)
        {
            const label c = out.piece[edgeTris(e, i)];
            label n = 0;
            forAllRow(edgeTris, e, j) if( out.piece[edgeTris(e, j)] == c ) ++n;
            if( n % 2 ) __atomic_store_n(&open[c], char(1), __ATOMIC_RELAXED);
        }
    }
    // (joined across an edge, but the one the other way round than the other: which side is which is not known)
    for( const label e : across )
        forAllRow(edgeTris, e, i)
        {
            const label c = out.piece[edgeTris(e, i)];
            label sum = 0;
            forAllRow(edgeTris, e, j)
            {
                const label t = edgeTris(e, j);
                if( out.piece[t] == c ) sum += (upwards(t, e) ? 1 : -1)*turn[t];
            }
            if( sum ) open[c] = 1;
        }
    std::vector<scalar> volume(nPieces, 0), area(nPieces, 0);
    std::vector<point> lo(nPieces, point(GREAT, GREAT, GREAT)), hi(nPieces, point(-GREAT, -GREAT, -GREAT));
    std::vector<label> first(nPieces, -1);
    for( label t = nTri - 1; t >= 0; --t ) first[out.piece[t]] = t;
    // (the same sums, to the last digit, on any number of threads: the largest is chosen by them)
    struct extent { scalar volume, area; point lo, hi; };
    std::vector<extent> of;
    sumByGroup(nTri, nPieces, of, extent{0, 0, lo.size() ? lo[0] : point(0, 0, 0), hi.size() ? hi[0] : point(0, 0, 0)},
        [&](const label t, std::vector<extent>& sums)
        {
            const label c = out.piece[t];
            extent& s = sums[c];
            const point& o = p[surf[first[c]][0]];
            const vector x = p[surf[t][0]] - o, y = p[surf[t][1]] - o, w = p[surf[t][2]] - o;
            s.volume += turn[t]*(x & (y ^ w))/6;
            s.area += 0.5*mag((y - x) ^ (w - x));
            for( label k = 0; k < 3; ++k ) { s.lo = min(s.lo, p[surf[t][k]]); s.hi = max(s.hi, p[surf[t][k]]); }
        },
        [](extent& a, const extent& b)
        {
            a.volume += b.volume; a.area += b.area;
            a.lo = min(a.lo, b.lo); a.hi = max(a.hi, b.hi);
        });
    for( label c = 0; c < nPieces; ++c )
    {
        volume[c] = of[c].volume; area[c] = of[c].area;
        lo[c] = of[c].lo; hi[c] = of[c].hi;
    }
    // The domain is what the largest piece encloses. Another piece in it is a body; one apart from it, a domain of
    // its own. (Of a hollow in a body the inside is no fluid, and this takes the fluid to be outside it. Its wall
    // and the body's then have the same side, and face nothing.)
    for( label c = 0; c < nPieces; ++c )
        if( !open[c] && (out.enclosing < 0 || mag(volume[c]) > mag(volume[out.enclosing])) ) out.enclosing = c;
    std::vector<signed char> side(nPieces, 0);
    for( label c = 0; c < nPieces; ++c )
    {
        // (a closed sheet folded onto itself has no volume to speak of, and no side)
        if( open[c] || mag(volume[c]) < 1e-9*area[c]*mag(hi[c] - lo[c]) ) { ++out.nOpen; continue; }
        const label e = out.enclosing;
        bool apart = false;
        for( direction d = 0; d < 3; ++d ) if( lo[c][d] > hi[e][d] || hi[c][d] < lo[e][d] ) apart = true;
        const bool body = c != e && !apart;
        side[c] = (volume[c] > 0) == body ? 1 : -1;
    }
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static)
    # endif
    for( label t = 0; t < nTri; ++t ) out.fluid[t] = turn[t]*side[out.piece[t]];
}


namespace
{
    //- The large triangles that face a gap in part are divided there until no side is longer than so many cells
    inline Foam::scalar divided() { return 1.2; }

    //- A triangle seen along its longest side, from one end of it (0) to the other (1). One no higher than a cell is
    //- divided along that alone. (Halved across its longest side over and over, one n cells long came to n to the power
    //- of 1.6 pieces: 2000 for a side of a screw 44 mm long in cells of 0.5 mm.)
    struct lengthwise
    {
        Foam::label k = 0;                          // the longest side goes from corner k to corner k + 1
        Foam::point a, b, c;
        Foam::vector way;                           // from a to b, over its length squared
        Foam::scalar length = 0, height = 0, foot = 0;  // foot: where c lies along it

        lengthwise(const Foam::point& p0, const Foam::point& p1, const Foam::point& p2)
        {
            const Foam::point* p[3] = {&p0, &p1, &p2};
            Foam::scalar l2 = -1;
            for( Foam::label i = 0; i < 3; ++i )
            {
                const Foam::scalar d = Foam::magSqr(*p[(i + 1) % 3] - *p[i]);
                if( d > l2 ) { l2 = d; k = i; }
            }
            a = *p[k]; b = *p[(k + 1) % 3]; c = *p[(k + 2) % 3];
            length = Foam::sqrt(l2);
            way = (b - a)/Foam::max(l2, Foam::VSMALL);
            height = Foam::mag((b - a) ^ (c - a))/Foam::max(length, Foam::VSMALL);
            foot = Foam::min(Foam::scalar(1), Foam::max(Foam::scalar(0), at(c)));
        }
        Foam::scalar at(const Foam::point& x) const { return (x - a) & way; }
        //- the share of its area before s
        Foam::scalar before(const Foam::scalar s) const
        {
            if( s <= 0 ) return 0;
            if( s >= 1 ) return 1;
            return s < foot ? s*s/foot : 1 - (1 - s)*(1 - s)/Foam::max(1 - foot, Foam::VSMALL);
        }
        //- the point at s, half way up
        Foam::point middle(const Foam::scalar s) const
        {
            const Foam::point up = s < foot ? Foam::point(a + (s/foot)*(c - a))
                : Foam::point(c + ((s - foot)/Foam::max(1 - foot, Foam::VSMALL))*(b - c));
            return 0.5*(a + s*(b - a) + up);
        }
    };
}


void narrowGaps::widths
(
    const triSurf& surf, const sides& s, const scalarField& reach, const scalarField& wall, const scalarField& matters,
    const std::function<label(const label, const scalar)>& kind, plan& found
)
{
    scopeTimer timer_("narrow gaps: widths");
    const label nTri = surf.size();
    const pointField& p = surf.points();
    scalarField& width = found.width;
    labelList& opposite = found.opposite;
    width.setSize(nTri); width = GREAT;
    opposite.setSize(nTri); opposite = -1;
    found.inPart.clear();
    std::vector<char> take(nTri, 0);
    scalar sum = 0;
    label n = 0;
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static) reduction(+ : sum, n)
    # endif
    for( label t = 0; t < nTri; ++t ) if( reach[t] > 0 && s.fluid[t] ) { take[t] = 1; sum += reach[t]; ++n; }
    if( !n ) return;
    const wallsAhead walls(surf, s, take, sum/n);
    const auto longestOf = [&](const label t)
    {
        scalar longest = 0;
        for( label k = 0; k < 3; ++k ) longest = max(longest, mag(p[surf[t][(k + 1) % 3]] - p[surf[t][k]]));
        return longest;
    };
    std::vector<char> look(walls.size(), 0);        // larger than a cell, and not all of it before one gap
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 64)
    # endif
    for( label i = 0; i < walls.size(); ++i )
    {
        const label t = walls.triangle(i);
        const point c = centreOf(surf, t);
        const vector& nrm = walls.normalOf(i);
        const scalar longest = longestOf(t);
        const bool large = matters[t] > 0 && longest > divided()*wall[t];
        point q;
        const label o = walls.ahead(c, nrm, reach[t], s.piece[t], false, q);
        if( o < 0 ) { look[i] = large; continue; }
        const scalar g = mag(q - c);
        // a triangle much larger than the gap: all of it faces a gap like that, or it is left to those opposite
        if( longest > 4*g )
        {
            bool all = true;
            scalar least = g, widest = g;
            for( label k = 0; k < 6 && all; ++k )
            {
                const point to = k < 3 ? p[surf[t][k]] : 0.5*(p[surf[t][k - 3]] + p[surf[t][(k - 2) % 3]]);
                const point x = c + 0.9*(to - c);
                point y;
                all = walls.ahead(x, nrm, min(reach[t], 2*g), s.piece[t], false, y) >= 0;
                if( all ) { least = min(least, mag(y - x)); widest = max(widest, mag(y - x)); }
            }
            look[i] = large && (!all || kind(t, least) != kind(t, widest));
            if( !all ) continue;
        }
        width[t] = g;
        opposite[t] = walls.triangle(o);
    }

    // Where on the large ones? In pieces of two reaches a point each, and round a point that faces a gap in pieces
    // the size of a cell.
    std::vector<label> large;
    for( label i = 0; i < walls.size(); ++i ) if( look[i] ) large.push_back(i);
    if( large.empty() ) return;
    std::vector<std::vector<plan::place>> at(large.size());
    # ifdef USE_OMP
    # pragma omp parallel num_threads(threadBudget::requested())
    # endif
    {
        struct piece { point a, b, c; bool near; };
        std::vector<piece> todo;
        # ifdef USE_OMP
        # pragma omp for schedule(dynamic, 4)
        # endif
        for( label j = 0; j < label(large.size()); ++j )
        {
            const label i = large[j], t = walls.triangle(i);
            const vector& nrm = walls.normalOf(i);
            const scalar cell = divided()*wall[t], longest = longestOf(t);
            const auto widthAt = [&](const point& x, const scalar most)
            {
                point y;
                return walls.ahead(x, nrm, most, s.piece[t], false, y) >= 0 ? mag(y - x) : scalar(-1);
            };
            const auto faces = [&](const point& x, const scalar most) { return widthAt(x, most) >= 0; };
            const scalar whole = mag((p[surf[t][1]] - p[surf[t][0]]) ^ (p[surf[t][2]] - p[surf[t][0]]));
            // along a piece no higher than a cell: first where it faces a gap at all, then there every half cell
            const scalar farthest = min(matters[t], 0.25*longest);
            const auto along = [&](const lengthwise& q, const scalar share)
            {
                const label m = max(label(1), label(std::ceil(q.length/(2*reach[t]))));
                const label n = max(label(1), label(std::ceil(q.length/(0.5*cell*m))));
                for( label i = 0; i < m; ++i )
                {
                    bool near = false;
                    for( const scalar f : {0.5, 0.05, 0.95} ) near = near || faces(q.middle((i + f)/m), matters[t]);
                    if( !near ) continue;
                    for( label l = 0; l < n; ++l )
                    {
                        const scalar from = (i + l/scalar(n))/m, to = (i + (l + 1)/scalar(n))/m;
                        const point x = q.middle(0.5*(from + to));
                        const scalar w = widthAt(x, farthest);
                        if( w >= 0 ) at[j].push_back(plan::place{x, w, share*(q.before(to) - q.before(from)), kind(t, w)});
                    }
                }
            };
            todo.assign(1, piece{p[surf[t][0]], p[surf[t][1]], p[surf[t][2]], false});
            while( !todo.empty() )
            {
                piece q = todo.back();
                todo.pop_back();
                {
                    const lengthwise flat(q.a, q.b, q.c);
                    if( flat.height <= cell && flat.length > cell )
                    {
                        along(flat, mag((q.b - q.a) ^ (q.c - q.a))/max(whole, VSMALL));
                        continue;
                    }
                }
                const scalar ab = magSqr(q.b - q.a), bc = magSqr(q.c - q.b), ca = magSqr(q.a - q.c), l2 = max(ab, max(bc, ca));
                const point x = (q.a + q.b + q.c)/3.0;
                if( !q.near && l2 <= sqr(2*reach[t]) )
                {
                    q.near = faces(x, matters[t]);
                    for( const point* v : {&q.a, &q.b, &q.c} ) if( !q.near ) q.near = faces(x + 0.9*(*v - x), matters[t]);
                    if( !q.near ) continue;
                }
                if( q.near && l2 <= sqr(cell) )
                {
                    const scalar w = widthAt(x, farthest);
                    if( w >= 0 ) at[j].push_back(plan::place{x, w, mag((q.b - q.a) ^ (q.c - q.a))/max(whole, VSMALL), kind(t, w)});
                    continue;
                }
                const point m = l2 == ab ? 0.5*(q.a + q.b) : l2 == bc ? 0.5*(q.b + q.c) : 0.5*(q.c + q.a);
                if( l2 == ab ) { todo.push_back(piece{q.a, m, q.c, q.near}); todo.push_back(piece{m, q.b, q.c, q.near}); }
                else if( l2 == bc ) { todo.push_back(piece{q.a, q.b, m, q.near}); todo.push_back(piece{q.a, m, q.c, q.near}); }
                else { todo.push_back(piece{q.a, q.b, m, q.near}); todo.push_back(piece{m, q.b, q.c, q.near}); }
            }
        }
    }
    for( size_t j = 0; j < large.size(); ++j )
        if( !at[j].empty() )
        {
            const label t = walls.triangle(large[j]);
            found.inPart.push_back(plan::large{t, divided()*wall[t], std::move(at[j])});
        }
    // (in the order of the triangles, whatever the order of the walls)
    std::sort(found.inPart.begin(), found.inPart.end(), [](const plan::large& a, const plan::large& b) { return a.tri < b.tri; });
}


label narrowGaps::divide(triSurf& surf, const plan& found)
{
    if( found.inPart.empty() ) return 0;
    scopeTimer timer_("narrow gaps: large triangles divided");
    typedef std::pair<label, label> side;
    struct hash
    {
        size_t operator()(const side& s) const { return size_t((static_cast<unsigned long long>(s.first) << 32 ^ s.second)*0x9E3779B97F4A7C15ULL >> 16); }
    };
    const auto sideOf = [](const label a, const label b) { return side(min(a, b), max(a, b)); };
    struct part { labelledTri t; label from; label large; std::vector<label> at; scalar share; };     // share: of the area of "from"
    // One no higher than a cell, and one that is only beside those: the points along its longest side, and along the other
    // two from the same end. Between the two rows it is made of triangles at the end
    struct strip
    {
        lengthwise shape;
        std::vector<label> one, two;
        label from, large, region;
        std::vector<std::pair<scalar, label>> at;   // where along it, and which place
        scalar share;
    };
    std::vector<part> parts;
    std::vector<strip> strips;
    triSurfModifier modifier(surf);
    pointField& pts = modifier.pointsAccess();
    DynamicList<point> points;
    points.setCapacity(2*pts.size());
    forAll(pts, i) points.append(pts[i]);
    const auto add = [&](part&& q, std::vector<part>& to)
    {
        const lengthwise shape(points[q.t[0]], points[q.t[1]], points[q.t[2]]);
        if( q.large >= 0 && (shape.height > found.inPart[q.large].cell || shape.length <= found.inPart[q.large].cell) )
        {
            to.push_back(std::move(q));
            return;
        }
        const label a = q.t[shape.k], b = q.t[(shape.k + 1) % 3], c = q.t[(shape.k + 2) % 3];
        strip s{shape, {a, b}, {a, c, b}, q.from, q.large, q.t.region(), {}, q.share};
        for( const label i : q.at ) s.at.push_back(std::make_pair(shape.at(found.inPart[q.large].at[i].x), i));
        std::sort(s.at.begin(), s.at.end());
        strips.push_back(std::move(s));
    };
    // Faces a gap all over, and all of it asks for the same? Then it stays whole. (The shafts and bolts of a turbine in
    // their bores were cut into 5.6 million pieces, for gaps too narrow for any cell.) One width counts for a whole piece,
    // so where the cells get finer it is about the same all over it, as in a notch that closes.
    struct facing
    {
        scalar share = 0, most = 0, least = GREAT, widest = 0;
        label n = 0, kind = 0;
        bool one = true;
        void add(const plan::place& p)
        {
            share += p.share; most = max(most, p.share);
            least = min(least, p.width); widest = max(widest, p.width);
            if( n++ && p.kind != kind ) one = false;
            kind = p.kind;
        }
        bool alike(const scalar all) const { return one && share + most >= 0.95*all && (kind < 1 || widest <= 1.5*least); }
    };
    // those to divide, and the ones that share a side with them
    {
        const VRWGraph& triEdges = surf.facetEdges();
        const VRWGraph& edgeTris = surf.edgeFacets();
        std::vector<char> in(surf.size(), 0);
        for( size_t i = 0; i < found.inPart.size(); ++i )
        {
            const plan::large& l = found.inPart[i];
            part q{surf[l.tri], l.tri, label(i), std::vector<label>(l.at.size()), 1};
            for( size_t k = 0; k < q.at.size(); ++k ) q.at[k] = label(k);
            add(std::move(q), parts);
            in[l.tri] = 1;
        }
        for( size_t i = 0; i < found.inPart.size(); ++i )
            forAllRow(triEdges, found.inPart[i].tri, k)
            {
                const label e = triEdges(found.inPart[i].tri, k);
                forAllRow(edgeTris, e, j)
                {
                    const label o = edgeTris(e, j);
                    if( in[o] ) continue;
                    in[o] = 1;
                    add(part{surf[o], o, -1, std::vector<label>(), 1}, parts);
                }
            }
    }
    std::unordered_map<side, label, hash> middle;   // of every side divided
    for( label round = 0; round < 40; ++round )
    {
        std::unordered_map<side, label, hash> now;
        const auto halve = [&](const label a, const label b)
        {
            if( !now.insert(std::make_pair(sideOf(a, b), points.size())).second ) return;
            middle[sideOf(a, b)] = points.size();
            points.append(0.5*(points[min(a, b)] + points[max(a, b)]));
        };
        for( const part& q : parts )
        {
            if( q.at.empty() ) continue;
            const plan::large& l = found.inPart[q.large];
            facing f;
            for( const label i : q.at ) f.add(l.at[i]);
            if( f.alike(q.share) ) continue;
            for( label k = 0; k < 3; ++k )
            {
                const label a = q.t[k], b = q.t[(k + 1) % 3];
                if( magSqr(points[a] - points[b]) > sqr(l.cell) ) halve(a, b);
            }
        }
        for( const strip& q : strips )
        {
            if( q.at.empty() ) continue;
            const plan::large& l = found.inPart[q.large];
            for( const std::vector<label>* row : {&q.one, &q.two} )
                for( size_t i = 0; i + 1 < row->size(); ++i )
                {
                    const label a = (*row)[i], b = (*row)[i + 1];
                    if( magSqr(points[a] - points[b]) <= sqr(l.cell) ) continue;
                    const scalar s0 = q.shape.at(points[a]), s1 = q.shape.at(points[b]);
                    facing f;
                    for( auto it = std::lower_bound(q.at.begin(), q.at.end(), std::make_pair(s0, label(-1)));
                         it != q.at.end() && it->first <= s1; ++it ) f.add(l.at[it->second]);
                    if( f.n && !f.alike(q.share*(q.shape.before(s1) - q.shape.before(s0))) ) halve(a, b);
                }
        }
        if( now.empty() ) break;
        for( strip& q : strips )
            for( std::vector<label>* row : {&q.one, &q.two} )
            {
                std::vector<label> next;
                for( size_t i = 0; i + 1 < row->size(); ++i )
                {
                    next.push_back((*row)[i]);
                    const auto it = now.find(sideOf((*row)[i], (*row)[i + 1]));
                    if( it != now.end() ) next.push_back(it->second);
                }
                next.push_back(row->back());
                row->swap(next);
            }
        std::vector<part> next;
        next.reserve(2*parts.size());
        for( part& q : parts )
        {
            label m[3], n = 0;
            for( label k = 0; k < 3; ++k )
            {
                const auto it = now.find(sideOf(q.t[k], q.t[(k + 1) % 3]));
                m[k] = it == now.end() ? -1 : it->second;
                n += m[k] >= 0;
            }
            if( !n ) { next.push_back(std::move(q)); continue; }
            const label r = q.t.region();
            std::vector<labelledTri> to;
            if( n == 3 )
            {
                for( label k = 0; k < 3; ++k ) to.push_back(labelledTri(q.t[k], m[k], m[(k + 2) % 3], r));
                to.push_back(labelledTri(m[0], m[1], m[2], r));
            }
            else
            {
                label k = 0;
                while( n == 1 ? m[k] < 0 : m[k] >= 0 ) ++k;
                const label x = q.t[k], y = q.t[(k + 1) % 3], z = q.t[(k + 2) % 3];
                if( n == 1 ) { to.push_back(labelledTri(x, m[k], z, r)); to.push_back(labelledTri(m[k], y, z, r)); }
                else
                {
                    // (the side x-y stays whole)
                    const label yz = m[(k + 1) % 3], zx = m[(k + 2) % 3];
                    to.push_back(labelledTri(z, zx, yz, r));
                    to.push_back(labelledTri(x, y, yz, r));
                    to.push_back(labelledTri(x, yz, zx, r));
                }
            }
            const vector area = (points[q.t[1]] - points[q.t[0]]) ^ (points[q.t[2]] - points[q.t[0]]);
            std::vector<part> made;
            for( const labelledTri& t : to )
                made.push_back(part{t, q.from, q.large, std::vector<label>(),
                    q.share*mag((points[t[1]] - points[t[0]]) ^ (points[t[2]] - points[t[0]]))/max(mag(area), VSMALL)});
            // each place to the piece it lies in
            for( const label i : q.at )
            {
                const point& x = found.inPart[q.large].at[i].x;
                size_t in = 0;
                scalar best = -GREAT;
                for( size_t j = 0; j < to.size(); ++j )
                {
                    const labelledTri& t = to[j];
                    const scalar whole = mag((points[t[1]] - points[t[0]]) ^ (points[t[2]] - points[t[0]]));
                    scalar least = GREAT;
                    for( label k = 0; k < 3; ++k )
                        least = min(least, ((points[t[k]] - x) ^ (points[t[(k + 1) % 3]] - x)) & area);
                    least /= max(whole, VSMALL);
                    if( least > best ) { best = least; in = j; }
                }
                made[in].at.push_back(i);
            }
            for( part& x : made ) add(std::move(x), next);
        }
        parts.swap(next);
    }
    // the triangles between the two rows of each strip
    for( const strip& q : strips )
    {
        const auto put = [&](const label a, const label b, const label c)
        {
            parts.push_back(part{labelledTri(a, b, c, q.region), q.from, q.large, std::vector<label>(), 0});
        };
        const auto between = [&](const std::vector<label>& x, const std::vector<label>& y, const size_t nx, const size_t ny, const auto& far)
        {
            // (both leave their common first point together; then the one whose next point is not so far goes on)
            size_t i = 1, j = 1;
            put(x[0], x[1], y[1]);
            while( i + 1 < nx || j + 1 < ny )
                if( j + 1 >= ny || (i + 1 < nx && far(x[i + 1]) <= far(y[j + 1])) ) { put(x[i], x[i + 1], y[j]); ++i; }
                else { put(x[i], y[j + 1], y[j]); ++j; }
        };
        const size_t n = q.one.size(), m = q.two.size();
        if( n > 2 )
        {
            between(q.one, q.two, n - 1, m - 1, [&](const label v) { return q.shape.at(points[v]); });
            put(q.one[n - 2], q.one[n - 1], q.two[m - 2]);
            continue;
        }
        // (nothing on the longest side: from the corner across from it, down the two others)
        size_t corner = 1;
        scalar high = -1;
        for( size_t i = 1; i + 1 < m; ++i )
        {
            const scalar d = magSqr(points[q.two[i]] - q.shape.c);
            if( high < 0 || d < high ) { high = d; corner = i; }
        }
        std::vector<label> toA(q.two.begin(), q.two.begin() + corner + 1), toB(q.two.begin() + corner, q.two.end());
        std::reverse(toA.begin(), toA.end());
        const label top = toA[0];
        between(toA, toB, toA.size(), toB.size(), [&](const label v) { return magSqr(points[v] - points[top]); });
    }
    if( middle.empty() ) return 0;
    pts.setSize(points.size());
    forAll(pts, i) pts[i] = points[i];

    if( std::getenv("CFMESH_TRACE_GAPS") )
    {
        // (the pieces of each triangle cover it, and no more)
        std::map<label, std::pair<vector, scalar>> of;
        const auto areaOf = [&](const labelledTri& t) { return vector(0.5*((points[t[1]] - points[t[0]]) ^ (points[t[2]] - points[t[0]]))); };
        label most = 0, bad = 0, flat = 0;
        std::map<label, label> pieces;
        for( const part& q : parts )
        {
            const vector a = areaOf(q.t);
            auto it = of.insert(std::make_pair(q.from, std::make_pair(vector(vector::zero), scalar(0)))).first;
            it->second.first += a; it->second.second += mag(a);
            most = max(most, ++pieces[q.from]);
            if( mag(a) <= VSMALL ) ++flat;
        }
        for( const auto& e : of )
        {
            const vector a = areaOf(surf[e.first]);
            if( mag(e.second.first - a) > 1e-6*mag(a) || mag(e.second.second - mag(a)) > 1e-6*mag(a) ) ++bad;
        }
        Info<< "GAPS divided: " << label(parts.size()) << " pieces of " << label(of.size()) << " triangles, at most " << most
            << " of one; " << bad << " not covered exactly, " << flat << " pieces without area" << endl;
    }

    LongList<labelledTri>& triangles = modifier.facetsAccess();
    std::vector<char> done(triangles.size(), 0);
    DynList<label> subsets;
    for( const part& q : parts )
    {
        if( !done[q.from] ) { done[q.from] = 1; triangles[q.from] = q.t; continue; }
        surf.facetInSubsets(q.from, subsets);
        triangles.append(q.t);
        forAll(subsets, j) surf.addFacetToSubset(subsets[j], triangles.size() - 1);
    }
    // the feature edges that lie on a divided side
    edgeLongList& edges = modifier.featureEdgesAccess();
    for( label i = 0; i < edges.size(); ++i )
    {
        // (a half that is divided itself: those appended are looked at as well)
        for( auto it = middle.find(sideOf(edges[i][0], edges[i][1])); it != middle.end(); it = middle.find(sideOf(edges[i][0], edges[i][1])) )
        {
            const label b = edges[i][1];
            surf.edgeInSubsets(i, subsets);
            edges[i] = edge(edges[i][0], it->second);
            edges.append(edge(it->second, b));
            forAll(subsets, j) surf.addEdgeToSubset(subsets[j], edges.size() - 1);
        }
    }
    surf.clearGeometry();
    surf.clearAddressing();
    const label nMore = label(triangles.size()) - label(done.size());
    Info<< "Narrow gaps: " << label(found.inPart.size()) << " large wall triangles face another wall in part. They are divided there, into "
        << nMore << " more (the surface stays the same in every point)" << endl;
    return label(found.inPart.size());
}


// The cells that finer ones at some triangles add to the grid: levels(t) finer than wall[t] at triangle t, bare(t) where
// it keeps no layers. Counted as the octree makes them: a cell that a triangle lies in is divided until its own are fine
// enough, and one may be no more than twice as large as the next, so the cells round those divided are divided too, one
// level less. (By the area of the triangles it came to a tenth of the truth on a car: gaps are strips narrower than a
// cell, here and there.) Each division makes eight cells of one, and four wall faces, with their layers, of one.
template<class Levels, class Bare>
static scalar addedCells
(
    const triSurf& surf, const scalarField& wall, const scalarField& rows, const Levels& levels, const Bare& bare
)
{
    scopeTimer timer_("narrow gaps: cells added");
    const pointField& p = surf.points();
    const label nTri = surf.size();
    const int nT = threadBudget::requested();
    static const label nB = 128;
    struct divided { unsigned long long at; label wall; float left, asked; };
    scalar top = 0;
    point lo(GREAT, GREAT, GREAT);
    for( label t = 0; t < nTri; ++t ) top = max(top, wall[t]);
    for( label i = 0; i < label(p.size()); ++i ) lo = min(lo, p[i]);
    if( top <= 0 ) return 0;
    struct place { label t, level, wall; };
    std::vector<std::vector<place>> found(nT);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nT) schedule(static)
    # endif
    for( label t = 0; t < nTri; ++t )
    {
        const label n = wall[t] > 0 ? levels(t) : label(0);
        if( n <= 0 ) continue;
        # ifdef USE_OMP
        const int me = omp_get_thread_num();
        # else
        const int me = 0;
        # endif
        const label w = label(std::lround(std::log2(top/wall[t])));
        found[me].push_back(place{t, w + n - 1, w});
    }
    std::vector<place> all;
    for( const auto& f : found ) all.insert(all.end(), f.begin(), f.end());
    label deepest = -1;
    for( const place& f : all ) deepest = max(deepest, f.level);
    scalar added = 0;
    std::vector<std::vector<divided>> below(nB), here(nB);
    for( label L = deepest; L >= 0; --L )
    {
        const scalar h = top/scalar(1LL << L);
        std::vector<std::vector<divided>> put(size_t(nT)*nB);
        scalar whole = 0;
        # ifdef USE_OMP
        # pragma omp parallel num_threads(nT) reduction(+ : whole)
        # endif
        {
            # ifdef USE_OMP
            const int me = omp_get_thread_num();
            # else
            const int me = 0;
            # endif
            const auto enter = [&](const long i, const long j, const long k, const label w, const float left, const float asked)
            {
                typedef unsigned long long bits;
                const unsigned long long at = (static_cast<bits>(i + 4) & 0x1fffffULL) << 42
                    | (static_cast<bits>(j + 4) & 0x1fffffULL) << 21 | (static_cast<bits>(k + 4) & 0x1fffffULL);
                put[size_t(me)*nB + mixed(at) % nB].push_back(divided{at, w, left, asked});
            };
            # ifdef USE_OMP
            # pragma omp for schedule(dynamic, 512)
            # endif
            for( label i = 0; i < label(all.size()); ++i )
            {
                if( all[i].level != L ) continue;
                const labelledTri& f = surf[all[i].t];
                const point& a = p[f[0]];
                const vector b = p[f[1]] - a, c = p[f[2]] - a;
                const float left = bare(all[i].t) ? 0 : float(rows[all[i].t]), asked = float(rows[all[i].t]);
                const long m = std::max(1L, long(std::ceil(max(mag(b), max(mag(c), mag(b - c)))/h)));
                if( m > 256 )
                {
                    // (a large triangle: by its area, with the levels above this one)
                    whole += 0.5*mag(b ^ c)/sqr(h)*4.0/3.0*(7 + 3*left);
                    continue;
                }
                for( long u = 0; u < m; ++u ) for( long v = 0; u + v < m; ++v )
                {
                    const point x = a + ((u + 1.0/3)/m)*b + ((v + 1.0/3)/m)*c - lo;
                    enter(long(std::floor(x.x()/h)), long(std::floor(x.y()/h)), long(std::floor(x.z()/h)), all[i].wall, left, asked);
                }
            }
            # ifdef USE_OMP
            # pragma omp for schedule(dynamic, 1)
            # endif
            for( label q = 0; q < nB; ++q )
                for( const divided& d : below[q] )
                {
                    if( d.wall > L ) continue;
                    const long i = long(d.at >> 42) - 4, j = long(d.at >> 21 & 0x1fffffULL) - 4, k = long(d.at & 0x1fffffULL) - 4;
                    // (the cells next to it lie in at most eight of twice the size)
                    for( const long u : {(i + 1)/2 - 1, (i + 1)/2} ) for( const long v : {(j + 1)/2 - 1, (j + 1)/2} )
                        for( const long w : {(k + 1)/2 - 1, (k + 1)/2} ) enter(u, v, w, d.wall, d.asked, d.asked);
                }
        }
        scalar n = whole;
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nT) schedule(dynamic, 1) reduction(+ : n)
        # endif
        for( label q = 0; q < nB; ++q )
        {
            std::vector<divided>& to = here[q];
            to.clear();
            for( int k = 0; k < nT; ++k ) { const auto& from = put[size_t(k)*nB + q]; to.insert(to.end(), from.begin(), from.end()); }
            std::sort(to.begin(), to.end(), [](const divided& x, const divided& y) { return x.at < y.at; });
            size_t m = 0;
            for( const divided& d : to )
                if( m && to[m - 1].at == d.at )
                {
                    divided& o = to[m - 1];
                    o.wall = min(o.wall, d.wall); o.left = max(o.left, d.left); o.asked = max(o.asked, d.asked);
                }
                else to[m++] = d;
            to.resize(m);
            for( const divided& d : to ) n += 7 + 3*d.left;
        }
        if( n > 0 && std::getenv("CFMESH_TRACE_GAPS") )
        {
            size_t m = 0; for( const auto& x : here ) m += x.size();
            Info<< "Narrow gaps: cells of " << h << " divided: " << label(m) << ", adding " << n << endl;
        }
        added += n;
        below.swap(here);
    }
    return added;
}


namespace
{
    // The last two: that of the surface as it was given and that of the surface with its gaps sealed, which every
    // round and pass asks for in turn
    Foam::narrowGaps::plan twoPlans[2];
    int lastPlan = 0;
}

narrowGaps::plan& narrowGaps::last()
{
    return twoPlans[lastPlan];
}


const narrowGaps::plan& narrowGaps::make
(
    const triSurf& surf, const settings& s, const scalarField& wall, const scalarField& layers, const scalarField& rows,
    const boolList& staysOpen
)
{
    unsigned long long key = stamp(surf) + mixed(bitsOf(s.cells)) + mixed(bitsOf(s.below) + 9) + mixed(bitsOf(s.smallest) + 1) + mixed(bitsOf(s.share) + 2)
        + mixed(s.levels + 3) + mixed(stampOf(wall)) + mixed(stampOf(layers) + 5) + mixed(stampOf(rows) + 6)
        + mixed(stampOf(staysOpen) + 7) + mixed(bitsOf(s.seal ? s.sealCells : -1) + 8) + mixed(bitsOf(s.sealBelow) + 10);
    if( !key ) key = 1;
    for( int i = 0; i < 2; ++i ) if( twoPlans[i].stamp == key ) { lastPlan = i; return twoPlans[i]; }
    lastPlan = 1 - lastPlan;
    plan& made = twoPlans[lastPlan];
    made = plan();
    made.stamp = key;
    const label nTri = surf.size();
    const pointField& p = surf.points();
    made.finer.assign(nTri, 0);
    made.width.setSize(nTri); made.width = GREAT;
    made.there.setSize(nTri); made.there = 0;
    const bool refine = s.below > 0 && s.levels > 0;
    if( (!refine && !s.seal) || !nTri ) return made;

    sides sd;
    fluidSides(surf, sd);
    scalarField reach(nTri, 0);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static)
    # endif
    for( label t = 0; t < nTri; ++t )
        if( wall[t] > 0 ) reach[t] = max(max(refine ? s.below : scalar(0), s.seal ? sealOn()*s.sealCells : scalar(0))*wall[t], s.seal ? sealOn()*s.sealBelow : scalar(0));
    // (gaps wider than this ask for nothing)
    scalarField matters(nTri, 0);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static)
    # endif
    for( label t = 0; t < nTri; ++t )
        if( wall[t] > 0 ) matters[t] = max(max(refine ? s.below : scalar(0), s.seal ? s.sealCells : scalar(0))*wall[t], s.seal ? s.sealBelow : scalar(0));
    // the levels for a gap of g next to cells of h, none smaller than least; -1: too narrow for one of those
    const auto levelsFor = [&](const scalar g, const scalar h, const scalar least)
    {
        label n = 0;
        if( g >= s.below*h ) return n;          // (looked at only for the sealing)
        while( n < s.levels && h/scalar(1L << n) > g/s.cells*(1 + 1e-6) && 0.5*h/scalar(1L << n) >= least*(1 - 1e-6) ) ++n;
        return s.sealCells*h/scalar(1L << n) > g*(1 + 1e-6) ? label(-1) : n;
    };
    labelList& opposite = made.opposite;
    widths(surf, sd, reach, wall, matters, [&](const label t, const scalar g) { return levelsFor(g, wall[t], refine ? s.smallest : scalar(GREAT)); }, made);

    if( std::getenv("CFMESH_TRACE_GAPS") )
    {
        const scalar lim[9] = {0.125, 0.25, 0.5, 0.75, 1, 1.5, 2, 2.5, GREAT};
        std::vector<std::array<scalar, 5>> row(9, std::array<scalar, 5>{0, 0, 0, 0, 0});
        for( label t = 0; t < nTri; ++t )
        {
            const scalar g = made.width[t], h = wall[t];
            if( g >= GREAT ) continue;
            label b = 0; while( g/h > lim[b] ) ++b;
            const scalar a = 0.5*mag((p[surf[t][1]] - p[surf[t][0]]) ^ (p[surf[t][2]] - p[surf[t][0]]));
            const label n = max(label(0), label(std::ceil(std::log2(s.cells*h/g) - 1e-9))), m = min(n, s.levels);
            row[b][0] += 1; row[b][1] += a; row[b][2] += 0.5*a*g/pow3(h/(1L << m)); row[b][3] += a/sqr(h/(1L << m)); row[b][4] += a/sqr(h);
        }
        Info<< "Gaps by cells across (up to; triangles, area, cells in them when " << s.cells << " fit, wall faces then, wall faces now):" << endl;
        for( label b = 0; b < 9; ++b ) Info<< "  " << (b < 8 ? lim[b] : s.cells) << " " << label(row[b][0]) << " " << row[b][1] << " " << label(row[b][2]) << " " << label(row[b][3]) << " " << label(row[b][4]) << endl;
    }
    const auto areaOf = [&](const label t) { return 0.5*mag((p[surf[t][1]] - p[surf[t][0]]) ^ (p[surf[t][2]] - p[surf[t][0]])); };
    // Where a third of the gap for the layers of each wall is under a quarter of what is asked, there are none:
    // squeezed like that they fail, and the mesh is made again and again to find out where.
    const auto noRoom = [&](const label t)
    {
        if( made.width[t] >= max((refine ? s.below : s.sealCells)*wall[t], s.sealBelow) || layers[t] <= 0 ) return false;
        return made.width[t]/3 < 0.25*max(layers[t], opposite[t] >= 0 ? layers[opposite[t]] : scalar(0));
    };
    // What the finer cells add, before the grid is made. If that is more than the share allowed of the cells along the
    // walls (about ten rows of them and the layers; a million are never too many), the smallest cell is made larger.
    if( refine )
    {
    scalar along = 0;
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static) reduction(+ : along)
    # endif
    for( label t = 0; t < nTri; ++t ) if( wall[t] > 0 ) along += (10 + rows[t])*areaOf(t)/sqr(wall[t]);
    made.along = along;
    scalar least = s.smallest;
    for( label tries = 0; tries < 12; ++tries )
    {
        made.cells = addedCells(surf, wall, rows, [&](const label t)
        {
            return made.width[t] >= GREAT ? label(0) : max(label(0), levelsFor(made.width[t], wall[t], least));
        }, noRoom);
        made.smallest = least;
        if( made.cells <= s.share*along + 1e6 ) break;
        least *= 2;
    }
    for( label t = 0; t < nTri; ++t )
    {
        const scalar g = made.width[t];
        if( g >= GREAT || g >= s.below*wall[t] ) continue;
        ++made.nGap;
        made.narrowest = min(made.narrowest, g);
        const label n = levelsFor(g, wall[t], least);
        if( n < 0 )
        {
            // too narrow for the smallest cells there may be, or only for those the added cells leave
            if( least > s.smallest && levelsFor(g, wall[t], s.smallest) >= 0 ) ++made.nHeld;
            else { ++made.nTooNarrow; made.areaTooNarrow += areaOf(t); }
        }
        if( n <= 0 ) continue;
        made.finer[t] = n;
        ++made.nFiner;
        made.mostLevels = max(made.mostLevels, n);
        made.narrowestFiner = min(made.narrowestFiner, g);
    }
    }
    // what is still narrower than the cells there will be
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static)
    # endif
    for( label t = 0; t < nTri; ++t )
    {
        const label r = surf[t].region();
        if( wall[t] > 0 && !(r >= 0 && r < staysOpen.size() && staysOpen[r]) ) made.there[t] = wall[t]/scalar(1L << label(made.finer[t]));
    }
    for( label t = 0; t < nTri; ++t )
        if( made.width[t] < GREAT && made.there[t] > 0 && opposite[t] >= 0 && made.there[opposite[t]] > 0
         && made.width[t] < max(s.sealBelow, s.sealCells*min(made.there[t], made.there[opposite[t]])) ) ++made.nToSeal;

    for( label t = 0; t < nTri; ++t )
    {
        if( layers[t] > 0 ) made.areaLayers += areaOf(t);
        if( noRoom(t) ) { made.bare.push_back(t); made.areaBare += areaOf(t); }
    }
    made.stamp = key;
    return made;
}


label narrowGaps::joinTouching(triSurf& surf)
{
    scopeTimer timer_("narrow gaps: parts that touch");
    const VRWGraph& edgeTris = surf.edgeFacets();
    const label nEdges = edgeTris.size();
    label nFour = 0;
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static) reduction(+ : nFour)
    # endif
    for( label e = 0; e < nEdges; ++e ) if( edgeTris.sizeOfRow(e) == 4 ) ++nFour;
    if( nFour < 3 ) return 0;
    const VRWGraph& triEdges = surf.facetEdges();
    const label nTri = surf.size();
    // the triangle on the same three points the other way round, if there is just one on them
    std::vector<label> twin(nTri, -1);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static, 4096)
    # endif
    for( label t = 0; t < nTri; ++t )
    {
        const labelledTri& f = surf[t];
        label found = -1, n = 0;
        forAllRow(edgeTris, triEdges(t, 0), i)
        {
            const label o = edgeTris(triEdges(t, 0), i);
            if( o == t ) continue;
            const labelledTri& g = surf[o];
            label k = 0;
            while( k < 3 && g[k] != f[0] ) ++k;
            if( k == 3 ) continue;
            if( g[(k + 1) % 3] == f[2] && g[(k + 2) % 3] == f[1] ) { found = o; ++n; }
            else if( g[(k + 1) % 3] == f[1] && g[(k + 2) % 3] == f[2] ) n = 2;
        }
        if( n == 1 ) twin[t] = found;
    }
    // Whole contacts only: at each edge of one the two walls go on apart from each other, four triangles in all. A
    // sheet of no thickness, a baffle drawn with both its faces, ends at an edge that has these two alone. It stays.
    std::vector<char> seen(nTri, 0), out(nTri, 0);
    std::vector<label> stack, part;
    label nOut = 0, nPlaces = 0;
    std::map<std::pair<label, label>, std::pair<label, point>> pairs;
    for( label s = 0; s < nTri; ++s )
    {
        if( twin[s] < 0 || seen[s] ) continue;
        part.clear(); stack.assign(1, s); seen[s] = 1;
        bool whole = true;
        while( !stack.empty() )
        {
            const label t = stack.back(); stack.pop_back();
            part.push_back(t);
            for( label k = 0; k < 3; ++k )
            {
                const label e = triEdges(t, k);
                if( edgeTris.sizeOfRow(e) != 4 ) whole = false;
                forAllRow(edgeTris, e, i)
                {
                    const label o = edgeTris(e, i);
                    if( twin[o] >= 0 && !seen[o] ) { seen[o] = 1; stack.push_back(o); }
                }
            }
        }
        if( !whole ) continue;
        ++nPlaces;
        for( const label t : part )
        {
            out[t] = 1; ++nOut;
            const label a = surf[t].region(), b = surf[twin[t]].region();
            auto& p = pairs[std::make_pair(min(a, b), max(a, b))];
            if( !p.first++ ) p.second = centreOf(surf, t);
        }
    }
    if( !nOut ) return 0;
    labelLongList newLabel(nTri, -1);
    LongList<labelledTri>& facets = triSurfModifier(surf).facetsAccess();
    label n = 0;
    for( label t = 0; t < nTri; ++t ) if( !out[t] ) { newLabel[t] = n; if( n != t ) facets[n] = facets[t]; ++n; }
    facets.setSize(n);
    surf.updateFacetsSubsets(newLabel);
    surf.clearAddressing();
    surf.clearGeometry();
    Info<< "Touching parts: " << nOut << " triangles at " << nPlaces << " places taken out of the surface. Two parts stand"
        << " against each other there with the same triangles, so there is material on both sides:";
    label k = 0;
    for( const auto& p : pairs )
    {
        if( k++ == 12 ) { Info<< " ..."; break; }
        Info<< (k > 1 ? "; " : " ") << surf.patches()[p.first.first].name() << " and " << surf.patches()[p.first.second].name()
            << " (" << p.second.first << ", one at " << p.second.second << ")";
    }
    Info<< endl;
    runSummary::set("touchingFacesRemoved", double(nOut));
    return nOut;
}

} // End namespace Foam
