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

#include "crossingParts.H"
#include "cutTriangle.H"
#include "cellBoxTree.H"
#include "partsAround.H"
#include "patchKinds.H"
#include "triSurfModifier.H"
#include "threadBudget.H"
#include "scopeTimer.H"
#include "runSummary.H"
#include <array>
#include <cstring>
#include <map>
#include <set>
#include <unordered_map>

# ifdef USE_OMP
#include <omp.h>
# endif

namespace Foam
{

namespace
{

typedef std::array<label, 3> three;
typedef std::pair<label, label> two;

//- where an edge passes through a triangle of another part
struct hit { label edge, tri; };
inline bool operator<(const hit& a, const hit& b) { return a.edge != b.edge ? a.edge < b.edge : a.tri < b.tri; }
inline bool operator==(const hit& a, const hit& b) { return a.edge == b.edge && a.tri == b.tri; }

//- the line along which two triangles cross
struct crossing { label t, u; hit a, b; };

//- six times the volume of four points, the same number whichever order they come in but for its sign.
//- doubt: it is nought but for the rounding
scalar volume(const pointField& p, label a, label b, label c, label d, bool& doubt)
{
    label sign = 1;
    if( a > b ) { std::swap(a, b); sign = -sign; }
    if( c > d ) { std::swap(c, d); sign = -sign; }
    if( a > c ) { std::swap(a, c); sign = -sign; }
    if( b > d ) { std::swap(b, d); sign = -sign; }
    if( b > c ) { std::swap(b, c); sign = -sign; }
    const vector x = p[b] - p[a], y = p[c] - p[a], z = p[d] - p[a];
    const scalar v = x & (y ^ z);
    if( mag(v) <= 1e-12*mag(x)*mag(y)*mag(z) ) doubt = true;
    return sign*v;
}

template<class T> void sortUnique(std::vector<T>& v)
{
    std::sort(v.begin(), v.end());
    v.erase(std::unique(v.begin(), v.end()), v.end());
}

} // End anonymous namespace


crossingParts::whole& crossingParts::leftOut()
{
    static whole parts;
    return parts;
}

label crossingParts::trim(triSurf& surf, const dictionary& meshDict)
{
    const label nTri = surf.size();
    if( nTri < 8 || Pstream::parRun() ) return 0;
    scopeTimer timer("start: parts that cross");
    const label nt = threadBudget::requested();

    // Each pass of the quality loop reads the same surface again: what came of it is kept
    static struct { unsigned long long stamp = 0; label n = 0; std::vector<point> p; std::vector<labelledTri> f; std::vector<edge> e; } kept;
    unsigned long long stamp = 0;
    {
        const label nP = surf.points().size(), block = 65536, nB = (nP + nTri)/block + 1;
        std::vector<unsigned long long> of(nB, 0);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nt) schedule(dynamic, 1)
        # endif
        for( label b = 0; b < nB; ++b )
        {
            unsigned long long h = 1469598103934665603ULL;
            const auto put = [&](const unsigned long long x) { h = (h ^ x)*1099511628211ULL; h ^= h >> 31; };
            for( label i = b*block; i < min((b + 1)*block, nP + nTri); ++i )
                if( i < nP )
                    for( direction d = 0; d < 3; ++d )
                    {
                        unsigned long long x = 0;
                        const double y = surf.points()[i][d];
                        std::memcpy(&x, &y, sizeof(x));
                        put(x);
                    }
                else
                {
                    const labelledTri& t = surf[i - nP];
                    for( label k = 0; k < 3; ++k ) put(t[k]);
                    put(t.region());
                }
            of[b] = h;
        }
        stamp = 1469598103934665603ULL ^ static_cast<unsigned long long>(nP);
        for( const unsigned long long x : of ) { stamp = (stamp ^ x)*1099511628211ULL; stamp ^= stamp >> 31; }
        for( const char x : patchKinds(surf, meshDict) ) stamp = (stamp ^ static_cast<unsigned long long>(x))*1099511628211ULL;
        if( !stamp ) stamp = 1;
    }
    DynList<label> facetSubsets, pointSubsets, edgeSubsets;
    surf.facetSubsetIndices(facetSubsets);
    surf.pointSubsetIndices(pointSubsets);
    surf.edgeSubsetIndices(edgeSubsets);
    const bool plain = !facetSubsets.size() && !pointSubsets.size() && !edgeSubsets.size();
    if( kept.stamp == stamp && (!kept.n || plain) )
    {
        if( !kept.n ) return 0;
        {
            triSurfModifier change(surf);
            change.pointsAccess().setSize(kept.p.size());
            forAll(change.pointsAccess(), i) change.pointsAccess()[i] = kept.p[i];
            change.facetsAccess().setSize(kept.f.size());
            forAll(change.facetsAccess(), i) change.facetsAccess()[i] = kept.f[i];
            change.featureEdgesAccess().setSize(kept.e.size());
            forAll(change.featureEdgesAccess(), i) change.featureEdgesAccess()[i] = kept.e[i];
        }
        surf.clearAddressing();
        surf.clearGeometry();
        return kept.n;
    }
    kept.stamp = stamp;
    kept.n = 0;
    kept.p.clear(); kept.f.clear(); kept.e.clear();
    leftOut() = whole();

    const pointField& sp = surf.points();
    const VRWGraph& edgeFacets = surf.edgeFacets();
    const VRWGraph& facetEdges = surf.facetEdges();
    const auto& edges = surf.edges();
    const label nPoints = sp.size(), nEdges = label(edges.size());

    // ---- the closed pieces, joined over the edges
    std::vector<label> parent(nTri);
    for( label t = 0; t < nTri; ++t ) parent[t] = t;
    const auto root = [](std::vector<label>& of, label x)
    {
        while( of[x] != x ) { of[x] = of[of[x]]; x = of[x]; }
        return x;
    };
    const auto join = [&](std::vector<label>& of, label a, label b)
    {
        a = root(of, a); b = root(of, b);
        if( a != b ) of[max(a, b)] = min(a, b);
    };
    for( label e = 0; e < nEdges; ++e )
        for( label i = 1; i < edgeFacets.sizeOfRow(e); ++i ) join(parent, edgeFacets(e, 0), edgeFacets(e, i));
    std::vector<label> pieceOf(nTri, -1), rootOf;
    for( label t = 0; t < nTri; ++t )
    {
        const label r = root(parent, t);
        if( r == t ) { pieceOf[t] = label(rootOf.size()); rootOf.push_back(t); }
        else pieceOf[t] = pieceOf[r];
    }
    const label nPieces = label(rootOf.size());
    if( nPieces < 2 ) return 0;
    std::vector<char> closed(nPieces, 1);
    for( label e = 0; e < nEdges; ++e ) if( edgeFacets.sizeOfRow(e) != 2 ) closed[pieceOf[edgeFacets(e, 0)]] = 0;
    std::vector<point> lo(nPieces, point(GREAT, GREAT, GREAT)), hi(nPieces, point(-GREAT, -GREAT, -GREAT));
    std::vector<label> count(nPieces, 0);
    for( label t = 0; t < nTri; ++t )
    {
        const label c = pieceOf[t];
        ++count[c];
        for( label k = 0; k < 3; ++k ) { lo[c] = Foam::min(lo[c], sp[surf[t][k]]); hi[c] = Foam::max(hi[c], sp[surf[t][k]]); }
    }
    point all0 = lo[0], all1 = hi[0];
    for( label c = 1; c < nPieces; ++c ) { all0 = Foam::min(all0, lo[c]); all1 = Foam::max(all1, hi[c]); }
    const scalar size = mag(all1 - all0);
    if( size < VSMALL ) return 0;

    // ---- the pairs of triangles of two closed pieces whose boxes meet
    const auto meet = [](const point& a0, const point& a1, const point& b0, const point& b1)
    {
        for( direction d = 0; d < 3; ++d ) if( a0[d] > b1[d] || b0[d] > a1[d] ) return false;
        return true;
    };
    std::vector<char> near(nPieces, 0);
    {
        std::vector<label> order;
        for( label c = 0; c < nPieces; ++c ) if( closed[c] ) order.push_back(c);
        std::sort(order.begin(), order.end(), [&](const label a, const label b) { return lo[a].x() != lo[b].x() ? lo[a].x() < lo[b].x() : a < b; });
        for( size_t i = 0; i < order.size(); ++i )
            for( size_t j = i + 1; j < order.size() && lo[order[j]].x() <= hi[order[i]].x(); ++j )
                if( meet(lo[order[i]], hi[order[i]], lo[order[j]], hi[order[j]]) ) near[order[i]] = near[order[j]] = 1;
    }
    // (a little more than the triangle: the parts may be moved a hair below, and two boxes that end in the same plane
    // but for a rounding would be missed)
    const vector hair = (1e-7*size)*vector(1, 1, 1);
    const auto boundsOf = [&](const label t, point& a, point& b)
    {
        a = b = sp[surf[t][0]];
        for( label k = 1; k < 3; ++k ) { a = Foam::min(a, sp[surf[t][k]]); b = Foam::max(b, sp[surf[t][k]]); }
        a -= hair;
        b += hair;
    };
    std::vector<two> pairs;
    {
        std::vector<label> of;
        for( label t = 0; t < nTri; ++t ) if( near[pieceOf[t]] ) of.push_back(t);
        if( of.empty() ) return 0;
        const cellBoxTree::grid grid{size/(1L << 20)};
        const label n = label(of.size());
        std::vector<cellBoxTree::box> boxes(n);
        std::vector<vector> normal(n, vector::zero);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nt) schedule(static)
        # endif
        for( label i = 0; i < n; ++i )
        {
            point a, b;
            boundsOf(of[i], a, b);
            for( label d = 0; d < 3; ++d ) { boxes[i].lo[d] = grid.ix(a[d] - all0[d]); boxes[i].hi[d] = grid.ix(b[d] - all0[d]); }
        }
        const cellBoxTree tree(boxes, normal, [&](const label i, point& a, point& b) { boundsOf(of[i], a, b); });
        // (the piece with fewer triangles asks: a box round a car has twelve)
        const auto asks = [&](const label a, const label b) { return count[a] != count[b] ? count[a] < count[b] : a < b; };
        std::vector<std::vector<two> > found(nt);
        # ifdef USE_OMP
        # pragma omp parallel num_threads(nt)
        # endif
        {
            # ifdef USE_OMP
            std::vector<two>& mine = found[omp_get_thread_num()];
            # pragma omp for schedule(dynamic, 64)
            # else
            std::vector<two>& mine = found[0];
            # endif
            for( label i = 0; i < n; ++i )
            {
                const label t = of[i];
                point a, b;
                boundsOf(t, a, b);
                const scalar limit = 1;
                tree.forNear(boxes[i], [](const cellBoxTree::node&) { return scalar(0); }, limit, [&](const label j)
                {
                    const label u = of[j];
                    if( pieceOf[u] == pieceOf[t] || !asks(pieceOf[t], pieceOf[u]) ) return;
                    point c, d;
                    boundsOf(u, c, d);
                    if( meet(a, b, c, d) ) mine.push_back(two(min(t, u), max(t, u)));
                });
            }
        }
        for( const auto& f : found ) pairs.insert(pairs.end(), f.begin(), f.end());
        std::sort(pairs.begin(), pairs.end());
    }
    if( pairs.empty() ) return 0;

    // ---- where they cross
    pointField P(sp);
    // The edges of t through u. Returns how many; doubt: a number was nought but for the rounding
    const auto through = [&](const label t, const label u, crossing& out, label n, bool& doubt, scalar& clear)
    {
        const labelledTri& U = surf[u];
        scalar side[3];
        bool unsure[3];
        for( label k = 0; k < 3; ++k ) { unsure[k] = false; side[k] = volume(P, U[0], U[1], U[2], surf[t][k], unsure[k]); }
        const vector normal = (P[U[1]] - P[U[0]]) ^ (P[U[2]] - P[U[0]]);
        const scalar area = mag(normal);
        for( label k = 0; k < 3; ++k )
        {
            const label a = k, b = (k + 1) % 3;
            const label va = surf[t][a], vb = surf[t][b];
            if( !unsure[a] && !unsure[b] && (side[a] > 0) == (side[b] > 0) ) continue;
            // the line of the edge past the three sides of u
            bool lineUnsure = false;
            label nLeft = 0;
            for( label j = 0; j < 3; ++j )
                if( volume(P, va, vb, U[j], U[(j + 1) % 3], lineUnsure) > 0 ) ++nLeft;
            if( nLeft && nLeft < 3 && !lineUnsure ) continue;
            if( unsure[a] || unsure[b] || lineUnsure ) doubt = true;
            if( (nLeft && nLeft < 3) || (side[a] > 0) == (side[b] > 0) ) continue;
            label e = -1;
            forAllRow(facetEdges, t, i)
            {
                const edge& x = edges[facetEdges(t, i)];
                if( (x.start() == va && x.end() == vb) || (x.start() == vb && x.end() == va) ) e = facetEdges(t, i);
            }
            if( n < 2 ) (n ? out.b : out.a) = hit{e, u};
            ++n;
            if( area > VSMALL ) clear = max(clear, min(mag(side[a]), mag(side[b]))/area);
        }
        return n;
    };
    // (standing on each other is no crossing: a block on the floor, its foot in the plane of it but for the digits of the file)
    const scalar touching = 1e-7*size;
    std::vector<two> cross;                         // the pieces that do
    {
        std::vector<std::vector<two> > found(nt);
        # ifdef USE_OMP
        # pragma omp parallel num_threads(nt)
        # endif
        {
            # ifdef USE_OMP
            std::vector<two>& mine = found[omp_get_thread_num()];
            # pragma omp for schedule(dynamic, 1024)
            # else
            std::vector<two>& mine = found[0];
            # endif
            for( label i = 0; i < label(pairs.size()); ++i )
            {
                crossing c;
                bool doubt = false;
                scalar clear = 0;
                label n = through(pairs[i].first, pairs[i].second, c, 0, doubt, clear);
                n = through(pairs[i].second, pairs[i].first, c, n, doubt, clear);
                if( n != 2 || doubt || clear < touching ) continue;
                const label a = pieceOf[pairs[i].first], b = pieceOf[pairs[i].second];
                const two x(min(a, b), max(a, b));
                if( mine.empty() || mine.back() != x ) mine.push_back(x);
            }
        }
        for( const auto& f : found ) cross.insert(cross.end(), f.begin(), f.end());
        sortUnique(cross);
    }
    if( cross.empty() ) return 0;
    std::vector<char> active(nPieces, 0);
    for( const two& x : cross ) active[x.first] = active[x.second] = 1;
    {
        std::vector<two> left;
        for( const two& x : pairs )
        {
            const label a = pieceOf[x.first], b = pieceOf[x.second];
            if( std::binary_search(cross.begin(), cross.end(), two(min(a, b), max(a, b))) ) left.push_back(x);
        }
        pairs.swap(left);
    }

    // ---- The flow: the closed pieces a point of it lies in. That is the one piece round the domain, which lies in no
    // other. Of several that do in part, bodies stick out through it: by the patch types, or a body has twice the
    // share of its surface inside the domain that the domain's boundary has inside the body. (See
    // meshOctreeInsideOutside.C and cutDistanceField.H)
    const vectorField normals = surf.facetNormals();
    const auto ofClosed = [&](std::vector<label> in)
    {
        std::vector<label> c;
        for( const label r : in ) if( closed[pieceOf[r]] ) c.push_back(r);
        return c;
    };
    std::vector<label> flow;
    label enclosure = -1;
    const word name = [&]() { word w; for( const two& x : cross ) { w = surf.patches()[surf[rootOf[x.first]].region()].name() + " and " + surf.patches()[surf[rootOf[x.second]].region()].name(); break; } return w; }();
    {
        const label enough = 4096;
        std::vector<label> some, place(nPieces, 0);
        std::vector<point> at;
        for( label t = 0; t < nTri; ++t )
        {
            const label c = pieceOf[t];
            if( !active[c] || place[c]++ % (count[c]/enough + 1) || mag(normals[t]) < VSMALL ) continue;
            some.push_back(t);
            const point x = (sp[surf[t][0]] + sp[surf[t][1]] + sp[surf[t][2]])/3.0;
            const vector d = (1e-5*size/mag(normals[t]))*normals[t];
            at.push_back(x + d);
            at.push_back(x - d);
        }
        const partsAround within(surf, at, nt);
        std::map<two, std::pair<scalar, scalar> > area;                 // (piece, other): its area inside, outside
        std::vector<char> outermost(nPieces, 0);
        std::map<std::vector<label>, scalar> around;                    // what lies round the pieces, by area
        for( size_t i = 0; i < some.size(); ++i )
        {
            const label c = pieceOf[some[i]];
            std::vector<label> a = ofClosed(within(label(2*i))), b = ofClosed(within(label(2*i) + 1));
            const bool inA = std::find(a.begin(), a.end(), rootOf[c]) != a.end(), inB = std::find(b.begin(), b.end(), rootOf[c]) != b.end();
            if( inA == inB ) continue;
            const std::vector<label>& out = inA ? b : a;
            const scalar m = mag(normals[some[i]]);
            if( out.empty() ) outermost[c] = 1;
            around[out] += m;
            for( const two& x : cross )
            {
                if( x.first != c && x.second != c ) continue;
                const label o = x.first == c ? x.second : x.first;
                const bool oA = std::find(a.begin(), a.end(), rootOf[o]) != a.end(), oB = std::find(b.begin(), b.end(), rootOf[o]) != b.end();
                if( oA != oB ) continue;
                std::pair<scalar, scalar>& s = area[two(c, o)];
                (oA ? s.first : s.second) += m;
            }
        }
        const std::vector<char> kindOf = patchKinds(surf, meshDict);
        std::vector<char> kind(nPieces, 2);
        for( label t = 0; t < nTri; ++t )
        {
            const label r = surf[t].region();
            char& k = kind[pieceOf[t]];
            k = min(k, r >= 0 && r < label(kindOf.size()) ? kindOf[r] : char(0));
        }
        std::vector<char> body(nPieces, 0);
        for( const two& x : cross )
        {
            if( !outermost[x.first] || !outermost[x.second] ) continue;
            for( label k = 0; k < 2; ++k )
            {
                const label c = k ? x.first : x.second, e = k ? x.second : x.first;
                const std::pair<scalar, scalar> in = area[two(c, e)], of = area[two(e, c)];
                const bool byTypes = kind[c] == 2 && kind[e] == 1, byTypesNot = kind[c] == 1 && kind[e] == 2;
                if( byTypes || (!byTypesNot && in.first > 0 && of.first*(in.first + in.second) <= 0.5*in.first*(of.first + of.second)) )
                    body[c] = 1;
            }
        }
        label n = 0;
        for( label c = 0; c < nPieces; ++c ) if( active[c] && outermost[c] && !body[c] ) { enclosure = c; ++n; }
        if( n > 1 ) enclosure = -1;
        if( n == 1 ) flow.assign(1, rootOf[enclosure]);
        else if( !n )
        {
            // (bodies that overlap inside the domain: what lies round most of them)
            scalar most = 0;
            for( const auto& x : around ) if( x.first.size() == 1 && !active[pieceOf[x.first[0]]] && x.second > most ) { most = x.second; flow = x.first; }
        }
        if( flow.empty() )
        {
            Info<< "Parts that cross: " << name << (cross.size() > 1 ? " and others" : "") << " have no edge in common where they do, and it"
                << " cannot be told which of them bounds the domain (the types in renameBoundary would say). They are left as they are" << endl;
            return 0;
        }
    }

    // ---- Cut them. The numbers of points that lie on another part but for the rounding tell nothing: then, and where
    // what comes out does not close, all of it again with the parts moved a hundred-millionth of the surface's size.
    label nCut = 0;
    std::vector<labelledTri> newTris;               // the parts of the triangles that are divided
    std::vector<label> newOf;                       // which they are parts of
    std::vector<label> cutOf(nTri, -1);             // triangle: its place in cutTris
    std::vector<label> cutTris, firstNew;           // the triangles divided; the first part of each
    std::vector<point> newPoints;
    std::vector<two> lines;                         // the new edges where the parts cross
    std::vector<std::vector<label> > onEdge;        // the points on an edge of the surface, from its lower point on
    std::unordered_map<label, label> edgePlace;     // edge: its place in onEdge
    std::vector<char> keepTri(nTri, 1), keepNew, turnTri(nTri, 0), turnNew;
    std::vector<label> element;                     // of the pieces, joined where no line parts them
    bool sound = false;
    const label tries = 5;
    std::string why;
    for( label attempt = 0; attempt < tries && !sound; ++attempt )
    {
        newTris.clear(); newOf.clear(); cutTris.clear(); firstNew.clear(); newPoints.clear(); lines.clear(); onEdge.clear(); edgePlace.clear();
        std::fill(cutOf.begin(), cutOf.end(), -1);
        std::fill(keepTri.begin(), keepTri.end(), 1);
        std::fill(turnTri.begin(), turnTri.end(), 0);
        if( attempt )
        {
            // (not the piece round the domain: its flat sides stay in their planes)
            std::vector<vector> by(nPieces, vector::zero);
            unsigned long long seed = 88172645463325252ULL + 977ULL*attempt;
            const auto random = [&]() { seed ^= seed << 13; seed ^= seed >> 7; seed ^= seed << 17; return 2*scalar(seed % 1000003)/1000003 - 1; };
            for( label c = 0; c < nPieces; ++c )
                if( active[c] && c != enclosure ) { const scalar x = random(), y = random(), z = random(); by[c] = (1e-8*size)*vector(x, y, z); }
            for( label t = 0; t < nTri; ++t )
                if( active[pieceOf[t]] ) for( label k = 0; k < 3; ++k ) P[surf[t][k]] = sp[surf[t][k]] + by[pieceOf[t]];
        }

        // the lines in which the triangles cross
        std::vector<crossing> cuts;
        bool doubt = false, odd = false;
        {
            std::vector<std::vector<crossing> > found(nt);
            # ifdef USE_OMP
            # pragma omp parallel num_threads(nt) reduction(|| : doubt, odd)
            # endif
            {
                # ifdef USE_OMP
                std::vector<crossing>& mine = found[omp_get_thread_num()];
                # pragma omp for schedule(dynamic, 1024)
                # else
                std::vector<crossing>& mine = found[0];
                # endif
                for( label i = 0; i < label(pairs.size()); ++i )
                {
                    crossing c;
                    c.t = pairs[i].first; c.u = pairs[i].second;
                    bool unsure = false;
                    scalar clear = 0;
                    label n = through(c.t, c.u, c, 0, unsure, clear);
                    n = through(c.u, c.t, c, n, unsure, clear);
                    if( unsure ) doubt = true;
                    if( n == 1 || n > 2 ) odd = true;
                    if( n == 2 ) mine.push_back(c);
                }
            }
            if( (doubt && attempt + 1 < tries) || odd ) { why = odd ? "a line with one end" : "points that lie on another part"; continue; }
            for( const auto& f : found ) cuts.insert(cuts.end(), f.begin(), f.end());
            std::sort(cuts.begin(), cuts.end(), [](const crossing& a, const crossing& b) { return a.t != b.t ? a.t < b.t : a.u < b.u; });
        }

        // the points where they end
        std::vector<hit> hits;
        for( const crossing& c : cuts ) { hits.push_back(c.a); hits.push_back(c.b); }
        // (each line goes on in the next triangle)
        std::sort(hits.begin(), hits.end());
        for( size_t i = 0; i < hits.size(); )
        {
            size_t j = i;
            while( j < hits.size() && hits[j] == hits[i] ) ++j;
            if( j - i != 2 ) odd = true;
            i = j;
        }
        if( odd ) { why = "a line with one end"; continue; }
        sortUnique(hits);
        const label nHits = label(hits.size());
        const auto pointAt = [&](const hit& h) { return nPoints + label(std::lower_bound(hits.begin(), hits.end(), h) - hits.begin()); };
        std::vector<scalar> along(nHits);
        newPoints.resize(nHits);
        for( label i = 0; i < nHits; ++i )
        {
            const edge& e = edges[hits[i].edge];
            const label a = min(e.start(), e.end()), b = max(e.start(), e.end());
            const labelledTri& U = surf[hits[i].tri];
            bool unsure = false;
            const scalar da = mag(volume(P, U[0], U[1], U[2], a, unsure)), db = mag(volume(P, U[0], U[1], U[2], b, unsure));
            along[i] = da/max(da + db, VSMALL);
            newPoints[i] = P[a] + along[i]*(P[b] - P[a]);
        }
        for( label i = 0; i < nHits; )
        {
            label j = i;
            std::vector<std::pair<scalar, label> > order;
            for( ; j < nHits && hits[j].edge == hits[i].edge; ++j ) order.push_back(std::make_pair(along[j], nPoints + j));
            std::sort(order.begin(), order.end());
            edgePlace[hits[i].edge] = label(onEdge.size());
            onEdge.push_back(std::vector<label>());
            for( const auto& x : order ) onEdge.back().push_back(x.second);
            i = j;
        }
        // of each triangle: the lines on it
        struct line { label a, b, other; };
        std::vector<std::pair<label, line> > byTri;
        for( const crossing& c : cuts )
        {
            const label a = pointAt(c.a), b = pointAt(c.b);
            byTri.push_back(std::make_pair(c.t, line{a, b, c.u}));
            byTri.push_back(std::make_pair(c.u, line{a, b, c.t}));
        }
        std::sort(byTri.begin(), byTri.end(), [](const std::pair<label, line>& a, const std::pair<label, line>& b)
            { return a.first != b.first ? a.first < b.first : a.second.other < b.second.other; });
        std::vector<label> firstLine;
        for( label i = 0; i < label(byTri.size()); ++i )
            if( !i || byTri[i].first != byTri[i - 1].first ) { cutOf[byTri[i].first] = label(cutTris.size()); cutTris.push_back(byTri[i].first); firstLine.push_back(i); }
        firstLine.push_back(label(byTri.size()));
        const label nCutTris = label(cutTris.size());

        // the triangles laid flat, seen from the side their normal points to
        const auto flatOf = [&](const label t, vector& ex, vector& ey, point& o)
        {
            o = P[surf[t][0]];
            ex = P[surf[t][1]] - o;
            const vector n = ex ^ (P[surf[t][2]] - o);
            const scalar l = mag(ex);
            if( l < VSMALL || mag(n) < VSMALL ) return false;
            const scalar s = max(l, mag(P[surf[t][2]] - o));
            ex /= l;
            ey = (n/mag(n)) ^ ex;
            ex /= s;
            ey /= s;
            return true;
        };
        const auto positionOf = [&](const label i) -> point { return i < nPoints ? P[i] : newPoints[i - nPoints]; };

        // where three parts cross: on a triangle, the lines of two others cross each other
        struct triple { three key; label cut, a, b; };
        std::vector<triple> triples;
        {
            std::vector<std::vector<triple> > found(nt);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nt) schedule(dynamic, 16)
            # endif
            for( label c = 0; c < nCutTris; ++c )
            {
                # ifdef USE_OMP
                std::vector<triple>& mine = found[omp_get_thread_num()];
                # else
                std::vector<triple>& mine = found[0];
                # endif
                bool several = false;
                for( label i = firstLine[c] + 1; i < firstLine[c + 1]; ++i )
                    if( pieceOf[byTri[i].second.other] != pieceOf[byTri[firstLine[c]].second.other] ) several = true;
                vector ex, ey;
                point o;
                if( !several || !flatOf(cutTris[c], ex, ey, o) ) continue;
                std::vector<std::array<scalar, 4> > at;
                for( label i = firstLine[c]; i < firstLine[c + 1]; ++i )
                {
                    const vector a = positionOf(byTri[i].second.a) - o, b = positionOf(byTri[i].second.b) - o;
                    at.push_back(std::array<scalar, 4>{{a & ex, a & ey, b & ex, b & ey}});
                }
                const auto turn = [](const scalar ax, const scalar ay, const scalar bx, const scalar by, const scalar x, const scalar y)
                {
                    return (bx - ax)*(y - ay) - (by - ay)*(x - ax);
                };
                for( size_t i = 0; i < at.size(); ++i )
                    for( size_t j = i + 1; j < at.size(); ++j )
                    {
                        const label u = byTri[firstLine[c] + i].second.other, w = byTri[firstLine[c] + j].second.other;
                        if( pieceOf[u] == pieceOf[w] ) continue;
                        const auto& a = at[i];
                        const auto& b = at[j];
                        if( (turn(a[0], a[1], a[2], a[3], b[0], b[1]) > 0) == (turn(a[0], a[1], a[2], a[3], b[2], b[3]) > 0)
                         || (turn(b[0], b[1], b[2], b[3], a[0], a[1]) > 0) == (turn(b[0], b[1], b[2], b[3], a[2], a[3]) > 0) ) continue;
                        three key{{cutTris[c], u, w}};
                        std::sort(key.begin(), key.end());
                        mine.push_back(triple{key, c, label(i), label(j)});
                    }
            }
            for( const auto& f : found ) triples.insert(triples.end(), f.begin(), f.end());
            std::sort(triples.begin(), triples.end(), [](const triple& a, const triple& b) { return a.key != b.key ? a.key < b.key : a.cut < b.cut; });
        }
        std::vector<std::vector<std::pair<label, label> > > onLine(byTri.size());       // (point, -)
        bool whole = true;
        for( size_t i = 0; i < triples.size() && whole; i += 3 )
        {
            // (found on each of the three)
            if( i + 2 >= triples.size() || triples[i + 2].key != triples[i].key || triples[i + 1].cut == triples[i].cut || triples[i + 1].cut == triples[i + 2].cut )
            { whole = false; break; }
            const label id = nPoints + label(newPoints.size());
            vector n[3];
            scalar d[3];
            for( label k = 0; k < 3; ++k )
            {
                const labelledTri& t = surf[triples[i].key[k]];
                n[k] = (P[t[1]] - P[t[0]]) ^ (P[t[2]] - P[t[0]]);
                n[k] /= max(mag(n[k]), VSMALL);
                d[k] = n[k] & (P[t[0]] - all0);
            }
            const scalar det = n[0] & (n[1] ^ n[2]);
            if( mag(det) < 1e-9 ) { whole = false; break; }
            newPoints.push_back(all0 + (d[0]*(n[1] ^ n[2]) + d[1]*(n[2] ^ n[0]) + d[2]*(n[0] ^ n[1]))/det);
            for( label k = 0; k < 3; ++k )
            {
                const triple& x = triples[i + k];
                onLine[firstLine[x.cut] + x.a].push_back(std::make_pair(id, 0));
                onLine[firstLine[x.cut] + x.b].push_back(std::make_pair(id, 0));
            }
        }
        if( !whole ) { why = "three parts that cross in one point"; continue; }

        // divide each triangle
        struct division { std::vector<three> tris; std::vector<std::array<char, 3> > fixed; std::vector<label> sides[3]; };
        std::vector<division> parts(nCutTris);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nt) schedule(dynamic, 4) reduction(&& : whole)
        # endif
        for( label c = 0; c < nCutTris; ++c )
        {
            const label t = cutTris[c];
            vector ex, ey;
            point o;
            if( !flatOf(t, ex, ey, o) ) { whole = false; continue; }
            const auto flat = [&](const label i)
            {
                const vector d = positionOf(i) - o;
                return cutTriangle::flat{d & ex, d & ey};
            };
            cutTriangle cut(flat(surf[t][0]), flat(surf[t][1]), flat(surf[t][2]));
            std::vector<label> id(surf[t].begin(), surf[t].begin() + 3);
            std::unordered_map<label, label> local;
            for( label k = 0; k < 3; ++k ) local[surf[t][k]] = k;
            // the points on the sides, in their order
            std::vector<label> chain[3];
            for( label k = 0; k < 3; ++k )
            {
                const label a = surf[t][k], b = surf[t][(k + 1) % 3];
                chain[k].push_back(k);
                forAllRow(facetEdges, t, i)
                {
                    const edge& x = edges[facetEdges(t, i)];
                    if( !((x.start() == a && x.end() == b) || (x.start() == b && x.end() == a)) ) continue;
                    const auto it = edgePlace.find(facetEdges(t, i));
                    if( it == edgePlace.end() ) continue;
                    std::vector<label> on = onEdge[it->second];
                    if( a > b ) std::reverse(on.begin(), on.end());
                    for( const label q : on )
                    {
                        const label l = cut.onRim(chain[k].back(), (k + 1) % 3, flat(q));
                        if( l < 0 ) break;
                        chain[k].push_back(l);
                        local[q] = l;
                        id.push_back(q);
                    }
                }
                chain[k].push_back((k + 1) % 3);
            }
            const auto have = [&](const label q)
            {
                const auto it = local.find(q);
                if( it != local.end() ) return it->second;
                const label l = cut.inside(flat(q));
                if( l >= 0 ) { local[q] = l; id.push_back(q); }
                return l;
            };
            for( label i = firstLine[c]; i < firstLine[c + 1] && cut.good; ++i )
            {
                have(byTri[i].second.a); have(byTri[i].second.b);
                for( const auto& x : onLine[i] ) have(x.first);
            }
            for( label i = firstLine[c]; i < firstLine[c + 1] && cut.good; ++i )
            {
                const label a = have(byTri[i].second.a), b = have(byTri[i].second.b);
                std::vector<std::pair<scalar, label> > order;
                for( const auto& x : onLine[i] )
                {
                    const label q = have(x.first);
                    order.push_back(std::make_pair(sqr(cut.p[q].x - cut.p[a].x) + sqr(cut.p[q].y - cut.p[a].y), q));
                }
                std::sort(order.begin(), order.end());
                label from = a;
                for( const auto& x : order ) { cut.line(from, x.second); from = x.second; }
                cut.line(from, b);
            }
            if( cut.good ) cut.finish();
            if( !cut.good ) { whole = false; continue; }
            division& d = parts[c];
            std::map<two, label> rim;
            for( size_t i = 0; i < cut.v.size(); ++i )
            {
                d.tris.push_back(three{{id[cut.v[i][0]], id[cut.v[i][1]], id[cut.v[i][2]]}});
                d.fixed.push_back(cut.fixed[i]);
                for( label k = 0; k < 3; ++k )
                    if( cut.n[i][k] < 0 ) rim[two(cut.v[i][(k + 1) % 3], cut.v[i][(k + 2) % 3])] = label(i);
            }
            for( label k = 0; k < 3; ++k )
                for( size_t i = 0; i + 1 < chain[k].size(); ++i )
                {
                    const auto it = rim.find(two(chain[k][i], chain[k][i + 1]));
                    if( it == rim.end() ) { whole = false; break; }
                    d.sides[k].push_back(it->second);
                }
        }
        if( !whole ) { why = "a triangle that could not be divided"; continue; }
        firstNew.assign(1, 0);
        for( label c = 0; c < nCutTris; ++c )
        {
            for( const three& x : parts[c].tris )
            {
                newTris.push_back(labelledTri(x[0], x[1], x[2], surf[cutTris[c]].region()));
                newOf.push_back(cutTris[c]);
            }
            firstNew.push_back(label(newTris.size()));
        }
        const label nNew = label(newTris.size());

        // ---- the parts that no line divides: each lies on one side of all the others
        element.resize(nTri + nNew);
        for( label i = 0; i < nTri + nNew; ++i ) element[i] = i;
        for( label e = 0; e < nEdges; ++e )
        {
            if( edgeFacets.sizeOfRow(e) != 2 ) continue;
            const label t = edgeFacets(e, 0), u = edgeFacets(e, 1);
            if( cutOf[t] < 0 && cutOf[u] < 0 ) { join(element, t, u); continue; }
            // (from the lower point of the edge on)
            std::vector<label> of[2];
            for( label s = 0; s < 2; ++s )
            {
                const label x = s ? u : t;
                if( cutOf[x] < 0 ) { of[s].push_back(x); continue; }
                for( label k = 0; k < 3; ++k )
                {
                    const label a = surf[x][k], b = surf[x][(k + 1) % 3];
                    if( !((edges[e].start() == a && edges[e].end() == b) || (edges[e].start() == b && edges[e].end() == a)) ) continue;
                    for( const label i : parts[cutOf[x]].sides[k] ) of[s].push_back(nTri + firstNew[cutOf[x]] + i);
                    if( a > b ) std::reverse(of[s].begin(), of[s].end());
                }
            }
            if( of[0].size() != of[1].size() ) { whole = false; break; }
            for( size_t i = 0; i < of[0].size(); ++i ) join(element, of[0][i], of[1][i]);
        }
        if( !whole ) { why = "an edge divided on one side"; continue; }
        std::vector<std::pair<two, label> > ends;                       // the sides on a line, and their part
        for( label c = 0; c < nCutTris; ++c )
        {
            std::map<two, label> first;
            for( size_t i = 0; i < parts[c].tris.size(); ++i )
                for( label k = 0; k < 3; ++k )
                {
                    const label a = parts[c].tris[i][(k + 1) % 3], b = parts[c].tris[i][(k + 2) % 3], me = nTri + firstNew[c] + label(i);
                    const two x(min(a, b), max(a, b));
                    if( parts[c].fixed[i][k] ) { ends.push_back(std::make_pair(x, me)); continue; }
                    const auto it = first.insert(std::make_pair(x, me));
                    if( !it.second ) join(element, it.first->second, me);
                }
        }
        for( label i = 0; i < nTri + nNew; ++i ) element[i] = root(element, i);

        // each asked at its largest triangle: the flow on one side of it, and it is a wall of the domain. Where the answer
        // is no for a whole part that no line divides, its other triangles are asked too: a box that lies with its largest
        // side flat against another part has the flow round all its other sides (it was left out as a whole, and finer
        // cells did not bring it back). Not so for the pieces of a divided part: those must close along the lines
        const auto trianglePoints = [&](const label i, point* x)
        {
            const labelledTri& t = i < nTri ? surf[i] : newTris[i - nTri];
            for( label k = 0; k < 3; ++k ) x[k] = positionOf(t[k]);
        };
        std::map<label, std::pair<scalar, label> > largest;
        for( label i = 0; i < nTri + nNew; ++i )
        {
            const label t = i < nTri ? i : newOf[i - nTri];
            if( (i < nTri && cutOf[i] >= 0) || !closed[pieceOf[t]] ) continue;
            point x[3];
            trianglePoints(i, x);
            const scalar a = mag((x[1] - x[0]) ^ (x[2] - x[0]));
            std::pair<scalar, label>& l = largest.insert(std::make_pair(element[i], std::make_pair(scalar(-1), -1))).first->second;
            if( a > l.first ) l = std::make_pair(a, i);
        }
        std::map<label, two> answer;                                    // (keep, the side of the flow: 1 the normal's)
        const auto ask = [&](const std::vector<std::pair<label, label> >& asked)                // (element, triangle)
        {
            std::vector<point> at;
            for( const auto& l : asked )
            {
                point x[3];
                trianglePoints(l.second, x);
                const vector n = (x[1] - x[0]) ^ (x[2] - x[0]);
                const scalar a = max(mag(n), VSMALL);
                const vector d = (min(1e-6*size, 0.01*std::sqrt(a))/a)*n;
                const point m = (x[0] + x[1] + x[2])/3.0;
                at.push_back(m + d);
                at.push_back(m - d);
            }
            const partsAround within(surf, at, nt);
            for( size_t i = 0; i < asked.size(); ++i )
            {
                const bool a = ofClosed(within(label(2*i))) == flow, b = ofClosed(within(label(2*i) + 1)) == flow;
                const auto it = answer.insert(std::make_pair(asked[i].first, two(0, 0)));
                if( it.second || (!it.first->second.first && a != b) ) it.first->second = two(a != b, a ? 1 : -1);
            }
        };
        std::vector<std::pair<label, label> > asked;
        for( const auto& l : largest ) asked.push_back(std::make_pair(l.first, l.second.second));
        ask(asked);
        asked.clear();
        std::vector<char> divided(nPieces, 0);
        for( label c = 0; c < nCutTris; ++c ) divided[pieceOf[cutTris[c]]] = 1;
        // (of a large part some twenty to forty thousand spread over it: a million inside another part took 5 s and 390 MB)
        std::vector<label> sizeOf(nPieces, 0), seen(nPieces, 0);
        for( label t = 0; t < nTri; ++t ) ++sizeOf[pieceOf[t]];
        for( label i = 0; i < nTri; ++i )
        {
            if( divided[pieceOf[i]] || !closed[pieceOf[i]] || seen[pieceOf[i]]++ % (1 + sizeOf[pieceOf[i]]/20000) ) continue;
            const auto l = largest.find(element[i]);
            if( l != largest.end() && l->second.second != i && !answer[element[i]].first ) asked.push_back(std::make_pair(element[i], i));
        }
        if( !asked.empty() ) ask(asked);
        // (the normals all to the same side of the new surface, as those of the piece round the domain were)
        label sense = 0;
        for( label pass = 0; pass < 2 && !sense; ++pass )
            for( label i = 0; i < nTri + nNew && !sense; ++i )
            {
                const label t = i < nTri ? i : newOf[i - nTri];
                if( (i < nTri && cutOf[i] >= 0) || (pass ? !active[pieceOf[t]] : pieceOf[t] != enclosure) ) continue;
                const two& x = answer[element[i]];
                if( x.first ) sense = x.second;
            }
        keepNew.assign(nNew, 1);
        turnNew.assign(nNew, 0);
        for( label i = 0; i < nTri + nNew; ++i )
        {
            const label t = i < nTri ? i : newOf[i - nTri];
            if( i < nTri && cutOf[i] >= 0 ) { keepTri[i] = 0; continue; }
            if( !closed[pieceOf[t]] ) continue;
            const two& x = answer[element[i]];
            (i < nTri ? keepTri[i] : keepNew[i - nTri]) = x.first ? 1 : 0;
            if( active[pieceOf[t]] && x.second != sense ) (i < nTri ? turnTri[i] : turnNew[i - nTri]) = 1;
        }

        // ---- closed again: along each line two of the four parts that meet there stay
        std::sort(ends.begin(), ends.end());
        label nLines = 0;
        for( size_t i = 0; i < ends.size() && whole; )
        {
            size_t j = i;
            label stay = 0;
            for( ; j < ends.size() && ends[j].first == ends[i].first; ++j ) if( keepNew[ends[j].second - nTri] ) ++stay;
            if( j - i != 4 || (stay != 2 && stay != 0) ) { whole = false; why = "a surface that does not close"; }
            if( stay == 2 ) { lines.push_back(ends[i].first); ++nLines; }
            i = j;
        }
        if( !whole ) continue;
        sound = true;
        nCut = nCutTris;
    }
    if( !sound )
    {
        Info<< "Parts that cross: " << name << (cross.size() > 1 ? " and others" : "") << " have no edge in common where they do, and"
            << " could not be cut there (" << why << "). They are left as they are" << endl;
        runSummary::set("crossingPartsLeft", double(cross.size()));
        return 0;
    }
    if( !nCut ) return 0;

    // ---- the new surface
    std::vector<label> facetTo(nTri, -1);
    std::vector<labelledTri> f;
    label nLeftOut = 0;
    const auto put = [&](labelledTri t, const bool turned)
    {
        if( turned ) std::swap(t[1], t[2]);
        f.push_back(t);
    };
    for( label t = 0; t < nTri; ++t )
        if( keepTri[t] ) { facetTo[t] = label(f.size()); put(surf[t], turnTri[t]); }
        else if( cutOf[t] < 0 ) ++nLeftOut;
    {
        std::vector<char> gone(nPieces, 1);
        for( label t = 0; t < nTri; ++t ) if( keepTri[t] || cutOf[t] >= 0 || active[pieceOf[t]] ) gone[pieceOf[t]] = 0;
        std::map<label, label> nameOf;
        for( label t = 0; t < nTri; ++t )
        {
            const label r = surf[t].region();
            if( !gone[pieceOf[t]] || r < 0 || r >= surf.patches().size() ) continue;
            const auto name = nameOf.insert(std::make_pair(r, label(leftOut().names.size())));
            if( name.second ) leftOut().names.push_back(surf.patches()[r].name());
            leftOut().triangles.push_back(triangle{sp[surf[t][0]], sp[surf[t][1]], sp[surf[t][2]], name.first->second});
        }
    }
    std::vector<two> newFrom;                       // (new facet, the old one)
    for( size_t i = 0; i < newTris.size(); ++i ) if( keepNew[i] ) { newFrom.push_back(two(label(f.size()), newOf[i])); put(newTris[i], turnNew[i]); }

    // feature edges: those that are left of the old ones, and the lines where the parts cross. (Between two patches
    // the border of the patches says so already, and a surface without feature edges stays one)
    std::vector<edge> features;
    {
        std::map<label, std::vector<label> > edgesAt;
        std::vector<char> wanted(nPoints, 0);
        std::map<two, label> label2;
        forAll(surf.featureEdges(), i) { const edge& e = surf.featureEdges()[i]; label2[two(min(e.start(), e.end()), max(e.start(), e.end()))] = -1; }
        if( !label2.empty() )
            for( label e = 0; e < nEdges; ++e )
            {
                const auto it = label2.find(two(min(edges[e].start(), edges[e].end()), max(edges[e].start(), edges[e].end())));
                if( it != label2.end() ) it->second = e;
            }
        std::set<two> stay;
        for( const auto& x : newFrom )
            for( label k = 0; k < 3; ++k ) { const label a = f[x.first][k], b = f[x.first][(k + 1) % 3]; stay.insert(two(min(a, b), max(a, b))); }
        for( const auto& x : label2 )
        {
            const label e = x.second;
            if( e < 0 ) continue;
            const auto it = edgePlace.find(e);
            std::vector<label> chain(1, x.first.first);
            if( it != edgePlace.end() ) chain.insert(chain.end(), onEdge[it->second].begin(), onEdge[it->second].end());
            chain.push_back(x.first.second);
            bool uncut = false;
            forAllRow(edgeFacets, e, i) uncut = uncut || keepTri[edgeFacets(e, i)];
            for( size_t i = 0; i + 1 < chain.size(); ++i )
            {
                const two y(min(chain[i], chain[i + 1]), max(chain[i], chain[i + 1]));
                if( (chain.size() == 2 && uncut) || stay.count(y) ) features.push_back(edge(y.first, y.second));
            }
        }
        std::map<two, std::pair<label, bool> > regions;                 // line: (a region at it, all the same)
        for( const two& x : lines ) regions[x] = std::make_pair(-1, true);
        for( const auto& x : newFrom )
            for( label k = 0; k < 3; ++k )
            {
                const label a = f[x.first][k], b = f[x.first][(k + 1) % 3], r = f[x.first].region();
                const auto it = regions.find(two(min(a, b), max(a, b)));
                if( it == regions.end() ) continue;
                if( it->second.first < 0 ) it->second.first = r;
                else if( it->second.first != r ) it->second.second = false;
            }
        for( const auto& x : regions )
            if( !label2.empty() || x.second.second ) features.push_back(edge(x.first.first, x.first.second));
    }

    // the points in use
    std::vector<point> p(nPoints + newPoints.size());
    for( label i = 0; i < nPoints; ++i ) p[i] = P[i];
    for( size_t i = 0; i < newPoints.size(); ++i ) p[nPoints + i] = newPoints[i];
    std::vector<label> pointTo(p.size(), -1);
    for( const labelledTri& t : f ) for( label k = 0; k < 3; ++k ) pointTo[t[k]] = 0;
    label nUsed = 0;
    for( size_t i = 0; i < p.size(); ++i ) if( !pointTo[i] ) { p[nUsed] = p[i]; pointTo[i] = nUsed++; }
    p.resize(nUsed);
    for( labelledTri& t : f ) for( label k = 0; k < 3; ++k ) t[k] = pointTo[t[k]];
    for( edge& e : features ) e = edge(pointTo[e.start()], pointTo[e.end()]);

    std::vector<std::vector<label> > inSubset(nTri);
    if( facetSubsets.size() )
        for( const auto& x : newFrom )
        {
            DynList<label> of;
            surf.facetInSubsets(x.second, of);
            forAll(of, i) inSubset[x.second].push_back(of[i]);
        }
    {
        labelLongList to(nTri);
        forAll(to, t) to[t] = facetTo[t];
        labelLongList pTo(nPoints);
        forAll(pTo, i) pTo[i] = pointTo[i];
        surf.updateFacetsSubsets(to);
        surf.updatePointSubsets(pTo);
        labelLongList none(surf.featureEdges().size(), -1);
        surf.updateEdgeSubsets(none);
        triSurfModifier change(surf);
        change.pointsAccess().setSize(p.size());
        forAll(change.pointsAccess(), i) change.pointsAccess()[i] = p[i];
        change.facetsAccess().setSize(f.size());
        forAll(change.facetsAccess(), i) change.facetsAccess()[i] = f[i];
        change.featureEdgesAccess().setSize(features.size());
        forAll(change.featureEdgesAccess(), i) change.featureEdgesAccess()[i] = features[i];
    }
    surf.clearAddressing();
    surf.clearGeometry();
    for( const auto& x : newFrom ) for( const label s : inSubset[x.second] ) surf.addFacetToSubset(s, x.first);

    scalar length = 0;
    for( const two& x : lines ) length += mag(p[pointTo[x.first]] - p[pointTo[x.second]]);
    Info<< "Parts that cross: " << name << (cross.size() > 1 ? " and others" : "") << " have no edge in common where they do (" << label(cross.size())
        << (cross.size() > 1 ? " pairs" : " pair") << " of closed parts). For a snapped mesh they are cut along that line, "
        << length << " m long, and " << nLeftOut << " triangles that do not bound the domain are left out" << endl;
    runSummary::set("crossingPartsCut", double(cross.size()));
    kept.n = nCut;
    kept.p.swap(p);
    kept.f.swap(f);
    kept.e.swap(features);
    return nCut;
}

} // End namespace Foam

// ************************************************************************* //
