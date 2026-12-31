/*---------------------------------------------------------------------------*\
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  random_blocks: small random meshes with squashed faces and edges without length, put through flatFaces::fold
  (foldFlatFaces.C), and what comes back checked: closed cells, closed boundary, patches, subsets, points of the walls,
  volumes, skewness, faces turned over, and what is left. Everything of a mesh follows from its number.
  Run by check_random_blocks.sh. By hand:

    random_blocks -first A -last B [-procs N] [-out FILE] [-big]    a line for each mesh (tabs between the columns)
    random_blocks -one SEED [-dump DIR] [-skip 3,7] [-words 1]      one mesh, told in words; DIR: the mesh before and after
    random_blocks -reduce SEED CODE [-dump DIR]                     the mesh made as small as it stays wrong by CODE
    common: -limit S (a mesh that takes longer is stopped), -twice 0 (no second call), -kind NAME (this fault alone)

  A mesh is a block of hexahedra (thin layers, warped points, several patches, cells taken out, cells divided and joined,
  points put into edges, faces split) and gets 1 to 10 faults. Every operation on it keeps each cell closed: the faults
  are in the places of the points only. They are far worse than those of real meshes.
  Columns: seed; codes, or ok; cells faces points; squashed faces before and after, edges without length before and
  after; changes, changes of a second call, points moved, points made two; ms; hash of the mesh; flags; block; faults;
  what is left by fault; details. Codes that begin with i_ are information only. Flag F: cells without volume in the
  block, looked at for crashes and closed cells only.
\*---------------------------------------------------------------------------*/
#include "Time.H"
#include "OSspecific.H"
#include "OFstream.H"
#include <fstream>
#include <omp.h>
#include "flatFaces.H"
#include "parallelLists.H"
#include "localFaceQuality.H"
#include "polyMeshGen.H"
#include "polyMeshGenModifier.H"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdarg>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <functional>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>
#include <fcntl.h>
#include <fenv.h>
#include <signal.h>
#include <sys/mman.h>
#include <sys/wait.h>
#include <unistd.h>

using namespace Foam;

namespace fz
{
typedef std::vector<int> Ring;

// ---------------------------------------------------------------- random numbers
struct Rng
{
    uint64_t s[4];
    static uint64_t mix(uint64_t& x)
    {
        x += 0x9e3779b97f4a7c15ull;
        uint64_t z = x;
        z = (z ^ (z >> 30))*0xbf58476d1ce4e5b9ull;
        z = (z ^ (z >> 27))*0x94d049bb133111ebull;
        return z ^ (z >> 31);
    }
    Rng(const uint64_t seed, const uint64_t stream)
    {
        uint64_t x = seed*0x2545F4914F6CDD1Dull ^ (stream*0x9E3779B97F4A7C15ull + 0x632BE59BD9B4E019ull);
        for( auto& a : s ) a = mix(x);
    }
    uint64_t next()
    {
        const auto rotl = [](const uint64_t x, const int k) { return (x << k) | (x >> (64 - k)); };
        const uint64_t result = rotl(s[1]*5, 7)*9, t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45);
        return result;
    }
    double u() { return double(next() >> 11)*0x1.0p-53; }
    double in(const double a, const double b) { return a + (b - a)*u(); }
    double logIn(const double a, const double b) { return std::exp(in(std::log(a), std::log(b))); }
    int upTo(const int n) { return n < 2 ? 0 : int(next() % uint64_t(n)); }          // 0 to n - 1
    bool chance(const double p) { return u() < p; }
    template<class T> const T& of(const std::vector<T>& v) { return v[upTo(v.size())]; }
    template<class T> void shuffle(std::vector<T>& v) { for( int i = v.size(); i > 1; --i ) std::swap(v[i - 1], v[upTo(i)]); }
    vector direction()
    {
        while( true )
        {
            const vector d(in(-1, 1), in(-1, 1), in(-1, 1));
            const double m = magSqr(d);
            if( m > 1e-2 && m <= 1 ) return d/Foam::sqrt(m);
        }
    }
};

// ---------------------------------------------------------------- the mesh while it is being made
struct Fc
{
    Ring v;                                             // seen from the owner: anticlockwise, its normal points out
    int own = -1, nei = -1, patch = -1, tag = -1;       // tag: the defect that made it
    bool dead() const { return v.empty(); }
};

inline vector areaOf(const std::vector<point>& P, const Ring& v)
{
    const int n = v.size();
    if( n == 3 ) return 0.5*((P[v[1]] - P[v[0]]) ^ (P[v[2]] - P[v[0]]));
    point a(vector::zero);
    for( const int x : v ) a += P[x];
    a /= n;
    vector s(vector::zero);
    for( int i = 0; i < n; ++i ) s += (P[v[(i + 1) % n]] - P[v[i]]) ^ (a - P[v[i]]);
    return 0.5*s;
}
inline double diagSqr(const std::vector<point>& P, const Ring& v)
{
    point lo = P[v[0]], hi = lo;
    for( const int x : v ) { lo = min(lo, P[x]); hi = max(hi, P[x]); }
    return magSqr(hi - lo);
}
inline point centreOf(const std::vector<point>& P, const Ring& v, const vector& S, const bool flat)
{
    const int n = v.size();
    point a(vector::zero);
    for( const int x : v ) a += P[x];
    a /= n;
    if( n == 3 || flat ) return a;
    const vector h = S/(mag(S) + VSMALL);
    double sum = 0;
    vector c(vector::zero);
    for( int i = 0; i < n; ++i )
    {
        const point &p = P[v[i]], &q = P[v[(i + 1) % n]];
        const double t = ((q - p) ^ (a - p)) & h;
        sum += t;
        c += t*(p + q + a);
    }
    return sum > VSMALL ? point(c/(3*sum)) : a;
}

struct Chain { Ring f, c; bool closed = false; };       // round an edge: f0 c0 f1 c1 ... (open: one face more than cells)

struct Msh
{
    std::vector<point> P;
    std::vector<double> pSize;                          // the shortest edge at a point in the block without defects
    std::vector<int> pTag;
    std::vector<Fc> F;
    std::vector<char> there;                            // the cells
    int nPatch = 1, nx = 0, ny = 0, nz = 0, nl = 0;
    double size = 1;

    int lat(const int i, const int j, const int k) const { return i + (nx + 1)*(j + (ny + 1)*k); }
    int cel(const int i, const int j, const int k) const { return i + nx*(j + ny*k); }
    int add(const point& x, const int tag) { P.push_back(x); pTag.push_back(tag); return int(P.size()) - 1; }

    //- where the edge between a and b starts in the loop, -1: it has none
    static int side(const Ring& v, const int a, const int b)
    {
        const int n = v.size();
        for( int i = 0; i < n; ++i )
        {
            const int x = v[i], y = v[i + 1 < n ? i + 1 : 0];
            if( (x == a && y == b) || (x == b && y == a) ) return i;
        }
        return -1;
    }
    static int place(const Ring& v, const int a)
    {
        const auto it = std::find(v.begin(), v.end(), a);
        return it == v.end() ? -1 : int(it - v.begin());
    }
    //- these points (in their order from a to b) into the edge between a and b
    static bool put(Ring& v, const int a, const int b, const Ring& mids)
    {
        const int i = side(v, a, b);
        if( i < 0 ) return false;
        Ring in(mids);
        if( v[i] != a ) std::reverse(in.begin(), in.end());
        v.insert(v.begin() + i + 1, in.begin(), in.end());
        return true;
    }
    Ring facesWith(const int a, const int b) const
    {
        Ring fs;
        for( size_t f = 0; f < F.size(); ++f ) if( !F[f].dead() && side(F[f].v, a, b) >= 0 ) fs.push_back(f);
        return fs;
    }
    void splitEdge(const int a, const int b, const Ring& mids)
    {
        for( const int f : facesWith(a, b) ) put(F[f].v, a, b, mids);
    }
    //- the face divided between its i-th and its j-th point; the number of the new one (from j on)
    int splitFace(const int f, int i, int j, const int tag)
    {
        if( i > j ) std::swap(i, j);
        const Ring v = F[f].v;
        Ring one(v.begin() + i, v.begin() + j + 1), two(v.begin() + j, v.end());
        two.insert(two.end(), v.begin(), v.begin() + i + 1);
        Fc g = F[f];
        F[f].v = one;
        g.v = two;
        g.tag = tag;
        F.push_back(g);
        return int(F.size()) - 1;
    }
    //- points into the i-th edge of face f alone, and beside it, between the same cells, the squashed face that closes them again
    int flatOn(const int f, const int i, const Ring& mids, const int tag)
    {
        Ring& v = F[f].v;
        const int a = v[i], b = v[(i + 1) % v.size()];
        v.insert(v.begin() + i + 1, mids.begin(), mids.end());
        Fc g = F[f];
        g.v = {a, b};
        g.v.insert(g.v.end(), mids.rbegin(), mids.rend());
        g.tag = tag;
        F.push_back(g);
        return int(F.size()) - 1;
    }
    //- the faces and cells round an edge
    bool round(const int a, const int b, std::vector<Chain>& chains) const
    {
        chains.clear();
        const Ring fs = facesWith(a, b);
        std::vector<char> used(fs.size(), 0);
        const auto other = [&](const int c, const int f)
        {
            for( size_t i = 0; i < fs.size(); ++i ) if( fs[i] != f && !used[i] && (F[fs[i]].own == c || F[fs[i]].nei == c) ) return int(i);
            return -1;
        };
        for( int pass = 0; pass < 2; ++pass )
            for( size_t i = 0; i < fs.size(); ++i )
            {
                if( used[i] || (!pass && F[fs[i]].nei >= 0) ) continue;
                Chain ch;
                ch.closed = pass;
                used[i] = 1;
                int f = fs[i], c = F[f].own;
                ch.f.push_back(f);
                while( true )
                {
                    ch.c.push_back(c);
                    const int k = other(c, f);
                    if( k < 0 )
                    {
                        if( pass && (F[fs[i]].own == c || F[fs[i]].nei == c) && ch.f.size() > 1 ) break;
                        return false;
                    }
                    used[k] = 1;
                    f = fs[k];
                    ch.f.push_back(f);
                    if( F[f].nei < 0 ) break;
                    c = F[f].own == c ? F[f].nei : F[f].own;
                }
                if( !pass && F[ch.f.back()].nei >= 0 ) return false;
                chains.push_back(ch);
            }
        return !chains.empty();
    }
    //- A squashed face at an edge between two of the cells round it, or one and the outside (c2 -1: on patch): the faces of the one side
    //- run over the points two, the others over one (both from a to b)
    int openEdge(const int a, const int b, const Ring& side2, const int c1, const int c2, const int patch, const Ring& one, const Ring& two, const int tag)
    {
        int g2 = -1;
        for( const int f : side2 ) if( F[f].own == c1 || F[f].nei == c1 ) g2 = f;
        if( g2 < 0 ) return -1;
        // (does the face of the second side run from a to b, seen from c1?)
        const bool forth = (F[g2].v[side(F[g2].v, a, b)] == a) == (F[g2].own == c1);
        for( const int f : facesWith(a, b) )
            put(F[f].v, a, b, std::find(side2.begin(), side2.end(), f) != side2.end() ? two : one);
        Fc g;
        g.v.push_back(b);
        g.v.insert(g.v.end(), two.rbegin(), two.rend());
        g.v.push_back(a);
        g.v.insert(g.v.end(), one.begin(), one.end());
        if( !forth ) std::reverse(g.v.begin(), g.v.end());
        g.own = c1;
        g.nei = c2;
        g.patch = c2 < 0 ? patch : -1;
        g.tag = tag;
        F.push_back(g);
        return int(F.size()) - 1;
    }
    //- A strip without width along m edges of face f from its i-th point on: f runs over new points in the same places then.
    //- The ends of the strip: one point each, or two
    int strip(const int f, const int i, const int m, const bool openStart, const bool openEnd, const std::function<point(int)>& where, const int tag)
    {
        Ring& v = F[f].v;
        const int n = v.size();
        Ring path, twin;
        for( int k = 0; k <= m; ++k ) path.push_back(v[(i + k) % n]);
        const int before = v[(i + n - 1) % n], after = v[(i + m + 1) % n];
        for( int k = 0; k <= m; ++k ) twin.push_back((k || openStart) && (k < m || openEnd) ? add(where(path[k]), tag) : path[k]);
        for( int k = 0; k <= m; ++k ) F[f].v[(i + k) % n] = twin[k];
        if( openStart ) for( const int g : facesWith(before, path[0]) ) if( g != f ) put(F[g].v, before, path[0], {twin[0]});
        if( openEnd ) for( const int g : facesWith(after, path[m]) ) if( g != f ) put(F[g].v, after, path[m], {twin[m]});
        Fc g = F[f];
        g.v = path;
        for( int k = m; k >= 0; --k ) if( twin[k] != path[k] ) g.v.push_back(twin[k]);
        g.tag = tag;
        F.push_back(g);
        return int(F.size()) - 1;
    }
    Ring neighbours(const int v) const
    {
        std::set<int> u;
        for( const Fc& f : F )
        {
            const int i = place(f.v, v), n = f.v.size();
            if( i < 0 ) continue;
            u.insert(f.v[(i + 1) % n]);
            u.insert(f.v[(i + n - 1) % n]);
        }
        return Ring(u.begin(), u.end());
    }
    //- A point made two with an edge without length between them. The edges at v fall in two groups, each hanging together
    //- over the faces at v: those of the second end at the new point. where: its place, for the points at the ends of its edges
    int splitVertex(const int v, Rng& r, const std::function<point(const Ring&)>& where, const int tag)
    {
        const Ring us = neighbours(v);
        const int n = us.size();
        if( n < 2 ) return -1;
        std::vector<Ring> to(n);
        const auto at = [&](const int u) { return int(std::lower_bound(us.begin(), us.end(), u) - us.begin()); };
        for( const Fc& f : F )
        {
            const int i = place(f.v, v), m = f.v.size();
            if( i < 0 ) continue;
            const int x = at(f.v[(i + 1) % m]), y = at(f.v[(i + m - 1) % m]);
            to[x].push_back(y);
            to[y].push_back(x);
        }
        const auto together = [&](const std::vector<char>& in, const char which)
        {
            int start = -1, all = 0, got = 0;
            for( int k = 0; k < n; ++k ) if( in[k] == which ) { start = k; ++all; }
            if( !all ) return false;
            std::vector<char> seen(n, 0);
            Ring todo(1, start);
            seen[start] = 1;
            while( todo.size() )
            {
                const int k = todo.back();
                todo.pop_back();
                ++got;
                for( const int l : to[k] ) if( in[l] == which && !seen[l] ) { seen[l] = 1; todo.push_back(l); }
            }
            return got == all;
        };
        for( int attempt = 0; attempt < 12; ++attempt )
        {
            std::vector<char> in(n, 0);
            Ring front(1, r.upTo(n));
            in[front[0]] = 1;
            const int wanted = r.chance(0.4) ? 1 : 1 + r.upTo(n - 1);
            for( int got = 1; got < wanted; )
            {
                Ring next;
                for( int k = 0; k < n; ++k ) if( in[k] ) for( const int l : to[k] ) if( !in[l] ) next.push_back(l);
                if( next.empty() ) break;
                in[r.of(next)] = 1;
                ++got;
            }
            if( !together(in, 1) || !together(in, 0) ) continue;
            Ring theirs;
            for( int k = 0; k < n; ++k ) if( in[k] ) theirs.push_back(us[k]);
            const int w = add(where(theirs), tag);
            for( Fc& f : F )
            {
                const int i = place(f.v, v), m = f.v.size();
                if( i < 0 ) continue;
                const bool after = in[at(f.v[(i + 1) % m])], before = in[at(f.v[(i + m - 1) % m])];
                if( after && before ) f.v[i] = w;
                else if( after ) f.v.insert(f.v.begin() + i + 1, w);
                else if( before ) f.v.insert(f.v.begin() + i, w);
            }
            return w;
        }
        return -1;
    }
    void removeCell(const int c, const int patch)
    {
        for( Fc& f : F )
        {
            if( f.dead() ) continue;
            if( f.own == c && f.nei < 0 ) f.v.clear();
            else if( f.own == c )
            {
                std::reverse(f.v.begin(), f.v.end());
                f.own = f.nei;
                f.nei = -1;
                f.patch = patch;
            }
            else if( f.nei == c ) { f.nei = -1; f.patch = patch; }
        }
        there[c] = 0;
    }
    void joinCells(const int c, const int d)
    {
        for( Fc& f : F )
        {
            if( f.dead() ) continue;
            if( (f.own == c && f.nei == d) || (f.own == d && f.nei == c) ) { f.v.clear(); continue; }
            if( f.own == d ) f.own = c;
            if( f.nei == d ) f.nei = c;
        }
        there[d] = 0;
    }
    //- a cell divided by a new face along edges of its faces that go once round it
    bool divide(const int c, const Ring& loop)
    {
        Ring fs;
        for( size_t f = 0; f < F.size(); ++f ) if( !F[f].dead() && (F[f].own == c || F[f].nei == c) ) fs.push_back(f);
        std::map<std::pair<int, int>, Ring> of;
        for( size_t k = 0; k < fs.size(); ++k )
        {
            const Ring& v = F[fs[k]].v;
            for( size_t i = 0; i < v.size(); ++i )
            {
                const int a = v[i], b = v[(i + 1) % v.size()];
                of[{std::min(a, b), std::max(a, b)}].push_back(k);
            }
        }
        std::set<std::pair<int, int>> cut;
        for( size_t i = 0; i < loop.size(); ++i )
        {
            const int a = loop[i], b = loop[(i + 1) % loop.size()];
            const std::pair<int, int> e(std::min(a, b), std::max(a, b));
            if( !of.count(e) || !cut.insert(e).second ) return false;
        }
        std::vector<char> in(fs.size(), 0);
        Ring todo(1, 0);
        in[0] = 1;
        while( todo.size() )
        {
            const int k = todo.back();
            todo.pop_back();
            for( const auto& e : of ) if( !cut.count(e.first) && std::find(e.second.begin(), e.second.end(), k) != e.second.end() )
                for( const int l : e.second ) if( !in[l] ) { in[l] = 1; todo.push_back(l); }
        }
        const int nIn = std::count(in.begin(), in.end(), 1);
        if( nIn < 3 || int(fs.size()) - nIn < 3 ) return false;
        // (seen from c, which keeps the first part, the new face runs against the faces of that part)
        const int a = loop[0], b = loop[1];
        bool forth = false;
        for( const int k : of[{std::min(a, b), std::max(a, b)}] )
            if( in[k] ) forth = (F[fs[k]].v[side(F[fs[k]].v, a, b)] == a) == (F[fs[k]].own == c);
        const int d = there.size();
        there.push_back(1);
        for( size_t k = 0; k < fs.size(); ++k )
            if( !in[k] ) (F[fs[k]].own == c ? F[fs[k]].own : F[fs[k]].nei) = d;
        Fc g;
        g.v = loop;
        if( forth ) std::reverse(g.v.begin(), g.v.end());
        g.own = c;
        g.nei = d;
        F.push_back(g);
        return true;
    }
    //- two faces between the same cells that have one path of edges in common, made one
    bool joinFaces(const int f, const int g)
    {
        if( F[f].own != F[g].own || F[f].nei != F[g].nei || F[f].patch != F[g].patch ) return false;
        const Ring &v = F[f].v, &w = F[g].v;
        const int n = v.size(), m = w.size();
        std::vector<char> shared(n, 0);
        int count = 0, starts = 0, start = -1, points = 0;
        for( int i = 0; i < n; ++i )
        {
            shared[i] = side(w, v[i], v[(i + 1) % n]) >= 0;
            count += shared[i];
            points += place(w, v[i]) >= 0;
        }
        for( int i = 0; i < n; ++i ) if( shared[i] && !shared[(i + n - 1) % n] ) { ++starts; start = i; }
        if( starts != 1 || points != count + 1 || count >= n || count >= m ) return false;
        Ring one;
        for( int k = count; k < n; ++k ) one.push_back(v[(start + k) % n]);         // from the end of the path round to its start
        const int from = place(w, v[start]);
        for( int k = 0; k < m - count; ++k ) one.push_back(w[(from + k) % m]);
        if( w[(from + 1) % m] == v[(start + 1) % n] ) return false;                 // (they run the same way)
        if( one.size() < 3 ) return false;
        F[f].v = one;
        F[g].v.clear();
        return true;
    }

    struct Shape
    {
        std::vector<vector> S;
        std::vector<point> C, cc;
        std::vector<char> flat;
        std::vector<double> ratio, vol;
        Ring count;
    };
    void shape(Shape& s) const
    {
        const size_t nF = F.size(), nC = there.size();
        s.S.assign(nF, vector::zero); s.C.assign(nF, vector::zero); s.flat.assign(nF, 0); s.ratio.assign(nF, 0);
        s.cc.assign(nC, vector::zero); s.vol.assign(nC, 0); s.count.assign(nC, 0);
        std::vector<point> guess(nC, vector::zero);
        for( size_t f = 0; f < nF; ++f )
        {
            const Fc& g = F[f];
            if( g.dead() ) continue;
            s.S[f] = areaOf(P, g.v);
            const double l2 = diagSqr(P, g.v);
            s.ratio[f] = l2 > 0 ? mag(s.S[f])/l2 : 0;
            s.flat[f] = mag(s.S[f]) <= 1.05e-6*l2;
            s.C[f] = centreOf(P, g.v, s.S[f], s.flat[f]);
            for( const int c : {g.own, g.nei} ) if( c >= 0 ) { guess[c] += s.C[f]; ++s.count[c]; }
        }
        for( size_t c = 0; c < nC; ++c ) if( s.count[c] ) guess[c] /= s.count[c];
        for( size_t f = 0; f < nF; ++f )
        {
            const Fc& g = F[f];
            if( g.dead() || s.flat[f] ) continue;
            for( const int c : {g.own, g.nei} )
            {
                if( c < 0 ) continue;
                const double p = (s.S[f] & (s.C[f] - guess[c]))*(c == g.own ? 1 : -1);
                s.vol[c] += p;
                s.cc[c] += p*(0.75*s.C[f] + 0.25*guess[c]);
            }
        }
        for( size_t c = 0; c < nC; ++c )
        {
            s.cc[c] = mag(s.vol[c]) > VSMALL ? point(s.cc[c]/s.vol[c]) : guess[c];
            s.vol[c] /= 3;
        }
    }
    //- an edge without length after the measure of the step itself: alone in a face, or by far too short
    template<class Points, class Loop>
    static void shortEdges(const Points& pts, const Loop& g, std::vector<std::pair<int, int>>& found)
    {
        const int n = g.size();
        if( n < 3 ) return;
        double least = GREAT, next = GREAT, most = 0;
        const auto length = [&](const int i) { return magSqr(pts[g[(i + 1) % n]] - pts[g[i]]); };
        for( int i = 0; i < n; ++i )
        {
            const double l = length(i);
            most = std::max(most, l);
            if( l < least ) { next = least; least = l; }
            else if( l < next ) next = l;
        }
        if( least > 1e-8*next && least > 1e-14*most ) return;
        if( least > 1e-8*next )
        {
            // (the side of a cell in a layer that is thinner still)
            scalar l2; vector a;
            flatFaces::measure(pts, g, l2, a);
            if( flatFaces::strip(pts, g, l2, a) ) return;
        }
        for( int i = 0; i < n; ++i )
        {
            const double l = length(i);
            if( l > 1e-14*most && (l > least || least > 1e-8*next) ) continue;
            const int a = g[i], b = g[(i + 1) % n];
            found.push_back({std::min(a, b), std::max(a, b)});
        }
    }
    //- are the cells and faces right, leaving out the squashed faces? (healthy: there are none, nor edges without length)
    //- (least: the smallest volume of each cell)
    bool sound(const bool healthy, const double mostSkew, const double mostAngle, std::string* why = nullptr, const std::vector<double>* least = nullptr) const
    {
        Shape s;
        shape(s);
        const auto no = [&](const char* text) { if( why ) *why = text; return false; };
        for( size_t c = 0; c < there.size(); ++c )
        {
            if( !there[c] ) continue;
            if( s.count[c] < 4 ) return no("a cell of few faces");
            if( !(s.vol[c] > 1e-9*size*size*size*1e-6) ) return no("a cell without volume");
            if( least && c < least->size() && s.vol[c] < (*least)[c] ) return no("a cell that has lost its volume");
        }
        std::vector<std::pair<int, int>> edges;
        for( size_t f = 0; f < F.size(); ++f )
        {
            const Fc& g = F[f];
            if( g.dead() ) continue;
            if( healthy && s.ratio[f] < 1e-5 ) return no("a narrow face");
            if( healthy ) { shortEdges(P, g.v, edges); if( edges.size() ) return no("a short edge"); }
            if( s.flat[f] ) continue;
            const vector& S = s.S[f];
            const double m = mag(S), a = S & (s.C[f] - s.cc[g.own]), b = g.nei < 0 ? 1 : (S & (s.cc[g.nei] - s.C[f]));
            if( !(a > 1e-9*m*size*1e-3) || (g.nei >= 0 && !(b > 1e-9*m*size*1e-3)) ) return no("a face turned over");
            const vector normal = S/m;
            const vector d = g.nei >= 0 ? s.cc[g.nei] - s.cc[g.own] : normal*(normal & (s.C[f] - s.cc[g.own]));
            const double cosine = (d & normal)/mag(d);
            if( g.nei >= 0 && std::acos(std::min(1., cosine))*180/M_PI > mostAngle ) return no("an oblique face");
            const vector skew = (s.C[f] - s.cc[g.own]) - (a/(S & d))*d;
            const vector dir = skew/(mag(skew) + VSMALL);
            double width = (g.nei >= 0 ? 0.2 : 0.4)*mag(d);
            for( const int v : g.v ) width = std::max(width, double(mag(dir & (P[v] - s.C[f]))));
            if( mag(skew)/(width + VSMALL) > mostSkew ) return no("a skewed face");
        }
        return true;
    }
    //- is each cell closed, each face a loop through different points?
    bool closed(std::string* why = nullptr) const
    {
        const auto no = [&](const std::string& text) { if( why ) *why = text; return false; };
        std::vector<Ring> of(there.size());
        for( size_t f = 0; f < F.size(); ++f )
        {
            const Fc& g = F[f];
            if( g.dead() ) continue;
            if( g.v.size() < 3 ) return no("a face of two points");
            Ring s(g.v);
            std::sort(s.begin(), s.end());
            if( std::adjacent_find(s.begin(), s.end()) != s.end() ) return no("a point twice in a face");
            if( g.own < 0 || !there[g.own] || (g.nei >= 0 && !there[g.nei]) || g.own == g.nei ) return no("a face without its cells");
            if( g.nei < 0 && (g.patch < 0 || g.patch >= nPatch) ) return no("a face without a patch");
            of[g.own].push_back(f);
            if( g.nei >= 0 ) of[g.nei].push_back(f);
        }
        std::vector<std::array<int, 3>> es;
        for( size_t c = 0; c < there.size(); ++c )
        {
            if( !there[c] ) continue;
            if( of[c].size() < 4 ) return no("a cell of few faces");
            es.clear();
            for( const int f : of[c] )
            {
                const Ring& v = F[f].v;
                const int out = F[f].own == int(c) ? 1 : -1;
                for( size_t i = 0; i < v.size(); ++i )
                {
                    const int a = v[i], b = v[(i + 1) % v.size()];
                    es.push_back({{std::min(a, b), std::max(a, b), a < b ? out : -out}});
                }
            }
            std::sort(es.begin(), es.end());
            for( size_t i = 0; i < es.size(); i += 2 )
                if( i + 1 >= es.size() || es[i][0] != es[i + 1][0] || es[i][1] != es[i + 1][1] || es[i][2] + es[i + 1][2] != 0
                 || (i + 2 < es.size() && es[i + 2][0] == es[i][0] && es[i + 2][1] == es[i][1]) ) return no("an open cell");
        }
        return true;
    }
    int nCells() const { return std::count(there.begin(), there.end(), 1); }
    bool inOnePiece() const
    {
        const int n = there.size();
        Ring up(n);
        for( int c = 0; c < n; ++c ) up[c] = c;
        const std::function<int(int)> root = [&](int c) { while( up[c] != c ) c = up[c] = up[up[c]]; return c; };
        for( const Fc& f : F ) if( !f.dead() && f.nei >= 0 ) up[root(f.own)] = root(f.nei);
        int first = -1;
        for( int c = 0; c < n; ++c ) if( there[c] ) { if( first < 0 ) first = root(c); else if( root(c) != first ) return false; }
        return first >= 0;
    }
    //- the edges between boundary faces: on how many, and are they of two patches?
    std::map<std::pair<int, int>, Ring> wallEdges() const
    {
        std::map<std::pair<int, int>, Ring> of;
        for( size_t f = 0; f < F.size(); ++f )
        {
            const Fc& g = F[f];
            if( g.dead() || g.nei >= 0 ) continue;
            for( size_t i = 0; i < g.v.size(); ++i )
            {
                const int a = g.v[i], b = g.v[(i + 1) % g.v.size()];
                of[{std::min(a, b), std::max(a, b)}].push_back(f);
            }
        }
        return of;
    }
};

// ---------------------------------------------------------------- one case
struct Case
{
    uint64_t seed = 0;
    Msh m;
    std::vector<std::string> base, defects;             // what was done
    std::vector<std::string> kind;                      // of each defect asked for ("" where it could not be made)
    double delta = 0;                                   // the largest distance of a defect from exact, of a cell
    bool warped = false, flatCells = false, close = false, shuffled = false;
    point focus = point(vector::zero);
};

struct Options
{
    bool big = false, twice = true;
    std::set<int> skip;
    double limit = 60;
    int only = -1;                                      // only defects of this kind
};

const char* const kinds[] = {"point_beside", "split_point", "chain", "ring", "needle0", "collapsed_edge", "column", "rows", "line", "open_edge",
    "strip", "folded", "needle", "slit", "slits", "pieces", "point_face", "merged", "flat_cell"};
enum { BESIDE, SPLITV, CHAIN, RING, NEEDLE0, COLLAPSE, COLUMN, ROWS, LINE, OPEN, STRIP, FOLDED, NEEDLE, SLIT, SLITS, PIECES, POINTFACE, MERGED, FLATCELL, nKinds };

//- how far from exact: 0 in most cases
double offBy(Rng& r) { return r.chance(0.6) ? 0 : r.logIn(1e-16, 1e-5); }

//- places along an edge, from 0 to 1
std::vector<double> places(Rng& r, const int n)
{
    std::vector<double> s;
    const int style = r.upTo(6);
    for( int i = 0; i < n; ++i ) s.push_back(style == 1 ? (i + 1.)/(n + 1) : r.in(0.02, 0.98));
    std::sort(s.begin(), s.end());
    if( style == 2 )                                    // near an end
    {
        const int k = r.upTo(n);
        s[k] = r.logIn(1e-12, 1e-2);
        if( r.chance(0.5) ) s[k] = 1 - s[k];
        std::sort(s.begin(), s.end());
    }
    if( style == 3 && n > 1 ) { const int k = r.upTo(n - 1); s[k + 1] = s[k]; }     // two in one place
    if( style == 4 ) r.shuffle(s);                                                  // back and forth
    return s;
}

int pickFace(const Case& c, Rng& r, const int where, const size_t least = 3)
{
    const auto& F = c.m.F;
    int best = -1;
    double d = GREAT;
    for( int t = 0, got = 0; t < 600 && got < (c.close ? 60 : 1); ++t )
    {
        const int f = r.upTo(F.size());
        if( F[f].v.size() < least || (where == 1 && F[f].nei >= 0) || (where == 2 && F[f].nei < 0) ) continue;
        ++got;
        const double e = c.close ? magSqr(c.m.P[F[f].v[0]] - c.focus) : 0;
        if( best < 0 || e < d ) { best = f; d = e; }
    }
    return best;
}
//- where: 0 any, 1 on a wall, 2 between two patches, 3 where walls touch along an edge
std::pair<int, int> pickEdge(const Case& c, Rng& r, const int where)
{
    if( where < 2 )
    {
        const int f = pickFace(c, r, where);
        if( f < 0 ) return {-1, -1};
        const Ring& v = c.m.F[f].v;
        const int i = r.upTo(v.size());
        return {v[i], v[(i + 1) % v.size()]};
    }
    std::vector<std::pair<int, int>> es;
    for( const auto& e : c.m.wallEdges() )
        if( where == 2 ? e.second.size() == 2 && c.m.F[e.second[0]].patch != c.m.F[e.second[1]].patch : e.second.size() > 2 ) es.push_back(e.first);
    if( es.empty() ) return pickEdge(c, r, 1);
    std::pair<int, int> best = r.of(es);
    if( c.close ) for( int t = 0; t < 20; ++t )
    {
        const auto e = r.of(es);
        if( magSqr(c.m.P[e.first] - c.focus) < magSqr(c.m.P[best.first] - c.focus) ) best = e;
    }
    return best;
}
int pickWhere(Rng& r)
{
    const double u = r.u();
    return u < 0.35 ? 0 : u < 0.6 ? 1 : u < 0.8 ? 2 : 3;
}
int pickPoint(const Case& c, Rng& r, const int where)
{
    const auto e = pickEdge(c, r, where);
    return r.chance(0.5) ? e.first : e.second;
}
//- the shortest edge at a point, of those that have a length
double sizeAt(const Msh& m, const int v)
{
    double most = 0, least = GREAT;
    const Ring us = m.neighbours(v);
    for( const int u : us ) most = std::max(most, double(mag(m.P[u] - m.P[v])));
    for( const int u : us ) { const double l = mag(m.P[u] - m.P[v]); if( l > 1e-6*most ) least = std::min(least, l); }
    return most > 0 ? least : m.size;
}
//- the place for the twin of a point: in one place with it, or off it by a little towards the end of one of its edges
std::function<point(const Ring&)> beside(Case& c, Rng& r, const int v)
{
    const double by = offBy(r), l = sizeAt(c.m, v);
    c.delta = std::max(c.delta, by);
    return [&c, &r, v, by, l](const Ring& to)
    {
        const point& x = c.m.P[v];
        const vector d = c.m.P[r.of(to)] - x;
        return mag(d) > 0 ? point(x + by*l*d/mag(d)) : x;
    };
}
//- new points between two others (off: from the line, of its length)
Ring between(Case& c, Rng& r, const int a, const int b, const std::vector<double>& s, const vector& normal, const int tag)
{
    const point A = c.m.P[a], B = c.m.P[b];
    const double by = offBy(r), l = mag(B - A);
    c.delta = std::max(c.delta, by);
    Ring mids;
    for( const double x : s )
    {
        vector off(vector::zero);
        if( by > 0 )
        {
            off = r.direction();
            if( mag(normal) > 0 ) off -= (off & normal)*normal;
        }
        mids.push_back(c.m.add(A + x*(B - A) + by*l*off, tag));
    }
    return mids;
}
vector unitNormal(const Msh& m, const int f)
{
    const vector S = areaOf(m.P, m.F[f].v);
    return mag(S) > 1e-9*m.size*m.size*1e-6 ? vector(S/mag(S)) : vector(vector::zero);
}
int nMids(Rng& r) { return r.chance(0.5) ? 1 : r.chance(0.7) ? 2 + r.upTo(3) : 5 + r.upTo(10); }

//- the points on the way of a collapsed edge go with it
void pull(Msh& m, const int v, const int onto, const double by, const int tag)
{
    const point from = m.P[v], to = m.P[onto];
    const vector d = from - to;
    const double l2 = magSqr(d);
    if( l2 <= 0 ) return;
    for( size_t p = 0; p < m.P.size(); ++p )
    {
        if( int(p) == onto ) continue;
        const vector x = m.P[p] - to;
        const double s = (x & d)/l2;
        if( int(p) != v && (s < -1e-9 || s > 1 + 1e-9 || magSqr(x - s*d) > 1e-20*l2) ) continue;
        m.P[p] = to + by*x;
        m.pTag[p] = tag;
    }
}

bool defect(Case& c, Rng& r, const int kind, const int id)
{
    Msh& m = c.m;
    const int where = pickWhere(r);
    switch( kind )
    {
        case BESIDE:
        {
            const auto e = pickEdge(c, r, where);
            if( e.first < 0 ) return false;
            const double by = offBy(r), l = std::min(sizeAt(m, e.first), double(mag(m.P[e.second] - m.P[e.first])));
            const vector d = m.P[e.second] - m.P[e.first];
            if( mag(d) <= 0 ) return false;
            c.delta = std::max(c.delta, by);
            m.splitEdge(e.first, e.second, {m.add(m.P[e.first] + by*l*d/mag(d), id)});
            return true;
        }
        case SPLITV:
        {
            const int v = pickPoint(c, r, where);
            return v >= 0 && m.splitVertex(v, r, beside(c, r, v), id) >= 0;
        }
        case CHAIN: case RING: case NEEDLE0:
        {
            Ring group(1, pickPoint(c, r, where));
            if( group[0] < 0 ) return false;
            const int n = kind == NEEDLE0 ? 1 : 2 + r.upTo(4);
            for( int k = 0; k < n; ++k )
            {
                const int v = r.of(group), w = m.splitVertex(v, r, beside(c, r, v), id);
                if( w >= 0 ) group.push_back(w);
            }
            if( group.size() < 2 ) return false;
            if( kind == CHAIN ) return true;
            // the faces that run through two of them or more, cut
            Ring with;
            for( size_t f = 0; f < m.F.size(); ++f )
            {
                int in = 0;
                for( const int v : m.F[f].v ) in += std::find(group.begin(), group.end(), v) != group.end();
                if( in > (kind == RING ? 2 : 1) && m.F[f].v.size() > 3 ) with.push_back(f);
            }
            if( with.empty() ) return kind == RING;
            r.shuffle(with);
            const int many = r.chance(0.5) ? 1 : 1 + r.upTo(with.size());
            for( int k = 0; k < many; ++k )
            {
                const Ring v = m.F[with[k]].v;
                const int l = v.size();
                const auto isIn = [&](const int i) { return std::find(group.begin(), group.end(), v[(i + l) % l]) != group.end(); };
                // (from the first of them in a row to the last; one point more for a needle)
                for( int i = 0; i < l; ++i )
                {
                    if( !isIn(i) || isIn(i - 1) ) continue;
                    int len = 1;
                    while( len < l && isIn(i + len) ) ++len;
                    if( len >= l ) break;
                    int from = i, to = i + len - 1;
                    if( kind == NEEDLE0 || len < 3 ) { if( r.chance(0.5) ) --from; else ++to; }
                    if( to - from < 2 || to - from > l - 2 ) break;
                    m.splitFace(with[k], (from + l) % l, (to + l) % l, id);
                    break;
                }
            }
            return true;
        }
        case COLLAPSE:
        {
            auto e = pickEdge(c, r, where);
            if( e.first < 0 ) return false;
            if( r.chance(0.6) )                         // the shortest edge there
            {
                double l = mag(m.P[e.first] - m.P[e.second]);
                for( const int u : m.neighbours(e.first) )
                {
                    const double k = mag(m.P[u] - m.P[e.first]);
                    if( k > 1e-6*m.size*1e-3 && k < l ) { l = k; e.second = u; }
                }
            }
            // (the point on more patches stays)
            std::set<int> at[2];
            for( const Fc& f : m.F ) if( !f.dead() && f.nei < 0 )
                for( const int v : f.v ) { if( v == e.first ) at[0].insert(f.patch); if( v == e.second ) at[1].insert(f.patch); }
            if( at[1].size() > at[0].size() ) std::swap(e.first, e.second);
            const double by = offBy(r);
            c.delta = std::max(c.delta, by);
            m.P[e.second] = m.P[e.first] + by*(m.P[e.second] - m.P[e.first]);
            m.pTag[e.first] = m.pTag[e.second] = id;
            return true;
        }
        case COLUMN: case ROWS: case FLATCELL:
        {
            if( m.nx < 1 || !m.nl ) { if( kind != FLATCELL ) return false; }
            const int most = std::max(1, std::min(m.nl ? m.nl : 1, m.nz));
            const int up = r.chance(0.5) ? most : 1 + r.upTo(most);
            const bool alongX = r.chance(0.5);
            std::set<std::pair<int, int>> columns;
            const int i = r.upTo(m.nx + 1), j = r.upTo(m.ny + 1);
            if( kind == COLUMN ) columns.insert({i, j});
            if( kind == ROWS )
            {
                const int n = alongX ? m.nx : m.ny;
                int a = 0, b = n;
                if( r.chance(0.4) ) { a = r.upTo(n + 1); b = std::min(n, a + 1 + r.upTo(n)); }
                const int side = alongX ? (r.chance(0.5) ? j : r.upTo(2)*m.ny) : (r.chance(0.5) ? i : r.upTo(2)*m.nx);
                for( int k = a; k <= b; ++k ) columns.insert(alongX ? std::make_pair(k, side) : std::make_pair(side, k));
            }
            if( kind == FLATCELL )
            {
                const int a = r.upTo(m.nx), b = r.upTo(m.ny);
                for( int x = 0; x < 2; ++x ) for( int y = 0; y < 2; ++y ) columns.insert({a + x, b + y});
            }
            const double by = offBy(r);
            c.delta = std::max(c.delta, by);
            for( const auto& x : columns ) for( int k = up; k >= 1; --k ) pull(m, m.lat(x.first, x.second, k), m.lat(x.first, x.second, 0), by, id);
            return true;
        }
        case LINE:
        {
            const int f = pickFace(c, r, where == 1 || where > 1 ? 1 : 0);
            if( f < 0 ) return false;
            int i = r.upTo(m.F[f].v.size());
            if( where > 1 )
            {
                const auto e = pickEdge(c, r, where);
                const Ring fs = m.facesWith(e.first, e.second);
                if( fs.empty() ) return false;
                const int g = r.of(fs);
                i = Msh::side(m.F[g].v, e.first, e.second);
                const Ring v = m.F[g].v;
                m.flatOn(g, i, between(c, r, v[i], v[(i + 1) % v.size()], places(r, nMids(r)), m.F[g].nei < 0 && r.chance(0.7) ? unitNormal(m, g) : vector(vector::zero), id), id);
                return true;
            }
            const Ring v = m.F[f].v;
            m.flatOn(f, i, between(c, r, v[i], v[(i + 1) % v.size()], places(r, nMids(r)), m.F[f].nei < 0 && r.chance(0.7) ? unitNormal(m, f) : vector(vector::zero), id), id);
            return true;
        }
        case OPEN: case SLIT: case SLITS:
        {
            std::vector<Chain> ch;
            std::pair<int, int> e;
            bool found = false;
            for( int t = 0; t < 30 && !found; ++t )
            {
                e = pickEdge(c, r, kind == OPEN ? where : 0);
                if( e.first < 0 || !m.round(e.first, e.second, ch) ) continue;
                found = kind == OPEN ? (ch[0].c.size() > 1 || !ch[0].closed) : ch.size() == 1 && ch[0].closed && ch[0].c.size() >= 4;
            }
            if( !found ) return false;
            const auto open = [&](const int a, const int b, const Ring& side2, const int c1, const int c2, const int patch)
            {
                const vector none(vector::zero);
                std::vector<double> s2 = places(r, nMids(r)), s1;
                if( r.chance(0.3) ) s1 = r.chance(0.5) ? s2 : places(r, nMids(r));
                const Ring two = between(c, r, a, b, s2, none, id), one = s1.size() ? between(c, r, a, b, s1, none, id) : Ring();
                return m.openEdge(a, b, side2, c1, c2, patch, one, two, id) >= 0;
            };
            if( kind == OPEN )
            {
                const Chain& one = ch[0];
                const int n = one.c.size();
                if( ch.size() > 1 && r.chance(0.7) )     // between two walls that touch
                {
                    const Chain& two = ch[1];
                    const int p = r.upTo(n), q = r.upTo(two.c.size());
                    Ring side2(one.f.begin() + p + 1, one.f.end());
                    if( r.chance(0.5) ) side2.insert(side2.end(), two.f.begin(), two.f.begin() + q + 1);
                    else side2.insert(side2.end(), two.f.begin() + q + 1, two.f.end());
                    return open(e.first, e.second, side2, one.c[p], two.c[q], -1);
                }
                if( !one.closed && (n < 2 || r.chance(0.4)) )       // on the wall
                {
                    const int p = r.upTo(n);
                    return open(e.first, e.second, Ring(one.f.begin() + p + 1, one.f.end()), one.c[p], -1, m.F[r.chance(0.5) ? one.f.front() : one.f.back()].patch);
                }
                if( n < 2 ) return false;
                int p = r.upTo(n), q = r.upTo(n - 1);
                if( q >= p ) ++q;
                if( p > q ) std::swap(p, q);
                return open(e.first, e.second, Ring(one.f.begin() + p + 1, one.f.begin() + q + 1), one.c[p], one.c[q], -1);
            }
            // the cells between the two on both sides away
            std::set<int> away, stay;
            const int patch = r.upTo(m.nPatch), pieces = kind == SLIT ? 1 : 2 + r.upTo(6);
            const bool bothSides = r.chance(0.85);
            int a = e.first, b = e.second, before[2] = {-1, -1};
            int made = 0;
            for( int piece = 0; piece < pieces; ++piece )
            {
                if( piece )
                {
                    // straight on from b
                    const vector way = m.P[b] - m.P[a];
                    int next = -1;
                    double best = 0.9;
                    for( const int u : m.neighbours(b) )
                    {
                        const vector d = m.P[u] - m.P[b];
                        const double l = mag(d)*mag(way);
                        if( u != a && l > 0 && (d & way)/l > best ) { best = (d & way)/l; next = u; }
                    }
                    if( next < 0 ) break;
                    a = b;
                    b = next;
                    if( !m.round(a, b, ch) || ch.size() != 1 || !ch[0].closed || ch[0].c.size() < 4 ) break;
                }
                const Ring& cs = ch[0].c;
                const int n = cs.size();
                int p = -1, q = -1;
                if( !piece ) { p = r.upTo(n); q = (p + 2 + r.upTo(n - 3)) % n; }
                else for( int k = 0; k < n; ++k ) for( int w = 0; w < 2; ++w )
                {
                    bool beside = cs[k] == before[w];
                    for( const Fc& f : m.F ) if( !f.dead() && f.nei >= 0 && ((f.own == before[w] && f.nei == cs[k]) || (f.nei == before[w] && f.own == cs[k])) && Msh::place(f.v, a) >= 0 ) beside = true;
                    if( beside ) (w ? q : p) = k;
                }
                if( p < 0 || q < 0 || p == q ) break;
                const int one = cs[p], other = cs[q];
                if( p > q ) std::swap(p, q);
                if( q - p < 2 || q - p > n - 2 ) break;
                Ring gone;
                for( int k = 0; k < n; ++k ) if( k != p && k != q && (bothSides || (k > p && k < q)) ) gone.push_back(cs[k]);
                bool clash = away.count(one) || away.count(other);
                for( const int k : gone ) if( stay.count(k) ) clash = true;
                if( clash ) break;
                away.insert(gone.begin(), gone.end());
                stay.insert(one);
                stay.insert(other);
                if( !piece || r.chance(0.8) ) open(a, b, Ring(ch[0].f.begin() + p + 1, ch[0].f.begin() + q + 1), cs[p], cs[q], -1);
                before[0] = one;
                before[1] = other;
                ++made;
            }
            for( const int k : away ) m.removeCell(k, patch);
            return made > 0 && m.nCells() >= 2;
        }
        case STRIP: case FOLDED:
        {
            const int f = pickFace(c, r, where ? 1 : 0, 4);
            if( f < 0 ) return false;
            const int n = m.F[f].v.size(), i = r.upTo(n), length = kind == FOLDED ? 2 + r.upTo(std::max(1, n - 3)) : 1 + r.upTo(n - 2);
            if( length > n - 2 ) return false;
            const bool openStart = kind == STRIP && r.chance(0.6), openEnd = kind == STRIP && r.chance(0.6);
            if( !openStart && !openEnd && length < 2 ) return false;
            const double by = offBy(r);
            c.delta = std::max(c.delta, by);
            std::map<int, double> l;
            for( const int v : m.F[f].v ) l[v] = sizeAt(m, v);
            const vector normal = m.F[f].nei < 0 && r.chance(0.7) ? unitNormal(m, f) : vector(vector::zero);
            const int g = m.strip(f, i, length, openStart, openEnd, [&](const int v)
            {
                if( !(by > 0) ) return m.P[v];
                vector off = r.direction();
                if( mag(normal) > 0 ) off -= (off & normal)*normal;
                return point(m.P[v] + by*l[v]*off);
            }, id);
            for( int k = r.chance(0.4) ? 1 + r.upTo(3) : 0; k--; )
            {
                const Ring& v = m.F[g].v;
                const int j = r.upTo(v.size()), a = v[j], b = v[(j + 1) % v.size()];
                if( mag(m.P[a] - m.P[b]) > 1e-4*m.size ) m.splitEdge(a, b, between(c, r, a, b, {r.in(0.1, 0.9)}, normal, id));
            }
            return true;
        }
        case NEEDLE:
        {
            const auto e = pickEdge(c, r, where);
            if( e.first < 0 ) return false;
            const Ring mids = between(c, r, e.first, e.second, places(r, 1 + r.upTo(3)), vector(vector::zero), id);
            Ring fs = m.facesWith(e.first, e.second);
            m.splitEdge(e.first, e.second, mids);
            r.shuffle(fs);
            const int many = r.chance(0.6) ? 1 : 1 + r.upTo(fs.size());
            for( int k = 0; k < many; ++k )
            {
                const Ring& v = m.F[fs[k]].v;
                if( v.size() < mids.size() + 3 ) continue;
                m.splitFace(fs[k], Msh::place(v, e.first), Msh::place(v, e.second), id);
            }
            return true;
        }
        case PIECES: case MERGED:
        {
            Msh::Shape s;
            m.shape(s);
            Ring flats;
            for( size_t f = 0; f < m.F.size(); ++f ) if( !m.F[f].dead() && s.flat[f] ) flats.push_back(f);
            r.shuffle(flats);
            if( kind == PIECES )
            {
                for( const int f : flats )
                {
                    const int n = m.F[f].v.size();
                    if( n < 4 ) continue;
                    const int i = r.upTo(n), j = (i + 2 + r.upTo(n - 3)) % n;
                    m.splitFace(f, i, j, m.F[f].tag);
                    return true;
                }
                return false;
            }
            for( const int f : flats ) for( size_t g = 0; g < m.F.size(); ++g )
                if( int(g) != f && !m.F[g].dead() && (s.flat[g] || r.chance(0.1)) && m.joinFaces(f, g) ) { m.F[f].tag = id; return true; }
            return false;
        }
        case POINTFACE:
        {
            const int f = pickFace(c, r, where == 1 ? 1 : where == 2 ? 0 : 2);
            if( f < 0 ) return false;
            const Ring v = m.F[f].v;
            if( v.size() > 6 ) return false;
            point x(vector::zero);
            if( r.chance(0.5) ) x = m.P[r.of(v)];
            else { for( const int p : v ) x += m.P[p]; x /= v.size(); }
            const double by = offBy(r);
            c.delta = std::max(c.delta, by);
            for( const int p : v ) { m.P[p] = x + by*(m.P[p] - x); m.pTag[p] = id; }
            return true;
        }
    }
    return false;
}

//- the block
void lattice(Case& c, Rng& r, const Options& o)
{
    Msh& m = c.m;
    int nx, ny, nz;
    if( o.big ) { nx = 26 + r.upTo(3); ny = 26 + r.upTo(3); nz = 26 + r.upTo(3); }
    else
    {
        const int most = r.chance(0.5) ? 4 : r.chance(0.7) ? 6 : 8;
        do { nx = 1 + r.upTo(most); ny = 1 + r.upTo(most); nz = 1 + r.upTo(most); } while( nx*ny*nz < 6 || nx*ny*nz > 300 );
    }
    m.nx = nx; m.ny = ny; m.nz = nz;
    m.nl = r.chance(0.65) ? 1 + r.upTo(std::min(nz, 5)) : 0;
    const bool even = r.chance(0.5);
    const auto steps = [&](const int n, const int nThin, const double first, const double growth)
    {
        std::vector<double> x(1, 0.);
        for( int i = 0; i < n; ++i ) x.push_back(x.back() + (i < nThin ? std::min(1., first*std::pow(growth, i)) : even ? 1. : r.in(0.6, 1.5)));
        return x;
    };
    const double first = r.logIn(1e-4, 0.5), growth = r.in(1, 3);
    const std::vector<double> z = steps(nz, m.nl, first, growth);
    const bool thinSide = m.nl && nx > 2 && r.chance(0.15);
    const std::vector<double> x = steps(nx, thinSide ? 1 : 0, r.logIn(1e-3, 0.3), 1), y = steps(ny, 0, 1, 1);
    c.warped = r.chance(0.45);
    const double J = c.warped ? r.in(0.02, 0.22) : 0, amp = c.warped && r.chance(0.35) && z.back() > 1 ? r.in(0.02, 0.25) : 0;
    const double phase = r.in(0, 6), shear[4] = {r.chance(0.5) ? r.in(-0.2, 0.2) : 0, r.chance(0.5) ? r.in(-0.2, 0.2) : 0, r.chance(0.3) ? r.in(-0.2, 0.2) : 0, r.chance(0.3) ? r.in(-0.2, 0.2) : 0};
    m.size = r.chance(0.75) ? 1 : r.logIn(1e-3, 1e3);
    const vector shift = r.chance(0.7) ? vector(vector::zero) : vector(r.in(-10, 10), r.in(-10, 10), r.in(-10, 10));
    const auto room = [](const std::vector<double>& t, const int i)
    { return i == 0 || i + 1 == int(t.size()) ? 0. : std::min(t[i] - t[i - 1], t[i + 1] - t[i]); };
    for( int k = 0; k <= nz; ++k ) for( int j = 0; j <= ny; ++j ) for( int i = 0; i <= nx; ++i )
    {
        point p(x[i], y[j], z[k]);
        if( J > 0 )
        {
            // (the points of a column of thin layers together)
            Rng q(c.seed ^ 0xA5A5A5A5ull, 7919 + m.lat(i, j, k <= m.nl ? 0 : k)), h(c.seed ^ 0x5A5A5A5Aull, 104729 + m.lat(i, j, k));
            p.x() += J*q.in(-1, 1)*room(x, i);
            p.y() += J*q.in(-1, 1)*room(y, j);
            p.z() += 0.5*J*h.in(-1, 1)*room(z, k);
        }
        if( amp > 0 ) p.z() += amp*std::sin(1.3*p.x() + phase)*std::cos(0.9*p.y())*(1 - p.z()/z.back());
        const point t(p.x() + shear[0]*p.y() + shear[2]*p.z(), p.y() + shear[1]*p.x() + shear[3]*p.z(), p.z());
        m.add(m.size*(t + shift), -1);
    }
    m.there.assign(nx*ny*nz, 1);
    // the patches: a number for each side, one side or two in two parts
    m.nPatch = 1 + r.upTo(6);
    int patch[6][2], cut[6];
    for( int s = 0; s < 6; ++s )
    {
        patch[s][0] = patch[s][1] = r.chance(0.6) ? s % m.nPatch : r.upTo(m.nPatch);
        cut[s] = r.chance(0.2) ? 1 + r.upTo(4) : 0;
        if( cut[s] ) patch[s][1] = r.upTo(m.nPatch);
    }
    const int d[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, n[3] = {nx, ny, nz};
    for( int a = 0; a < 3; ++a )
    {
        const int b = (a + 1) % 3, e = (a + 2) % 3;
        for( int k = 0; k <= nz; ++k ) for( int j = 0; j <= ny; ++j ) for( int i = 0; i <= nx; ++i )
        {
            const int at[3] = {i, j, k};
            if( at[b] == n[b] || at[e] == n[e] ) continue;
            const auto corner = [&](const int u, const int v)
            { return m.lat(i + u*d[b][0] + v*d[e][0], j + u*d[b][1] + v*d[e][1], k + u*d[b][2] + v*d[e][2]); };
            Fc f;
            f.v = {corner(0, 0), corner(1, 0), corner(1, 1), corner(0, 1)};
            const int below = at[a] ? m.cel(i - d[a][0], j - d[a][1], k - d[a][2]) : -1, above = at[a] < n[a] ? m.cel(i, j, k) : -1;
            if( below < 0 ) std::reverse(f.v.begin(), f.v.end());
            f.own = below < 0 ? above : below;
            f.nei = below < 0 || above < 0 ? -1 : above;
            if( f.nei < 0 ) { const int s = 2*a + (below < 0 ? 0 : 1); f.patch = patch[s][cut[s] && at[b] >= cut[s] ? 1 : 0]; }
            m.F.push_back(f);
        }
    }
}

std::string text(const char* format, ...)
{
    char line[400];
    va_list args;
    va_start(args, format);
    std::vsnprintf(line, sizeof(line), format, args);
    va_end(args);
    return line;
}

Case makeCase(const uint64_t seed, const Options& o)
{
    Case c;
    c.seed = seed;
    Rng r(seed, 0);
    lattice(c, r, o);
    Msh& m = c.m;
    int op = 0;
    const auto off = [&]() { return o.skip.count(op++) > 0; };
    c.base.push_back(text("%dx%dx%d layers %d%s", m.nx, m.ny, m.nz, m.nl, c.warped ? " warped" : ""));
    if( !m.sound(true, 3, 80) )
    {
        // (thin sheared cells with warped points: once more without)
        c.base.push_back("plain");
        c.m = Msh();
        Rng again(seed, 0);
        Case d;
        d.seed = seed;
        lattice(d, again, o);
        const int nx = d.m.nx, ny = d.m.ny, nz = d.m.nz;
        for( int k = 0; k <= nz; ++k ) for( int j = 0; j <= ny; ++j ) for( int i = 0; i <= nx; ++i ) d.m.P[d.m.lat(i, j, k)] = point(i + 0.1*j, j - 0.05*i, k);
        d.m.size = 1;
        d.m.nl = 1;
        d.base = c.base;
        c = d;
        c.warped = false;
    }
    // -- the block made into something less even
    const auto tried = [&](const Msh& was) { if( m.sound(true, 3, 80) && m.inOnePiece() ) return true; m = was; return false; };
    {
        Rng q(seed, 1);
        const double u = q.u();
        const int kind = o.big ? 0 : u < 0.55 ? 0 : u < 0.65 ? 1 : u < 0.78 ? 2 : u < 0.88 ? 3 : 4;
        if( kind && !off() )
        {
            const Msh was = m;
            const int n[3] = {m.nx, m.ny, m.nz}, a = q.upTo(3), b = (a + 1) % 3, e = (a + 2) % 3, patch = q.upTo(m.nPatch);
            bool done = false;
            if( kind < 4 && n[b] > 1 && n[e] > 1 && (kind < 3 || n[a] > 1) )
            {
                const int i = 1 + q.upTo(n[b] - 1), j = 1 + q.upTo(n[e] - 1), from = q.upTo(n[a]), to = kind == 2 ? std::min(n[a] - 1, from + 1 + q.upTo(n[a])) : from;
                const bool flip = q.chance(0.5);
                const auto away = [&](const int x, const int y, const int k)
                {
                    int at[3];
                    at[a] = k; at[b] = x; at[e] = y;
                    m.removeCell(m.cel(at[0], at[1], at[2]), patch);
                };
                if( kind == 3 && from + 1 < n[a] ) { away(i, flip ? j : j - 1, from); away(i - 1, flip ? j - 1 : j, from + 1); done = true; }
                else if( kind < 3 ) { for( int k = from; k <= to; ++k ) { away(i, flip ? j : j - 1, k); away(i - 1, flip ? j - 1 : j, k); } done = true; }
            }
            if( kind == 4 )
                for( int k = 1 + q.upTo(3); k--; )
                {
                    const int x = q.upTo(m.there.size());
                    if( m.there[x] ) { m.removeCell(x, patch); done = true; }
                }
            if( done && m.nCells() >= 4 && tried(was) ) c.base.push_back(text("%s", kind == 1 ? "walls touch in an edge" : kind == 2 ? "walls touch along a line" : kind == 3 ? "walls touch at a point" : "cells out"));
            else m = was;
        }
        else if( kind ) {}
        else ++op;
    }
    {
        Rng q(seed, 2);
        int n = q.chance(0.35) ? 1 + q.upTo(o.big ? 20 : 4) : 0, made = 0;
        const bool skip = off();
        for( ; n-- && !skip; )
        {
            // a corner off a cell, or the cell in two along a diagonal of one of its faces
            const Msh was = m;
            const int f = q.upTo(m.F.size());
            if( m.F[f].dead() ) continue;
            const int cell = m.F[f].nei >= 0 && q.chance(0.5) ? m.F[f].nei : m.F[f].own;
            const Ring v = m.F[f].v;
            const int i = q.upTo(v.size()), at = v[i];
            Ring loop;
            if( q.chance(0.5) )
            {
                Ring fs;
                for( size_t g = 0; g < m.F.size(); ++g ) if( !m.F[g].dead() && (m.F[g].own == cell || m.F[g].nei == cell) && Msh::place(m.F[g].v, at) >= 0 ) fs.push_back(g);
                if( fs.size() != 3 ) continue;
                std::map<int, Ring> next;
                for( const int g : fs )
                {
                    const Ring w = m.F[g].v;
                    const int l = w.size(), k = Msh::place(w, at), x = w[(k + 1) % l], y = w[(k + l - 1) % l];
                    next[x].push_back(y);
                    next[y].push_back(x);
                    if( l > 3 ) m.splitFace(g, (k + 1) % l, (k + l - 1) % l, -1);
                }
                if( next.size() != 3 ) { m = was; continue; }
                for( const auto& x : next ) loop.push_back(x.first);
            }
            else
            {
                // (the face opposite: the one without a point of this)
                if( v.size() != 4 ) continue;
                int opposite = -1;
                for( size_t g = 0; g < m.F.size(); ++g )
                {
                    if( m.F[g].v.size() != 4 || (m.F[g].own != cell && m.F[g].nei != cell) ) continue;
                    bool apart = true;
                    for( const int x : m.F[g].v ) if( Msh::place(v, x) >= 0 ) apart = false;
                    if( apart ) opposite = g;
                }
                if( opposite < 0 ) continue;
                const int a = v[i], b = v[(i + 2) % 4];
                int x = -1, y = -1;
                for( const int k : m.F[opposite].v ) { if( m.facesWith(a, k).size() ) x = k; if( m.facesWith(b, k).size() ) y = k; }
                const Ring w = m.F[opposite].v;
                if( x < 0 || y < 0 || (Msh::place(w, x) + 2) % 4 != Msh::place(w, y) ) continue;
                m.splitFace(f, i, (i + 2) % 4, -1);
                m.splitFace(opposite, Msh::place(w, x), Msh::place(w, y), -1);
                loop = {a, b, y, x};
            }
            if( m.divide(cell, loop) && tried(was) ) ++made; else m = was;
        }
        if( made ) c.base.push_back(text("%d cells divided", made));
    }
    {
        Rng q(seed, 3);
        int n = q.chance(0.4) ? 1 + q.upTo(o.big ? 20 : m.nCells()/8 + 1) : 0, made = 0;
        const bool skip = off();
        for( ; n-- && !skip; )
        {
            const Msh was = m;
            const int f = q.upTo(m.F.size());
            if( m.F[f].dead() || m.F[f].nei < 0 || m.nCells() < 5 ) continue;
            m.joinCells(m.F[f].own, m.F[f].nei);
            if( m.closed() && tried(was) ) ++made; else m = was;
        }
        if( made ) c.base.push_back(text("%d cells joined", made));
    }
    {
        Rng q(seed, 4);
        int n = q.chance(0.55) ? 1 + q.upTo(o.big ? 60 : m.nCells()/2 + 1) : 0, made = 0;
        const bool skip = off(), few = q.chance(0.5);
        int last = -1;
        for( ; n-- && !skip; )
        {
            int f = last >= 0 && few ? last : q.upTo(m.F.size());        // (many on one face: polygons of up to a dozen points)
            if( m.F[f].dead() ) continue;
            last = q.chance(0.2) ? -1 : f;
            const Ring& v = m.F[f].v;
            if( v.size() > 11 ) { last = -1; continue; }
            const int i = q.upTo(v.size()), a = v[i], b = v[(i + 1) % v.size()];
            const Msh was = m;
            m.splitEdge(a, b, {m.add(m.P[a] + q.in(0.2, 0.8)*(m.P[b] - m.P[a]), -1)});
            ++made;
        }
        if( made ) c.base.push_back(text("%d points in edges", made));
        if( made && !m.sound(true, 3.2, 80) ) c.base.push_back("(not sound)");
    }
    {
        Rng q(seed, 5);
        int n = q.chance(0.5) ? 1 + q.upTo(o.big ? 40 : m.F.size()/15 + 1) : 0, made = 0;
        const bool skip = off();
        for( ; n-- && !skip; )
        {
            const int f = q.upTo(m.F.size()), k = m.F[f].v.size();
            if( k < 4 ) continue;
            const Msh was = m;
            const int i = q.upTo(k), j = (i + 2 + q.upTo(k - 3)) % k;
            m.splitFace(f, i, j, -1);
            if( tried(was) ) ++made;
        }
        if( made ) c.base.push_back(text("%d faces split", made));
    }
    // -- the defects
    m.pSize.assign(m.P.size(), GREAT);
    for( const Fc& f : m.F ) for( size_t i = 0; i < f.v.size(); ++i )
    {
        const int a = f.v[i], b = f.v[(i + 1) % f.v.size()];
        const double l = mag(m.P[a] - m.P[b]);
        for( const int v : {a, b} ) m.pSize[v] = std::min(m.pSize[v], l);
    }
    {
        // (a cell may lose a side by them, but not all of its volume)
        std::vector<double> least;
        { Msh::Shape s; m.shape(s); least = s.vol; for( double& v : least ) v *= 0.02; }
        Rng q(seed, 6);
        c.flatCells = q.chance(0.04);
        c.close = q.chance(0.5);
        c.shuffled = q.chance(0.6);
        const int n = o.only >= 0 ? 1 + q.upTo(3) : q.chance(0.03) ? 0 : q.chance(0.4) ? 1 : 2 + q.upTo(o.big ? 30 : 9);
        c.focus = m.P[m.F[pickFace(c, q, q.chance(0.6) ? 1 : 0)].v[0]];
        static const int weight[nKinds] = {4, 7, 6, 6, 6, 6, 5, 7, 9, 10, 9, 6, 8, 5, 5, 4, 4, 5, 0};
        int sum = 0;
        for( const int w : weight ) sum += w;
        for( int k = 0; k < n; ++k )
        {
            Rng d(seed, 1000 + k);
            int kind = 0;
            for( int x = d.upTo(sum); x >= weight[kind]; ++kind ) x -= weight[kind];
            if( o.only >= 0 ) kind = o.only;
            if( c.flatCells && (k == 0 || d.chance(0.2)) ) kind = FLATCELL;
            c.kind.push_back("");
            if( off() ) continue;
            const Msh was = m;
            const double delta = c.delta;
            bool done = false;
            for( int t = 0; t < 4 && !done; ++t )
            {
                done = defect(c, d, kind, k);
                std::string why;
                if( done && !c.flatCells && !m.sound(false, 3.4, 85, &why, &least) ) done = false;
                if( done && !m.inOnePiece() ) done = false;
                if( done && !m.closed(&why) ) done = false;     // (two faces of a cell cut along the same line: that edge is used four times)
                if( !done ) { m = was; c.delta = delta; }
            }
            if( done ) { c.kind.back() = kinds[kind]; c.defects.push_back(kinds[kind]); }
        }
    }
    return c;
}

// ---------------------------------------------------------------- the mesh as OpenFOAM keeps it
struct Plain
{
    pointField P;
    List<face> F;
    labelList own, nei;
    label nInt = 0, nC = 0;
    std::vector<label> start, size;
    std::vector<std::string> names;
    std::vector<int> fTag, pTag;                        // (of the mesh before: the defect)
    std::vector<double> pSize;                          // (and the shortest edge at the point in the block without defects)
    std::vector<std::vector<label>> cells() const
    {
        std::vector<std::vector<label>> of(nC);
        forAll(F, f) { of[own[f]].push_back(f); if( nei[f] >= 0 ) of[nei[f]].push_back(f); }
        return of;
    }
};

Plain plainOf(const Msh& m, const uint64_t seed, const bool shuffled)
{
    Rng r(seed, 7);
    Plain p;
    Ring cells, points(m.P.size(), -1), cellOf(m.there.size(), -1), faces;
    for( size_t c = 0; c < m.there.size(); ++c ) if( m.there[c] ) cells.push_back(c);
    if( shuffled ) r.shuffle(cells);
    for( size_t k = 0; k < cells.size(); ++k ) cellOf[cells[k]] = k;
    p.nC = cells.size();
    Ring used;
    std::vector<char> isUsed(m.P.size(), 0);
    for( const Fc& f : m.F ) for( const int v : f.v ) isUsed[v] = 1;
    for( size_t v = 0; v < m.P.size(); ++v ) if( isUsed[v] ) used.push_back(v);
    if( shuffled ) r.shuffle(used);
    p.P.setSize(used.size());
    p.pTag.resize(used.size());
    p.pSize.assign(used.size(), -1);
    for( size_t k = 0; k < used.size(); ++k ) { points[used[k]] = k; p.P[k] = m.P[used[k]]; p.pTag[k] = m.pTag[used[k]]; if( size_t(used[k]) < m.pSize.size() ) p.pSize[k] = m.pSize[used[k]]; }
    struct One { Ring v; int own, nei, patch, tag; };
    std::vector<One> all;
    for( const Fc& f : m.F )
    {
        if( f.dead() ) continue;
        One g{f.v, cellOf[f.own], f.nei < 0 ? -1 : cellOf[f.nei], f.patch, f.tag};
        for( int& v : g.v ) v = points[v];
        if( g.nei >= 0 && g.nei < g.own ) { std::swap(g.own, g.nei); std::reverse(g.v.begin(), g.v.end()); }
        if( shuffled ) std::rotate(g.v.begin(), g.v.begin() + r.upTo(g.v.size()), g.v.end());
        all.push_back(g);
    }
    if( shuffled ) r.shuffle(all);
    std::stable_sort(all.begin(), all.end(), [](const One& a, const One& b)
    {
        if( (a.nei < 0) != (b.nei < 0) ) return b.nei < 0;
        if( a.nei < 0 ) return a.patch < b.patch;
        return a.own != b.own ? a.own < b.own : a.nei < b.nei;
    });
    p.F.setSize(all.size());
    p.own.setSize(all.size());
    p.nei.setSize(all.size());
    p.fTag.resize(all.size());
    p.start.assign(m.nPatch, 0);
    p.size.assign(m.nPatch, 0);
    for( size_t f = 0; f < all.size(); ++f )
    {
        p.F[f].setSize(all[f].v.size());
        forAll(p.F[f], i) p.F[f][i] = all[f].v[i];
        p.own[f] = all[f].own;
        p.nei[f] = all[f].nei;
        p.fTag[f] = all[f].tag;
        if( all[f].nei >= 0 ) ++p.nInt; else ++p.size[all[f].patch];
    }
    for( int k = 0; k < m.nPatch; ++k )
    {
        p.start[k] = k ? p.start[k - 1] + p.size[k - 1] : p.nInt;
        p.names.push_back("patch" + std::to_string(k));
    }
    return p;
}

Plain plainOf(const polyMeshGen& mesh)
{
    Plain p;
    p.P.setSize(mesh.points().size());
    forAll(p.P, i) p.P[i] = mesh.points()[i];
    p.F.setSize(mesh.faces().size());
    forAll(p.F, f) p.F[f] = mesh.faces()[f];
    p.own = mesh.owner();
    p.nei = mesh.neighbour();
    if( p.nei.size() < p.F.size() ) p.nei.setSize(p.F.size(), -1);
    p.nInt = mesh.nInternalFaces();
    p.nC = mesh.cells().size();
    forAll(mesh.boundaries(), k)
    {
        p.start.push_back(mesh.boundaries()[k].patchStart());
        p.size.push_back(mesh.boundaries()[k].patchSize());
        p.names.push_back(mesh.boundaries()[k].patchName().c_str());
    }
    return p;
}

// ---------------------------------------------------------------- what is right and wrong with it
struct State
{
    std::vector<char> flat, invalid, bad;
    std::vector<double> skew, angle, weight, vol, aspect;
    std::vector<vector> S;
    std::vector<point> C, cc;
    std::vector<char> open;                             // the cells: not closed (1), of fewer than four faces (2)
    int nOpen = 0, nFew = 0, badEdges = 0, pinched = 0, twins = 0, crimped = 0;
    std::vector<std::pair<int, int>> edges;             // without length
    std::set<int> pinchedAt;
    double volume = 0;
    bool broken = false;                                // (labels out of range, faces of two points: nothing else is looked at)
    std::string what;
};

State stateOf(const Plain& p)
{
    State s;
    const label nF = p.F.size(), nC = p.nC;
    forAll(p.F, f)
    {
        const face& g = p.F[f];
        if( g.size() < 3 ) { s.broken = true; s.what = "SMALLFACE"; return s; }
        labelList v(g);
        std::sort(v.begin(), v.end());
        if( v[0] < 0 || v[v.size() - 1] >= p.P.size() ) { s.broken = true; s.what = "LABELS"; return s; }
        for( label i = 1; i < v.size(); ++i ) if( v[i] == v[i - 1] ) { s.broken = true; s.what = "REPEATEDPOINT"; return s; }
        if( p.own[f] < 0 || p.own[f] >= nC || p.nei[f] >= nC ) { s.broken = true; s.what = "LABELS"; return s; }
    }
    s.flat.assign(nF, 0); s.invalid.assign(nF, 0); s.bad.assign(nF, 0);
    s.skew.assign(nF, 0); s.angle.assign(nF, 0); s.weight.assign(nF, 0.5);
    s.S.resize(nF); s.C.resize(nF);
    s.vol.assign(nC, 0); s.cc.assign(nC, vector::zero); s.open.assign(nC, 0);
    std::vector<point> guess(nC, vector::zero);
    Ring count(nC, 0);
    forAll(p.F, f)
    {
        s.flat[f] = flatFaces::squashed(p.P, p.F[f]);
        s.S[f] = p.F[f].area(p.P);
        s.C[f] = p.F[f].centre(p.P);
        for( const label c : {p.own[f], p.nei[f]} ) if( c >= 0 ) { guess[c] += s.C[f]; ++count[c]; }
        Msh::shortEdges(p.P, p.F[f], s.edges);
    }
    std::sort(s.edges.begin(), s.edges.end());
    s.edges.erase(std::unique(s.edges.begin(), s.edges.end()), s.edges.end());
    for( label c = 0; c < nC; ++c ) guess[c] /= max(label(1), label(count[c]));
    // (the volume of all: of the pyramids from one point to the boundary)
    long double total = 0;
    const point ref = p.P.size() ? p.P[0] : point(vector::zero);
    forAll(p.F, f)
    {
        for( const label c : {p.own[f], p.nei[f]} )
        {
            if( c < 0 ) continue;
            const double v = (s.S[f] & (s.C[f] - guess[c]))*(c == p.own[f] ? 1 : -1);
            s.vol[c] += v;
            s.cc[c] += v*(0.75*s.C[f] + 0.25*guess[c]);
        }
        if( p.nei[f] < 0 ) total += (long double)(s.S[f] & (s.C[f] - ref))/3;
    }
    s.volume = total;
    for( label c = 0; c < nC; ++c )
    {
        s.cc[c] = mag(s.vol[c]) > VSMALL ? point(s.cc[c]/s.vol[c]) : guess[c];
        s.vol[c] /= 3;
    }
    // (as checkMesh has it)
    std::vector<vector> shown(nC, vector::zero);
    forAll(p.F, f) for( const label c : {p.own[f], p.nei[f]} ) if( c >= 0 ) shown[c] += cmptMag(s.S[f]);
    for( label c = 0; c < nC; ++c )
        s.aspect.push_back(max(cmptMax(shown[c])/(cmptMin(shown[c]) + ROOTVSMALL), cmptSum(shown[c])/6/::pow(max(ROOTVSMALL, s.vol[c]), 2.0/3.0)));
    forAll(p.F, f)
    {
        localRepair::Quality q;
        const bool inner = p.nei[f] >= 0;
        localRepair::checkPiece(p.F[f], p.P, s.cc[p.own[f]], inner ? s.cc[p.nei[f]] : s.cc[p.own[f]], inner, q);
        s.invalid[f] = q.invalid; s.bad[f] = q.bad; s.skew[f] = q.skew; s.angle[f] = q.angle; s.weight[f] = q.weight;
    }
    // the cells: each edge twice, once each way
    const auto cells = p.cells();
    std::vector<std::array<label, 4>> es;
    for( label c = 0; c < nC; ++c )
    {
        es.clear();
        std::vector<std::vector<label>> sets;
        for( const label f : cells[c] )
        {
            const face& g = p.F[f];
            const label out = p.own[f] == c ? 1 : -1;
            forAll(g, i)
            {
                const label a = g[i], b = g[g.fcIndex(i)];
                es.push_back({{min(a, b), max(a, b), a < b ? out : -out, f}});
            }
            sets.push_back(std::vector<label>(g.begin(), g.end()));
            std::sort(sets.back().begin(), sets.back().end());
        }
        std::sort(es.begin(), es.end());
        for( size_t i = 0; i < es.size(); )
        {
            size_t j = i;
            label sum = 0;
            for( ; j < es.size() && es[j][0] == es[i][0] && es[j][1] == es[i][1]; ++j ) sum += es[j][2];
            if( j - i != 2 || sum ) s.open[c] = 1;
            i = j;
        }
        if( s.open[c] ) ++s.nOpen;
        if( cells[c].size() < 4 ) { ++s.nFew; s.open[c] |= 2; }
        std::sort(sets.begin(), sets.end());
        for( size_t i = 1; i < sets.size(); ++i ) if( sets[i] == sets[i - 1] ) ++s.twins;
        // (its surface in one ring round each of its points?)
        if( !(s.open[c] & 1) )
        {
            std::map<label, std::map<label, label>> up;
            const auto root = [](std::map<label, label>& of, label f) { while( of[f] != f ) f = of[f]; return f; };
            for( const auto& e : es ) for( const label v : {e[0], e[1]} ) up[v].emplace(e[3], e[3]);
            for( size_t i = 0; i + 1 < es.size(); i += 2 ) for( const label v : {es[i][0], es[i][1]} )
            {
                auto& of = up[v];
                of[root(of, es[i][3])] = root(of, es[i + 1][3]);
            }
            for( auto& v : up ) { int rings = 0; for( const auto& f : v.second ) rings += f.first == f.second; if( rings > 1 ) ++s.crimped; }
        }
    }
    // the boundary: each edge between two faces, one ring of faces round each point
    std::vector<std::array<label, 4>> bs;
    for( label f = p.nInt; f < nF; ++f )
    {
        const face& g = p.F[f];
        forAll(g, i) { const label a = g[i], b = g[g.fcIndex(i)]; bs.push_back({{min(a, b), max(a, b), a < b ? 1 : -1, f}}); }
    }
    std::sort(bs.begin(), bs.end());
    std::map<label, std::map<label, label>> up;
    std::set<label> atBad;
    const auto root = [](std::map<label, label>& of, label f) { while( of[f] != f ) f = of[f]; return f; };
    for( size_t i = 0; i < bs.size(); )
    {
        size_t j = i;
        label sum = 0;
        for( ; j < bs.size() && bs[j][0] == bs[i][0] && bs[j][1] == bs[i][1]; ++j )
        {
            sum += bs[j][2];
            for( const label v : {bs[j][0], bs[j][1]} ) up[v].emplace(bs[j][3], bs[j][3]);
        }
        if( j - i != 2 || sum ) { ++s.badEdges; atBad.insert(bs[i][0]); atBad.insert(bs[i][1]); }
        for( size_t k = i + 1; k < j; ++k ) for( const label v : {bs[i][0], bs[i][1]} )
        {
            auto& of = up[v];
            of[root(of, bs[k][3])] = root(of, bs[i][3]);
        }
        i = j;
    }
    for( auto& v : up )
    {
        int rings = 0;
        for( const auto& f : v.second ) rings += f.first == f.second;
        if( rings > 1 ) { s.pinched += rings - 1; s.pinchedAt.insert(v.first); }
    }
    return s;
}

struct Result
{
    std::map<std::string, std::string> codes;           // what is wrong, and more on it
    std::map<std::string, std::array<int, 4>> byKind;   // squashed faces before, after; edges without length before, after
    int flat0 = 0, flat1 = 0, edge0 = 0, edge1 = 0, n = 0, again = 0, moved = 0, parted = 0, fresh = 0, nF = 0, nP = 0, nC = 0;
    double ms = 0, farthest = 0;
    uint64_t hash = 0;
    std::string reasons;
    Plain before, after;
    std::vector<label> oldFace, oldPoint;
    State was, is;
};

uint64_t hashOf(const Plain& p)
{
    uint64_t h = 1469598103934665603ull;
    const auto add = [&](const void* at, const size_t n) { const unsigned char* c = static_cast<const unsigned char*>(at); for( size_t i = 0; i < n; ++i ) h = (h ^ c[i])*1099511628211ull; };
    if( p.P.size() ) add(p.P.begin(), p.P.size()*sizeof(point));
    forAll(p.F, f) { const label n = p.F[f].size(); add(&n, sizeof(n)); add(p.F[f].begin(), n*sizeof(label)); }
    add(p.own.begin(), p.own.size()*sizeof(label));
    add(p.nei.begin(), p.nei.size()*sizeof(label));
    for( size_t k = 0; k < p.start.size(); ++k ) { add(&p.start[k], sizeof(label)); add(&p.size[k], sizeof(label)); }
    return h;
}

volatile int* phase = nullptr;                          // for the program that watches: 1 the case is made, 2 folded, 3 looked at, 4 folded again

struct Trap                                             // floating point errors stop the program as they do in the mesher
{
    Trap() { feclearexcept(FE_ALL_EXCEPT); feenableexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW); }
    ~Trap() { fedisableexcept(FE_ALL_EXCEPT); feclearexcept(FE_ALL_EXCEPT); }
};

//- the mesh through the step, and what became of it
Result run(const Plain& before, const Time& time, const Options& o, const double delta, const bool flatCells, const fileName& dump = "")
{
    Result res;
    res.before = before;
    const Plain& b = res.before;
    res.nF = b.F.size(); res.nP = b.P.size(); res.nC = b.nC;
    const auto wrong = [&](const std::string& code, const std::string& more = "") { res.codes.emplace(code, more); };
    if( phase ) *phase = 1;
    res.was = stateOf(b);
    const State& was = res.was;
    if( was.broken || was.nOpen || was.nFew ) { wrong("BADINPUT", was.broken ? was.what : "open or few"); return res; }
    faceList faces(b.F);
    cellList cells(b.nC);
    {
        const auto of = b.cells();
        forAll(cells, c) { cells[c].setSize(of[c].size()); forAll(cells[c], i) cells[c][i] = of[c][i]; }
    }
    wordList names(b.names.size());
    labelList start(names.size()), size(names.size());
    forAll(names, k) { names[k] = b.names[k]; start[k] = b.start[k]; size[k] = b.size[k]; }
    polyMeshGen mesh(time, b.P, faces, cells, names, start, size);
    {
        // (as in the mesh made: are the owners and neighbours what is meant?)
        const Plain same = plainOf(mesh);
        if( same.nInt != b.nInt || !(same.own == b.own) ) { wrong("BADINPUT", "owners"); return res; }
        forAll(b.nei, f) if( same.nei[f] != b.nei[f] ) { wrong("BADINPUT", "neighbours"); return res; }
    }
    if( dump.size() ) { mkDir(dump/"before"); const fileName from = time.path()/time.constant()/"polyMesh"; mkDir(from); mesh.write(); Foam::rmDir(dump/"before"); Foam::cp(from, dump/"before"); }
    // which face and point is which afterwards: a subset for each binary digit of its number
    int digits = 1;
    while( (label(1) << digits) < max(b.F.size(), b.P.size()) ) ++digits;
    std::vector<label> fs, ps, qs;                      // (of the points the noughts too: a new one between two others has a digit that is neither)
    for( int k = 0; k < digits; ++k )
    {
        fs.push_back(mesh.addFaceSubset("f" + std::to_string(k)));
        ps.push_back(mesh.addPointSubset("p" + std::to_string(k)));
        forAll(b.F, f) if( f >> k & 1 ) mesh.addFaceToSubset(fs[k], f);
        qs.push_back(mesh.addPointSubset("q" + std::to_string(k)));
        forAll(b.P, v) mesh.addPointToSubset(v >> k & 1 ? ps[k] : qs[k], v);
    }
    const auto call = [&](int& n) -> bool
    {
        try { const Trap trap; n = flatFaces::fold(mesh, "test"); return true; }
        catch( const Foam::error& e ) { wrong("EXC_FOAM", e.message()); }
        catch( const std::exception& e ) { wrong(std::string("EXC_STD"), e.what()); }
        catch( ... ) { wrong("EXC", "unknown"); }
        return false;
    };
    if( phase ) *phase = 2;
    static const bool asked = std::getenv("CFMESH_TRACE_FLAT") && std::getenv("CFMESH_BLOCK_REASONS");
    static std::FILE* const heard = asked ? std::tmpfile() : nullptr;
    if( asked )
    {
        std::cout.flush();
        if( ftruncate(fileno(heard), 0) ) {}
        ::lseek(fileno(heard), 0, SEEK_SET);
        dup2(fileno(heard), 1);
    }
    const auto t = std::chrono::steady_clock::now();
    const bool through = call(res.n);
    res.ms = 1e3*std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count();
    if( asked )
    {
        std::cout.flush();
        std::fflush(stdout);
        std::rewind(heard);
        std::string l;
        std::set<std::string> each;
        for( int ch; (ch = std::fgetc(heard)) != EOF; )
        {
            if( ch != '\n' ) { l.push_back(ch); continue; }
            const size_t left = l.find(" left [test] ");
            if( left != std::string::npos )
            {
                // (what it is, where, and why without the numbers)
                size_t why = l.find(": ", left);
                std::string name = l.find("edge left") != std::string::npos ? "edge" : "face", reason = why == std::string::npos ? "" : l.substr(why + 2);
                const size_t more = reason.find(": ");
                if( more != std::string::npos ) reason = reason.substr(0, more) + (reason.find("turned over") != std::string::npos ? " (turned over)" : "");
                each.insert(name + " " + l.substr(left + 13, l.find(' ', left + 13) - left - 13) + ": " + (reason.empty() ? "no reason" : reason));
            }
            l.clear();
        }
        for( const auto& x : each ) res.reasons += (res.reasons.empty() ? "" : "; ") + x;
        std::clearerr(heard);
    }
    if( !through ) return res;
    if( phase ) *phase = 3;
    if( res.ms > 2000 ) wrong("SLOW", text("%.0f ms", res.ms));
    res.after = plainOf(mesh);
    const Plain& a = res.after;
    if( dump.size() ) { const fileName from = time.path()/time.constant()/"polyMesh"; mesh.write(); mkDir(dump); Foam::rmDir(dump/"after"); Foam::cp(from, dump/"after"); }
    res.hash = hashOf(a);
    // -- the lists fit together
    std::vector<label>&oldFace = res.oldFace, &oldPoint = res.oldPoint;
    oldFace.assign(a.F.size(), 0);
    oldPoint.assign(a.P.size(), 0);
    for( int k = 0; k < digits; ++k )
    {
        labelLongList in;
        mesh.facesInSubset(fs[k], in);
        forAll(in, i) if( in[i] < a.F.size() ) oldFace[in[i]] += label(1) << k; else wrong("SUBSETS");
        in.clear();
        mesh.pointsInSubset(ps[k], in);
        std::vector<char> has(a.P.size(), 0);
        forAll(in, i) if( in[i] < a.P.size() ) { if( oldPoint[in[i]] >= 0 ) oldPoint[in[i]] += label(1) << k; ++has[in[i]]; } else wrong("SUBSETS");
        in.clear();
        mesh.pointsInSubset(qs[k], in);
        forAll(in, i) if( in[i] < a.P.size() ) ++has[in[i]]; else wrong("SUBSETS");
        forAll(a.P, v) if( has[v] != 1 ) { if( has[v] > 1 ) wrong("SUBSETS", "a point in too many"); oldPoint[v] = -1; }
    }
    res.fresh = std::count(oldPoint.begin(), oldPoint.end(), label(-1));
    if( a.nC != b.nC ) { wrong("CELLS", text("%d to %d", b.nC, a.nC)); return res; }
    if( a.names != b.names ) wrong("PATCHES", "names");
    {
        label at = a.nInt;
        for( size_t k = 0; k < a.start.size(); ++k )
        {
            if( a.start[k] != at || a.size[k] < 0 ) { wrong("PATCHES", "start and size"); break; }
            at += a.size[k];
        }
        if( at != a.F.size() ) wrong("PATCHES", "faces outside of them");
    }
    const auto patchOf = [](const Plain& p, const label f)
    {
        for( size_t k = 0; k < p.start.size(); ++k ) if( f >= p.start[k] && f < p.start[k] + p.size[k] ) return int(k);
        return -1;
    };
    forAll(a.F, f)
    {
        const label g = oldFace[f];
        if( g >= b.F.size() || (f && g < oldFace[f - 1]) ) { wrong("ORDER", "faces mixed up"); return res; }
        if( f && g == oldFace[f - 1] ) wrong("i_DIVIDED", "a face divided");
        if( a.own[f] != b.own[g] || a.nei[f] != b.nei[g] ) { wrong("OWNERS", text("face %d", f)); return res; }
        if( (f < a.nInt) != (a.nei[f] >= 0) ) { wrong("ORDER", "inner and boundary faces"); return res; }
        if( f >= a.nInt && patchOf(a, f) != patchOf(b, g) ) wrong("PATCHES", text("a face from patch %d is on %d", patchOf(b, g), patchOf(a, f)));
        if( f && f < a.nInt && (a.own[f] < a.own[f - 1] || (a.own[f] == a.own[f - 1] && a.nei[f] < a.nei[f - 1])) ) wrong("ORDER", "upper triangular");
    }
    res.is = stateOf(a);
    const State& is = res.is;
    if( is.broken ) { wrong(is.what); return res; }
    // -- nothing done: nothing changed
    const auto same = [](const Plain& x, const Plain& y)
    {
        if( x.P.size() != y.P.size() || x.F.size() != y.F.size() || x.start != y.start || x.size != y.size ) return false;
        forAll(x.P, i) if( std::memcmp(&x.P[i], &y.P[i], sizeof(point)) ) return false;
        forAll(x.F, f) if( x.F[f] != y.F[f] ) return false;
        return x.own == y.own;
    };
    const auto total = [](const State& s) { return int(std::count(s.flat.begin(), s.flat.end(), 1)); };
    res.flat0 = total(was); res.flat1 = total(is);
    res.edge0 = was.edges.size(); res.edge1 = is.edges.size();
    if( !res.n && !same(a, b) ) wrong("CHANGED", "nothing done, and the mesh is not the same");
    if( !res.flat0 && !res.edge0 && res.n )
    {
        // (the step itself works to a limit five per cent higher)
        bool near = false;
        forAll(b.F, f) { scalar l2; vector S; flatFaces::measure(b.P, b.F[f], l2, S); if( mag(S) <= 1.0501e-6*l2 ) near = true; }
        if( !near ) wrong("CHANGED", "a mesh without defects");
    }
    // -- closed cells, a closed boundary
    if( is.nOpen ) wrong("OPENCELL", text("%d cells", is.nOpen));
    if( is.nFew ) wrong("FEWFACES", text("%d cells", is.nFew));
    if( is.badEdges > was.badEdges ) wrong("WALLEDGE", text("edges of the boundary not between two faces %d to %d", was.badEdges, is.badEdges));
    if( is.pinched + is.badEdges > was.pinched + was.badEdges && is.pinched > was.pinched ) wrong("PINCHED", text("boundary points with more than one ring of faces %d to %d", was.pinched, is.pinched));
    if( is.twins > was.twins ) wrong("TWINFACES", text("two faces of a cell on the same points %d to %d", was.twins, is.twins));
    if( is.crimped > was.crimped ) wrong("i_CRIMPED", text("cells that touch themselves at a point %d to %d", was.crimped, is.crimped));
    {
        std::vector<char> used(a.P.size(), 0);
        forAll(a.F, f) for( const label v : a.F[f] ) used[v] = 1;
        if( std::count(used.begin(), used.end(), 0) ) wrong("UNUSED", "points in no face");
    }
    // -- the points: where they were? (only points inside may move, by 15 percent of a cell)
    std::vector<char> wall(b.P.size(), 0), movedCell(b.nC, 0), left(b.P.size(), 0);
    // (the longest edge of the cells at each point, and their shortest that has a length)
    std::vector<double> least(b.P.size(), GREAT), most(b.P.size(), 0);
    {
        std::vector<double> cellLeast(b.nC, GREAT), cellMost(b.nC, 0);
        for( int pass = 0; pass < 3; ++pass )
            forAll(b.F, f) for( const label c : {b.own[f], b.nei[f]} )
            {
                if( c < 0 ) continue;
                const face& g = b.F[f];
                forAll(g, i)
                {
                    const double l = mag(b.P[g[i]] - b.P[g[g.fcIndex(i)]]);
                    if( !pass ) cellMost[c] = std::max(cellMost[c], l);
                    else if( pass == 1 ) { if( l > 1.5e-5*cellMost[c] ) cellLeast[c] = std::min(cellLeast[c], l); }
                    else { least[g[i]] = std::min(least[g[i]], cellLeast[c]); most[g[i]] = std::max(most[g[i]], cellMost[c]); }
                    if( f >= b.nInt ) wall[g[i]] = 1;
                }
            }
    }
    // the boundary faces that have a point now and were not squashed before: as they were then, they are the shape of the wall
    // there (a point of a squashed face can have come into the face beside it on the way)
    std::vector<std::vector<label>> wallsAt(a.P.size());
    for( label f = a.nInt; f < a.F.size(); ++f )
    {
        scalar l2; vector S;
        flatFaces::measure(b.P, b.F[oldFace[f]], l2, S);
        if( mag(S) > 1e-4*l2 ) for( const label v : a.F[f] ) wallsAt[v].push_back(oldFace[f]);
    }
    const auto within = [&](const face& g, const vector& n, const point& x)
    {
        const vector e = mag(n.x()) < 0.7 ? vector(1, 0, 0) : vector(0, 1, 0), p = (n ^ e)/mag(n ^ e), q = n ^ p;
        bool in = false;
        forAll(g, i)
        {
            const vector c = b.P[g[i]] - x, d = b.P[g[g.fcIndex(i)]] - x;
            const double cx = c & p, cy = c & q, dx = d & p, dy = d & q;
            if( (cy > 0) != (dy > 0) && cx - (dx - cx)*cy/(dy - cy) > 0 ) in = !in;
            const vector e = d - c;
            const double t = magSqr(e) > 0 ? std::min(1., std::max(0., double(-(c & e)/magSqr(e)))) : 0;
            if( mag(c + t*e) < 1e-4*Foam::sqrt(magSqr(c) + magSqr(d)) ) return true;
        }
        return in;
    };
    std::vector<char> moved(a.P.size(), 0);
    forAll(a.P, v)
    {
        const label u = oldPoint[v];
        if( u < 0 ) continue;
        if( u >= b.P.size() ) { wrong("SUBSETS", "points"); return res; }
        if( left[u] ) ++res.parted;
        left[u] = 1;
        if( !std::memcmp(&a.P[v], &b.P[u], sizeof(point)) ) continue;
        ++res.moved;
        moved[v] = 1;
        res.farthest = std::max(res.farthest, mag(a.P[v] - b.P[u])/most[u]);
        if( !wall[u] ) continue;
        const vector by = a.P[v] - b.P[u];
        double off = 0;
        int in = 0;
        for( const label f : wallsAt[v] )
        {
            const face& g = b.F[f];
            scalar l2; vector S;
            flatFaces::measure(b.P, g, l2, S);
            const vector n = S/(mag(S) + VSMALL);
            double warp = 0;
            for( const label w : g ) warp = std::max(warp, double(mag((b.P[w] - was.C[f]) & n)));
            off = std::max(off, (mag(by & n) - 1.01*warp)/Foam::sqrt(l2));
            if( within(g, n, a.P[v]) ) ++in;
        }
        std::string words;
        for( const label f : wallsAt[v] ) words += text(" [face %d now, was %d]", int(std::find(oldFace.begin(), oldFace.end(), f) - oldFace.begin()), int(f));
        const std::string far = text("a boundary point by %.3g, %.3g of the longest edge there; %d wall faces there that are not squashed", mag(by), mag(by)/most[u], int(wallsAt[v].size()));
        if( wallsAt[v].empty() || off > 1e-3 ) wrong("WALLMOVED", far + text(", OFF their planes by %.3g of their size", off) + words);
        else if( !in ) wrong("WALLFOLDED", far + ", in their plane, but outside of them");
        else wrong("i_WALLSLID", far + ", in their plane and inside");
    }
    if( res.farthest > 0.5 ) wrong("i_MOVEDFAR", text("%.3g of the longest edge there", res.farthest));
    forAll(a.F, f) for( const label v : a.F[f] ) if( moved[v] ) { movedCell[a.own[f]] = 1; if( a.nei[f] >= 0 ) movedCell[a.nei[f]] = 1; }
    // (a point that is gone must have another in its place: a sound point, not one a defect has put there. Points nearer to each
    // other than a hundredth of the edges there are made one by the step where it helps)
    double swept = 0;
    {
        std::vector<double> wallArea(b.P.size(), 0);
        for( label f = b.nInt; f < b.F.size(); ++f ) for( const label v : b.F[f] ) wallArea[v] += mag(was.S[f]);
        // (a corner of a face there that is not squashed: a point at the tip of a spike without width, or in a straight edge, is none)
        std::vector<char> corner(b.P.size(), 0);
        forAll(b.F, f)
        {
            if( was.flat[f] ) continue;
            const face& g = b.F[f];
            // (points in one place count as one, and a spike without width is no part of the outline: its tip is no corner)
            double span = 0;
            for( const label v : g ) span = std::max(span, double(mag(b.P[v] - b.P[g[0]])));
            const double one = 3e-5*span;
            std::vector<std::vector<label>> at;
            for( const label v : g ) if( at.size() && mag(b.P[at.back()[0]] - b.P[v]) <= one ) at.back().push_back(v); else at.push_back({v});
            const auto join = [&](const size_t to, const size_t from) { at[to].insert(at[to].end(), at[from].begin(), at[from].end()); at.erase(at.begin() + from); };
            for( bool again = true; again && at.size() > 2; )
            {
                again = false;
                for( size_t i = 0; i < at.size() && !again; ++i )
                {
                    const size_t j = (i + 1) % at.size(), k = (i + 2) % at.size();
                    if( mag(b.P[at[i][0]] - b.P[at[j][0]]) <= one ) { join(i, j); again = true; }
                    else if( at.size() > 3 && mag(b.P[at[i][0]] - b.P[at[k][0]]) <= one ) { at[j].clear(); join(i, k); at.erase(std::find_if(at.begin(), at.end(), [](const std::vector<label>& x) { return x.empty(); })); again = true; }
                }
            }
            if( at.size() < 3 ) continue;
            for( size_t i = 0; i < at.size(); ++i )
            {
                const point &x = b.P[at[i][0]], &y = b.P[at[(i + 1) % at.size()][0]], &z = b.P[at[(i + at.size() - 1) % at.size()][0]];
                const vector to = y - x, from = z - x;
                if( mag(to ^ from) > 1e-3*mag(to)*mag(from) ) for( const label v : at[i] ) corner[v] = 1;
            }
        }
        double lost[2] = {0, 0}, size[2] = {0, 0}, far[2] = {0, 0}, offWall = 0;
        const auto toSegment = [](const point& x, const point& p, const point& q)
        {
            const vector d = q - p;
            const double t = magSqr(d) > 0 ? std::min(1., std::max(0., double((x - p) & d)/magSqr(d))) : 0;
            return double(mag(x - (p + t*d)));
        };
        const auto toWall = [&](const point& x)
        {
            double least = GREAT;
            for( label f = a.nInt; f < a.F.size(); ++f )
            {
                const face& g = a.F[f];
                const point c = is.C[f];
                forAll(g, i)
                {
                    const point &p = a.P[g[i]], &q = a.P[g[g.fcIndex(i)]];
                    least = std::min(least, std::min(toSegment(x, p, q), std::min(toSegment(x, p, c), toSegment(x, q, c))));
                    const vector n = (q - p) ^ (c - p);
                    if( !(magSqr(n) > 1e-24*std::pow(magSqr(q - p) + magSqr(c - p), 2)) ) continue;
                    // (over the inside of the triangle?)
                    if( (((q - p) ^ (x - p)) & n) >= 0 && (((c - q) ^ (x - q)) & n) >= 0 && (((p - c) ^ (x - c)) & n) >= 0 ) least = std::min(least, double(mag((x - p) & n)/mag(n)));
                }
            }
            return least;
        };
        int n[2] = {0, 0}, onto[2] = {0, 0};
        forAll(b.P, u)
        {
            if( left[u] ) continue;
            double d = GREAT;
            label by = -1;
            forAll(a.P, v) { const double e = magSqr((oldPoint[v] < 0 ? a.P[v] : b.P[oldPoint[v]]) - b.P[u]); if( e < d ) { d = e; by = oldPoint[v]; } }
            d = Foam::sqrt(d);
            if( wall[u] ) swept += d*wallArea[u];
            if( !b.pTag.size() || b.pTag[u] >= 0 || !(b.pSize[u] > 0) || !corner[u] ) continue;
            const int k = wall[u] ? 1 : 0;
            const double share = d/b.pSize[u];
            if( share > 0.011 ) { ++n[k]; onto[k] += by >= 0 && b.pTag[by] < 0; far[k] = std::max(far[k], double(d)/most[u]); if( k ) offWall = std::max(offWall, toWall(b.P[u])/most[u]); }
            if( share > lost[k] ) { lost[k] = share; size[k] = b.pSize[u]/most[u]; }
        }
        // (the wall itself is elsewhere by more than a hundredth of an edge: another shape)
        if( offWall > 0.01 ) wrong("WALLGONE", text("the wall is %.3g of the longest edge from where a point of it was", offWall));
        for( const int k : {0, 1} )
            if( n[k] ) wrong(k ? "WALLPOINTLOST" : "POINTLOST", text("%d sound points gone, nothing nearer than %.3g of the shortest edge there without defects (that: %.3g of the longest edge of the cells there); for %d of them the nearest is a sound point; FAR %.3g of the longest edge, the WALL now %.3g of it from there", n[k], lost[k], size[k], onto[k], far[k], offWall));
            else if( lost[k] > 1e-4 ) wrong(k ? "i_WALLPOINTNEAR" : "i_POINTNEAR", text("a sound point gone, nothing nearer than %.3g of the shortest edge there", lost[k]));
    }
    // -- the volumes
    double tolerance = 1e-9*mag(was.volume) + 3*swept, slim = 0;
    {
        std::vector<char> kept(b.F.size(), 0);
        forAll(a.F, f) if( a.F[f] == b.F[oldFace[f]] ) kept[oldFace[f]] = 1;        // (labels change when points go: a guess on the safe side)
        for( label f = b.nInt; f < b.F.size(); ++f )
        {
            const face& g = b.F[f];
            scalar l2; vector S;
            flatFaces::measure(b.P, g, l2, S);
            if( was.flat[f] ) { slim = std::max(slim, double(mag(S)/(Foam::sqrt(l2) + VSMALL))); continue; }
            const vector n = S/(mag(S) + VSMALL);
            double warp = 0;
            for( const label v : g ) warp = std::max(warp, double(mag((b.P[v] - was.C[f]) & n)));
            if( warp > 1e-12*Foam::sqrt(l2) ) tolerance += warp*mag(S);
        }
        double walls = 0;
        for( label f = b.nInt; f < b.F.size(); ++f ) walls += mag(was.S[f]);
        tolerance += walls*(2*slim + 3*delta*std::max(1., 0.)*Foam::cbrt(mag(was.volume)));
    }
    if( !(mag(is.volume - was.volume) <= tolerance) ) wrong("VOLUME", text("%.12g to %.12g, %.3g, allowed %.3g, REL %.3g of the mean cell", was.volume, is.volume, is.volume - was.volume, tolerance, mag(is.volume - was.volume)*b.nC/mag(was.volume)));
    double worst = 0, worstBeside = 0, worstMean = 0, worstThin = 0, worstMoved = 0;
    // (how large the cells are beside their largest neighbour, and how thick beside their longest edge: next to nothing or not?)
    std::vector<double> besideVol(b.nC, 0), longest(b.nC, 0);
    forAll(b.F, f)
    {
        if( b.nei[f] >= 0 ) { besideVol[b.own[f]] = std::max(besideVol[b.own[f]], double(was.vol[b.nei[f]])); besideVol[b.nei[f]] = std::max(besideVol[b.nei[f]], double(was.vol[b.own[f]])); }
        const face& g = b.F[f];
        forAll(g, i) { const double l = mag(b.P[g[i]] - b.P[g[g.fcIndex(i)]]); longest[b.own[f]] = std::max(longest[b.own[f]], l); if( b.nei[f] >= 0 ) longest[b.nei[f]] = std::max(longest[b.nei[f]], l); }
    }
    for( label c = 0; c < b.nC; ++c )
    {
        const double mean = mag(was.volume)/b.nC;
        if( was.vol[c] > 1e-12*mean && !(is.vol[c] > 0) ) wrong("NEGATIVE", text("cell %d, volume %.3g to %.3g", c, was.vol[c], is.vol[c]));
        if( was.vol[c] > 1e-12*mean && movedCell[c] ) worstMoved = std::max(worstMoved, mag(is.vol[c] - was.vol[c])/was.vol[c]);
        if( !(was.vol[c] > 1e-12*mean) || movedCell[c] ) continue;
        const double by = mag(is.vol[c] - was.vol[c])/was.vol[c];
        if( by <= worst ) continue;
        worst = by;
        worstBeside = besideVol[c] > 0 ? was.vol[c]/besideVol[c] : -1;
        worstMean = was.vol[c]/mean;
        worstThin = was.vol[c]/(longest[c]*longest[c]*longest[c] + VSMALL);
    }
    if( worstMoved > 0.3 ) wrong("i_CELLMOVED", text("a cell with a moved point by %.3g of its volume", worstMoved));
    const bool planar = tolerance < 1e-6*mag(was.volume);
    if( worst > 0.3 ) wrong("CELLVOLUME", text("a cell without a moved point by %.3g of it; that cell is BESIDE %.3g of its largest neighbour, MEAN %.3g of the mean cell, CUBE %.3g of its longest edge cubed", worst, worstBeside, worstMean, worstThin));
    else if( planar && worst > 0.02 ) wrong("i_CELLVOLUME", text("a cell without a moved point by %.3g of it", worst));
    int narrow = 0;
    double narrowest = 0;
    for( label c = 0; c < b.nC; ++c ) if( was.aspect[c] <= 1000 && is.aspect[c] > 1000 ) { ++narrow; narrowest = std::max(narrowest, is.aspect[c]); }
    if( narrow ) wrong("NARROW", text("%d cells with an aspect ratio above 1000 now, up to %.4g", narrow, narrowest));
    // -- the faces: none worse than allowed
    int leftWorse = 0, turned = 0, skewed = 0, skewedFlat = 0, turnedFlat = 0, newFlat = 0, failTets = 0;
    double worstSkew = 0;
    label turnedAt = -1;
    forAll(a.F, f)
    {
        const label g = oldFace[f];
        if( is.flat[f] )
        {
            if( !was.flat[g] ) ++newFlat;
            else if( (is.invalid[f] && !was.invalid[g]) || (is.skew[f] > 4 && !(was.skew[g] > 4)) ) ++leftWorse;
            continue;
        }
        if( is.invalid[f] && was.flat[g] ) { ++turnedFlat; turnedAt = f; }
        else if( is.invalid[f] && !was.invalid[g] ) { ++turned; turnedAt = f; }
        if( is.bad[f] && !was.bad[g] ) ++failTets;
        if( is.skew[f] > 3.8 && (was.flat[g] || !(was.skew[g] > 3.8)) ) { ++(was.flat[g] ? skewedFlat : skewed); worstSkew = std::max(worstSkew, is.skew[f]); }
    }
    if( leftWorse ) wrong("LEFTWORSE", text("%d faces still squashed, now past the limits of checkMesh", leftWorse));
    if( turned ) wrong("TURNED", text("%d faces, such as %d (was %d)", turned, turnedAt, oldFace[turnedAt]));
    if( turnedFlat ) wrong("TURNEDFLAT", text("%d faces that were squashed, such as %d (was %d)", turnedFlat, turnedAt, oldFace[turnedAt]));
    if( newFlat ) wrong("NEWFLAT", text("%d faces", newFlat));
    if( skewed ) wrong("SKEWED", text("%d faces, up to %.3g", skewed, worstSkew));
    if( skewedFlat ) wrong("SKEWEDFLAT", text("%d faces that were squashed, up to %.3g", skewedFlat, worstSkew));
    if( failTets ) wrong("i_FACETETS", text("%d faces more that fail the face-tet test", failTets));
    // -- what is left
    const auto kindOf = [&](const int tag) { return tag < 0 ? std::string("none") : std::to_string(tag); };
    forAll(b.F, f) if( was.flat[f] )
    {
        int tag = b.fTag.size() ? b.fTag[f] : -1;
        if( tag < 0 && b.pTag.size() ) for( const label v : b.F[f] ) tag = std::max(tag, b.pTag[v]);
        ++res.byKind[kindOf(tag)][0];
        const auto it = std::lower_bound(oldFace.begin(), oldFace.end(), f);
        if( it != oldFace.end() && *it == f && is.flat[it - oldFace.begin()] ) ++res.byKind[kindOf(tag)][1];
    }
    const auto edgeKind = [&](const label u, const label v) { return kindOf(b.pTag.size() ? std::max(b.pTag[u], b.pTag[v]) : -1); };
    for( const auto& e : was.edges ) ++res.byKind[edgeKind(e.first, e.second)][2];
    for( const auto& e : is.edges ) ++res.byKind[oldPoint[e.first] < 0 || oldPoint[e.second] < 0 ? std::string("none") : edgeKind(oldPoint[e.first], oldPoint[e.second])][3];
    // (one that cannot go: a cell would have fewer than four faces without it, or fewer that are not squashed)
    int noWay = 0, noWayEdges = 0;
    if( res.flat1 || res.edge1 )
    {
        const auto cells = a.cells();
        const auto few = [&](const label c, const label u, const label v)
        {
            int n = 0;
            for( const label f : cells[c] )
            {
                if( is.flat[f] ) continue;
                std::set<label> on;
                for( const label x : a.F[f] ) on.insert(x == u ? v : x);
                n += on.size() > 2;
            }
            return n < 4;
        };
        forAll(a.F, f) if( is.flat[f] && (few(a.own[f], -1, -1) || (a.nei[f] >= 0 && few(a.nei[f], -1, -1))) ) ++noWay;
        for( const auto& e : is.edges )
        {
            bool no = false;
            for( label c = 0; c < a.nC && !no; ++c )
            {
                bool hasU = false, hasV = false;
                for( const label f : cells[c] ) for( const label x : a.F[f] ) { hasU |= x == e.first; hasV |= x == e.second; }
                if( hasU && hasV ) no = few(c, e.first, e.second);
            }
            noWayEdges += no;
        }
    }
    if( res.flat1 > noWay ) wrong("LEFTFLAT", text("%d of %d%s", res.flat1, res.flat0, noWay ? text(", %d of them in cells of too few faces", noWay).c_str() : ""));
    else if( res.flat1 ) wrong("i_LEFTFLAT_FEW", text("%d of %d", res.flat1, res.flat0));
    if( res.edge1 > noWayEdges ) wrong("LEFTEDGE", text("%d of %d%s", res.edge1, res.edge0, noWayEdges ? text(", %d of them in cells of too few faces", noWayEdges).c_str() : ""));
    else if( res.edge1 ) wrong("i_LEFTEDGE_FEW", text("%d of %d", res.edge1, res.edge0));
    // -- once more
    if( o.twice )
    {
        if( phase ) *phase = 4;
        const double ms = res.ms;
        if( call(res.again) )
        {
            const Plain twice = plainOf(mesh);
            const bool unchanged = same(a, twice);
            if( !res.flat1 && !res.edge1 && (res.again || !unchanged) ) wrong("AGAIN", text("a second call does %d more, though nothing was left", res.again));
            else if( res.again ) wrong("i_MORE", text("a second call does %d more", res.again));
            if( !res.again && !unchanged ) wrong("CHANGED", "nothing done at the second call, and the mesh is not the same");
        }
        res.ms = ms;
        if( phase ) *phase = 3;
    }
    if( flatCells )
    {
        // (a mesh with cells without volume: only that it stays closed and nothing crashes)
        for( auto it = res.codes.begin(); it != res.codes.end(); )
        {
            static const std::set<std::string> matter = {"OPENCELL", "FEWFACES", "REPEATEDPOINT", "SMALLFACE", "LABELS", "CELLS", "PATCHES", "ORDER", "OWNERS", "EXC_FOAM", "EXC_STD", "EXC", "SLOW", "CHANGED", "WALLEDGE", "UNUSED", "SUBSETS"};
            if( matter.count(it->first) ) ++it; else it = res.codes.erase(it);
        }
    }
    return res;
}

std::string asLine(const Case& c, const Result& r)
{
    std::ostringstream os;
    os << c.seed << '\t';
    bool first = true;
    for( const auto& x : r.codes ) { os << (first ? "" : ",") << x.first; first = false; }
    if( first ) os << "ok";
    os << '\t' << r.nC << ' ' << r.nF << ' ' << r.nP << '\t' << r.flat0 << ' ' << r.flat1 << ' ' << r.edge0 << ' ' << r.edge1
       << '\t' << r.n << ' ' << r.again << ' ' << r.moved << ' ' << r.parted + r.fresh << '\t' << text("%.2f", r.ms) << '\t' << text("%016llx", (unsigned long long)r.hash) << '\t'
       << (c.flatCells ? "F" : "") << (c.close ? "C" : "") << (c.shuffled ? "S" : "") << (c.warped ? "W" : "") << (c.delta > 0 ? "D" : "") << "-\t";
    for( size_t k = 0; k < c.base.size(); ++k ) os << (k ? "; " : "") << c.base[k];
    os << '\t';
    for( size_t k = 0; k < c.defects.size(); ++k ) os << (k ? "," : "") << c.defects[k];
    os << '\t';
    first = true;
    for( const auto& x : r.byKind )
    {
        const int id = x.first == "none" ? -1 : std::atoi(x.first.c_str());
        os << (first ? "" : ",") << (id < 0 ? std::string("none") : c.kind[id]) << ':' << x.second[0] << ':' << x.second[1] << ':' << x.second[2] << ':' << x.second[3];
        first = false;
    }
    os << '\t';
    first = true;
    for( const auto& x : r.codes ) if( x.second.size() ) { os << (first ? "" : " | ") << x.first << ": " << x.second; first = false; }
    if( r.reasons.size() ) os << '\t' << r.reasons;
    std::string s = os.str();
    std::replace(s.begin(), s.end(), '\n', ' ');
    return s;
}

// ---------------------------------------------------------------- many cases, each program that falls over started again behind it
struct Watch { volatile int phase; volatile long seed; volatile double since; };
std::vector<long> listed;
long seedAt(const long k) { return listed.empty() ? k : listed[k]; }
double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

int many(const long first, const long last, const int nProcs, const std::string& out, const Time& time, const Options& o)
{
    Watch* const w = static_cast<Watch*>(mmap(nullptr, nProcs*sizeof(Watch), PROT_READ | PROT_WRITE, MAP_SHARED | MAP_ANONYMOUS, -1, 0));
    std::vector<pid_t> pid(nProcs, 0);
    std::vector<long> next(nProcs);
    for( int i = 0; i < nProcs; ++i ) { next[i] = first + i; std::remove((out + "." + std::to_string(i)).c_str()); }
    const auto start = [&](const int i)
    {
        if( next[i] > last ) { pid[i] = 0; return; }
        w[i].since = now();
        w[i].seed = next[i];
        w[i].phase = 0;
        pid[i] = fork();
        if( pid[i] ) return;
        phase = &w[i].phase;
        std::FILE* f = std::fopen((out + "." + std::to_string(i)).c_str(), "a");
        for( long s = next[i]; s <= last; s += nProcs )
        {
            w[i].seed = s;
            w[i].since = now();
            w[i].phase = 0;
            const Case c = makeCase(seedAt(s), o);
            const Result r = run(plainOf(c.m, seedAt(s), c.shuffled), time, o, c.delta, c.flatCells);
            std::fprintf(f, "%s\n", asLine(c, r).c_str());
            std::fflush(f);
        }
        std::fclose(f);
        _exit(0);
    };
    for( int i = 0; i < nProcs; ++i ) start(i);
    int running = nProcs;
    while( running )
    {
        running = 0;
        for( int i = 0; i < nProcs; ++i )
        {
            if( !pid[i] ) continue;
            ++running;
            int status = 0;
            std::string code;
            if( waitpid(pid[i], &status, WNOHANG) == pid[i] )
            {
                if( WIFEXITED(status) && !WEXITSTATUS(status) ) { pid[i] = 0; continue; }
                code = WIFSIGNALED(status) ? "SIGNAL" + std::to_string(WTERMSIG(status)) : "EXIT" + std::to_string(WEXITSTATUS(status));
            }
            else if( now() - w[i].since > o.limit )
            {
                kill(pid[i], SIGKILL);
                waitpid(pid[i], &status, 0);
                code = "TIMEOUT";
            }
            else continue;
            const char* const names[] = {"MAKING", "MAKING", "FOLD", "LOOKING", "SECONDFOLD"};
            std::FILE* f = std::fopen((out + "." + std::to_string(i)).c_str(), "a");
            std::fprintf(f, "%ld\t%s_%s\t0 0 0\t0 0 0 0\t0 0 0 0\t0\t0\t-\t\t\t\t\n", seedAt(w[i].seed), code.c_str(), names[w[i].phase]);
            std::fclose(f);
            next[i] = w[i].seed + nProcs;
            start(i);
        }
        usleep(20000);
    }
    // one file, in order
    std::vector<std::pair<long, std::string>> all;
    for( int i = 0; i < nProcs; ++i )
    {
        const std::string name = out + "." + std::to_string(i);
        std::FILE* f = std::fopen(name.c_str(), "r");
        if( !f ) continue;
        std::string s;
        for( int ch; (ch = std::fgetc(f)) != EOF; ) if( ch == '\n' ) { all.push_back({std::atol(s.c_str()), s}); s.clear(); } else s.push_back(ch);
        std::fclose(f);
        std::remove(name.c_str());
    }
    std::sort(all.begin(), all.end());
    std::FILE* f = std::fopen(out.c_str(), "w");
    for( const auto& x : all ) std::fprintf(f, "%s\n", x.second.c_str());
    std::fclose(f);
    return 0;
}

// ---------------------------------------------------------------- one case in words, and made small
void tell(const Result& r, std::ostream& os)
{
    const Plain &b = r.before, &a = r.after;
    os.precision(17);
    const auto faces = [&](const Plain& p, const State& s, const std::vector<label>* old)
    {
        forAll(p.F, f)
        {
            os << "  face " << f;
            if( old ) os << " (was " << (*old)[f] << ")";
            os << ' ' << p.own[f] << (p.nei[f] >= 0 ? " | " + std::to_string(p.nei[f]) : " wall") << " :";
            for( const label v : p.F[f] ) os << ' ' << v;
            if( size_t(f) < s.flat.size() )
            {
                if( s.flat[f] ) os << "   SQUASHED";
                if( s.invalid[f] && !s.flat[f] ) os << "   INVALID";
                if( !s.flat[f] ) os << text("   skew %.3g angle %.3g", s.skew[f], s.angle[f]);
                if( s.bad[f] && !s.flat[f] ) os << " (tets)";
            }
            os << '\n';
        }
    };
    os << "before: " << b.nC << " cells, " << b.F.size() << " faces (" << b.nInt << " inner), " << b.P.size() << " points\n";
    forAll(b.P, v) os << "  point " << v << "  " << b.P[v].x() << ' ' << b.P[v].y() << ' ' << b.P[v].z() << '\n';
    faces(b, r.was, nullptr);
    for( size_t c = 0; c < r.was.vol.size(); ++c ) os << "  cell " << c << " volume " << text("%.6g", r.was.vol[c]) << (c < r.is.vol.size() ? text(" to %.6g", r.is.vol[c]) : "") << '\n';
    for( const auto& e : r.was.edges ) os << "  edge without length " << e.first << ' ' << e.second << "  " << text("%.3g", mag(b.P[e.first] - b.P[e.second])) << '\n';
    if( a.F.size() )
    {
        os << "after: " << a.F.size() << " faces, " << a.P.size() << " points\n";
        forAll(a.P, v)
        {
            const label u = size_t(v) < r.oldPoint.size() ? r.oldPoint[v] : -1;
            os << "  point " << v << " (was " << u << ")";
            if( u >= 0 && u < b.P.size() && a.P[v] != b.P[u] ) os << "  moved by " << text("%.3g to %.17g %.17g %.17g", mag(a.P[v] - b.P[u]), a.P[v].x(), a.P[v].y(), a.P[v].z());
            os << '\n';
        }
        faces(a, r.is, &r.oldFace);
        for( const auto& e : r.is.edges ) os << "  edge without length " << e.first << ' ' << e.second << '\n';
    }
}

//- does it still go wrong in this way? In a program of its own: it may fall over
bool stillWrong(const Msh& m, const Case& c, const std::string& code, const Time& time, const Options& o, const bool shuffled)
{
    int* const answer = static_cast<int*>(mmap(nullptr, 2*sizeof(int), PROT_READ | PROT_WRITE, MAP_SHARED | MAP_ANONYMOUS, -1, 0));
    answer[0] = answer[1] = 0;
    const pid_t pid = fork();
    if( !pid )
    {
        phase = answer + 1;
        const Result r = run(plainOf(m, c.seed, shuffled), time, o, c.delta, c.flatCells);
        // (CODE:text : and this text among the reasons of the step, with CFMESH_TRACE_FLAT and CFMESH_BLOCK_REASONS set)
        const size_t colon = code.find(':');
        answer[0] = r.codes.count(code.substr(0, colon)) && !r.codes.count("BADINPUT") && (colon == std::string::npos || r.reasons.find(code.substr(colon + 1)) != std::string::npos) ? 1 : 2;
        _exit(0);
    }
    int status = 0;
    const double t = now();
    bool stopped = false;
    while( waitpid(pid, &status, WNOHANG) != pid )
    {
        if( now() - t > o.limit ) { kill(pid, SIGKILL); waitpid(pid, &status, 0); stopped = true; break; }
        usleep(300);
    }
    bool wrong = answer[0] == 1;
    if( !answer[0] ) wrong = stopped ? code.find("TIMEOUT") == 0 : WIFSIGNALED(status) && code.find("SIGNAL" + std::to_string(WTERMSIG(status))) == 0 && answer[1] > 1;
    munmap(answer, 2*sizeof(int));
    return wrong;
}

Msh reduced(const Case& c, const std::string& code, const Time& time, const Options& o, bool& shuffled)
{
    Msh m = c.m;
    shuffled = c.shuffled;
    // (no flatter cells than there were: a cell without volume is another fault)
    const auto flattest = [](const Msh& t)
    {
        Msh::Shape s;
        t.shape(s);
        std::vector<double> l(t.there.size(), 0);
        for( const Fc& f : t.F ) for( size_t i = 0; i < f.v.size(); ++i )
        {
            const double d = mag(t.P[f.v[i]] - t.P[f.v[(i + 1) % f.v.size()]]);
            for( const int k : {f.own, f.nei} ) if( k >= 0 ) l[k] = std::max(l[k], d);
        }
        double least = GREAT;
        for( size_t k = 0; k < l.size(); ++k ) if( t.there[k] ) least = std::min(least, s.vol[k]/(l[k]*l[k]*l[k] + VSMALL));
        // (nor cells of fewer than four faces that are not squashed)
        std::vector<int> real(t.there.size(), 0);
        for( size_t f = 0; f < t.F.size(); ++f ) if( !t.F[f].dead() && !s.flat[f] ) for( const int k : {t.F[f].own, t.F[f].nei} ) if( k >= 0 ) ++real[k];
        for( size_t k = 0; k < l.size(); ++k ) if( t.there[k] && real[k] < 4 ) least = 0;
        return least;
    };
    const double start = flattest(m), flat = start > 0 ? std::min(1e-2, 0.5*start) : -1;
    const auto fits = [&](const Msh& t) { return t.closed() && (c.flatCells || (t.sound(false, 3.4, 85) && flattest(t) > flat)) && stillWrong(t, c, code, time, o, shuffled); };
    if( shuffled ) { shuffled = false; if( !fits(m) ) shuffled = true; }
    for( int round = 0; round < 6; ++round )
    {
        const size_t faces = std::count_if(m.F.begin(), m.F.end(), [](const Fc& f) { return !f.dead(); });
        const int cells = m.nCells();
        size_t points = 0;
        // cells away, many at once first
        for( int chunk = std::max(1, m.nCells()/2); chunk >= 1; chunk /= 2 )
            for( size_t at = 0; at < m.there.size(); )
            {
                Msh t = m;
                int n = 0;
                size_t k = at;
                for( ; k < t.there.size() && n < chunk; ++k ) if( t.there[k] ) { t.removeCell(k, 0); ++n; }
                if( n && t.nCells() > 0 && fits(t) ) m = t;
                at = k;
            }
        // points of an edge out, faces between the same cells made one, cells made one
        for( size_t v = 0; v < m.P.size(); ++v )
        {
            const Ring us = m.neighbours(v);
            if( us.size() != 2 ) continue;
            Msh t = m;
            bool good = true;
            for( Fc& f : t.F ) { const int i = Msh::place(f.v, v); if( i >= 0 ) { if( f.v.size() < 4 ) good = false; else f.v.erase(f.v.begin() + i); } }
            if( good && fits(t) ) m = t;
        }
        for( size_t f = 0; f < m.F.size(); ++f ) for( size_t g = 0; g < m.F.size(); ++g )
        {
            if( f == g || m.F[f].dead() || m.F[g].dead() || m.F[f].own != m.F[g].own || m.F[f].nei != m.F[g].nei ) continue;
            Msh t = m;
            if( t.F[f].nei < 0 ) t.F[g].patch = t.F[f].patch;
            if( t.joinFaces(f, g) && fits(t) ) m = t;
        }
        for( size_t f = 0; f < m.F.size(); ++f )
        {
            if( m.F[f].dead() || m.F[f].nei < 0 ) continue;
            Msh t = m;
            t.joinCells(t.F[f].own, t.F[f].nei);
            if( fits(t) ) m = t;
        }
        // one patch, round numbers for the places
        { Msh t = m; for( Fc& f : t.F ) if( f.nei < 0 ) f.patch = 0; t.nPatch = 1; if( fits(t) ) m = t; }
        for( const double grid : {1., 0.5, 0.1, 0.01, 1e-3, 1e-4} )
            for( size_t v = 0; v < m.P.size(); ++v )
            {
                bool used = false;
                for( const Fc& f : m.F ) if( Msh::place(f.v, v) >= 0 ) used = true;
                if( !used ) continue;
                ++points;
                // (all points in one place together)
                Msh t = m;
                const point x = m.P[v];
                point y;
                for( int d = 0; d < 3; ++d ) y[d] = std::round(x[d]/(grid*m.size))*grid*m.size;
                if( y == x ) continue;
                for( size_t w = 0; w < t.P.size(); ++w ) if( mag(t.P[w] - x) <= 2e-5*m.size ) t.P[w] = y + (t.P[w] - x);
                if( fits(t) ) m = t;
            }
        if( faces == size_t(std::count_if(m.F.begin(), m.F.end(), [](const Fc& f) { return !f.dead(); })) && cells == m.nCells() && round ) break;
    }
    return m;
}
}

int main(int argc, char* argv[])
{
    using namespace fz;
    std::map<std::string, std::string> args;
    std::vector<std::string> plain;
    for( int i = 1; i < argc; ++i )
    {
        const std::string a = argv[i];
        if( a == "-big" || a == "-small" ) args[a] = "1";
        else if( a == "-reduce" && i + 2 < argc ) { args[a] = argv[i + 1]; args["-code"] = argv[i + 2]; i += 2; }
        else if( a[0] == '-' && i + 1 < argc ) args[a] = argv[++i];
    }
    Options o;
    o.big = args.count("-big");
    if( args.count("-limit") ) o.limit = std::atof(args["-limit"].c_str());
    if( args.count("-twice") ) o.twice = std::atoi(args["-twice"].c_str());
    if( args.count("-kind") ) for( int k = 0; k < nKinds; ++k ) if( args["-kind"] == kinds[k] ) o.only = k;
    if( args.count("-skip") ) { std::istringstream is(args["-skip"]); std::string x; while( std::getline(is, x, ',') ) o.skip.insert(std::atoi(x.c_str())); }
    // (the traps are set round the step alone; OpenFOAM's own handler writes the stack each time, which takes seconds)
    unsetenv("FOAM_SIGFPE");
    unsetenv("FOAM_SETNAN");
    // (what the library says goes nowhere, unless the reasons of the step are asked for; level 0 would make errors end the program)
    std::FILE* const out = fdopen(dup(1), "w");
    const auto say = [out](const std::string& s) { std::fputs(s.c_str(), out); std::fflush(out); };
    if( !args.count("-one") || !std::getenv("CFMESH_TRACE_FLAT") ) { const int nowhere = ::open("/dev/null", O_WRONLY); dup2(nowhere, 1); }
    FatalError.throwExceptions();
    FatalIOError.throwExceptions();
    const std::string work = args.count("-work") ? args["-work"] : "random_blocks_" + std::to_string(getpid());
    mkDir(fileName(work)/"case"/"constant");
    mkDir(fileName(work)/"case"/"system");
    {
        std::FILE* const f = std::fopen((work + "/case/system/controlDict").c_str(), "w");
        std::fputs("FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }\napplication none; startFrom startTime; startTime 0; "
            "stopAt endTime; endTime 1; deltaT 1; writeControl timeStep; writeInterval 1; writePrecision 17; writeFormat ascii;\n", f);
        std::fclose(f);
    }
    int answer = 0;
    try
    {
        const Time time("controlDict", fileName(work), "case", false);
        IOstream::defaultPrecision(17);
        const fileName dump = args.count("-dump") ? fileName(args["-dump"]) : fileName("");
        if( args.count("-one") || args.count("-reduce") )
        {
            const bool small = args.count("-reduce");
            Case c = makeCase(std::atol(args[small ? "-reduce" : "-one"].c_str()), o);
            std::string why;
            if( !c.m.closed(&why) ) say("NOT CLOSED: " + why + "\n");
            bool shuffled = c.shuffled;
            if( small )
            {
                if( !stillWrong(c.m, c, args["-code"], time, o, shuffled) ) { say("not wrong by " + args["-code"] + "\n"); answer = 1; }
                else c.m = reduced(c, args["-code"], time, o, shuffled);
            }
            std::ostringstream os;
            for( const auto& x : c.base ) os << x << "; ";
            os << "\ndefects:";
            for( const auto& x : c.defects ) os << ' ' << x;
            os << (c.flatCells ? " (cells without volume)" : "") << "\n";
            const Plain p = plainOf(c.m, c.seed, shuffled);
            if( args.count("-code") && args["-code"].find("SIGNAL") == 0 )
            {
                Result r;
                r.before = p;
                r.was = stateOf(p);
                tell(r, os);
            }
            say(os.str());
            const Result r = run(p, time, o, c.delta, c.flatCells, dump);
            os.str("");
            if( args.count("-words") || small ) tell(r, os);
            say(os.str() + asLine(c, r) + "\n");
        }
        else if( args.count("-list") )
        {
            std::ifstream is(args["-list"]);
            for( long k; is >> k; ) listed.push_back(k);
            answer = many(0, long(listed.size()) - 1, args.count("-procs") ? std::atoi(args["-procs"].c_str()) : 1, args.count("-out") ? args["-out"] : work + "/out.tsv", time, o);
        }
        else answer = many(std::atol(args["-first"].c_str()), std::atol(args["-last"].c_str()), args.count("-procs") ? std::atoi(args["-procs"].c_str()) : 1, args.count("-out") ? args["-out"] : work + "/out.tsv", time, o);
    }
    catch( const Foam::error& e ) { say("error: " + e.message() + "\n"); answer = 1; }
    if( !args.count("-work") ) Foam::rmDir(work);
    std::fflush(out);
    _exit(answer);
}
