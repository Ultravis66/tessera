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
// Faces squashed to a line, folded away, and edges without length, taken out (flatFaces.H).
//
// Such a face has no area: its outline runs along a line and back. Many steps of the mesher can leave one: three points
// of a cut on one line, two feet of the layers in one place, a layer that ends without height on a wall beside it, a
// polygon with a point on its side that is split across that side. Its cells are closed without it, as soon as the faces
// beside it have each other's points along the line. So it is closed like a zip: where its outline turns back, the point
// nearer to the turn goes into the edge to the farther one, in every face of the mesh that has that edge, and the turn
// goes out of the face; until nothing is left of it.
// What most of them come from are two points in one place at the ends of an edge: where layers run out (the points of a
// column that has no height), at the foot of a blade. Any later split of a face there leaves a piece without area. Such
// points are made one, in the squashed faces and everywhere else.
// No other point moves, but in two places: where such a face lies at a cell so flat that its centre is at a hair from the
// plane of a wall, a point of that cell inside the mesh gives way a little, so that the centre stays inside, or, where one is
// not enough at the very end, all of them, each by less. And where a face cannot go at all, a point of it moves off its line,
// on a wall along the wall.
// A cell of four faces needs them all. One of the others is divided first, and then the cell can do without the squashed one.
// A change is kept only where every cell round it stays closed, with four faces at least, where no face runs through a point
// twice, the boundary stays a surface as sound as it was, and no face beside it gets worse by what checkMesh measures (or by
// a little, far from any limit, where there is no other way; and where there is none at all, as far as the mesh stays within
// the limits of the check). A mesh without such faces and edges is not changed.
// Between two walls that touch along a line the squashed face is all that joins the cells on both sides there. Without it
// they touch in that line only, and the wall goes through it twice: each side gets points of its own, at the same place.
#include "flatFaces.H"
#include "cutCellMesher.H"
#include "decomposeFaces.H"
#include "localFaceQuality.H"
#include "parallelLists.H"
#include "polyMeshGen.H"
#include "polyMeshGenModifier.H"
#include "scopeTimer.H"
#include <array>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>

namespace Foam
{
namespace
{
using Loop = std::vector<label>;

//- Doubles (x, x) and spikes (x, b, x) go out of the loop; one of fewer than three points is empty then.
//- False: it runs through a point twice
bool tidy(Loop& g)
{
    for( size_t i = 0; g.size() > 2 && i < g.size(); )
    {
        const size_t n = g.size(), j = (i + 1) % n, k = (i + 2) % n;
        if( g[i] == g[j] ) g.erase(g.begin() + j);
        else if( g[i] == g[k] )
        {
            g.erase(g.begin() + std::max(j, k));
            g.erase(g.begin() + std::min(j, k));
        }
        else { ++i; continue; }
        i = 0;
    }
    if( g.size() < 3 ) g.clear();
    Loop s(g);
    std::sort(s.begin(), s.end());
    return std::adjacent_find(s.begin(), s.end()) == s.end();
}

class flatFaceFolder
{
    polyMeshGen& mesh_;
    polyMeshGenModifier mod_;
    faceListPMG& faces_;
    const cellListPMG& cells_;
    const pointField& pts_;
    const labelList& own_;
    const labelList& nei_;
    const label nInternal_;
    std::vector<label> patchStart_;
    const scalar aim_, last_;                   // skewness: above the one the mesh is made again, above the other it fails

    std::vector<char> known_;                   // the points round the squashed faces and the edges without length
    std::unordered_map<label, Loop> at_;        // the faces at those
    std::unordered_set<label> gone_;
    std::set<label> touched_;                   // the faces changed in this round
    label step_ = 0;                            // changes so far
    std::unordered_map<label, label> changed_;  // a cell: the last change at one of its faces
    std::map<std::array<label, 3>, label> refused_;     // an edge (its points, -1) or a face (it, -1, last) that did not go: the change before
    label nTrials_ = 0;
    static constexpr label mostTrials = 500000; // (a minute at most, on a mesh with hundreds of faces that do not go)

    //- what a trial has changed: the faces (an empty one is gone), the faces at the points
    struct change
    {
        std::map<label, Loop> loops;
        std::map<label, Loop> at;
        std::map<label, point> moved;
        std::set<label> points;                 // where the boundary can have become unsound
        bool parts = false;                     // points where cells touch without a face between them are to be made two
    } now_;
    bool mayPart_ = false;
    bool later_ = false;                        // the cells and the boundary may be open on the way, if they are closed in the end
    bool halfway_ = false;                      // a face that is no longer squashed, by however little, may stay
    bool mayMove_ = false;                      // a face that cannot go may get an area
    label nLeft_ = 0;                           // the squashed faces left in the end

    std::string why_;                           // of the last trial that failed
    label blame_ = -1;                          // the face that got worse in it
    std::set<std::pair<label, label>> tried_;   // the points it could not make one as things are

    //- An edge shorter than this part of the others round it: its ends are in one place. (The edges across a thin layer are as
    //- short beside those along it, but never one alone in a face)
    static constexpr scalar noLength = 1e-4;

    // (a little above the limit of the final check: what stands on it would be on either side)
    static scalar limit() { return 1.05*flatFaces::limit(); }

    const point& at(const label v, const bool tried) const
    {
        if( tried )
        {
            const auto it = now_.moved.find(v);
            if( it != now_.moved.end() ) return it->second;
        }
        return pts_[v];
    }
    //- a face on points of its own
    struct shape
    {
        face f;
        pointField p;
    };
    shape shapeOf(const Loop& g, const bool tried) const
    {
        shape s{face(label(g.size())), pointField(label(g.size()))};
        forAll(s.f, i)
        {
            s.f[i] = i;
            s.p[i] = at(g[i], tried);
        }
        return s;
    }
    bool flat(const Loop& g, const bool tried = true, const scalar most = limit()) const
    {
        if( g.size() < 3 ) return false;
        const shape s = shapeOf(g, tried);
        return flatFaces::squashed(s.p, s.f, most);
    }
    Loop loopOf(const label f, const bool tried = true) const
    {
        if( tried )
        {
            const auto it = now_.loops.find(f);
            if( it != now_.loops.end() ) return it->second;
        }
        if( gone_.count(f) ) return Loop();
        return Loop(faces_[f].begin(), faces_[f].end());
    }
    const Loop& facesAt(const label v, const bool tried = true) const
    {
        static const Loop none;
        if( tried )
        {
            const auto it = now_.at.find(v);
            if( it != now_.at.end() ) return it->second;
        }
        const auto it = at_.find(v);
        return it == at_.end() ? none : it->second;
    }
    void addFaceAt(const label v, const label f)
    {
        Loop fs(facesAt(v));
        const auto it = std::lower_bound(fs.begin(), fs.end(), f);
        if( it != fs.end() && *it == f ) return;
        fs.insert(it, f);
        now_.at[v].swap(fs);
    }
    label patchOf(const label f) const
    {
        return label(std::upper_bound(patchStart_.begin(), patchStart_.end(), f) - patchStart_.begin()) - 1;
    }
    std::set<label> patchesAt(const label v) const
    {
        std::set<label> p;
        for( const label f : facesAt(v) )
        {
            if( f < nInternal_ ) continue;
            const Loop g = loopOf(f);
            if( std::find(g.begin(), g.end(), v) != g.end() ) p.insert(patchOf(f));
        }
        return p;
    }

    //- 2: the faces are on the same points, 1: they have points in common that do not follow each other in both
    static label apart(const Loop& a, const Loop& b)
    {
        if( a.empty() || b.empty() ) return 0;
        const auto pieces = [](const Loop& g, const Loop& h, label& common)
        {
            label n = 0;
            common = 0;
            for( size_t i = 0; i < g.size(); ++i )
            {
                const bool here = std::find(h.begin(), h.end(), g[i]) != h.end();
                if( here ) ++common;
                if( here && std::find(h.begin(), h.end(), g[(i + 1) % g.size()]) == h.end() ) ++n;
            }
            return n;
        };
        label common, other;
        const label inA = pieces(a, b, common), inB = pieces(b, a, other);
        if( size_t(common) == a.size() && size_t(common) == b.size() ) return 2;
        return inA > 1 || inB > 1 ? 1 : 0;
    }

    //- the edges of a cell that are not between two of its faces, one each way
    label faultsOf(const label c, const bool tried, label& nFaces) const
    {
        std::vector<std::pair<std::pair<label, label>, label>> es;
        nFaces = 0;
        for( const label f : cells_[c] )
        {
            const Loop g = loopOf(f, tried);
            if( g.empty() ) continue;
            ++nFaces;
            const label out = own_[f] == c ? 1 : -1;
            for( size_t i = 0; i < g.size(); ++i )
            {
                const label a = g[i], b = g[(i + 1) % g.size()];
                es.push_back({{std::min(a, b), std::max(a, b)}, a < b ? out : -out});
            }
        }
        std::sort(es.begin(), es.end());
        label n = 0;
        for( size_t i = 0; i < es.size(); )
        {
            size_t j = i;
            label sum = 0;
            while( j < es.size() && es[j].first == es[i].first ) sum += es[j++].second;
            if( j - i != 2 || sum ) ++n;
            i = j;
        }
        return n;
    }
    static bool hasEdge(const Loop& g, const label u, const label v)
    {
        for( size_t i = 0; i < g.size(); ++i )
        {
            const label a = g[i], b = g[(i + 1) % g.size()];
            if( (a == u && b == v) || (a == v && b == u) ) return true;
        }
        return false;
    }
    //- the cells at a point and the group each is in: those that hang together over the faces at the point (named by the
    //- lowest cell in it). With u: the cells round the edge from v to it, over the faces that have it
    std::map<label, label> groupsAt(const label v, const bool tried, const label u = -1) const
    {
        std::map<label, label> up;
        const auto root = [&](label c) { while( up[c] != c ) c = up[c]; return c; };
        for( const label f : facesAt(v, tried) )
        {
            const Loop g = loopOf(f, tried);
            if( u < 0 ? std::find(g.begin(), g.end(), v) == g.end() : !hasEdge(g, u, v) ) continue;
            up.emplace(own_[f], own_[f]);
            if( f >= nInternal_ ) continue;
            up.emplace(nei_[f], nei_[f]);
            const label a = root(own_[f]), b = root(nei_[f]);
            if( a != b ) up[std::max(a, b)] = std::min(a, b);
        }
        for( auto& c : up ) c.second = root(c.first);
        return up;
    }
    //- the edges of the boundary at a point that are not between two boundary faces, and its rings of faces but one
    struct faults
    {
        label edges, rings;
        label all() const { return edges + rings; }
        bool worse(const faults& was) const { return edges > was.edges || all() > was.all(); }
    };
    //- parted: with a point of its own for each group of cells, there, at the points beside it and in the middle of the edges
    faults boundaryFaultsAt(const label v, const bool tried, const bool parted = false) const
    {
        // the neighbour of v along the boundary: the faces with the edge to it
        std::map<std::array<label, 4>, Loop> to;
        std::map<std::pair<label, label>, std::map<label, label>> groups;
        const auto groupOf = [&](const label p, const label f, const label u = -1)
        {
            if( !parted || !known_[p] ) return label(-1);
            auto it = groups.find({p, u});
            if( it == groups.end() ) it = groups.emplace(std::make_pair(p, u), groupsAt(p, tried, u)).first;
            const auto c = it->second.find(own_[f]);
            return c == it->second.end() ? label(-1) : c->second;
        };
        std::set<label> own;
        std::map<label, label> up;
        const auto root = [&](label f) { while( up[f] != f ) f = up[f]; return f; };
        for( const label f : facesAt(v, tried) )
        {
            if( f < nInternal_ ) continue;
            const Loop g = loopOf(f, tried);
            const auto it = std::find(g.begin(), g.end(), v);
            if( it == g.end() ) continue;
            const size_t i = it - g.begin();
            up[f] = f;
            const label mine = groupOf(v, f);
            own.insert(mine);
            for( const label u : {g[(i + 1) % g.size()], g[(i + g.size() - 1) % g.size()]} ) to[{{mine, u, groupOf(u, f), groupOf(v, f, u)}}].push_back(f);
        }
        label n = 0;
        for( const auto& e : to )
        {
            if( e.second.size() != 2 ) ++n;
            for( const label f : e.second ) up[root(f)] = root(e.second.front());
        }
        label rings = 0;
        for( const auto& f : up ) if( root(f.first) == f.first ) ++rings;
        return faults{n, std::max(label(0), rings - label(own.size()))};
    }

    struct body { point centre; scalar volume, aspect = 1; };
    body bodyOf(const label c, const bool tried) const
    {
        std::vector<std::pair<point, vector>> of;
        for( const label f : cells_[c] )
        {
            const Loop g = loopOf(f, tried);
            if( g.empty() ) continue;
            const shape s = shapeOf(g, tried);
            const vector a = s.f.area(s.p);
            of.push_back({s.f.centre(s.p), own_[f] == c ? a : vector(-a)});
        }
        return bodyIn(of);
    }
    //- (the centres of its faces and their areas, out of it. The aspect ratio as checkMesh has it: of the areas it shows in the three
    //- directions, or of all of them to its volume)
    static body bodyIn(const std::vector<std::pair<point, vector>>& of)
    {
        point guess(vector::zero);
        for( const auto& x : of ) guess += x.first;
        guess /= max(label(1), label(of.size()));
        scalar v = 0;
        point sum(vector::zero);
        vector shown(vector::zero);
        for( const auto& x : of )
        {
            const scalar p = x.second & (x.first - guess);
            v += p;
            sum += p*(0.75*x.first + 0.25*guess);
            shown += cmptMag(x.second);
        }
        body b{mag(v) > VSMALL ? point(sum/v) : guess, v/3};
        b.aspect = max(cmptMax(shown)/(cmptMin(shown) + ROOTVSMALL), cmptSum(shown)/6/::pow(max(ROOTVSMALL, b.volume), 2.0/3.0));
        return b;
    }
    //- does a cell get longer or narrower than checkMesh takes it? (1000. One past that already: by a little)
    static bool narrower(const body& was, const body& is)
    {
        return is.aspect > (was.aspect > 1000 ? 1.1*was.aspect : max(scalar(950), 1.000001*was.aspect));
    }
    static face asFace(const Loop& g)
    {
        face h(label(g.size()));
        std::copy(g.begin(), g.end(), h.begin());
        return h;
    }

    std::set<label> cellsTouched() const
    {
        std::set<label> cs;
        for( const auto& x : now_.loops )
        {
            cs.insert(own_[x.first]);
            if( x.first < nInternal_ ) cs.insert(nei_[x.first]);
        }
        for( const auto& x : now_.moved )
            for( const label f : facesAt(x.first) )
            {
                cs.insert(own_[f]);
                if( f < nInternal_ ) cs.insert(nei_[f]);
            }
        return cs;
    }

    //- are the cells and the boundary round the change as closed as they were?
    bool closed()
    {
        now_.parts = false;
        for( const label c : cellsTouched() )
        {
            label nWas, nIs;
            const label was = faultsOf(c, false, nWas), is = faultsOf(c, true, nIs);
            if( nIs < 4 && nIs < nWas ) { why_ = "a cell with fewer than four faces"; return false; }
            if( is > was ) { why_ = "a cell that is not closed"; return false; }
        }
        for( const label v : now_.points )
        {
            const faults was = boundaryFaultsAt(v, false);
            if( !boundaryFaultsAt(v, true).worse(was) ) continue;
            if( !mayPart_ || boundaryFaultsAt(v, true, true).worse(was) ) { why_ = "a boundary that is no closed surface"; return false; }
            now_.parts = true;
        }
        return true;
    }

    //- is no face round the change worse than it was? (loose 1 to 3: worse by a little, by more, far from any limit.
    //- Where nothing else helps, 4: up to the skewness aimed at, above which the mesh is made again; 5, when it is not made
    //- again any more: valid, short of the limits of the check)
    //- more: how many more of them may fail OpenFOAM's face-tet test
    bool sound(const label more, const label loose)
    {
        static const scalar volume[6] = {0.01, 0.1, 0.3, 0.5, 0.8, 0.95}, skew[6] = {1e-3, 0.05, 0.3, 0.6, 4, 4}, angle[6] = {0.01, 1, 3, 8, 90, 90},
            weight[6] = {0.99, 0.9, 0.5, 0.3, 0.3, 0.1}, farAngle[6] = {85, 85, 85, 85, 85, 89},
            // (and beside a face that is near a limit already: this little; past it: this part of what is left to 90 degrees)
            nearSkew[6] = {1e-3, 1e-3, 0.02, 0.05, 0.05, 0.05}, nearAngle[6] = {0.01, 0.01, 0.1, 0.5, 0.5, 0.5}, toUpright[6] = {0, 0, 0, 0, 0.05, 0.3};
        const scalar byVolume = volume[loose], bySkew = skew[loose], byAngle = angle[loose], byWeight = weight[loose];
        const auto most = [](const scalar was, const scalar far, const scalar farLimit, const scalar near, const scalar nearLimit)
        {
            return max(max(1.000001*was, min(farLimit, was + far)), min(nearLimit, was + near));
        };
        const scalar mostSkew = loose > 4 ? max(aim_, last_ - 0.05) : 0.99997*aim_, farSkew = loose > 4 ? max(aim_, last_ - 0.1) : loose > 3 ? mostSkew : aim_ - 0.1;
        ++nTrials_;
        blame_ = -1;
        std::map<label, std::pair<body, body>> of;
        const std::set<label> touched = cellsTouched();
        std::set<label> round;
        const auto bodies = [&](const label c) -> const std::pair<body, body>&
        {
            const auto it = of.find(c);
            return it != of.end() ? it->second : of.emplace(c, std::make_pair(bodyOf(c, false), bodyOf(c, true))).first->second;
        };
        for( const label c : touched )
        {
            const auto& b = bodies(c);
            if( b.first.volume > 0 && !(b.second.volume > 0 && mag(b.second.volume - b.first.volume) <= byVolume*b.first.volume) )
            {
                why_ = "a cell that loses its volume";
                if( flatFaces::traced() )
                {
                    std::ostringstream os;
                    os << ": " << c << ", " << b.first.volume << " to " << b.second.volume;
                    why_ += os.str();
                }
                return false;
            }
            if( b.first.volume > 0 && narrower(b.first, b.second) ) { why_ = "a cell too long and narrow"; return false; }
            for( const label f : cells_[c] ) round.insert(f);
        }
        label nWas = 0, nIs = 0;
        for( const label f : round )
        {
            const bool inner = f < nInternal_;
            const Loop g = loopOf(f, false), h = loopOf(f, true);
            if( g.empty() ) continue;
            const body none{point(vector::zero), 0};
            const auto& o = bodies(own_[f]);
            const std::pair<body, body>& n = inner ? bodies(nei_[f]) : std::make_pair(none, none);
            localRepair::Quality was, is;
            const shape before = shapeOf(g, false);
            localRepair::checkPiece(before.f, before.p, o.first.centre, n.first.centre, inner, was);
            const bool wasFlat = flat(g, false);
            if( was.bad || was.invalid ) ++nWas;
            if( h.empty() ) continue;
            const shape after = shapeOf(h, true);
            localRepair::checkPiece(after.f, after.p, o.second.centre, n.second.centre, inner, is);
            const bool isFlat = flat(h);
            if( is.bad || is.invalid ) ++nIs;
            if( isFlat && !wasFlat ) { why_ = "another squashed face"; blame_ = f; return false; }
            if( isFlat )
            {
                // (it stays for now: its numbers are rounding error, but checkMesh looks at them)
                if( (is.invalid && !was.invalid) || (is.skew > 3.8 && is.skew > 1.000001*was.skew) || (is.angle > 89.9 && is.angle > was.angle + 1e-6) )
                {
                    why_ = "a squashed face that stays, worse";
                    blame_ = f;
                    return false;
                }
                continue;
            }
            if( wasFlat )
            {
                // (what was measured on a squashed face says nothing: what has become of it has to be within the limits)
                was.skew = was.angle = 0;
                was.weight = 0.05;
            }
            if( (is.invalid && (!was.invalid || wasFlat)) || is.skew > max(min(scalar(2.5), farSkew), most(was.skew, wasFlat ? 4 : bySkew, farSkew, nearSkew[loose], mostSkew))
             || is.angle > max(scalar(70), max(was.angle + max(scalar(1e-3), toUpright[loose]*(90 - was.angle)), most(was.angle, wasFlat ? 90 : byAngle, farAngle[loose], nearAngle[loose], 89)))
             || is.weight < min(scalar(0.05), byWeight*was.weight) )
            {
                why_ = "a face beside it worse";
                blame_ = f;
                if( flatFaces::traced() )
                {
                    std::ostringstream os;
                    os << ": " << f << (inner ? ", inner, " : ", boundary, ") << g.size() << " to " << h.size() << " points, skewness " << was.skew << " to "
                       << is.skew << ", angle " << was.angle << " to " << is.angle << ", weight " << was.weight << " to " << is.weight
                       << (is.invalid && !was.invalid ? ", turned over" : "");
                    why_ += os.str();
                }
                return false;
            }
        }
        label apartWas = 0, apartIs = 0;
        for( const auto& x : now_.loops )
        {
            const Loop was = loopOf(x.first, false);
            for( label side = 0; side < (x.first < nInternal_ ? 2 : 1); ++side )
                for( const label k : cells_[side ? nei_[x.first] : own_[x.first]] )
                {
                    if( k == x.first ) continue;
                    if( apart(was, loopOf(k, false)) ) ++apartWas;
                    const label a = apart(x.second, loopOf(k));
                    if( a > 1 ) { why_ = "two faces of a cell on the same points"; return false; }
                    apartIs += a;
                }
        }
        if( apartIs > apartWas && loose < 2 ) { why_ = "two faces that meet twice"; return false; }
        if( nIs > nWas + more ) { why_ = "more faces that fail the face-tet test"; return false; }
        return true;
    }

    //- v made one with u
    bool join(const label u, const label v)
    {
        if( !known_[u] || !known_[v] ) { why_ = "points out of reach"; return false; }
        const Loop of(facesAt(v));
        for( const label f : of )
        {
            const Loop was = loopOf(f);
            Loop g(was);
            const auto it = std::find(g.begin(), g.end(), v);
            if( it == g.end() ) continue;
            *it = u;
            if( !tidy(g) ) { why_ = "a face that runs through a point twice"; return false; }
            if( g.size() < was.size() ) now_.points.insert(was.begin(), was.end());
            now_.loops[f].swap(g);
            addFaceAt(u, f);
        }
        now_.points.insert(u);
        now_.points.insert(v);
        return later_ || closed();
    }

    //- the turn at the i-th point of face f closed: the nearer of the points beside it goes into the edge to the farther one
    bool zip(const label f, const size_t i)
    {
        Loop g = loopOf(f);
        const size_t n = g.size();
        const label y = g[i], x = g[(i + n - 1) % n], z = g[(i + 1) % n];
        const bool forth = magSqr(pts_[z] - pts_[y]) <= magSqr(pts_[x] - pts_[y]);
        const label near = forth ? z : x, far = forth ? x : z;
        if( !known_[y] || !known_[near] ) { why_ = "points out of reach"; return false; }
        const Loop of(facesAt(y));
        for( const label k : of )
        {
            if( k == f ) continue;
            const Loop was = loopOf(k);
            Loop h(was);
            const size_t m = h.size();
            for( size_t j = 0; j < m; ++j )
            {
                const label a = h[j], b = h[(j + 1) % m];
                if( !((a == y && b == far) || (a == far && b == y)) ) continue;
                h.insert(h.begin() + j + 1, near);
                if( !tidy(h) ) { why_ = "a face that runs through a point twice"; return false; }
                if( h.size() <= m ) now_.points.insert(was.begin(), was.end());
                now_.loops[k].swap(h);
                addFaceAt(near, k);
                break;
            }
        }
        now_.points.insert(g.begin(), g.end());
        g.erase(g.begin() + i);
        if( !tidy(g) ) { why_ = "a face that runs through a point twice"; return false; }
        now_.loops[f].swap(g);
        return later_ || closed();
    }

    //- the shortest edge at u or v that is no part of the same crowd
    scalar sizeAt(const label u, const label v, const scalar d) const
    {
        scalar s = GREAT;
        for( const label p : {u, v} )
            for( const label f : facesAt(p) )
            {
                const Loop g = loopOf(f);
                const auto it = std::find(g.begin(), g.end(), p);
                if( it == g.end() ) continue;
                const size_t i = it - g.begin(), n = g.size();
                for( const label q : {g[(i + 1) % n], g[(i + n - 1) % n]} )
                {
                    const scalar l = mag(pts_[q] - pts_[p]);
                    if( l > 10*d ) s = min(s, l);
                }
            }
        return s;
    }

    //- two points nearer to each other than share of the edges there made one
    bool joinPair(const label u, const label v, const scalar share)
    {
        const scalar d = mag(pts_[u] - pts_[v]), size = sizeAt(u, v, d);
        if( size == GREAT || d > share*size ) { why_ = "no edge without length"; return false; }
        tried_.insert({std::min(u, v), std::max(u, v)});
        // (the one on more patches stays; on others altogether: only where they are in one place)
        const std::set<label> a = patchesAt(u), b = patchesAt(v);
        const bool in = std::includes(a.begin(), a.end(), b.begin(), b.end()), over = std::includes(b.begin(), b.end(), a.begin(), a.end());
        if( !in && !over && d > 1e-6*size ) { why_ = "points of two patches"; return false; }
        const change kept = now_;
        if( in || (!over && a.size() >= b.size()) ? join(u, v) : join(v, u) )
        {
            // (what could not be joined before may give way now: the middle of a strip without width after its ends)
            tried_.clear();
            return true;
        }
        now_ = kept;
        return false;
    }

    //- two points of face f nearer to each other than share of the edges there made one, the nearest first
    bool joinNearest(const label f, const scalar share)
    {
        if( share <= 0 ) return false;
        const Loop g = loopOf(f);
        struct pair { scalar d; label u, v; };
        std::vector<pair> pairs;
        for( size_t i = 0; i < g.size(); ++i )
            for( size_t j = i + 1; j < g.size(); ++j )
            {
                const label u = std::min(g[i], g[j]), v = std::max(g[i], g[j]);
                if( !tried_.count({u, v}) ) pairs.push_back(pair{mag(pts_[u] - pts_[v]), u, v});
            }
        std::sort(pairs.begin(), pairs.end(), [](const pair& a, const pair& b)
            { return a.d != b.d ? a.d < b.d : a.u != b.u ? a.u < b.u : a.v < b.v; });
        for( const pair& p : pairs ) if( joinPair(p.u, p.v, share) ) return true;
        return false;
    }

    //- A column of layer cells next to an end of the layers, of a height that is next to nothing, along the shortest edge of face f:
    //- all its points made one. (Two of them alone: the cells stacked there are as thin as those points are near to each other, and
    //- would lean by up to a right angle against each other)
    bool joinColumn(const label f)
    {
        const Loop g = loopOf(f);
        const size_t n = g.size();
        if( n < 3 ) return false;
        const auto length = [&](const size_t i) { return magSqr(pts_[g[(i + 1) % n]] - pts_[g[i]]); };
        size_t at = 0;
        for( size_t i = 1; i < n; ++i ) if( length(i) < length(at) ) at = i;
        Loop column = {g[at], g[(at + 1) % n]};
        scalar height = Foam::sqrt(length(at)), side = GREAT;
        for( label end = 0; end < 2; ++end, std::reverse(column.begin(), column.end()) )
            for( ;; )
            {
                // on over the shortest edge there, if it is far shorter than the others
                const label p = column.back();
                scalar least = GREAT, across = GREAT;
                label next = -1;
                for( const label k : facesAt(p) )
                {
                    const Loop h = loopOf(k);
                    const auto it = std::find(h.begin(), h.end(), p);
                    if( it == h.end() ) continue;
                    const size_t i = it - h.begin(), m = h.size();
                    for( const label q : {h[(i + 1) % m], h[(i + m - 1) % m]} )
                    {
                        if( q == next || std::find(column.begin(), column.end(), q) != column.end() ) continue;
                        const scalar l = mag(pts_[q] - pts_[p]);
                        if( l < least ) { across = least; least = l; next = q; }
                        else across = min(across, l);
                    }
                }
                if( next < 0 || least > 0.01*across || !known_[next] ) { side = min(side, least); break; }
                side = min(side, across);
                height += least;
                column.push_back(next);
                if( height > 1e-3*side || column.size() > 200 ) { why_ = "a column with a height"; return false; }
            }
        if( column.size() < 3 || height > 1e-3*side ) { why_ = "no column without height"; return false; }
        // (the one on the most patches stays, the point on the wall)
        size_t stays = 0;
        for( size_t i = 1; i < column.size(); ++i ) if( patchesAt(column[i]).size() > patchesAt(column[stays]).size() ) stays = i;
        const label u = column[stays];
        const std::set<label> a = patchesAt(u);
        for( size_t k = 1; k < column.size(); ++k )
            for( const label i : {label(stays) - label(k), label(stays) + label(k)} )
            {
                if( i < 0 || i >= label(column.size()) ) continue;
                const std::set<label> b = patchesAt(column[i]);
                if( !std::includes(a.begin(), a.end(), b.begin(), b.end()) ) { why_ = "points of two patches"; return false; }
                if( !join(u, column[i]) ) return false;
            }
        return true;
    }

    //- face f away, or no longer squashed; its points nearer to each other than share of the edges there are made one
    bool fold(const label f, const scalar share)
    {
        for( label step = 0; step < 200; ++step )
        {
            const Loop g = loopOf(f);
            if( g.empty() ) return true;
            // (two halves of an outline can hold each other's area back: one point less, and it is above the limit, but no better.
            // So on from there, if it goes)
            const bool still = flat(g);
            if( !still && (!step || halfway_ || !flat(g, true, 100*limit())) ) return true;
            if( joinNearest(f, share) ) continue;
            const size_t n = g.size();
            bool done = false;
            // the turns of its outline, the narrowest first
            struct turn { scalar h; size_t i; };
            std::vector<turn> turns;
            for( size_t i = 0; i < n; ++i )
            {
                const vector a = pts_[g[(i + n - 1) % n]] - pts_[g[i]], b = pts_[g[(i + 1) % n]] - pts_[g[i]];
                if( (a & b) < 0 ) continue;
                const scalar l = Foam::sqrt(max(magSqr(a), magSqr(b)));
                turns.push_back(turn{l > 0 ? mag(a ^ b)/sqr(l) : 0, i});
            }
            std::stable_sort(turns.begin(), turns.end(), [](const turn& a, const turn& b) { return a.h < b.h; });
            for( const turn& t : turns )
            {
                if( t.h > 1e-4 ) { why_ = "an outline that is no line"; break; }
                const change kept = now_;
                if( zip(f, t.i) ) { done = true; tried_.clear(); break; }
                now_ = kept;
            }
            if( !done ) return !still;
        }
        why_ = "no end";
        return false;
    }

    //- Squashed face f made part of a face beside it with the same cell or cells: a slit without width in the outline of that.
    //- (Nothing moves and no points are made one, for where they cannot be: a face that would run through a point twice)
    bool absorb(const label f, const label more)
    {
        const Loop g = loopOf(f, false);
        const size_t n = g.size();
        for( const bool samePatch : {true, false} )
            for( const label k : cells_[own_[f]] )
            {
                if( k == f || (f < nInternal_ ? !samePatch || k >= nInternal_ || own_[k] != own_[f] || nei_[k] != nei_[f]
                    : k < nInternal_ || (patchOf(k) == patchOf(f)) != samePatch) ) continue;
                const Loop h = loopOf(k, false);
                if( h.empty() ) continue;
                // their common edges, one after the other: from the end of those round face f, and on round the other
                std::vector<char> common(n);
                for( size_t i = 0; i < n; ++i ) common[i] = hasEdge(h, g[i], g[(i + 1) % n]);
                size_t starts = 0, first = 0, m = 0;
                for( size_t i = 0; i < n; ++i )
                {
                    m += common[i];
                    if( common[i] && !common[(i + n - 1) % n] ) { ++starts; first = i; }
                }
                if( starts != 1 ) continue;
                Loop both;
                for( size_t i = m; i < n; ++i ) both.push_back(g[(first + i) % n]);
                const size_t at = std::find(h.begin(), h.end(), g[first]) - h.begin();
                for( size_t i = 0; i + m < h.size(); ++i ) both.push_back(h[(at + i) % h.size()]);
                if( !tidy(both) || both.empty() ) { why_ = "a face that runs through a point twice"; continue; }
                now_ = change();
                now_.points.insert(g.begin(), g.end());
                now_.points.insert(h.begin(), h.end());
                for( const label v : both ) addFaceAt(v, k);
                now_.loops[f].clear();
                now_.loops[k].swap(both);
                if( closed() && sound(more, 3) ) return true;
            }
        return false;
    }

    //- The ways point v can go that leave the walls as they are, off the line of squashed face f. Inside the mesh: to where there
    //- is room. On a wall: along it, where it is flat or nearly. Between two patches: along the line there, where it is straight
    std::vector<vector> waysOf(const label v, const label f, const vector& along) const
    {
        const point& x = pts_[v];
        std::vector<vector> ways, normals;
        const auto add = [&](vector d, const bool across)
        {
            const scalar whole = mag(d);
            if( across ) d -= (d & along)*along;
            for( const vector& n : normals ) d -= (d & n)*n;
            const scalar l = mag(d);
            if( !(l > 1e-3*whole) ) return;
            d /= l;
            if( mag(d - (d & along)*along) < 0.3 ) return;
            for( const vector& n : normals ) if( mag(d & n) > 0.25 ) return;
            ways.push_back(l*d);                                // (as long as there is room)
        };
        Loop inner, walls;
        std::map<label, Loop> beside;                           // (the boundary faces at the edges there)
        std::set<label> patches;
        for( const label k : facesAt(v, false) )
        {
            const Loop h = loopOf(k, false);
            const auto it = std::find(h.begin(), h.end(), v);
            if( it == h.end() ) continue;
            if( k < nInternal_ ) { if( k != f ) inner.push_back(k); continue; }
            const size_t i = it - h.begin(), m = h.size();
            for( const label u : {h[(i + 1) % m], h[(i + m - 1) % m]} ) beside[u].push_back(k);
            if( k == f ) continue;
            patches.insert(patchOf(k));
            if( flat(h, false) ) continue;
            walls.push_back(k);
            const shape s = shapeOf(h, false);
            const vector n = s.f.area(s.p);
            normals.push_back(n/mag(n));
        }
        const auto centreOf = [&](const label k) { const shape s = shapeOf(loopOf(k, false), false); return s.f.centre(s.p); };
        if( beside.empty() )
        {
            for( const label k : inner ) add(centreOf(k) - x, true);
            return ways;
        }
        // (the area it gets must be of its own patch)
        if( f >= nInternal_ && !patches.count(patchOf(f)) ) return ways;
        if( patches.size() < 2 )
        {
            for( const label k : walls ) add(centreOf(k) - x, true);
            for( const auto& e : beside ) add(pts_[e.first] - x, true);
            return ways;
        }
        std::vector<vector> line;
        for( const auto& e : beside )
        {
            if( e.second.size() != 2 ) return ways;
            const vector d = pts_[e.first] - x;
            if( patchOf(e.second[0]) != patchOf(e.second[1]) && mag(d) > VSMALL ) line.push_back(d/mag(d));
        }
        if( line.size() == 2 && (line[0] & line[1]) < -0.97 ) for( const vector& d : line ) add(d, false);
        return ways;
    }

    //- Is x a place for point v that leaves the wall as it is: in or on the outline of a boundary face there that is not squashed,
    //- and off the plane of none of them by more than a thousandth of its size? (True for a point inside the mesh)
    bool onWall(const label v, const point& x) const
    {
        bool any = false, within = false;
        for( const label k : facesAt(v, false) )
        {
            if( k < nInternal_ ) continue;
            const Loop h = loopOf(k, false);
            if( std::find(h.begin(), h.end(), v) == h.end() ) continue;
            any = true;
            if( flat(h, false) ) continue;
            const shape s = shapeOf(h, false);
            const vector S = s.f.area(s.p), n = S/mag(S), e = mag(n.x()) < 0.7 ? vector(1, 0, 0) : vector(0, 1, 0), p = (n ^ e)/mag(n ^ e), q = n ^ p;
            const point middle = s.f.centre(s.p);
            scalar warp = 0, size = 0;
            for( const point& y : s.p ) { warp = max(warp, mag((y - middle) & n)); size = max(size, mag(y - middle)); }
            if( mag((x - pts_[v]) & n) > 1.01*warp + 1e-3*size ) return false;
            bool in = false;
            for( label i = 0; i < s.p.size(); ++i )
            {
                const vector a = s.p[i] - x, b = s.p[(i + 1) % s.p.size()] - x, ab = b - a;
                const scalar ax = a & p, ay = a & q, bx = b & p, by = b & q, t = magSqr(ab) > 0 ? min(scalar(1), max(scalar(0), -(a & ab)/magSqr(ab))) : 0;
                if( mag(a + t*ab) < 1e-4*Foam::sqrt(magSqr(a) + magSqr(b)) ) within = true;
                if( (ay > 0) != (by > 0) && ax - (bx - ax)*ay/(by - ay) > 0 ) in = !in;
            }
            within = within || in;
        }
        return within || !any;
    }

    //- Some squashed faces cannot go. A cell of four faces needs each of them. Or a cell lies on both sides of a line and touches itself
    //- there, with other cells between, and only the face on that line keeps its two sides apart. Such a face gets an area: one of its
    //- points moves off the line, by a part of its length
    bool widen(const label f, const label more, const label loose)
    {
        const Loop g = loopOf(f, false);
        label a = g[0], b = g[1];
        for( const label u : g ) for( const label v : g ) if( magSqr(pts_[u] - pts_[v]) > magSqr(pts_[a] - pts_[b]) ) a = u, b = v;
        const scalar length = mag(pts_[b] - pts_[a]);
        if( !(length > 0) ) { why_ = "a face without length"; return false; }
        const vector along = (pts_[b] - pts_[a])/length;
        std::vector<std::pair<scalar, label>> order;            // (the point nearest to the middle first)
        for( const label v : g ) if( known_[v] ) order.push_back(std::make_pair(mag(((pts_[v] - pts_[a]) & along)/length - 0.5), v));
        std::sort(order.begin(), order.end());
        std::vector<std::pair<label, vector>> moves;
        for( const auto& o : order ) for( const vector& way : waysOf(o.second, f, along) ) moves.push_back(std::make_pair(o.second, way));
        why_ = "no point that can move";
        for( const scalar part : {0.1, 0.05, 0.2, 0.02, 0.005, 0.002} )
            for( const auto& m : moves )
            {
                now_ = change();
                now_.moved[m.first] = pts_[m.first] + min(part*length/mag(m.second), scalar(0.5))*m.second;
                // (at a corner of the wall narrower than a right angle a way along it leads off it)
                if( !onWall(m.first, now_.moved[m.first]) ) { why_ = "a point that would leave the wall"; continue; }
                if( !flat(g) && sound(more, loose) ) return true;
            }
        return false;
    }

    //- A face that a change turns over is the wall of a cell so flat that its centre is at a hair from it: a point of that cell
    //- inside the mesh moved off the face by a little, so that the centre comes back. (The centre of a squashed face can be
    //- anywhere, and draws that of its cell along: a cell can be sound by that alone.) Where nothing else helps: moved any way
    bool nudge(const label f, const label more, const label loose)
    {
        for( label side = 0; side < (f < nInternal_ ? 2 : 1); ++side )
        {
            const label c = side ? nei_[f] : own_[f];
            const auto height = [&](const bool tried)
            {
                const shape s = shapeOf(loopOf(f, tried), tried);
                const vector a = s.f.area(s.p)*(side ? -1 : 1);
                return (a & (s.f.centre(s.p) - bodyOf(c, tried).centre))/(mag(a) + VSMALL);
            };
            const scalar now = height(true), size = Foam::cbrt(mag(bodyOf(c, true).volume));
            if( now > 0 ) continue;
            scalar longest = 0;
            for( const label k : cells_[c] )
            {
                const Loop h = loopOf(k);
                for( size_t i = 0; i < h.size(); ++i ) longest = max(longest, mag(at(h[i], true) - at(h[(i + 1) % h.size()], true)));
            }
            // (by more than any one point can bring back: a cell round a corner, that was sound by the squashed face alone)
            const bool far = now < -0.2*size && size > 0.25*longest, together = together_ && loose > 3;
            if( far && !together ) return false;
            const scalar enough = 0.5*height(false);
            const shape s = shapeOf(loopOf(f), true);
            const vector off = s.f.area(s.p)*((side ? 1 : -1)*size/(mag(s.f.area(s.p)) + VSMALL));
            std::set<label> of;
            for( const label k : cells_[c] ) for( const label v : loopOf(k) ) if( known_[v] && !now_.moved.count(v) ) of.insert(v);
            std::vector<label> inside;
            for( const label v : of ) if( facesAt(v).size() && facesAt(v).back() < nInternal_ ) inside.push_back(v);
            const change kept = now_;
            change found;
            bool any = false;
            scalar most = 0;
            if( far ) return nudgeAll(inside, height, size, more, loose);
            std::vector<vector> ways(1, off);
            std::vector<scalar> parts = {0.003, 0.01, 0.03, 0.06};
            const bool anyWay = loose > 3 && nTrials_ < mostTrials/2 && nAnyWay_ < mostAnyWay;
            if( anyWay )
            {
                parts = {0.01, 0.03, 0.06, 0.1, 0.15};
                for( const label x : {-1, 0, 1} ) for( const label y : {-1, 0, 1} ) for( const label z : {-1, 0, 1} )
                    if( x || y || z ) ways.push_back(vector(x, y, z)*(size/Foam::sqrt(scalar(x*x + y*y + z*z))));
            }
            for( const scalar part : parts ) for( const vector& way : ways )
                for( const label v : inside )
                {
                    if( anyWay && ++nAnyWay_ > mostAnyWay ) { now_ = any ? found : kept; return any; }
                    now_ = kept;
                    now_.moved[v] = at(v, true) + part*way;
                    if( !sound(more, loose) ) continue;
                    const scalar h = height(true);
                    if( h >= enough ) return true;
                    if( !any || (anyWay && h > most) ) { found = now_; most = h; }
                    any = true;
                }
            now_ = any ? found : kept;
            return any || (together && nudgeAll(inside, height, size, more, loose));
        }
        return false;
    }
    //- What no one point can do, all of them together: each goes by as little as brings the centre back, the steepest way there.
    //- (A strip of the layers round a bend, 0.02 thick and 0.1 long: one of its three points inside had to go by half its size.)
    template<class Height>
    bool nudgeAll(const std::vector<label>& inside, const Height& height, const scalar size, const label more, const label loose)
    {
        // (a cell without volume has no centre to bring back)
        const scalar e = 1e-3*size;
        if( !(e > ROOTVSMALL) ) return false;
        const change kept = now_;
        for( const scalar part : {0.05, 0.02, 0.01} )
        {
            for( label step = 0; step < 6; ++step )
            {
                const scalar h = height(true);
                std::vector<vector> up(inside.size(), vector::zero);
                scalar sum = 0;
                for( size_t i = 0; i < inside.size(); ++i )
                {
                    const point x = at(inside[i], true);
                    for( direction d = 0; d < 3; ++d )
                    {
                        point& y = now_.moved[inside[i]];
                        y = x; y[d] += e;
                        const scalar forth = height(true);
                        y = x; y[d] -= e;
                        // (a height is at most some lengths of the cell; more than that is no height)
                        up[i][d] = max(scalar(-1e6), min(scalar(1e6), (forth - height(true))/(2*e)));
                        y = x;
                    }
                    sum += magSqr(up[i]);
                }
                if( !(sum > 1e-12) || !(mag(part*size - h) < 1e6*size) ) break;
                for( size_t i = 0; i < inside.size(); ++i ) now_.moved[inside[i]] += ((part*size - h)/sum)*up[i];
            }
            if( height(true) > 0 && sound(more, loose) ) return true;
            now_ = kept;
        }
        return false;
    }

    //- sound, with the same done to what a trial makes worse beside it: a face that is squashed now, or has two points in
    //- one place itself?
    bool settled(const scalar share, const label more, const label loose)
    {
        for( label k = 0; k < 10; ++k )
        {
            if( sound(more, loose) ) return true;
            if( blame_ < 0 ) return false;
            const std::string why(why_);
            const label f = blame_;
            if( flat(loopOf(f)) ) { if( fold(f, share) ) continue; }
            else if( joinNearest(f, share) ) continue;
            else if( loose > 1 && nudge(f, more, loose) ) return true;
            why_ = why;
            return false;
        }
        return false;
    }

    //- A way to get rid of a squashed face, worked out once: whether what is beside it is sound is another question, asked with
    //- one limit after the other
    struct way
    {
        scalar share;
        bool part, halfway, later, column;
        bool known = false, there = false;
        change done = change();
        std::set<std::pair<label, label>> tried = {};
        std::string why = "";
    };
    std::vector<way> waysFor(const bool atEnd) const
    {
        std::vector<way> w;
        for( const bool part : {false, true} )
        {
            // (halfway: a face that is no longer squashed, by however little, stays. Later: two squashed faces on the same line, one on
            // each side of an edge where walls touch, can only go together, and the boundary is open until the last of their points
            // is in its place)
            for( const label k : {0, 1, 2, 3} )
                for( const scalar share : {scalar(1e-3), scalar(1e-6), scalar(0), scalar(1e-2)} )
                    if( share < 5e-3 || atEnd || part ) w.push_back(way{share, part, k % 2 > 0, k > 1, false});
            w.push_back(way{1e-3, part, false, false, true});
        }
        return w;
    }
    //- this way with these limits? (more, loose: see sound)
    bool take(way& w, const label f, const label more, const label loose)
    {
        mayPart_ = w.part;
        halfway_ = w.halfway;
        later_ = w.later;
        if( !w.known )
        {
            now_ = change();
            tried_.clear();
            why_.clear();
            w.known = true;
            w.there = (!w.column || joinColumn(f)) && fold(f, w.share) && (!later_ || closed());
            w.done = now_;
            w.tried = tried_;
            w.why = why_;
        }
        bool good = false;
        why_ = w.why;
        if( w.there )
        {
            now_ = w.done;
            tried_ = w.tried;
            good = settled(w.share, more, loose) && (!later_ || closed());
        }
        mayPart_ = halfway_ = later_ = false;
        return good;
    }
    //- squashed face f gone, with the least harm that will do? (last 1, 2: whatever is within the limits, whatever is valid)
    bool remove(const label f, const label last)
    {
        std::vector<way> ways = waysFor(last > 0);
        nAnyWay_ = 0;
        // (without one more face that fails the face-tet test, if there is a way; last of all with points made two)
        for( const bool part : {false, true} )
            for( const label more : {0, 1000} )
                for( label loose = last ? 3 + last : 0; loose < (last ? 4 + last : 4); ++loose )
                {
                    std::vector<const way*> done;
                    for( way& w : ways )
                    {
                        if( w.part != part ) continue;
                        if( take(w, f, more, loose) ) return true;
                        // (the same change found in another way: once is enough)
                        if( !w.there ) continue;
                        for( const way* d : done ) if( d->share == w.share && d->later == w.later && d->done.loops == w.done.loops ) { w.there = false; break; }
                        if( w.there ) done.push_back(&w);
                    }
                }
        for( label k = 0; k < 4 && !last; ++k )
        {
            mayPart_ = k > 1;
            const bool good = absorb(f, k % 2 ? 1000 : 0);
            mayPart_ = false;
            if( good ) return true;
        }
        // (at all? Then with the least harm)
        if( !mayMove_ || !widen(f, 1000, 3 + last) ) return false;
        for( const label more : {0, 1000} )
            for( label loose = last ? 3 + last : 0; loose < 4 + last; ++loose ) if( widen(f, more, loose) ) return true;
        return false;
    }

    //- is there an edge between the two?
    bool has(const label u, const label v) const
    {
        for( const label f : facesAt(u, false) )
        {
            const Loop g = loopOf(f, false);
            const auto it = std::find(g.begin(), g.end(), u);
            if( it == g.end() ) continue;
            const size_t i = it - g.begin(), n = g.size();
            if( g[(i + 1) % n] == v || g[(i + n - 1) % n] == v ) return true;
        }
        return false;
    }

    //- an edge without length out of the mesh, its ends made one, if that makes nothing worse
    bool weld(const label u, const label v)
    {
        why_.clear();
        if( !has(u, v) ) return false;
        for( const label loose : {0, 1} )
        {
            now_ = change();
            tried_.clear();
            if( joinPair(u, v, noLength) && settled(noLength, 0, loose) ) return true;
        }
        return false;
    }

    void touch(const label f)
    {
        touched_.insert(f);
        changed_[own_[f]] = step_;
        if( f < nInternal_ ) changed_[nei_[f]] = step_;
    }

    //- was it refused before, and is everything within three cells of these points as it was then?
    bool nothingNew(const std::array<label, 3>& what, const Loop& points) const
    {
        const auto it = refused_.find(what);
        if( it == refused_.end() ) return false;
        std::set<label> cs;
        const auto both = [&](const label f, std::set<label>& to) { to.insert(own_[f]); if( f < nInternal_ ) to.insert(nei_[f]); };
        for( const label v : points ) for( const label f : facesAt(v, false) ) both(f, cs);
        for( label ring = 0; ; ++ring )
        {
            for( const label c : cs )
            {
                const auto x = changed_.find(c);
                if( x != changed_.end() && x->second > it->second ) return false;
            }
            if( ring == 2 ) return true;
            std::set<label> more(cs);
            for( const label c : cs ) for( const label f : cells_[c] ) both(f, more);
            cs.swap(more);
        }
    }

    void keep()
    {
        ++step_;
        const bool parts = now_.parts;
        std::set<label> points;
        std::map<label, std::map<label, label>> was;        // the boundary faces at each edge of these
        if( parts )
        {
            for( const auto& x : now_.loops ) for( const label v : loopOf(x.first, false) ) points.insert(v);
            for( const label v : Loop(points.begin(), points.end()) ) for( const auto& e : boundaryEdgesAt(v) ) points.insert(e.first);
            for( const label v : points ) was[v] = boundaryEdgesAt(v);
        }
        for( const auto& x : now_.loops )
        {
            touch(x.first);
            if( x.second.empty() ) gone_.insert(x.first);
            else faces_[x.first] = asFace(x.second);
        }
        for( auto& x : now_.at ) at_[x.first].swap(x.second);
        for( const auto& x : now_.moved )
        {
            mod_.pointsAccess()[x.first] = x.second;
            for( const label f : facesAt(x.first) ) touch(f);
            ++nMoved_;
        }
        now_ = change();
        std::map<label, label> from;                        // the points made here: the one each is a second of
        for( const label v : points ) from[v] = v;
        for( const label v : points ) part(v, from);
        const std::map<label, label> of(from);
        for( const auto& v : of )
            for( const auto& e : boundaryEdgesAt(v.first) )
            {
                const auto u = of.find(e.first);
                if( e.second > 2 && e.second > was[v.second][u == of.end() ? e.first : u->second] ) partEdge(v.first, e.first);
            }
    }

    //- the points beside v along the boundary: how many of its faces have the edge between
    std::map<label, label> boundaryEdgesAt(const label v) const
    {
        std::map<label, label> beside;
        for( const label f : facesAt(v, false) )
        {
            const Loop g = loopOf(f, false);
            const auto it = std::find(g.begin(), g.end(), v);
            if( f < nInternal_ || it == g.end() ) continue;
            const size_t i = it - g.begin(), n = g.size();
            ++beside[g[(i + 1) % n]];
            ++beside[g[(i + n - 1) % n]];
        }
        return beside;
    }

    //- a new point at x, known, in the subsets of points that have all of these
    label newPoint(const point& x, const Loop& of)
    {
        pointFieldPMG& pts = mod_.pointsAccess();
        const label w = pts.size();
        pts.append(x);
        for( auto& kv : mod_.pointSubsetsAccess() )
            if( std::all_of(of.begin(), of.end(), [&](const label v) { return kv.second.contains(v); }) ) kv.second.addElement(w);
        known_.resize(w + 1, 0);
        known_[w] = 1;
        return w;
    }

    //- a point of its own for each group of cells at v, if the boundary goes through v more than once without
    void part(const label v, std::map<label, label>& from)
    {
        if( !known_[v] || boundaryFaultsAt(v, false).all() <= boundaryFaultsAt(v, false, true).all() ) return;
        const std::map<label, label> groups = groupsAt(v, false);
        std::map<label, label> pointOf;
        for( const auto& c : groups ) pointOf.emplace(c.second, v);
        if( pointOf.size() < 2 ) return;
        const point x = pts_[v];
        for( auto it = std::next(pointOf.begin()); it != pointOf.end(); ++it )
        {
            it->second = newPoint(x, Loop{v});
            from[it->second] = v;
        }
        const Loop of(facesAt(v, false));
        for( const auto& p : pointOf ) at_[p.second].clear();
        for( const label f : of )
        {
            // (one that has lost the point stays in the list of its faces)
            if( gone_.count(f) || std::find(faces_[f].begin(), faces_[f].end(), v) == faces_[f].end() ) continue;
            const label w = pointOf.at(groups.at(own_[f]));
            forAll(faces_[f], i) if( faces_[f][i] == v ) faces_[f][i] = w;
            at_[w].push_back(f);
            touch(f);
        }
        ++nParted_;
    }
    //- The same for an edge that more than two faces of the boundary share, where the cells at both its ends hang together: a
    //- point in the middle of it for each group of cells round it but one
    void partEdge(const label v, const label u)
    {
        if( !known_[u] || !known_[v] ) return;
        const std::map<label, label> groups = groupsAt(v, false, u);
        std::set<label> names;
        for( const auto& c : groups ) names.insert(c.second);
        if( names.size() < 2 ) return;
        const Loop of(facesAt(v, false));
        for( auto it = std::next(names.begin()); it != names.end(); ++it )
        {
            const label w = newPoint(0.5*(pts_[u] + pts_[v]), Loop{u, v});
            for( const label f : of )
            {
                Loop g = loopOf(f, false);
                if( !hasEdge(g, u, v) || groups.at(own_[f]) != *it ) continue;
                size_t i = 0;
                while( !((g[i] == u && g[(i + 1) % g.size()] == v) || (g[i] == v && g[(i + 1) % g.size()] == u)) ) ++i;
                g.insert(g.begin() + i + 1, w);
                faces_[f] = asFace(g);
                at_[w].push_back(f);
                touch(f);
            }
        }
        ++nParted_;
    }
    label nParted_ = 0, nMoved_ = 0;
    label nAnyWay_ = 0;                         // (tries of nudge in any direction, for the face at hand)
    bool together_ = false;                     // may nudge move all points inside a cell at once?
    static constexpr label mostAnyWay = 500;

    struct edgeAt { scalar l2; label u, v; };

    //- is face f squashed, and is one of its edges without length?
    void examine(const label f, const face& g, std::vector<label>& flats, std::vector<edgeAt>& edges) const
    {
        if( g.size() < 3 ) return;
        const bool squashed = flatFaces::squashed(pts_, g, limit());
        if( squashed ) flats.push_back(f);
        // (one alone, or several shorter by far than the edges across any layer)
        scalar least = GREAT, next = GREAT, most = 0;
        const auto length = [&](const label i) { return magSqr(pts_[g[(i + 1) % g.size()]] - pts_[g[i]]); };
        forAll(g, i)
        {
            const scalar l = length(i);
            most = max(most, l);
            if( l < least ) { next = least; least = l; }
            else if( l < next ) next = l;
        }
        if( least > sqr(noLength)*next && least > sqr(scalar(1e-7))*most ) return;
        // (the side of a cell in a layer that is thinner still)
        scalar l2; vector a;
        if( !squashed && least > sqr(noLength)*next ) { flatFaces::measure(pts_, g, l2, a); if( flatFaces::strip(pts_, g, l2, a) ) return; }
        forAll(g, i)
        {
            const scalar l = length(i);
            if( l > sqr(scalar(1e-7))*most && (l > least || least > sqr(noLength)*next) ) continue;
            const label u = g[i], v = g[(i + 1) % g.size()];
            edges.push_back(edgeAt{l, std::min(u, v), std::max(u, v)});
        }
    }
    static void inOrder(std::vector<label>& flats, std::vector<edgeAt>& edges)
    {
        std::sort(flats.begin(), flats.end());
        flats.erase(std::unique(flats.begin(), flats.end()), flats.end());
        std::sort(edges.begin(), edges.end(), [](const edgeAt& a, const edgeAt& b)
            { return a.l2 != b.l2 ? a.l2 < b.l2 : a.u != b.u ? a.u < b.u : a.v < b.v; });
        edges.erase(std::unique(edges.begin(), edges.end(), [](const edgeAt& a, const edgeAt& b) { return a.u == b.u && a.v == b.v; }), edges.end());
    }

public:

    flatFaceFolder(polyMeshGen& mesh, const scalar aim)
    :
        mesh_(mesh), mod_(mesh), faces_(mod_.facesAccess()), cells_(mesh.cells()), pts_(mesh.points()),
        own_(mesh.owner()), nei_(mesh.neighbour()), nInternal_(mesh.nInternalFaces()),
        aim_(min(scalar(3.5), min(aim, cutCellMesher::acceptedSkewness()))), last_(min(scalar(3.8), cutCellMesher::acceptedSkewness()))
    {
        forAll(mesh.boundaries(), p) patchStart_.push_back(mesh.boundaries()[p].patchStart());
    }

    //- how much worse the worst of the faces of both its cells gets if face k is divided into triangles round its centre: the skewness
    //- then, or GREAT past the limits
    scalar harmOfDividing(const label k) const
    {
        const Loop g = loopOf(k, false);
        point x(vector::zero);
        for( const label v : g ) x += pts_[v]/scalar(g.size());
        const auto facesOf = [&](const label c)
        {
            std::vector<std::pair<label, shape>> of;
            for( const label q : cells_[c] )
            {
                if( q != k ) { of.push_back(std::make_pair(q, shapeOf(loopOf(q, false), false))); continue; }
                for( size_t i = 0; i < g.size(); ++i )
                {
                    shape t{face(3), pointField(3)};
                    forAll(t.f, j) t.f[j] = j;
                    t.p[0] = pts_[g[i]];
                    t.p[1] = pts_[g[(i + 1) % g.size()]];
                    t.p[2] = x;
                    of.push_back(std::make_pair(q, t));
                }
            }
            return of;
        };
        std::map<label, body> then;
        for( label side = 0; side < (k < nInternal_ ? 2 : 1); ++side )
        {
            const label c = side ? nei_[k] : own_[k];
            std::vector<std::pair<point, vector>> of;
            for( const auto& q : facesOf(c) )
            {
                const vector a = q.second.f.area(q.second.p);
                of.push_back(std::make_pair(q.second.f.centre(q.second.p), own_[q.first] == c ? a : vector(-a)));
            }
            then[c] = bodyIn(of);
            if( !(then[c].volume > 0) || narrower(bodyOf(c, false), then[c]) ) return GREAT;
        }
        // (one of its sides has no length: only where there is no other face)
        scalar worst = 0;
        for( const auto& q : facesOf(own_[k]) ) if( q.first == k && flatFaces::squashed(q.second.p, q.second.f, limit()) ) worst = 50;
        for( const auto& c : then )
            for( const auto& q : facesOf(c.first) )
            {
                const label f = q.first;
                const Loop h = loopOf(f, false);
                if( flat(h, false) ) continue;
                const bool inner = f < nInternal_;
                const auto centre = [&](const label cell, const bool now)
                {
                    const auto it = then.find(cell);
                    return now && it != then.end() ? it->second.centre : bodyOf(cell, false).centre;
                };
                const point none(vector::zero);
                localRepair::Quality was, is;
                const shape before = shapeOf(h, false);
                localRepair::checkPiece(before.f, before.p, centre(own_[f], false), inner ? centre(nei_[f], false) : none, inner, was);
                localRepair::checkPiece(q.second.f, q.second.p, centre(own_[f], true), inner ? centre(nei_[f], true) : none, inner, is);
                if( (is.invalid && !was.invalid) || is.skew > max(aim_ - 0.1, 1.000001*was.skew) || is.angle > max(scalar(85), was.angle + 1e-3)
                 || is.weight < min(scalar(0.01), 0.3*was.weight) ) return GREAT;
                worst = max(worst, is.skew);
            }
        return worst;
    }

    //- A cell of four faces needs each of them, the squashed one too. With one of the others divided it can do without that. The
    //- faces to divide, one for each such cell at a squashed face, a wall face only where there is no other. (Empty: none)
    boolList toDivide() const
    {
        boolList divide;
        std::set<label> seen;
        for( const label f : flatFaces::find(pts_, faces_.size(), [&](const label k) -> const face& { return faces_[k]; }) )
            for( label side = 0; side < (f < nInternal_ ? 2 : 1); ++side )
            {
                const label c = side ? nei_[f] : own_[f];
                if( cells_[c].size() > 4 || !seen.insert(c).second ) continue;
                label best = -1;
                scalar least = GREAT;
                for( const label k : cells_[c] )
                {
                    if( k == f || faces_[k].size() < 4 || flat(loopOf(k, false), false) ) continue;
                    const scalar harm = harmOfDividing(k) + (k < nInternal_ ? 0 : 100);
                    if( harm < least && harm < 200 ) { least = harm; best = k; }
                }
                if( best < 0 ) continue;
                if( divide.empty() ) divide = boolList(faces_.size(), false);
                divide[best] = true;
            }
        return divide;
    }

    label left() const { return nLeft_; }

    //- how many went, of the squashed faces and the edges without length. mayMove: a face that cannot go may get an area
    label run(const char* after, const bool atLast, const bool mayMove, const bool together = false)
    {
        mayMove_ = mayMove;
        together_ = together;
        std::vector<label> flats;
        std::vector<edgeAt> edges;
        {
            std::vector<std::pair<label, edgeAt>> all;      // (a squashed face, or -1 and an edge)
            gatherInOrder<std::pair<label, edgeAt>>(faces_.size(), all, [&](const label f, std::vector<std::pair<label, edgeAt>>& mine)
            {
                std::vector<label> fs;
                std::vector<edgeAt> es;
                examine(f, faces_[f], fs, es);
                if( fs.size() ) mine.push_back(std::make_pair(f, edgeAt()));
                for( const edgeAt& e : es ) mine.push_back(std::make_pair(label(-1), e));
            });
            for( const auto& x : all ) if( x.first >= 0 ) flats.push_back(x.first); else edges.push_back(x.second);
            inOrder(flats, edges);
        }
        if( flats.empty() && edges.empty() ) return 0;
        // the points of these, those of the faces that touch them, and of the faces that touch those; the faces at them all
        known_.assign(pts_.size(), 0);
        for( const label f : flats ) for( const label v : faces_[f] ) known_[v] = 1;
        for( const edgeAt& e : edges ) known_[e.u] = known_[e.v] = 1;
        for( label ring = 0; ring < 2; ++ring )
        {
            std::vector<label> beside;
            gatherInOrder<label>(faces_.size(), beside, [&](const label f, std::vector<label>& mine)
            {
                for( const label v : faces_[f] ) if( known_[v] ) { mine.push_back(f); break; }
            });
            for( const label f : beside ) for( const label v : faces_[f] ) known_[v] = 1;
        }
        {
            std::vector<std::pair<label, label>> all;
            gatherInOrder<std::pair<label, label>>(faces_.size(), all, [&](const label f, std::vector<std::pair<label, label>>& mine)
            {
                for( const label v : faces_[f] ) if( known_[v] ) mine.push_back(std::make_pair(v, f));
            });
            for( const auto& x : all ) at_[x.first].push_back(x.second);
        }
        const label nFlat = flats.size(), nShort = edges.size();
        label nJoined = 0, nFolded = 0;
        // again round what has changed: with one of them gone there may be a way for the next. Where none gives way any more
        // (last): with whatever is within the limits, and then with whatever is valid
        label last = 0;
        for( label round = 0; round < 60; ++round )
        {
            touched_.clear();
            std::vector<label> flatsLeft;
            std::vector<edgeAt> edgesLeft;
            for( const edgeAt& e : edges )
            {
                if( !has(e.u, e.v) ) continue;
                const std::array<label, 3> what{{e.u, e.v, -1}};
                if( nTrials_ < mostTrials && !nothingNew(what, Loop{e.u, e.v}) )
                {
                    if( weld(e.u, e.v) ) { keep(); ++nJoined; continue; }
                    refused_[what] = step_;
                }
                edgesLeft.push_back(e);
            }
            for( const label f : flats )
            {
                if( gone_.count(f) || !flat(loopOf(f, false), false) ) continue;
                const std::array<label, 3> what{{f, -1, last}};
                if( nTrials_ >= mostTrials || nothingNew(what, loopOf(f, false)) ) { flatsLeft.push_back(f); continue; }
                if( remove(f, last) ) { keep(); ++nFolded; continue; }
                refused_[what] = step_;
                flatsLeft.push_back(f);
            }
            flats.swap(flatsLeft);
            edges.swap(edgesLeft);
            if( touched_.empty() )
            {
                if( last > (atLast ? 1 : 0) || flats.empty() ) break;
                ++last;
                continue;
            }
            last = 0;
            std::set<label> beside;
            for( const label f : touched_ )
                for( label side = 0; side < (f < nInternal_ ? 2 : 1); ++side )
                    for( const label k : cells_[side ? nei_[f] : own_[f]] ) if( !gone_.count(k) ) beside.insert(k);
            for( const label k : beside ) examine(k, faces_[k], flats, edges);
            inOrder(flats, edges);
        }
        now_ = change();
        if( flatFaces::traced() )
        {
            Info<< "  " << nTrials_ << " trials [" << after << ']' << endl;
            for( const edgeAt& e : edges )
            {
                weld(e.u, e.v);
                const point x = pts_[e.u];
                Info<< "  edge left [" << after << "] " << e.u << ' ' << e.v << " of " << Foam::sqrt(e.l2) << " at " << x.x() << ' ' << x.y()
                    << ' ' << x.z() << ": " << why_.c_str() << endl;
            }
            for( const label f : flats )
            {
                point x(vector::zero);
                for( const label v : faces_[f] ) x += pts_[v]/scalar(faces_[f].size());
                std::set<std::string> whys;
                for( way& w : waysFor(true) )
                    if( w.part && !take(w, f, 1000, atLast ? 5 : 4) ) whys.insert(why_);
                if( mayMove_ && !widen(f, 1000, atLast ? 5 : 4) ) whys.insert("moved: " + why_);
                for( const std::string& why : whys )
                    Info<< "  squashed face left [" << after << "] " << f << " of " << label(faces_[f].size()) << " points at " << x.x() << ' ' << x.y()
                        << ' ' << x.z() << ": " << why.c_str() << endl;
            }
        }
        now_ = change();
        if( nShort )
        {
            Info<< "Edges without length after " << after << ": " << nShort << ", " << nJoined << " out";
            if( edges.size() ) Info<< ", " << label(edges.size()) << " left";
            Info<< endl;
        }
        if( nFlat )
        {
            Info<< "Squashed faces after " << after << ": " << nFlat << ", " << label(nFlat - flats.size()) << " folded away";
            if( flats.size() ) Info<< ", " << label(flats.size()) << " left";
            if( nMoved_ ) Info<< "; " << nMoved_ << (nMoved_ > 1 ? " points" : " point") << " moved a little for it";
            if( nParted_ ) Info<< "; " << nParted_ << " points between two walls that touch made one for each side";
            Info<< endl;
        }
        nLeft_ = flats.size();
        const label nChanged = nJoined + nFolded;
        if( !nChanged ) return 0;
        boolList remove(faces_.size(), false);
        for( const label f : gone_ ) remove[f] = true;
        if( gone_.size() ) mod_.removeFaces(remove);
        mod_.clearTopologyAddressing();
        mesh_.clearAddressingData();
        mod_.removeUnusedVertices();
        mod_.clearTopologyAddressing();
        mesh_.clearAddressingData();
        return nChanged;
    }
};
}

label flatFaces::fold(polyMeshGen& mesh, const char* after, const scalar aim, const bool atLast)
{
    if( Pstream::parRun() || mesh.procBoundaries().size() || !mesh.boundaries().size() ) return 0;
    scopeTimer timer_("flatFaces::fold");
    label n;
    {
        flatFaceFolder folder(mesh, aim);
        n = folder.run(after, atLast, false);
        if( !folder.left() ) return n;
    }
    // some are left: more faces for the cells that have too few to do without one. And what still cannot go gets an area
    const boolList divide = flatFaceFolder(mesh, aim).toDivide();
    if( divide.size() )
    {
        label nDivided = 0;
        forAll(divide, f) if( divide[f] ) ++nDivided;
        Info<< "Squashed faces after " << after << ": " << nDivided << (nDivided > 1 ? " faces" : " face") << " beside them divided, in cells of four faces" << endl;
        decomposeFaces(mesh).decomposeMeshFaces(divide);
        mesh.clearAddressingData();
        n += nDivided;
    }
    {
        flatFaceFolder folder(mesh, aim);
        n += folder.run(after, atLast, true);
        if( !atLast || !folder.left() ) return n;
    }
    // the mesh is as good as finished, and one would stay: all points inside a cell may move at once now
    return n + flatFaceFolder(mesh, aim).run(after, atLast, true, true);
}
} // End namespace Foam
