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
#ifndef cellPolish_H
#define cellPolish_H

#include "polyMeshGenModifier.H"
#include "polyMeshGenAddressing.H"
#include "skewnessSmoother.H"
#include "VRWGraph.H"

#include <algorithm>
#include <cmath>
#include <unordered_map>
#include <vector>

namespace Foam
{

// The last few cells with an error in a part of the mesh, put right by small moves of their own points.
//
// The untangling works on all of the mesh, for its worst places, and stops when these get no better. What it leaves elsewhere
// often lacks almost nothing: a cell between a blade and its hub with one side turned over by a thousandth of its height.
// Here one point after the other tries a few steps in a few directions, and takes the one that is best for the cells round it:
// no side of a cell behind the cell's centre, faces across the line between two centres, and not too skewed, all with the
// formulas of checkMesh and none of them depending on how flat a cell is. The steps go in a few directions of space and along the
// edges of the mesh, each by its own length: over thin cells no other step fits. A point of the boundary goes along the
// boundary, one of an edge along the edge; a corner stays. A move never makes more errors than there were.
class cellPolish
{
public:

    struct limits
    {
        scalar skewness;            // faces above it count as errors
        scalar nonOrtho = 84;       // degrees: steeper is to be avoided, 90 is an error
        scalar height = 0.02;       // of a side over the cell's centre, by the cell's extent that way: less is to be avoided
        scalar volume = 0.3;        // the same for the volume, by that of its pyramids whatever their sign
        explicit limits(const scalar s) : skewness(s) {}
    };

private:

    polyMeshGen& mesh_;
    pointFieldPMG& points_;
    const VRWGraph& pointCells_;
    const VRWGraph& cellPoints_;
    const VRWGraph& pointFaces_;
    const labelList& owner_;
    const labelList& neighbour_;
    const skewnessSmoother geometry_;
    const limits lim_;
    const scalar cosLimit_;

    struct score
    {
        label errors = 0;
        scalar sum = 0;
        bool operator<(const score& b) const { return errors < b.errors || (errors == b.errors && sum < 0.999*b.sum); }
        //- (both only grow while the faces are looked at: no better than b by now is no better in the end)
        bool lost(const score* b) const { return b && !(*this < *b); }
    };

    //- Some cells, their faces, and the centres of the cells beside them
    struct star
    {
        std::vector<label> cells, faces;
        std::vector<std::vector<std::pair<int, scalar>>> facesOf;       // of each cell: place of the face, its sign
        std::vector<std::pair<int, int>> sides;                         // of each face: the places of its two cells (-1: not here)
        std::vector<point> across;                                      // the centre of the one that is not here
        std::vector<char> between;                                      // of two cells
        label moving = -1;                                              // the point that is tried, if only one moves
        std::vector<char> moves;                                        // of each face: it has that point
        std::vector<std::vector<std::pair<scalar, scalar>>> reach;      // of each cell, along the normal of each of its faces
                                                                        // that do not move: from where to where its other points are
        mutable std::vector<point> fc, cc;
        mutable std::vector<vector> fa;
        std::unordered_map<label, int> place;                           // of a face, where there are many of them
    };

    //- (moving: the only point that is moved while this star is in use. A cell of a layer that was left whole beside others
    //- that are divided has sixty faces and a hundred points, and a step of one point changes three or four of the faces)
    template<class Centre>
    void make(star& s, const Centre& centreOf, const label moving = -1) const
    {
        s.faces.clear(); s.sides.clear(); s.across.clear(); s.between.clear();
        s.facesOf.assign(s.cells.size(), std::vector<std::pair<int, scalar>>());
        label nFaces = 0;
        for( const label c : s.cells ) nFaces += mesh_.cells()[c].size();
        const bool many = nFaces > 200;
        s.place.clear();
        for( size_t i = 0; i < s.cells.size(); ++i )
            for( const label f : mesh_.cells()[s.cells[i]] )
            {
                const bool own = owner_[f] == s.cells[i];
                size_t at = 0;
                if( many ) at = s.place.emplace(f, int(s.faces.size())).first->second;
                else while( at < s.faces.size() && s.faces[at] != f ) ++at;
                if( at == s.faces.size() )
                {
                    s.faces.push_back(f);
                    s.sides.emplace_back(-1, -1);
                    s.across.push_back(vector::zero);
                    s.between.push_back(neighbour_[f] >= 0);
                }
                (own ? s.sides[at].first : s.sides[at].second) = int(i);
                s.facesOf[i].emplace_back(int(at), own ? 1 : -1);
            }
        for( size_t k = 0; k < s.faces.size(); ++k )
            if( s.between[k] && (s.sides[k].first < 0 || s.sides[k].second < 0) )
                s.across[k] = centreOf(s.sides[k].first < 0 ? owner_[s.faces[k]] : neighbour_[s.faces[k]]);
        s.fc.resize(s.faces.size()); s.fa.resize(s.faces.size()); s.cc.resize(s.cells.size());
        s.moving = moving;
        if( moving < 0 ) return;
        s.moves.assign(s.faces.size(), 0);
        for( size_t k = 0; k < s.faces.size(); ++k )
        {
            s.moves[k] = mesh_.faces()[s.faces[k]].which(moving) >= 0;
            if( !s.moves[k] ) geometry_.faceCentreAndArea(s.faces[k], s.fc[k], s.fa[k]);
        }
        s.reach.resize(s.cells.size());
        for( size_t i = 0; i < s.cells.size(); ++i )
        {
            s.reach[i].assign(s.facesOf[i].size(), std::make_pair(GREAT, -GREAT));
            for( size_t j = 0; j < s.facesOf[i].size(); ++j )
            {
                const size_t k = s.facesOf[i][j].first;
                if( s.moves[k] ) continue;
                const scalar a = mag(s.fa[k]);
                if( a >= ROOTVSMALL ) s.reach[i][j] = extent(s.cells[i], s.fa[k]/a, moving);
            }
        }
    }

    //- From where to where the points of a cell go along n, without one of them
    std::pair<scalar, scalar> extent(const label cellI, const vector& n, const label without) const
    {
        std::pair<scalar, scalar> r(GREAT, -GREAT);
        forAllRow(cellPoints_, cellI, j)
        {
            const label p = cellPoints_(cellI, j);
            if( p == without ) continue;
            const scalar x = n & points_[p];
            r.first = Foam::min(r.first, x);
            r.second = Foam::max(r.second, x);
        }
        return r;
    }

    // (no worse than that: a cell without a volume has its centre anywhere, and squares of that stop the mesher)
    static scalar over(const scalar least, const scalar x) { return x < least ? sqr((least - Foam::max(x, scalar(-1)))/least) : 0; }

    //- (best: only whether it is better than this one matters. What is not is given up half way)
    score measure(const star& s, const score* best = nullptr) const
    {
        score r;
        for( size_t k = 0; k < s.faces.size(); ++k )
            if( s.moving < 0 || s.moves[k] ) geometry_.faceCentreAndArea(s.faces[k], s.fc[k], s.fa[k]);
        for( size_t i = 0; i < s.cells.size(); ++i )
        {
            const auto& own = s.facesOf[i];
            point est(vector::zero), c(vector::zero);
            for( const auto& f : own ) est += s.fc[f.first];
            est /= scalar(own.size());
            scalar v = 0, all = 0;
            for( const auto& f : own )
            {
                const scalar p = f.second*(s.fa[f.first] & (s.fc[f.first] - est));
                v += p; all += mag(p);
                c += p*(0.75*s.fc[f.first] + 0.25*est);
            }
            c = mag(v) > 1e-9*all + VSMALL ? c/v : est;
            s.cc[i] = c;
            if( !(v > 0) ) ++r.errors;
            r.sum += over(lim_.volume, v/(all + VSMALL));
            for( size_t j = 0; j < own.size(); ++j )
            {
                const auto& f = own[j];
                const scalar a = mag(s.fa[f.first]);
                if( a < ROOTVSMALL ) continue;
                const vector n = s.fa[f.first]/a;
                std::pair<scalar, scalar> r1 = s.moving < 0 || s.moves[f.first] ? extent(s.cells[i], n, -1) : s.reach[i][j];
                if( s.moving >= 0 && !s.moves[f.first] )
                {
                    const scalar x = n & points_[s.moving];
                    r1.first = Foam::min(r1.first, x); r1.second = Foam::max(r1.second, x);
                }
                const scalar h = f.second*(n & (s.fc[f.first] - c))/(r1.second - r1.first + ROOTVSMALL);
                if( !(h > 1e-6) ) ++r.errors;
                r.sum += over(lim_.height, h);
            }
            if( r.lost(best) ) return r;
        }
        for( size_t k = 0; k < s.faces.size(); ++k )
        {
            if( r.lost(best) ) return r;
            const vector& a = s.fa[k];
            const point& f = s.fc[k];
            const scalar ma = mag(a);
            const bool two = s.between[k];
            const point& from = s.sides[k].first >= 0 ? s.cc[s.sides[k].first] : s.across[k];
            vector d = two ? (s.sides[k].second >= 0 ? s.cc[s.sides[k].second] : s.across[k]) - from : vector::zero;
            const vector to = f - from;
            if( withoutArea(mesh_.faces()[s.faces[k]], points_, ma) ) ++r.errors;
            if( two )
            {
                const scalar co = (a & d)/(ma*mag(d) + VSMALL);
                if( !(co > 1e-6) ) ++r.errors;
                r.sum += over(cosLimit_, co);
            }
            else d = (a/(ma + VSMALL))*((a/(ma + VSMALL)) & to);
            // (as in primitiveMeshTools::faceSkewness and boundaryFaceSkewness)
            const vector sv = to - ((a & to)/((a & d) + ROOTVSMALL))*d;
            const scalar m = mag(sv);
            const vector dir = sv/(m + ROOTVSMALL);
            scalar fd = (two ? 0.2 : 0.4)*mag(d) + ROOTVSMALL;
            for( const label p : mesh_.faces()[s.faces[k]] ) fd = Foam::max(fd, mag(dir & (points_[p] - f)));
            const scalar skew = Foam::min(m/fd, scalar(1e6));
            if( skew > lim_.skewness )
            {
                ++r.errors;
                r.sum += Foam::min(sqr(skew/lim_.skewness - 1), scalar(25)) + 0.01;
            }
        }
        return r;
    }

    point centre(const label cellI) const
    {
        point c; scalar v;
        geometry_.cellCentreAndVolume(cellI, c, v);
        return c;
    }

public:

    cellPolish(polyMeshGen& mesh, const limits& l)
    :
        mesh_(mesh),
        points_(polyMeshGenModifier(mesh).pointsAccess()),
        pointCells_(mesh.addressingData().pointCells()),
        cellPoints_(mesh.addressingData().cellPoints()),
        pointFaces_(mesh.addressingData().pointFaces()),
        owner_(mesh.owner()),
        neighbour_(mesh.neighbour()),
        geometry_(mesh, skewnessSmoother::geometryOnly()),
        lim_(l),
        cosLimit_(Foam::cos(l.nonOrtho*M_PI/180))
    {}

    //- A face whose points are in one place or on one line
    static bool withoutArea(const face& f, const pointField& points, const scalar area)
    {
        scalar longest = 0;
        forAll(f, i) longest = Foam::max(longest, magSqr(points[f[i]] - points[f.nextLabel(i)]));
        return !(area > 1e-9*longest);
    }

    //- How many of those these cells have. (checkMesh refuses them, and no measure of the cells sees them: two walls less
    //- than a cell apart, and points of both drawn onto the same place)
    static label facesWithoutArea(const polyMeshGen& mesh, const labelHashSet& cells)
    {
        labelHashSet faces(8*cells.size());
        forAllConstIter(labelHashSet, cells, it) for( const label f : mesh.cells()[it.key()] ) faces.insert(f);
        const pointField& points = mesh.points();
        label n = 0;
        forAllConstIter(labelHashSet, faces, it)
            if( withoutArea(mesh.faces()[it.key()], points, mag(mesh.faces()[it.key()].area(points))) ) ++n;
        return n;
    }

    //- The centres of the cells beside a part of the mesh. (To be taken before other parts beside it are worked on)
    std::unordered_map<label, point> centresBeside(const labelHashSet& part) const
    {
        std::unordered_map<label, point> c;
        forAllConstIter(labelHashSet, part, it)
            for( const label f : mesh_.cells()[it.key()] )
            {
                const label other = owner_[f] == it.key() ? neighbour_[f] : owner_[f];
                if( other >= 0 && !part.found(other) && !c.count(other) ) c.emplace(other, centre(other));
            }
        return c;
    }

    //- Mends the cells of a part of the mesh that have an error, at most mostBad of them. Only points with all their cells in
    //- that part move. onto(x, patches, n) puts x on the surface of these n patches, or says that it cannot. Gives the cells
    //- that still have one, and adds the points that moved to 'before' with where they were
    template<class Onto>
    label mend
    (
        const labelHashSet& part, const std::unordered_map<label, point>& beside, const Onto& onto,
        const label maxSweeps, const label mostBad, std::unordered_map<label, point>& before
    ) const
    {
        std::unordered_map<label, point> centres;       // of the cells of this part, until one of their points moves
        const auto centreOf = [&](const label cellI)
        {
            const auto it = beside.find(cellI);
            if( it != beside.end() ) return it->second;
            const auto known = centres.find(cellI);
            return known != centres.end() ? known->second : centres.emplace(cellI, centre(cellI)).first->second;
        };
        std::vector<label> cells;
        forAllConstIter(labelHashSet, part, it) cells.push_back(it.key());
        std::sort(cells.begin(), cells.end());
        // (a point that found no better place is tried again only when a cell round it, or one beside these, has changed since;
        // and so is a cell looked at)
        std::unordered_map<label, label> triedAt, changedAt;
        label nChanges = 0, lookedAt = -1;
        const auto changedSince = [&](const label cellI, const label when)
        {
            const auto it = changedAt.find(cellI);
            return it != changedAt.end() && it->second > when;
        };
        star one, s;
        one.cells.resize(1);
        std::vector<char> fails(cells.size(), 1);
        const auto badCells = [&]()
        {
            std::vector<label> bad;
            for( size_t i = 0; i < cells.size(); ++i )
            {
                const label c = cells[i];
                const cell& of = mesh_.cells()[c];
                bool again = lookedAt < 0 || changedSince(c, lookedAt);
                for( label j = 0; j < of.size() && !again; ++j )
                    again = changedSince(owner_[of[j]] == c ? neighbour_[of[j]] : owner_[of[j]], lookedAt);
                if( again )
                {
                    one.cells[0] = c;
                    make(one, centreOf);
                    fails[i] = measure(one).errors > 0;
                }
                if( fails[i] ) bad.push_back(c);
            }
            lookedAt = nChanges;
            return bad;
        };
        std::vector<label> bad(badCells());
        for( label sweep = 0; sweep < maxSweeps && !bad.empty() && label(bad.size()) <= mostBad; ++sweep )
        {
            std::vector<label> pts;
            for( const label c : bad ) forAllRow(cellPoints_, c, i) pts.push_back(cellPoints_(c, i));
            std::sort(pts.begin(), pts.end());
            pts.erase(std::unique(pts.begin(), pts.end()), pts.end());
            label nMoved = 0;
            for( const label p : pts )
            {
                bool inside = true;
                s.cells.clear();
                forAllRow(pointCells_, p, i)
                {
                    s.cells.push_back(pointCells_(p, i));
                    inside = inside && part.found(s.cells.back());
                }
                if( !inside ) continue;
                const auto tried = triedAt.find(p);
                if( tried != triedAt.end() )
                {
                    bool changed = false;
                    for( size_t i = 0; i < s.cells.size() && !changed; ++i )
                    {
                        changed = changedSince(s.cells[i], tried->second);
                        const cell& c = mesh_.cells()[s.cells[i]];
                        for( label j = 0; j < c.size() && !changed; ++j )
                            changed = changedSince(owner_[c[j]] == s.cells[i] ? neighbour_[c[j]] : owner_[c[j]], tried->second);
                    }
                    if( !changed ) continue;
                }
                triedAt[p] = nChanges;

                // the patches it is on, and the way it can go
                label patches[3];
                vector normals[3] = {vector::zero, vector::zero, vector::zero};
                int nPatches = 0;
                scalar shortest = GREAT, sum = 0;
                label nEdges = 0;
                std::vector<label> ends;
                label flat = -1;                    // the patch of a wall face here without an area
                forAllRow(pointFaces_, p, i)
                {
                    const label f = pointFaces_(p, i);
                    const face& fc = mesh_.faces()[f];
                    const label at = fc.which(p);
                    for( const label q : {fc.nextLabel(at), fc.prevLabel(at)} )
                    {
                        const scalar l = mag(points_[q] - points_[p]);
                        shortest = Foam::min(shortest, l); sum += l; ++nEdges;
                        ends.push_back(q);
                    }
                    if( neighbour_[f] >= 0 ) continue;
                    const label patch = mesh_.faceIsInPatch(f);
                    int k = 0;
                    while( k < nPatches && patches[k] != patch ) ++k;
                    if( k == 3 ) continue;
                    if( k == nPatches ) patches[nPatches++] = patch;
                    point c; vector a;
                    geometry_.faceCentreAndArea(f, c, a);
                    normals[k] += a;
                    if( withoutArea(fc, points_, mag(a)) ) flat = patch;
                }
                if( !nEdges || (nPatches > 2 && flat < 0) ) continue;
                // (a wall face with all its points on the line where it meets another wall, or two of them in one corner: one
                // of them has to leave that line, and it goes along the wall of that face)
                if( nPatches > 1 && flat >= 0 ) { patches[0] = flat; nPatches = 1; }
                std::vector<vector> ways;
                const scalar length = Foam::max(shortest, 0.25*sum/scalar(nEdges));
                if( nPatches == 0 || flat >= 0 )
                {
                    for( const scalar x : {-1.0, 0.0, 1.0} ) for( const scalar y : {-1.0, 0.0, 1.0} ) for( const scalar z : {-1.0, 0.0, 1.0} )
                    {
                        const scalar n = mag(x) + mag(y) + mag(z);
                        if( n == 1 || n == 3 ) ways.push_back(vector(x, y, z)/Foam::sqrt(n));
                    }
                }
                else
                {
                    vector n = normals[0]/(mag(normals[0]) + VSMALL);
                    if( nPatches == 1 )
                    {
                        const vector t0 = mag(n.x()) < 0.8 ? n ^ vector(1, 0, 0) : n ^ vector(0, 1, 0);
                        const vector t = t0/(mag(t0) + VSMALL), u = n ^ t;
                        for( label k = 0; k < 8; ++k ) ways.push_back(Foam::cos(k*M_PI/4)*t + Foam::sin(k*M_PI/4)*u);
                    }
                    else
                    {
                        vector t = n ^ (normals[1]/(mag(normals[1]) + VSMALL));
                        if( mag(t) < 0.1 ) continue;
                        t /= mag(t);
                        ways.push_back(t); ways.push_back(-t);
                    }
                }
                for( vector& w : ways ) w *= length;
                std::sort(ends.begin(), ends.end());
                ends.erase(std::unique(ends.begin(), ends.end()), ends.end());
                if( nPatches < 2 && flat < 0 )
                    for( const label q : ends )
                    {
                        vector w = points_[q] - points_[p];
                        if( nPatches )
                        {
                            const vector n = normals[0]/(mag(normals[0]) + VSMALL);
                            if( mag(w & n) > 0.3*mag(w) ) continue;
                        }
                        ways.push_back(w); ways.push_back(-w);
                    }
                make(s, centreOf, p);
                const point x0 = points_[p];
                const score was = measure(s);
                if( !was.errors ) continue;
                score best = was;
                point bestAt = x0;
                for( const scalar h : {0.4, 0.2, 0.1, 0.05} )
                    if( h < 0.3 || flat < 0 ) for( const vector& w : ways )
                    {
                        point x = x0 + h*w;
                        if( nPatches && !onto(x, patches, nPatches) ) continue;
                        points_[p] = x;
                        const score now = measure(s, &best);
                        if( now < best ) { best = now; bestAt = x; }
                    }
                points_[p] = bestAt;
                if( bestAt == x0 ) continue;
                before.emplace(p, x0);
                ++nMoved;
                ++nChanges;
                for( const label c : s.cells ) { changedAt[c] = nChanges; centres.erase(c); }
            }
            if( !nMoved ) break;
            bad = badCells();
        }
        return label(bad.size());
    }
};

} // End namespace Foam

#endif
