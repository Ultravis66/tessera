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
// Dents of the wall up to a cell deep are closed by moving their points back onto the input surface.
//
// A blunt edge as thin as its cells can pass between the points of the grid: one cell there is left whole, and its
// corner is a notch in the body. No round takes it away: the layers do not make it, and at the smallest cell allowed
// there are no finer ones. (A lip 0.26 mm thick on the CRM-HL wing in cells of 0.25 mm: four wall faces 0.2 mm inside
// the body, the same through fourteen rounds and a second whole mesh.) The corner of a cell can move that far.
//
// A point moves only as far as every cell round it stays valid, and no face of those gets more skewed, less
// orthogonal or less evenly placed than the limits, or than the worst there was. Points that have a cell in common,
// or cells beside each other, never move at the same time: the result does not depend on the number of threads.
#ifndef wallDents_H
#define wallDents_H

#include "polyMeshGenModifier.H"
#include "localFaceQuality.H"
#include "threadBudget.H"
#include <algorithm>
#include <unordered_map>
#include <vector>

namespace Foam
{
class wallDents
{
    const faceListPMG& faces_;
    const cellListPMG& cells_;
    const labelList& own_;
    const labelList& nei_;
    // (as a pointField: handed a pointFieldPMG, face::centre and face::area take it for the points of one polygon)
    pointField& pts_;
    const label nInternal_;

    struct state { scalar skew = 0, angle = 0, weight = 0.5; label bad = 0; bool invalid = false; };

    //- the centre of a cell and its volume, as OpenFOAM makes them
    point centre(const label c, scalar& volume) const
    {
        const cell& cl = cells_[c];
        point guess(vector::zero);
        forAll(cl, i) guess += faces_[cl[i]].centre(pts_);
        guess /= cl.size();
        point sum(vector::zero);
        volume = 0;
        forAll(cl, i)
        {
            const face& g = faces_[cl[i]];
            const point fc = g.centre(pts_);
            const scalar v = (own_[cl[i]] == c ? 1 : -1)*(g.area(pts_) & (fc - guess));
            sum += v*(0.75*fc + 0.25*guess);
            volume += v;
        }
        const point x = mag(volume) > VSMALL ? point(sum/volume) : guess;
        volume /= 3;
        return x;
    }

public:

    struct dent { label point; Foam::point to; scalar off; };
    //- the last two: rather a face as skewed or as steep as that, which the mesh check takes, than a dent
    struct limits { scalar skewness, nonOrtho, skewnessLast, nonOrthoLast; };

    wallDents(polyMeshGen& mesh)
    :
        faces_(mesh.faces()), cells_(mesh.cells()), own_(mesh.owner()), nei_(mesh.neighbour()),
        pts_(polyMeshGenModifier(mesh).pointsAccess()), nInternal_(mesh.nInternalFaces())
    {}

    //- moves the points, those farthest off first. fixed(f): a boundary face whose points must stay in its plane
    //- (a symmetry plane, an inlet: a point at the end of a wing's trailing edge slides along the plane; one on two
    //- such planes, or on one that is not flat there, stays). The number that moved
    template<class Fixed>
    label mend(std::vector<dent> dents, const limits& most, const Fixed& fixed)
    {
        if( dents.empty() ) return 0;
        std::sort(dents.begin(), dents.end(), [](const dent& a, const dent& b) { return a.off != b.off ? a.off > b.off : a.point < b.point; });
        const label n = label(dents.size());
        const int nt = threadBudget::requested();
        std::vector<label> at(pts_.size(), -1);
        for( label i = 0; i < n; ++i ) at[dents[i].point] = i;
        // the faces round each, and of those the cells
        std::vector<std::vector<label>> cellsOf(n), claims(n);
        std::vector<char> done(n, 0), moved(n, 0);
        std::vector<vector> plane(n, vector::zero);
        {
            std::vector<std::vector<label>> with(nt);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nt) schedule(static, 1)
            # endif
            for( int t = 0; t < nt; ++t )
                for( label f = label(scalar(faces_.size())*t/nt); f < label(scalar(faces_.size())*(t + 1)/nt); ++f )
                    for( const label v : faces_[f] ) if( at[v] >= 0 ) { with[t].push_back(f); break; }
            for( const auto& list : with )
                for( const label f : list )
                    for( const label v : faces_[f] )
                    {
                        const label i = at[v];
                        if( i < 0 ) continue;
                        if( f >= nInternal_ && fixed(f) )
                        {
                            vector a = faces_[f].area(pts_);
                            const scalar size = mag(a);
                            if( size > VSMALL && mag(plane[i]) < 0.5 ) plane[i] = a/size;
                            else if( size > VSMALL && (a & plane[i]) < (1 - 1e-6)*size ) done[i] = 1;
                        }
                        cellsOf[i].push_back(own_[f]);
                        if( f < nInternal_ ) cellsOf[i].push_back(nei_[f]);
                    }
        }
        for( label i = 0; i < n; ++i )
            if( mag(plane[i]) > 0.5 ) dents[i].to -= (plane[i] & (dents[i].to - pts_[dents[i].point]))*plane[i];
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nt) schedule(dynamic, 16)
        # endif
        for( label i = 0; i < n; ++i )
        {
            auto& cs = cellsOf[i];
            std::sort(cs.begin(), cs.end());
            cs.erase(std::unique(cs.begin(), cs.end()), cs.end());
            auto& all = claims[i];
            all = cs;
            for( const label c : cs )
                for( const label f : cells_[c] )
                    if( f < nInternal_ ) all.push_back(own_[f] == c ? nei_[f] : own_[f]);
            std::sort(all.begin(), all.end());
            all.erase(std::unique(all.begin(), all.end()), all.end());
        }
        // Up to five times over: a point that could not move, or not all the way, may when those beside it have.
        // Each waits for those before it that need one of its cells, and those that wait for no other move at the
        // same time
        std::vector<label> turnOf(cells_.size(), 0);
        for( label sweep = 0; sweep < 5; ++sweep )
        {
            std::vector<std::vector<label>> turns;
            std::vector<char> movedNow(n, 0);
            for( label i = 0; i < n; ++i )
            {
                if( done[i] ) continue;
                label turn = 0;
                for( const label c : claims[i] ) turn = max(turn, turnOf[c]);
                for( const label c : claims[i] ) turnOf[c] = turn + 1;
                if( turn >= label(turns.size()) ) turns.resize(turn + 1);
                turns[turn].push_back(i);
            }
            for( const auto& now : turns )
            {
                # ifdef USE_OMP
                # pragma omp parallel for num_threads(nt) schedule(dynamic, 1)
                # endif
                for( label k = 0; k < label(now.size()); ++k )
                {
                    const label i = now[k];
                    const scalar share = move(dents[i], cellsOf[i], most);
                    if( share > 0 ) moved[i] = movedNow[i] = 1;
                    if( share >= 1 ) done[i] = 1;
                }
            }
            if( std::count(movedNow.begin(), movedNow.end(), char(1)) == 0 ) break;
            for( const auto& all : claims ) for( const label c : all ) turnOf[c] = 0;
        }
        return label(std::count(moved.begin(), moved.end(), char(1)));
    }

private:

    //- one point, as far as its cells allow; the share of the way
    scalar move(const dent& d, const std::vector<label>& cs, const limits& most)
    {
        std::vector<label> fs;
        for( const label c : cs ) for( const label f : cells_[c] ) fs.push_back(f);
        std::sort(fs.begin(), fs.end());
        fs.erase(std::unique(fs.begin(), fs.end()), fs.end());
        // the cells beside those stay as they are
        std::unordered_map<label, point> centres;
        scalar v;
        for( const label f : fs )
            for( const label c : {own_[f], f < nInternal_ ? nei_[f] : own_[f]} )
                if( !std::binary_search(cs.begin(), cs.end(), c) && !centres.count(c) ) centres.emplace(c, centre(c, v));
        std::vector<scalar> volumes(cs.size());
        const auto measure = [&](std::vector<scalar>& volume)
        {
            for( size_t i = 0; i < cs.size(); ++i ) centres[cs[i]] = centre(cs[i], volume[i]);
            state s;
            for( const label f : fs )
            {
                localRepair::Quality q;
                const bool internal = f < nInternal_;
                localRepair::checkPiece(faces_[f], pts_, centres[own_[f]], internal ? centres[nei_[f]] : point(vector::zero), internal, q);
                s.invalid = s.invalid || q.invalid;
                s.skew = max(s.skew, q.skew);
                s.angle = max(s.angle, q.angle);
                s.weight = min(s.weight, q.weight);
                s.bad += q.bad;
            }
            return s;
        };
        const state before = measure(volumes);
        const point from = pts_[d.point];
        std::vector<scalar> volume(cs.size());
        // (first within the limits and without a face more that fails its decomposition into tetrahedra; rather one
        // of those, or one up to the last limits, than a dent)
        for( const label more : {0, 2} )
            for( const scalar share : {1.0, 0.8, 0.6, 0.4} )
            {
                pts_[d.point] = from + share*(d.to - from);
                const state s = measure(volume);
                bool good = !s.invalid && s.bad <= before.bad + more
                    && s.skew <= max(more ? max(most.skewness, most.skewnessLast) : most.skewness, before.skew)
                    && s.angle <= max(more ? max(most.nonOrtho, most.nonOrthoLast) : most.nonOrtho, before.angle)
                    && s.weight >= min(scalar(0.02), before.weight);
                for( size_t i = 0; i < cs.size() && good; ++i ) good = volume[i] > 0.1*volumes[i];
                if( good ) return share;
            }
        pts_[d.point] = from;
        return 0;
    }
};
} // End namespace Foam

#endif
