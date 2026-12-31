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
// A point of the wall that stands off the input surface and cannot be moved onto it is joined with one beside it that is on it.
//
// In the tip of a wedge thinner than its cells the corner of a cell of the grid is left over: the faces round it reach from the
// surface to that corner and back. Moved onto the surface it comes to lie in a line with its neighbours, and faces and cells
// round it lose their area. (A compressor blade that runs into a periodic plane at 25 degrees: one point 0.63 cells inside the
// blade, seven damaged wall faces.) Joined with one of them, those faces are gone and the cells have a face or an edge fewer.
//
// Only where every cell round it stays closed and valid, within the limits wallDents keeps to, and every wall face round it
// comes within half a cell of its patch. Points that have a cell in common, or cells beside each other, are not joined at the
// same time: the result does not depend on the number of threads.
#ifndef wallFolds_H
#define wallFolds_H

#include "wallDents.H"
#include <functional>
#include <map>
#include <set>

namespace Foam
{
class wallFolds
{
    polyMeshGen& mesh_;
    const faceListPMG& faces_;
    const cellListPMG& cells_;
    const labelList& own_;
    const labelList& nei_;
    pointField& pts_;
    const label nInternal_;

    struct state { scalar skew = 0, angle = 0, weight = 0.5; label bad = 0; bool invalid = false; };

    //- a face with the point v joined to w; empty: nothing is left of it. False: it would touch itself
    static bool joined(const face& f, const label v, const label w, face& g)
    {
        DynList<label, 32> left;
        const label n = f.size(), at = f.which(v), other = f.which(w);
        if( other >= 0 && f[(at + 1) % n] != w && f[(at + n - 1) % n] != w ) return false;
        forAll(f, i)
            if( i != at ) left.append(f[i]);
            else if( other < 0 ) left.append(w);
        if( left.size() < 3 ) { g.setSize(0); return true; }
        g.setSize(left.size());
        forAll(g, i) g[i] = left[i];
        return true;
    }

public:

    struct fold { label point; scalar off; };

    wallFolds(polyMeshGen& mesh)
    :
        mesh_(mesh), faces_(mesh.faces()), cells_(mesh.cells()), own_(mesh.owner()), nei_(mesh.neighbour()),
        pts_(polyMeshGenModifier(mesh).pointsAccess()), nInternal_(mesh.nInternalFaces())
    {}

    //- fixed(f): a boundary face whose points stay in its plane. onSurface(p): a point may be joined with that one.
    //- wellPlaced(f, centre, points): the boundary face f would lie well enough with those. together(p, q), if given: p may
    //- be joined with q, else with any that is not in the list itself. The number joined
    label join
    (
        std::vector<fold> folds, const wallDents::limits& most, const std::function<bool(label)>& fixed,
        const std::function<bool(label)>& onSurface,
        const std::function<bool(label, const point&, const std::vector<point>&)>& wellPlaced,
        const std::function<bool(label, label)>& together = std::function<bool(label, label)>()
    )
    {
        if( folds.empty() ) return 0;
        std::sort(folds.begin(), folds.end(), [](const fold& a, const fold& b) { return a.off != b.off ? a.off > b.off : a.point < b.point; });
        const label n = label(folds.size());
        const int nt = threadBudget::requested();
        std::vector<label> at(pts_.size(), -1);
        for( label i = 0; i < n; ++i ) at[folds[i].point] = i;
        std::vector<std::vector<label>> facesOf(n);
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
                    for( const label v : faces_[f] ) if( at[v] >= 0 ) facesOf[at[v]].push_back(f);
        }
        std::vector<label> into(n, -1);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nt) schedule(dynamic, 1)
        # endif
        for( label i = 0; i < n; ++i )
        {
            const label v = folds[i].point;
            // the points beside it on the boundary, nearest first
            std::vector<std::pair<scalar, label>> beside;
            for( const label f : facesOf[i] )
            {
                if( f < nInternal_ ) continue;
                const face& g = faces_[f];
                const label k = g.which(v);
                for( const label w : {g[(k + 1) % g.size()], g[(k + g.size() - 1) % g.size()]} )
                    if( together ? together(v, w) : at[w] < 0 ) beside.emplace_back(magSqr(pts_[w] - pts_[v]), w);
            }
            std::sort(beside.begin(), beside.end());
            beside.erase(std::unique(beside.begin(), beside.end()), beside.end());
            for( const label more : {0, 2} )
                for( const auto& x : beside )
                    if( into[i] < 0 && onSurface(x.second) && fits(v, x.second, facesOf[i], most, more, fixed, wellPlaced) ) into[i] = x.second;
        }
        // the worst first; one that shares a cell with one before it, or has a cell beside one of its cells, waits for
        // another time
        std::vector<char> taken(cells_.size(), 0);
        std::vector<std::pair<label, label>> done;
        for( label i = 0; i < n; ++i )
        {
            if( into[i] < 0 ) continue;
            std::vector<label> all;
            for( const label f : facesOf[i] )
                for( const label c : {own_[f], f < nInternal_ ? nei_[f] : own_[f]} )
                    for( const label g : cells_[c] ) { all.push_back(own_[g]); if( g < nInternal_ ) all.push_back(nei_[g]); }
            bool free = true;
            for( const label c : all ) free = free && !taken[c];
            if( !free ) { into[i] = -1; continue; }
            for( const label c : all ) taken[c] = 1;
            done.emplace_back(folds[i].point, into[i]);
        }
        if( done.empty() ) return 0;
        polyMeshGenModifier modifier(mesh_);
        faceListPMG& faces = modifier.facesAccess();
        boolList gone(faces.size(), false);
        bool any = false;
        for( const auto& x : done )
            for( const label f : facesOf[at[x.first]] )
            {
                face g;
                joined(faces[f], x.first, x.second, g);
                if( g.size() ) faces[f] = g; else { gone[f] = true; any = true; }
            }
        mesh_.clearAddressingData();
        if( any ) modifier.removeFaces(gone);
        modifier.removeUnusedVertices();
        modifier.clearAll();
        return label(done.size());
    }

private:

    bool fits
    (
        const label v, const label w, const std::vector<label>& round, const wallDents::limits& most, const label more,
        const std::function<bool(label)>& fixed, const std::function<bool(label, const point&, const std::vector<point>&)>& wellPlaced
    ) const
    {
        std::map<label, face> made;
        std::vector<label> cs;
        for( const label f : round )
        {
            face g;
            if( !joined(faces_[f], v, w, g) ) return false;
            if( f >= nInternal_ )
            {
                if( fixed(f) )
                {
                    const vector a = faces_[f].area(pts_);
                    if( mag(a & (pts_[w] - pts_[v])) > 1e-6*mag(a)*Foam::sqrt(mag(a)) ) return false;
                }
                if( g.size() )
                {
                    std::vector<point> at;
                    for( const label p : g ) at.push_back(pts_[p]);
                    if( !wellPlaced(f, g.centre(pts_), at) ) return false;
                }
            }
            made[f] = g;
            cs.push_back(own_[f]);
            if( f < nInternal_ ) cs.push_back(nei_[f]);
        }
        std::sort(cs.begin(), cs.end());
        cs.erase(std::unique(cs.begin(), cs.end()), cs.end());
        const auto now = [&](const label f) -> const face& { const auto it = made.find(f); return it == made.end() ? faces_[f] : it->second; };
        // every cell stays closed: four faces at least, no two of them alike, and every edge in two of them
        for( const label c : cs )
        {
            label nLeft = 0;
            std::map<std::pair<label, label>, label> edges;
            std::set<std::vector<label>> kinds;
            for( const label f : cells_[c] )
            {
                const face& g = now(f);
                if( !g.size() ) continue;
                ++nLeft;
                std::vector<label> kind;
                forAll(g, i)
                {
                    const label a = g[i], b = g[(i + 1) % g.size()];
                    ++edges[std::make_pair(min(a, b), max(a, b))];
                    kind.push_back(a);
                }
                std::sort(kind.begin(), kind.end());
                if( !kinds.insert(kind).second ) return false;
            }
            if( nLeft < 4 ) return false;
            for( const auto& e : edges ) if( e.second != 2 ) return false;
        }
        std::map<label, point> centres;
        std::vector<label> fs;
        for( const label c : cs ) for( const label f : cells_[c] ) fs.push_back(f);
        std::sort(fs.begin(), fs.end());
        fs.erase(std::unique(fs.begin(), fs.end()), fs.end());
        const auto centre = [&](const label c, const bool after, scalar& volume)
        {
            point guess(vector::zero), sum(vector::zero);
            label k = 0;
            for( const label f : cells_[c] ) { const face& g = after ? now(f) : faces_[f]; if( g.size() ) { guess += g.centre(pts_); ++k; } }
            guess /= k;
            volume = 0;
            for( const label f : cells_[c] )
            {
                const face& g = after ? now(f) : faces_[f];
                if( !g.size() ) continue;
                const point fc = g.centre(pts_);
                const scalar x = (own_[f] == c ? 1 : -1)*(g.area(pts_) & (fc - guess));
                sum += x*(0.75*fc + 0.25*guess);
                volume += x;
            }
            const point x = mag(volume) > VSMALL ? point(sum/volume) : guess;
            volume /= 3;
            return x;
        };
        scalar volume;
        for( const label f : fs )
            for( const label c : {own_[f], f < nInternal_ ? nei_[f] : own_[f]} )
                if( !std::binary_search(cs.begin(), cs.end(), c) && !centres.count(c) ) centres[c] = centre(c, false, volume);
        std::vector<scalar> volumes(cs.size());
        const auto measure = [&](const bool after, std::vector<scalar>& vol)
        {
            for( size_t i = 0; i < cs.size(); ++i ) centres[cs[i]] = centre(cs[i], after, vol[i]);
            state s;
            for( const label f : fs )
            {
                const face& g = after ? now(f) : faces_[f];
                if( !g.size() ) continue;
                localRepair::Quality q;
                const bool internal = f < nInternal_;
                localRepair::checkPiece(g, pts_, centres[own_[f]], internal ? centres[nei_[f]] : point(vector::zero), internal, q);
                s.invalid = s.invalid || q.invalid;
                s.skew = max(s.skew, q.skew);
                s.angle = max(s.angle, q.angle);
                s.weight = min(s.weight, q.weight);
                s.bad += q.bad;
            }
            return s;
        };
        const state before = measure(false, volumes);
        std::vector<scalar> vol(cs.size());
        const state s = measure(true, vol);
        bool good = !s.invalid && s.bad <= before.bad + more
            && s.skew <= max(more ? max(most.skewness, most.skewnessLast) : most.skewness, before.skew)
            && s.angle <= max(more ? max(most.nonOrtho, most.nonOrthoLast) : most.nonOrtho, before.angle)
            && s.weight >= min(scalar(0.02), before.weight);
        for( size_t i = 0; i < cs.size() && good; ++i ) good = vol[i] > 0.1*volumes[i];
        return good;
    }
};
} // End namespace Foam

#endif
