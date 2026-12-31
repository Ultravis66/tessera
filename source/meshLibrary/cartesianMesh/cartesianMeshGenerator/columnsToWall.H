// Copyright (C) 2026 Mitchell Stolk
// SPDX-License-Identifier: GPL-3.0-or-later
// The wall points that backToWall had to leave off the surface, once more when all repairs are done. There all points of the
// two cells beside a poor face stay, though one of them made it so, and the limits are narrow, for the repairs that follow.
// (The edge where a pipe meets a flat wall: 207 of 308 points stayed, and the edge was blunt by half a cell. One by one at
// that time instead, 14 of 270 snapped meshes had walls that could not be mended any more.) Here, just before the mesh is
// written, each point goes by itself,
// all the way or a part of it, and the points of its layers with it, in proportion. The points are known by their place: the
// patches may have been joined since, and with them the line between two of them is gone.
#ifndef columnsToWall_H
#define columnsToWall_H

#include "backToWall.H"
#include <cstring>

namespace Foam
{
class columnsToWall : roundPoints
{
    struct column
    {
        scalar off = 0, done = 0;                       // the way to go, and the part of it that is done
        point to;
        std::vector<std::pair<label, scalar>> points;   // with the part of the way each goes: the wall's own 1
        std::vector<point> from;
        std::vector<label> cells, faces, reach;
        std::vector<state> before;
    };

    static bool less(const point& a, const point& b)
    {
        for( direction d = 0; d < 3; ++d ) if( a[d] != b[d] ) return a[d] < b[d];
        return false;
    }

    //- the points that share an edge with p, none at the boundary
    std::vector<label> inside(const label p, const std::vector<char>& atBoundary) const
    {
        std::vector<label> next;
        forAllRow(cellsAt_, p, i) for( const label f : cells_[cellsAt_(p, i)] )
        {
            const face& g = faces_[f];
            const label k = g.which(p);
            if( k < 0 ) continue;
            for( const label q : {g[g.fcIndex(k)], g[g.rcIndex(k)]} ) if( !atBoundary[q] ) next.push_back(q);
        }
        unique(next);
        return next;
    }

    //- the layers over a wall point: the points straight on from it, up to the one the line ends at, which stays
    void findColumn(column& c, const std::vector<char>& atBoundary) const
    {
        const label p = c.points[0].first;
        std::vector<label> next = inside(p, atBoundary);
        if( next.size() != 1 ) return;
        const vector way = pts_[next[0]] - pts_[p];
        if( !(mag(way) > VSMALL) ) return;
        const vector n = way/mag(way);
        std::vector<label> line(1, next[0]);
        while( line.size() < 200 )
        {
            label on = -1;
            for( const label q : inside(line.back(), atBoundary) )
            {
                const vector d = pts_[q] - pts_[line.back()];
                if( (d & n) > (1 - 1e-6)*mag(d) && mag(d) > VSMALL ) { on = q; break; }
            }
            if( on < 0 ) break;
            line.push_back(on);
        }
        const scalar length = (pts_[line.back()] - pts_[p]) & n;
        for( size_t i = 0; i + 1 < line.size(); ++i )
            c.points.emplace_back(line[i], 1 - ((pts_[line[i]] - pts_[p]) & n)/length);
    }

    void place(const column& c, const scalar part)
    {
        for( size_t i = 0; i < c.points.size(); ++i )
            pts_[c.points[i].first] = i || part < 1 ? point(c.from[i] + part*c.points[i].second*(c.to - c.from[0])) : c.to;
    }

public:

    label nAsked = 0, nBack = 0, nPart = 0;             // points off the wall, those back on it, those nearer to it
    struct stack { label wallPoint; std::vector<std::pair<label, point>> was; };
    std::vector<stack> moved;                           // of each wall point that went, its layers and where they were

    columnsToWall
    (
        polyMeshGen& mesh, std::vector<std::pair<point, point>> left, const scalar skewness, const scalar nonOrtho
    )
    :
        roundPoints(mesh)
    {
        typedef std::pair<point, point> goal;
        std::stable_sort(left.begin(), left.end(), [](const goal& a, const goal& b) { return less(a.first, b.first); });
        std::vector<char> atBoundary(pts_.size(), 0);
        std::vector<column> all;
        for( label f = nInternal_; f < label(faces_.size()); ++f ) for( const label p : faces_[f] )
        {
            if( atBoundary[p] ) continue;
            atBoundary[p] = 1;
            const auto at = std::lower_bound(left.begin(), left.end(), pts_[p], [](const goal& a, const point& x) { return less(a.first, x); });
            if( at == left.end() || less(pts_[p], at->first) ) continue;
            column c;
            c.to = at->second;
            c.off = mag(at->second - at->first);
            c.points.emplace_back(p, 1);
            all.push_back(std::move(c));
        }
        nAsked = label(all.size());
        if( all.empty() ) return;
        # ifdef USE_OMP
        # pragma omp parallel for schedule(dynamic, 16) if( all.size() > 64 )
        # endif
        for( label i = 0; i < label(all.size()); ++i )
        {
            column& c = all[i];
            findColumn(c, atBoundary);
            std::vector<label> ps;
            for( const auto& q : c.points ) { ps.push_back(q.first); c.from.push_back(pts_[q.first]); }
            c.cells = cellsOf(ps);
            c.faces = facesOf(c.cells);
            for( const label f : c.faces ) { c.reach.push_back(own_[f]); if( f < nInternal_ ) c.reach.push_back(nei_[f]); }
            unique(c.reach);
        }
        std::stable_sort(all.begin(), all.end(), [](const column& a, const column& b) { return a.off > b.off; });
        std::vector<label> round;
        for( const column& c : all ) round.insert(round.end(), c.reach.begin(), c.reach.end());
        unique(round);
        numberCells(round);
        measureCells(round);
        # ifdef USE_OMP
        # pragma omp parallel for schedule(dynamic, 16) if( all.size() > 64 )
        # endif
        for( label i = 0; i < label(all.size()); ++i ) for( const label f : all[i].faces ) all[i].before.push_back(measure(f, true));

        // Again some times, as the neighbours go too. Columns without a cell in common go at the same time, in sets that do
        // not depend on the number of threads.
        std::vector<label> taken(round.size(), -1);
        label set = 0;
        for( label turn = 0; turn < 6; ++turn )
        {
            std::vector<label> todo;
            for( label i = 0; i < label(all.size()); ++i ) if( all[i].done < 1 ) todo.push_back(i);
            label nMoved = 0;
            while( todo.size() )
            {
                std::vector<label> now, later;
                ++set;
                for( const label i : todo )
                {
                    bool open = true;
                    for( const label c : all[i].reach ) if( taken[number_[c]] == set ) { open = false; break; }
                    if( !open ) { later.push_back(i); continue; }
                    for( const label c : all[i].reach ) taken[number_[c]] = set;
                    now.push_back(i);
                }
                # ifdef USE_OMP
                # pragma omp parallel for schedule(dynamic, 4) reduction(+ : nMoved) if( now.size() > 16 )
                # endif
                for( label k = 0; k < label(now.size()); ++k )
                {
                    column& c = all[now[k]];
                    bool good = false;
                    for( const scalar part : {1.0, 0.75, 0.5, 0.25} )
                    {
                        const scalar at = part < 1 ? c.done + part*(1 - c.done) : 1;
                        place(c, at);
                        for( const label d : c.cells ) measureCell(d);
                        good = true;
                        for( size_t i = 0; i < c.faces.size() && good; ++i )
                        {
                            const state is = measure(c.faces[i], true), &was = c.before[i];
                            good = (!is.invalid || was.invalid) && (!is.bad || was.bad)
                                && is.skew <= max(float(skewness), was.skew) && is.angle <= max(float(nonOrtho), was.angle)
                                && is.weight >= min(0.05f, was.weight);
                        }
                        if( good ) { c.done = at; ++nMoved; break; }
                    }
                    if( good ) continue;
                    place(c, c.done);
                    for( const label d : c.cells ) measureCell(d);
                }
                todo.swap(later);
            }
            if( !nMoved ) break;
        }
        for( const column& c : all )
        {
            if( c.done <= 0 ) continue;
            ++(c.done < 1 ? nPart : nBack);
            moved.push_back(stack{c.points[0].first, {}});
            for( size_t i = 0; i < c.points.size(); ++i ) moved.back().was.emplace_back(c.points[i].first, c.from[i]);
        }
        if( moved.size() ) mesh_.clearAddressingData();
    }
};
} // End namespace Foam

#endif
