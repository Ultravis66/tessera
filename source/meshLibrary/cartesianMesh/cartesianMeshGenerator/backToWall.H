// Copyright (C) 2026 Mitchell Stolk
// SPDX-License-Identifier: GPL-3.0-or-later
// Wall points that the untangling took off the surface go back onto it: a point of one patch to the nearest place of that
// patch, a point between two patches to the line where they meet. All at once and all the way; where a face or a cell
// becomes worse than it may be, the points round it stay where they were. (They used to go back by five steps of 2
// percent, a tenth of the way.)
#ifndef backToWall_H
#define backToWall_H

#include "parallelLists.H"
#include "localFaceQuality.H"
#include "polyMeshGenAddressing.H"
#include "polyMeshGenModifier.H"
#include "wallPoints.H"
#include <algorithm>
#include <utility>
#include <vector>

namespace Foam
{
//- the cells and faces round some points of the mesh, measured again when the points move
class roundPoints
{
protected:

    struct state { bool invalid = false, bad = false; float skew = 0, angle = 0, weight = 0.5; };

    polyMeshGen& mesh_;
    pointField& pts_;
    const faceListPMG& faces_;
    const cellListPMG& cells_;
    const labelList& own_;
    const labelList& nei_;
    const VRWGraph& cellsAt_;
    const label nInternal_;
    std::vector<point> centres_;
    std::vector<scalar> volumes_;
    std::vector<label> number_;         // of each cell in centres_, -1: not measured

    static void unique(std::vector<label>& v) { std::sort(v.begin(), v.end()); v.erase(std::unique(v.begin(), v.end()), v.end()); }

    //- the cells round the points given
    std::vector<label> cellsOf(const std::vector<label>& points) const
    {
        std::vector<label> cs;
        for( const label p : points ) forAllRow(cellsAt_, p, i) cs.push_back(cellsAt_(p, i));
        unique(cs);
        return cs;
    }

    std::vector<label> facesOf(const std::vector<label>& cs) const
    {
        std::vector<label> fs;
        for( const label c : cs ) for( const label f : cells_[c] ) fs.push_back(f);
        unique(fs);
        return fs;
    }

    void measureCells(const std::vector<label>& cs)
    {
        # ifdef USE_OMP
        # pragma omp parallel for schedule(dynamic, 256) if( cs.size() > 512 )
        # endif
        for( label i = 0; i < label(cs.size()); ++i ) measureCell(cs[i]);
    }

    void measureCell(const label c)
    {
        point guess(vector::zero), sum(vector::zero);
        for( const label f : cells_[c] ) guess += faces_[f].centre(pts_);
        guess /= cells_[c].size();
        scalar volume = 0;
        for( const label f : cells_[c] )
        {
            const point fc = faces_[f].centre(pts_);
            const scalar x = (own_[f] == c ? 1 : -1)*(faces_[f].area(pts_) & (fc - guess));
            sum += x*(0.75*fc + 0.25*guess);
            volume += x;
        }
        centres_[number_[c]] = mag(volume) > VSMALL ? point(sum/volume) : guess;
        volumes_[number_[c]] = volume;
    }

    state measure(const label f, const bool tets = false) const
    {
        const bool internal = f < nInternal_;
        localRepair::Quality q;
        const label a = number_[own_[f]], b = internal ? number_[nei_[f]] : a;
        localRepair::checkPiece(faces_[f], pts_, centres_[a], internal ? centres_[b] : point(vector::zero), internal, q, tets);
        state s;
        s.invalid = q.invalid || !(volumes_[a] > 0) || !(volumes_[b] > 0);
        s.bad = q.bad;
        s.skew = float(q.skew);
        s.angle = float(q.angle);
        s.weight = float(q.weight);
        return s;
    }

    void measureFaces(const std::vector<label>& fs, std::vector<state>& result) const
    {
        result.resize(fs.size());
        # ifdef USE_OMP
        # pragma omp parallel for schedule(dynamic, 256) if( fs.size() > 512 )
        # endif
        for( label i = 0; i < label(fs.size()); ++i ) result[i] = measure(fs[i]);
    }

    //- numbers for the cells given, which can be measured then
    void numberCells(const std::vector<label>& round)
    {
        number_.assign(cells_.size(), -1);
        for( size_t i = 0; i < round.size(); ++i ) number_[round[i]] = label(i);
        centres_.resize(round.size());
        volumes_.resize(round.size());
    }

    explicit roundPoints(polyMeshGen& mesh)
    :
        mesh_(mesh),
        pts_(polyMeshGenModifier(mesh).pointsAccess()),
        faces_(mesh.faces()),
        cells_(mesh.cells()),
        own_(mesh.owner()),
        nei_(mesh.neighbour()),
        cellsAt_(mesh.addressingData().pointCells()),
        nInternal_(mesh.nInternalFaces())
    {}
};

class backToWall : roundPoints
{
public:

    label nAsked = 0, nBack = 0;    // points off the wall, and those that are back
    scalar farthest = 0;            // the distance the farthest one was off, in its grid cells
    std::vector<std::pair<point, point>> left;  // where those are that stayed, and where they belong

    backToWall(polyMeshGen& mesh, const meshOctree& octree, const scalar skewness, const scalar nonOrtho)
    :
        roundPoints(mesh)
    {
        const wallPoints wall(mesh, octree);
        struct job { label p; point from, to; scalar d; };
        std::vector<job> jobs;
        gatherInOrder<job>(label(wall.number.size()), jobs, [&](const label p, std::vector<job>& mine)
        {
            point to;
            if( wall.number[p] < 0 || !wall.nearest(p, pts_[p], to) ) return;
            const label leaf = octree.findLeafContainingVertex(pts_[p]);
            if( leaf < 0 ) return;
            const scalar h = octree.returnLeaf(leaf).size(octree.rootBox()), d = mag(to - pts_[p]);
            // (farther than that is another wall)
            if( d > 1e-3*h && d < 3*h ) mine.push_back(job{p, pts_[p], to, d/h});
        });
        nAsked = label(jobs.size());
        if( jobs.empty() ) return;

        std::vector<label> asked;
        for( const job& j : jobs ) { asked.push_back(j.p); farthest = max(farthest, j.d); }
        const std::vector<label> cs = cellsOf(asked), fs = facesOf(cs);
        std::vector<label> round;
        for( const label f : fs ) { round.push_back(own_[f]); if( f < nInternal_ ) round.push_back(nei_[f]); }
        unique(round);
        numberCells(round);
        measureCells(round);
        std::vector<state> before;
        measureFaces(fs, before);

        // of each point its job, and whether it goes
        std::vector<label> jobOf(pts_.size(), -1);
        for( size_t i = 0; i < jobs.size(); ++i ) jobOf[jobs[i].p] = label(i);
        std::vector<char> goes(jobs.size(), 1);
        std::vector<label> changed(asked);
        bool good = false;
        for( label pass = 0; !good; ++pass )       // (ends: every pass but the last takes a point out)
        {
            for( const label p : changed )
            {
                const job& j = jobs[jobOf[p]];
                pts_[p] = goes[jobOf[p]] ? j.to : j.from;
            }
            const std::vector<label> cells = pass ? cellsOf(changed) : cs, faces = pass ? facesOf(cells) : fs;
            measureCells(cells);
            std::vector<state> now;
            measureFaces(faces, now);
            std::vector<label> stay;
            for( size_t i = 0; i < faces.size(); ++i )
            {
                const label f = faces[i];
                const state& was = before[std::lower_bound(fs.begin(), fs.end(), f) - fs.begin()];
                const state& is = now[i];
                if( is.invalid ? was.invalid : is.skew <= max(float(skewness), was.skew) && is.angle <= max(float(nonOrtho), was.angle) )
                    continue;
                const auto add = [&](const label c)
                {
                    for( const label g : cells_[c] ) for( const label v : faces_[g] )
                        if( jobOf[v] >= 0 && goes[jobOf[v]] ) stay.push_back(v);
                };
                add(own_[f]);
                if( f < nInternal_ ) add(nei_[f]);
            }
            unique(stay);
            for( const label p : stay ) goes[jobOf[p]] = 0;
            good = stay.empty();
            changed.swap(stay);
        }
        nBack = label(std::count(goes.begin(), goes.end(), char(1)));
        for( size_t i = 0; i < jobs.size(); ++i ) if( !goes[i] ) left.emplace_back(jobs[i].from, jobs[i].to);
        mesh_.clearAddressingData();
    }
};
} // End namespace Foam

#endif
