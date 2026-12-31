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

Description
    The walls of a surface whose fluid side is known, to be asked for the one
    ahead of a point across the fluid (narrowGaps).

\*---------------------------------------------------------------------------*/

#ifndef wallsAhead_H
#define wallsAhead_H

#include "narrowGaps.H"
#include "cellBoxTree.H"
#include "triSurf.H"
#include "threadBudget.H"

#include <algorithm>
#include <cmath>
#include <vector>

namespace Foam
{

// The triangles whose fluid side is known, to be asked for the nearest one
// that faces a point across the fluid
class wallsAhead
{
    const triSurf& surf_;
    const pointField& pts_;
    const narrowGaps::sides& sides_;
    std::vector<label> tri_;
    std::vector<vector> normal_;        // unit, into the fluid
    cellBoxTree::grid grid_;
    cellBoxTree* tree_ = nullptr;
    scalar tol_ = 0;

public:

    wallsAhead(const triSurf& surf, const narrowGaps::sides& s, const std::vector<char>& take, const scalar reach)
    :
        surf_(surf), pts_(surf.points()), sides_(s)
    {
        forAll(surf, t) if( take[t] && s.fluid[t] ) tri_.push_back(t);
        const label n = label(tri_.size());
        normal_.resize(n);
        std::vector<cellBoxTree::box> boxes(n);
        scalar edges = 0;
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static) reduction(+ : edges) if( n >= 512 )
        # endif
        for( label i = 0; i < n; ++i ) edges += mag(pts_[surf[tri_[i]][1]] - pts_[surf[tri_[i]][0]]);
        // (the size of the bins decides nothing but the speed: the last bits of the sum do not matter)
        grid_.h = max(max(reach, edges/max(n, label(1))), VSMALL);
        const auto bounds = [&](const label i, point& lo, point& hi)
        {
            const labelledTri& t = surf_[tri_[i]];
            lo = min(pts_[t[0]], min(pts_[t[1]], pts_[t[2]]));
            hi = max(pts_[t[0]], max(pts_[t[1]], pts_[t[2]]));
        };
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static) if( n >= 512 )
        # endif
        for( label i = 0; i < n; ++i )
        {
            const labelledTri& t = surf_[tri_[i]];
            const vector a = (pts_[t[1]] - pts_[t[0]]) ^ (pts_[t[2]] - pts_[t[0]]);
            normal_[i] = scalar(s.fluid[tri_[i]])*a/max(mag(a), VSMALL);
            point lo, hi;
            bounds(i, lo, hi);
            for( direction d = 0; d < 3; ++d ) { boxes[i].lo[d] = grid_.ix(lo[d]); boxes[i].hi[d] = grid_.ix(hi[d]); }
        }
        scalar far = 0;
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static) reduction(max : far)
        # endif
        forAll(pts_, i) far = max(far, cmptMax(cmptMag(pts_[i])));
        tol_ = 1e-9*far + VSMALL;
        tree_ = new cellBoxTree(boxes, normal_, bounds);
    }
    ~wallsAhead() { delete tree_; }
    wallsAhead(const wallsAhead&) = delete;
    void operator=(const wallsAhead&) = delete;

    label size() const { return label(tri_.size()); }
    const vector& normalOf(const label i) const { return normal_[i]; }
    label triangle(const label i) const { return tri_[i]; }
    //- Two walls closer than this lie on each other
    scalar onEachOther() const { return 10*tol_; }

    //- The nearest triangle across the fluid from x, where the wall's normal into the fluid is n: within reach,
    //- facing back within some 25 degrees, and ahead of x within 45. touching: one that x lies on counts as well,
    //- and then not on the piece x belongs to. slanted: facing back within 60 degrees, and ahead within 60 as well.
    //- Returns the index (normalOf, triangle) or -1.
    label ahead(const point& x, const vector& n, const scalar reach, const label piece, const bool touching, point& at, const bool slanted = false) const
    {
        const scalar along = slanted ? -0.5 : -0.9, front = slanted ? 0.499 : 0.7;
        scalar best = sqr(reach);
        label found = -1;
        const long r = long(std::ceil(reach/grid_.h));
        cellBoxTree::box range;
        for( direction d = 0; d < 3; ++d ) { range.lo[d] = grid_.ix(x[d]) - r; range.hi[d] = grid_.ix(x[d]) + r; }
        const scalar slack = touching ? 10*tol_ : 0;
        const auto bound = [&](const cellBoxTree::node& b) -> scalar
        {
            const scalar back =
                (n.x() >= 0 ? b.nLo.x() : b.nHi.x())*n.x()
              + (n.y() >= 0 ? b.nLo.y() : b.nHi.y())*n.y()
              + (n.z() >= 0 ? b.nLo.z() : b.nHi.z())*n.z();
            if( back > along ) return VGREAT;
            scalar s = 0, hi = 0;
            for( direction d = 0; d < 3; ++d )
            {
                const scalar a = b.pLo[d] - tol_ - x[d], z = b.pHi[d] + tol_ - x[d];
                s += sqr(max(max(a, -z), scalar(0)));
                hi += max(n[d]*a, n[d]*z);
            }
            // (nothing of it ahead)
            if( hi < -slack ) return VGREAT;
            return s*(1 - 1e-9);
        };
        tree_->forNear(range, bound, best, [&](const label i)
        {
            if( (normal_[i] & n) > along ) return;
            const label t = tri_[i];
            if( touching && sides_.piece[t] == piece ) return;
            const point q = closestOnTriangle(x, pts_[surf_[t][0]], pts_[surf_[t][1]], pts_[surf_[t][2]]);
            const vector d = q - x;
            const scalar d2 = magSqr(d);
            // (of two as near, a triangle and its neighbour at their edge, the one with the lower number: the
            // same whatever the order they come in)
            if( d2 > best || (d2 == best && found >= 0 && i > found) ) return;
            if( d2 <= sqr(slack) ) { if( !touching ) return; }
            else if( (d & n) < front*std::sqrt(d2) || (d & normal_[i]) > -front*std::sqrt(d2) ) return;
            else if( !touching && d2 <= sqr(tol_) ) return;
            best = d2; found = i; at = q;
        });
        return found;
    }

    //- The first triangle that the way from x along d (a unit vector) comes to, within most: one that faces back
    //- (into: true), or one passed from behind. Returns the index or -1, and the length of the way.
    label along(const point& x, const vector& d, const scalar most, const bool into, scalar& length) const
    {
        const point y = x + most*d;
        cellBoxTree::box range;
        for( direction k = 0; k < 3; ++k ) { range.lo[k] = grid_.ix(min(x[k], y[k])); range.hi[k] = grid_.ix(max(x[k], y[k])); }
        scalar best = most;
        label found = -1;
        const auto bound = [&](const cellBoxTree::node& b) -> scalar
        {
            scalar lo = 0, hi = best;
            for( direction k = 0; k < 3; ++k )
            {
                const scalar a = b.pLo[k] - tol_ - x[k], z = b.pHi[k] + tol_ - x[k];
                if( mag(d[k]) < 1e-12 ) { if( a > 0 || z < 0 ) return VGREAT; continue; }
                const scalar s = a/d[k], e = z/d[k];
                lo = max(lo, min(s, e)); hi = min(hi, max(s, e));
            }
            return lo > hi ? VGREAT : lo;
        };
        tree_->forNear(range, bound, best, [&](const label i)
        {
            const scalar back = normal_[i] & d;
            if( into ? back > -1e-3 : back < 1e-3 ) return;
            const labelledTri& t = surf_[tri_[i]];
            const vector e1 = pts_[t[1]] - pts_[t[0]], e2 = pts_[t[2]] - pts_[t[0]], pv = d ^ e2, tv = x - pts_[t[0]];
            const scalar det = e1 & pv;
            if( mag(det) <= 1e-14*mag(e1)*mag(e2) ) return;
            const scalar u = (tv & pv)/det;
            if( u < -1e-7 || u > 1 + 1e-7 ) return;
            const vector qv = tv ^ e1;
            const scalar v = (d & qv)/det;
            if( v < -1e-7 || u + v > 1 + 1e-7 ) return;
            const scalar s = (e2 & qv)/det;
            if( s < -tol_ || s > best || (s == best && found >= 0 && i > found) ) return;
            best = s; found = i;
        });
        length = max(best, scalar(0));
        return found;
    }
};

inline point centreOf(const triSurf& s, const label t)
{
    const pointField& p = s.points();
    return (p[s[t][0]] + p[s[t][1]] + p[s[t][2]])/3.0;
}

} // End namespace Foam

#endif
