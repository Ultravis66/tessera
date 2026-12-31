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
    How far it is from a point on a wall of the mesh across the fluid to the
    next wall. Layers of the thickness asked for do not fit into a gap or a
    wedge narrower than the stacks of its walls (layerCellRows).

\*---------------------------------------------------------------------------*/

#ifndef roomAhead_H
#define roomAhead_H

#include "cellBoxTree.H"
#include "polyMeshGen.H"
#include "threadBudget.H"

#include <memory>

namespace Foam
{

class roomAhead
{
    //- three corners a triangle
    std::vector<point> corner_;
    //- unit normals, into the fluid
    std::vector<vector> normal_;
    cellBoxTree::grid grid_;
    std::unique_ptr<cellBoxTree> tree_;
    scalar tol_ = 0;

public:

    //- The faces of the patches marked in take. reach: about how far will be looked
    roomAhead(const polyMeshGen& mesh, const std::vector<char>& take, const scalar reach)
    {
        const PtrList<boundaryPatch>& bnd = mesh.boundaries();
        const faceListPMG& faces = mesh.faces();
        const pointFieldPMG& points = mesh.points();
        std::vector<label> walls;
        forAll(bnd, p)
            if( take[p] ) for( label i = 0; i < bnd[p].patchSize(); ++i ) walls.push_back(bnd[p].patchStart() + i);
        std::vector<label> first(walls.size() + 1, 0);
        for( size_t i = 0; i < walls.size(); ++i )
        {
            const label n = faces[walls[i]].size();
            first[i + 1] = first[i] + (n == 3 ? 1 : n);
        }
        const label nTris = first.back();
        corner_.resize(3*size_t(nTris));
        normal_.resize(nTris);
        std::vector<cellBoxTree::box> boxes(nTris);
        scalar edges = 0, far = 0;
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static) reduction(+ : edges) reduction(max : far)
        # endif
        for( label i = 0; i < label(walls.size()); ++i )
        {
            const face& f = faces[walls[i]];
            point mid(vector::zero);
            forAll(f, k) mid += points[f[k]];
            mid /= scalar(f.size());
            for( label t = first[i]; t < first[i + 1]; ++t )
            {
                const label k = t - first[i];
                point* c = &corner_[3*size_t(t)];
                c[0] = points[f[k]];
                c[1] = points[f.nextLabel(k)];
                c[2] = f.size() == 3 ? points[f[2]] : mid;
                // (a face of the boundary points out of the mesh)
                const vector a = (c[2] - c[0]) ^ (c[1] - c[0]);
                normal_[t] = a/max(mag(a), VSMALL);
                edges += mag(c[1] - c[0]);
                far = max(far, cmptMax(cmptMag(c[0])));
            }
        }
        tol_ = 1e-9*far + VSMALL;
        // (the size of the bins decides nothing but the speed)
        grid_.h = max(max(reach, edges/max(nTris, label(1))), VSMALL);
        const auto bounds = [this](const label t, point& lo, point& hi)
        {
            const point* c = &corner_[3*size_t(t)];
            lo = min(c[0], min(c[1], c[2]));
            hi = max(c[0], max(c[1], c[2]));
        };
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static)
        # endif
        for( label t = 0; t < nTris; ++t )
        {
            point lo, hi;
            bounds(t, lo, hi);
            for( direction d = 0; d < 3; ++d ) { boxes[t].lo[d] = grid_.ix(lo[d]); boxes[t].hi[d] = grid_.ix(hi[d]); }
        }
        tree_.reset(new cellBoxTree(boxes, normal_, bounds));
    }

    //- From the wall point x, where the wall's normal into the fluid is n, to the nearest wall across the fluid: one that
    //- faces back, and lies ahead. Within 45 degrees of parallel its distance counts as it is, and from there on for more
    //- and more: at 60 degrees the two walls are a corner, not a gap. GREAT: none within reach.
    scalar operator()(const point& x, const vector& n, const scalar reach) const
    {
        scalar best = reach;
        bool found = false;
        const long r = long(std::ceil(reach/grid_.h));
        cellBoxTree::box range;
        for( direction d = 0; d < 3; ++d ) { range.lo[d] = grid_.ix(x[d]) - r; range.hi[d] = grid_.ix(x[d]) + r; }
        const auto bound = [&](const cellBoxTree::node& b) -> scalar
        {
            const scalar back =
                (n.x() >= 0 ? b.nLo.x() : b.nHi.x())*n.x()
              + (n.y() >= 0 ? b.nLo.y() : b.nHi.y())*n.y()
              + (n.z() >= 0 ? b.nLo.z() : b.nHi.z())*n.z();
            if( back > -0.5 ) return VGREAT;
            scalar s = 0, hi = 0;
            for( direction d = 0; d < 3; ++d )
            {
                const scalar a = b.pLo[d] - tol_ - x[d], z = b.pHi[d] + tol_ - x[d];
                s += sqr(max(max(a, -z), scalar(0)));
                hi += max(n[d]*a, n[d]*z);
            }
            if( hi < 0 ) return VGREAT;
            return std::sqrt(s)*(1 - 1e-9);
        };
        tree_->forNear(range, bound, best, [&](const label t)
        {
            const scalar back = normal_[t] & n;
            if( back > -0.5 ) return;
            const point* c = &corner_[3*size_t(t)];
            const vector d = closestOnTriangle(x, c[0], c[1], c[2]) - x;
            const scalar way = mag(d);
            if( way <= tol_ || (d & n) < 0.499*way || (d & normal_[t]) > -0.499*way ) return;
            const scalar counts = back <= -0.7071 ? way : way*0.2071/max(-0.5 - back, scalar(1e-6));
            if( counts < best ) { best = counts; found = true; }
        });
        return found ? best : GREAT;
    }
};

} // End namespace Foam

#endif
