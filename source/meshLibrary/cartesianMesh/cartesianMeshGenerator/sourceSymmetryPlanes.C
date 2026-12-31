/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/

#include "sourceSymmetryPlanes.H"
#include "polyMeshGen.H"
#include "triSurf.H"
#include <limits>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace Foam
{
void sourceSymmetryPlanes::fit(const triSurf& surf, const wordList& destinations)
{
    planes_.clear();
    if( destinations.empty() ) return;
    const pointField& vertices = surf.points();
    forAll(surf, t)
    {
        const labelledTri& tri = surf[t];
        const word& name = destinations[tri.region()];
        if( name.empty() ) continue;
        sourcePlane& p = planes_[name];
        const vector area = (vertices[tri[1]] - vertices[tri[0]])
                          ^ (vertices[tri[2]] - vertices[tri[0]]);
        if( mag(area) > p.largest )
        {
            p.largest = mag(area);
            p.origin = vertices[tri[0]];
            p.normal = area/p.largest;
        }
    }
    forAll(surf, t)
    {
        const labelledTri& tri = surf[t];
        const word& name = destinations[tri.region()];
        if( name.empty() ) continue;
        sourcePlane& p = planes_[name];
        for( label k = 0; k < 3; ++k )
        {
            const vector d = vertices[tri[k]] - p.origin;
            p.span = max(p.span, mag(d));
            p.residual = max(p.residual, mag(d & p.normal));
        }
    }
}

bool sourceSymmetryPlanes::apply(polyMeshGen& mesh, const bool exact) const
{
    const auto& boundaries = mesh.boundaries();
    // Each shared vertex has to satisfy all incident planes. Orthogonalise
    // their normals so imposing the next equation preserves the previous ones.
    std::map<label, std::vector<const sourcePlane*>> incident;
    forAll(boundaries, b)
    {
        const auto& patch = boundaries[b];
        if( patch.patchType() != "symmetryPlane" || !patch.patchSize() ) continue;
        const auto it = planes_.find(patch.patchName());
        if( !single(patch.patchName()) )
            throw std::runtime_error("No single input plane for symmetryPlane " + std::string(patch.patchName()));
        const sourcePlane& plane = it->second;
        for( label f = patch.patchStart(); f < patch.patchStart()+patch.patchSize(); ++f )
            for( const label v : mesh.faces()[f] )
            {
                auto& at = incident[v];
                if( at.empty() || at.back() != &plane ) at.push_back(&plane);
            }
    }
    auto& points = mesh.points();
    label moved = 0, nudged = 0, nApart = 0;
    point apart = vector::zero;
    std::vector<const sourcePlane*> between;
    scalar maxMove = 0;
    for( const auto& entry : incident )
    {
        const label v = entry.first;
        point candidate = points[v];
        vector basis[3];
        label rank = 0;
        scalar roundoff = 0;
        for( const auto p : entry.second )
        {
            roundoff = max(roundoff, 64*std::numeric_limits<scalar>::epsilon()
                *max(p->span, mag(p->origin)));
            vector direction = p->normal;
            for( label i = 0; i < rank; ++i ) direction -= (basis[i] & direction)*basis[i];
            const scalar length = mag(direction);
            if( rank == 3 || length < 1e-8 ) continue;
            direction /= length;
            candidate -= direction*(((candidate-p->origin) & p->normal)/length);
            basis[rank++] = direction;
        }
        bool meets = true;
        for( const auto p : entry.second )
            if( mag((candidate-p->origin) & p->normal) > max(roundoff, 2*p->residual) ) meets = false;
        if( !meets )
        {
            if( !nApart++ ) { apart = points[v]; between = entry.second; }
            continue;
        }
        const scalar distance = mag(candidate-points[v]);
        if( distance == 0 || (distance <= roundoff && !exact) ) continue;
        // Before writing (exact), a point off its plane by less than the
        // round-off bound is put onto it as well, but not counted as moved
        // (callers keep a mesh that only needed these). Left 1e-11 off, it
        // tilted a tiny trailing-edge face of a turned NACA 0012 slab in a
        // 500-chord disk by 4e-7, and OpenFOAM refuses a symmetryPlane whose
        // face normals differ by more than 3e-8. Only before writing: done
        // in every pass, it changed the repairs after it (max
        // non-orthogonality 81 -> 88 degrees on that slab).
        points[v] = candidate;
        if( distance <= roundoff )
        {
            ++nudged;
            continue;
        }
        ++moved;
        maxMove = max(maxMove, distance);
    }
    if( nApart )
    {
        // (two sides of a slab, parallel: the mesh is less than a cell wide there, and a face of one side runs to the
        // other)
        std::ostringstream os;
        os << nApart << (nApart == 1 ? " mesh point lies" : " mesh points lie") << " on symmetry planes that do not meet there (";
        for( size_t i = 0; i < between.size(); ++i )
            for( const auto& p : planes_ )
                if( &p.second == between[i] ) os << (i ? ", " : "") << std::string(p.first);
        os << "), the first at (" << apart.x() << ' ' << apart.y() << ' ' << apart.z() << "): the mesh does not keep the"
           << " planes apart. Use cells of a third of the distance between them or less there, or cut cells, or a wider slab";
        throw std::runtime_error(os.str());
    }
    if( moved || nudged )
        mesh.clearAddressingData();
    if( moved )
        Info<< "Symmetry planes: restored " << moved << " points to the input planes; maximum movement "
            << maxMove << endl;
    if( nudged )
        Info<< "Symmetry planes: put " << nudged << " points within round-off of an input plane exactly onto it" << endl;
    return moved != 0 || nudged != 0;
}

}
