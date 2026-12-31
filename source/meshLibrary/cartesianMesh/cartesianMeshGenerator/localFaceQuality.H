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

#ifndef tesseraLocalFaceQuality_H
#define tesseraLocalFaceQuality_H

#include "tetSide.H"
#include "face.H"
#include <cmath>

namespace Foam
{
namespace localRepair
{
// Accumulate the worst metrics across the parts of an original face.
struct Quality
{
    scalar skew = 0;
    scalar weight = 0.5;
    scalar angle = 0;
    scalar distance = 0;
    bool bad = false;
    bool invalid = false;
};

// Test the same face-centre triangles and common base on a proposed
// cut polygon as on a stored mesh face. Vertex order is outward from o.
template<class Ring, class Points>
inline bool decomposes
(
    const Ring& g, const Points& pts, const point& fc,
    const point& o, const point& n, const bool internal
)
{
    const label count=g.size();
    if( count<3 ) return false;
    auto visible = [&](const point& x, const point& y, const point& z)
    {
        return tetSide(o,x,y,z) > 0 && (!internal || tetSide(n,x,z,y) > 0);
    };
    for( label i=0; i<count; ++i )
        if( !visible(pts[g[i]],pts[g[(i+1)%count]],fc) ) return false;
    for( label i=0; i<count; ++i )
    {
        bool good = true;
        for( label j=1; j+1<count; ++j )
            if( !visible(pts[g[i]], pts[g[(i+j)%count]], pts[g[(i+j+1)%count]]) )
            { good = false; break; }
        if( good ) return true;
    }
    return false;
}

inline void checkPiece
(
    const face& g, const pointField& pts,
    const point& o, const point& n, const bool internal, Quality& q,
    const bool testDecomposition=true
)
{
    const point fc = g.centre(pts);
    const vector area = g.area(pts);
    const scalar a = area & (fc - o), b = area & (n - fc);
    // (the area's square may underflow to nothing where the area itself is not)
    if( !(a > VSMALL) || (internal && !(b > VSMALL)) || !(magSqr(area) > VSMALL) )
    {
        q.invalid = true;
        return;
    }
    const vector normal = area/mag(area);
    const vector d = internal ? n-o : normal*(normal & (fc-o));
    if( internal )
    {
        q.weight = Foam::min(q.weight, Foam::min(a,b)/(a+b));
        const scalar cosine = (d & normal)/(mag(d) + VSMALL);
        q.angle = Foam::max(q.angle, Foam::acos(Foam::min(cosine,scalar(1)))*180/M_PI);
    }
    else q.distance = mag(d);
    const scalar along = area & d;
    if( !(along > VSMALL) || !(magSqr(d) > VSMALL) )
    {
        q.invalid = true;
        return;
    }
    const vector skew = (fc-o) - (a/along)*d;
    const vector dir = skew/(mag(skew) + VSMALL);
    scalar width = (internal ? 0.2 : 0.4)*mag(d);
    for( label v : g ) width = Foam::max(width, mag(dir & (pts[v]-fc)));
    q.skew = Foam::max(q.skew, mag(skew)/(width + VSMALL));
    if( !(std::isfinite(q.skew) && std::isfinite(q.angle) && q.weight > 0) )
        q.invalid = true;
    // Only a metric derivative can omit the tetrahedron test. All
    // acceptance checks, including the next actual iterate, keep it.
    if( testDecomposition ) q.bad |= !decomposes(g,pts,fc,o,n,internal);
}
} // End namespace localRepair
} // End namespace Foam

#endif
