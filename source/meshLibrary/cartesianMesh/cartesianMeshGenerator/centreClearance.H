/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/
#ifndef tesseraCentreClearance_H
#define tesseraCentreClearance_H

#include "point.H"
#include <vector>
#include <cmath>

namespace Foam
{
namespace localRepair
{
// The inexpensive construction test uses the actual volume centres.
// A common base must see both sides. Testing each side independently
// can pick opposite diagonals of a saddle. X(i) follows owner winding.
template<class Vertex>
inline bool clearAtCentres
(
    const label n, const Vertex& X, const point& fc, const point& owner,
    const point* other, const scalar margin
)
{
    auto sees=[&](const point& a,const point& b,const point& c)
    {
        const vector normal=(b-a)^(c-a);
        const scalar need=margin*mag(normal);
        return (normal&(a-owner))>need && (!other || (normal&(*other-a))>need);
    };
    if( n<3 ) return false;
    for( label i=0; i<n; ++i )
        if( !sees(X(i),X((i+1)%n),fc) ) return false;
    for( label i=0; i<n; ++i )
    {
        bool clear=true;
        for( label j=1; j+1<n && clear; ++j )
            clear=sees(X(i),X((i+j)%n),X((i+j+1)%n));
        if( clear ) return true;
    }
    return false;
}

// Find a nearby target for a coupled fit. Constraints are expressed in
// displacement from the current centre. A numerical failure only skips
// this target. The hard checks always evaluate the actual new geometry.
class centreWindow
{
    struct Plane { vector n; scalar h; };
    std::vector<Plane> planes_;
    scalar scale_;
    point origin_;

public:
    centreWindow(const point& origin, scalar scale)
    : scale_(scale), origin_(origin) {}

    bool triangle(const point& a,const point& b,const point& c,scalar sign)
    {
        vector normal=sign*((b-a)^(c-a));
        const scalar area=mag(normal);
        if( !(area>1e-13*sqr(scale_)) ) return false;
        normal/=area;
        planes_.push_back({normal,(normal&(a-origin_))-1e-7*scale_});
        return true;
    }

    bool wall(const point& fc,const vector& normal)
    {
        const scalar height=normal&(fc-origin_);
        if( !(height>0) ) return false;
        planes_.push_back({normal,0.2*height});
        planes_.push_back({-normal,0.2*height});
        return true;
    }

    // For a new wall child the reference is the old parent distance.
    // Its own plane may initially lie on the wrong side of the centre.
    bool childHeight(const point& fc,const vector& normal,scalar parent)
    {
        if( !(parent>VSMALL) ) return false;
        const scalar h=normal&(fc-origin_);
        planes_.push_back({normal,h-0.2*parent});
        planes_.push_back({-normal,1.8*parent-h});
        return true;
    }

    // Incrementally project the origin onto the intersection. A violated
    // plane reduces the problem to two dimensions. A second active plane
    // leaves a line, clipped by all previous half-spaces.
    bool target(vector& x) const
    {
        const scalar tol=1e-10*scale_;
        x=Zero;
        for( size_t i=0; i<planes_.size(); ++i )
        {
            const auto& a=planes_[i];
            if( (a.n&x)<=a.h+tol ) continue;
            x=a.n*a.h;
            for( size_t j=0; j<i; ++j )
            {
                const auto& b=planes_[j];
                if( (b.n&x)<=b.h+tol ) continue;
                vector dir=a.n^b.n;
                const scalar length=mag(dir);
                if( !(length>1e-12) ) return false;
                dir/=length;
                x=a.n*a.h+(dir^a.n)*((b.h-a.h*(a.n&b.n))/length);
                scalar low=-GREAT,high=GREAT;
                for( size_t k=0; k<j; ++k )
                {
                    const auto& c=planes_[k];
                    const scalar h=c.h-(c.n&x), slope=c.n&dir;
                    if( slope>1e-12 ) high=Foam::min(high,h/slope);
                    else if( slope< -1e-12 ) low=Foam::max(low,h/slope);
                    else if( h< -tol ) return false;
                }
                if( low>high+tol ) return false;
                x+=dir*Foam::max(low,Foam::min(scalar(0),high));
            }
        }
        for( const auto& p : planes_ ) if( !((p.n&x)<=p.h+tol) ) return false;
        return mag(x)<scale_;
    }
};
}
}
#endif
