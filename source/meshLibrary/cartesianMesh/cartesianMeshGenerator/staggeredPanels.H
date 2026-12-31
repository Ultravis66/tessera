/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/
#ifndef staggeredPanels_H
#define staggeredPanels_H

#include "face.H"
#include "pointField.H"
#include <vector>

namespace Foam
{
namespace localRepair
{
// A layer stop with two opposed subdivided rails. Leave the entire
// perimeter alone. One pivot on a rail sees the opposite rail; the
// two end panels each retain only one run of collinear vertices.
// At most six layouts, regardless of the number of layer rows.
template<class Accept>
bool staggeredPanels(const face& g,const pointField& x,Accept accept)
{
    const label n=g.size();
    if( n<8 || n>32 || n%2 ) return false;
    label corner[4], count=0;
    forAll(g,i)
    {
        const vector a=x[g[i]]-x[g.prevLabel(i)], b=x[g.nextLabel(i)]-x[g[i]];
        const scalar l=mag(a)*mag(b);
        if( !(l>VSMALL) ) return false;
        if( (a&b)>=(1-1e-11)*l ) continue;
        if( count>=4 ) return false;
        corner[count++]=i;
    }
    if( count!=4 ) return false;
    const label rows=n/2-1;
    for( label c=0; c<4; ++c )
    {
        const label start=corner[c];
        auto pos=[&](label d){return (corner[(c+d)%4]+n-start)%n;};
        if( pos(1)!=rows || pos(2)!=rows+1 || pos(3)!=n-1 ) continue;
        auto at=[&](label i){return g[(start+i)%n];};
        const point& a=x[at(rows+1)];
        const point& b=x[at(n-1)];
        label seen[3], used=0;
        for( scalar u:{0.5,1.0/3,2.0/3} )
        {
            const point target=a+u*(b-a);
            scalar best=GREAT;
            label mid=-1;
            for( label j=rows+2; j<n-1; ++j )
            {
                const scalar d=magSqr(x[at(j)]-target);
                if( d<best ) { best=d; mid=j; }
            }
            bool skip=mid<0;
            for( label j=0; j<used; ++j ) skip|=mid==seen[j];
            if( skip ) continue;
            seen[used++]=mid;
            std::vector<face> parts{face(rows+2),face(mid-rows+1),face(n-mid+1)};
            for( label j=0; j<=rows; ++j ) parts[0][j]=at(j);
            parts[0][rows+1]=at(mid);
            forAll(parts[1],j) parts[1][j]=at(rows+j);
            forAll(parts[2],j) parts[2][j]=at(mid+j);
            if( accept(parts,at(0),at(rows),at(mid)) ) return true;
        }
    }
    return false;
}
}
}
#endif
