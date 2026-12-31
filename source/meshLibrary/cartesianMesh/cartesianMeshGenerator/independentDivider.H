/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/
// Included with Trial. Join three fans with three bridge triangles and
// an inner triangle. Every outer edge is used once. Each interior edge
// occurs in opposite directions twice. Only the three hubs may move.
template<class Accept>
bool independentDivider
(
    const face& rim,pointField& x,label first,const point& a,const point& b,
    Accept accept
)
{
    const label n=rim.size();
    if( n<4 || n>20 || x.size()<first+3 ) return false;
    const point centre=rim.centre(x);
    const vector normal=rim.normal(x);
    if( !((normal&(b-a))>VSMALL) ) return false;
    const scalar span=Foam::sqrt(mag(rim.area(x)));
    // Exclude self-crossing projected rims before triangulating. A simple
    // star-shaped polygon turns through precisely one revolution.
    scalar turn=0;
    forAll(rim,i)
    {
        vector u=x[rim[i]]-centre,v=x[rim.nextLabel(i)]-centre;
        u-=(u&normal)*normal; v-=(v&normal)*normal;
        const scalar cross=(u^v)&normal;
        if( !(cross>0) ) return false;
        turn+=std::atan2(cross,u&v);
    }
    if( !(turn<7) ) return false;
    std::vector<face> pieces(n+4,face(3));
    auto triangle=[&](label k,label u,label v,label w)
    {
        pieces[k][0]=u; pieces[k][1]=v; pieces[k][2]=w;
    };
    triangle(n+3,first,first+1,first+2);
    for( label start=0; start<(n%3 ? n : n/3); ++start )
    {
        point spoke[3];
        for( label j=0; j<3; ++j )
        {
            const label low=n*j/3, high=n*(j+1)/3;
            vector sum=Zero;
            scalar length=0;
            for( label k=low; k<high; ++k )
            {
                const label u=rim[(start+k)%n],v=rim[(start+k+1)%n];
                triangle(k,u,v,first+j);
                const scalar w=mag(x[v]-x[u]);
                sum+=w*0.5*(x[u]+x[v]);
                length+=w;
            }
            spoke[j]=sum/length;
            triangle(n+j,first+j,rim[(start+high)%n],first+(j+1)%3);
        }
        for( scalar w:{0.55,0.30,0.77} )
        {
            for( label j=0; j<3; ++j ) x[first+j]=centre+w*(spoke[j]-centre);
            // Project each mobile vertex into the half spaces of its
            // incident tetrahedra. Re-evaluate planes after each move.
            // Test actual replacement centres and adjacent cells in accept.
            for( label pass=0; pass<5; ++pass )
            {
                bool moved=false;
                for( const face& g:pieces ) forAll(g,i)
                {
                    if( g[i]<first ) continue;
                    point& q=x[g[i]];
                    const point& y=x[g.nextLabel(i)];
                    const point& z=x[g.prevLabel(i)];
                    for( const vector d:{(y-a)^(z-a),(z-b)^(y-b)} )
                    {
                        const scalar m=mag(d);
                        if( !(m>VSMALL) ) continue;
                        const scalar gap=0.002*span-((q-y)&d)/m;
                        if( gap<=1e-9*span ) continue;
                        q+=(gap/m)*d;
                        moved=true;
                    }
                }
                if( !moved ) break;
            }
            bool valid=true;
            for( const face& g:pieces )
            {
                const vector area=g.area(x);
                if( !((area&normal)>1e-8*sqr(span) && (area&(x[g[0]]-a))>0
                    && (area&(b-x[g[0]]))>0) ) { valid=false; break; }
            }
            if( valid && accept(pieces) ) return true;
        }
    }
    return false;
}
