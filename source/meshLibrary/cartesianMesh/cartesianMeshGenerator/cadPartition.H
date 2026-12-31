/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/
// Included with the compact wall repair data types. Connectivity uses
// *source indices*. Two coincident but unconnected surfaces never match.
struct CadPartition
{
    std::vector<std::pair<point,point>> segments;

    bool build
    (
        const triSurf& surface,const std::set<label>& triangles,
        const Ids& a,const Ids& b,const point& p,const point& q,scalar limit,
        const std::set<Edge>& marked
    )
    {
        segments.clear();
        const vector axis=q-p;
        const scalar length2=magSqr(axis);
        if( !(length2>VSMALL && limit>VSMALL) ) return false;
        const auto& x=surface.points();
        struct Side { label sign,from,to; vector normal; };
        std::map<Edge,std::vector<Side>> incident;
        for( label t:triangles )
        {
            const auto& g=surface[t];
            const label r=g.region();
            const bool l=std::find(a.begin(),a.end(),r)!=a.end();
            const bool h=std::find(b.begin(),b.end(),r)!=b.end();
            if( l && h ) return false;
            const vector n=g.area(x);
            for( label k=0; k<3; ++k )
            {
                const label u=g[k],v=g[(k+1)%3];
                incident[edgeKey(u,v)].push_back({l ? 1 : h ? -1 : 0,u,v,n});
            }
        }
        struct Arc { scalar low,high; label from,to; };
        std::vector<Arc> arcs;
        for( const auto& item:incident )
        {
            if( item.second.size()!=2 || marked.count(item.first) ) continue;
            const auto& l=item.second.front();
            const auto& r=item.second.back();
            if( l.sign*r.sign!=-1 || l.from!=r.to || l.to!=r.from
             || !((l.normal&r.normal)>0.985*mag(l.normal)*mag(r.normal)) ) continue;
            label u=l.from,v=l.to;
            scalar start=((x[u]-p)&axis)/length2, end=((x[v]-p)&axis)/length2;
            if( start>end ) { std::swap(start,end); std::swap(u,v); }
            if( start>=1-1e-10 || end<=1e-10 || end-start<1e-10 ) continue;
            const vector d=x[v]-x[u];
            if( sqr(axis&d)<0.94*length2*magSqr(d) ) continue;
            const scalar lo=Foam::max(start,scalar(0)),hi=Foam::min(end,scalar(1));
            auto distance=[&](scalar t)
            {
                return magSqr(x[u]+((t-start)/(end-start))*d-(p+t*axis));
            };
            if( distance(lo)>limit || distance(hi)>limit ) continue;
            arcs.push_back({lo,hi,u,v});
        }
        if( arcs.empty() || arcs.size()>32 ) return false;
        std::sort(arcs.begin(),arcs.end(),[](const Arc& l,const Arc& r){return l.low<r.low;});
        scalar pos=0;
        label last=-1;
        for( const auto& e:arcs )
        {
            if( mag(e.low-pos)>1e-8 || (last>=0 && last!=e.from) ) return false;
            last=e.to; pos=e.high;
        }
        if( pos<1-1e-8 ) return false;
        for( const auto& e:arcs ) segments.emplace_back(x[e.from],x[e.to]);
        return true;
    }

    bool project(const point& p,point& q,scalar& d) const
    {
        d=GREAT;
        for( const auto& segment:segments )
        {
            const point& start=segment.first;
            const vector v=segment.second-start;
            const scalar t=Foam::max(scalar(0),Foam::min(scalar(1),((p-start)&v)/magSqr(v)));
            const point candidate=start+t*v;
            const scalar error=magSqr(candidate-p);
            if( error<d ) { d=error; q=candidate; }
        }
        return d<GREAT;
    }
};
