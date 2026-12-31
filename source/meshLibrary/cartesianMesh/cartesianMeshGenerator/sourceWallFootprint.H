/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/
#ifndef tesseraSourceWallFootprint_H
#define tesseraSourceWallFootprint_H

#include "face.H"
#include "meshOctree.H"
#include "triSurf.H"

#include <algorithm>
#include <set>
#include <utility>
#include <vector>

namespace Foam
{
namespace localRepair
{

// Intersect the input triangles with the prism above the wall footprint.
// Points are formed on the source facets, independent of the old face
// centre's nearest-point projection. A crease spanning the footprint can
// become a shared edge. A facet in the visible kernel can supply a hub.
struct sourceWallFootprint
{
    struct Crossing
    {
        label edgeIndex;
        point position;
        scalar offset;
    };

    struct Chord
    {
        Crossing a, b;
        scalar cost;
    };

    struct Hub
    {
        point position;
        scalar cost;
    };

    std::vector<Chord> chords;
    std::vector<Hub> hubs;

    sourceWallFootprint
    (
        const meshOctree& tree, const std::vector<label>& regions,
        const face& g, const pointField& pts, scalar height
    )
    {
        const point centre=g.centre(pts);
        const scalar area=mag(g.area(pts));
        if( !(area>VSMALL && height>VSMALL) ) return;
        const scalar width=Foam::sqrt(area);
        const vector normal=g.normal(pts);
        scalar radius=0;
        for( label v : g ) radius=Foam::max(radius,mag(pts[v]-centre));
        // The octree tests a sphere inscribed in the box. Keep this
        // search local even when a wall polygon has a very long sliver.
        if( !(radius<=3*width) ) return;
        radius+=0.1*width;
        const vector half(radius,radius,radius);
        DynList<label> faces;
        tree.findTrianglesInBox(boundBox(centre-half,centre+half),faces);
        std::set<label> ids;
        const triSurf& surface=tree.surface();
        forAll(faces,i)
        {
            const label t=faces[i];
            if( t<0 || t>=surface.size() ) continue;
            const label r=surface[t].region();
            if( std::find(regions.begin(),regions.end(),r)==regions.end() ) continue;
            ids.insert(t);
            if( ids.size()>512u ) return;
        }

        // A shallow recut must stay within the old owner's local
        // clearance. A source behind another layer needs a larger cavity.
        const scalar maxShift=Foam::min(0.05*width,0.8*height);
        auto cross=[&](const vector& u,const vector& v)
        {
            return normal & (u^v);
        };
        std::set<std::pair<label,label>> visited;
        for( label t : ids )
        {
            const auto& tri=surface[t];
            const auto& sp=surface.points();
            const vector a=(sp[tri[1]]-sp[tri[0]])^(sp[tri[2]]-sp[tri[0]]);
            if( !(mag(normal&a)>0.9*mag(a)) ) continue;

            for( label k=0; k<3; ++k )
            {
                const label i=tri[k],j=tri[(k+1)%3];
                if( !visited.emplace(Foam::min(i,j),Foam::max(i,j)).second ) continue;
                const point& x=sp[i];
                const vector ab=sp[j]-x;
                std::vector<Crossing> hit;
                bool valid=true;
                forAll(g,e)
                {
                    const point& v=pts[g[e]];
                    const vector d=pts[g.nextLabel(e)]-v;
                    const scalar den=cross(ab,d);
                    if( mag(den)<=1e-12*area ) continue;
                    const scalar s=cross(v-x,d)/den, u=cross(v-x,ab)/den;
                    if( s<0 || s>1 || u<0 || u>1 ) continue;
                    // A cut near a corner leaves a sliver. Adjacent
                    // facets sharing a vertex must not count it twice.
                    const point q=x+s*ab;
                    const scalar shift=mag(q-(v+u*d));
                    if( u<0.08 || u>0.92 || shift>maxShift )
                    { valid=false;break; }
                    hit.push_back({e,q,shift});
                }
                if( !valid || hit.size()!=2 ) continue;
                const scalar length=mag(hit[0].position-hit[1].position);
                if( !(length>0.20*width) ) continue;
                // Two hits may also span the outside of a concave face.
                // Require a central point visible from every old edge.
                const point mid=0.5*(hit[0].position+hit[1].position);
                forAll(g,e)
                {
                    const point& v=pts[g[e]];
                    if( cross(pts[g.nextLabel(e)]-v,mid-v)<=1e-8*area )
                    { valid=false;break; }
                }
                if( valid ) chords.push_back
                ({
                    hit[0],hit[1],(hit[0].offset+hit[1].offset)/height+mag(mid-centre)/width
                });
            }

            // Clip in three dimensions with planes parallel to the
            // parent normal. Keeping the positive halfspace of every
            // edge naturally excludes the reflex corners of a nonconvex
            // wall. Every remaining point belongs to the input triangle.
            std::vector<point> polygon{sp[tri[0]],sp[tri[1]],sp[tri[2]]};
            forAll(g,e)
            {
                if( polygon.size()<3 ) break;
                const point& origin=pts[g[e]];
                const vector edge=pts[g.nextLabel(e)]-origin;
                std::vector<point> next;
                point x=polygon.back();
                scalar sx=cross(edge,x-origin);
                for( const point& y : polygon )
                {
                    const scalar sy=cross(edge,y-origin);
                    if( (sx<0)!=(sy<0) ) next.push_back(x+(sx/(sx-sy))*(y-x));
                    if( sy>=0 ) next.push_back(y);
                    x=y;
                    sx=sy;
                }
                polygon.swap(next);
            }
            if( polygon.size()<3 ) continue;
            scalar weight=0;
            point hub=Zero;
            const point& x=polygon[0];
            for( size_t i=1; i+1<polygon.size(); ++i )
            {
                const point& y=polygon[i];
                const point& z=polygon[i+1];
                const scalar w=mag(cross(y-x,z-x));
                hub+=w*((x+y+z)/3);
                weight+=w;
            }
            if( !(weight>2e-4*area) ) continue;
            hub/=weight;
            // Compare to the intersection with the original face fan at
            // this lateral location, not to a distant arbitrary pivot.
            // Reject ambiguous folded fans and jumps across thin gaps.
            bool covered=false,close=true;
            forAll(g,e)
            {
                const vector u=pts[g[e]]-centre, v=pts[g.nextLabel(e)]-centre;
                const scalar det=cross(u,v);
                if( mag(det)<=1e-12*area ) continue;
                const scalar l=cross(hub-centre,v)/det, m=cross(u,hub-centre)/det;
                if( l< -1e-9 || m< -1e-9 || l+m>1+1e-9 ) continue;
                covered=true;
                if( !(mag(hub-(centre+l*u+m*v))<=maxShift) ) close=false;
            }
            if( covered && close )
                hubs.push_back({hub,mag(hub-centre)/width+1e-3*area/weight});
        }
        auto rank=[](const auto& a,const auto& b){return a.cost<b.cost;};
        std::stable_sort(chords.begin(),chords.end(),rank);
        std::stable_sort(hubs.begin(),hubs.end(),rank);
    }
};

}
}
#endif
