/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/
#ifndef tesseraIsolatedWallOffsets_H
#define tesseraIsolatedWallOffsets_H
#include <algorithm>
#include <map>
#include <cctype>
#include <string>
#include <set>
#include <vector>
#include "triSurf.H"
#include "meshOctree.H"

namespace Foam
{
namespace wallOffsets
{
// Also respect named features whose flat portion may extend beyond the search box.
inline bool protectedName(const word& name)
{
    std::string key;
    for( unsigned char c : name )
        if( std::isalnum(c) ) key+=std::tolower(c);
    for( const char* term : {"tip", "gap", "leadingedge", "trailingedge", "fillet", "bladeedge", "clearance"} )
        if( key.find(term)!=std::string::npos ) return true;
    return key=="le" || key=="te";
}

// All triangles within the search ball must form one flat sheet belonging
// to this wall. A second sheet is a possible gap even on the same patch.
inline bool singleSheet
(
    const triSurf& surface, const std::set<label>& triangles,
    const std::vector<label>& regions, const point& foot, scalar radius,
    scalar h, const vector& area
)
{
    if( triangles.empty() || triangles.size()>512 || !(h>0 && mag(area)>VSMALL) ) return false;
    const auto& pts=surface.points();
    const label region=surface[*triangles.begin()].region();
    if( std::find(regions.begin(),regions.end(),region)==regions.end() ) return false;
    if( region<0 || region>=surface.patches().size() || protectedName(surface.patches()[region].name()) ) return false;
    vector normal=vector::zero;
    using Key=std::pair<label,label>;
    std::map<Key,std::vector<label>> edges;
    std::map<label,std::vector<label>> adj;
    for( label t : triangles )
    {
        const auto& face=surface[t];
        if( face.region()!=region ) return false;
        vector a=(pts[face[1]]-pts[face[0]])^(pts[face[2]]-pts[face[0]]);
        if( !(mag(a)>VSMALL) ) return false;
        a/=mag(a);
        if( t==*triangles.begin() ) normal=a;
        if( !((normal&a)>0.995 && mag(area&a)>0.75*mag(area)) ) return false;
        for( label k=0; k<3; ++k )
        {
            const label i=face[k], j=face[(k+1)%3];
            if( !(mag((pts[i]-foot)&normal) <= 0.05*h) ) return false;
            edges[Key(min(i,j),max(i,j))].push_back(t);
        }
    }
    for( const auto& entry : edges )
    {
        const auto& pair=entry.second;
        if( pair.size()==2 )
        {
            adj[pair[0]].push_back(pair[1]);
            adj[pair[1]].push_back(pair[0]);
            continue;
        }
        if( pair.size()!=1 ) return false;
        const vector v=pts[entry.first.first]-foot;
        const vector e=pts[entry.first.second]-pts[entry.first.first];
        const scalar w=max(scalar(0),min(scalar(1),-(e&v)/max(magSqr(e),VSMALL)));
        if( mag(v+w*e)<radius ) return false;  // seam or incomplete neighbourhood
    }
    std::vector<label> queue(1,*triangles.begin());
    std::set<label> seen{queue[0]};
    for( size_t i=0; i<queue.size(); ++i )
        for( label t : adj[queue[i]] )
            if( seen.insert(t).second ) queue.push_back(t);
    return seen.size()==triangles.size();
}

inline bool flat
(
    const meshOctree& tree, const std::vector<label>& regions, const point& foot,
    scalar reach, scalar h, const vector& area
)
{
    if( !(reach<=3*h) ) return false;
    const scalar radius=reach+3*h;
    const vector half(radius+h,radius+h,radius+h);
    const boundBox box(foot-half,foot+half);
    const label before=meshOctree::boxSearchesCutShort();
    DynList<label> ids;
    tree.findTrianglesInBox(box,ids);
    if( meshOctree::boxSearchesCutShort()!=before || !ids.size() ) return false;
    std::set<label> triangles;
    forAll(ids,i)
    {
        triangles.insert(ids[i]);
        if( triangles.size()>512u ) return false;
    }
    // Some octrees have only triangle addressing. Check the source
    // features themselves even if no edge bucket exists in the tree.
    const auto& pts=tree.surface().points();
    const auto& features=tree.surface().featureEdges();
    forAll(features,i)
    {
        const edge& feature=features[i];
        const vector v=pts[feature[0]]-foot;
        const vector e=pts[feature[1]]-pts[feature[0]];
        const scalar w=max(scalar(0),min(scalar(1),-(e&v)/max(magSqr(e),VSMALL)));
        if( !(magSqr(v+w*e)>sqr(radius)) ) return false;
    }
    return singleSheet(tree.surface(),triangles,regions,foot,radius,h,area);
}

template<class List>
bool isolated(const List& offsets)
{
    if( offsets.empty() || offsets.size()>8 ) return false;
    for( const auto& a : offsets )
    {
        if( !(a.h>0 && a.depth>0 && a.depth<=0.75*a.h && a.area>0 && a.patchArea>0) ) return false;
        scalar affected=0;
        label close=0;
        for( const auto& b : offsets )
        {
            if( a.patch==b.patch ) affected+=b.area;
            if( mag(a.at-b.at)<4*max(a.h,b.h) ) ++close;
        }
        if( close>4 || affected>1e-4*a.patchArea ) return false;
    }
    return true;
}
}
}
#endif
