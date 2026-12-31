/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/
#ifndef tesseraCoverageTransfer_H
#define tesseraCoverageTransfer_H

#include "snappedPatchFidelity.H"
#include "meshSurfaceEngine.H"
#include "meshOctree.H"
#include <set>

namespace Foam
{
namespace snappedPatchFidelity
{
// A transfer may slide one simple interface around a face. Endpoints,
// junctions and the two incident region names must survive, with no
// isolated islands or diagonal point contacts.
inline bool stripArc(const std::vector<label>& adjacent,label from,label to)
{
    label switches=0;
    if( adjacent.size()<3 || from==to ) return false;
    label prev=adjacent.back();
    for( label p:adjacent )
    {
        if( p!=from && p!=to ) return false;
        switches+=p!=prev;
        prev=p;
    }
    return switches==2;
}

inline bool bothImprove(scalar a,scalar b,scalar wantA,scalar wantB,scalar size)
{
    return size>0 && wantA>0 && wantB>0 && a>size && b>0
        && mag(a-size-wantA)<mag(a-wantA) && mag(b+size-wantB)<mag(b-wantB);
}

inline void tryTransfers
(
    const meshSurfaceEngine& mse,const meshOctree& tree,labelList& patch
)
{
    if( Pstream::parRun() || tree.surface().patches().size()<2 ) return;
    scopeTimer timer("edgeExtractor::tryTransfers");
    const auto& surface=tree.surface();
    // The pointFieldPMG overload would treat every mesh vertex as one polygon.
    const pointField& x=mse.points();
    const auto& faces=mse.boundaryFaces();
    const auto& names=surface.patches();
    const auto expected=source(surface);
    const label n=names.size();
    std::vector<scalar> actual(n,0),area(faces.size());
    #ifdef USE_OMP
    #pragma omp parallel for num_threads(threadBudget::requested()) schedule(static) if(faces.size()>8192)
    #endif
    forAll(faces,i) area[i]=mag(faces[i].area(x));
    forAll(faces,i)
    {
        if( patch[i]<0 || patch[i]>=n ) return;
        actual[patch[i]]+=area[i];
    }
    bool loss=false,extra=false;
    forAll(names,i)
    {
        loss|=actual[i]<0.9*expected[i].area;
        extra|=actual[i]>expected[i].area;
    }
    if( !loss ) return;
    if( !extra )
    {
        if( std::getenv("CFMESH_TRACE_PATCHES") )
            Info<< "Patch transfers: no donor can improve both named areas" << endl;
        return;
    }
    const auto& fe=mse.faceEdges();
    const auto& ef=mse.edgeFaces();
    const auto& pf=mse.pointFaces();
    const auto& bp=mse.bp();
    const auto& sx=surface.points();
    std::set<label> locked;
    std::set<std::pair<label,label>> features;
    bool indexed=false;
    label trials=0,won=0;
    forAll(faces,i)
    {
        if( trials>=1024 || won>=128 ) break;
        const label a=patch[i];
        const scalar size=area[i];
        if( !(actual[a]>expected[a].area && size>VSMALL) ) continue;
        const face& g=faces[i];
        std::vector<label> adj;
        label b=-1;
        forAllRow(fe,i,j)
        {
            const label e=fe(i,j);
            if( ef.sizeOfRow(e)!=2 ) break;
            const label p=patch[ef(e,ef(e,0)==i ? 1 : 0)];
            if( p!=a ) b=p;
            adj.push_back(p);
        }
        if( b<0 || label(adj.size())!=g.size() || actual[b]>=0.9*expected[b].area
         || !stripArc(adj,a,b) || names[a].geometricType()!="wall"
         || names[b].geometricType()!="wall"
         || !bothImprove(actual[a],actual[b],expected[a].area,expected[b].area,size) )
            continue;
        bool safe=true;
        // A vertex incident to only a's edges cannot meet b at a point.
        // Likewise, every vertex leaving a must remain free of a's other faces.
        forAll(g,j)
        {
            const label at=bp[g[j]];
            if( locked.count(g[j]) || at<0 ) { safe=false; break; }
            label before=0,after=0;
            forAllRow(pf,at,k)
            {
                const label h=pf(at,k),p=patch[h];
                if( p!=a && p!=b ) safe=false;
                if( h==i ) continue;
                before+=p==a; after+=p==b;
            }
            // Determine the two neighbours by the actual edge endpoints.
            label keep=0,take=0;
            forAllRow(fe,i,k)
            {
                const label e=fe(i,k);
                const label h=ef(e,ef(e,0)==i ? 1 : 0);
                if( faces[h].which(g[j])<0 ) continue;
                keep+=patch[h]==a; take+=patch[h]==b;
            }
            if( keep+take!=2 || (!keep && before) || (!take && after) ) safe=false;
        }
        if( !safe ) continue;
        ++trials;
        const point c=g.centre(x);
        label left=-1,right=-1;
        for( label j=-1; j<g.size(); ++j )
        {
            const point q=j<0 ? c : 0.5*(x[g[j]]+x[g.nextLabel(j)]);
            point y=q,z=q;
            scalar l=GREAT,r=GREAT;
            label u=-1,v=-1;
            tree.findNearestSurfacePointInRegion(y,l,u,a,q);
            tree.findNearestSurfacePointInRegion(z,r,v,b,q);
            if( u<0 || v<0 || r>0.0025*size || r>l+1e-12*size
             || (j<0 && !(r<0.8*l)) ) { safe=false; break; }
            if( j<0 ) { left=u; right=v; }
        }
        if( !safe || left<0 || right<0 ) continue;
        // No jump across a gap or a physical crease.
        const auto& u=surface[left];
        const auto& v=surface[right];
        label common=0;
        label lo=surface.points().size(),hi=-1;
        for( label j=0; j<3; ++j )
            for( label k=0; k<3; ++k ) if( u[j]==v[k] )
            {
                ++common;
                lo=Foam::min(lo,u[j]); hi=Foam::max(hi,u[j]);
            }
        const vector m=u.area(sx),q=v.area(sx);
        if( common!=2 || !((m&q)>0.985*mag(m)*mag(q)) ) continue;
        if( !indexed )
        {
            const auto& list=surface.featureEdges();
            forAll(list,k)
            {
                const label s=list[k][0],t=list[k][1];
                features.emplace(Foam::min(s,t),Foam::max(s,t));
            }
            indexed=true;
        }
        if( features.count({lo,hi}) ) continue;
        patch[i]=b;
        actual[a]-=size; actual[b]+=size;
        locked.insert(g.begin(),g.end());
        ++won;
    }
    if( trials || std::getenv("CFMESH_TRACE_PATCHES") )
        Info<< "Patch transfers: " << won << " accepted of " << trials << " candidates" << endl;
}
}
}
#endif
