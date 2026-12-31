/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/
#ifndef tessera_conformSurfaceEdges_H
#define tessera_conformSurfaceEdges_H

#include "triSurf.H"
#include "triSurfModifier.H"
#include <map>
#include <set>
#include <vector>

namespace Foam
{

// A long triangle edge opposite a chain of shorter edges is a false
// opening. Resolve it before gap sizing, feature detection and mapping.
// Require an isolated cycle of open edges, identical endpoint labels,
// opposite winding and a single patch. Never join nearby surfaces.
inline label conformSurfaceEdges(triSurf& surf)
{
    using Key=std::pair<label,label>;
    auto key=[](label a,label b) { return Key(Foam::min(a,b),Foam::max(a,b)); };
    const auto& edges=surf.edges();
    const auto& incidence=surf.edgeFacets();
    const auto& p=surf.points();
    struct Half { label end, face; };
    std::map<label,Half> next;
    std::map<label,label> degree;
    std::set<Key> features, spokes;
    forAll(surf.featureEdges(),i)
    {
        const auto& e=surf.featureEdges()[i];
        features.insert(key(e[0],e[1]));
    }
    forAll(edges,i)
    {
        if( incidence.sizeOfRow(i)!=1 ) continue;
        const label f=incidence(i,0);
        const auto& t=surf[f];
        label a=edges[i][0], b=edges[i][1];
        if( t[((t[0]==a ? 0 : t[1]==a ? 1 : 2)+1)%3]!=b ) std::swap(a,b);
        ++degree[a]; ++degree[b];
        if( !next.emplace(a,Half{b,f}).second ) next[a].face=-1;
    }
    if( next.empty() ) return 0;

    std::map<label,std::vector<labelledTri>> replacements;
    std::set<label> reserved;
    for( const auto& item : next )
    {
        const label a=item.first, b=item.second.end, f=item.second.face;
        if( f<0 || degree[a]!=2 || degree[b]!=2 || reserved.count(f)
         || features.count(key(a,b)) ) continue;
        const auto& t=surf[f];
        const label c=t[((t[0]==a ? 0 : t[1]==a ? 1 : 2)+2)%3];
        const vector ab=p[b]-p[a], normal=ab^(p[c]-p[a]);
        const scalar length2=magSqr(ab);
        if( !(length2>VSMALL && magSqr(normal)>1e-16*sqr(length2)) ) continue;
        label v=b;
        scalar last=1;
        std::vector<label> chain{b}, incident{f};
        while( v!=a && chain.size()<=64 )
        {
            const auto it=next.find(v);
            if( it==next.end() ) break;
            const label u=it->second.end, g=it->second.face;
            if( g<0 || u==c || degree[u]!=2 || reserved.count(g)
             || surf[g].region()!=t.region() || features.count(key(u,v)) ) break;
            const scalar fraction=((p[u]-p[a])&ab)/length2;
            // STL import can round coordinates to float. Limit the
            // perpendicular residual to 1e-7 of this specific edge.
            if( fraction<0 || last-fraction<1e-7
             || magSqr((p[u]-p[a])-fraction*ab)>1e-14*length2 ) break;
            if( u!=a )
            {
                // A pre-existing spoke would acquire two extra faces.
                bool conflict=spokes.count(key(u,c));
                const auto& pe=surf.pointEdges();
                for( label j=0; j<pe.sizeOfRow(u); ++j )
                {
                    const auto& e=edges[pe(u,j)];
                    if( e[0]==c || e[1]==c || incidence.sizeOfRow(pe(u,j))>2 ) conflict=true;
                }
                if( conflict ) break;
            }
            chain.push_back(u);
            incident.push_back(g);
            last=fraction;
            v=u;
        }
        if( v!=a || chain.size()<3 ) continue;
        std::vector<labelledTri> pieces;
        for( size_t i=chain.size()-1; i>0; --i )
        {
            labelledTri child(chain[i],chain[i-1],c,t.region());
            if( (child.area(p)&normal)<=0 ) break;
            pieces.push_back(child);
        }
        if( pieces.size()+1!=chain.size() ) continue;
        for( size_t j=1; j+1<chain.size(); ++j ) spokes.insert(key(chain[j],c));
        replacements.emplace(f,std::move(pieces));
        reserved.insert(incident.begin(),incident.end());
    }
    if( replacements.empty() ) return 0;
    triSurfModifier modifier(surf);
    auto& triangles=modifier.facetsAccess();
    for( const auto& pair : replacements )
    {
        DynList<label> subsets;
        surf.facetInSubsets(pair.first,subsets);
        triangles[pair.first]=pair.second.front();
        for( size_t i=1; i<pair.second.size(); ++i )
        {
            triangles.append(pair.second[i]);
            forAll(subsets,j) surf.addFacetToSubset(subsets[j],triangles.size()-1);
        }
    }
    surf.clearGeometry();
    surf.clearAddressing();
    return replacements.size();
}


// The seams between patches, closed as far as the points of the input allow. Where two patches meet along a straight line, the
// one often has points on it that the other has not: the side of a box is two triangles, the floor beside it was made
// with a hole in it. Neither has an edge in common with the other then, and nothing says that there is a corner: a snapped mesh
// cut it off by up to two cells. From a point that both have, the two are followed as a zip is closed: the longer edge gets the
// end of the shorter as a point. No point is moved, none is added, and an edge is only divided where the point lies on it.
// Returns the number of points put into edges.
inline label conformPatchSeams(triSurf& surf)
{
    const auto& edges = surf.edges();
    const auto& incidence = surf.edgeFacets();
    const auto& p = surf.points();
    const label nOld = surf.size();
    const label mostPieces = 1000;          // of one triangle: they all meet in its far corner

    struct openEdge { label a, b, f; bool open; };      // a to b as its triangle f has them
    std::vector<openEdge> open;
    std::map<label, std::vector<label>> at;
    std::set<std::pair<label,label>> features;
    const auto key = [](const label a, const label b) { return std::make_pair(Foam::min(a, b), Foam::max(a, b)); };
    forAll(surf.featureEdges(), i) features.insert(key(surf.featureEdges()[i][0], surf.featureEdges()[i][1]));
    forAll(edges, i)
    {
        if( incidence.sizeOfRow(i) != 1 ) continue;
        const label f = incidence(i, 0);
        const labelledTri& t = surf[f];
        label a = edges[i][0], b = edges[i][1];
        if( t[((t[0] == a ? 0 : t[1] == a ? 1 : 2) + 1)%3] != b ) std::swap(a, b);
        at[a].push_back(open.size());
        at[b].push_back(open.size());
        open.push_back(openEdge{a, b, f, true});
    }
    if( open.empty() ) return 0;

    std::map<label, labelledTri> changed;               // of the triangles that there were
    std::vector<labelledTri> more;                      // the new ones, and the old one that each is a piece of
    std::vector<label> pieceOf;
    std::map<label, label> nPieces;
    const auto triangle = [&](const label f) -> labelledTri&
    {
        if( f >= nOld ) return more[f - nOld];
        auto it = changed.find(f);
        if( it == changed.end() ) it = changed.emplace(f, surf[f]).first;
        return it->second;
    };
    const auto region = [&](const label f) { return surf[f < nOld ? f : pieceOf[f - nOld]].region(); };

    std::vector<label> todo;
    for( const auto& i : at ) if( i.second.size() > 1 ) todo.push_back(i.first);
    label nDivided = 0;
    while( todo.size() )
    {
        const label from = todo.back();
        todo.pop_back();
        bool again = true;
        while( again )
        {
            again = false;
            const std::vector<label> here(at[from]);
            for( size_t i = 0; i < here.size() && !again; ++i )
                for( size_t j = 0; j < here.size() && !again; ++j )
                {
                    if( i == j || !open[here[i]].open || !open[here[j]].open ) continue;
                    const openEdge small = open[here[i]], large = open[here[j]];
                    if( small.f == large.f ) continue;
                    const bool out = small.a == from, outToo = large.a == from;
                    // (within one patch only as the two sides of a slit)
                    if( region(small.f) == region(large.f) && out == outToo ) continue;
                    const label u = out ? small.b : small.a, end = outToo ? large.b : large.a;
                    if( u == end || u == from || end == from ) continue;
                    const vector along = p[end] - p[from], toU = p[u] - p[from];
                    const scalar length = mag(along);
                    if( !(length > VSMALL) ) continue;
                    const scalar fraction = (toU & along)/sqr(length);
                    if( !(fraction > 1e-7 && fraction < 1 - 1e-7) ) continue;
                    // (coordinates read from an STL file have seven digits, those written as text often six)
                    const scalar off = mag(toU - fraction*along);
                    if( off > 1e-5*length + 2.5e-7*Foam::max(cmptMax(cmptMag(p[from])), cmptMax(cmptMag(p[end]))) ) continue;
                    if( off > 0.01*Foam::min(mag(toU), (1 - fraction)*length) ) continue;
                    if( features.count(key(from, end)) ) continue;

                    const label old = large.f < nOld ? large.f : pieceOf[large.f - nOld];
                    if( nPieces[old] >= mostPieces ) continue;
                    labelledTri& t = triangle(large.f);
                    const label k = t[0] == large.a ? 0 : t[1] == large.a ? 1 : 2;
                    const label b = t[(k + 1)%3], c = t[(k + 2)%3];
                    if( t[k] != large.a || b != large.b || c == u ) continue;
                    // (an edge from the point to the far corner that is there already would get two triangles more)
                    bool there = false;
                    const auto& pe = surf.pointEdges();
                    for( label l = 0; l < pe.sizeOfRow(u); ++l )
                    {
                        const auto& e = edges[pe(u, l)];
                        there = there || e[0] == c || e[1] == c;
                    }
                    if( there ) continue;
                    const labelledTri first(large.a, u, c, t.region()), second(u, b, c, t.region());
                    const vector normal = (p[b] - p[large.a]) ^ (p[c] - p[large.a]);
                    if( (((p[u] - p[large.a]) ^ (p[c] - p[large.a])) & normal) <= 0 || (((p[b] - p[u]) ^ (p[c] - p[u])) & normal) <= 0 ) continue;

                    const label g = nOld + more.size();
                    t = first;
                    more.push_back(second);             // (t is not valid from here on)
                    pieceOf.push_back(old);
                    ++nPieces[old];
                    for( const label l : at[b] ) if( open[l].open && open[l].f == large.f && open[l].a == b && open[l].b == c ) open[l].f = g;
                    // the piece beside the small edge closes it, the other is an open edge of its own
                    open[here[i]].open = open[here[j]].open = false;
                    const label rest = open.size();
                    if( outToo ) open.push_back(openEdge{u, b, g, true});
                    else open.push_back(openEdge{large.a, u, large.f, true});
                    at[u].push_back(rest);
                    at[end].push_back(rest);
                    // (and this rest may be the same as an open edge that is there)
                    for( const label l : at[u] )
                        if( l != rest && open[l].open && open[l].f != open[rest].f && key(open[l].a, open[l].b) == key(u, end) )
                        {
                            open[l].open = open[rest].open = false;
                            break;
                        }
                    todo.push_back(u);
                    todo.push_back(end);
                    ++nDivided;
                    again = true;
                }
        }
    }
    if( !nDivided ) return 0;
    triSurfModifier modifier(surf);
    auto& triangles = modifier.facetsAccess();
    for( const auto& i : changed ) triangles[i.first] = i.second;
    for( size_t i = 0; i < more.size(); ++i )
    {
        DynList<label> subsets;
        surf.facetInSubsets(pieceOf[i], subsets);
        triangles.append(more[i]);
        forAll(subsets, j) surf.addFacetToSubset(subsets[j], triangles.size() - 1);
    }
    surf.clearGeometry();
    surf.clearAddressing();
    return nDivided;
}

}
#endif
