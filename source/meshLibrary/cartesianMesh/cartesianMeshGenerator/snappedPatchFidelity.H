/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/
// Named source regions can disappear during snapping without invalidating a
// single volume cell. Measure the source separately from the first mesh.
#ifndef tesseraSnappedPatchFidelity_H
#define tesseraSnappedPatchFidelity_H
#include "missingWall.H"
#include "narrowGaps.H"
#include "triSurf.H"
#include "scopeTimer.H"
#include "polyMeshGen.H"
#include "threadBudget.H"
#include "runSummary.H"
#include <map>
#include <vector>
#include <algorithm>
#include <cmath>

namespace Foam
{
namespace snappedPatchFidelity
{
struct Extent
{
    scalar area = 0;
    label faces = 0;
    point lo = point(GREAT,GREAT,GREAT), hi = -point(GREAT,GREAT,GREAT);

    void include(const point& x)
    {
        lo = Foam::min(lo,x);
        hi = Foam::max(hi,x);
    }
    void add(const Extent& other)
    {
        if( !other.faces ) return;
        include(other.lo);
        include(other.hi);
        faces += other.faces;
        area += other.area;
    }
    scalar length() const { return faces ? cmptMax(hi-lo) : 0; }
    scalar width() const { return area/Foam::max(length(),VSMALL); }
};

// Fixed blocks make the sum independent of scheduling. Keep only the
// regions touched by each block, even on a surface with many CAD labels.
inline std::vector<Extent> source(const triSurf& s)
{
    const auto& pts=s.points();
    const label block=1024, n=s.size(), count=s.patches().size();
    std::vector<std::map<label,Extent>> partial(n/block+(n%block!=0));
    const narrowGaps::sealing& sealed=narrowGaps::sealedIn(s);  // (walls inside a part since a gap was sealed)
    #ifdef USE_OMP
    #pragma omp parallel for num_threads(threadBudget::requested()) schedule(static) if(n>8192)
    #endif
    for( label b=0; b<label(partial.size()); ++b )
    {
        const label end=b*block+Foam::min(n-b*block,block);
        for( label t=b*block; t<end; ++t )
        {
            const auto& tri=s[t];
            const label region=tri.region();
            if( region<0 || region>=count || sealed.buried(t) ) continue;
            const scalar a=mag(tri.area(pts));
            if( !(a>VSMALL) ) continue;
            Extent& x=partial[b][region];
            x.area+=a;
            ++x.faces;
            for( label i=0;i<3;++i ) x.include(pts[tri[i]]);
        }
    }
    std::vector<Extent> result(count);
    for( const auto& part:partial )
        for( const auto& p:part ) result[p.first].add(p.second);
    return result;
}

// A name shared by separate pieces can have a huge span and a tiny
// projected width. Such a span is not a reason to refine either piece.
inline bool connected(const triSurf& s, const std::vector<label>& ids)
{
    if( ids.empty() ) return false;
    std::map<std::pair<label,label>,label> edges;
    std::vector<label> parent(ids.size());
    auto root = [&](label k)
    {
        while( k!=parent[k] ) { parent[k]=parent[parent[k]]; k=parent[k]; }
        return k;
    };
    label sets=0;
    for( label i=0; i<label(ids.size()); ++i )
    {
        parent[i]=i;
        ++sets;
        const auto& tri=s[ids[i]];
        for( label j=0; j<3; ++j )
        {
            const label a=tri[j],b=tri[(j+1)%3];
            auto e=edges.emplace(std::make_pair(Foam::min(a,b),Foam::max(a,b)),i);
            if( e.second ) continue;
            const label l=root(i),r=root(e.first->second);
            if( l!=r ) { parent[l]=r; --sets; }
        }
    }
    return sets==1;
}

// schema-path: md = /
inline void protect(const triSurf& s, dictionary& md)
{
    scopeTimer timer("snappedPatchFidelity::protect");
    const scalar maxH=readScalar(md.lookup("maxCellSize"));
    const scalar target=md.lookupOrDefault<scalar>("boundaryCellSize",maxH);
    const scalar minimum=md.lookupOrDefault<scalar>("minCellSize",0);
    if( !(maxH>0 && target>0) || md.found("anisotropicSources")
     || (md.found("localRefinement") && !md.isDict("localRefinement"))
     || md.found("patchCellSize") ) return;
    scalar h=maxH;
    for( label i=0; h>target && i<30; ++i ) h*=0.5;
    if( h>target ) return;
    const auto regions=source(s);
    const auto& names=s.patches();
    boolList explicitSize(names.size(),false);
    if( md.isDict("localRefinement") )
    {
        const wordList keys=md.subDict("localRefinement").toc();
        for( const word& key:keys )
            for( const label r:s.findPatches(key) ) explicitSize[r]=true;
    }

    // Width proxy A / longest axis span. Limit both the input footprint
    // and the projected cost. Do not make sub-grid holes or disconnected
    // names a request for global refinement.
    std::vector<scalar> next(names.size(),0);
    std::vector<std::vector<label>> tris(names.size());
    label candidates=0;
    forAll(names,r)
    {
        const Extent& x=regions[r];
        if( explicitSize[r] || !x.faces || x.faces>4096 || x.length()<4*h
         || !(x.width()<0.75*h) ) continue;
        scalar size=h;
        for( label k=0;k<2 && size>x.width() && size*0.5>=minimum;++k ) size*=0.5;
        if( !(size<h) ) continue;
        const scalar cost=x.area/sqr(size)+2*x.length()/size;
        if( !(cost<=4096) ) continue;
        next[r]=size;
        ++candidates;
    }
    if( !candidates ) return;
    forAll(s,t)
    {
        const label r=s[t].region();
        if( r>=0 && r<names.size() && next[r] && tris[r].size()<=4096 ) tris[r].push_back(t);
    }
    scalar remaining=32768;
    forAll(names,r)
    {
        const scalar size=next[r];
        if( !size || tris[r].size()>4096 || !connected(s,tris[r]) ) continue;
        const Extent& x=regions[r];
        const scalar cost=x.area/sqr(size)+2*x.length()/size;
        if( cost>remaining ) continue;
        remaining-=cost;
        const word& name=names[r].name();
        dictionary local;
        local.add("cellSize",size);
        if( !md.isDict("localRefinement") ) md.add("localRefinement",dictionary());
        md.subDict("localRefinement").add(name,local);
        Info<< "Snapped refinement: " << name << " nominal width " << x.width()
            << ", target " << h << " -> " << size << endl;
    }
}

// This screen complements wallCheck. A face may land exactly on an
// adjacent surface but still remove part of a named inlet, edge or tip.
// Compare after split labels and explicit renames have been combined.
inline void compare
(
    const triSurf& s, const polyMeshGen& mesh,
    const std::vector<std::vector<label>>& regions,const char* stage=nullptr,
    const missingWall::naming* names=nullptr
)
{
    scopeTimer timer("snappedPatchFidelity::compare");
    const auto expected=source(s);
    const auto& bnd=mesh.boundaries();
    const auto& pts=mesh.points();
    const auto& faces=mesh.faces();
    struct Block { label patch, first, end; Extent extent; };
    std::vector<Block> blocks;
    std::vector<Extent> actual(bnd.size());
    forAll(bnd,p)
    {
        const label last=bnd[p].patchStart()+bnd[p].patchSize();
        for( label f=bnd[p].patchStart(); f<last; f+=512 )
            blocks.push_back({p,f,Foam::min(f+512,last),Extent()});
    }
    #ifdef USE_OMP
    #pragma omp parallel for num_threads(threadBudget::requested()) schedule(static) if(blocks.size()>8)
    #endif
    for( label i=0; i<label(blocks.size()); ++i )
    {
        Block& b=blocks[i];
        for( label f=b.first; f<b.end; ++f )
        {
            const face& fc=faces[f];
            if( fc.size()<3 ) continue;
            vector a=vector::zero;
            for( label j=1; j+1<fc.size(); ++j )
                a+=(pts[fc[j]]-pts[fc[0]])^(pts[fc[j+1]]-pts[fc[0]]);
            for( label v:fc ) b.extent.include(pts[v]);
            b.extent.area+=0.5*mag(a);
            ++b.extent.faces;
        }
    }
    for( const Block& b:blocks ) actual[b.patch].add(b.extent);

    std::vector<bool> seen(expected.size(),false);
    label count=0, review=0;
    scalar largest=-1, reference=0, written=0, inset=0;
    word worst;
    // How much of the surface with this name lies in the domain, and how much of that has faces of that name on it.
    // (The area of the input is no measure of it: a sphere through a boundary, terrain past the domain, a block
    // on the floor are in the mesh only in part, and all of that part may be there.)
    auto check=[&](const word& name,const Extent& src,const Extent& dst,const std::vector<label>& of)
    {
        if( !(src.area>VSMALL) ) return; // Unused declarations are legal.
        ++count;
        const scalar ratio=dst.area/src.area;
        const scalar distance=dst.faces ? Foam::max(scalar(0),
            Foam::max(cmptMax(dst.lo-src.lo),cmptMax(src.hi-dst.hi))) : src.length();
        label seen=0,own=0,gone=0;
        if( names ) for( label r:of ) { seen+=names->seen[r];own+=names->own[r];gone+=names->gone[r]; }
        // (two thirds of the points, not half: of a pocket with 0.3 % of its wall left, 6 of 12 counted as covered)
        const bool outside=names && ratio<0.5 && 3*own>=2*(seen+gone);
        const bool severe=!(ratio>=0.5 && ratio<=2) && !outside;
        if( outside && !stage )
            Info<< "Snapped patch " << name << ": the rest of it is not in the domain (of " << seen+gone
                << " points of it that are, " << own << " have faces of this patch on them)" << endl;
        if( severe ) ++review;
        // Rank the largest multiplicative change first. The extent loss is a
        // lower bound from the two axis-aligned boxes, not a point distance.
        const scalar score=outside ? scalar(1) : ratio>0 ? Foam::max(ratio,1/ratio) : GREAT;
        if( score>largest )
        {
            largest=score; reference=src.area; written=dst.area;
            worst=name; inset=distance;
        }
        if( stage )
        {
            Info<< "Patch trace " << stage << " " << name << " faces " << dst.faces
                << " area " << dst.area << " retained " << 100*ratio
                << " extentLoss " << distance << endl;
            return;
        }
        if( severe || score>1.02 )
            Info<< "Snapped patch " << name << ": area " << src.area << " -> "
                << dst.area << ", retained " << 100*ratio << " %, extent loss "
                << distance << " m" << (severe ? " (review)" : "") << endl;
    };
    forAll(bnd,p)
    {
        Extent src;
        for( label r:regions[p] )
        {
            src.add(expected[r]);
            seen[r]=true;
        }
        check(bnd[p].patchName(),src,actual[p],regions[p]);
    }
    forAll(s.patches(),r)
        if( !seen[r] ) check(s.patches()[r].name(),expected[r],Extent(),std::vector<label>(1,r));
    if( stage ) return;
    runSummary::set("snappedPatchCount",count);
    runSummary::set("snappedPatchReviews",review);
    runSummary::set("snappedPatchWorst",std::string(worst));
    runSummary::set("snappedSourceArea",reference);
    runSummary::set("snappedMeshArea",written);
    runSummary::set("snappedExtentLoss",inset);
}
}
}
#endif
