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
// Disconnect fluid sectors that touch along a line. Splitting a vertex
// by label alone would leave a geometric contact. Open a small clearance
// into an incident sector and check both the boundary and the cell stars.
#include "cartesianMeshGenerator.H"
#include "wallDents.H"
#include "wallPatches.H"
#include "cutCellMesher.H"
#include "boundaryContacts.H"
#include "localFaceQuality.H"
#include "meshOctree.H"
#include "meshSurfaceEngine.H"
#include "nearestOfRegions.H"
#include "parallelLists.H"
#include "polyMeshGenModifier.H"
#include "skewnessSmoother.H"
#include "threadBudget.H"
#include "scopeTimer.H"
#include <algorithm>
#include <array>
#include <map>
#include <set>
#include <vector>
#include <unordered_map>

namespace Foam
{
namespace
{
using Ids=std::vector<label>;
using Edge=std::pair<label,label>;
using Stars=std::unordered_map<label,Ids>;

struct Sector
{
    label v=-1, copy=-1;
    Ids faces;
    vector inward=Zero;
    vector radial=Zero;
    scalar size=GREAT;
    std::map<label,scalar> distance;
};

struct CellGeometry
{
    point x=Zero;
    scalar v=0;
};

class boundarySeparation
{
    polyMeshGen& mesh_;
    polyMeshGenModifier mod_;
    const cellListPMG& cells_;
    const labelList& own_;
    const labelList& nei_;
    const pointField& pts_;
    const skewnessSmoother geometry_;
    const nearestOfRegions nearest_;
    const std::vector<Ids>& regions_;
    const scalar target_;
    Stars stars_;

    // Discover only the exceptional vertices. Avoid building the full
    // point-cell map on large grids when the entire boundary is sound.
    using Links=std::map<label,Ids>;
    Links shared()
    {
        Links graph;
        for( const auto& e : boundaryContacts(mesh_).edges )
        {
            // Two distinct sectors have four boundary sides. More
            // complicated contacts are left for the independent audit.
            if( e.uses!=4 ) continue;
            graph[e.a].push_back(e.b);
            graph[e.b].push_back(e.a);
        }
        return graph;
    }

    void stars(const Links& graph)
    {
        const auto& faces=mesh_.faces();
        std::vector<unsigned char> mark(pts_.size(),0);
        for( const auto& kv : graph ) mark[kv.first]=1;
        const int nt=threadBudget::requested();
        #ifdef USE_OMP
        #pragma omp parallel num_threads(nt) if(faces.size()>100000)
        #endif
        {
            Stars local;
            #ifdef USE_OMP
            #pragma omp for schedule(static)
            #endif
            for( label f=0; f<faces.size(); ++f )
                for( label v : faces[f] ) if( mark[v] ) local[v].push_back(f);
            #ifdef USE_OMP
            #pragma omp critical(tessera_separate)
            #endif
            for( const auto& kv : local )
            {
                auto& ids=stars_[kv.first];
                ids.insert(ids.end(),kv.second.begin(),kv.second.end());
            }
        }
        for( auto& kv : stars_ ) std::sort(kv.second.begin(),kv.second.end());
    }

    // Two cells belong to the same sector iff they are connected through
    // internal faces containing this very vertex. No inference from distance.
    bool sectors(label v, std::vector<Sector>& result)
    {
        const auto& faces=mesh_.faces();
        Links next;
        for( label f : stars_.at(v) )
        {
            next[own_[f]].push_back(f);
            if( nei_[f]>=0 ) next[nei_[f]].push_back(f);
            else
            {
                const label patch=mesh_.faceIsInPatch(f);
                if( patch<0 || regions_[patch].empty() ) return false;
                const word& type=mesh_.boundaries()[patch].patchType();
                if( type!="wall" && type!="patch" ) return false;
            }
        }
        const size_t begin=result.size();
        while( !next.empty() )
        {
            Ids todo{next.begin()->first};
            std::set<label> incident;
            while( !todo.empty() )
            {
                const label c=todo.back(); todo.pop_back();
                const auto it=next.find(c);
                if( it==next.end() ) continue;
                for( label f : it->second )
                {
                    incident.insert(f);
                    if( nei_[f]>=0 ) todo.push_back(c==own_[f] ? nei_[f] : own_[f]);
                }
                next.erase(it);
            }
            Sector s;
            s.v=v;
            for( label f : incident )
            {
                s.faces.push_back(f);
                const face& g=faces[f];
                const label i=g.which(v);
                for( label w : {g.nextLabel(i),g.prevLabel(i)} )
                    s.size=Foam::min(s.size,mag(pts_[w]-pts_[v]));
                if( nei_[f]<0 )
                {
                    const label patch=mesh_.faceIsInPatch(f);
                    if( !s.distance.count(patch) )
                    {
                        point near=pts_[v];scalar d=GREAT;
                        if( nearest_.find(regions_[patch],pts_[v],near,d)<0 ) return false;
                        s.distance.emplace(patch,d);
                    }
                    s.inward-=g.normal(pts_);
                    const vector d=g.centre(pts_)-pts_[v];
                    s.radial+=d/(mag(d)+VSMALL);
                    s.size=Foam::min(s.size,Foam::sqrt(mag(g.area(pts_))));
                }
            }
            result.push_back(std::move(s));
        }
        if( result.size()==begin+1 ) { result.pop_back(); return true; }
        return result.size()==begin+2;
    }

    // The boundary link at each replaced vertex and both tips of the seam
    // must be exactly one oriented cycle. Two separate cycles are a pinch.
    bool cycle(const Ids& incident, label v) const
    {
        std::map<label,label> next;
        for( label f : incident ) if( nei_[f]<0 )
        {
            const face& g=mesh_.faces()[f];
            const label i=g.which(v);
            if( i<0 || !next.emplace(g.prevLabel(i),g.nextLabel(i)).second ) return false;
        }
        // A degree-two point along a subdivided boundary edge has a two-arc link.
        if( next.size()<2 ) return false;
        label u=next.begin()->first, first=u;
        while( !next.empty() )
        {
            auto it=next.find(u);
            if( it==next.end() ) return false;
            u=it->second;
            next.erase(it);
            if( u==first ) return next.empty();
        }
        return false;
    }

    CellGeometry cell(label c) const
    {
        CellGeometry g;
        geometry_.cellCentreAndVolume(c,g.x,g.v);
        return g;
    }

    using Metrics=std::map<label,CellGeometry>;
    using Quality=localRepair::Quality;
    Quality quality(label f,const Metrics& cells) const
    {
        Quality q;
        const point& x=cells.at(own_[f]).x;
        localRepair::checkPiece(mesh_.faces()[f],pts_,x,
            nei_[f]<0 ? x : cells.at(nei_[f]).x,nei_[f]>=0,q);
        return q;
    }

    // An existing layer termination may already lie beyond the local
    // tolerance on a very short face. Only allow a move closer to its
    // input patch there. Keep a sector fixed if it would move farther.
    bool onSurface(const Sector& s) const
    {
        for( label f : s.faces ) if( nei_[f]<0 )
        {
            const label patch=mesh_.faceIsInPatch(f);
            const scalar limit=sqr(0.05)*mag(mesh_.faces()[f].area(pts_));
            point near=pts_[s.copy];
            scalar d=GREAT;
            if( nearest_.find(regions_[patch],pts_[s.copy],near,d)<0
             || d>Foam::max(limit,s.distance.at(patch)) ) return false;
        }
        return true;
    }

    bool check
    (
        const std::set<label>& inside,const Metrics& before,
        const std::map<label,Quality>& baseline,
        const std::vector<Sector>& split,const bool ease
    ) const
    {
        Metrics after=before;
        for( label c : inside )
        {
            const scalar v=before.at(c).v;
            after[c]=cell(c);
            if( !(v>VSMALL && mag(after[c].v-v)<0.02*v) ) return false;
        }
        for( const auto& kv : baseline )
        {
            const Quality q=quality(kv.first,after),& old=kv.second;
            if( q.invalid || (q.bad && !old.bad)
             || q.angle>Foam::max(scalar(70),old.angle)+(ease ? 0.5 : 1e-8)
             || q.skew>Foam::max(target_,old.skew)+1e-9
             || q.weight+1e-12<(ease ? 0.98 : 1.0)*Foam::min(scalar(0.05),old.weight)
             || mag(q.distance-old.distance)>0.02*old.distance ) return false;
        }
        if( !ease ) for( const auto& s : split ) if( !onSurface(s) ) return false;
        return true;
    }

    // The gap must open across the edge. Sliding two coincident
    // segments along their own axis would still leave a contact. On
    // both ends of a shared segment the gap must open the same way.
    bool clearance(const std::vector<Sector>& split,const Ids& seam) const
    {
        std::map<label,label> twin;
        for( label v : seam ) twin[v]=v;
        for( size_t i=0; i<split.size(); ++i )
            twin[split[i].copy]=split[i^1].copy;

        for( const auto& s : split )
        {
            const label v=s.copy;
            const vector gap=pts_[v]-pts_[twin.at(v)];
            for( label f : s.faces ) if( nei_[f]<0 )
            {
                const face& g=mesh_.faces()[f];
                const label i=g.which(v);
                for( label u : {g.prevLabel(i),g.nextLabel(i)} )
                {
                    const auto other=twin.find(u);
                    if( other==twin.end() ) continue;
                    const vector axis=pts_[v]-pts_[u];
                    const vector cross=axis^gap;
                    if( mag(cross)<0.1*mag(axis)*mag(gap) ) return false;
                    if( other->second!=u &&
                        (cross & (axis^(pts_[u]-pts_[other->second])))<=0 ) return false;
                }
            }
        }
        return true;
    }

    bool separate(const Ids& seam)
    {
        auto& pts=mod_.pointsAccess();
        auto& faces=mod_.facesAccess();
        std::vector<Sector> split;
        for( label v : seam ) if( !sectors(v,split) ) return false;
        if( split.empty() ) return false;
        std::set<label> inside, all;
        Metrics before;
        for( const auto& s : split )
        {
            if( !(s.size>VSMALL) ) return false;
            for( label f : s.faces )
            {
                inside.insert(own_[f]);
                if( nei_[f]>=0 ) inside.insert(nei_[f]);
            }
        }
        for( label c : inside ) for( label f : cells_[c] ) all.insert(f);
        for( label f : all )
        {
            for( label c : {own_[f],nei_[f]} )
                if( c>=0 && !before.count(c) ) before.emplace(c,cell(c));
        }
        std::map<label,Quality> baseline;
        for( label f : all ) baseline[f]=quality(f,before);

        const label original=pts.size();
        std::vector<point> origin;
        std::set<label> changed;
        for( size_t i=0; i<split.size(); i+=2 )
        {
            Sector& a=split[i]; Sector& b=split[i+1];
            const point p=pts[a.v];
            origin.push_back(p);
            changed.insert(a.v);
            a.copy=a.v; b.copy=pts.size(); pts.append(p);
            for( label f : b.faces )
            {
                face& g=faces[f];
                g[g.which(b.v)]=b.copy;
            }
        }
        bool closed=true;
        for( const auto& s : split ) closed &= cycle(s.faces,s.copy);
        for( label v : seam ) if( !changed.count(v) ) closed &= cycle(stars_.at(v),v);
        if( closed )
        {
            // Then once more for a contact that no such move opens: the
            // points may leave the input surface, by the move itself, a
            // hundredth of the shortest edge there at most, and the faces
            // beside them may lose what so small a move costs them. (The
            // last layers over a thin edge have weights under the limit
            // and angles over it as they are, and a point on a wall that
            // turns there can move nowhere: half the contacts of a hull,
            // four fifths of those of a high-lift wing stayed shut.)
            for( const bool ease : {false,true} )
            for( scalar amount : {scalar(0.01),scalar(0.002),scalar(0.0005)} )
            for( label style : {0,1,2} )
            {
                for( size_t i=0; i<split.size(); ++i ) pts[split[i].copy]=origin[i/2];
                bool gap=true;
                for( size_t i=0; i<split.size(); ++i )
                {
                    const auto& s=split[i];
                    const vector d=style==0 ? s.inward : style==1 ? s.radial : s.inward+s.radial;
                    const vector shift=amount*s.size*d/(mag(d)+VSMALL);
                    pts[s.copy]=origin[i/2]+shift;
                    if( !ease && !onSurface(s) ) pts[s.copy]=origin[i/2];
                }
                for( size_t i=0; i<split.size(); ++i )
                {
                    const auto& s=split[i];
                    const vector shift=pts[s.copy]-origin[i/2];
                    for( label f : s.faces ) if( nei_[f]<0 )
                        if( (shift & faces[f].normal(pts_))>0.01*mag(shift) ) gap=false;
                }
                for( size_t i=0; i<split.size(); i+=2 )
                    if( mag(pts[split[i].copy]-pts[split[i+1].copy]) <
                        0.5*amount*Foam::min(split[i].size,split[i+1].size) ) gap=false;
                if( gap && clearance(split,seam) && check(inside,before,baseline,split,ease) )
                {
                    for( size_t i=1; i<split.size(); i+=2 )
                        for( auto& kv : mod_.pointSubsetsAccess() )
                            if( kv.second.contains(split[i].v) ) kv.second.addElement(split[i].copy);
                    return true;
                }
            }
        }
        for( size_t i=1; i<split.size(); i+=2 )
        {
            const auto& s=split[i];
            for( label f : s.faces )
            {
                face& g=faces[f];
                g[g.which(s.copy)]=s.v;
            }
            pts[s.v]=origin[i/2];
        }
        pts.setSize(original);
        return false;
    }

public:
    boundarySeparation(polyMeshGen& m,const meshOctree& tree,
        const std::vector<Ids>& regions,scalar target)
    :
        mesh_(m),mod_(m),cells_(m.cells()),own_(m.owner()),nei_(m.neighbour()),
        pts_(m.points()),geometry_(m,skewnessSmoother::geometryOnly()),
        nearest_(tree),regions_(regions),target_(Foam::min(scalar(3.5),target))
    {}

    label run()
    {
        Links graph=shared();
        if( graph.empty() ) return 0;
        stars(graph);
        label total=0, fixed=0;
        while( !graph.empty() )
        {
            Ids todo{graph.begin()->first}, seam;
            label sides=0;
            while( !todo.empty() )
            {
                const label v=todo.back(); todo.pop_back();
                auto it=graph.find(v);
                if( it==graph.end() ) continue;
                seam.push_back(v);
                sides+=it->second.size();
                todo.insert(todo.end(),it->second.begin(),it->second.end());
                graph.erase(it);
            }
            total+=sides/2;
            if( seam.size()<=256 && separate(seam) ) fixed+=sides/2;
        }
        if( fixed )
        {
            mod_.clearTopologyAddressing();
            mesh_.clearAddressingData();
        }
        Info<< "Boundary sectors: " << fixed << " of " << total
            << " four-sided boundary edges separated" << endl;
        return fixed;
    }
};
}

// Two wall faces of the same cell on the same points, one the other way round: a flap without thickness that
// stands on the wall. It encloses nothing and the cell is closed without it, but one of the two always faces the
// wrong way for checkMesh. (A coarse propeller, its blades' edges thinner than the cells: 3 pairs of triangles
// 0.02 mm across were what was left of a trimmed edge, and all that checkMesh had against the mesh.)
label cartesianMeshGenerator::removeWallFlaps()
{
    if( Pstream::parRun() || mesh_.procBoundaries().size() || !mesh_.boundaries().size() ) return 0;
    const cellListPMG& cells=mesh_.cells();
    const faceListPMG& faces=mesh_.faces();
    const label nInt=mesh_.nInternalFaces();
    std::vector<label> gone;
    #ifdef USE_OMP
    #pragma omp parallel num_threads(threadBudget::requested())
    #endif
    {
        std::vector<label> mine, wall;
        #ifdef USE_OMP
        #pragma omp for schedule(static) nowait
        #endif
        for( label c=0; c<cells.size(); ++c )
        {
            wall.clear();
            forAll(cells[c],i) if( cells[c][i]>=nInt ) wall.push_back(cells[c][i]);
            for( size_t i=0; i+1<wall.size(); ++i )
            {
                if( wall[i]<0 ) continue;
                const face& f=faces[wall[i]];
                for( size_t j=i+1; j<wall.size(); ++j )
                {
                    if( wall[j]<0 || faces[wall[j]].size()!=f.size() ) continue;
                    const face& g=faces[wall[j]];
                    label at=-1;
                    forAll(g,k) if( g[k]==f[0] ) { at=k; break; }
                    bool same=at>=0;
                    const label n=f.size();
                    for( label k=1; k<n && same; ++k ) same=f[k]==g[(at-k+n)%n];
                    if( !same ) continue;
                    mine.push_back(wall[i]);
                    mine.push_back(wall[j]);
                    wall[j]=-1;
                    break;
                }
            }
        }
        #ifdef USE_OMP
        #pragma omp critical(tesseraWallFlaps)
        #endif
        gone.insert(gone.end(),mine.begin(),mine.end());
    }
    if( gone.empty() ) return 0;
    boolList remove(faces.size(),false);
    for( const label f : gone ) remove[f]=true;
    polyMeshGenModifier mod(mesh_);
    mod.removeFaces(remove);
    mod.clearTopologyAddressing();
    mesh_.clearAddressingData();
    mod.removeUnusedVertices();
    mod.clearTopologyAddressing();
    mesh_.clearAddressingData();
    Info<< "Wall flaps: " << label(gone.size()/2) << " pairs of wall faces back to back on the same points removed" << endl;
    return label(gone.size()/2);
}

// Two points of the wall at one place, each used by a part of the cells there: the boundary has a slit
// between them, two edges with a single face each where there should be one with two. (Two hairs of the
// offset layers whose feet come to stand on the same corner of the surface, one column from each side of a
// blunt edge thinner than a cell.) They are made one point; joined only where every
// face keeps its corners apart, and taken back if the boundary is no better for it. "At one place": within a
// thousandth of the open edge there. (Two feet on the rim of a cup, 1e-9 m apart in cells of 1 mm; the face between
// them went out to the next point and back.)
label cartesianMeshGenerator::joinCoincidentPoints()
{
    if( Pstream::parRun() || mesh_.procBoundaries().size() ) return 0;
    const boundaryContacts found(mesh_);
    std::vector<label> ends;
    std::unordered_map<label,scalar> reach;         // a thousandth of the longest open edge at each
    const pointField& pts=mesh_.points();
    for( const auto& e : found.edges )
    {
        if( e.uses!=1 ) continue;
        const scalar l=1e-3*mag(pts[e.a]-pts[e.b]);
        for( const label v : {e.a,e.b} ) { ends.push_back(v); scalar& r=reach[v]; r=max(r,l); }
    }
    if( ends.empty() ) return 0;
    std::sort(ends.begin(),ends.end());
    ends.erase(std::unique(ends.begin(),ends.end()),ends.end());
    const auto before=[&](const label a,const label b)
    {
        for( direction d=0; d<3; ++d ) if( pts[a][d]!=pts[b][d] ) return pts[a][d]<pts[b][d];
        return a<b;
    };
    std::sort(ends.begin(),ends.end(),before);
    std::vector<label> into(pts.size(),-1);
    bool any=false;
    scalar widest=0;
    for( const auto& r : reach ) widest=max(widest,r.second);
    for( size_t i=1; i<ends.size(); ++i )
    {
        // (in order of x: the first within reach that is joined to none itself)
        label to=-1;
        scalar best=GREAT;
        for( size_t j=i; j-- > 0 && pts[ends[i]].x()-pts[ends[j]].x()<=widest; )
        {
            const scalar d=mag(pts[ends[i]]-pts[ends[j]]);
            if( into[ends[j]]<0 && d<=min(reach[ends[i]],reach[ends[j]]) && d<=best ) { best=d; to=ends[j]; }
        }
        if( to<0 ) continue;
        into[ends[i]]=to;
        any=true;
    }
    if( !any ) return 0;

    polyMeshGenModifier mod(mesh_);
    auto& faces=mod.facesAccess();
    // (what a face is with the points made one; an empty one: it would touch itself)
    const auto joined=[&](const face& g,DynList<label>& loop)
    {
        loop.clear();
        forAll(g,i)
        {
            const label v=into[g[i]]<0 ? g[i] : into[g[i]];
            if( !loop.size() || loop[loop.size()-1]!=v ) loop.append(v);
        }
        while( loop.size()>1 && loop[0]==loop[loop.size()-1] ) loop.setSize(loop.size()-1);
        // (out to a point and back: that point goes)
        for( label i=0; i<loop.size() && loop.size()>3; )
        {
            const label n=loop.size();
            if( loop[i]!=loop[(i+2)%n] ) { ++i; continue; }
            DynList<label> rest;
            for( label j=0; j<n; ++j ) if( j!=(i+1)%n && j!=(i+2)%n ) rest.append(loop[j]);
            loop=rest;
            i=0;
        }
        bool good=loop.size()>2;
        for( label i=0; i<loop.size() && good; ++i )
            for( label j=i+1; j<loop.size() && good; ++j ) good=loop[i]!=loop[j];
        return good;
    };
    std::vector<label> at;
    #ifdef USE_OMP
    #pragma omp parallel num_threads(threadBudget::requested())
    #endif
    {
        std::vector<label> mine;
        #ifdef USE_OMP
        #pragma omp for schedule(static) nowait
        #endif
        for( label f=0; f<faces.size(); ++f )
            for( const label v : faces[f] ) if( into[v]>=0 ) { mine.push_back(f); break; }
        #ifdef USE_OMP
        #pragma omp critical(tesseraJoinPoints)
        #endif
        at.insert(at.end(),mine.begin(),mine.end());
    }
    std::sort(at.begin(),at.end());
    DynList<label> loop;
    // A point that cannot be joined in one of its faces stays.
    for( bool changed=true; changed; )
    {
        changed=false;
        for( const label f : at )
            if( !joined(faces[f],loop) )
                for( const label v : faces[f] ) if( into[v]>=0 ) { into[v]=-1; changed=true; }
    }
    std::vector<std::pair<label,face>> was;
    for( const label f : at )
    {
        joined(faces[f],loop);
        bool same=loop.size()==faces[f].size();
        for( label i=0; i<loop.size() && same; ++i ) same=loop[i]==faces[f][i];
        if( same ) continue;
        was.push_back(std::make_pair(f,face(faces[f])));
        faces[f].setSize(loop.size());
        forAll(loop,i) faces[f][i]=loop[i];
    }
    if( was.empty() ) return 0;
    const boundaryContacts left(mesh_);
    if( left.edges.size()>=found.edges.size() || left.points.size()>found.points.size() )
    {
        for( const auto& w : was ) faces[w.first]=w.second;
        return 0;
    }
    mod.clearTopologyAddressing();
    mesh_.clearAddressingData();
    mod.removeUnusedVertices();
    mod.clearTopologyAddressing();
    mesh_.clearAddressingData();
    Info<< "Boundary slits: points at one place made one: " << label(found.edges.size()-left.edges.size())
        << " open boundary edges closed, " << label(left.edges.size()) << " left that are not between two faces" << endl;
    return label(was.size());
}

// Two cells of the flow that touch in a point only: nothing flows from one to the other there, and the wall goes
// through that point twice. Each group of cells that hang together by faces round the point gets a point of its
// own, at the same place. No coordinate and no cell changes, and the wall is a closed surface there. (Where the
// cells all hang together, two walls touch in the point from outside, and it stays.) A turbine of 34 solids: two
// such points were all that was left to find fault with, and the quality loop meshed again for them.
label cartesianMeshGenerator::separateTouchingPoints(const bool alone)
{
    if( Pstream::parRun() || mesh_.procBoundaries().size() ) return 0;
    const boundaryContacts found(mesh_);
    std::vector<label> at(found.points);
    if( alone && found.edges.size() )
    {
        std::vector<label> ends;
        for( const auto& e : found.edges ) { ends.push_back(e.a); ends.push_back(e.b); }
        std::sort(ends.begin(),ends.end());
        at.erase(std::remove_if(at.begin(),at.end(),[&](const label v)
            { return std::binary_search(ends.begin(),ends.end(),v); }),at.end());
    }
    if( at.empty() ) return 0;
    std::sort(at.begin(),at.end());

    polyMeshGenModifier mod(mesh_);
    auto& faces=mod.facesAccess();
    const labelList& own=mesh_.owner();
    const labelList& nei=mesh_.neighbour();
    std::map<label,std::vector<label>> facesAt;
    {
        std::vector<std::pair<label,label>> all;            // (point, face)
        gatherInOrder<std::pair<label,label>>(faces.size(),all,[&](const label f,std::vector<std::pair<label,label>>& mine)
        {
            for( const label v : faces[f] )
                if( std::binary_search(at.begin(),at.end(),v) ) mine.push_back(std::make_pair(v,f));
        });
        for( const auto& x : all ) facesAt[x.first].push_back(x.second);
    }
    auto& pts=mod.pointsAccess();
    const label nBefore=pts.size();
    label nSeparated=0;
    for( const auto& here : facesAt )
    {
        const label v=here.first;
        // the cells at the point, joined over the faces that hold it; a group is named by its lowest cell
        std::map<label,label> up;
        const auto root=[&](label c) { while( up.at(c)!=c ) c=up.at(c); return c; };
        for( const label f : here.second )
        {
            up.emplace(own[f],own[f]);
            if( nei[f]>=0 ) up.emplace(nei[f],nei[f]);
        }
        for( const label f : here.second )
        {
            if( nei[f]<0 ) continue;
            const label a=root(own[f]), b=root(nei[f]);
            if( a!=b ) up[max(a,b)]=min(a,b);
        }
        std::map<label,label> pointOf;
        for( const auto& c : up ) if( c.second==c.first ) pointOf.emplace(c.first,v);
        if( pointOf.size()<2 ) continue;
        const point x=pts[v];
        for( auto it=std::next(pointOf.begin()); it!=pointOf.end(); ++it )
        {
            it->second=pts.size();
            pts.append(x);
            for( auto& kv : mod.pointSubsetsAccess() )
                if( kv.second.contains(v) ) kv.second.addElement(it->second);
        }
        for( const label f : here.second )
        {
            const label w=pointOf.at(root(own[f]));
            if( w!=v ) forAll(faces[f],i) if( faces[f][i]==v ) faces[f][i]=w;
        }
        ++nSeparated;
    }
    if( pts.size()==nBefore ) return 0;
    mod.clearTopologyAddressing();
    mesh_.clearAddressingData();
    Info<< "Touching cells: " << nSeparated << " points where cells touched without a face between them made one for each side"
        << endl;
    return nSeparated;
}

// Two walls that touch in a point, or along an edge, with the flow going round it: its cells all hang together, no point
// can be made two there, and finer cells moved it to another place (a compressor of 1.3 million cells: two more whole
// meshes for one such point). A cell that lies between the two walls goes to the wall, or two beside each other: the walls
// are joined there by a face, and the boundary is a closed surface again. No other cell changes. Only cells of the wall
// itself, whose points are all within half a grid cell of the surface: less than the wall check counts as a dent.
label cartesianMeshGenerator::closePinches(const scalar skewness, const bool edgesOnly)
{
    if( Pstream::parRun() || mesh_.procBoundaries().size() || !octreePtr_ ) return 0;
    std::vector<label> at;
    {
        const boundaryContacts found(mesh_);
        if( edgesOnly )
        {
            for( const auto& e : found.edges ) { at.push_back(e.a); at.push_back(e.b); }
            std::sort(at.begin(),at.end());
            at.erase(std::unique(at.begin(),at.end()),at.end());
        }
        else at=found.points;
    }
    if( at.empty() || at.size()>256 ) return 0;
    scopeTimer timer_("cartesianMeshGenerator::closePinches");
    const faceListPMG& faces=mesh_.faces();
    const cellListPMG& cells=mesh_.cells();
    const labelList& own=mesh_.owner();
    const labelList& nei=mesh_.neighbour();
    const pointField& pts=polyMeshGenModifier(mesh_).pointsAccess();
    const label nInternal=mesh_.nInternalFaces();
    const PtrList<boundaryPatch>& bnd=mesh_.boundaries();
    const auto patchOf=[&](const label f)
    {
        forAll(bnd,p) if( f>=bnd[p].patchStart() && f<bnd[p].patchStart()+bnd[p].patchSize() ) return p;
        return label(-1);
    };
    const label nRegions=octreePtr_->surface().patches().size();
    const wallPatches wallOf(bnd,surfaceRegionsByPatch(),cutCellMesher::lastCutRegions().size()==nRegions
        ? cutCellMesher::lastCutRegions() : boolList(nRegions,true));
    const char leastKind=wallOf.untyped() ? 1 : 2;
    // the faces at the points given, by point
    const auto facesAt=[&](std::vector<label> of)
    {
        std::sort(of.begin(),of.end());
        of.erase(std::unique(of.begin(),of.end()),of.end());
        std::vector<std::pair<label,label>> all;
        gatherInOrder<std::pair<label,label>>(faces.size(),all,[&](const label f,std::vector<std::pair<label,label>>& mine)
        {
            for( const label v : faces[f] ) if( std::binary_search(of.begin(),of.end(),v) ) mine.push_back(std::make_pair(v,f));
        });
        std::map<label,std::vector<label>> result;
        for( const auto& x : all ) result[x.first].push_back(x.second);
        return result;
    };
    const std::map<label,std::vector<label>> first=facesAt(at);
    std::map<label,std::vector<label>> cellsAt;
    std::vector<label> all;
    for( const auto& here : first )
    {
        auto& cs=cellsAt[here.first];
        for( const label f : here.second ) { cs.push_back(own[f]); if( f<nInternal ) cs.push_back(nei[f]); }
        std::sort(cs.begin(),cs.end());
        cs.erase(std::unique(cs.begin(),cs.end()),cs.end());
        for( const label c : cs ) for( const label f : cells[c] ) for( const label v : faces[f] ) all.push_back(v);
    }
    const std::map<label,std::vector<label>> round=facesAt(all);
    const auto centre=[&](const label c,scalar& volume)
    {
        point guess(vector::zero),sum(vector::zero);
        for( const label f : cells[c] ) guess+=faces[f].centre(pts);
        guess/=cells[c].size();
        volume=0;
        for( const label f : cells[c] )
        {
            const point fc=faces[f].centre(pts);
            const scalar x=(own[f]==c ? 1 : -1)*(faces[f].area(pts) & (fc-guess));
            sum+=x*(0.75*fc+0.25*guess);
            volume+=x;
        }
        const point x=mag(volume)>VSMALL ? point(sum/volume) : guess;
        volume/=3;
        return x;
    };
    // Before the layers of a snapped mesh (edgesOnly) the points and the wall are still to be moved: where no cell can go by
    // the limits for a finished mesh, one of the first row may, whatever its new wall faces look like yet: a notch of one
    // cell, which the repair of the wall is still to come for, against the layers of the whole mesh.
    bool loose=false;
    // whether a point of the wall is close enough to the surface
    std::map<label,scalar> offSurface;               // (in grid cells)
    const auto close=[&](const label v)
    {
        const scalar limit=loose ? 2 : 0.45;
        const auto it=offSurface.find(v);
        if( it!=offSurface.end() ) return it->second<limit;
        point q; scalar d2; label t,r=-1;
        octreePtr_->findNearestSurfacePoint(q,d2,t,r,pts[v]);
        const label leaf=octreePtr_->findLeafContainingVertex(pts[v]);
        const scalar h=leaf<0 ? 0 : octreePtr_->returnLeaf(leaf).size(octreePtr_->rootBox());
        return (offSurface[v]=r>=0 && h>VSMALL ? Foam::sqrt(d2)/h : GREAT)<limit;
    };
    std::vector<char> gone(cells.size(),0);
    // the boundary faces at v with the cells in gone taken away make one ring, or none are left
    const auto oneRing=[&](const label v)
    {
        std::map<label,label> next;
        label n=0;
        for( const label f : round.at(v) )
        {
            const bool a=!gone[own[f]], b=f<nInternal && !gone[nei[f]];
            if( a==b ) continue;
            const face& g=faces[f];
            const label i=g.which(v);
            const label from=a ? g.prevLabel(i) : g.nextLabel(i), to=a ? g.nextLabel(i) : g.prevLabel(i);
            if( !next.emplace(from,to).second ) return false;
            ++n;
        }
        if( !n ) return true;
        const label start=next.begin()->first;
        label seen=0;
        for( label x=start; ; )
        {
            const auto it=next.find(x);
            if( it==next.end() || ++seen>n ) return false;
            x=it->second;
            if( x==start ) break;
        }
        return seen==n;
    };
    std::map<label,label> toPatch;             // the faces that become wall, and of which patch
    label nClosed=0;
    for( const auto& here : cellsAt )
    {
        if( oneRing(here.first) ) { ++nClosed; continue; }
        struct choice { std::vector<label> cells; scalar volume; };
        std::vector<choice> choices;
        std::map<label,scalar> volume;
        for( const label c : here.second )
        {
            if( gone[c] ) continue;
            bool wall=false,other=false;
            for( const label f : cells[c] )
                if( f>=nInternal ) { const label p=patchOf(f); (p>=0 && wallOf.kind[p]>=leastKind ? wall : other)=true; }
            if( other || !wall ) continue;
            scalar v;
            centre(c,v);
            volume[c]=v;
            choices.push_back(choice{std::vector<label>(1,c),v});
        }
        for( const auto& a : volume )
            for( const label f : cells[a.first] )
            {
                if( f>=nInternal ) continue;
                const label o=own[f]==a.first ? nei[f] : own[f];
                const auto b=volume.find(o);
                if( o>a.first && b!=volume.end() ) choices.push_back(choice{{a.first,o},a.second+b->second});
            }
        std::sort(choices.begin(),choices.end(),[](const choice& a,const choice& b)
            { return a.cells.size()!=b.cells.size() ? a.cells.size()<b.cells.size()
                : a.volume!=b.volume ? a.volume<b.volume : a.cells<b.cells; });
        bool done=false;
        for( label again=0; again<(edgesOnly ? 2 : 1) && !done; ++again )
        for( const choice& x : choices )
        {
            loose=again>0;
            bool good=true;
            std::vector<label> points,made;
            for( const label c : x.cells ) gone[c]=1;
            for( const label c : x.cells )
                for( const label f : cells[c] )
                {
                    for( const label v : faces[f] ) points.push_back(v);
                    if( f<nInternal && !gone[own[f]==c ? nei[f] : own[f]] ) made.push_back(f);
                }
            std::sort(points.begin(),points.end());
            points.erase(std::unique(points.begin(),points.end()),points.end());
            for( const label v : points ) if( good ) good=close(v) && oneRing(v);
            for( size_t i=0; i<made.size() && good; ++i )
            {
                const label f=made[i], c=gone[own[f]] ? nei[f] : own[f];
                scalar v;
                const face g=c==own[f] ? face(faces[f]) : faces[f].reverseFace();
                localRepair::Quality q;
                localRepair::checkPiece(g,pts,centre(c,v),vector::zero,false,q);
                good=loose || (!q.invalid && q.skew<=skewness);
                // (a cell that would be left with walls on all sides but one stands in the way of the next repair)
                label inside=0;
                for( const label k : cells[c] ) if( k<nInternal && !gone[own[k]] && !gone[nei[k]] ) ++inside;
                good=good && inside>0;
            }
            if( !good ) { for( const label c : x.cells ) gone[c]=0; continue; }
            // the new wall belongs to the patch that the cells had most of
            std::map<label,scalar> area;
            for( const label c : x.cells ) for( const label f : cells[c] ) if( f>=nInternal ) area[patchOf(f)]+=mag(faces[f].area(pts));
            label patch=area.begin()->first;
            for( const auto& a : area ) if( a.second>area[patch] ) patch=a.first;
            for( const label f : made ) toPatch[f]=patch;
            ++nClosed;
            done=true;
            break;
        }
    }
    const label nCells=label(std::count(gone.begin(),gone.end(),char(1)));
    if( !nCells ) return 0;

    // Taking cells away puts all boundary faces into one patch and in another order: each is known again by its points
    const auto key=[](const face& g)
    {
        std::vector<label> k(g.begin(),g.end());
        std::sort(k.begin(),k.end());
        unsigned long long h=1469598103934665603ULL;
        for( const label v : k ) { h^=(unsigned long long)(v)+0x9e3779b97f4a7c15ULL+(h<<6)+(h>>2); h*=1099511628211ULL; }
        return h;
    };
    std::unordered_map<unsigned long long,label> patchOfFace;
    patchOfFace.reserve(2*(faces.size()-nInternal));
    wordList names(bnd.size()),types(bnd.size());
    forAll(bnd,p)
    {
        names[p]=bnd[p].patchName();
        types[p]=bnd[p].patchType();
        for( label f=bnd[p].patchStart(); f<bnd[p].patchStart()+bnd[p].patchSize(); ++f ) if( !gone[own[f]] ) patchOfFace[key(faces[f])]=p;
    }
    // (a face taken for the wall can lie between two cells that went one after the other)
    for( const auto& x : toPatch ) if( gone[own[x.first]]!=gone[nei[x.first]] ) patchOfFace[key(faces[x.first])]=x.second;
    boolList remove(cells.size(),false);
    forAll(remove,c) remove[c]=gone[c];
    polyMeshGenModifier mod(mesh_);
    mod.removeCells(remove);
    const label start=mesh_.nInternalFaces();
    std::vector<std::vector<label>> byPatch(names.size());
    for( label f=start; f<faces.size(); ++f )
    {
        const auto it=patchOfFace.find(key(faces[f]));
        if( it==patchOfFace.end() ) FatalErrorInFunction << "a face of the boundary has no patch" << exit(FatalError);
        byPatch[it->second].push_back(f);
    }
    labelLongList patches(faces.size()-start),owners(faces.size()-start);
    VRWGraph rows;
    label k=0;
    for( label p=0; p<label(byPatch.size()); ++p )
        for( const label f : byPatch[p] )
        {
            rows.appendList(faces[f]);
            owners[k]=mesh_.owner()[f];
            patches[k++]=p;
        }
    mod.replaceBoundary(names,rows,owners,patches);
    PtrList<boundaryPatch>& made=mod.boundariesAccess();
    forAll(made,i) made[i].patchType()=types[i];
    mod.clearAll();
    mod.removeUnusedVertices();
    mod.clearAll();
    // (the faces that are left are not in the order OpenFOAM asks for any more)
    mod.renumberMesh();
    mesh_.clearAddressingData();
    Info<< "Touching walls: " << nCells << " small cells between two walls that touch went to the wall, for " << nClosed << " of "
        << label(at.size()) << " points where they touch" << endl;
    return nCells;
}

// An edge of the wall with four wall faces, or two wall faces on the same points: the columns of the layers on both sides
// want the same face there, and the layers cannot be built. Leaving the layers out at its points is no help: a column
// without height is a column all the same. (A wing with slats and flaps, 15 million cells: one such edge, and the
// aircraft was left without any layers.)
bool cartesianMeshGenerator::mendTouchingWallsForLayers()
{
    const label nBefore=label(boundaryContacts(mesh_).edges.size());
    if( !nBefore ) return false;
    // The points without layers and those between two kinds of wall are known by their place in the list of wall points,
    // which the repairs change: they are known again by where they are.
    typedef std::map<std::array<scalar,3>,std::pair<char,std::pair<label,label>>> marks;
    marks marked;                                   // (1: beside a wall without layers, 2: beside a neutral one; their patches)
    const auto placeOf=[&](const label v)
        { const point& x=mesh_.points()[v]; return std::array<scalar,3>{{x.x(),x.y(),x.z()}}; };
    {
        const meshSurfaceEngine mse(mesh_);
        const labelList& wallPoints=mse.boundaryPoints();
        const auto at=[&](const label b) -> marks::mapped_type&
        {
            return marked.emplace(placeOf(wallPoints[b]),marks::mapped_type(0,std::make_pair(label(-1),label(-1)))).first->second;
        };
        forAllConstIter(labelHashSet,blNoBlEdgePoints_,it) at(it.key()).first|=1;
        forAllConstIter(labelHashSet,blNeutralEdgePoints_,it) at(it.key()).first|=2;
        forAllConstIter(Map<label>,blNoBlPointPatch_,it) at(it.key()).second.first=it();
        forAllConstIter(Map<label>,blNeutralPointPatch_,it) at(it.key()).second.second=it();
    }
    const label nChanged=removeWallFlaps()+closePinches(20,true);
    if( !nChanged ) return false;
    {
        const meshSurfaceEngine mse(mesh_);
        const labelList& wallPoints=mse.boundaryPoints();
        blNoBlEdgePoints_.clear();
        blNeutralEdgePoints_.clear();
        blNoBlPointPatch_.clear();
        blNeutralPointPatch_.clear();
        if( marked.size() ) forAll(wallPoints,b)
        {
            const auto it=marked.find(placeOf(wallPoints[b]));
            if( it==marked.end() ) continue;
            if( it->second.first&1 ) blNoBlEdgePoints_.insert(b);
            if( it->second.first&2 ) blNeutralEdgePoints_.insert(b);
            if( it->second.second.first>=0 ) blNoBlPointPatch_.insert(b,it->second.second.first);
            if( it->second.second.second>=0 ) blNeutralPointPatch_.insert(b,it->second.second.second);
        }
    }
    Info<< "Boundary layers: " << nBefore << " edges where two walls touch, "
        << label(boundaryContacts(mesh_).edges.size()) << " left after the repair of the wall there" << endl;
    return true;
}

label cartesianMeshGenerator::separateBoundarySectors(scalar target)
{
    if( !octreePtr_ || Pstream::parRun() || mesh_.procBoundaries().size() ) return 0;
    scopeTimer timer_("cartesianMeshGenerator::separateBoundarySectors");
    const auto regions=surfaceRegionsByPatch();
    return boundarySeparation(mesh_,*octreePtr_,regions,target).run();
}
} // End namespace Foam
