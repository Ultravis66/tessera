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

// A warped layer cap can be invisible from either of its cell centres.
// Divide every level together. Keep the outside panels, including hanging
// nodes, and carry the partition through the core transition. No accepted
// pair of trials may change the two sides of the same outside face.

#include "cartesianMeshGenerator.H"
#include "localFaceQuality.H"
#include "meshOctree.H"
#include "triSurf.H"
#include "nearestOfRegions.H"
#include "polyMeshGenModifier.H"
#include "skewnessSmoother.H"
#include "scopeTimer.H"
#include "threadBudget.H"

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <deque>
#include <mutex>
#include <map>
#include <set>
#include <unordered_map>
#include <vector>

namespace Foam
{
namespace
{

using Ids = std::vector<label>;
using Edge = std::pair<label,label>;

Edge edgeKey(label a, label b)
{
    return a < b ? Edge(a,b) : Edge(b,a);
}

struct Cap
{
    // All rings have the orientation of the lower, outward face.
    face ring;
    Ids source;             // one polygon or an existing triangle fan
    label hub = -1;
};

struct Band
{
    label cell = -1;
    std::vector<Ids> rails;  // vertices from lower to upper ring
    std::vector<Ids> sides;  // original panels between consecutive rails
};

struct Stack
{
    std::deque<Cap> caps;
    std::deque<Band> bands;
    label bottom = -1, top = -1; // two cells outside the stack, or -1 on a wall
    bool segmented = false;
};

struct Volume
{
    point centre = Zero;
    scalar v = 0;
};

// One record for each oriented face, even if two new cells share it.
// a,b index the trial cells. An unchanged neighbour uses an old mesh label.
struct Piece
{
    face g;
    label a, b, external, original;
};

struct Trial
{
    Ids parent;
    Ids column; // cap edge -> sector at each level
    label width = 0;
    bool replacesHubs = false;
    Ids retired; // untagged internal triangles replaced by fewer new cap panels
    std::vector<point> centres;
    std::vector<Piece> pieces;
    std::vector<Volume> cells;

    label slot(label c)
    {
        parent.push_back(c);
        return parent.size()-1;
    }

    void add(face g, label a, label b, label ext, label old)
    {
        pieces.push_back(Piece{std::move(g), a, b, ext, old});
    }
};

#include "receiverCut.H"
#include "independentDivider.H"
#include "cadPartition.H"

class stackRepair
{
    polyMeshGen& mesh_;
    const faceListPMG& faces_;
    const cellListPMG& cells_;
    const labelList& own_;
    const labelList& nei_;
    pointFieldPMG& pts_;
    const pointField& points_;
    const skewnessSmoother geometry_;
    const labelHashSet& bad_;
    const scalar target_;
    const meshOctree& sourceTree_;
    const nearestOfRegions nearest_;
    const std::vector<Ids>& regions_;
    cartesianMeshGenerator::topologyStats& stats_;

    std::unordered_map<label,Volume> oldCells_;
    std::unordered_map<label,localRepair::Quality> oldFaces_;
    std::vector<Trial> accepted_;
    labelHashSet fixed_, visited_;
    label extraCells_ = 0;
    bool prune_ = false;
    // Cache misses in the two parallel phases are local to the worker.
    // Original centres and face checks remain valid until publication.
    struct Cache
    {
        std::unordered_map<label,Volume> cells;
        std::unordered_map<label,localRepair::Quality> faces;
    };
    std::vector<Cache> scratch_;

    Cache& scratch()
    {
        # ifdef USE_OMP
        return scratch_[omp_get_thread_num()];
        # else
        return scratch_[0];
        # endif
    }

    label across(label f, label c) const
    {
        return own_[f] == c ? nei_[f] : own_[f];
    }

    face outward(label f, label c) const
    {
        face g(faces_[f]);
        if( own_[f] != c ) g.flip();
        return g;
    }

    Volume oldCell(label c)
    {
        const auto it=oldCells_.find(c);
        if( it!=oldCells_.end() ) return it->second;
        auto& cache=scratch_.empty() ? oldCells_ : scratch().cells;
        if( !scratch_.empty() )
        {
            const auto local=cache.find(c);
            if( local!=cache.end() ) return local->second;
        }
        Volume a;
        geometry_.cellCentreAndVolume(c,a.centre,a.v);
        cache.emplace(c,a);
        return a;
    }

    localRepair::Quality oldFace(label f)
    {
        const auto it=oldFaces_.find(f);
        if( it!=oldFaces_.end() ) return it->second;
        auto& cache=scratch_.empty() ? oldFaces_ : scratch().faces;
        if( !scratch_.empty() )
        {
            const auto local=cache.find(f);
            if( local!=cache.end() ) return local->second;
        }
        localRepair::Quality a;
        const point o = oldCell(own_[f]).centre;
        const point n = nei_[f] < 0 ? o : oldCell(nei_[f]).centre;
        localRepair::checkPiece(faces_[f],points_,o,n,nei_[f]>=0,a);
        cache.emplace(f,a);
        return a;
    }

    // Recover a ring from a fan left by earlier face repairs. The hub
    // and every triangle must be shared with the very same other cell.
    bool fan(const Ids& triangles, label c, Cap& out) const
    {
        if( triangles.size() < 4 ) return false;
        std::map<label,label> count;
        for( label f : triangles )
        {
            if( faces_[f].size()!=3 ) return false;
            for( label p : faces_[f] ) ++count[p];
        }
        const label n = triangles.size();
        if( label(count.size()) != n+1 ) return false;
        for( const auto& e : count )
        {
            if( e.second == n ) out.hub = e.first;
            else if( e.second != 2 ) return false;
        }
        if( out.hub < 0 ) return false;
        std::map<label,label> cycle;
        for( label f : triangles )
        {
            const face g = outward(f,c);
            const label i = g.which(out.hub);
            if( i<0 || !cycle.emplace(g.nextLabel(i),g.prevLabel(i)).second ) return false;
        }
        out.ring.setSize(n);
        label v = cycle.begin()->first;
        for( label i=0; i<n; ++i )
        {
            out.ring[i] = v;
            const auto it = cycle.find(v);
            if( it==cycle.end() ) return false;
            v = it->second;
            cycle.erase(it);
        }
        out.source = triangles;
        return v==out.ring[0];
    }

    // Locate the next like-sized cap without relying on the polygon being
    // the largest individual face. An end fan can have many small parts.
    bool opposite(const Cap& start, label c, bool up, Cap& out) const
    {
        const cell& shell = cells_[c];
        if( shell.size() > 160 ) return false;
        const label n = start.ring.size();
        const vector a = start.ring.area(points_);
        const point x = start.ring.centre(points_);
        const scalar area = mag(a);
        if( !(area>VSMALL) ) return false;
        scalar best = GREAT;
        auto consider = [&](Cap t)
        {
            if( up ) t.ring.flip();
            const vector b = t.ring.area(points_);
            const scalar size = mag(b);
            if( size < 0.4*area || size > 2.5*area || (a&b) < 0.8*area*size )
                return;
            const vector d = t.ring.centre(points_)-x;
            if( (up ? -1 : 1)*(d&a) <= 0 || magSqr(d) > 2*area ) return;
            for( label j=0; j<n; ++j )
            {
                scalar s = 0;
                for( label i=0; i<n; ++i )
                    s += magSqr(pts_[t.ring[(i+j)%n]] - pts_[start.ring[i]]);
                if( !(s<best) ) continue;
                best = s;
                out = t;
                for( label i=0; i<n; ++i ) out.ring[i] = t.ring[(i+j)%n];
            }
        };
        std::map<label,Ids> groups;
        for( label f : shell )
        {
            const face& g = faces_[f];
            if( g.size()!=n && g.size()!=3 ) continue;
            bool disjoint = true;
            for( label v : g )
                if( v==start.hub || start.ring.which(v)>=0 ) { disjoint=false; break; }
            if( !disjoint ) continue;
            if( g.size()==n )
            {
                Cap t;
                t.ring=outward(f,c); t.source.push_back(f);
                consider(std::move(t));
            }
            else if( nei_[f]>=0 ) groups[across(f,c)].push_back(f);
        }
        for( const auto& entry : groups )
        {
            Cap t;
            if( label(entry.second.size())==n && fan(entry.second,c,t) ) consider(std::move(t));
        }
        if( best==GREAT ) return false;
        if( out.hub>=0 )
        {
            Ids order(n,-1);
            for( label f : out.source )
            {
                const face& g = faces_[f];
                for( label i=0; i<n; ++i )
                    if( g.which(out.ring[i])>=0 && g.which(out.ring.nextLabel(i))>=0 )
                        order[i]=f;
            }
            if( std::find(order.begin(),order.end(),-1)!=order.end() ) return false;
            out.source.swap(order);
        }
        return true;
    }

    // Shortest path on the side panels, excluding the cap edges, the
    // other corners and any previously chosen rail. No point may lie on
    // two rails. A missing or winding route disqualifies the entire stack.
    bool rail
    (
        const std::map<label,Ids>& graph, std::set<label>& used,
        label from, label to, Ids& path
    ) const
    {
        const scalar limit = 1.6*mag(pts_[to]-pts_[from]);
        std::map<label,scalar> dist;
        std::map<label,label> prev;
        std::set<std::pair<scalar,label>> todo;
        dist[from]=0;
        todo.emplace(0,from);
        while( !todo.empty() )
        {
            const auto first = *todo.begin();
            todo.erase(todo.begin());
            const label p = first.second;
            if( p==to )
            {
                for( label v=to; v!=from; v=prev.at(v) )
                {
                    path.push_back(v); used.insert(v);
                }
                path.push_back(from);
                std::reverse(path.begin(),path.end());
                return true;
            }
            if( first.first > dist[p] ) continue;
            const auto row=graph.find(p);
            if( row==graph.end() ) continue;
            for( label q : row->second )
            {
                if( q!=to && used.count(q) ) continue;
                const scalar length = first.first+mag(pts_[p]-pts_[q]);
                if( length>limit || (dist.count(q) && dist.at(q)<=length) ) continue;
                dist[q]=length; prev[q]=p;
                todo.emplace(length,q);
            }
        }
        return false;
    }

    // Flood-fill the panels between successive rails. The closed-shell
    // check later independently verifies the result for each child cell.
    bool partition(const Cap& low, const Cap& high, Band& band) const
    {
        const label n=low.ring.size();
        std::set<label> used(low.ring.begin(),low.ring.end());
        used.insert(high.ring.begin(),high.ring.end());
        std::set<Edge> edges;
        for( const auto* cap : {&low,&high} )
            forAll(cap->ring,i) edges.insert(edgeKey(cap->ring[i],cap->ring.nextLabel(i)));

        std::set<label> panels;
        std::map<Edge,Ids> incident;
        for( label f : cells_[band.cell] )
        {
            if( std::find(low.source.begin(),low.source.end(),f)!=low.source.end()
             || std::find(high.source.begin(),high.source.end(),f)!=high.source.end() ) continue;
            const face& g=faces_[f];
            if( g.size()>48 ) return false;
            panels.insert(f);
            forAll(g,i) incident[edgeKey(g[i],g.nextLabel(i))].push_back(f);
        }
        std::map<label,Ids> graph;
        for( const auto& kv : incident )
        {
            const Edge& e=kv.first;
            if( edges.count(e) )
            {
                if( kv.second.size()!=1 ) return false;
                continue;
            }
            if( kv.second.size()!=2 ) return false;
            graph[e.first].push_back(e.second);
            graph[e.second].push_back(e.first);
        }
        band.rails.resize(n); band.sides.resize(n);
        forAll(low.ring,i)
        {
            Ids& chain=band.rails[i];
            if( !rail(graph,used,low.ring[i],high.ring[i],chain) || chain.size()>24 )
                return false;
            for( size_t j=1; j<chain.size(); ++j ) edges.insert(edgeKey(chain[j-1],chain[j]));
        }

        forAll(low.ring,i)
        {
            const Ids& bottom=incident[edgeKey(low.ring[i],low.ring.nextLabel(i))];
            const Ids& top=incident[edgeKey(high.ring[i],high.ring.nextLabel(i))];
            if( bottom.size()!=1 || top.size()!=1 ) return false;
            Ids& block=band.sides[i];
            if( !panels.erase(bottom.front()) ) return false;
            block.push_back(bottom.front());
            for( size_t j=0; j<block.size(); ++j )
            {
                const face& g=faces_[block[j]];
                forAll(g,k)
                {
                    const Edge e=edgeKey(g[k],g.nextLabel(k));
                    if( edges.count(e) ) continue;
                    for( label f : incident[e] )
                        if( panels.erase(f) ) block.push_back(f);
                }
            }
            if( std::find(block.begin(),block.end(),top.front())==block.end() ) return false;
        }
        return panels.empty();
    }

    bool discover(label seed, Stack& stack, bool prefix=false)
    {
        Cap start;
        start.ring=faces_[seed]; start.source.push_back(seed);
        stack.caps.push_back(std::move(start));
        std::set<label> parents;
        for( bool up : {true,false} )
        {
            label c=up ? own_[seed] : nei_[seed];
            while( c>=0 )
            {
                if( prefix && fixed_.found(c) ) break;
                if( parents.count(c) || fixed_.found(c) ) return false;
                const Cap& cap=up ? stack.caps.back() : stack.caps.front();
                Cap other;
                if( !opposite(cap,c,up,other) ) break;
                Band band;
                band.cell=c;
                if( !partition(up ? cap : other, up ? other : cap,band) ) break;
                if( stack.bands.size()>=48 ) return false;
                parents.insert(c);
                c=across(other.source.front(),c);
                stack.segmented |= other.hub>=0 || cells_[band.cell].size()!=cap.ring.size()+2;
                if( up )
                {
                    stack.caps.push_back(std::move(other));
                    stack.bands.push_back(std::move(band));
                }
                else
                {
                    stack.caps.push_front(std::move(other));
                    stack.bands.push_front(std::move(band));
                }
            }
            (up ? stack.top : stack.bottom)=c;
        }
        if( stack.bands.empty() || (stack.top>=0 && stack.top==stack.bottom) ) return false;
        // Never introduce an unmatched point on a coupled patch.
        for( const Cap* end : {&stack.caps.front(), &stack.caps.back()} )
        {
            const label f=end->source.front();
            if( nei_[f]>=0 ) continue;
            const label patch=mesh_.faceIsInPatch(f);
            if( patch<0 ) return false;
            const word& type=mesh_.boundaries()[patch].patchType();
            if( type!="wall" && type!="patch" && type!="symmetry" && type!="symmetryPlane" )
                return false;
        }
        // Limit this operation to genuine layers. A near-isotropic group of
        // ordinary Cartesian cells must not be sliced into thin prisms.
        bool thin=false;
        for( size_t k=0; k<stack.bands.size(); ++k )
        {
            const scalar area=mag(stack.caps[k].ring.area(points_));
            const scalar v=oldCell(stack.bands[k].cell).v;
            if( v>VSMALL && v < 0.4*area*Foam::sqrt(area) ) thin=true;
        }
        return thin;
    }

    // A transition cell receives the *same* triangles from the end of
    // the last prism. If its incoming cap was already a fan its centroid
    // and all its faces are untouched.
    label transition(Trial& t, label c, const Cap& end)
    {
        if( c<0 || end.hub>=0 ) return -1;
        const label slot=t.slot(c);
        for( label f : cells_[c] )
            if( f!=end.source.front() ) t.add(outward(f,c),slot,-1,across(f,c),f);
        return slot;
    }

    // Each side panel is retained verbatim. The new radial faces include
    // every point along a rail, including any hanging points on the sides.
    bool build(const Stack& stack, Trial& t)
    {
        const label m=stack.bands.size(), n=stack.caps.front().ring.size();
        t.width=n;
        for( label i=0; i<n; ++i ) t.column.push_back(i);
        Ids hubs;
        for( const auto& cap : stack.caps )
        {
            const point hub=t.centres[hubs.size()];
            if( cap.hub>=0 && magSqr(hub-pts_[cap.hub])<=VSMALL ) hubs.push_back(cap.hub);
            else
            {
                if( cap.hub>=0 )
                {
                    // Only replace the centre of an interior fan whose
                    // incident faces all lie between these two levels.
                    if( hubs.empty() || label(hubs.size())==m ) return false;
                    polyMeshGenModifier mod(mesh_);
                    for( const auto& kv : mod.pointSubsetsAccess() )
                        if( kv.second.contains(cap.hub) ) return false;
                    const label k=hubs.size();
                    for( label c : {stack.bands[k-1].cell, stack.bands[k].cell} )
                        for( label f : cells_[c] )
                            if( faces_[f].which(cap.hub)>=0 &&
                                std::find(cap.source.begin(),cap.source.end(),f)==cap.source.end() )
                                return false;
                    t.replacesHubs=true;
                }
                const vector normal=cap.ring.normal(points_);
                forAll(cap.ring,i)
                {
                    const vector a=pts_[cap.ring[i]]-hub, b=pts_[cap.ring.nextLabel(i)]-hub;
                    if( ((a^b)&normal) <= 0.001*mag(a)*mag(b) ) return false;
                }
                hubs.push_back(pts_.size());
                pts_.append(hub);
            }
        }
        for( const Band& band : stack.bands )
            for( label i=0; i<n; ++i ) t.slot(band.cell);
        const label bottom=transition(t,stack.bottom,stack.caps.front());
        const label top=transition(t,stack.top,stack.caps.back());
        for( label k=0; k<=m; ++k )
        {
            const Cap& cap=stack.caps[k];
            for( label i=0; i<n; ++i )
            {
                face triangle(3);
                triangle[0]=cap.ring[i]; triangle[1]=cap.ring.nextLabel(i);
                triangle[2]=hubs[k];
                const label old=cap.source[cap.hub<0 ? 0 : i];
                if( k==m )
                {
                    triangle.flip();
                    t.add(std::move(triangle),(m-1)*n+i,top,top<0 ? stack.top : -1,old);
                }
                else
                {
                    const label b=k==0 ? bottom : (k-1)*n+i;
                    t.add(std::move(triangle),k*n+i,b,b<0 ? stack.bottom : -1,old);
                }
            }
        }
        for( label k=0; k<m; ++k )
        {
            const Band& band=stack.bands[k];
            for( label i=0; i<n; ++i )
            {
                const label a=k*n+i, b=k*n+(i+n-1)%n;
                const Ids& rail=band.rails[i];
                face radial(rail.size()+2);
                radial[0]=hubs[k]; radial[1]=hubs[k+1];
                std::reverse_copy(rail.begin(),rail.end(),radial.begin()+2);
                t.add(std::move(radial),a,b,-1,-1);
                for( label f : band.sides[i] )
                    t.add(outward(f,band.cell),a,-1,across(f,band.cell),f);
            }
        }
        return true;
    }

    // Check the vertex links, all directed edges, signed pyramids and the
    // Euler characteristic. Summing volumes alone can hide an open shell.
    bool cellGeometry(const Trial& t, const Ids& sides, label slot, Volume& v) const
    {
        return geometryAt(t,sides,slot,v,points_);
    }

    static bool geometryAt
    (
        const Trial& t, const Ids& sides, label slot, Volume& v, const pointField& coordinates
    )
    {
        if( sides.size()<4 ) return false;
        // Flat storage avoids allocating a tree per vertex per rejected
        // cell. Sort by vertex, then by incoming half-edge. Each vertex
        // must have a single directed cycle through all incident faces.
        struct Link { label at, prev, next; };
        std::vector<Link> links;
        links.reserve(4*sides.size());
        point estimate=Zero;
        vector area=Zero, scale=Zero;
        std::vector<std::pair<point,vector>> planes;
        label edges=0;
        for( label fi : sides )
        {
            const Piece& s=t.pieces[fi];
            const face& g=s.g;
            const bool forward=s.a==slot;
            if( g.size()<3 ) return false;
            const point mid=g.centre(coordinates);
            const vector n=forward ? g.area(coordinates) : -g.area(coordinates);
            estimate+=mid; area+=n; scale+=cmptMag(n);
            planes.emplace_back(mid,n);
            edges+=g.size();
            forAll(g,i)
            {
                const label p=g.prevLabel(i), q=g.nextLabel(i);
                links.push_back({g[i],forward ? p : q,forward ? q : p});
            }
        }
        if( cmptMax(cmptMag(area))>1e-6*cmptMax(scale) ) return false;
        std::sort(links.begin(),links.end(),[](const Link& a,const Link& b)
        {
            return a.at!=b.at ? a.at<b.at : a.prev<b.prev;
        });
        label vertices=0;
        for( size_t i=0; i<links.size(); )
        {
            size_t end=i+1;
            while( end<links.size() && links[end].at==links[i].at )
            {
                if( links[end].prev==links[end-1].prev ) return false;
                ++end;
            }
            label next=links[i].next;
            for( size_t j=i+1; j<end; ++j )
            {
                if( next==links[i].prev ) return false;
                auto it=std::lower_bound(links.begin()+i,links.begin()+end,next,
                    [](const Link& l,label v){return l.prev<v;});
                if( it==links.begin()+end || it->prev!=next ) return false;
                next=it->next;
            }
            if( next!=links[i].prev ) return false;
            ++vertices;
            i=end;
        }
        if( 2*(vertices+label(sides.size())-2)!=edges ) return false;
        estimate/=scalar(planes.size());
        for( const auto& p : planes )
        {
            const scalar w=p.second & (p.first-estimate);
            v.centre+=w*(0.75*p.first+0.25*estimate);
            v.v+=w;
        }
        if( !(v.v>VSMALL) ) return false;
        v.centre/=v.v; v.v/=3;
        return true;
    }

    enum rejection { ok, shellError, volumeError, invalid, faceTet, weight, angle, skew, depth, surface, nReasons };
    label rejected_[nReasons] = {};

    bool sweptVolumes(const Stack& stack, const Trial& spec, std::map<label,scalar>& swept)
    {
        scalar total=0, change=0;
        auto shift=[&](size_t i)
        {
            const Cap& cap=stack.caps[i];
            const point original=cap.hub<0 ? cap.ring.centre(points_) : pts_[cap.hub];
            return ((spec.centres[i]-original) & cap.ring.area(points_))/3;
        };
        for( size_t k=0; k<stack.bands.size(); ++k )
        {
            const label c=stack.bands[k].cell;
            swept[c]=shift(k)-shift(k+1);
            change+=swept[c];
            total+=oldCell(c).v;
        }
        if( mag(change)>0.05*total ) return false;
        return true;
    }

    bool layerDepth(const Stack& stack, const Trial& spec, const Trial& t, label offset)
    {
        // Preserve wall-normal resolution. The volume of a child must
        // follow its share of the section, even if the old cell was bent.
        for( size_t k=0; k<stack.bands.size(); ++k )
        {
            const scalar full=mag(stack.caps[k].ring.area(points_));
            const scalar v=oldCell(stack.bands[k].cell).v;
            const Cap& cap=stack.caps[k];
            const point& h=spec.centres[k];
            std::vector<scalar> share(spec.width,0);
            forAll(cap.ring,i)
            {
                const scalar a=0.5*mag((pts_[cap.ring[i]]-h)^(pts_[cap.ring.nextLabel(i)]-h));
                share[spec.column[i]]+=v*a/full;
            }
            for( label i=0; i<spec.width; ++i )
            {
                const scalar value=t.cells[offset+k*spec.width+i].v;
                if( !(value>0.2*share[i] && value<4*share[i]) )
                    return false;
            }
        }
        return true;
    }

    // The middle wall carries two new boundary vertices. The first
    // seam passes through the integration origin. Close the second
    // seam explicitly, with opposite signs on its two incident walls.
    struct SecondSeam
    {
        label wall, top, x, y, node;
    };

    // A path may contain more than two seams, each with several
    // projected points. Close each footprint independently. The two
    // sides of every internal seam must use opposite closing fluxes.
    struct WallSweep
    {
        point origin;
        std::map<label,scalar> closure;
        Ids transitions;
        bool outsideFootprint=false;
        scalar proposedSpacing=0, originalSpacing=0;
    };

    rejection check
    (
        Trial& t, const Stack& stack, label& repaired,
        const scalar restoredSpacing=0, const bool refill=false,
        const Stack* sibling=nullptr, const Trial* spec=nullptr,
        const label grownWall=-1, const label adjacentWall=-1,
        const label firstTop=-1, const label jointNode=-1,
        const SecondSeam* second=nullptr, WallSweep* path=nullptr
    )
    {
        t.cells.resize(t.parent.size());
        std::vector<Ids> sides(t.parent.size());
        std::set<label> parents(t.parent.begin(),t.parent.end());
        for( size_t j=0; j<t.pieces.size(); ++j )
        {
            const auto& s=t.pieces[j];
            sides[s.a].push_back(j);
            if( s.b>=0 ) sides[s.b].push_back(j);
            else if( s.external>=0 && parents.count(s.external) ) return shellError;
        }
        std::map<label,scalar> sums;
        for( size_t c=0; c<t.parent.size(); ++c )
        {
            if( !cellGeometry(t,sides[c],c,t.cells[c]) ) return shellError;
            sums[t.parent[c]]+=t.cells[c].v;
        }
        // Each triangle of a fan lies in a plane through its hub. Its
        // volume contribution therefore changes by d dot area / 3 when
        // the hub is displaced by d. Check this independently on every
        // parent. Shared caps cancel out of the whole stack.
        std::map<label,scalar> swept;
        if( !sweptVolumes(stack,t,swept)
         || (sibling && !sweptVolumes(*sibling,*spec,swept)) ) return volumeError;
        if( refill )
        {
            // With a fixed shell only the partitions change. Cell volumes
            // need not survive individually, but their sum must.
            scalar residual=0, original=0;
            for( const auto& group : sums )
            {
                const scalar v=oldCell(group.first).v;
                residual+=group.second-v;
                original+=v;
            }
            if( path )
            {
                scalar available=original, movement=0;
                for( label c : path->transitions ) available-=oldCell(c).v;
                auto delta=path->closure;
                auto flux=[&](const face& wall)
                {
                    return ((wall.centre(points_)-path->origin)&wall.area(points_))/3;
                };
                for( auto& kv : delta ) kv.second-=flux(faces_[kv.first]);
                for( const auto& panel : t.pieces ) if( panel.b<0 && panel.external<0 )
                {
                    auto it=delta.find(panel.original);
                    if( it!=delta.end() ) it->second+=flux(panel.g);
                }
                for( const auto& kv : delta )
                {
                    residual-=kv.second;
                    movement+=mag(kv.second);
                }
                if( !(movement<=0.05*available) ) return volumeError;
            }
            else if( grownWall>=0 )
            {
                // Independent surface integral of the swept wall volume.
                // For a pair, each wall is closed by the triangle between
                // the original edge and the projected shared point. About
                // that point both closing integrals vanish, independent of
                // which side was discovered first.
                scalar delta=0;
                scalar movement=0;
                // Exclude transition cells from the wall displacement budget.
                scalar stackV=original-oldCell(t.parent.back()).v;
                if( adjacentWall>=0 )
                {
                    if( firstTop<0 || size_t(firstTop)>=t.parent.size()-1 || jointNode<0 )
                        return volumeError;
                    stackV-=oldCell(t.parent[firstTop]).v;
                }
                const point ref=adjacentWall>=0
                    ? pts_[jointNode] : faces_[grownWall].centre(points_);
                scalar closing=0;
                if( second )
                {
                    if( second->top<=firstTop || size_t(second->top)>=t.parent.size()-1 )
                        return volumeError;
                    stackV-=oldCell(t.parent[second->top]).v;
                    closing=((pts_[second->x]-ref) &
                        ((pts_[second->node]-ref)^(pts_[second->y]-ref)))/6;
                }
                const label third=second ? second->wall : -1;
                for( label h : {grownWall,adjacentWall,third} )
                {
                    if( h<0 ) continue;
                    const auto& old=faces_[h];
                    scalar part=-((old.centre(points_)-ref)&old.area(points_))/3;
                    for( const auto& side : t.pieces ) if( side.original==h )
                        part+=((side.g.centre(points_)-ref)&side.g.area(points_))/3;
                    if( second && h==grownWall ) part-=closing;
                    if( second && h==third ) part+=closing;
                    delta+=part;
                    movement+=mag(part);
                }
                if( !(movement<=0.05*stackV) ) return volumeError;
                residual-=delta;
            }
            if( !(mag(residual)<=1e-6*original) ) return volumeError;
        }
        else for( const auto& group : sums )
        {
            const scalar v=oldCell(group.first).v;
            const scalar delta=swept[group.first];
            if( mag(delta)>0.10*v || !(mag(group.second-v-delta)<=1e-6*v) )
                return volumeError;
        }
        if( !layerDepth(stack,t,t,0)
         || (sibling && !layerDepth(*sibling,*spec,t,t.parent.size()-spec->parent.size())) )
            return depth;

        std::set<label> before, remaining;
        // Every old triangle is part of the comparison, including those
        // eliminated outright. A rejected pyramid can exit checkPiece
        // before its decomposition flag is set. Count it only if targeted.
        for( label h : t.retired )
            if( bad_.found(h) || oldFace(h).bad ) before.insert(h);
        for( const Piece& s : t.pieces )
        {
            const point o=t.cells[s.a].centre;
            const bool internal=s.b>=0 || s.external>=0;
            const point other=s.b>=0 ? t.cells[s.b].centre
                : (internal ? oldCell(s.external).centre : o);
            localRepair::Quality q;
            localRepair::checkPiece(s.g,points_,o,other,internal,q);
            if( q.invalid ) return invalid;
            const bool unchanged=s.original>=0 && s.g==faces_[s.original];
            const auto old=s.original>=0 ? oldFace(s.original) : localRepair::Quality();
            if( !internal )
            {
                // Preserve normal spacing on an intersecting wall as
                // well as on the end cap. A split can legitimately
                // decrease that distance as the footprint shrinks.
                if( sibling )
                {
                    if( !(q.distance>=0.8*old.distance && q.distance<=1.2*old.distance) )
                        return depth;
                }
                else if( refill )
                {
                    if( !unchanged && s.original!=grownWall && s.original!=adjacentWall
                     && (!second || s.original!=second->wall)
                     && (!path || !path->closure.count(s.original)) )
                    {
                        if( path ) path->outsideFootprint=true;
                        return depth;
                    }
                    if( !(q.distance>=0.8*old.distance && q.distance<=1.2*old.distance) )
                    {
                        if( path )
                        {
                            path->proposedSpacing=q.distance;
                            path->originalSpacing=old.distance;
                        }
                        return depth;
                    }
                }
                else if( restoredSpacing>0 )
                {
                    if( !unchanged || !(q.distance>=0.8*restoredSpacing &&
                        q.distance<=1.2*restoredSpacing && q.distance<=1.2*old.distance) )
                        return depth;
                }
                else if( !(q.distance>=0.20*old.distance &&
                      q.distance<=(unchanged ? 1.2 : 1.8)*old.distance) )
                    return depth;
            }
            if( old.bad || ((adjacentWall>=0 || path) && s.original>=0 && bad_.found(s.original)) )
                before.insert(s.original);
            if( q.bad )
            {
                if( sibling || refill || restoredSpacing>0 || !unchanged || !old.bad ) return faceTet;
                remaining.insert(s.original);
            }
            if( q.weight+1e-12 < (unchanged ? Foam::min(scalar(0.05),old.weight) : 0.05) )
                return weight;
            if( q.angle > (unchanged ? Foam::max(scalar(70),old.angle) : 70) + 1e-8 )
                return angle;
            if( q.skew > (unchanged ? Foam::max(target_,old.skew) : target_) + 1e-9 )
                return skew;
        }
        repaired=label(before.size())-label(remaining.size());
        return repaired>0 ? ok : faceTet;
    }

    // New wall hubs must lie on the named input patch. Never move an
    // existing vertex. Apply the wall check at the new triangle scale.
    bool wallFits(const Cap& cap, point& mid, bool search) const
    {
        const label f=cap.source.front();
        if( nei_[f]>=0 ) return true;
        const label patch=mesh_.faceIsInPatch(f);
        if( patch<0 || regions_[patch].empty() ) return false;
        const auto& regions=regions_[patch];
        std::vector<scalar> corner;
        for( label v : cap.ring )
        {
            point on=pts_[v];
            scalar d=GREAT;
            if( nearest_.find(regions,pts_[v],on,d)<0 ) return false;
            corner.push_back(d);
        }
        const point centre=mid;
        const vector normal=cap.ring.normal(points_);
        const scalar size2=mag(cap.ring.area(points_));
        scalar best=GREAT;
        auto consider=[&](const point& start)
        {
            point q(start);
            scalar d=GREAT;
            if( nearest_.find(regions,start,q,d)<0 ) return;
            const scalar height=sqr((q-centre)&normal);
            if( height>sqr(0.05)*size2 || magSqr(q-centre)>0.16*size2 ) return;
            // Prefer a hub near the plane of the old face, then a short
            // lateral move. No triangle may cross an edge of the ring.
            const scalar score=height+0.0025*magSqr(q-centre);
            if( score>=best ) return;
            forAll(cap.ring,i)
            {
                const label j=cap.ring.fcIndex(i);
                const vector a=pts_[cap.ring[i]]-q, b=pts_[cap.ring[j]]-q;
                if( ((a^b)&normal)<=0.001*mag(a)*mag(b) ||
                    Foam::max(corner[i],corner[j])>sqr(0.05)*0.5*mag(a^b) ) return;
            }
            mid=q;
            best=score;
        };
        if( !search ) consider(centre);
        else
        {
            forAll(cap.ring,i)
            {
                const point& a=pts_[cap.ring[i]];
                const point& b=pts_[cap.ring.nextLabel(i)];
                for( scalar fraction : {scalar(0.3),scalar(0.6)} )
                {
                    consider(centre+fraction*(a-centre));
                    consider(centre+fraction*(0.5*(a+b)-centre));
                }
            }
        }
        return best<GREAT;
    }

    // Fade the wall offset through the stack. Weight the normal component
    // by remaining volume, so thin cells pay the same relative volume
    // change as thick ones. Interior hubs can move, the core stays fixed.
    bool position(const Stack& stack, Trial& t, bool search)
    {
        const label m=stack.bands.size();
        for( const Cap& cap : stack.caps )
            t.centres.push_back(cap.hub<0 ? cap.ring.centre(points_) : pts_[cap.hub]);
        std::vector<scalar> volume(m+1,0);
        for( label k=0; k<m; ++k )
            volume[k+1]=volume[k]+oldCell(stack.bands[k].cell).v;
        if( volume[m]<=VSMALL ) return false;
        for( label end : {label(0),m} )
        {
            const point old=t.centres[end];
            const Cap& cap=stack.caps[end];
            if( !wallFits(cap,t.centres[end],search) ) return false;
            const vector d=t.centres[end]-old;
            if( magSqr(d)<=VSMALL ) continue;
            const scalar swept=d & cap.ring.area(points_);
            for( label k=1; k<m; ++k )
            {
                const vector section=stack.caps[k].ring.area(points_);
                if( magSqr(section)<=VSMALL ) return false;
                const scalar portion=volume[k]/volume[m];
                const scalar fraction=end==0 ? 1-portion : portion;
                t.centres[k]+=fraction*(d+((swept-(d&section))/magSqr(section))*section);
            }
        }
        return true;
    }

    // Join adjacent wedges through the whole stack. This changes the
    // cell centres next to a broad core cell without changing the cap
    // triangles, the side panels, or any of the original vertices.
    Trial grouped(const Trial& t, label levels, label width, label start) const
    {
        Trial g;
        g.width=width;
        g.centres=t.centres;
        g.replacesHubs=t.replacesHubs;
        const label n=t.width, stop=levels*n;
        for( label i=0; i<n; ++i )
            g.column.push_back(((i+n-start)%n)*width/n);
        for( label j=0; j<levels; ++j )
            for( label k=0; k<width; ++k ) g.slot(t.parent[j*n]);
        for( size_t i=stop; i<t.parent.size(); ++i ) g.slot(t.parent[i]);
        auto index=[&](label i)
        {
            if( i<0 ) return i;
            return i<stop ? (i/n)*width+g.column[i%n] : i-stop+levels*width;
        };
        g.pieces.reserve(t.pieces.size());
        for( const auto& s : t.pieces )
        {
            const label a=index(s.a), b=index(s.b);
            if( a!=b ) g.add(s.g,a,b,s.external,s.original);
        }
        return g;
    }

    // The trial points use spare space at the end of pointFieldPMG.
    // No face refers to them until commit. A rejected trial simply
    // restores the original logical point count.
    rejection tryStack(const Stack& stack, bool search=false)
    {
        Trial t;
        if( !position(stack,t,search) ) return surface;
        const label originalSize=pts_.size();
        label repaired=0;
        const bool built=build(stack,t);
        auto result=built ? check(t,stack,repaired) : faceTet;
        if( built && result!=ok && result!=volumeError && t.width<=12 )
        {
            const label levels=stack.bands.size(), n=t.width;
            for( label width : {label(2),label(3),n-1} )
            {
                if( result==ok ) break;
                const label count=(n%width==0 ? n/width : n);
                for( label start=0; start<count; ++start )
                {
                    Trial g=grouped(t,levels,width,start);
                    if( check(g,stack,repaired)==ok )
                    {
                        t=std::move(g);
                        result=ok;
                        break;
                    }
                }
                if( n==4 && width==3 ) break;
            }
        }
        if( result!=ok )
        {
            pts_.setSize(originalSize);
            return result;
        }
        for( label c : t.parent ) fixed_.insert(c);
        for( const auto& s : t.pieces ) if( s.external>=0 ) fixed_.insert(s.external);
        ++stats_.stacks;
        stats_.stackCells+=stack.bands.size();
        const label sectors=t.width*stack.bands.size();
        stats_.sectors+=sectors;
        stats_.stackFaces+=repaired;
        stats_.panelStacks+=stack.segmented;
        extraCells_+=sectors-stack.bands.size();
        prune_ |= t.replacesHubs;
        accepted_.push_back(std::move(t));
        return ok;
    }

    void attempt(Stack& stack)
    {
        ++stats_.stackTrials;
        const rejection reason=tryStack(stack);
        if( reason==ok ) return;
        if( (stack.bottom<0 || stack.top<0) && tryStack(stack,true)==ok ) return;
        // If the wall and the core ends were sound, retain those levels.
        // All damaged caps stay inside the trial and the cells on both
        // sides of its new end caps are still part of the checks.
        auto damaged = [&](const Cap& cap)
        {
            for( label f : cap.source ) if( bad_.found(f) ) return true;
            return false;
        };
        const auto size=stack.bands.size();
        while( stack.bands.size()>1 && !damaged(stack.caps.front())
            && !damaged(stack.caps[1]) )
        {
            stack.bottom=stack.bands.front().cell;
            stack.bands.pop_front();
            stack.caps.pop_front();
        }
        while( stack.bands.size()>1 && !damaged(stack.caps.back())
            && !damaged(stack.caps[stack.bands.size()-1]) )
        {
            stack.top=stack.bands.back().cell;
            stack.bands.pop_back();
            stack.caps.pop_back();
        }
        if( size!=stack.bands.size() && tryStack(stack)==ok ) return;
        // The first undamaged layer can itself provide the transition,
        // retaining the original wall face or the original core end.
        const auto left=stack.bands.size();
        if( left>1 && !damaged(stack.caps.front()) )
        {
            stack.bottom=stack.bands.front().cell;
            stack.bands.pop_front();
            stack.caps.pop_front();
        }
        if( stack.bands.size()>1 && !damaged(stack.caps.back()) )
        {
            stack.top=stack.bands.back().cell;
            stack.bands.pop_back();
            stack.caps.pop_back();
        }
        if( left!=stack.bands.size() && tryStack(stack)==ok ) return;
        ++rejected_[reason];
    }

    // A single coarse cell can still have one side panel per original
    // layer. Recover complete rings without touching the wall, the outside
    // panels or their neighbours. Every retained ring becomes a shared face.
    void restoreColumn(label c)
    {
        const auto& shell=cells_[c];
        if( shell.size()<8 || shell.size()>260 || fixed_.found(c) ) return;
        label wall=-1;
        for( label f : shell )
        {
            if( nei_[f]>=0 ) continue;
            if( wall>=0 ) return;
            wall=f;
        }
        if( wall<0 ) return;
        const label patch=mesh_.faceIsInPatch(wall);
        if( patch<0 || regions_[patch].empty() ) return;
        const word& type=mesh_.boundaries()[patch].patchType();
        if( type!="wall" && type!="patch" ) return;
        const face base=outward(wall,c);
        const label m=base.size();
        if( m<3 || m>16 || (shell.size()-2)%m ) return;
        const label n=(shell.size()-2)/m;
        if( n<2 || n>48 ) return;

        std::map<Edge,label> panels;
        for( label f : shell ) if( f!=wall )
        {
            const face g=outward(f,c);
            if( g.size()!=4 && g.size()!=m ) return;
            forAll(g,j)
                if( !panels.emplace(Edge{g[j],g.nextLabel(j)},f).second ) return;
        }
        std::vector<face> rings{base};
        std::set<label> used{wall}, vertices(base.begin(),base.end());
        const vector normal=base.normal(points_);
        Ids rows;
        for( label k=0; k<n; ++k )
        {
            const face& last=rings.back();
            face cap(m);
            for( label& a : cap ) a=-1;
            forAll(last,i)
            {
                const label a=last[i], b=last.nextLabel(i), j=last.fcIndex(i);
                const auto it=panels.find({b,a});
                if( it==panels.end() || !used.insert(it->second).second ) return;
                const face g=outward(it->second,c);
                if( g.size()!=4 ) return;
                const label u=g.nextLabel(g.which(a)), v=g.prevLabel(g.which(b));
                if( (cap[i]>=0 && cap[i]!=u) || (cap[j]>=0 && cap[j]!=v) ) return;
                cap[i]=u; cap[j]=v;
                rows.push_back(it->second);
            }
            forAll(cap,i)
                if( !vertices.insert(cap[i]).second ||
                    !((normal & (pts_[last[i]]-pts_[cap[i]]))>0) ) return;
            // Follow the bend through successive rows, while still
            // requiring the whole column to advance away from the wall.
            const vector next=cap.normal(points_);
            if( (last.normal(points_) & next)<0.94 || (normal & next)<0.35 ) return;
            rings.push_back(std::move(cap));
        }
        label top=-1;
        for( label f : shell ) if( !used.count(f) ) top=f;
        if( top<0 || face::compare(outward(top,c),rings.back())!=-1 ) return;

        ++stats_.collapsedColumns;
        auto attemptCuts=[&](const Ids& cuts)
        {
            Trial t;
            label current=t.slot(c);
            t.add(face(base),current,-1,-1,wall);
            for( label k=1; k<=n; ++k )
            {
                for( label i=0; i<m; ++i )
                {
                    const label f=rows[(k-1)*m+i];
                    t.add(outward(f,c),current,-1,across(f,c),f);
                }
                if( std::find(cuts.begin(),cuts.end(),k)==cuts.end() ) continue;
                const label next=t.slot(c);
                t.add(face(rings[k]),next,current,-1,-1);
                current=next;
            }
            t.add(outward(top,c),current,-1,across(top,c),top);
            // The old centre represents the whole column. For a newly
            // exposed layer use its two measured rings as the spacing
            // reference. Also bound every child's share of the volume.
            const auto mid=[&](label k){ return rings[k].centre(points_); };
            const scalar expected=0.5*(normal & (mid(0)-mid(cuts.front())));
            label repaired=0;
            if( !(expected>VSMALL) || check(t,Stack(),repaired,expected)!=ok ) return false;
            label start=0;
            for( label i=0; i<=label(cuts.size()); ++i )
            {
                const label end=i<label(cuts.size()) ? cuts[i] : n;
                const vector area=0.5*(rings[start].area(points_)+rings[end].area(points_));
                const scalar share=area & (mid(start)-mid(end));
                if( !(t.cells[i].v>0.5*share && t.cells[i].v<1.5*share) ) return false;
                start=end;
            }
            ++stats_.restoredColumns;
            stats_.restoredLayers+=t.parent.size();
            stats_.restoredFaces+=repaired;
            // Direct neighbours must not replace our shared face twice.
            // Two repairs may border the same untouched external cell.
            fixed_.insert(c);
            for( const auto& s : t.pieces ) if( s.external>=0 ) fixed_.insert(s.external);
            extraCells_+=cuts.size();
            accepted_.push_back(std::move(t));
            return true;
        };

        // Keep the first row whenever possible. A warped cap in the
        // middle need not cost every layer between it and the wall.
        // Try closing one gap at a time, from the core towards the wall.
        Ids all;
        for( label k=1; k<n; ++k ) all.push_back(k);
        if( attemptCuts(all) ) return;
        for( label gap=1; gap<=3 && gap<n-1; ++gap )
            for( label first=n-1-gap; first>=1; --first )
            {
                Ids cuts(all);
                cuts.erase(cuts.begin()+first,cuts.begin()+first+gap);
                if( attemptCuts(cuts) ) { ++stats_.adaptiveColumns; return; }
            }
        for( label start=2; start<n; ++start )
            if( attemptCuts(Ids(all.begin()+start-1,all.end())) ) return;
        for( label i=1; i<n-1; ++i ) if( attemptCuts({i}) ) return;
    }

    struct Hinge { label left, right, from, to; };

    // All parents have the same cell-set membership. Keep the surviving
    // shell polygons, their external neighbours and their patch addresses.
    // Record every old internal panel so it can be replaced exactly once.
    bool cavityShell
    (
        Trial& shell, Ids& divider, std::vector<Hinge>& hinges,
        std::map<Edge,label>& edge
    )
    {
        const Ids& parents=shell.parent;
        polyMeshGenModifier mod(mesh_);
        for( const auto& kv : mod.cellSubsetsAccess() )
            for( label c : parents )
                if( kv.second.contains(c)!=kv.second.contains(parents.front()) ) return false;
        for( size_t j=0; j<parents.size(); ++j )
        {
            const label c=parents[j];
            if( fixed_.found(c) ) return false;
            for( label h : cells_[c] )
            {
                const label d=across(h,c);
                if( std::find(parents.begin(),parents.end(),d)!=parents.end() )
                {
                    if( own_[h]==c )
                    {
                        for( const auto& kv : mod.faceSubsetsAccess() )
                            if( kv.second.contains(h) ) return false;
                        divider.push_back(h);
                    }
                    continue;
                }
                const label id=shell.pieces.size();
                shell.add(outward(h,c),j,-1,d,h);
                const face& g=shell.pieces.back().g;
                forAll(g,i)
                {
                    const label u=g[i], v=g.nextLabel(i);
                    const auto x=edge.emplace(edgeKey(u,v),hinges.size());
                    if( x.second ) hinges.push_back({id,-1,u,v});
                    else
                    {
                        auto& e=hinges[x.first->second];
                        if( e.right>=0 || e.from!=v || e.to!=u ) return false;
                        e.right=id;
                    }
                }
            }
        }
        for( const auto& e : hinges ) if( e.right<0 ) return false;
        return !divider.empty();
    }

    // The trials at one cavity. Hardly any succeeds, so they are made on
    // all threads, each with trial points of its own and nothing accepted.
    // Those that succeeded are then made again one after the other. One
    // that failed would fail then as well: what is accepted only takes
    // cells away from the others, never changes the neighbour of a free one.
    struct Refill
    {
        bool ahead=false, found=false;
        label trials=0, multi=0;    // made here
        label most=0, mostMulti=0;  // allowed
        label first=-1, points=0;   // ahead: where its trial points start
        label rejected[nReasons]={};
    };
    static constexpr label refillPoints=128;

    label trialPoint(Refill& r, const point& x)
    {
        if( !r.ahead )
        {
            pts_.append(x);
            return pts_.size()-1;
        }
        if( r.points>=refillPoints ) FatalErrorInFunction << "too many trial points" << exit(FatalError);
        pts_[r.first+r.points]=x;
        return r.first+r.points++;
    }

    void dropPoints(Refill& r, const label size)
    {
        if( r.ahead ) r.points=0;
        else pts_.setSize(size);
    }

    void addRefill(const Refill& r, const label trials, const label multi)
    {
        stats_.refillTrials+=trials;
        stats_.multiTrials+=multi;
        for( label k=0; k<nReasons; ++k ) rejected_[k]+=r.rejected[k];
    }

    // Work on n cavities in their order: make(i,r) makes the trials at one,
    // allowed(r) sets how many it may make, blocked(i) tells whether a cell
    // of it has been used since.
    template<class Make, class Allowed, class Blocked>
    void refillAll(const label n, const Make& make, const Allowed& allowed, const Blocked& blocked)
    {
        const label nt=threadBudget::requested();
        for( label from=0; from<n; )
        {
            Refill left;
            allowed(left);
            if( left.most<=0 && left.mostMulti<=0 ) return;
            const label count=Foam::min(n-from,16*nt);
            std::vector<Refill> runs(count);
            if( nt>1 && count>1 )
            {
                const label size=pts_.size();
                pts_.setSize(size+nt*refillPoints);
                # ifdef USE_OMP
                # pragma omp parallel for num_threads(nt) schedule(dynamic,1)
                # endif
                for( label i=0; i<count; ++i )
                {
                    # ifdef USE_OMP
                    const label me=omp_get_thread_num();
                    # else
                    const label me=0;
                    # endif
                    Refill& r=runs[i];
                    r.ahead=true;
                    r.first=size+me*refillPoints;
                    r.most=left.most;
                    r.mostMulti=left.mostMulti;
                    r.found=make(from+i,r);
                }
                pts_.setSize(size);
            }
            for( label i=0; i<count; ++i )
            {
                Refill now;
                allowed(now);
                if( now.most<=0 && now.mostMulti<=0 ) return;
                if( blocked(from+i) ) continue;
                const Refill& r=runs[i];
                if( r.ahead && !r.found )
                {
                    addRefill(r,Foam::min(r.trials,Foam::max(now.most,now.mostMulti)),Foam::min(r.multi,now.mostMulti));
                    continue;
                }
                make(from+i,now);
                addRefill(now,now.trials,now.multi);
            }
            from+=count;
        }
    }

    bool acceptRefill(Trial& t, label parents, bool prune, Refill& run)
    {
        label repaired=0;
        const auto reason=check(t,Stack(),repaired,0,true);
        if( reason!=ok ) { ++run.rejected[reason]; return false; }
        scalar total=0;
        for( label j=0; j<parents; ++j )
        {
            const scalar v=oldCell(t.parent[j]).v;
            if( !(t.cells[j].v>=0.2*v && t.cells[j].v<=2.5*v) ) return false;
            total+=v;
        }
        const label count=t.cells.size();
        for( label j=parents; j<count; ++j )
            if( t.cells[j].v<0.01*total ) return false;
        if( run.ahead ) return true;
        for( label c : t.parent ) fixed_.insert(c);
        for( const Piece& s : t.pieces ) if( s.external>=0 ) fixed_.insert(s.external);
        if( prune ) prune_=true;
        ++stats_.refills;
        stats_.refillCells+=count;
        stats_.refillFaces+=repaired;
        if( parents>2 )
        {
            ++stats_.multiRefills;
            stats_.multiParents+=parents;
            stats_.multiCells+=count;
            stats_.multiFaces+=repaired;
        }
        extraCells_+=count-parents;
        accepted_.push_back(std::move(t));
        return true;
    }

    // Group cones over the outer shell into replacement polyhedra.
    // Insert dividers only between distinct groups. Never leave an old
    // divider without an address in the replacement.
    bool fillCones
    (
        const Trial& shell, const Ids& divider, const std::vector<Hinge>& hinges,
        const Ids& group, label hub, bool prune, Refill& run
    )
    {
        Trial t=shell;
        for( size_t i=0; i<group.size(); ++i )
        {
            t.pieces[i].a=group[i];
            while( label(t.parent.size())<=group[i] ) t.slot(shell.parent.front());
        }
        size_t used=0;
        for( const auto& e : hinges )
        {
            const label j=group[e.left], k=group[e.right];
            if( j==k ) continue;
            face g(3);
            g[0]=e.to; g[1]=e.from; g[2]=hub;
            const label old=used<divider.size() ? divider[used++] : -1;
            t.add(std::move(g),j,k,-1,old);
        }
        return used==divider.size() && acceptRefill(t,shell.parent.size(),prune,run);
    }

    // Remove the interface of two cells, leaving a fixed outer shell.
    // Cone its panels to an interior point and group the cones into
    // polyhedra. Adjacent panels in one group need no separating face.
    // Only the front between groups gets a triangle for each rim edge.
    // The shell may have hanging points and need not be a layer.
    bool refillPair(label f, bool expand, Refill& run)
    {
        const label a=own_[f], b=nei_[f];
        if( b<0 || fixed_.found(a) || fixed_.found(b)
         || cells_[a].size()+cells_[b].size()>64 ) return false;
        Trial shell;
        shell.slot(a); shell.slot(b);
        Ids divider;
        std::vector<Hinge> hinges;
        std::map<Edge,label> edge;
        if( !cavityShell(shell,divider,hinges,edge) || divider.size()>16 ) return false;
        polyMeshGenModifier mod(mesh_);
        // Trace the oriented seam in the shell. A branched seam, a
        // second cycle, or a point stranded inside the old divider
        // requires a different cavity. A closed fan is handled explicitly.
        Cap oldCap;
        face rim;
        if( divider.size()==1 ) rim=faces_[f];
        else if( fan(divider,a,oldCap) )
        {
            rim=oldCap.ring;
            for( const auto& kv : mod.pointSubsetsAccess() )
                if( kv.second.contains(oldCap.hub) ) return false;
            for( const auto& e : hinges )
                if( e.from==oldCap.hub || e.to==oldCap.hub ) return false;
        }
        else
        {
            oldCap.hub=-1;
            std::map<label,label> seam;
            for( const auto& e : hinges )
                if( shell.pieces[e.left].a!=shell.pieces[e.right].a
                 && !seam.emplace(e.from,e.to).second ) return false;
            if( seam.size()<3 || seam.size()>16 ) return false;
            for( label h : divider )
                for( label p : faces_[h] ) if( !seam.count(p) ) return false;
            rim.setSize(seam.size());
            label v=seam.begin()->first;
            for( label& p : rim )
            {
                p=v;
                const auto it=seam.find(v);
                if( it==seam.end() ) return false;
                v=it->second;
                seam.erase(it);
            }
            if( v!=rim[0] ) return false;
        }
        if( rim.size()<3 || rim.size()>16 ) return false;
        std::vector<Hinge> belt;
        forAll(rim,i)
        {
            const auto it=edge.find(edgeKey(rim[i],rim.nextLabel(i)));
            if( it==edge.end() ) return false;
            const auto& e=hinges[it->second];
            if( shell.pieces[e.left].a!=0 || shell.pieces[e.right].a!=1 ) return false;
            belt.push_back(e);
        }
        const point mid=rim.centre(points_);
        const Volume va=oldCell(a), vb=oldCell(b);
        if( !(va.v>VSMALL && vb.v>VSMALL) ) return false;
        // Stage a new hub. The old one remains untouched until the
        // whole replacement is accepted and unused points are removed.
        const label hub=trialPoint(run,mid);
        auto fill=[&](const Ids& group, const point& pos)
        {
            if( run.trials>=run.most ) return false;
            ++run.trials;
            pts_[hub]=pos;
            return fillCones(shell,divider,hinges,group,hub,oldCap.hub>=0,run);
        };
        Ids base;
        for( const Piece& s : shell.pieces ) base.push_back(s.a);
        // The original two groups with a new partition, then wedges
        // crossing the old interface, then separate pyramids or tets.
        std::vector<point> seeds{mid,0.5*(va.centre+vb.centre)};
        for( scalar frac : {0.3,0.6} )
        {
            for( label v : rim ) seeds.push_back((1-frac)*mid+frac*pts_[v]);
            for( const auto& v : {va,vb} ) seeds.push_back((1-frac)*mid+frac*v.centre);
        }
        for( const point& x : seeds )
        {
            if( !expand )
            {
                if( fill(base,x) ) return true;
                continue;
            }
            for( const auto& e : belt )
            {
                Ids group=base;
                group[e.left]=group[e.right]=2;
                if( fill(group,x) ) return true;
                group[e.left]=1; group[e.right]=1;
                if( fill(group,x) ) return true;
                group[e.left]=group[e.right]=0;
                if( fill(group,x) ) return true;
            }
            for( label side : {0,1} )
            {
                Ids group=base;
                label next=2;
                for( const auto& e : belt )
                {
                    label& k=group[side ? e.right : e.left];
                    if( k<2 ) k=next++;
                }
                if( fill(group,x) ) return true;
            }
            Ids pieces;
            for( size_t i=0; i<base.size(); ++i ) pieces.push_back(i);
            if( fill(pieces,x) ) return true;
        }
        dropPoints(run,hub);
        return false;
    }

    // When several failed interfaces meet, their shared cells need to
    // pass as a set. A successful trial stages the whole group at once.
    bool refillRegion(const Ids& cells, bool widen, Refill& run)
    {
        const label n=cells.size();
        if( n<3 || n>14 || run.multi>=run.mostMulti ) return false;
        label incidence=0;
        for( label c : cells )
        {
            incidence+=cells_[c].size();
            if( fixed_.found(c) || incidence>144 || !(oldCell(c).v>VSMALL) ) return false;
        }
        Trial shell;
        shell.parent=cells;
        Ids divider;
        std::vector<Hinge> hinges;
        std::map<Edge,label> edge;
        if( !cavityShell(shell,divider,hinges,edge) || divider.size()>48 ) return false;
        // Check the outer surface as a single closed, oriented shell
        // before connecting any of its edges to a new interior point.
        Ids base, indices;
        std::set<label> surface;
        for( Piece& side : shell.pieces )
        {
            base.push_back(side.a);
            indices.push_back(indices.size());
            surface.insert(side.g.begin(),side.g.end());
            side.a=0;
        }
        Volume combined;
        if( !cellGeometry(shell,indices,0,combined) ) return false;
        for( size_t i=0; i<base.size(); ++i ) shell.pieces[i].a=base[i];
        const label first=run.ahead ? run.first : label(pts_.size());
        auto budget=[&]()
        {
            if( run.multi>=run.mostMulti ) return false;
            ++run.multi;
            ++run.trials;
            return true;
        };
        auto local=[&](label c)
        {
            return label(std::find(cells.begin(),cells.end(),c)-cells.begin());
        };

        // A chain can have no single hub visible from the entire shell.
        // Keep its shared rails and give each damaged panel its own hub.
        // Accept or discard all of those interface replacements together.
        if( !widen )
        {
            bool any=false, damaged=false, sound=false;
            for( label h : divider )
            {
                if( faces_[h].size()<4 ) continue;
                any=true;
                if( bad_.found(h) ) damaged=true;
                else sound=true;
            }
            const label last=any ? (sound ? 6 : 3) : 0;
            for( label pass=damaged ? 0 : 3; pass<last && budget(); ++pass )
            {
                Trial t=shell;
                for( label h : divider )
                {
                    const label a=local(own_[h]), b=local(nei_[h]);
                    const face& g=faces_[h];
                    if( g.size()<4 || (!bad_.found(h) && pass<3) )
                    {
                        t.add(face(g),a,b,-1,h);
                        continue;
                    }
                    point x=g.centre(points_);
                    if( pass%3 )
                    {
                        const point between=0.5*(oldCell(own_[h]).centre+oldCell(nei_[h]).centre);
                        x+=(pass%3==1 ? 0.2 : -0.2)*(between-x);
                    }
                    const label hub=trialPoint(run,x);
                    forAll(g,i)
                    {
                        face tri(3);
                        tri[0]=g[i]; tri[1]=g.nextLabel(i); tri[2]=hub;
                        t.add(std::move(tri),a,b,-1,i ? -1 : h);
                    }
                }
                if( (run.ahead ? run.points>0 : pts_.size()>first) && acceptRefill(t,n,false,run) ) return true;
                dropPoints(run,first);
            }
        }

        // Repartition the whole cavity. Protect any old interior points
        // that carry a named set, as well as the immutable exterior.
        bool prune=false;
        polyMeshGenModifier mod(mesh_);
        for( label h : divider )
            for( label v : faces_[h] )
                if( !surface.count(v) )
                {
                    for( const auto& kv : mod.pointSubsetsAccess() )
                        if( kv.second.contains(v) ) return false;
                    prune=true;
                }
        std::vector<Hinge> seam;
        std::map<label,std::set<label>> slots;
        for( const auto& e : hinges )
        {
            const label j=base[e.left], k=base[e.right];
            if( j==k ) continue;
            seam.push_back(e);
            for( label v : {e.from,e.to} ) { slots[v].insert(j); slots[v].insert(k); }
        }
        if( seam.empty() ) return false;
        point mean=Zero, junction=Zero;
        label count=0;
        for( const auto& kv : slots )
        {
            mean+=pts_[kv.first];
            if( kv.second.size()>=3 ) { junction+=pts_[kv.first]; ++count; }
        }
        mean/=scalar(slots.size());
        std::vector<point> seeds{combined.centre,mean};
        if( count ) seeds.push_back(junction/scalar(count));
        for( label h : divider )
            if( bad_.found(h) ) seeds.push_back(0.5*(mean+faces_[h].centre(points_)));
        for( label c : cells ) seeds.push_back(0.5*(mean+oldCell(c).centre));
        trialPoint(run,mean);
        for( const point& x : seeds )
        {
            if( run.multi>=run.mostMulti ) break;
            pts_[first]=x;
            if( !widen )
            {
                if( budget() && fillCones(shell,divider,hinges,base,first,prune,run) ) return true;
                continue;
            }
            for( const auto& e : seam )
            {
                if( run.multi>=run.mostMulti ) break;
                Ids group=base;
                group[e.left]=group[e.right]=n;
                if( budget() && fillCones(shell,divider,hinges,group,first,prune,run) ) return true;
                for( label i : {e.left,e.right} )
                {
                    group[e.left]=group[e.right]=base[i];
                    if( budget() && fillCones(shell,divider,hinges,group,first,prune,run) ) return true;
                }
            }
        }
        dropPoints(run,first);
        return false;
    }

    void refillRegions(const labelList& sites)
    {
        std::map<label,Ids> edges;
        for( label f : sites )
        {
            const label a=own_[f], b=nei_[f];
            if( b<0 ) continue;
            edges[a].push_back(b);
            edges[b].push_back(a);
        }
        std::vector<Ids> groups;
        std::set<label> visited;
        for( const auto& seed : edges )
        {
            if( !visited.insert(seed.first).second ) continue;
            Ids cells{seed.first};
            for( size_t i=0; i<cells.size(); ++i )
            {
                for( label c : edges.at(cells[i]) )
                    if( visited.insert(c).second ) cells.push_back(c);
            }
            if( cells.size()>=3 && cells.size()<=14 ) groups.push_back(std::move(cells));
        }
        // The pair search may already have spent its entire budget.
        // Allow at most 48,000 additional trials. Reserve at least a
        // third for widening a cavity through an adjacent cell.
        const auto tryRegions=[&](const std::vector<Ids>& regions, bool widen, label whole, label each)
        {
            refillAll
            (
                regions.size(),
                [&](label i, Refill& r) { return refillRegion(regions[i],widen,r); },
                [&](Refill& r) { r.mostMulti=Foam::min(whole-stats_.multiTrials,each); },
                [&](label i)
                {
                    for( label c : regions[i] ) if( fixed_.found(c) ) return true;
                    return false;
                }
            );
        };
        for( bool widen : {false,true} ) tryRegions(groups,widen,32000,512);
        // A cell with one failing face can still need both of its
        // neighbours. Grow the smallest connected groups first, trying
        // a third cell around a common edge before a longer chain.
        std::set<Ids> seen;
        std::vector<Ids> extra;
        for( label f : sites )
        {
            if( extra.size()>=2000 ) break;
            Ids pair{own_[f]};
            if( nei_[f]>=0 ) pair.push_back(nei_[f]);
            if( fixed_.found(pair[0]) || (pair.size()>1 && fixed_.found(pair[1])) ) continue;
            if( cells_[pair[0]].size()>144 ) continue;
            std::map<label,label> adj;
            for( label c : pair )
                for( label h : cells_[c] )
                {
                    const label d=across(h,c);
                    if( d<0 || fixed_.found(d) || std::find(pair.begin(),pair.end(),d)!=pair.end() )
                        continue;
                    adj[d]|=(c==pair.front() ? 1 : 2);
                }
            auto offer=[&](Ids region)
            {
                if( extra.size()>=2000 ) return;
                std::sort(region.begin(),region.end());
                if( seen.insert(region).second ) extra.push_back(region);
            };
            if( pair.size()==2 )
            {
                for( const auto& kv : adj ) if( kv.second==3 )
                    offer({pair[0],pair[1],kv.first});
            }
            else
                for( const auto& kv : adj ) if( cells_[kv.first].size()<=144 )
                    for( label h : cells_[kv.first] )
                    {
                        label d=across(h,kv.first);
                        if( d>kv.first && adj.count(d) )
                            offer({pair[0],kv.first,d});
                    }
        }
        for( bool wide : {false,true} ) tryRegions(extra,wide,48000,256);
        Info<< "Expanded cavities: " << stats_.multiRefills << " of " << stats_.multiTrials
            << " trials, " << stats_.multiParents << " original cells, " << stats_.multiCells
            << " replacement cells, " << stats_.multiFaces << " repaired faces" << endl;
    }

    // Rebuild a strip as one transaction. A face that was external
    // to both columns must be tested once against BOTH new centres.
    // An unchanged pair of core cells can also share such a face.
    bool stitch(Trial& left, const Trial& right, bool requireMate=true)
    {
        const label offset=left.parent.size();
        std::set<label> cells(left.parent.begin(),left.parent.end());
        for( label c : right.parent ) if( cells.count(c) ) return false;
        left.parent.insert(left.parent.end(),right.parent.begin(),right.parent.end());
        std::map<label,label> peer;
        for( size_t i=0; i<left.pieces.size(); ++i )
        {
            const auto& panel=left.pieces[i];
            if( panel.external>=0 && !peer.emplace(panel.original,i).second ) return false;
        }
        bool shared=false;
        for( const Piece& panel : right.pieces )
        {
            if( panel.external>=0 && cells.count(panel.external) )
            {
                auto it=peer.find(panel.original);
                if( it==peer.end() ) return false;
                Piece& mate=left.pieces[it->second];
                if( mate.external!=right.parent[panel.a]
                 || left.parent[mate.a]!=panel.external
                 || face::compare(mate.g,panel.g)!=-1 ) return false;
                mate.b=offset+panel.a;
                mate.external=-1;
                peer.erase(it);
                shared=true;
            }
            else left.add(panel.g,offset+panel.a,panel.b>=0 ? offset+panel.b : -1,
                panel.external,panel.original);
        }
        left.replacesHubs |= right.replacesHubs;
        return shared || !requireMate;
    }

    // Give adjacent columns a common growth profile, using actual
    // row thickness (volume / section area). Blend interior points
    // toward a straight path, without changing either end of a rail.
    bool grade(const Stack& a, Trial& u, const Stack& b, Trial& v, bool reverse)
    {
        const label n=a.bands.size();
        auto schedule=[&](const Stack& stack)
        {
            std::vector<scalar> height{0};
            for( size_t k=0; k<stack.bands.size(); ++k )
            {
                const scalar area=mag(stack.caps[k].ring.area(points_));
                const scalar volume=oldCell(stack.bands[k].cell).v;
                if( !(area>VSMALL && volume>VSMALL) ) return std::vector<scalar>();
                height.push_back(height.back()+volume/area);
            }
            const scalar total=height.back();
            for( scalar& h : height ) h/=total;
            return height;
        };
        const auto x=schedule(a), y=schedule(b);
        if( x.empty() || y.empty() ) return false;
        auto move=[&](const Stack& stack, Trial& t, label k, scalar fraction)
        {
            const point ideal=(1-fraction)*t.centres.front()+fraction*t.centres.back();
            vector delta=0.5*(ideal-t.centres[k]);
            const scalar sweep=mag(delta & stack.caps[k].ring.area(points_));
            const scalar limit=0.12*Foam::min(oldCell(stack.bands[k-1].cell).v,
                oldCell(stack.bands[k].cell).v);
            if( sweep>limit ) delta*=limit/sweep;
            t.centres[k]+=delta;
        };
        for( label k=1; k<n; ++k )
        {
            const label j=reverse ? n-k : k;
            const scalar fraction=0.5*(x[k]+(reverse ? 1-y[j] : y[j]));
            move(a,u,k,fraction);
            move(b,v,j,reverse ? 1-fraction : fraction);
        }
        return true;
    }

    // Two complete stacks, their shared strip and both transitions
    // must be valid at once. Keep every original row and wall corner.
    bool regeneratePair(const Stack& a, const Stack& b, bool reverse)
    {
        const label n=a.bands.size();
        for( bool search : {false,true} )
        {
            if( search && a.bottom>=0 && a.top>=0 && b.bottom>=0 && b.top>=0 ) break;
            for( bool graded : {true,false} )
            {
                Trial u,v;
                if( !position(a,u,search) || !position(b,v,search) ) break;
                // Unmatched layer counts retain their own schedules. The
                // joint test sews their actual side faces by original ID,
                // including all the hanging vertices at a layer termination.
                if( graded && (a.bands.size()!=b.bands.size() || !grade(a,u,b,v,reverse)) ) continue;
                const label size=pts_.size();
                if( build(a,u) && build(b,v) )
                {
                    for( label layout=0; layout<4 && stats_.regionalTrials<6000; ++layout )
                    {
                        // The shared panels may require different sector
                        // widths on the two sides of the strip.
                        Trial left=(layout&1) ? grouped(u,n,2,0) : u;
                        const Trial right=(layout&2) ? grouped(v,b.bands.size(),2,0) : v;
                        ++stats_.regionalTrials;
                        if( !stitch(left,right) ) break;
                        label repaired=0;
                        if( check(left,a,repaired,0,false,&b,&right)!=ok ) continue;
                        for( label c : left.parent ) fixed_.insert(c);
                        for( const auto& s : left.pieces )
                            if( s.external>=0 ) fixed_.insert(s.external);
                        ++stats_.regionalRepairs;
                        stats_.regionalBands+=n+b.bands.size();
                        if( a.bands.size()!=b.bands.size() ) ++stats_.unequalBands;
                        stats_.regionalFaces+=repaired;
                        extraCells_+=(left.width-1)*n+(right.width-1)*b.bands.size();
                        prune_ |= left.replacesHubs;
                        accepted_.push_back(std::move(left));
                        return true;
                    }
                }
                pts_.setSize(size);
            }
        }
        return false;
    }

    // Match by the labelled panels, not by distance. Adjacent rails
    // can run in reverse order if the seed is an internal face.
    void regional(const labelList& sites)
    {
        std::set<Edge> tried;
        label visits=0;
        for( label seed : sites )
        {
            if( stats_.regionalTrials>=6000 || extraCells_>=150000 || visits>=8000 ) break;
            if( visited_.found(seed) || faces_[seed].size()<4 || faces_[seed].size()>16 ) continue;
            Stack a;
            ++visits;
            if( !discover(seed,a) || a.bands.size()<2 ) continue;
            for( const Cap& cap : a.caps )
                for( label f : cap.source ) visited_.insert(f);
            const label n=a.bands.size();
            const auto& start=a.caps.front();
            forAll(start.ring,i)
            {
                if( stats_.regionalTrials>=6000 || visits>=8000 ) break;
                // Follow the same neighbour along the full strip.
                Ids strip;
                for( const Band& band : a.bands )
                {
                    const Ids& row=band.sides[i];
                    const label c=across(row.front(),band.cell);
                    if( c<0 || fixed_.found(c) || !std::all_of(row.begin(),row.end(),
                        [&](label h){return across(h,band.cell)==c;}) ) break;
                    strip.push_back(c);
                }
                if( strip.empty() || (label(strip.size())!=n && nei_[start.source.front()]>=0)
                 || !tried.insert(edgeKey(a.bands[0].cell,strip[0])).second )
                    continue;
                const label x=start.ring[i], y=start.ring.nextLabel(i);
                label faceId=-1;
                for( label f : cells_[strip.front()] )
                {
                    if( across(f,strip.front())==a.bands[0].cell ) continue;
                    const face& g=faces_[f];
                    const label j=g.which(x);
                    if( j<0 || (g.prevLabel(j)!=y && g.nextLabel(j)!=y) ) continue;
                    if( faceId>=0 ) { faceId=-1; break; }
                    faceId=f;
                }
                if( faceId<0 || faces_[faceId].size()<3 || faces_[faceId].size()>16 ) continue;
                if( nei_[start.source.front()]<0 && (nei_[faceId]>=0 ||
                    mesh_.faceIsInPatch(start.source.front())!=mesh_.faceIsInPatch(faceId)) )
                    continue;
                ++visits;
                Stack b;
                if( !discover(faceId,b) ) continue;
                if( b.bands.size()!=a.bands.size() )
                {
                    if( nei_[start.source.front()]<0 && b.bands.size()>=2
                     && regeneratePair(a,b,false) ) break;
                    continue;
                }
                const bool reverse=b.bands[0].cell!=strip[0];
                bool aligned=label(strip.size())==n;
                for( label k=0; aligned && k<n; ++k )
                    if( b.bands[reverse ? n-1-k : k].cell!=strip[k] ) aligned=false;
                if( aligned && regeneratePair(a,b,reverse) ) break;
            }
        }
    }

    // Insert a transition on just one side of an interface. The
    // neighbouring prism keeps its rows. Its cap may receive triangles
    // but all the new tetrahedra/pyramids lie on the core side. With
    // an intact cap even the neighbour's face list stays unchanged.
    bool transitionCells(label c, label f, label mode, label layout, scalar inset)
    {
        const label d=across(f,c);
        Trial t;
        label neighbour=-1;
        const point mid=faces_[f].centre(points_);
        const Volume parent=oldCell(c);
        if( mode && d>=0 )
        {
            neighbour=t.slot(d);
            for( label h : cells_[d] )
            {
                if( h==f ) continue;
                if( across(h,d)==c ) return false;
                t.add(outward(h,d),neighbour,-1,across(h,d),h);
            }
        }
        const label start=t.parent.size();
        const label hub=pts_.size();
        pts_.append((1-inset)*parent.centre+inset*mid);
        if( mode )
        {
            const point between=0.5*(parent.centre+oldCell(d).centre);
            pts_.append(mid+0.2*(mode-2)*(between-mid));
        }

        // Group only adjoining cones. Each exposed base is one
        // pyramid or tetrahedron. The remaining shell closes against
        // the same radial triangles and retains its original panels.
        label bulk=-1, pyramids=0, tets=0;
        std::map<Edge,label> rim;
        bool valid=true;
        auto base=[&](face g,label original,bool single)
        {
            label slot;
            if( single )
            {
                slot=t.slot(c);
                if( g.size()==3 ) ++tets;
                else ++pyramids;
            }
            else
            {
                if( bulk<0 ) bulk=t.slot(c);
                slot=bulk;
            }
            const label b=original==f ? neighbour : -1;
            forAll(g,i)
                if( !rim.emplace(Edge(g[i],g.nextLabel(i)),slot).second ) valid=false;
            t.add(std::move(g),slot,b,b>=0 ? -1 : across(original,c),original);
        };
        for( label h : cells_[c] )
        {
            face g=outward(h,c);
            if( h==f && mode )
            {
                forAll(g,i)
                {
                    face tri(3);
                    tri[0]=g[i]; tri[1]=g.nextLabel(i); tri[2]=hub+1;
                    base(std::move(tri),h,true);
                }
            }
            else
            {
                // Layout 0 inserts just the cap. Layout 1 keeps one
                // residual polyhedron behind the band of transition
                // cells. Layout 2 also separates the remaining cones.
                bool single=h==f || layout==2;
                if( layout==1 ) forAll(g,i)
                {
                    const label j=faces_[f].which(g[i]);
                    if( j>=0 && (faces_[f].nextLabel(j)==g.nextLabel(i)
                              || faces_[f].prevLabel(j)==g.nextLabel(i)) ) single=true;
                }
                single=single && g.size()<=4;
                base(std::move(g),h,single);
            }
        }
        if( !valid || t.parent.size()<=size_t(start+1) || pyramids+tets==0 ) return false;
        for( const auto& entry : rim )
        {
            const label a=entry.first.first, b=entry.first.second;
            auto it=rim.find({b,a});
            if( it==rim.end() ) return false;
            if( a>b || it->second==entry.second ) continue;
            face triangle(3);
            triangle[0]=b; triangle[1]=a; triangle[2]=hub;
            t.add(std::move(triangle),entry.second,it->second,-1,-1);
        }
        label repaired=0;
        const rejection reason=check(t,Stack(),repaired,0,true);
        if( reason!=ok ) { ++rejected_[reason]; return false; }
        if( neighbour>=0 )
        {
            const scalar change=mag(t.cells[neighbour].v-oldCell(d).v);
            if( change>0.10*Foam::min(parent.v,oldCell(d).v) ) return false;
        }
        for( size_t j=start; j<t.cells.size(); ++j )
            if( !(t.cells[j].v>=0.01*parent.v) ) return false;
        for( label id : t.parent ) fixed_.insert(id);
        for( const auto& side : t.pieces ) if( side.external>=0 ) fixed_.insert(side.external);
        ++stats_.hybridRepairs;
        stats_.hybridTets+=tets;
        stats_.hybridPyramids+=pyramids;
        stats_.hybridFaces+=repaired;
        extraCells_+=t.parent.size()-start-1;
        accepted_.push_back(std::move(t));
        return true;
    }

    void hybrid(const labelList& sites)
    {
        // Give each failed interface both choices of core cell before
        // attempting deeper subdivisions or indirect wall repairs.
        polyMeshGenModifier mod(mesh_);
        std::vector<Edge> direct, nearby;
        std::set<Edge> seen;
        for( label f : sites )
        {
            if( seen.size()>=24000 ) break;
            for( label c : {own_[f],nei_[f]} )
            {
                if( c<0 || fixed_.found(c) || cells_[c].size()>24 ) continue;
                if( nei_[f]>=0 ) direct.emplace_back(c,f);
                for( label h : cells_[c] )
                    if( nei_[h]>=0 && !bad_.found(h) && seen.emplace(c,h).second )
                        nearby.emplace_back(c,h);
            }
        }
        for( label pass=0; pass<3; ++pass )
        {
            const label limit=pass==0 ? 12000 : (pass==1 ? 24000 : 32000);
            for( const Edge& pair : (pass==2 ? nearby : direct) )
            {
                if( stats_.hybridTrials>=limit || extraCells_>=150000 ) break;
                const label c=pair.first, f=pair.second, d=across(f,c);
                if( fixed_.found(c) || fixed_.found(d) || faces_[f].size()>16
                 || !(oldCell(c).v>VSMALL) ) continue;
                bool split=faces_[f].size()>3 && cells_[d].size()<=24;
                for( const auto& kv : mod.faceSubsetsAccess() )
                    if( kv.second.contains(f) ) split=false;
                const label size=pts_.size();
                for( label mode : {0,2,1,3} )
                {
                    if( (mode && !split) || (mode==0 && faces_[f].size()>4)
                     || (pass==0 && mode!=0 && mode!=2)
                     || (pass==1 && (mode==0 || mode==2)) || (pass==2 && mode) ) continue;
                    for( label layout=0; layout<3; ++layout )
                    {
                        for( scalar inset : {0.0,0.4,-0.3} )
                        {
                            if( stats_.hybridTrials>=limit ) break;
                            ++stats_.hybridTrials;
                            if( transitionCells(c,f,mode,layout,inset) ) break;
                            pts_.setSize(size);
                        }
                        if( fixed_.found(c) ) break;
                    }
                    if( fixed_.found(c) ) break;
                }
            }
        }
    }

    // Retain the first sector at the original cell index. Shared panels
    // keep their face index and patch. Insert additional internal faces
    // immediately before the boundary, then expand each patch in order.
    // A worker owns its compact points and trial topology. Its only input
    // is a closed cavity with the incident outside centres already measured.
    // Never grow pointsAccess(), modify addressing, or call the lazy geometry
    // caches while a different thread is reading the mesh.
    struct Interior
    {
        Trial shell, winner;
        Ids divider, vertices;
        std::vector<Hinge> rim;
        std::vector<Volume> original;
        std::vector<point> outside;
        std::vector<localRepair::Quality> prior;
        pointField x;
        label trials=0, freeTrials=0;
        face rimLoop;
        bool prune=false;
    };

    bool takeInterior(const Ids& group, Interior& p)
    {
        if( group.size()<2 || group.size()>12 ) return false;
        label incidence=0;
        for( label c : group )
        {
            incidence+=cells_[c].size();
            if( fixed_.found(c) || incidence>128 ) return false;
            const Volume v=oldCell(c);
            if( !(v.v>VSMALL) ) return false;
            p.original.push_back(v);
        }
        p.shell.parent=group;
        std::map<Edge,label> index;
        if( !cavityShell(p.shell,p.divider,p.rim,index) || p.divider.size()>40 ) return false;
        std::map<label,label> local;
        auto vertex=[&](label v)
        {
            const auto entry=local.emplace(v,p.vertices.size());
            if( entry.second ) p.vertices.push_back(v);
            return entry.first->second;
        };
        Ids ids, slots;
        bool badInside=false;
        for( label f : p.divider ) badInside|=bad_.found(f);
        if( !badInside ) return false;
        for( Piece& s : p.shell.pieces )
        {
            // Grow through failed interior dividers, never through a wall.
            if( bad_.found(s.original) ) return false;
            p.outside.push_back(s.external>=0 ? oldCell(s.external).centre : point(Zero));
            p.prior.push_back(oldFace(s.original));
            for( label& v : s.g ) v=vertex(v);
            slots.push_back(s.a);
            ids.push_back(ids.size());
            s.a=0;
        }
        for( Hinge& e : p.rim ) { e.from=local.at(e.from); e.to=local.at(e.to); }
        polyMeshGenModifier mod(mesh_);
        for( label f : p.divider ) for( label v : faces_[f] )
            if( !local.count(v) )
            {
                for( const auto& kv : mod.pointSubsetsAccess() )
                    if( kv.second.contains(v) ) return false;
                p.prune=true;
            }
        p.x.setSize(p.vertices.size()+3);
        for( size_t i=0; i<p.vertices.size(); ++i ) p.x[i]=pts_[p.vertices[i]];
        Volume whole;
        if( !geometryAt(p.shell,ids,0,whole,p.x) ) return false;
        for( size_t i=0; i<slots.size(); ++i ) p.shell.pieces[i].a=slots[i];
        return true;
    }

    // Check compact proposals independently, then repeat the full admission
    // test in mesh coordinates in the serial commit step.
    static bool validInterior(Interior& p, Trial& t, const scalar target)
    {
        const size_t n=t.parent.size(), outside=p.shell.pieces.size();
        std::vector<Volume> v(n);
        std::vector<Ids> sides(n);
        for( size_t j=0; j<t.pieces.size(); ++j )
        {
            const auto& s=t.pieces[j];
            sides[s.a].push_back(j);
            if( s.b>=0 ) sides[s.b].push_back(j);
        }
        scalar sum=0, was=0;
        for( size_t j=0; j<n; ++j )
        {
            if( !geometryAt(t,sides[j],j,v[j],p.x) ) return false;
            const scalar old=p.original[j].v;
            if( !(v[j].v>0.20*old && v[j].v<2.5*old) ) return false;
            was+=old;
            sum+=v[j].v;
        }
        if( !(mag(sum-was)<1e-6*was) ) return false;
        for( size_t j=0; j<t.pieces.size(); ++j )
        {
            const auto& s=t.pieces[j];
            const bool shell=j<outside;
            const auto prior=shell ? p.prior[j] : localRepair::Quality();
            const auto& a=v[s.a].centre;
            const bool inner=s.b>=0 || s.external>=0;
            const point b=s.b>=0 ? v[s.b].centre : (inner ? p.outside[j] : a);
            localRepair::Quality q;
            localRepair::checkPiece(s.g,p.x,a,b,inner,q);
            if( q.bad || q.invalid || q.angle>Foam::max(scalar(70),prior.angle)+1e-8
             || q.skew>Foam::max(target,prior.skew)+1e-9
             || q.weight+1e-12<Foam::min(scalar(0.05),prior.weight)
             || (!inner && !(q.distance>=0.8*prior.distance && q.distance<=1.2*prior.distance)) )
                return false;
        }
        return true;
    }

    // A long or bent interface can require two distinct centres of its
    // own. Reconstruct its perimeter from the shell, so this also works
    // when the old divider is already several panels. Sweep each of two
    // connected arcs onto its own point, then cap both ends of the gap.
    static bool splitDivider(Interior& p, const scalar target)
    {
        if( p.original.size()!=2 ) return false;
        std::map<label,label> next;
        for( const auto& e : p.rim )
        {
            const label a=p.shell.pieces[e.left].a, b=p.shell.pieces[e.right].a;
            if( a==b ) continue;
            if( !next.emplace(a ? e.from : e.to, a ? e.to : e.from).second ) return false;
        }
        const label n=next.size();
        if( n<4 || n>20 || label(p.divider.size())>n+4 ) return false;
        face g(n);
        label vertex=next.begin()->first;
        for( label& v : g )
        {
            const auto it=next.find(vertex);
            if( it==next.end() ) return false;
            v=vertex;
            vertex=it->second;
            next.erase(it);
        }
        if( vertex!=g[0] ) return false;
        p.rimLoop=g;
        if( label(p.divider.size())>n+2 ) return false;
        auto& x=p.x;
        const label l=p.vertices.size(), r=l+1;
        const point mid=g.centre(x);
        const point between=0.5*(p.original[0].centre+p.original[1].centre);
        const vector normal=g.normal(x);
        const vector slide=((between-mid)&normal)*normal;
        for( label span=n/2; span>=2; --span )
        for( label i=0; i<(span*2==n ? span : n) && p.trials<48; ++i )
        {
            const label j=(i+span)%n;
            point a=Zero, b=Zero;
            for( label k=1; k<span; ++k ) a+=x[g[(i+k)%n]];
            for( label k=span+1; k<n; ++k ) b+=x[g[(i+k)%n]];
            a/=scalar(span-1); b/=scalar(n-span-1);
            Trial t=p.shell;
            size_t d=0;
            auto triangle=[&](label u,label v,label w)
            {
                face side(3);
                side[0]=u; side[1]=v; side[2]=w;
                t.add(std::move(side),0,1,-1,d<p.divider.size() ? p.divider[d++] : -1);
            };
            for( label k=0; k<n; ++k )
                triangle(g[(i+k)%n],g[(i+k+1)%n],k<span ? l : r);
            triangle(l,g[j],r);
            triangle(r,g[i],l);
            for( const scalar width : {0.40,0.20,0.65} )
            for( label mode=0; mode<3; ++mode )
            {
                const point ref=mode==1 ? mid+slide : mid;
                x[l]=ref+width*(a-ref); x[r]=ref+width*(b-ref);
                if( mode==2 )
                {
                    x[l]-=((x[l]-mid)&normal)*normal;
                    x[r]-=((x[r]-mid)&normal)*normal;
                }
                ++p.trials;
                if( !validInterior(p,t,target) ) continue;
                p.winner=std::move(t);
                return true;
            }
        }
        return false;
    }

    // Two interior poles give the shell a volume bridge instead of requiring
    // visibility from a single point. Each shell panel sweeps to one pole.
    // An edge between opposite sweeps bounds a tetrahedron on the pole axis.
    // Join the tetrahedra to either side and cancel all same-cell faces.
    // The shell loop orientation fixes every edge of the new interfaces.
    static void growInterior(Interior& p, const scalar target)
    {
        if( splitDivider(p,target) ) return;
        const label left=p.vertices.size(), right=left+1;
        const label np=p.original.size(), nf=p.shell.pieces.size();
        const auto& base=p.shell.pieces;
        auto& x=p.x;
        scalar longest=0;
        point a=Zero,b=Zero;
        for( label j=0; j<np; ++j ) for( label k=0; k<j; ++k )
        {
            const scalar span=magSqr(p.original[k].centre-p.original[j].centre);
            if( span>longest )
            {
                longest=span; a=p.original[k].centre; b=p.original[j].centre;
            }
        }
        if( longest<=VSMALL ) return;
        const vector axis=(b-a)/Foam::sqrt(longest);
        const point centre=0.5*(a+b);
        std::vector<point> mid;
        for( const auto& s : base ) mid.push_back(s.g.centre(x));
        Ids pole(nf);
        struct Belt { label lo, hi, u, v; };
        std::vector<Belt> seam;
        Ids cells;
        for( label mode=0; mode<2; ++mode )
        {
            for( label j=0; j<nf; ++j )
            {
                const point ref=mode ? mid[j] : p.original[base[j].a].centre;
                pole[j]=((ref-centre)&axis)>0 ? right : left;
            }
            seam.clear();
            std::map<label,label> next;
            bool simple=true;
            for( const auto& e : p.rim ) if( pole[e.left]!=pole[e.right] )
            {
                const bool forward=pole[e.left]==left;
                Belt step=forward ? Belt{e.left,e.right,e.from,e.to}
                                  : Belt{e.right,e.left,e.to,e.from};
                if( !next.emplace(step.u,seam.size()).second ) { simple=false; break; }
                seam.push_back(step);
            }
            if( !simple || seam.size()<3 || seam.size()>32 ) continue;
            Ids after;
            for( const auto& e : seam )
            {
                auto it=next.find(e.v);
                if( it==next.end() ) { simple=false; break; }
                after.push_back(it->second);
            }
            if( !simple ) continue;
            label pos=0;
            for( size_t i=0; i<seam.size(); ++i )
            {
                pos=after[pos];
                if( !pos && i+1<seam.size() ) simple=false;
            }
            if( !simple || pos ) continue;
            point rimCentre=Zero;
            for( const auto& e : seam ) rimCentre+=x[e.u];
            rimCentre/=scalar(seam.size());
            // An axially aligned pair makes the connecting triangles
            // nearly parallel to the cell-centre line. Tilt the poles
            // towards opposite arcs while keeping their order along it.
            const label count=seam.size();
            cells.resize(count);
            auto visible=[&]()
            {
                for( label j=0; j<nf; ++j )
                {
                    const auto& g=base[j].g;
                    forAll(g,i)
                    {
                        const vector normal=(x[g.nextLabel(i)]-x[g[i]])^(mid[j]-x[g[i]]);
                        if( !((normal&(x[g[i]]-x[pole[j]]))>VSMALL) ) return false;
                    }
                }
                for( const auto& e : seam )
                    if( !((((x[e.v]-x[e.u])^(x[left]-x[e.u]))&(x[right]-x[e.u])) < -VSMALL) )
                        return false;
                return true;
            };
            for( scalar spread : {0.16,0.38,0.70} )
            for( label shift : {0,1} )
            {
                const point h=shift ? centre : rimCentre;
                const point lo=h+spread*(a-h), hi=h+spread*(b-h);
                x[left]=lo; x[right]=hi;
                const bool axial=visible();
                for( label width : {count/2,label(1),count-1} )
                for( label start=0; start<count && p.trials<128; ++start )
                {
                    for( label j=0; j<count; ++j ) cells[j]=base[seam[j].lo].a;
                    label k=start;
                    vector offset=Zero;
                    for( label j=0; j<width; ++j )
                    {
                        const auto& e=seam[k];
                        offset+=0.5*(x[e.u]+x[e.v])-rimCentre;
                        cells[k]=base[e.hi].a;
                        k=after[k];
                    }
                    offset-=axis*(axis&offset);
                    x[left]=lo+(0.4/width)*offset;
                    x[right]=hi-(0.4/(count-width))*offset;
                    const bool tilted=visible();
                    if( !tilted && !axial ) continue;
                    Trial t=p.shell;
                    size_t used=0;
                    auto join=[&](label i,label j,label u,label v,label w)
                    {
                        if( i==j ) return;
                        face g(3);
                        g[0]=u; g[1]=v; g[2]=w;
                        t.add(std::move(g),i,j,-1,used<p.divider.size() ? p.divider[used++] : -1);
                    };
                    for( const auto& e : p.rim ) if( pole[e.left]==pole[e.right] )
                        join(base[e.left].a,base[e.right].a,e.to,e.from,pole[e.left]);
                    for( label i=0; i<count; ++i )
                    {
                        const auto& e=seam[i];
                        join(base[e.lo].a,cells[i],e.v,e.u,left);
                        join(base[e.hi].a,cells[i],e.u,e.v,right);
                        join(cells[i],cells[after[i]],e.v,right,left);
                    }
                    if( used!=p.divider.size() ) continue;
                    if( tilted )
                    {
                        ++p.trials;
                        if( validInterior(p,t,target) )
                        {
                            p.winner=std::move(t);
                            return;
                        }
                    }
                    if( axial && p.trials<128 )
                    {
                        x[left]=lo; x[right]=hi;
                        ++p.trials;
                        if( validInterior(p,t,target) )
                        {
                            p.winner=std::move(t);
                            return;
                        }
                    }
                }
                if( p.trials>=128 ) return;
            }
        }
    }

    // Preserve the cheaper two-point result. For a surviving pair with a
    // simple perimeter, replace all its internal dividers in one operation.
    static void freeInterior(Interior& p,scalar target)
    {
        if( !p.winner.parent.empty() || p.rimLoop.empty() ) return;
        independentDivider(p.rimLoop,p.x,p.vertices.size(),p.original[0].centre,
            p.original[1].centre,[&](const std::vector<face>& parts)
        {
            Trial t=p.shell;
            size_t used=0;
            for( const face& g:parts )
                t.add(g,0,1,-1,used<p.divider.size() ? p.divider[used++] : -1);
            ++p.trials;
            ++p.freeTrials;
            if( used!=p.divider.size() || !validInterior(p,t,target) ) return false;
            p.winner=std::move(t);
            return true;
        });
    }

    void repackInterior(const labelList& sites)
    {
        scopeTimer timer("cartesianMeshGenerator::repackInterior");
        label freeTrials=0,freeWins=0;
        std::map<label,Ids> edges;
        for( label h : sites ) if( nei_[h]>=0 )
        {
            edges[own_[h]].push_back(nei_[h]);
            edges[nei_[h]].push_back(own_[h]);
        }
        std::vector<Ids> patches;
        std::set<label> seen;
        for( const auto& item : edges )
        {
            if( !seen.insert(item.first).second ) continue;
            Ids group{item.first};
            for( size_t i=0; i<group.size(); ++i )
                for( label c : edges.at(group[i]) )
                    if( seen.insert(c).second ) group.push_back(c);
            if( group.size()<=12 ) patches.push_back(std::move(group));
        }
        // On the second sweep add one of the largest adjacent panels.
        // A later batch cannot consume a cell reserved by an earlier one.
        const size_t direct=patches.size();
        for( size_t j=0; j<direct && patches.size()<4096; ++j )
        {
            const Ids group=patches[j];
            if( group.size()>=12 ) continue;
            std::map<label,scalar> contact;
            for( label c : group ) for( label h : cells_[c] )
            {
                const label d=across(h,c);
                if( d>=0 && !fixed_.found(d) && !edges.count(d) )
                    contact[d]+=mag(faces_[h].area(points_));
            }
            std::vector<std::pair<scalar,label>> byArea;
            for( const auto& kv : contact ) byArea.emplace_back(-kv.second,kv.first);
            std::sort(byArea.begin(),byArea.end());
            for( size_t i=0; i<byArea.size() && i<2; ++i )
            {
                patches.push_back(group);
                patches.back().push_back(byArea[i].second);
            }
        }
        for( size_t first=0; first<patches.size() && first<4096; )
        {
            std::vector<Interior> jobs;
            jobs.reserve(128);
            const size_t stop=std::min(first<direct ? direct : patches.size(),first+128);
            for( size_t i=first; i<stop; ++i )
            {
                jobs.emplace_back();
                if( !takeInterior(patches[i],jobs.back()) ) jobs.pop_back();
            }
            first=stop;
            const label count=jobs.size();
            stats_.coreSites+=count;
            # ifdef USE_OMP
            const int nt=Foam::max(1,Foam::min(int(count),threadBudget::requested()));
            # pragma omp parallel for num_threads(nt) schedule(dynamic,1) if(count>=4)
            # endif
            for( label j=0; j<count; ++j )
            {
                growInterior(jobs[j],target_);
                freeInterior(jobs[j],target_);
            }
            for( auto& p : jobs )
            {
                stats_.coreTrials+=p.trials;
                freeTrials+=p.freeTrials;
                auto& t=p.winner;
                if( t.parent.empty() ) continue;
                bool busy=false;
                for( label c : t.parent ) if( fixed_.found(c) ) busy=true;
                if( busy ) continue;
                const label firstPoint=pts_.size();
                const label n=p.vertices.size();
                bool used[3]={false,false,false};
                for( auto& s : t.pieces ) for( label& v : s.g )
                {
                    if( v<n ) v=p.vertices[v];
                    else
                    {
                        used[v-n]=true;
                        v=firstPoint+(v-n);
                    }
                }
                if( !used[0] || !used[1] ) continue;
                pts_.append(p.x[n]); pts_.append(p.x[n+1]);
                if( used[2] ) pts_.append(p.x[n+2]);
                label repaired=0;
                if( check(t,Stack(),repaired,0,true)!=ok )
                {
                    pts_.setSize(firstPoint);
                    continue;
                }
                for( label c : t.parent ) fixed_.insert(c);
                for( const Piece& s : t.pieces ) if( s.external>=0 ) fixed_.insert(s.external);
                prune_|=p.prune;
                ++stats_.coreRepairs;
                if( used[2] ) ++freeWins;
                stats_.coreFaces+=repaired;
                stats_.coreCells+=t.parent.size();
                accepted_.push_back(std::move(t));
            }
        }
        if( freeTrials ) Info<< "Three-point dividers: " << freeWins
            << " accepted, " << freeTrials << " trials" << endl;
        if( stats_.coreSites ) Info<< "Interior repartition: " << stats_.coreRepairs
            << " accepted, " << stats_.coreSites << " cavities, " << stats_.coreTrials
            << " trials, " << stats_.coreFaces << " failed faces cleared" << endl;
    }

    // Existing split caps are a common result of the earlier repairs.
    // A genuine fan can be replaced as a unit only if its hub belongs
    // exclusively to this interface. Never truncate a named divider.
    bool replaceableFan(const Cap& cap, label lower)
    {
        if( cap.hub<0 || label(cap.source.size())!=cap.ring.size() ) return false;
        const label upper=across(cap.source.front(),lower);
        if( upper<0 || fixed_.found(upper) ) return false;
        polyMeshGenModifier mod(mesh_);
        for( const auto& kv : mod.pointSubsetsAccess() )
            if( kv.second.contains(cap.hub) ) return false;
        for( const auto& kv : mod.cellSubsetsAccess() )
            if( kv.second.contains(lower)!=kv.second.contains(upper) ) return false;
        for( label f : cap.source )
        {
            if( across(f,lower)!=upper ) return false;
            for( const auto& kv : mod.faceSubsetsAccess() )
                if( kv.second.contains(f) ) return false;
        }
        for( label c : {lower,upper} )
            for( label h : cells_[c] )
                if( faces_[h].which(cap.hub)>=0
                 && std::find(cap.source.begin(),cap.source.end(),h)==cap.source.end() )
                    return false;
        return true;
    }

    // Rebuild the wall and the volume inside a conforming ring of old
    // rails. The wall footprint is sampled on the named source region.
    // New interior sections carry its displacement through the first band
    // and shed it over the available height. The transition has no
    // unmatched faces, even when a side has several hanging nodes.
    bool wallVolume
    (
        const Stack& stack, const Ids& regions, const std::vector<scalar>& h,
        const scalar scale, const bool straight, const bool taper,
        bool& crosses, label& reason, bool& fixedWallFailure
    )
    {
        const label m=h.size()-1;
        const Cap& base=stack.caps.front();
        const label f=base.source.front(), n=base.ring.size();
        const scalar area=mag(base.ring.area(points_));
        const vector normal=base.ring.normal(points_);
        const point start=base.ring.centre(points_);
        const face& lid=stack.caps[m].ring;
        const point end=lid.centre(points_);
        const label upper=across(stack.caps[m].source.front(),stack.bands[m-1].cell);
        if( upper<0 || fixed_.found(upper) || !(h[m]>h[1]) ) return false;
        if( taper )
        {
            // Removing the central part of an interface must not merge
            // cells in different zones, or truncate a named face set.
            if( m<3 ) return false;
            polyMeshGenModifier mod(mesh_);
            for( const auto& kv : mod.cellSubsetsAccess() )
                if( kv.second.contains(stack.bands[m-1].cell)
                 != kv.second.contains(stack.bands[m-2].cell) ) return false;
            for( const auto& kv : mod.faceSubsetsAccess() )
                if( kv.second.contains(stack.caps[m-1].source.front()) ) return false;
        }
        // Straightening and tapering change only interior rows. A
        // failed wall sample is invariant for all modes at this scale.
        fixedWallFailure=true;
        std::vector<face> rings(m+1,face(n));
        forAll(base.ring,i)
        {
            const point x=start+scale*(pts_[base.ring[i]]-start);
            point q=x;
            scalar d2=GREAT;
            if( nearest_.find(regions,x,q,d2)<0 || d2>0.0025*area ) return false;
            const scalar dz=mag((q-x)&normal);
            if( dz>h[1] ) crosses=true;
            if( dz>0.75*(h[m]-h[1]) ) return false;
            const point finish=end+scale*(pts_[lid[i]]-end);
            for( label k=0; k<=m; ++k )
            {
                const face& section=stack.caps[k].ring;
                const point c=section.centre(points_);
                const point current=c+scale*(pts_[section[i]]-c);
                const scalar fade=k<=1 ? 1.0 : (h[m]-h[k])/(h[m]-h[1]);
                const point node=straight
                    ? q+(h[k]/h[m])*(finish-q)
                    : current+fade*(q-x);
                rings[k][i]=pts_.size();
                pts_.append(k==0 ? q : node);
            }
        }

        Trial t;
        std::vector<Ids> sectors(m,Ids(n+1));
        for( label k=0; k<m; ++k )
        {
            for( label i=0; i<=n; ++i )
            {
                // Terminate one outer central row at the annular band.
                // All the side panels and the first layer remain separate.
                sectors[k][i]=taper && k==m-1 && i==n
                    ? sectors[k-1][i] : t.slot(stack.bands[k].cell);
            }
        }
        // A new ring replaces the entire old top cap, including any
        // triangle fan. Rebuild the other side of every replaced panel.
        const label top=t.slot(upper);
        const Ids& oldTop=stack.caps[m].source;
        for( label panel : cells_[upper] )
            if( std::find(oldTop.begin(),oldTop.end(),panel)==oldTop.end() )
                t.add(outward(panel,upper),top,-1,across(panel,upper),panel);
        scalar newArea=0;
        std::vector<scalar> share(t.parent.size(),0);
        for( label k=0; k<=m; ++k )
        {
            const Cap& cap=stack.caps[k];
            const scalar full=mag(cap.ring.area(points_));
            const face& ring=rings[k];
            if( cap.hub>=0 ) t.replacesHubs=true;
            for( label i=0; i<=n; ++i )
            {
                // The annulus accounts for every original face ID once
                // in ring order, even where the central row terminates.
                const label source=cap.source[cap.hub>=0 && i<n ? i : 0];
                const label lower=k==0 ? -1 : sectors[k-1][i];
                const label higher=k==m ? top : sectors[k][i];
                face g;
                if( i==n ) g=ring;
                else
                {
                    g.setSize(4);
                    g[0]=cap.ring[i]; g[1]=cap.ring.nextLabel(i);
                    g[2]=ring.nextLabel(i); g[3]=ring[i];
                }
                const vector av=g.area(points_);
                const scalar a=mag(av);
                if( !(a>1e-4*full && (av & cap.ring.normal(points_))>0.80*a) )
                    return false;
                if( !k )
                {
                    newArea+=a;
                    for( label s=-1; s<g.size(); ++s )
                    {
                        const point x=s<0 ? g.centre(points_)
                            : 0.5*(pts_[g[s]]+pts_[g.nextLabel(s)]);
                        point on=x;
                        scalar d2=GREAT;
                        if( nearest_.find(regions,x,on,d2)<0 || d2>0.0025*a ) return false;
                    }
                }
                if( k<m ) share[higher]+=oldCell(stack.bands[k].cell).v*a/full;
                if( lower==higher ) continue;
                if( k==m )
                {
                    g.flip();
                    t.add(std::move(g),lower,top,-1,source);
                }
                else t.add(std::move(g),higher,lower,-1,source);
            }
            if( !k && mag(newArea-area)>0.02*area ) return false;
            fixedWallFailure=false;
        }
        for( label k=0; k<m; ++k )
        {
            const Band& band=stack.bands[k];
            for( label i=0; i<n; ++i )
            {
                const label a=sectors[k][i], b=sectors[k][(i+n-1)%n];
                const Ids& rail=band.rails[i];
                face radial(rail.size()+2);
                radial[0]=rings[k][i]; radial[1]=rings[k+1][i];
                std::reverse_copy(rail.begin(),rail.end(),radial.begin()+2);
                t.add(std::move(radial),a,b,-1,-1);
                face inner(4);
                inner[0]=rings[k][i]; inner[1]=rings[k].nextLabel(i);
                inner[2]=rings[k+1].nextLabel(i); inner[3]=rings[k+1][i];
                t.add(std::move(inner),a,sectors[k][n],-1,-1);
                for( label side : band.sides[i] )
                    t.add(outward(side,band.cell),a,-1,across(side,band.cell),side);
            }
        }
        label repaired=0;
        reason=check(t,Stack(),repaired,0,true,nullptr,nullptr,f);
        if( reason!=ok ) return false;
        reason=depth;
        for( label i=0; i<top; ++i )
            if( !(t.cells[i].v>=0.2*share[i] && t.cells[i].v<=4*share[i]) ) return false;
        const scalar v=oldCell(upper).v;
        if( !(mag(t.cells[top].v-v)<=0.10*v) ) return false;
        for( label c : t.parent ) fixed_.insert(c);
        for( const auto& s : t.pieces )
            if( s.external>=0 ) fixed_.insert(s.external);
        prune_ |= t.replacesHubs;
        extraCells_+=top-m;
        stats_.volumeCells+=top;
        ++stats_.volumeRepairs;
        stats_.volumeFaces+=repaired;
        accepted_.push_back(std::move(t));
        return true;
    }

    // A strip is shared by two columns. Its new edge point is projected
    // once, then advanced through their common interfaces. The outer rails
    // and the two transition cells are retained. Each side can use its
    // own subdivision, including keeping a healthy neighbour in one piece.
    // One panel spans a full row on at least one side. A coarser
    // neighbour can have several such panels and hanging rail points.
    struct Panel
    {
        label source,a,b;
        Ids x,y;
    };

    struct Strip
    {
        Stack a,b;
        label otherPatch=-1;
        CadPartition seam;
        bool crossesPatch() const { return patch!=otherPatch; }
        label i=0,j=0,patch=-1,start=-1,fans=0,common=-1;
        std::vector<scalar> h{0};
        std::vector<Panel> panels;
        Ids levelsA{0},levelsB{0};
        label rejected[nReasons]={};
        label repaired=0, attempts=0, team=1;
        Trial winner;

        bool staggered() const { return levelsA!=levelsB; }
    };

    struct StripSide
    {
        Trial mesh;
        std::vector<scalar> share;
        bool built=false, valid=false;
    };

    // Each entry is the last rim vertex of one sector, measured from the
    // shared edge in ring order. Try the short cuts first. A fan from the
    // new point uses no extra wall hub, even on a non-planar footprint.
    static std::vector<Ids> layouts(label n)
    {
        std::vector<Ids> cuts{{(n+1)/2,n}};
        if( n%2==0 ) cuts.push_back({n/2+1,n});
        cuts.push_back({n});
        if( n>3 )
        {
            Ids fan;
            for( label i=2; i<=n; ++i ) fan.push_back(i);
            cuts.push_back(std::move(fan));
        }
        return cuts;
    }

    std::once_flag marksReady_;
    std::set<Edge> marked_;
    std::mutex partitionLock_;
    struct SeamReport { label a,b; const char* cause; };
    std::map<Edge,SeamReport> partitions_;
    label seamWins_=0;

    bool cadEdge(Strip& job,label patch,label second,const face& a,label i,const face& b)
    {
        const label u=a[i],v=a.nextLabel(i);
        auto note=[&](const char* why)
        {
            std::lock_guard<std::mutex> guard(partitionLock_);
            partitions_.emplace(edgeKey(u,v),SeamReport{Foam::min(patch,second),
                Foam::max(patch,second),why});
            return !why;
        };
        if( second<0 || size_t(second)>=regions_.size() || regions_[second].empty()
         || mesh_.boundaries()[patch].patchType()!="wall"
         || mesh_.boundaries()[second].patchType()!="wall" ) return note("type");
        if( (a.normal(points_)&b.normal(points_))<0.985 ) return note("turn");
        const point& p=points_[u];
        const point& q=points_[v];
        const scalar limit=0.0025*Foam::min(mag(a.area(points_)),mag(b.area(points_)));
        const point centre=0.5*(p+q);
        const scalar radius=0.501*mag(p-q)+Foam::sqrt(limit);
        const vector box(radius,radius,radius);
        DynList<label> hits;
        sourceTree_.findTrianglesInBox(boundBox(centre-box,centre+box),hits);
        const auto& surface=sourceTree_.surface();
        std::set<label> ids;
        forAll(hits,k)
        {
            if( hits[k]>=0 && hits[k]<surface.size() ) ids.insert(hits[k]);
            if( ids.size()>512 ) return note("size");
        }
        std::call_once(marksReady_,[&]()
        {
            const auto& marked=surface.featureEdges();
            forAll(marked,k) marked_.insert(edgeKey(marked[k][0],marked[k][1]));
        });
        if( !job.seam.build(surface,ids,regions_[patch],regions_[second],p,q,limit,marked_) )
            return note("source");
        return note(nullptr);
    }

    void reportPartitions() const
    {
        if( partitions_.empty() ) return;
        label fit=0;
        std::map<Edge,std::map<std::string,label>> counts;
        for( const auto& pair:partitions_ )
        {
            const auto& entry=pair.second;
            fit+=!entry.cause;
            ++counts[{entry.a,entry.b}][entry.cause ? entry.cause : "compatible"];
        }
        Info<< "Partition seams: " << label(partitions_.size()) << " unique, " << fit
            << " compatible, " << seamWins_ << " repairs" << endl;
        if( std::getenv("CFMESH_TRACE_STACKS") )
            for( const auto& kv:counts )
            {
                Info<< "Seam patches " << kv.first.first << " " << kv.first.second;
                for( const auto& row:kv.second ) Info<< ' ' << row.first.c_str() << ' ' << row.second;
                Info<< endl;
            }
    }

    bool projectEdge(const Strip& edge,const Ids& regions,const point& p,point& q,scalar& d) const
    {
        if( !edge.crossesPatch() ) return nearest_.find(regions,p,q,d)>=0;
        return edge.seam.project(p,q,d);
    }

    bool edgeNodes(const Strip& job,const Ids& regions,scalar fraction)
    {
        const label m=job.panels.size(), i=job.i, start=job.start;
        const auto& h=job.h;
        const face& wall=job.a.caps[0].ring;
        const face& next=job.b.caps[0].ring;
        const point base=(1-fraction)*pts_[wall[i]]+fraction*pts_[wall.nextLabel(i)];
        point on=base;
        scalar d2=GREAT;
        const scalar minArea=Foam::min(mag(wall.area(points_)),mag(next.area(points_)));
        if( !projectEdge(job,regions,base,on,d2) || !(d2<=0.0025*minArea) ) return false;
        const vector dx=on-base;
        // A short stack can end at its first interface only if the
        // wall displacement fits inside the first-row spacing tolerance.
        const label hold=Foam::max(job.levelsA[1],job.levelsB[1]);
        const scalar room=m==hold ? 0.2*h[1] : 0.75*(h[m]-h[hold]);
        for( const face* side : {&wall,&next} )
            if( !(mag(dx&side->normal(points_))<=room) ) return false;
        pts_[start]=on;
        for( label k=1; k<=m; ++k )
        {
            const Panel& panel=job.panels[k-1];
            const point x=(1-fraction)*pts_[panel.x.back()]+fraction*pts_[panel.y.back()];
            const scalar w=k==m ? 0 : (k<=hold ? 1 : (h[m]-h[k])/(h[m]-h[hold]));
            pts_[start+k]=x+w*dx;
        }
        return true;
    }

    // Squared distances for old rim midpoints and for new chords
    // from the projected edge point. Only the latter vary with fraction.
    struct Samples
    {
        std::vector<scalar> rim,chord;
    };

    scalar wallDistance2(const Ids& regions,const point& x) const
    {
        scalar d=GREAT;
        point q=x;
        return nearest_.find(regions,x,q,d)<0 ? GREAT : d;
    }

    bool fitsRim
    (
        const face& ring,label side,const Ids& regions,Samples& sample,
        const face* original=nullptr
    ) const
    {
        const label n=ring.size();
        sample.rim.resize(n);
        // Zero means the sample lies on the source. Distinguish all
        // unmeasured chords, including the two parts of the anchor.
        sample.chord.assign(n+1,-1);
        // Every unchanged edge must belong to some child. Its area
        // cannot exceed the total allowed area of the replacement.
        const scalar limit=0.0025*(1.02+1e-12)*mag((original ? *original : ring).area(points_));
        for( label u=1; u<n; ++u )
        {
            const label k=(side+u)%n;
            const point x=0.5*(pts_[ring[k]]+pts_[ring.nextLabel(k)]);
            sample.rim[u]=wallDistance2(regions,x);
            if( !(sample.rim[u]<=limit) ) return false;
        }
        return true;
    }

    // Build once per side, cut pattern and fraction. Different partitions
    // across the strip reuse this geometry and the named-surface tests.
    bool buildSide
    (
        const Stack& s, label side, label common, const Ids& levels, label node,
        const Ids& cuts, const Ids& regions, Samples& sample, StripSide& out,
        const Strip* branch=nullptr
    )
    {
        if( out.built ) return out.valid;
        out.built=true;
        Trial& t=out.mesh;
        const label n=s.caps[0].ring.size(), width=cuts.size(), m=levels.size()-1;
        const label top=m*width;
        t.width=width;
        for( label k=0; k<=m; ++k )
        {
            const Cap& cap=s.caps[k];
            const face& ring=cap.ring;
            // On a connected front, ring already includes a point on
            // the second seam. Always compare to the untouched parent.
            const face& original=branch ? branch->a.caps[k].ring : ring;
            const scalar area=mag(original.area(points_));
            const vector axis=original.normal(points_);
            if( cap.hub>=0 )
            {
                if( size_t(width)>cap.source.size() ) return false;
                t.replacesHubs=true;
                t.retired.insert(t.retired.end(),cap.source.begin()+width,cap.source.end());
            }
            scalar total=0;
            for( label r=0; r<width; ++r )
            {
                const label first=r ? cuts[r-1] : 1;
                face piece(cuts[r]-first+2);
                piece[0]=node+levels[k];
                for( label u=first; u<=cuts[r]; ++u ) piece[1+u-first]=ring[(side+u)%n];
                const vector av=piece.area(points_);
                const scalar size=mag(av);
                if( !(size>0.08*area && (av&axis)>0.9*size) ) return false;
                if( k==0 )
                {
                    total+=size;
                    const scalar limit=0.0025*size;
                    for( label u=first; u<cuts[r]; ++u )
                        if( !(sample.rim[u]<=limit) ) return false;
                    for( label u : {first,cuts[r]} )
                    {
                        scalar& d=sample.chord[u];
                        if( d<0 )
                        {
                            const point x=0.5*(pts_[node]+pts_[ring[(side+u)%n]]);
                            d=wallDistance2(regions,x);
                        }
                        if( !(d<=limit) ) return false;
                    }
                    if( !(wallDistance2(regions,piece.centre(points_))<=limit) ) return false;
                }
                const label slot=width*k+r;
                const label source=cap.source[cap.hub>=0 ? r : 0];
                if( k==m )
                {
                    piece.flip();
                    t.add(std::move(piece),slot-width,top,-1,source);
                    continue;
                }
                const Band& row=s.bands[k];
                t.slot(row.cell);
                out.share.push_back(oldCell(row.cell).v*size/area);
                t.add(std::move(piece),slot,k ? slot-width : -1,-1,source);
                for( label u=first; u<cuts[r]; ++u )
                    for( label f : row.sides[(side+u)%n] )
                        t.add(outward(f,row.cell),slot,-1,across(f,row.cell),f);
                if( r+1<width )
                {
                    const Ids& rail=row.rails[(side+cuts[r])%n];
                    // Include every hanging edge node, in reverse order
                    // on the return leg of the coarser column's divider.
                    const label steps=levels[k+1]-levels[k];
                    face chord(rail.size()+steps+1);
                    chord[0]=node+levels[k];
                    std::copy(rail.begin(),rail.end(),chord.begin()+1);
                    for( label l=0; l<steps; ++l )
                        chord[1+rail.size()+l]=node+levels[k+1]-l;
                    t.add(std::move(chord),slot,slot+1,-1,-1);
                }
            }
            if( k==0 && mag(total-area)>0.02*area ) return false;
        }
        const label c=s.bands[m].cell;
        t.slot(c);
        out.share.push_back(oldCell(c).v);
        const Ids& oldTop=s.caps[m].source;
        for( label f : cells_[c] )
            if( f!=common && (!branch || f!=branch->common)
             && std::find(oldTop.begin(),oldTop.end(),f)==oldTop.end() )
                t.add(outward(f,c),top,-1,across(f,c),f);
        out.valid=true;
        return true;
    }

    // Join a side column to the two sectors incident to this
    // particular seam. On the second seam both halves may even belong
    // to the same sector. Every panel has exactly two incident cells.
    rejection attachSide
    (
        const Strip& job, const StripSide& right, Trial& t,
        label middleTop, label before, label after, bool closing=false
    )
    {
        const Stack& a=job.a;
        const label m=job.panels.size(), node=job.start, i=job.i;
        const label offset=t.parent.size(), w=t.width, z=right.mesh.width;
        const Trial& other=right.mesh;
        t.retired.insert(t.retired.end(),other.retired.begin(),other.retired.end());
        t.pieces.reserve(t.pieces.size()+other.pieces.size()+2*m+1);
        if( closing )
        {
            // The outer columns can also touch each other. Match such
            // original panels before adding the last strip.
            if( !stitch(t,other,false) ) return shellError;
        }
        else
        {
            t.parent.insert(t.parent.end(),other.parent.begin(),other.parent.end());
            t.replacesHubs|=other.replacesHubs;
            for( const Piece& p : other.pieces )
                t.add(p.g,p.a+offset,p.b<0 ? -1 : p.b+offset,p.external,p.original);
        }
        for( label k=0; k<m; ++k )
        {
            // The two rings traverse the shared edge in opposite directions.
            const Panel& panel=job.panels[k];
            const Ids& x=panel.x;
            const Ids& y=panel.y;
            face first(x.size()+2), second(y.size()+2);
            first[0]=node+k;
            std::copy(x.begin(),x.end(),first.begin()+1);
            first.last()=node+k+1;
            second[0]=node+k; second[1]=node+k+1;
            std::reverse_copy(y.begin(),y.end(),second.begin()+2);
            const label l=w*panel.a, r=offset+z*panel.b;
            t.add(std::move(first),l+before,r,-1,panel.source);
            t.add(std::move(second),l+after,r+z-1,-1,panel.source);
        }
        const label common=job.common;
        const face old=outward(common,a.bands.back().cell);
        face finalStrip(old.size()+1);
        const face& lid=a.caps.back().ring;
        label count=0;
        bool inserted=false;
        forAll(old,u)
        {
            finalStrip[count++]=old[u];
            if( edgeKey(old[u],old.nextLabel(u))==edgeKey(lid[i],lid.nextLabel(i)) )
            {
                if( inserted ) return shellError;
                finalStrip[count++]=node+m;
                inserted=true;
            }
        }
        if( !inserted ) return shellError;
        t.add(std::move(finalStrip),middleTop,t.parent.size()-1,-1,common);
        return ok;
    }

    rejection stripVolumes
    (
        const Trial& t, const StripSide& left, const StripSide& right,
        const StripSide* third=nullptr
    ) const
    {
        size_t index=0;
        for( const StripSide* side : {&left,&right,third} ) if( side )
            for( size_t k=0; k<side->share.size(); ++k )
            {
                const scalar ratio=t.cells[index++].v/side->share[k];
                if( !(ratio>0.25 && ratio<3) ) return depth;
                if( k+1==side->share.size() && mag(ratio-1)>0.10 ) return depth;
            }
        return ok;
    }

    rejection advancePair
    (
        const Strip& job,
        const StripSide& left, const StripSide& right, Trial& t, label& repaired
    )
    {
        t=left.mesh;
        const label top=t.parent.size()-1;
        if( attachSide(job,right,t,top,t.width-1,0)!=ok ) return shellError;
        const label f=job.a.caps.front().source.front(), g=job.b.caps.front().source.front();
        const rejection result=check(t,Stack(),repaired,0,true,nullptr,nullptr,f,g,top,job.start);
        return result==ok ? stripVolumes(t,left,right) : result;
    }

    bool freeCap(const Cap& cap,label lower,label upper)
    {
        if( cap.source.empty() || across(cap.source.front(),lower)!=upper ) return false;
        if( cap.hub>=0 ) return replaceableFan(cap,lower);
        if( cap.source.size()!=1 ) return false;
        polyMeshGenModifier mod(mesh_);
        for( const auto& kv : mod.faceSubsetsAccess() )
            if( kv.second.contains(cap.source.front()) ) return false;
        for( const auto& kv : mod.cellSubsetsAccess() )
            if( kv.second.contains(lower)!=kv.second.contains(upper) ) return false;
        return true;
    }

    label onEdge(const Ids& sides,label x,label y,label previous=-1) const
    {
        label result=-1;
        for( label f : sides )
        {
            if( f==previous ) continue;
            const face& g=faces_[f];
            const label u=g.which(x);
            if( u<0 || (g.nextLabel(u)!=y && g.prevLabel(u)!=y) ) continue;
            if( result>=0 ) return -1;
            result=f;
        }
        return result;
    }

    // Follow both rails from the current edge. Both cells must see
    // exactly the same path up each side of the panel. An intermediate
    // edge can also lie inside both bands in a segmented interface.
    bool followPanel
    (
        const Band& a, label i, const Band& b, label j,
        label x, label y, Panel& p
    ) const
    {
        const face g=outward(p.source,a.cell);
        const label from=g.which(x);
        if( from<0 || g.prevLabel(from)!=y || g.size()>48 ) return false;
        auto follow=[&](const Ids& l,const Ids& r,label k,bool forward,Ids& path)
        {
            auto u=std::find(l.begin(),l.end(),g[k]);
            auto v=std::find(r.begin(),r.end(),g[k]);
            if( u==l.end() || v==r.end() ) return false;
            path.push_back(g[k]);
            while( ++u!=l.end() && ++v!=r.end() && *u==*v )
            {
                k=forward ? g.fcIndex(k) : g.rcIndex(k);
                if( g[k]!=*u ) break;
                path.push_back(g[k]);
            }
            return true;
        };
        return follow(a.rails[i],b.rails[(j+1)%b.rails.size()],from,true,p.x)
            && follow(a.rails[(i+1)%a.rails.size()],b.rails[j],g.rcIndex(from),false,p.y)
            && label(p.x.size()+p.y.size())==g.size();
    }

    bool planStrip
    (
        const Stack& a, label i, label patch, label other, Strip& job, bool link,
        bool segmented=false, const char** obstacle=nullptr, bool coreStop=false
    )
    {
        const face& start=a.caps.front().ring;
        label seed=-1, j=-1;
        bool samePatch=false, differentPatchEdge=false;
        for( label f : cells_[other] )
        {
            if( nei_[f]>=0 ) continue;
            const bool same=mesh_.faceIsInPatch(f)==patch;
            samePatch|=same;
            const label k=faces_[f].which(start.nextLabel(i));
            if( k<0 || faces_[f].nextLabel(k)!=start[i] ) continue;
            const label second=mesh_.faceIsInPatch(f);
            if( !same && !cadEdge(job,patch,second,start,i,faces_[f]) )
            { differentPatchEdge=true; continue; }
            job.otherPatch=second;
            seed=f; j=k; break;
        }
        Stack& b=job.b;
        auto phase=[&](const char* reason) { if( obstacle ) *obstacle=reason; };
        phase(seed>=0 ? "wall polygon size" : differentPatchEdge ? "edge on another patch"
            : samePatch ? "no matching wall edge" : "no wall on same patch");
        if( seed<0 || faces_[seed].size()<3 || faces_[seed].size()>12 ) return false;
        phase("wall turn");
        if( (faces_[seed].normal(points_)&start.normal(points_))<0.94 ) return false;
        phase("no neighbouring stack");
        if( !discover(seed,b,true) ) return false;

        polyMeshGenModifier mod(mesh_);
        auto writable=[&](label f,label c,label d)
        {
            if( f<0 || across(f,c)!=d ) return false;
            for( const auto& kv : mod.faceSubsetsAccess() )
                if( kv.second.contains(f) ) return false;
            for( const auto& kv : mod.cellSubsetsAccess() )
                if( kv.second.contains(c)!=kv.second.contains(d) ) return false;
            return true;
        };
        // Walk the original panels in order. In a stepped interface
        // only one of the two column indices advances at a time.
        size_t u=0,v=0,rowsA=0,rowsB=0,stop=0;
        label x=start[i], y=start.nextLabel(i), fans=0;
        std::set<label> used{a.bands[0].cell,b.bands[0].cell};
        phase("no common transition");
        while( u<a.bands.size() && v<b.bands.size() )
        {
            const Band& l=a.bands[u];
            const Band& r=b.bands[v];
            const label previous=job.panels.empty() ? -1 : job.panels.back().source;
            phase("missing or protected panel");
            const label f=onEdge(l.sides[i],x,y,previous);
            if( !writable(f,l.cell,r.cell) || onEdge(r.sides[j],x,y,previous)!=f ) break;
            Panel p{f,label(u),label(v),{},{}};
            phase("incompatible panel rails");
            if( !followPanel(l,i,r,j,x,y,p) ) break;
            x=p.x.back(); y=p.y.back();
            const Cap& upA=a.caps[u+1];
            const Cap& upB=b.caps[v+1];
            const bool endA=upA.ring[i]==x && upA.ring.nextLabel(i)==y;
            const bool endB=upB.ring[j]==y && upB.ring.nextLabel(j)==x;
            if( !endA && !endB )
            {
                // A previous join can leave several consecutive panels
                // between the same two cells. Keep the row indices fixed
                // but advance along the common rails. Require a unique
                // reciprocal next panel. Never stop inside either band.
                phase("no reciprocal intermediate panel");
                if( !segmented || job.panels.size()>=128
                 || (p.x.size()<2 && p.y.size()<2) ) break;
                const label above=onEdge(l.sides[i],x,y,f);
                if( above<0 || above!=onEdge(r.sides[j],x,y,f)
                 || !writable(above,l.cell,r.cell) ) break;
            }
            auto next=[&](const Cap& cap,label c)
            {
                const label d=across(cap.source.front(),c);
                if( d<0 || fixed_.found(d) || !used.insert(d).second || !freeCap(cap,c,d) )
                    return label(-1);
                fans+=cap.hub>=0;
                return d;
            };
            const label ca=endA ? next(upA,l.cell) : l.cell;
            const label cb=endB ? next(upB,r.cell) : r.cell;
            phase("protected cap or overlapping cells");
            if( ca<0 || cb<0 ) break;

            phase("degenerate layer");
            const scalar ax=mag(a.caps[u].ring.area(points_));
            const scalar ay=mag(b.caps[v].ring.area(points_));
            if( !(ax>VSMALL && ay>VSMALL) ) break;
            scalar dz=Foam::min(oldCell(l.cell).v/ax,oldCell(r.cell).v/ay);
            if( !endA || !endB || job.levelsA.back()!=job.levelsB.back() )
            {
                // Count the overlap only. A long side may cross several
                // thinner cells before its own upper interface is reached.
                dz=Foam::min(dz,0.5*(mag(pts_[x]-pts_[p.x.front()])
                                   +mag(pts_[y]-pts_[p.y.front()])));
            }
            if( !(dz>VSMALL) ) break;
            job.panels.push_back(std::move(p));
            job.h.push_back(job.h.back()+dz);
            if( endA ) { ++u; job.levelsA.push_back(job.panels.size()); }
            if( endB ) { ++v; job.levelsB.push_back(job.panels.size()); }
            phase("column ends before common edge");
            if( !endA || !endB ) continue;
            // The next two cells receive the updated cap and common
            // panel. They are never swept. A final cell may have no
            // opposite ring, for example a prism meeting a polyhedron.
            // Only use that exit when no structured stop was found.
            const bool end=u==a.bands.size() || v==b.bands.size();
            phase("no further complete band");
            if( end && (!coreStop || stop) ) break;
            phase("different transition cell");
            if( (u==a.bands.size() ? a.top : a.bands[u].cell)!=ca
             || (v==b.bands.size() ? b.top : b.bands[v].cell)!=cb ) break;
            auto commonPanel=[&](const Stack& s,size_t k,label side,label cell)
            {
                if( k<s.bands.size() ) return onEdge(s.bands[k].sides[side],x,y);
                // Exclude all parts of the incoming cap. There must be
                // exactly one other panel at this edge on each shell.
                const Ids& cap=s.caps[k].source;
                Ids remaining;
                if( cells_[cell].size()>160 ) return label(-1);
                for( label h : cells_[cell] )
                    if( std::find(cap.begin(),cap.end(),h)==cap.end() ) remaining.push_back(h);
                return onEdge(remaining,x,y);
            };
            const label top=commonPanel(a,u,i,ca);
            phase("missing or protected transition panel");
            if( !writable(top,ca,cb) || commonPanel(b,v,j,cb)!=top ) break;
            stop=job.panels.size();
            rowsA=u; rowsB=v;
            job.common=top; job.fans=fans;
        }
        if( !stop ) return false;
        // A distant defect behind a protected interface cannot be
        // repaired by a shorter strip. Avoid trying healthy neighbours.
        auto damaged=[&](const Stack& s,size_t rows)
        {
            for( size_t k=0; k<=rows; ++k )
                for( label f : cells_[s.bands[k].cell] )
                    if( bad_.found(f) ) return true;
            return false;
        };
        if( !link && !damaged(a,rowsA) && !damaged(b,rowsB) ) return false;
        job.panels.resize(stop);
        job.h.resize(stop+1);
        job.levelsA.resize(rowsA+1);
        job.levelsB.resize(rowsB+1);
        // The last slot records only the owner of the intact core
        // shell when no rails exist. Never index its rails or sides.
        job.a.bands.assign(a.bands.begin(),a.bands.begin()+std::min(a.bands.size(),rowsA+1));
        if( rowsA==a.bands.size() )
        {
            job.a.bands.emplace_back();
            job.a.bands.back().cell=a.top;
        }
        job.a.caps.assign(a.caps.begin(),a.caps.begin()+rowsA+1);
        if( rowsB==b.bands.size() )
        {
            b.bands.emplace_back();
            b.bands.back().cell=b.top;
        }
        b.bands.resize(rowsB+1); b.caps.resize(rowsB+1);
        job.i=i; job.j=j; job.patch=patch;
        phase(nullptr);
        return true;
    }

    void evaluateStrip(Strip& job)
    {
        # ifdef USE_OMP
        job.team=omp_get_num_threads();
        # endif
        const Ids& regions=regions_[job.patch];
        const auto left=layouts(job.a.caps.front().ring.size());
        const auto right=layouts(job.b.caps.front().ring.size());
        const label common=job.common;
        Samples l,r;
        if( !fitsRim(job.a.caps.front().ring,job.i,regions,l)
         || !fitsRim(job.b.caps.front().ring,job.j,regions_[job.otherPatch],r) )
        {
            ++job.attempts;
            ++job.rejected[surface];
            return;
        }
        // A narrow ridge may rule out the central part of the old
        // edge. Probe the ends only while the wall is the obstacle.
        constexpr scalar fractions[]={0.5,0.33,0.67,0.20,0.80,0.125,0.875};
        for( size_t probe=0; probe<sizeof(fractions)/sizeof(scalar); ++probe )
        {
            if( (probe==3 || probe==5) && job.rejected[surface]!=job.attempts ) break;
            if( !edgeNodes(job,regions,fractions[probe]) )
            {
                ++job.attempts;
                ++job.rejected[surface];
                continue;
            }
            std::fill(l.chord.begin(),l.chord.end(),-1);
            std::fill(r.chord.begin(),r.chord.end(),-1);
            std::vector<StripSide> a(left.size()), b(right.size());
            for( size_t u=0; u<left.size(); ++u )
            {
                if( !buildSide(job.a,job.i,common,job.levelsA,job.start,left[u],regions,l,a[u]) )
                {
                    ++job.attempts;
                    ++job.rejected[surface];
                    continue;
                }
                for( size_t v=0; v<right.size(); ++v )
                {
                    if( b[v].built && !b[v].valid ) continue;
                    ++job.attempts;
                    if( !buildSide(job.b,job.j,common,job.levelsB,job.start,right[v],regions_[job.otherPatch],r,b[v]) )
                    {
                        ++job.rejected[surface];
                        continue;
                    }
                    Trial t;
                    const auto why=advancePair(job,a[u],b[v],t,job.repaired);
                    if( why==ok )
                    {
                        job.winner=std::move(t);
                        return;
                    }
                    ++job.rejected[why];
                }
            }
        }
    }

    void stripBatch(std::vector<Strip>& jobs, label* rejected)
    {
        const label count=jobs.size();
        if( !count ) return;
        const bool trace=std::getenv("CFMESH_TRACE_STACKS")!=nullptr;
        const label base=pts_.size();
        label end=base;
        for( Strip& job : jobs )
        {
            job.start=end;
            end+=job.h.size();
        }
        // Pre-size before workers enter. No append, lazy addressing,
        // shared cache insertion, logging or publication in this loop.
        pts_.setSize(end);
        # ifdef USE_OMP
        const int nt=Foam::max(1,Foam::min(int(count),threadBudget::requested()));
        # pragma omp parallel for num_threads(nt) schedule(dynamic,1) if(count>=4)
        # endif
        for( label i=0; i<count; ++i ) evaluateStrip(jobs[i]);

        // Reclaim scratch space from left to right. A winning range can
        // only slide down. It can never overlap a later job's points.
        label used=base;
        for( Strip& job : jobs )
        {
            stats_.sharedWorkers=Foam::max(stats_.sharedWorkers,job.team);
            bool busy=false;
            for( const Stack* s : {&job.a,&job.b} )
                for( const Band& band : s->bands )
                    if( fixed_.found(band.cell) ) busy=true;
            if( busy || extraCells_>=150000 ) continue;
            ++stats_.sharedCandidates;
            if( job.staggered() ) ++stats_.sharedStaggeredCandidates;
            stats_.sharedTrials+=job.attempts;
            if( job.fans ) stats_.sharedFanTrials+=job.attempts;
            stats_.volumeTrials+=job.attempts;
            for( label r=1; r<nReasons; ++r )
            {
                rejected[r]+=job.rejected[r];
                if( r==surface ) stats_.sharedRejectSurface+=job.rejected[r];
                else stats_.sharedRejectCells+=job.rejected[r];
            }
            Trial& t=job.winner;
            if( trace )
                Info<< "Shared edge at " << job.a.caps.front().ring.centre(points_)
                    << " edge " << job.i << " adjacent " << job.b.caps.front().ring.centre(points_)
                    << " rows " << label(job.levelsA.size()-1) << " and " << label(job.levelsB.size()-1)
                    << " panels " << label(job.panels.size()) << " fans " << job.fans
                    << " attempts " << job.attempts << " surface " << job.rejected[surface]
                    << " shell " << job.rejected[shellError] << " volume " << job.rejected[volumeError]
                    << " invalid " << job.rejected[invalid] << " tets " << job.rejected[faceTet]
                    << " weight " << job.rejected[weight] << " angle " << job.rejected[angle]
                    << " skew " << job.rejected[skew] << " spacing " << job.rejected[depth]
                    << " accepted " << label(!t.parent.empty()) << endl;
            if( t.parent.empty() ) continue;
            const label n=job.h.size();
            for( label k=0; k<n; ++k ) pts_[used+k]=pts_[job.start+k];
            for( Piece& side : t.pieces ) for( label& v : side.g )
                if( v>=base ) v=used+(v-job.start);
            used+=n;
            for( label c : t.parent ) fixed_.insert(c);
            for( const auto& s : t.pieces ) if( s.external>=0 ) fixed_.insert(s.external);
            prune_|=t.replacesHubs;
            const label children=t.parent.size()-2;
            extraCells_+=children-label(job.levelsA.size()+job.levelsB.size()-2);
            stats_.volumeCells+=children;
            ++stats_.volumeRepairs;
            seamWins_+=job.crossesPatch();
            stats_.volumeFaces+=job.repaired;
            ++stats_.sharedStrips;
            if( job.staggered() ) ++stats_.sharedStaggered;
            if( job.fans ) ++stats_.sharedFanRepairs;
            stats_.sharedRepairedFaces+=job.repaired;
            accepted_.push_back(std::move(t));
        }
        pts_.setSize(used);
        jobs.clear();
    }

    // Discover both stacks against the same original topology. Nothing
    // is reserved until all workers have returned their candidate edges.
    void planWall(label seed,std::vector<Strip>& pairs,bool link=false,bool segmented=false)
    {
        if( fixed_.found(own_[seed]) ) return;
        const label patch=mesh_.faceIsInPatch(seed);
        if( patch<0 || regions_[patch].empty() ) return;
        const auto& type=mesh_.boundaries()[patch].patchType();
        if( type!="wall" && type!="patch" ) return;
        Stack a;
        if( !discover(seed,a,true) || (!segmented && a.bands.size()<2) ) return;
        const Band& first=a.bands.front();
        forAll(a.caps.front().ring,i)
        {
            const face& ring=a.caps.front().ring;
            const label f=onEdge(first.sides[i],ring[i],ring.nextLabel(i));
            if( f<0 ) continue;
            const label c=across(f,first.cell);
            if( c<0 || fixed_.found(c) ) continue;
            pairs.emplace_back();
            if( !planStrip(a,i,patch,c,pairs.back(),link,segmented,nullptr,segmented) ) pairs.pop_back();
        }
    }

    void sharedEdges(const labelList& sites,label* rejected)
    {
        scopeTimer timer("cartesianMeshGenerator::sharedEdges");
        std::set<Edge> seen;
        std::vector<Strip> jobs;
        jobs.reserve(128);
        // Prioritise failing walls, then the walls above interior defects.
        Ids seeds;
        for( bool direct : {true,false} )
            for( label f : sites )
                if( bad_.found(f)==direct && nei_[f]<0 && faces_[f].size()>=3
                 && faces_[f].size()<=12 && !fixed_.found(own_[f]) ) seeds.push_back(f);
        if( seeds.empty() ) return;

        // At most seven fractions and 4 x 4 pairs of cached partitions.
        // Limit the number of columns independently of which cuts fit.
        label allowance=2048;
        const int workers=Foam::max(1,threadBudget::requested());
        scratch_.resize(workers);
        for( size_t start=0; start<seeds.size() && allowance && extraCells_<150000; start+=128 )
        {
            const label n=std::min(size_t(128),seeds.size()-start);
            std::vector<std::vector<Strip>> plans(n);
            # ifdef USE_OMP
            const int nt=Foam::min(int(n),workers);
            # pragma omp parallel num_threads(nt) if(n>=4)
            # endif
            {
                // Release the previous batch's allocations on their
                // owning workers. No proposal holds cache references.
                Cache& cache=scratch();
                cache.cells.clear();
                cache.faces.clear();
                # ifdef USE_OMP
                # pragma omp for schedule(dynamic,1)
                # endif
                for( label u=0; u<n; ++u ) planWall(seeds[start+u],plans[u]);
            }

            // Consume in seed and ring order, even when two workers
            // approached the same edge from opposite walls.
            for( auto& plan : plans )
                for( Strip& job : plan )
                {
                    if( !allowance ) break;
                    const face& base=job.a.caps.front().ring;
                    if( !seen.insert(edgeKey(base[job.i],base.nextLabel(job.i))).second ) continue;
                    jobs.push_back(std::move(job));
                    --allowance;
                    if( jobs.size()==128 ) stripBatch(jobs,rejected);
                }
        }
        stripBatch(jobs,rejected);
        scratch_.clear();
        if( stats_.sharedCandidates )
            Info<< "Shared-edge repair: " << stats_.sharedStrips << " of " << stats_.sharedCandidates
                << " pairs, " << stats_.sharedTrials << " trials, " << stats_.sharedFanRepairs
                << " through fans in " << stats_.sharedFanTrials << " attempts, "
                << stats_.sharedRepairedFaces << " cleared, " << stats_.sharedStaggered
                << " of " << stats_.sharedStaggeredCandidates << " staggered, team "
                << stats_.sharedWorkers << endl;
    }

    // A three-column front has one middle stack and one outer stack
    // on each side. Keep the original panel maps on both seams. Their
    // row counts need not agree, even within the same middle band.
    struct Chain
    {
        Strip first,second;
        label start=-1, count=0, attempts=0, repaired=0, team=1, heights=0;
        bool fixedRim=false;
        label rejected[nReasons]={};
        Trial winner;
    };

    // At a simultaneous stop, the next unmodified panel connects the
    // two transition cells. It receives a single vertex on its rim.
    static bool seamStop(const Strip& edge,label row)
    {
        const label panel=edge.levelsA[row];
        return std::binary_search(edge.levelsB.begin(),edge.levelsB.end(),panel);
    }

    static void endAt(Strip& edge,label row)
    {
        const label n=edge.levelsA[row];
        if( size_t(n)==edge.panels.size() ) return;
        const label m=edge.panels[n].b;
        edge.common=edge.panels[n].source;
        edge.panels.resize(n);
        edge.h.resize(n+1);
        edge.levelsA.resize(row+1);
        edge.levelsB.resize(m+1);
        edge.a.bands.resize(row+1); edge.a.caps.resize(row+1);
        edge.b.bands.resize(m+1); edge.b.caps.resize(m+1);
    }

    // planWall starts both arms at the same untrimmed middle stack.
    // A healthy second arm can carry the edge which blocked the pair.
    label commonRows(const Strip& a,const Strip& b) const
    {
        if( a.i==b.i || a.b.bands.front().cell==b.b.bands.front().cell ) return 0;
        label k=std::min(a.levelsA.size(),b.levelsA.size())-1;
        while( k && !(seamStop(a,k) && seamStop(b,k)) ) --k;
        if( !k ) return 0;

        std::set<label> parents;
        bool damaged=false;
        auto include=[&](const Stack& column,label last)
        {
            for( label i=0; i<=last; ++i )
            {
                const label c=column.bands[i].cell;
                if( !parents.insert(c).second ) return false;
                if( !damaged ) for( label f : cells_[c] )
                    if( bad_.found(f) ) { damaged=true; break; }
            }
            return true;
        };
        auto lastRow=[&](const Strip& arm)->label
        {
            const size_t p=arm.levelsA[k];
            return p==arm.panels.size() ? label(arm.levelsB.size()-1) : arm.panels[p].b;
        };
        // The outer stacks can meet in a common core cell. Leave that
        // cell alone and stop at the preceding distinct transitions.
        while( k )
        {
            if( include(a.a,k) && include(a.b,lastRow(a)) && include(b.b,lastRow(b)) )
                return damaged ? k : 0;
            parents.clear();
            damaged=false;
            do { --k; } while( k && !(seamStop(a,k) && seamStop(b,k)) );
        }
        return 0;
    }

    struct Request
    {
        const Strip *first,*second;
        label rows;
    };

    // Insert the second seam into a temporary copy of each ring and
    // carry its actual hanging rail through every band. Its two side
    // panels are added only by attachSide. No old panel may survive
    // alongside its two replacements.
    static Stack expandedMiddle(const Strip& branch)
    {
        Stack middle=branch.a;
        const label j=branch.i;
        const auto& levels=branch.levelsA;
        const label m=levels.size()-1;
        for( label k=0; k<=m; ++k )
        {
            face& ring=middle.caps[k].ring;
            face expanded(ring.size()+1);
            label pos=0;
            forAll(ring,u)
            {
                expanded[pos++]=ring[u];
                if( u==j ) expanded[pos++]=branch.start+levels[k];
            }
            ring.transfer(expanded);
            if( k==m ) break;
            Band& row=middle.bands[k];
            Ids rail;
            for( label r=levels[k]; r<=levels[k+1]; ++r ) rail.push_back(branch.start+r);
            row.rails.insert(row.rails.begin()+j+1,std::move(rail));
            row.sides[j].clear();
            row.sides.insert(row.sides.begin()+j+1,Ids());
        }
        return middle;
    }

    // Use actual wall geometry for each flank once per displacement.
    // A split near one end can fit a ridge which the midpoint cannot.
    struct Placement
    {
        std::vector<point> nodes;
        std::vector<StripSide> sides;
    };

    struct Flank
    {
        std::vector<Placement> choices;
        std::vector<Ids> cuts;
        Samples samples;
    };

    bool placements(const Strip& arm,const Ids& regions,Flank& flank)
    {
        const face& rim=arm.b.caps.front().ring;
        if( !fitsRim(rim,arm.j,regions_[arm.otherPatch],flank.samples) ) return false;
        auto& cuts=flank.cuts;
        cuts=layouts(rim.size());
        // Prefer to leave a compatible neighbour in a single piece.
        std::rotate(cuts.begin(),std::find(cuts.begin(),cuts.end(),Ids{rim.size()}),cuts.end());
        for( const scalar t : {0.5,0.20,0.80,0.33,0.67,0.125,0.875} )
        {
            if( !edgeNodes(arm,regions,t) ) continue;
            Placement p;
            for( size_t i=0; i<arm.h.size(); ++i ) p.nodes.push_back(pts_[arm.start+i]);
            p.sides.resize(cuts.size());
            flank.choices.push_back(std::move(p));
        }
        return true;
    }

    // Generate side partitions lazily. Most admissible chains need
    // neither a complete fan nor all seven positions on both sides.
    StripSide& flankSide(const Strip& arm,Flank& flank,Placement& p,size_t index)
    {
        StripSide& side=p.sides[index];
        if( !side.built )
        {
            auto& samples=flank.samples;
            std::fill(samples.chord.begin(),samples.chord.end(),-1);
            buildSide(arm.b,arm.j,arm.common,arm.levelsB,arm.start,
                flank.cuts[index],regions_[arm.otherPatch],samples,side);
        }
        return side;
    }

    rejection advanceChain
    (
        const Strip& a,const Strip& b,const StripSide& middle,
        const StripSide& left,const StripSide& right,
        label before,label after,Trial& t,label& repaired
    )
    {
        t=middle.mesh;
        const label top=t.parent.size()-1;
        if( attachSide(a,left,t,top,t.width-1,0,true)!=ok ) return shellError;
        const face& rim=b.a.caps.front().ring;
        const SecondSeam last{b.b.caps.front().source.front(),label(t.parent.size()-1),
            rim[b.i],rim.nextLabel(b.i),b.start};
        if( attachSide(b,right,t,top,before,after,true)!=ok ) return shellError;
        const label f=a.a.caps.front().source.front(), g=a.b.caps.front().source.front();
        const rejection why=check(t,Stack(),repaired,0,true,nullptr,nullptr,f,g,top,a.start,&last);
        return why==ok ? stripVolumes(t,middle,left,&right) : why;
    }

    // Prefer an intact middle, then a cut between the inserted points.
    // On adjacent edges that cut can create a sliver. Also try chords
    // to existing corners from either seam and a fan around each.
    static std::vector<Ids> middleLayouts(label n,label inserted,bool reverse)
    {
        std::vector<Ids> layouts;
        if( !reverse )
        {
            layouts.push_back({n});
            layouts.push_back({inserted,n});
        }
        for( label k=2; k<n; ++k )
            if( k!=inserted ) layouts.push_back({k,n});
        Ids fan;
        for( label k=2; k<=n; ++k ) fan.push_back(k);
        layouts.push_back(std::move(fan));
        return layouts;
    }

    void tryHeight(Chain& chain,label budget)
    {
        # ifdef USE_OMP
        chain.team=omp_get_num_threads();
        # endif
        const Ids& regions=regions_[chain.first.patch];
        Flank first,second;
        auto& x=first.choices;
        auto& y=second.choices;
        chain.fixedRim=!placements(chain.first,regions,first)
            || !placements(chain.second,regions,second);
        auto reject=[&](rejection why)
        {
            ++chain.attempts;
            ++chain.rejected[why];
        };
        if( chain.fixedRim || x.empty() || y.empty() ) { reject(surface); return; }

        const Stack forward=expandedMiddle(chain.second);
        const Stack reverse=expandedMiddle(chain.first);
        auto place=[&](const Strip& arm,const Placement& p)
        {
            for( size_t i=0; i<p.nodes.size(); ++i ) pts_[arm.start+i]=p.nodes[i];
        };
        // Do not let different sector choices for the same two
        // positions consume all the trials on a curved footprint.
        label tested=0;
        for( size_t row=0; row<std::max(x.size(),y.size()); ++row )
        for( size_t i=0; i<=row && i<x.size(); ++i )
        for( size_t j=(i==row ? 0 : row); j<=row && j<y.size(); ++j )
        {
            place(chain.first,x[i]); place(chain.second,y[j]);
            // Round robin over the middle layouts before spending the
            // budget on less common cuts of the two outside columns.
            const label stop=Foam::min(tested+16,budget);
            struct Layout
            {
                bool flip;
                label before,after;
                StripSide middle;
            };
            std::vector<Layout> valid;
            for( bool flip : {false,true} )
            {
                const Strip& a=flip ? chain.second : chain.first;
                const Strip& b=flip ? chain.first : chain.second;
                const Stack& mid=flip ? reverse : forward;
                const face& rim=mid.caps.front().ring;
                const label side=a.i+(a.i>b.i);
                const label n=rim.size(), inserted=(b.i+1+n-side)%n;
                Samples samples;
                if( !fitsRim(rim,side,regions,samples,&a.a.caps.front().ring) )
                {
                    reject(surface);
                    break;
                }
                for( const Ids& cuts : middleLayouts(n,inserted,flip) )
                {
                    StripSide middle;
                    if( !buildSide(mid,side,a.common,a.levelsA,a.start,
                        cuts,regions,samples,middle,&b) )
                    {
                        reject(surface);
                        continue;
                    }
                    // A cut at the other seam puts its two halves in
                    // different children. Otherwise they stay together.
                    auto slot=[&](label last)->label
                    {
                        return std::lower_bound(cuts.begin(),cuts.end(),last)-cuts.begin();
                    };
                    valid.push_back({flip,slot(inserted),slot(inserted+1),std::move(middle)});
                }
            }
            if( valid.empty() ) continue;
            const size_t combinations=first.cuts.size()+second.cuts.size()-1;
            for( size_t d=0; d<combinations && tested<stop; ++d )
                for( size_t u=0; u<=d && u<first.cuts.size() && tested<stop; ++u )
                {
                    const size_t v=d-u;
                    if( v>=second.cuts.size() ) continue;
                    auto& l=flankSide(chain.first,first,x[i],u);
                    auto& r=flankSide(chain.second,second,y[j],v);
                    if( !l.valid || !r.valid ) { reject(surface); continue; }
                    for( const auto& layout : valid )
                    {
                        const bool flip=layout.flip;
                        Trial t;
                        const rejection why=advanceChain
                        (
                            flip ? chain.second : chain.first,flip ? chain.first : chain.second,
                            layout.middle,flip ? r : l,flip ? l : r,layout.before,layout.after,
                            t,chain.repaired
                        );
                        if( why==ok )
                        {
                            ++chain.attempts;
                            chain.winner=std::move(t);
                            return;
                        }
                        reject(why);
                        if( ++tested==stop ) break;
                    }
                }
            if( tested>=budget ) return;
        }
    }

    // A defect nearer the core may make the full stack inadmissible.
    // Only shorten at another common interface, with a complete original
    // transition on all three columns. Keep a real defect inside the cut.
    void evaluateChain(Chain& chain,label full)
    {
        auto& a=chain.first;
        auto& b=chain.second;
        const label first=chain.start;
        auto evaluate=[&](label rows,label budget)
        {
            endAt(a,rows);
            endAt(b,rows);
            a.start=first;
            b.start=first+a.h.size();
            chain.count=a.h.size()+b.h.size();
            ++chain.heights;
            tryHeight(chain,budget);
        };
        evaluate(full,80);
        // A layout failure may have come from an upper ring. Only a
        // fixed wall constraint is independent of the chosen height.
        if( !chain.winner.parent.empty() || full<3 || chain.fixedRim ) return;

        // A shallow section and an intermediate one cover local and
        // distributed folds without trying every prefix of a deep stack.
        for( label target : {(full+1)/2,label(2)} )
        {
            label k=Foam::min(target,label(a.levelsA.size()-2));
            while( k>=2 && !(seamStop(a,k) && seamStop(b,k)) ) --k;
            if( k<2 ) break;
            auto hasFailure=[&](const Stack& stack,label last)
            {
                for( label m=0; m<=last; ++m )
                    for( label f : cells_[stack.bands[m].cell] ) if( bad_.found(f) ) return true;
                return false;
            };
            if( !hasFailure(a.a,k) && !hasFailure(a.b,a.panels[a.levelsA[k]].b)
             && !hasFailure(b.b,b.panels[b.levelsA[k]].b) ) break;
            evaluate(k,32);
            if( !chain.winner.parent.empty() ) return;
        }
    }

    bool unavailable(const Chain& chain) const
    {
        for( const Stack* column : {&chain.first.a,&chain.first.b,&chain.second.b} )
            for( const Band& band : column->bands )
                if( fixed_.found(band.cell) ) return true;
        return extraCells_>=150000;
    }

    void chainBatch(std::vector<Request>& pending,label* rejected)
    {
        const label n=pending.size();
        if( !n ) return;
        const bool trace=std::getenv("CFMESH_TRACE_STACKS")!=nullptr;
        const label base=pts_.size();
        label end=base;
        std::vector<Chain> jobs(n);
        for( label i=0; i<n; ++i )
        {
            const auto& r=pending[i];
            Chain& chain=jobs[i];
            chain.start=end;
            chain.count=r.first->levelsA[r.rows]+r.second->levelsA[r.rows]+2;
            end+=chain.count;
        }
        pts_.setSize(end);
        # ifdef USE_OMP
        const int nt=Foam::max(1,Foam::min(int(n),threadBudget::requested()));
        # pragma omp parallel for num_threads(nt) schedule(dynamic,1) if(n>=4)
        # endif
        for( label i=0; i<n; ++i )
        {
            const auto& request=pending[i];
            auto& chain=jobs[i];
            chain.first=*request.first; chain.second=*request.second;
            evaluateChain(chain,request.rows);
        }

        label used=base;
        for( Chain& chain : jobs )
        {
            stats_.chainWorkers=Foam::max(stats_.chainWorkers,chain.team);
            if( unavailable(chain) ) continue;
            ++stats_.chainCandidates;
            stats_.chainTrials+=chain.attempts;
            stats_.volumeTrials+=chain.attempts;
            for( label r=1; r<nReasons; ++r )
            {
                rejected[r]+=chain.rejected[r];
                if( r==surface ) stats_.chainRejectSurface+=chain.rejected[r];
                else stats_.chainRejectCells+=chain.rejected[r];
            }
            const Strip& a=chain.first;
            const Strip& b=chain.second;
            Trial& t=chain.winner;
            if( trace )
                Info<< "Connected edges at " << a.a.caps.front().ring.centre(points_)
                    << " edges " << a.i << " and " << b.i
                    << " rows " << label(a.b.bands.size()-1)
                    << ' ' << label(a.a.bands.size()-1) << ' ' << label(b.b.bands.size()-1)
                    << " heights " << chain.heights << " attempts " << chain.attempts << " surface " << chain.rejected[surface]
                    << " shell " << chain.rejected[shellError] << " volume " << chain.rejected[volumeError]
                    << " invalid " << chain.rejected[invalid] << " tets " << chain.rejected[faceTet]
                    << " weight " << chain.rejected[weight] << " angle " << chain.rejected[angle]
                    << " skew " << chain.rejected[skew] << " spacing " << chain.rejected[depth]
                    << " accepted " << label(!t.parent.empty()) << endl;
            if( t.parent.empty() ) continue;
            for( label k=0; k<chain.count; ++k ) pts_[used+k]=pts_[chain.start+k];
            for( Piece& piece : t.pieces ) for( label& v : piece.g )
                if( v>=base ) v=used+(v-chain.start);
            used+=chain.count;
            for( label c : t.parent ) fixed_.insert(c);
            for( const auto& piece : t.pieces ) if( piece.external>=0 ) fixed_.insert(piece.external);
            prune_|=t.replacesHubs;
            const label children=t.parent.size()-3;
            extraCells_+=children-label(a.a.bands.size()+a.b.bands.size()+b.b.bands.size()-3);
            stats_.volumeCells+=children;
            ++stats_.volumeRepairs;
            stats_.volumeFaces+=chain.repaired;
            seamWins_+=a.crossesPatch() || b.crossesPatch();
            ++stats_.chainRepairs;
            if( a.staggered() || b.staggered() ) ++stats_.chainStaggered;
            stats_.chainRepairedFaces+=chain.repaired;
            accepted_.push_back(std::move(t));
        }
        pts_.setSize(used);
        pending.clear();
    }

    void connectedEdges(const labelList& sites,label* rejected)
    {
        scopeTimer timer("cartesianMeshGenerator::connectedEdges");
        Ids centres;
        labelHashSet seen;
        // A failing face can be either the middle or an end of the
        // chain. Include the first ring of actual wall neighbours,
        // never a geometrically close wall on the other side of a gap.
        auto add=[&](label f)
        {
            if( faces_[f].size()>=3 && faces_[f].size()<=12
             && !fixed_.found(own_[f]) && seen.insert(f) ) centres.push_back(f);
        };
        for( bool direct : {true,false} )
            for( label f : sites )
            {
                if( nei_[f]>=0 || bad_.found(f)!=direct || fixed_.found(own_[f]) ) continue;
                const face& wall=faces_[f];
                if( wall.size()<3 || wall.size()>12 ) continue;
                add(f);
                const label patch=mesh_.faceIsInPatch(f);
                if( patch<0 || regions_[patch].empty() ) continue;
                for( label h : cells_[own_[f]] )
                {
                    const label c=across(h,own_[f]);
                    if( c<0 || fixed_.found(c) ) continue;
                    for( label g : cells_[c] )
                    {
                        if( nei_[g]>=0 || seen.found(g) || mesh_.faceIsInPatch(g)!=patch ) continue;
                        const face& other=faces_[g];
                        forAll(wall,i)
                        {
                            const label u=other.which(wall[i]);
                            if( u>=0 && other.prevLabel(u)==wall.nextLabel(i) )
                            {
                                add(g);
                                break;
                            }
                        }
                    }
                }
            }
        if( centres.empty() ) return;
        const int workers=Foam::max(1,threadBudget::requested());
        scratch_.resize(workers);
        // The plans own all strip data until the last batch in the
        // block has finished. The queue holds only two references and
        // a row index. Both discovery and cell construction run in parallel.
        std::vector<Request> pending;
        pending.reserve(128);
        label allowance=4096;
        for( size_t start=0; start<centres.size() && allowance && extraCells_<150000; start+=256 )
        {
            const label n=std::min(size_t(256),centres.size()-start);
            std::vector<std::vector<Strip>> plans(n);
            std::vector<std::vector<Request>> ready(n);
            # ifdef USE_OMP
            const int nt=Foam::min(int(n),workers);
            # pragma omp parallel num_threads(nt) if(n>=4)
            # endif
            {
                Cache& cache=scratch();
                cache.cells.clear();
                cache.faces.clear();
                # ifdef USE_OMP
                # pragma omp for schedule(dynamic,1)
                # endif
                for( label u=0; u<n; ++u )
                {
                    auto& arms=plans[u];
                    planWall(centres[start+u],arms,true);
                    for( size_t i=0; i<arms.size(); ++i )
                        for( size_t j=i+1; j<arms.size(); ++j )
                        {
                            const label k=commonRows(arms[i],arms[j]);
                            if( k ) ready[u].push_back(Request{&arms[i],&arms[j],k});
                        }
                }
            }
            for( const auto& row : ready ) for( const Request& r : row )
            {
                if( !allowance ) break;
                pending.push_back(r);
                --allowance;
                if( pending.size()==128 ) chainBatch(pending,rejected);
            }
            chainBatch(pending,rejected);
        }
        scratch_.clear();
        if( stats_.chainCandidates )
            Info<< "Connected-edge repair: " << stats_.chainRepairs << " of "
                << stats_.chainCandidates << " chains, " << stats_.chainTrials << " trials, "
                << stats_.chainRepairedFaces << " cleared, " << stats_.chainStaggered
                << " staggered, team " << stats_.chainWorkers << endl;
    }

    #include "variableWallFront.H"
    #include "wallTriangulation.H"

    void rebuildVolumes(const labelList& sites,const labelList& damage)
    {
        scopeTimer timer("cartesianMeshGenerator::rebuildVolumes");
        label rejected[nReasons]={};
        label fanSites=0, fanWins=0;
        const bool trace=std::getenv("CFMESH_TRACE_STACKS")!=nullptr;
        for( label seed : sites )
        {
            if( stats_.volumeTrials>=12000 || extraCells_>=150000 ) break;
            if( nei_[seed]>=0 || faces_[seed].size()>12 || fixed_.found(own_[seed]) ) continue;
            const label patch=mesh_.faceIsInPatch(seed);
            if( patch<0 || regions_[patch].empty() ) continue;
            const auto& type=mesh_.boundaries()[patch].patchType();
            if( type!="wall" && type!="patch" ) continue;
            Stack s;
            if( !discover(seed,s) || s.bottom>=0 || s.bands.size()<2 ) continue;

            std::vector<scalar> h(1,0);
            label fans=0;
            for( size_t k=0; k<s.bands.size(); ++k )
            {
                const Cap& cap=s.caps[k+1];
                if( nei_[cap.source.front()]<0 ) break;
                if( cap.hub>=0 )
                {
                    if( !replaceableFan(cap,s.bands[k].cell) ) break;
                    ++fans;
                }
                else if( cap.source.size()!=1 ) break;
                const scalar a=mag(s.caps[k].ring.area(points_));
                const scalar v=oldCell(s.bands[k].cell).v;
                if( !(v>VSMALL && a>VSMALL) ) break;
                h.push_back(h.back()+v/a);
            }
            if( h.size()<3 ) continue;
            ++stats_.volumeSites;
            const label trialsBefore=stats_.volumeTrials, acceptedBefore=stats_.volumeRepairs;
            const label surfaceBefore=rejected[surface], depthBefore=rejected[depth];
            const label size=pts_.size();
            bool done=false, crosses=false;
            for( const scalar scale : {0.5,0.30,0.70} )
            {
                for( label mode=0; mode<(h.size()>=4 ? 4 : 2); ++mode )
                {
                    ++stats_.volumeTrials;
                    label why=surface;
                    bool fixedWallFailure=false;
                    done=wallVolume(s,regions_[patch],h,scale,mode&1,mode&2,crosses,why,fixedWallFailure);
                    if( done ) break;
                    ++rejected[why];
                    pts_.setSize(size);
                    if( fixedWallFailure ) break;
                }
                if( done ) break;
            }
            if( fans )
            {
                ++fanSites;
                if( done ) ++fanWins;
            }
            if( crosses ) ++stats_.volumeCrossings;
            if( trace )
                Info<< "Wall front at " << faces_[seed].centre(points_) << " bands "
                    << label(h.size()-1) << " fans " << fans << " height " << h.back()
                    << " trials " << stats_.volumeTrials-trialsBefore << " surface "
                    << rejected[surface]-surfaceBefore << " spacing " << rejected[depth]-depthBefore
                    << " accepted " << stats_.volumeRepairs-acceptedBefore << endl;
        }
        if( fanSites )
            Info<< "Volume repair through split caps: " << fanWins << " of "
                << fanSites << " stacks rebuilt" << endl;
        // The shared-edge queue has its own bounded work allowance.
        // Difficult single columns cannot starve a compatible pair.
        sharedEdges(sites,rejected);
        connectedEdges(sites,rejected);
        variableFronts(sites,damage,rejected);
        reportPartitions();
        tiledWalls(sites,rejected);
        const label strips=stats_.sharedStrips;
        stats_.volumeRejectedSurface+=rejected[surface];
        stats_.volumeRejectedShellError+=rejected[shellError];
        stats_.volumeRejectedVolumeError+=rejected[volumeError];
        stats_.volumeRejectedInvalid+=rejected[invalid];
        stats_.volumeRejectedFaceTet+=rejected[faceTet];
        stats_.volumeRejectedWeight+=rejected[weight];
        stats_.volumeRejectedAngle+=rejected[angle];
        stats_.volumeRejectedSkew+=rejected[skew];
        stats_.volumeRejectedDepth+=rejected[depth];
        if( stats_.volumeSites || stats_.sharedCandidates || stats_.chainCandidates
         || stats_.frontCandidates )
            Info<< "Wall volume regeneration: " << stats_.volumeRepairs << " of "
                << stats_.volumeTrials << " trials, " << stats_.volumeSites << " sites, "
                << stats_.volumeCrossings << " beyond first row, " << strips << " shared strips, "
                << stats_.chainRepairs << " connected repairs, rejected "
                << rejected[surface] << " surface, " << rejected[shellError] << " shell, "
                << rejected[volumeError] << " volume, " << rejected[invalid] << " validity, "
                << rejected[faceTet] << " face-tet, " << rejected[weight] << " weight, "
                << rejected[angle] << " angle, " << rejected[skew] << " skew, "
                << rejected[depth] << " spacing" << endl;
    }

    void publish()
    {
        const label nf=faces_.size(), ni=mesh_.nInternalFaces(), nc=cells_.size();
        polyMeshGenModifier mod(mesh_);
        auto& faces=mod.facesAccess();
        auto& cells=mod.cellsAccess();
        std::map<label,Ids> shell, boundaryExtras;
        std::set<label> written;
        std::vector<face> more;
        Ids source, addresses;
        Ids retired;
        for( const auto& t : accepted_ )
            retired.insert(retired.end(),t.retired.begin(),t.retired.end());
        std::sort(retired.begin(),retired.end());
        const label kept=ni-label(retired.size());
        label nextCell=nc, nextInternal=kept;
        for( Trial& t : accepted_ )
        {
            Ids slot;
            for( label parent : t.parent )
            {
                const label c=shell.count(parent) ? nextCell++ : parent;
                slot.push_back(c);
                shell[c];
                if( c!=parent )
                    for( auto& kv : mod.cellSubsetsAccess() )
                        if( kv.second.contains(parent) ) kv.second.addElement(c);
            }
            for( Piece& side : t.pieces )
            {
                const label a=slot[side.a];
                const label b=side.b>=0 ? slot[side.b] : side.external;
                if( b>=0 && b<a ) side.g.flip();
                label id=side.original;
                if( id>=0 && written.insert(id).second )
                    faces[id].transfer(side.g);
                else
                {
                    const label extra=more.size();
                    more.emplace_back();
                    more.back().transfer(side.g);
                    source.push_back(id);
                    addresses.push_back(b>=0 ? nextInternal++ : -1);
                    if( b<0 ) boundaryExtras[id].push_back(extra);
                    id=nf+extra;
                }
                shell.at(a).push_back(id);
                if( side.b>=0 ) shell.at(b).push_back(id);
            }
        }

        // Retired faces have no surviving incident cells. Move only
        // the live tail into those slots, then append the new internal
        // panels. No whole-mesh reverse map is needed for a local edit.
        Ids moved(retired.size(),-1);
        label hole=0;
        for( label f=kept; f<ni; ++f )
        {
            if( std::binary_search(retired.begin(),retired.end(),f) ) continue;
            const label to=retired[hole++];
            moved[f-kept]=to;
            faces[to].transfer(faces[f]);
        }
        labelList start(nf-ni+1,1);
        start[0]=nextInternal;
        for( const auto& kv : boundaryExtras ) start[kv.first-ni+1]+=kv.second.size();
        for( label k=1; k<start.size(); ++k ) start[k]+=start[k-1];
        for( const auto& kv : boundaryExtras )
        {
            label f=start[kv.first-ni];
            for( label extra : kv.second ) addresses[extra]=++f;
        }
        auto address = [&](label f)
        {
            if( f<kept ) return f;
            if( f<ni ) return moved[f-kept];
            return f<nf ? start[f-ni] : addresses[f-nf];
        };
        if( !mod.faceSubsetsAccess().empty() )
        {
            labelList index(nf);
            forAll(index,f) index[f]=address(f);
            for( auto& kv : mod.faceSubsetsAccess() )
            {
                Ids children;
                for( size_t i=0; i<source.size(); ++i )
                    if( source[i]>=0 && kv.second.contains(source[i]) )
                        children.push_back(addresses[i]);
                kv.second.updateSubset(index);
                for( label f : children ) kv.second.addElement(f);
            }
        }
        forAll(mod.boundariesAccess(),patchI)
        {
            auto& patch=mod.boundariesAccess()[patchI];
            const label first=patch.patchStart()-ni;
            patch.patchSize()=start[first+patch.patchSize()]-start[first];
            patch.patchStart()=start[first];
        }
        // The boundary prefix can move down when two polygons replace
        // several triangles. Its destination is monotone, so transfer
        // that prefix forwards, and a growing suffix backwards.
        if( start.last()>nf ) faces.setSize(start.last());
        for( label f=ni; f<nf && address(f)<f; ++f )
            faces[address(f)].transfer(faces[f]);
        for( label f=nf; f-- > ni && address(f)>f; )
            faces[address(f)].transfer(faces[f]);
        if( start.last()<nf ) faces.setSize(start.last());
        for( size_t i=0; i<more.size(); ++i ) faces[addresses[i]].transfer(more[i]);

        cells.setSize(nextCell);
        for( const auto& kv : shell )
        {
            cell& g=cells[kv.first];
            g.setSize(kv.second.size());
            std::copy(kv.second.begin(),kv.second.end(),g.begin());
        }
        const int nt=threadBudget::requested();
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nt) schedule(static) if(nc>100000)
        # endif
        for( label c=0; c<nextCell; ++c )
            for( label& f : cells[c] ) if( f>=kept ) f=address(f);
        mod.clearTopologyAddressing();
        if( prune_ ) mod.removeUnusedVertices();
        mod.renumberMesh();
        mesh_.clearAddressingData();
    }

public:
    stackRepair
    (
        polyMeshGen& mesh, const labelHashSet& bad, scalar target,
        const meshOctree& tree, const std::vector<Ids>& regions,
        cartesianMeshGenerator::topologyStats& stats
    )
    :
        mesh_(mesh), faces_(mesh.faces()), cells_(mesh.cells()),
        own_(mesh.owner()), nei_(mesh.neighbour()), pts_(mesh.points()),
        points_(pts_), geometry_(mesh,skewnessSmoother::geometryOnly()),
        bad_(bad), target_(Foam::min(scalar(3.5),target)),
        sourceTree_(tree), nearest_(tree), regions_(regions), stats_(stats)
    {}

    // Operate on a caller-selected wall front and neighbouring interior
    // components. All layouts share one fixed-cell map. The commit is
    // deferred until all proposals have been evaluated.
    void growSharedEdges(const labelList& walls)
    {
        label rejected[nReasons]={};
        sharedEdges(walls,rejected);
        if( !accepted_.empty() ) publish();
    }

    void growConnectedEdges(const labelList& walls)
    {
        label rejected[nReasons]={};
        connectedEdges(walls,rejected);
        if( !accepted_.empty() ) publish();
    }

    void growVariableFronts(const labelList& walls)
    {
        label rejected[nReasons]={};
        variableFronts(walls,labelList(),rejected);
        if( !accepted_.empty() ) publish();
    }

    void growFronts(const labelList& walls, const labelList& sites)
    {
        rebuildVolumes(walls,sites);
        repackInterior(sites);
        if( !accepted_.empty() ) publish();
    }

    void regenerate()
    {
        const labelList sites=bad_.sortedToc();
        labelHashSet starts(bad_);
        for( label f : sites )
            for( label c : {own_[f],nei_[f]} )
                if( c>=0 ) for( label h : cells_[c] )
                    if( nei_[h]<0 ) starts.insert(h);
        labelHashSet traced;
        for( label f : sites )
        {
            if( nei_[f]<0 || traced.found(f) || faces_[f].size()>12 ) continue;
            Stack path;
            if( !discover(f,path) ) continue;
            for( const auto& cap : path.caps )
                for( label h : cap.source )
                {
                    traced.insert(h);
                    if( nei_[h]<0 ) starts.insert(h);
                }
        }
        regional(starts.sortedToc());
        hybrid(sites);
        growFronts(starts.sortedToc(),sites);
        Info<< "Regional layer regeneration: " << stats_.regionalRepairs << " of "
            << stats_.regionalTrials << " trials, " << stats_.regionalBands
            << " layer cells, " << stats_.regionalFaces << " failing faces repaired" << endl;
        Info<< "Hybrid transitions: " << stats_.hybridRepairs << " of "
            << stats_.hybridTrials << " trials, " << stats_.hybridPyramids
            << " pyramids, " << stats_.hybridTets << " tetrahedra, " << stats_.hybridFaces
            << " failing faces repaired" << endl;
    }

    void refill()
    {
        const labelList sites=bad_.sortedToc();
        // A failed boundary panel has no cell on its second side. In
        // that case repartition across a neighbouring internal face to
        // change the owner centre while keeping the wall exactly fixed.
        Ids order;
        std::set<Edge> seen;
        auto add=[&](label f)
        {
            if( nei_[f]>=0 && seen.insert(edgeKey(own_[f],nei_[f])).second )
                order.push_back(f);
        };
        for( label f : sites ) add(f);
        for( label f : sites )
            if( nei_[f]<0 ) for( label h : cells_[own_[f]] ) add(h);
        // Give every interface the cheap two-group trial before
        // spending the remaining budget on more costly changes.
        if( scratch_.empty() ) scratch_.resize(threadBudget::requested());
        const auto tryPairs=[&](size_t from, bool expand)
        {
            refillAll
            (
                order.size()-from,
                [&](label i, Refill& r) { return refillPair(order[from+i],expand,r); },
                [&](Refill& r) { r.most=60000-stats_.refillTrials; },
                [&](label i)
                {
                    const label f=order[from+i];
                    return fixed_.found(own_[f]) || fixed_.found(nei_[f]);
                }
            );
        };
        for( bool expand : {false,true} ) tryPairs(0,expand);
        // If the failed divider cannot be replaced, its owner may
        // still be repairable by moving a different internal divider.
        // Spend only the remaining budget on such indirect neighbours.
        const size_t direct=order.size();
        for( label f : sites )
        {
            if( stats_.refillTrials>=60000 ) break;
            if( nei_[f]<0 ) continue;
            for( label c : {own_[f],nei_[f]} )
                if( !fixed_.found(c) ) for( label h : cells_[c] ) add(h);
        }
        for( bool expand : {false,true} ) tryPairs(direct,expand);
        refillRegions(sites);
        if( !accepted_.empty() ) publish();
        Info<< "Cavity refill: " << stats_.refills << " of " << stats_.refillTrials
            << " trials, " << stats_.refillCells << " cells, " << stats_.refillFaces
            << " repaired faces, rejected " << rejected_[shellError] << " shell, "
            << rejected_[volumeError] << " volume, " << rejected_[invalid] << " validity, "
            << rejected_[faceTet] << " face-tet, " << rejected_[weight] << " weight, "
            << rejected_[angle] << " angle, " << rejected_[skew] << " skew, "
            << rejected_[depth] << " spacing" << endl;
    }

    void restore()
    {
        labelList seeds=bad_.toc();
        Foam::sort(seeds);
        labelHashSet seen;
        for( label f : seeds )
        {
            if( seen.size()>=20000 || extraCells_>=150000 ) break;
            for( label c : {own_[f],nei_[f]} )
                if( c>=0 && seen.insert(c) ) restoreColumn(c);
        }
        if( !accepted_.empty() ) publish();
        Info<< "Collapsed columns: restored " << stats_.restoredColumns
            << " of " << stats_.collapsedColumns << " with complete side panels, "
            << stats_.restoredLayers << " layer cells, " << stats_.restoredFaces
            << " failing faces repaired" << endl;
    }

    void run()
    {
        labelList seeds=bad_.toc();
        Foam::sort(seeds);
        stats_.stackStarts=seeds.size();
        // Boundary seeds first. Rejection of a trial leaves the entire
        // original stack available to the subsequent global measurement.
        label tested=0;
        for( bool wall : {true,false} )
            for( label f : seeds )
            {
                if( (nei_[f]<0)!=wall || visited_.found(f) || fixed_.found(own_[f])
                 || (nei_[f]>=0 && fixed_.found(nei_[f])) ) continue;
                if( faces_[f].size()<4 || faces_[f].size()>32 ) continue;
                if( tested>=20000 || extraCells_>150000 ) break;
                ++tested;
                Stack stack;
                if( !discover(f,stack) ) continue;
                for( const auto& cap : stack.caps )
                    for( label part : cap.source ) visited_.insert(part);
                attempt(stack);
            }
        if( !accepted_.empty() ) publish();
        Info<< "Layer stack repair: " << stats_.stacks << " of " << stats_.stackTrials
            << " candidates rebuilt, " << stats_.panelStacks << " segmented, "
            << stats_.stackCells << " cells into " << stats_.sectors << " sectors, "
            << stats_.stackFaces << " failing faces repaired" << endl;
        Info<< "Layer stack rejections: shell " << rejected_[shellError]
            << ", volume " << rejected_[volumeError] << ", validity " << rejected_[invalid]
            << ", decomposition " << rejected_[faceTet] << ", weight " << rejected_[weight]
            << ", angle " << rejected_[angle] << ", skew " << rejected_[skew]
            << ", thickness " << rejected_[depth]
            << ", surface " << rejected_[surface] << endl;
    }
};

} // End anonymous namespace

void cartesianMeshGenerator::rebuildLayerStacks
(
    const labelHashSet& failed,
    scalar target,
    topologyStats& stats
)
{
    if( failed.empty() || Pstream::parRun() || mesh_.procBoundaries().size() ) return;
    const auto start=std::chrono::steady_clock::now();
    scopeTimer timer_("cartesianMeshGenerator::rebuildLayerStacks");
    if( !octreePtr_ ) return;
    const auto regions=surfaceRegionsByPatch();
    stackRepair(mesh_,failed,target,*octreePtr_,regions,stats).run();
    stats.stackSeconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
}

void cartesianMeshGenerator::restoreCollapsedColumns
(
    const labelHashSet& failed,
    scalar target,
    topologyStats& stats
)
{
    if( failed.empty() || !octreePtr_ || Pstream::parRun() || mesh_.procBoundaries().size() )
        return;
    const auto start=std::chrono::steady_clock::now();
    scopeTimer timer_("cartesianMeshGenerator::restoreCollapsedColumns");
    const auto regions=surfaceRegionsByPatch();
    stackRepair(mesh_,failed,target,*octreePtr_,regions,stats).restore();
    stats.restoreSeconds=std::chrono::duration<double>
        (std::chrono::steady_clock::now()-start).count();
}

bool cartesianMeshGenerator::refillCavities
(
    const labelHashSet& failed,
    scalar target,
    topologyStats& stats
)
{
    if( failed.empty() || !octreePtr_ || Pstream::parRun() || mesh_.procBoundaries().size() )
        return false;
    scopeTimer timer_("cartesianMeshGenerator::refillCavities");
    const auto regions=surfaceRegionsByPatch();
    stackRepair(mesh_,failed,target,*octreePtr_,regions,stats).refill();
    return stats.refills!=0;
}

bool cartesianMeshGenerator::regenerateLayers
(
    const labelHashSet& failed, scalar target, topologyStats& stats
)
{
    if( failed.empty() || !octreePtr_ || Pstream::parRun() || mesh_.procBoundaries().size() )
        return false;
    scopeTimer timer_("cartesianMeshGenerator::regenerateLayers");
    const auto regions=surfaceRegionsByPatch();
    stackRepair(mesh_,failed,target,*octreePtr_,regions,stats).regenerate();
    return stats.regionalRepairs || stats.hybridRepairs || stats.coreRepairs || stats.volumeRepairs;
}

} // End namespace Foam
