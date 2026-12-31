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

// Sparse local reconstruction for both 3D paths. Face labels stay stable
// throughout the search. A chord divides a polygon on *both* sides. Joining
// cells removes their complete common interface and keeps the outer shell.
// Failed trials never reach polyMeshGen. Publish all accepted changes once.

#include "cartesianMeshGenerator.H"
#include "polyMeshGenModifier.H"
#include "skewnessSmoother.H"
#include "localFaceQuality.H"
#include "centreClearance.H"
#include "scopeTimer.H"
#include "threadBudget.H"
#include "meshOctree.H"
#include "nearestOfRegions.H"
#include "sourceWallFootprint.H"
#include "staggeredPanels.H"
#include "cutCellMesher.H"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <stdexcept>
#include <map>
#include <optional>
#include <set>
#include <tuple>
#include <unordered_map>
#include <vector>

namespace Foam
{
namespace
{
using Edge = std::pair<label,label>;
using Shell = std::vector<label>;
using Pieces = std::vector<face>;

Edge orderedEdge(label a, label b)
{
    return a < b ? Edge(a,b) : Edge(b,a);
}

struct Volume
{
    point centre;
    scalar vol;
};

using localRepair::Quality;

class cavityRepair
{
    polyMeshGen& mesh_;
    const pointField& p_;
    const faceListPMG& faces_;
    const cellListPMG& cells_;
    const labelList& own_;
    const labelList& nei_;
    const skewnessSmoother geom_;
    const scalar target_;
    const scalar angleLimit_;
    labelList sites_;
    const meshOctree* source_;
    std::optional<nearestOfRegions> nearest_;
    const std::vector<Shell>& regions_;

    // Changes and a cache of the centres of unchanged surrounding cells.
    std::map<label, Pieces> cuts_;
    std::map<label, Shell> shells_;
    std::map<label, label> parent_;
    std::map<label, label> size_;
    std::unordered_map<label, Volume> centres_;
    std::set<Edge> edges_;
    labelHashSet removed_, fixed_;
    Shell newRemoved_, newFixed_, newAnchors_, newVolumes_, newDistances_;     // (by a place of apart)
    std::unordered_map<label, Shell> star_;
    label contracted_ = 0;

    // Places far from each other are worked on at once (see apart): each
    // thread has a cavityRepair of its own, and notes for its place the
    // cells it read and those it may have changed. (around_: the centres of the cells with
    // changed sides, as they were before)
    const std::unordered_map<label, Shell>* stars_ = nullptr;
    const std::unordered_map<label, Volume>* around_ = nullptr;
    const cavityRepair* base_ = nullptr;        // (what a worker goes back to after each place)
    label place_ = -1, siteCount_ = 0;
    std::unordered_map<label, label> readBy_;
    std::vector<std::pair<label,label>> reads_, writes_;
    // (strict: also the cells whose sides it read but not their centres,
    // and the chords there were before it: those it added are in edges_)
    bool strict_ = false;
    const std::set<Edge>* before_ = nullptr;
    label newEnd_ = -1, newLimit_ = -1;
    cartesianMeshGenerator::topologyStats tally_;       // (what the constrained repair counts, of a place its own)

    const Shell& star(label v) const
    {
        return (stars_ ? *stars_ : star_).at(v);
    }

    void noteWrite(label c)
    {
        if( place_ >= 0 ) writes_.emplace_back(place_,c);
    }

    void noteRead(label c)
    {
        const auto note = readBy_.emplace(c,place_);
        if( note.second || note.first->second != place_ )
        {
            note.first->second = place_;
            reads_.emplace_back(place_,c);
        }
    }

    void removedNow(label f) { if( removed_.insert(f) && place_ >= 0 ) newRemoved_.push_back(f); }
    void fixedNow(label v) { if( fixed_.insert(v) && place_ >= 0 ) newFixed_.push_back(v); }

    // both cells of a face, as read or as changed
    void noteCells(label f, bool changed)
    {
        if( !strict_ ) return;
        for( label c : {own_[f],nei_[f],root(own_[f]),root(nei_[f])} )
            if( c >= 0 ) { if( changed ) noteWrite(c); else noteRead(c); }
    }

    bool isEdge(const Edge& e) const
    {
        return edges_.count(e) || (before_ && before_->count(e));
    }

    // New points: at the end of the list, or for a place of apart in the row of numbers it was given there. (All places
    // add points at once, and the numbers are made to follow each other when all are done.)
    label endOfPoints() const { return newEnd_>=0 ? newEnd_ : mesh_.points().size(); }
    void addPoint(const point& x)
    {
        auto& pts=mesh_.points();
        if( newEnd_<0 ) { pts.append(x);return; }
        if( newEnd_>=newLimit_ ) throw std::runtime_error("local repairs: more new points than a place was given");
        pts[newEnd_++]=x;
    }
    void dropPoints(label end)
    {
        if( newEnd_<0 ) mesh_.points().setSize(end);
        else newEnd_=end;
    }
    // how many faces fail, of which a place has a few
    label allSites() const { return place_>=0 ? siteCount_ : sites_.size(); }

    // The trials a place may make of those allowed for the whole mesh:
    // more than its share, as most places need far less than theirs.
    label share(label whole) const
    {
        if( place_ < 0 ) return whole;
        return Foam::max(label(2000), label(4.0*whole*sites_.size()/Foam::max(siteCount_,label(1))));
    }


    label root(label c) const
    {
        while( c >= 0 )
        {
            const auto it = parent_.find(c);
            if( it == parent_.end() ) break;
            c = it->second;
        }
        return c;
    }

    Shell shell(label c)
    {
        if( strict_ ) noteRead(c);
        const auto it = shells_.find(c);
        if( it != shells_.end() ) return it->second;
        return Shell(cells_[c].begin(), cells_[c].end());
    }

    template<class Fn>
    void pieces(const label f, Fn visit) const
    {
        const auto it = cuts_.find(f);
        if( it == cuts_.end() ) visit(faces_[f]);
        else for( const face& part : it->second ) visit(part);
    }

    Volume volume(label c)
    {
        if( place_ >= 0 ) noteRead(c);
        auto it = centres_.find(c);
        if( it != centres_.end() ) return it->second;
        if( around_ )
        {
            const auto was = around_->find(c);
            if( was != around_->end() ) return centres_.emplace(c, was->second).first->second;
        }
        Volume v;
        geom_.cellCentreAndVolume(c, v.centre, v.vol);
        centres_.emplace(c, v);
        return v;
    }

    bool irregular_=false, interiorOnly_=false;
    scalar growth_=1.2;

    // Reject disconnected/pinched shells, hanging edges and inconsistent
    // winding. Every vertex link must be exactly one cycle.
    bool closed(const Shell& s, const label c, const Shell& common) const
    {
        std::map<label, std::map<label,label>> links;
        label nf = 0, ne = 0;
        bool valid = true;
        for( label f : s )
        {
            const bool outward = root(own_[f]) == c;
            pieces(f, [&](const face& g)
            {
                ++nf;
                ne += g.size();
                forAll(g,i)
                {
                    const label a = g.prevLabel(i), b = g.nextLabel(i);
                    if( !links[g[i]].emplace(outward ? a : b, outward ? b : a).second )
                        valid = false;
                }
            });
        }
        if( !valid || nf < 4 || 2*(label(links.size()) + nf - 2) != ne ) return false;
        for( const auto& v : links )
        {
            const auto& ring = v.second;
            const label start = ring.begin()->first;
            label next = start;
            for( size_t k = 0; k < ring.size(); ++k )
            {
                auto it = ring.find(next);
                if( it == ring.end() || (k && next == start) ) return false;
                next = it->second;
            }
            if( next != start ) return false;
        }
        // Never strand an interior vertex when deleting a multi-face cap.
        for( label f : common )
            for( label v : faces_[f] ) if( !links.count(v) && !hiddenHub(v,common) ) return false;
        return true;
    }

    // The same signed pyramids as OpenFOAM's makeCellCentresAndVols.
    bool panelVolume(label c, const Shell& s, Volume& result) const
    {
        point estimate = vector::zero;
        vector sum = vector::zero, norm = vector::zero;
        std::vector<std::pair<point,vector>> sides;
        for( label f : s )
        {
            const bool outward = root(own_[f]) == c;
            pieces(f, [&](const face& g)
            {
                const point fc = g.centre(p_);
                const vector a = outward ? g.area(p_) : -g.area(p_);
                sides.emplace_back(fc,a);
                estimate += fc;
                sum += a;
                norm += cmptMag(a);
            });
        }
        if( sides.size() < 4 || cmptMax(cmptMag(sum)) > 1e-6*cmptMax(norm) ) return false;
        estimate /= scalar(sides.size());
        point centre = vector::zero;
        scalar v3 = 0;
        for( const auto& side : sides )
        {
            const scalar v = side.second & (side.first - estimate);
            centre += v*(0.75*side.first + 0.25*estimate);
            v3 += v;
        }
        if( !(v3>3*VSMALL) ) return false;
        result=Volume{centre/v3,v3/3};
        return true;
    }

    bool rebuild(label c, const Shell& s, scalar reference, bool join)
    {
        Volume v;
        if( !panelVolume(c,s,v)
         || !(mag(v.vol-reference)<=(join ? 1e-6 : 0.15)*reference) )
            return false;
        centres_[c]=v;
        return true;
    }

    // Shared decomposition base, positive owner/neighbour fans, pyramid
    // signs, interpolation weight, non-orthogonality and face skewness.
    Quality measure(label f,bool testDecomposition=true)
    {
        const point o = volume(root(own_[f])).centre;
        const bool internal = nei_[f] >= 0;
        const point n = internal ? volume(root(nei_[f])).centre : o;
        Quality q;
        pieces(f, [&](const face& g)
        {
            localRepair::checkPiece(g,p_,o,n,internal,q,testDecomposition);
        });
        return q;
    }

    // Rejected neighbours share the same unmodified cells. Cache
    // their old measurements for ONE seed. A successful join ends the
    // search for that seed. Trial centres are always measured afresh.
    using QualityCache = std::unordered_map<label,Quality>;
    const Quality& priorQuality(label f, QualityCache& cache)
    {
        const auto it=cache.find(f);
        if( it!=cache.end() ) return it->second;
        return cache.emplace(f,measure(f)).first->second;
    }

    using Baseline = std::map<label, Quality>;
    Baseline baseline(const Shell& a, const Shell& b, QualityCache* cache=nullptr)
    {
        Baseline old;
        for( const auto* s : {&a,&b} )
            for( label f : *s )
                if( !old.count(f) ) old.emplace(f,cache ? priorQuality(f,*cache) : measure(f));
        return old;
    }

    bool improves(const Baseline& old, label seed, bool join)
    {
        if( !old.at(seed).bad ) return false;
        for( const auto& kv : old )
        {
            const label f = kv.first;
            if( root(own_[f]) == root(nei_[f]) )
            {
                if( irregular_ && join && cuts_.count(f) ) return false;
                continue;
            }
            const Quality& was = kv.second;
            const Quality now = measure(f);
            if( now.invalid || (now.bad && (f == seed || !was.bad))
             || now.weight + 1e-12 < Foam::min(scalar(0.05),was.weight)
             || now.skew > Foam::max(target_,was.skew) + 1e-9
             || now.angle > Foam::max(angleLimit_,was.angle) + 1e-9
             || (cuts_.count(f) && (now.angle > angleLimit_ || now.skew > target_)) )
                return false;
            // Protect the wall-normal distance, including on adjacent walls.
            if( irregular_ && join )
            {
                // Do not undo a validated strip or accumulate repeated
                // concessions through a series of small accepted joins.
                if( cuts_.count(f) ) return false;
                if( nei_[f]<0 )
                {
                    const scalar d=distanceNow(f,was.distance).first->second;
                    const scalar limit=unpairedWall(f) ? growth_ : 1.2;
                    if( !(d>0 && now.distance>=0.8*d && now.distance<=limit*d) ) return false;
                }
            }
            else if( nei_[f] < 0 && (join || f != seed)
                   && mag(now.distance-was.distance) > 0.2*was.distance ) return false;
        }
        return true;
    }

    // One new non-crossing chord at a time. Only coplanar wall faces can
    // change subdivision. No point, wall outline or patch identity moves.
    bool divide(label f)
    {
        const face& g = faces_[f];
        const label m = g.size(), a = root(own_[f]), b = root(nei_[f]);
        if( m < 4 || m > 32 || cuts_.count(f) ) return false;
        const vector normal = g.normal(p_);
        if( b < 0 )
        {
            const label patch = mesh_.faceIsInPatch(f);
            if( patch < 0 ) return false;
            const word& type = mesh_.boundaries()[patch].patchType();
            // A paired boundary would need the same cut on its other side.
            if( type != "wall" && type != "patch" && type != "symmetry"
             && type != "symmetryPlane" ) return false;
            const scalar tol = 1e-8*Foam::sqrt(mag(g.area(p_)));
            for( label v : g ) if( mag((p_[v]-p_[g[0]]) & normal) > tol ) return false;
        }
        const auto va = volume(a), vb = b < 0 ? va : volume(b);
        const Shell x = shell(a), y = b < 0 ? Shell() : shell(b);
        const auto old = baseline(x,y);
        for( label length=2; length<=m/2; ++length )
        for( label i=0; i<(2*length == m ? m/2 : m); ++i )
        {
            const label j = (i+length)%m;
            const Edge edge = orderedEdge(g[i],g[j]);
            if( isEdge(edge) ) continue;
            Pieces pair{face(length+1),face(m-length+1)};
            forAll(pair[0],k) pair[0][k] = g[(i+k)%m];
            forAll(pair[1],k) pair[1][k] = g[(j+k)%m];
            if( (pair[0].area(p_) & normal) <= VSMALL
             || (pair[1].area(p_) & normal) <= VSMALL ) continue;
            cuts_.emplace(f,std::move(pair));
            if( rebuild(a,x,va.vol,false) && (b < 0 || rebuild(b,y,vb.vol,false))
             && improves(old,f,false) && closed(x,a,{}) && (b < 0 || closed(y,b,{})) )
            {
                edges_.insert(edge);
                noteCells(f,true);
                return true;
            }
            cuts_.erase(f);
            centres_[a] = va;
            if( b >= 0 ) centres_[b] = vb;
        }
        return false;
    }

    // Dissolve the common interface. If the defect is on a wall or a
    // folded side, joining across a different face can put the centroid
    // back on the correct side of every triangle without moving the wall.
    bool join(label seed, label side, QualityCache& cache)
    {
        label a = root(own_[side]), b = root(nei_[side]);
        if( b < 0 || a == b ) return false;
        if( a > b ) std::swap(a,b);
        const label count = size_[a] + size_[b] + 1;
        if( count > 3 ) return false; // at most four original cells
        polyMeshGenModifier modifier(mesh_);
        for( const auto& kv : modifier.cellSubsetsAccess() )
            if( kv.second.contains(a) != kv.second.contains(b) ) return false;
        const Shell x = shell(a), y = shell(b);
        Shell combined, common;
        for( label f : x )
        {
            if( root(own_[f]) == b || root(nei_[f]) == b )
            {
                for( const auto& kv : modifier.faceSubsetsAccess() )
                    if( kv.second.contains(f) ) return false;
                common.push_back(f);
            }
            else combined.push_back(f);
        }
        for( label f : y )
            if( root(own_[f]) != a && root(nei_[f]) != a ) combined.push_back(f);
        if( common.empty() || combined.size() > 64 ) return false;
        const auto va = volume(a), vb = volume(b);
        if( !(va.vol > VSMALL && vb.vol > VSMALL) ) return false;
        const auto old = baseline(x,y,&cache);
        parent_[b] = a;
        if( rebuild(a,combined,va.vol+vb.vol,true) && improves(old,seed,true)
         && closed(combined,a,common) )
        {
            for( label f : common )
            {
                noteCells(f,true);
                cuts_.erase(f);
                removedNow(f);
            }
            noteWrite(a);
            noteWrite(b);
            size_[a] = count;
            shells_.erase(b);
            shells_[a] = std::move(combined);
            return true;
        }
        parent_.erase(b);
        centres_[a] = va;
        return false;
    }

    // A pairwise join can leave the next bad cap on the wrong side of
    // the temporary centroid. Test the connected group as one operation.
    // Keep every outside panel. The usual search permits four cells.
    bool joinGroup(label seed, const Shell& group, QualityCache& cache, label limit=4)
    {
        const label keep=group.front();
        polyMeshGenModifier mod(mesh_);
        label count=0;
        scalar reference=0;
        Shell outer, shared;
        Baseline old;
        for( label c : group )
        {
            count+=size_[c]+1;
            if( count>limit ) return false;
            for( const auto& kv : mod.cellSubsetsAccess() )
                if( kv.second.contains(keep)!=kv.second.contains(c) ) return false;
            const scalar vol=volume(c).vol;
            if( !(vol>VSMALL) ) return false;
            reference+=vol;
            for( label f : shell(c) )
            {
                if( old.count(f) ) continue;
                // An irregular join may never undo a subdivision.
                // Reject it before rebuilding and measuring its shell.
                if( irregular_ && cuts_.count(f) ) return false;
                const label a=root(own_[f]), b=root(nei_[f]);
                const label other=a==c ? b : a;
                if( std::binary_search(group.begin(),group.end(),other) )
                {
                    for( const auto& kv : mod.faceSubsetsAccess() )
                        if( kv.second.contains(f) ) return false;
                    shared.push_back(f);
                }
                else
                {
                    if( outer.size()>=64 ) return false;
                    outer.push_back(f);
                }
                old.emplace(f,priorQuality(f,cache));
            }
        }
        if( !old.count(seed) ) return false;
        const Volume original=volume(keep);
        for( label c : group ) if( c!=keep ) parent_[c]=keep;
        if( rebuild(keep,outer,reference,true) && improves(old,seed,true)
         && closed(outer,keep,shared) )
        {
            for( label f : shared )
            {
                noteCells(f,true);
                cuts_.erase(f);
                removedNow(f);
            }
            for( label c : group ) noteWrite(c);
            size_[keep]=count-1;
            for( label c : group ) if( c!=keep ) shells_.erase(c);
            shells_[keep]=std::move(outer);
            return true;
        }
        for( label c : group ) if( c!=keep ) parent_.erase(c);
        centres_[keep]=original;
        return false;
    }

    label groupedJoins_=0;

    // If joining one cell pair would spoil the opposite cap, follow the
    // neighbouring column and reconstruct both sides of that cap together.
    // Only exact four-cell cycles are eligible. Each new pair is connected
    // to BOTH members of an earlier pair, by different faces.
    struct Pair
    {
        label a,b;
        Volume va, vb;
        Shell keep, common;
    };

    label coupled_=0, pairCells_=0, trials_=0;
    bool pairBands(label seed, label side, QualityCache& cache)
    {
        using PairList=std::vector<Pair>;
        PairList blocks;
        Baseline old;
        std::map<label,label> partner;
        polyMeshGenModifier mod(mesh_);
        auto nextCell=[&](label c,label f)
        {
            return root(own_[f])==c ? root(nei_[f]) : root(own_[f]);
        };

        auto add=[&](label a,label b)
        {
            if( a>b ) std::swap(a,b);
            if( a<0 || a==b || partner.count(a) || partner.count(b)
             || size_[a]+size_[b]>2 || blocks.size()>=32 ) return false;
            for( const auto& kv : mod.cellSubsetsAccess() )
                if( kv.second.contains(a)!=kv.second.contains(b) ) return false;
            Pair step{a,b,volume(a),volume(b),{},{}};
            if( !(step.va.vol>VSMALL && step.vb.vol>VSMALL) ) return false;
            // Read and cache the original geometry with no trial active.
            for( label c : {a,b} )
            {
                const Shell sides=shell(c);
                if( sides.size()>48 ) return false;
                for( label f : sides )
                {
                    const label out=nextCell(c,f);
                    if( out==a || out==b )
                    {
                        if( c==b ) continue;
                        for( const auto& kv : mod.faceSubsetsAccess() )
                            if( kv.second.contains(f) ) return false;
                        step.common.push_back(f);
                    }
                    else step.keep.push_back(f);
                    if( !old.count(f) ) old.emplace(f,priorQuality(f,cache));
                }
            }
            if( step.common.empty() ) return false;
            partner[a]=b;
            partner[b]=a;
            blocks.push_back(std::move(step));
            return true;
        };
        if( !add(root(own_[side]),root(nei_[side])) || !old.count(seed) ) return false;
        // Restore only the sparse trial state between attempts. No mesh
        // label is reassigned until the entire neighbourhood passes.
        auto undo=[&]()
        {
            for( const Pair& s : blocks )
            {
                parent_.erase(s.b);
                centres_[s.a]=s.va;
            }
        };
        while( trials_<share(60000) )
        {
            ++trials_;
            for( const Pair& s : blocks ) parent_[s.b]=s.a;
            for( const Pair& s : blocks )
                if( !rebuild(s.a,s.keep,s.va.vol+s.vb.vol,true) )
                { undo(); return false; }

            label blocked=-1;
            for( const auto& kv : old )
            {
                const label f=kv.first;
                const label a=root(own_[f]),b=root(nei_[f]);
                if( a==b ) continue;
                const Quality& was=kv.second;
                const Quality q=measure(f);
                if( q.invalid || (q.bad && (f==seed || !was.bad))
                 || q.weight+1e-12<Foam::min(scalar(0.05),was.weight)
                 || q.skew>Foam::max(target_,was.skew)+1e-9
                 || q.angle>Foam::max(angleLimit_,was.angle)+1e-9
                 || (cuts_.count(f) && (q.angle>angleLimit_ || q.skew>target_))
                 || (b<0 && mag(q.distance-was.distance)>0.2*was.distance) )
                {
                    // No change on a neighbouring level can fix a wall or
                    // an interface whose two centres were already rebuilt.
                    if( b<0 || (partner.count(a) && partner.count(b)) )
                    { undo(); return false; }
                    blocked=f;
                    break;
                }
            }
            if( blocked<0 )
            {
                for( const Pair& s : blocks )
                    if( !closed(s.keep,s.a,s.common) ) { undo(); return false; }
                for( Pair& s : blocks )
                {
                    for( label f : s.common )
                    {
                        cuts_.erase(f);
                        removedNow(f);
                    }
                    noteWrite(s.a);
                    noteWrite(s.b);
                    size_[s.a]+=size_[s.b]+1;
                    shells_.erase(s.b);
                    shells_[s.a]=std::move(s.keep);
                }
                if( blocks.size()>1 )
                {
                    ++coupled_;
                    pairCells_+=2*blocks.size();
                }
                return true;
            }
            undo();
            label a=root(own_[blocked]),c=root(nei_[blocked]);
            if( !partner.count(a) ) std::swap(a,c);
            if( !partner.count(a) || partner.count(c) || c<0 ) return false;
            const label b=partner.at(a);
            // Columns may have several smaller panels. Select the path
            // with the most nearly parallel opposite faces and axes.
            const vector first=volume(c).centre-volume(a).centre;
            const vector sideDir=volume(b).centre-volume(a).centre;
            std::set<label> around;
            for( label f : shell(c) )
            {
                const label d=nextCell(c,f);
                if( d>=0 && d!=c && !partner.count(d) ) around.insert(d);
            }
            scalar best=0;
            label other=-1;
            auto alignment=[](const vector& a,const vector& b)
            { return (a&b)/(mag(a)*mag(b)+VSMALL); };
            for( label f : shell(b) )
            {
                const label d=nextCell(b,f);
                if( !around.count(d) ) continue;
                const scalar score=Foam::min
                (
                    mag(faces_[f].normal(p_) & faces_[blocked].normal(p_)),
                    Foam::min(alignment(first,volume(d).centre-volume(b).centre),
                              alignment(sideDir,volume(d).centre-volume(c).centre))
                );
                if( score>0.4 && score>best ) { best=score; other=d; }
            }
            if( other<0 || !add(c,other) ) return false;
        }
        return false;
    }

    void joinColumns()
    {
        for( label seed : sites_ )
        {
            if( trials_>=share(60000) ) break;
            if( removed_.found(seed) || !measure(seed).bad ) continue;
            bool done=false;
            std::set<Edge> tried;
            QualityCache cache;
            auto test=[&](label f)
            {
                const label a=root(own_[f]),b=root(nei_[f]);
                if( b>=0 && a!=b && tried.insert(orderedEdge(a,b)).second )
                    done=pairBands(seed,f,cache);
            };
            test(seed);
            for( label c : {root(own_[seed]),root(nei_[seed])} )
            {
                if( done || c<0 ) break;
                Shell sides=shell(c);
                std::sort(sides.begin(),sides.end());
                for( label f : sides )
                {
                    test(f);
                    if( done || trials_>=share(60000) ) break;
                }
            }
        }
    }

    label tiled_=0, centred_=0;
    // Choose a common tessellation visible from both cell centres. Each
    // polygon has the old winding. A positive projected area for every
    // piece and each of its centre triangles excludes crossed tiles.
    bool retile(label f)
    {
        const face& g=faces_[f];
        const label n=g.size(), a=root(own_[f]), b=root(nei_[f]);
        if( n<4 || n>24 || cuts_.count(f) || a==b ) return false;
        const label patch=b<0 ? mesh_.faceIsInPatch(f) : -1;
        if( b<0 )
        {
            if( patch<0 || regions_[patch].empty() ) return false;
            const word& type=mesh_.boundaries()[patch].patchType();
            if( type!="wall" && type!="patch" ) return false;
        }
        const Volume va=volume(a), vb=b<0 ? va : volume(b);
        const point centre=g.centre(p_);
        const vector normal=g.normal(p_);
        const scalar area=mag(g.area(p_));
        const Shell x=shell(a),y=b<0 ? Shell{} : shell(b);
        const Baseline old=baseline(x,y);
        if( !old.at(f).bad || area<VSMALL ) return false;

        auto fits=[&](const point& q,scalar maxSqr)
        {
            point near=q;scalar d=GREAT;
            return nearest_->find(regions_[patch],q,near,d)>=0 && d<=maxSqr;
        };
        auto accept=[&](Pieces& parts)
        {
            if( parts.size()<2 ) return false;
            for( const face& part : parts )
            {
                const point fc=part.centre(p_);
                const scalar limit=sqr(0.05)*mag(part.area(p_));
                if( b<0 && !fits(fc,limit) ) return false;
                forAll(part,i)
                {
                    const point& u=p_[part[i]];
                    const point& w=p_[part.nextLabel(i)];
                    if( (((u-fc)^(w-fc))&normal)<=VSMALL ) return false;
                    if( b<0 && (!fits(u,limit) || !fits(0.5*(u+w),limit)) ) return false;
                }
            }
            cuts_[f]=std::move(parts);
            if( rebuild(a,x,va.vol,false) && (b<0 || rebuild(b,y,vb.vol,false))
             && improves(old,f,false) && closed(x,a,{}) && (b<0 || closed(y,b,{})) )
            {
                bool safe=true;
                if( b<0 )
                    for( const auto& part : cuts_[f] )
                    {
                        Quality q;
                        const point& c=centres_[a].centre;
                        localRepair::checkPiece(part,p_,c,c,false,q);
                        const scalar h=old.at(f).distance;
                        if( !(q.distance>0.2*h && q.distance<1.8*h) ) safe=false;
                    }
                if( safe )
                {
                    for( const auto& part : cuts_[f] )
                        forAll(part,i) edges_.insert(orderedEdge(part[i],part.nextLabel(i)));
                    ++tiled_;
                    return true;
                }
            }
            cuts_.erase(f);centres_[a]=va;
            if( b>=0 ) centres_[b]=vb;
            return false;
        };
        auto cost=[&](const face& part)
        {
            if( (part.area(p_)&normal)<=1e-10*area ) return scalar(GREAT);
            Quality q;
            localRepair::checkPiece(part,p_,va.centre,vb.centre,b>=0,q);
            if( q.invalid || q.bad || q.skew>target_ || q.angle>angleLimit_
             || q.weight<Foam::min(scalar(0.05),old.at(f).weight) ) return scalar(GREAT);
            return scalar(1)+0.1*q.skew+0.005*q.angle;
        };
        // Minimise the worst triangle cost of an ear triangulation, rather
        // than requiring a single base that sees the entire polygon.
        std::vector<scalar> best(n*n,GREAT);
        std::vector<label> mid(n*n,-1);
        for( label i=0; i<n-1; ++i ) best[i*n+i+1]=0;
        face tri(3);
        for( label len=2; len<n; ++len )
            for( label i=0; i+len<n; ++i )
            {
                const label j=i+len;
                if( len<n-1 && edges_.count(orderedEdge(g[i],g[j])) ) continue;
                for( label k=i+1; k<j; ++k )
                {
                    const scalar prior=Foam::max(best[i*n+k],best[k*n+j]);
                    if( prior>=best[i*n+j] ) continue;
                    tri[0]=g[i];tri[1]=g[k];tri[2]=g[j];
                    const scalar q=Foam::max(prior,cost(tri));
                    if( q<best[i*n+j] ) { best[i*n+j]=q;mid[i*n+j]=k; }
                }
            }
        if( mid[n-1]>=0 )
        {
            Pieces parts;
            std::vector<Edge> ranges{{0,n-1}};
            while( !ranges.empty() )
            {
                const Edge e=ranges.back();ranges.pop_back();
                const label i=e.first,j=e.second,k=mid[i*n+j];
                if( k<0 ) continue;
                tri[0]=g[i];tri[1]=g[k];tri[2]=g[j];
                parts.push_back(tri);
                ranges.emplace_back(i,k);ranges.emplace_back(k,j);
            }
            if( accept(parts) ) return true;
        }

        // An all-triangle fan can introduce acute angles at short edges.
        // Search over groups of consecutive sides to build larger tiles.
        auto& pts=polyMeshGenModifier(mesh_).pointsAccess();
        const label id=pts.size();
        std::vector<point> seeds{centre};
        const scalar h=Foam::sqrt(area);
        const scalar depth=mag((va.centre-centre)&normal);
        const scalar height=b>=0 ? mag((vb.centre-centre)&normal) : depth;
        if( b>=0 )
        {
            seeds.push_back(centre+0.25*height*normal);
            seeds.push_back(centre-0.25*depth*normal);
            seeds.push_back(0.5*centre+0.5*(height*va.centre+depth*vb.centre)/(depth+height+VSMALL));
        }
        forAll(g,i) if( n<=12 ) seeds.push_back(0.68*centre+0.32*p_[g[i]]);
        pts.append(centre);
        for( point pos : seeds )
        {
            if( b<0 )
            {
                const point start=pos;scalar d=GREAT;
                if( nearest_->find(regions_[patch],start,pos,d)<0 || d>0.0025*area ) continue;
            }
            if( mag(pos-centre)>0.5*h ) continue;
            pts[id]=pos;
            bool inside=true;
            forAll(g,i) if( (((p_[g[i]]-pos)^(p_[g.nextLabel(i)]-pos))&normal)<=1e-10*area )
            { inside=false;break; }
            if( !inside ) continue;
            // A narrow wall may need a bent, two-segment chord with
            // just two pieces. Both inherit the same centre and edges.
            const label width=b<0 ? n-2 : Foam::min(n-2,label(7));
            std::vector<scalar> matrix(n*(width+1),GREAT);
            auto tile=[&](label start,label len)
            {
                face part(len+2);
                for( label i=0; i<=len; ++i ) part[i]=g[(i+start)%n];
                part[len+1]=id;
                return part;
            };
            for( label start=0; start<n; ++start )
                for( label len=1; len<=width; ++len )
                    matrix[start*(width+1)+len]=cost(tile(start,len));
            for( label start=0; start<n; ++start )
            {
                std::vector<scalar> path(n+1,GREAT);
                Shell step(n+1);
                path[0]=0;
                for( label i=0; i<n; ++i )
                {
                    if( path[i]>=GREAT ) continue;
                    for( label len=1; len<=width && i+len<=n; ++len )
                    {
                        const scalar q=path[i]+matrix[((i+start)%n)*(width+1)+len];
                        if( q<path[i+len] ) { step[i+len]=len;path[i+len]=q; }
                    }
                }
                if( path[n]>=GREAT ) continue;
                Pieces parts;
                for( label j=n; j>0; j-=step[j] )
                    parts.push_back(tile(j+start-step[j],step[j]));
                if( parts.size()>=2 && accept(parts) ) { ++centred_;return true; }
            }
        }
        pts.setSize(id);
        return false;
    }

    void partitionFaces()
    {
        for( label f : sites_ )
            if( !removed_.found(f) && measure(f).bad ) retile(f);
        Info<< "Shared face tiles: " << tiled_ << " faces, " << centred_
            << " with new centre points" << endl;
    }

    // Collect the next row before indexing the incident faces. A vertex in
    // that row can keep the transition valid while the first row moves.
    std::map<label,Shell> support_;
    bool coupledFit_=false, triedTargetBase_=false;
    std::map<label,vector> aim_;
    label movedInterior_=0, targetBase_=-1;
    void nextRow(label f)
    {
        const face& base=faces_[f];
        const vector normal=base.normal(p_);
        Shell& extra=support_[f];
        for( label c : {own_[f],nei_[f]} ) if( c>=0 )
            for( label g : cells_[c] )
            {
                if( g==f || nei_[g]<0 || mag(faces_[g].normal(p_)&normal)<0.75 ) continue;
                bool touches=false;
                for( label v : faces_[g] ) if( base.which(v)>=0 ) touches=true;
                if( touches ) continue;
                const label d=own_[g]==c ? nei_[g] : own_[g];
                for( label h : cells_[d] )
                    for( label v : faces_[h] )
                        if( faces_[g].which(v)<0 &&
                            std::find(extra.begin(),extra.end(),v)==extra.end() )
                        {
                            extra.push_back(v);
                            if( extra.size()>=12 ) return;
                        }
            }
    }

    // Match the diagnostic's face-centre triangle planes and wall bands.
    // A candidate base must work on both sides. Use the shortest feasible
    // centre displacements as objectives, never as replacement centres.
    bool centreTargets(label seed,bool wallOnly)
    {
        aim_.clear();
        targetBase_=-1;
        triedTargetBase_=false;
        const face& g=faces_[seed];
        const label count=g.size();
        if( count<3 || count>24 ) return false;
        std::vector<localRepair::centreWindow> windows;
        const label n=nei_[seed]<0 ? 1 : 2;
        const label cellId[]={own_[seed],nei_[seed]};
        for( label j=0; j<n; ++j )
        {
            const label c=cellId[j];
            const point o=volume(c).centre;
            scalar scale=0;
            if( cells_[c].size()>64 ) return false;
            for( label h : cells_[c] )
                scale=Foam::max(scale,mag(faces_[h].centre(p_)-o));
            if( !(scale>VSMALL) ) return false;
            windows.emplace_back(o,scale);
            auto& w=windows.back();
            for( label h : cells_[c] )
            {
                if( wallOnly && h!=seed ) continue;
                const face& side=faces_[h];
                const point fc=side.centre(p_);
                if( nei_[h]<0 && !w.wall(fc,side.normal(p_)) ) return false;
                forAll(side,i)
                    if( !w.triangle(p_[side[i]],p_[side.nextLabel(i)],fc,own_[h]==c ? 1 : -1) )
                        return false;
            }
        }
        scalar best=GREAT;
        for( label k=0; k<count; ++k )
        {
            scalar cost=0;
            bool valid=true;
            vector delta[2];
            for( label j=0; j<n && valid; ++j )
            {
                auto w=windows[j];
                for( label i=1; i+1<count && valid; ++i )
                    valid=w.triangle(p_[g[k]],p_[g[(i+k)%count]],p_[g[(i+k+1)%count]],j ? -1 : 1);
                if( !valid || !w.target(delta[j]) ) valid=false;
                else cost+=magSqr(delta[j]);
            }
            if( valid && cost<best )
            {
                best=cost;
                targetBase_=k;
                for( label j=0; j<n; ++j ) aim_[cellId[j]]=delta[j];
                if( wallOnly ) return true;
            }
        }
        return best<GREAT;
    }

    label optimized_=0;
    // Several failed faces may need the same free node. Bound total
    // motion, volume drift and first-cell distance against the original
    // state even when a later trial revisits a successful fit.
    std::map<label,std::pair<point,scalar>> anchors_;
    std::map<label,scalar> referenceVolumes_, referenceDistances_;
    template<class M,class T> std::pair<typename M::iterator,bool> firstOf(M& m, label key, const T& value, Shell& fresh)
    {
        const auto r=m.emplace(key,value);
        if( r.second && place_>=0 ) fresh.push_back(key);
        return r;
    }
    std::pair<std::map<label,std::pair<point,scalar>>::iterator,bool> anchorNow(label v,const std::pair<point,scalar>& a)
    { return firstOf(anchors_,v,a,newAnchors_); }
    std::pair<std::map<label,scalar>::iterator,bool> volumeNow(label c,scalar v) { return firstOf(referenceVolumes_,c,v,newVolumes_); }
    std::pair<std::map<label,scalar>::iterator,bool> distanceNow(label f,scalar d) { return firstOf(referenceDistances_,f,d,newDistances_); }
    // Optimise a group of free shared vertices against signed tetrahedra.
    // The derivatives include movement of the face and both cell centres.
    // After every step recheck the full incident cells, not just the seed.
    using Layout = std::map<label,Pieces>;

    bool fit(label seed, bool adjacent, bool alternate, bool wide=false,
        bool slide=false, const Layout* proposed=nullptr,
        const std::map<label,point>* row=nullptr, bool sourceCut=false)
    {
        const face& cap=faces_[seed];
        if( cap.size()>(irregular_ ? 24 : 12) || (!adjacent && nei_[seed]<0) ) return false;
        Shell vars;
        std::set<label> cells;
        std::set<Edge> incident;
        // Up to 30 movable vertices. A cell depends only on the points
        // on its shell. Extra points of proposed cuts are always fixed.
        using Mask=unsigned long;
        std::map<label,Mask> affected;
        auto& pts=mesh_.points();
        std::vector<point> original;
        std::vector<scalar> limit;
        auto originalPoint=[&](label v) -> point
        {
            const auto it=anchors_.find(v);
            return it==anchors_.end() ? pts[v] : it->second.first;
        };
        struct SurfaceLimit
        {
            label patch=-1;
            scalar span=GREAT;
            scalar maxDistSq=0;
            vector normal=Zero;
        };
        std::vector<SurfaceLimit> surface;
        Shell candidates(cap.begin(),cap.end());
        if( adjacent )
        {
            for( label c : {own_[seed],nei_[seed]} )
                if( c>=0 ) for( label f : cells_[c] )
                    for( label v : faces_[f] )
                        if( std::find(candidates.begin(),candidates.end(),v)==candidates.end() )
                            candidates.push_back(v);
        }
        if( coupledFit_ ) for( label v : support_[seed] )
            if( std::find(candidates.begin(),candidates.end(),v)==candidates.end() )
                candidates.push_back(v);
        for( label v : candidates )
        {
            if( coupledFit_ )
            {
                bool locked=false;
                polyMeshGenModifier mod(mesh_);
                for( const auto& kv : mod.pointSubsetsAccess() )
                    if( kv.second.contains(v) ) locked=true;
                if( locked ) continue;
            }
            if( vars.size()>=(irregular_ ? 30u : 16u) ) break;
            const auto& star=this->star(v);
            if( star.empty() ) continue;
            // (whether v may move is read off the points of these faces, and another place may move those)
            if( place_>=0 ) for( label f : star )
                for( label c : {own_[f],nei_[f]} ) if( c>=0 ) noteRead(c);
            SurfaceLimit wall;
            if( star.back()>=mesh_.nInternalFaces() )
            {
                if( !irregular_ || !nearest_ || interiorOnly_ ) continue;
                wall.patch=mesh_.faceIsInPatch(star.back());
                if( wall.patch<0 || regions_[wall.patch].empty() ) continue;
                const auto& type=mesh_.boundaries()[wall.patch].patchType();
                if( type!="wall" && type!="patch" ) continue;
                bool locked=false;
                const vector normal=faces_[star.back()].normal(p_);
                for( label h : star ) if( nei_[h]<0 )
                {
                    if( mesh_.faceIsInPatch(h)!=wall.patch ||
                        (normal&faces_[h].normal(p_))<0.87 ) { locked=true; break; }
                    wall.span=Foam::min(wall.span,Foam::sqrt(mag(faces_[h].area(p_))));
                }
                polyMeshGenModifier mod(mesh_);
                for( const auto& kv : mod.pointSubsetsAccess() )
                    if( kv.second.contains(v) ) locked=true;
                if( locked || !(wall.span>VSMALL) ) continue;
                const point start=originalPoint(v);
                point nearest=start;
                scalar d0=GREAT;
                if( nearest_->find(regions_[wall.patch],start,nearest,d0)<0
                 || d0>sqr(0.025*wall.span) ) continue;
                wall.normal=normal;
                wall.maxDistSq=Foam::max(d0,sqr(1e-8*wall.span));
            }
            scalar shortest=GREAT,reach=0;
            for( label f : star )
            {
                const face& g=faces_[f];
                const label i=g.which(v);
                for( label w : {g.prevLabel(i),g.nextLabel(i)} )
                {
                    if( wide ) incident.insert(orderedEdge(v,w));
                    if( slide && (wall.patch<0 || nei_[f]<0) )
                        reach=Foam::max(reach,mag(originalPoint(w)-originalPoint(v)));
                    shortest=Foam::min(shortest,mag(originalPoint(w)-originalPoint(v)));
                }
            }
            if( shortest<=VSMALL ) continue;
            vars.push_back(v);
            original.push_back(pts[v]);
            const auto v0=anchorNow(v,std::make_pair(pts[v],0.45*shortest));
            scalar distance=(wide ? 2 : 1)*v0.first->second.second;
            // In a thin layer, the shortest edge measures the layer height.
            // Allow the second fit to slide farther along a smooth wall.
            // Preserve the edge directions, patch membership, projection
            // error, volume bounds and the limits on first-cell distance.
            if( slide )
            {
                if( wall.patch>=0 ) distance=Foam::min(0.07*reach,0.08*wall.span);
                else distance=Foam::max(distance,(coupledFit_ ? 0.25 : 0.15)*reach);
                if( !(distance>VSMALL) ) return false;
            }
            else if( wall.patch>=0 ) distance=Foam::min(distance/12,0.025*wall.span);
            surface.push_back(wall);
            limit.push_back(distance);
            const Mask bit=Mask(1)<<(vars.size()-1);
            for( label f : star )
            {
                affected[own_[f]]|=bit;
                if( nei_[f]>=0 ) affected[nei_[f]]|=bit;
            }
        }
        for( const auto& kv : affected ) cells.insert(kv.first);
        // Stage a new partition only after capturing the unmodified
        // neighbourhood. Earlier accepted subdivisions have different
        // addressing and stay out of subsequent point trials.
        std::map<label,Shell> recut;
        if( proposed )
        {
            for( const auto& kv : *proposed )
                for( label c : {own_[kv.first],nei_[kv.first]} ) if( c>=0 )
                {
                    cells.insert(c);
                    recut.emplace(c,shell(c));
                }
            for( label c : cells )
                for( label f : cells_[c] ) if( cuts_.count(f) ) return false;
        }
        // A source recut can already be valid with all old vertices
        // locked. Still check the real volumes and complete incident star.
        if( (vars.empty() && !sourceCut) || cells.size()>120 ) return false;
        Baseline old;
        std::map<label,Volume> saved;
        for( label c : cells )
        {
            saved[c]=volume(c);
            if( !(saved[c].vol>VSMALL) ) return false;
            volumeNow(c,saved[c].vol);
            for( label f : cells_[c] ) if( !old.count(f) )
            {
                const auto q=measure(f);
                if( q.invalid ) return false;
                old.emplace(f,q);
                if( nei_[f]<0 ) distanceNow(f,q.distance);
            }
        }
        // A support row alone cannot change the failing face or either
        // incident volume. The seed must participate in the acceptance test.
        if( coupledFit_ && !old.count(seed) ) return false;
        for( label c : cells ) noteWrite(c);
        const label nv=vars.size(),nd=3*nv;
        using Row=std::vector<scalar>;
        const scalar scale=Foam::sqrt(mag(cap.area(p_)));
        if( !std::isfinite(scale) || scale<=Foam::sqrt(VSMALL) ) return false;
        auto mask=[&](label c)
        {
            const auto it=affected.find(c);
            return it==affected.end() ? Mask(0) : it->second;
        };
        // Preserve the ordered baseline traversal. An unchanged incident
        // pair has exactly the same face, centres and decomposition. Cache
        // only within this fit, never across a trial or a change of layout.
        struct FaceState
        {
            label id;
            Mask depends;
            const Quality& was;
            Quality now;
            scalar sk,ang,wt,wall;
            bool split;
        };
        std::vector<FaceState> checks;
        checks.reserve(old.size());
        for( const auto& kv : old )
        {
            const label f=kv.first;
            const auto& q=kv.second;
            const bool split=proposed && proposed->count(f);
            checks.push_back
            ({
                f,mask(own_[f])|mask(nei_[f]),q,{},
                split ? target_ : Foam::max(target_,q.skew),
                split ? angleLimit_ : Foam::max(angleLimit_,q.angle),
                split ? 0.05 : Foam::min(scalar(0.05),q.weight),
                nei_[f]<0 ? referenceDistances_.at(f) : 0,split
            });
        }
        Mask moved=0;
        bool measured=false;
        // Constraint types: signed triangle, volume, skew, angle,
        // interpolation weight and wall normal distance.
        struct Constraint { label type,id,i,j,k,side; scalar bound,factor; label part=-1; };
        auto centre=[&](label c)
        {
            if( !cells.count(c) ) return;
            Volume v;
            if( proposed && recut.count(c) )
            {
                if( !panelVolume(c,recut.at(c),v) )
                    v=Volume{saved.at(c).centre,0};
            }
            else geom_.cellCentreAndVolume(c,v.centre,v.vol);
            centres_[c]=v;
        };
        // The same with one point of the cell moved, for the derivatives: only the faces at that point are measured
        // again, the others are kept until the step is taken. (sides: the faces of a cell and which points they have)
        struct Sides { std::vector<point> fc; std::vector<vector> fa; std::vector<Mask> has; };
        std::unordered_map<label,Sides> sides;
        auto sidesOf=[&](label c) -> const Sides&
        {
            const auto ins=sides.emplace(c,Sides());
            Sides& s=ins.first->second;
            if( !ins.second ) return s;
            const cell& cf=cells_[c];
            s.fc.resize(cf.size()); s.fa.resize(cf.size()); s.has.assign(cf.size(),0);
            forAll(cf,i)
            {
                geom_.faceCentreAndArea(cf[i],s.fc[i],s.fa[i]);
                if( own_[cf[i]]!=c ) s.fa[i]=-s.fa[i];
                for( label v : faces_[cf[i]] )
                    for( size_t j=0; j<vars.size(); ++j ) if( vars[j]==v ) s.has[i]|=Mask(1)<<j;
            }
            return s;
        };
        std::vector<point> fcNow;
        std::vector<vector> faNow;
        auto centreMoved=[&](label c,const Mask bit)
        {
            if( proposed && recut.count(c) ) { centre(c);return; }
            const Sides& s=sidesOf(c);
            const cell& cf=cells_[c];
            const label n=cf.size();
            fcNow.assign(s.fc.begin(),s.fc.end());
            faNow.assign(s.fa.begin(),s.fa.end());
            point estimate=vector::zero;
            for( label i=0; i<n; ++i )
            {
                if( s.has[i]&bit )
                {
                    geom_.faceCentreAndArea(cf[i],fcNow[i],faNow[i]);
                    if( own_[cf[i]]!=c ) faNow[i]=-faNow[i];
                }
                estimate+=fcNow[i];
            }
            estimate/=n;
            // (as cellCentreAndVolume adds them up, term by term)
            Volume v;
            v.centre=vector::zero;
            scalar v3=0;
            for( label i=0; i<n; ++i )
            {
                const scalar pyramid=faNow[i]&(fcNow[i]-estimate);
                v.centre+=pyramid*(0.75*fcNow[i]+0.25*estimate);
                v3+=pyramid;
            }
            if( Foam::mag(v3)>VSMALL ) v.centre/=v3;
            else v.centre=estimate;
            v.vol=v3/3.0;
            centres_[c]=v;
        };
        auto panel=[&](const Constraint& d) -> const face&
        {
            return d.part<0 ? faces_[d.id] : cuts_.at(d.id)[d.part];
        };
        auto determinant=[&](const Constraint& d)
        {
            const face& g=panel(d);
            const point& o=centres_.at(d.side ? nei_[d.id] : own_[d.id]).centre;
            const point z=d.k<0 ? g.centre(p_) : pts[g[d.k]];
            return ((pts[g[d.i]]-o)&((pts[g[d.j]]-o)^(z-o)))*d.factor;
        };
        auto value=[&](const Constraint& d)
        {
            if( !d.type ) return determinant(d)-d.bound;
            if( d.type==1 ) return (centres_.at(d.id).vol-d.bound)*d.factor;
            if( d.type==6 )
                return ((centres_.at(d.id).centre-saved.at(d.id).centre)&aim_.at(d.id))*d.factor-d.bound;
            if( d.type==7 )
            {
                const face& g=panel(d);
                const point o=centres_.at(own_[d.id]).centre;
                return (((g.centre(p_)-o)&g.normal(p_))-d.bound)*d.factor;
            }
            // These four derivative constraints read only skew, angle,
            // weight or distance. Face acceptance still uses measure(f).
            const Quality q=measure(d.id,false);
            if( d.type==2 ) return d.bound-q.skew;
            if( d.type==3 ) return d.bound-q.angle;
            if( d.type==4 ) return q.weight-d.bound;
            return (q.distance-d.bound)*d.factor;
        };
        std::set<label> active{seed};
        if( row )
        {
            // Begin at the regenerated row, but retain the old centres,
            // point positions and face limits for rollback and comparison.
            bool changed=false;
            for( label i=0; i<nv; ++i )
            {
                const auto next=row->find(vars[i]);
                if( next==row->end() ) continue;
                const vector step=next->second-original[i];
                pts[vars[i]]+=step/Foam::max(scalar(1),mag(step)/limit[i]);
                changed |= pts[vars[i]]!=original[i];
            }
            if( !changed ) return false;
            for( label c : cells ) centre(c);
        }
        if( coupledFit_ && !row && (!proposed || nei_[seed]<0) )
        {
            // Several failing panels can constrain the same row. Drive
            // them together, then re-evaluate the whole incident star.
            for( label c : {own_[seed],nei_[seed]} ) if( c>=0 )
                for( label f : cells_[c] )
                    if( active.size()<5 && old.count(f) && old.at(f).bad )
                        active.insert(f);
        }
        if( proposed )
        {
            // Keep the wall's neighbouring failures active. A purely
            // internal partition can leave old failures for another
            // trial. Every newly failing neighbour must recover.
            for( const auto& kv : *proposed )
            {
                cuts_.emplace(kv.first,kv.second);
                active.insert(kv.first);
            }
            for( const auto& kv : recut ) centre(kv.first);
        }
        std::map<std::tuple<label,label,label>,Constraint> bounds;
        std::map<label,label> initial;
        // A thirty-point fit has ninety coordinates. Even a single
        // bad cap can activate more than thirty interpolation-weight
        // and angle bounds. Keep those constraints in the system on
        // small residuals, with bounded work on distributed damage.
        const bool smallGroup=coupledFit_ && allSites()<=(proposed ? 128 : 32);
        const size_t maxBounds=smallGroup ? 84 : wide ? 30 : 18;
        const size_t maxRows=smallGroup ? 100 : 36;
        const label iterations=proposed ? (smallGroup ? 22 : 12) : smallGroup ? 36 : coupledFit_ ? 20 :
            slide ? 50 : irregular_ ? 35 : wide ? 28 : 22;
        scalar leastWrong=GREAT;
        label leastAt=0;
        for( label iter=0; iter<iterations; ++iter )
        {
            std::vector<Constraint> constraints;
            bool safe=true,viable=true;
            for( const auto& kv : saved )
            {
                const scalar v=referenceVolumes_.at(kv.first),ratio=centres_.at(kv.first).vol/v;
                if( !(ratio>0.1) ) { viable=false;break; }
                if( proposed && recut.count(kv.first) )
                {
                    const scalar base=kv.second.vol;
                    const scalar now=centres_.at(kv.first).vol;
                    const scalar lo=Foam::max(0.95*base,0.8*v),hi=Foam::min(1.05*base,1.2*v);
                    if( now<lo || now>hi )
                    {
                        safe=false;
                        const bool low=now<lo;
                        constraints.push_back({1,kv.first,0,0,0,0,low ? lo+0.005*v : hi-0.005*v,low ? 1/v : -1/v});
                    }
                }
                else if( ratio<0.80 || ratio>1.20 )
                {
                    safe=false;
                    constraints.push_back({1,kv.first,0,0,0,0,v*(ratio<1 ? 0.82 : 1.18),ratio<1 ? 1/v : -1/v});
                }
            }
            if( !viable ) break;
            if( proposed || row || iter ) for( auto& check : checks )
            {
                const label f=check.id;
                if( !measured || (check.depends&moved) ) check.now=measure(f);
                const Quality& q=check.now;
                const Quality& was=check.was;
                const bool split=check.split;
                const scalar sk=check.sk,ang=check.ang,wt=check.wt;
                if( q.invalid || (q.bad && (!was.bad || f==seed || (coupledFit_ && active.count(f)))) )
                { safe=false;active.insert(f); }
                if( q.skew>sk+1e-9 )
                { safe=false;constraints.push_back({2,f,0,0,0,0,sk-1e-5,1}); }
                if( q.angle>ang+1e-8 )
                { safe=false;constraints.push_back({3,f,0,0,0,0,ang-1e-4,1}); }
                if( q.weight+1e-12<wt )
                { safe=false;constraints.push_back({4,f,0,0,0,0,wt+1e-7,1}); }
                const scalar wall=check.wall;
                if( split && nei_[f]<0 )
                {
                    // The aggregate face quality cannot represent each
                    // child's signed height. Constrain every child.
                    const point o=centres_.at(own_[f]).centre;
                    label index=0;
                    for( const auto& g : cuts_.at(f) )
                    {
                        const scalar h=(g.centre(p_)-o)&g.normal(p_);
                        const scalar lower=sourceCut ? 0.8 : 0.2;
                        const scalar upper=sourceCut ? 1.2 : 1.8;
                        if( !(h>=lower*wall && h<=upper*wall) )
                        {
                            safe=false;
                            const bool low=h<lower*wall;
                            constraints.push_back({7,f,0,0,0,0,(low ? lower+0.02 : upper-0.02)*wall,
                                low ? 1.0 : -1.0,index});
                        }
                        ++index;
                    }
                    continue;
                }
                const scalar tolerance=interiorOnly_ && !coupledFit_ ? 0.05 : 0.2;
                if( nei_[f]<0 && mag(q.distance-wall)>tolerance*wall )
                {
                    safe=false;
                    const bool low=q.distance<wall;
                    const scalar ratio=interiorOnly_ && !coupledFit_ ? (low ? 0.96 : 1.04) : (low ? 0.81 : 1.19);
                    constraints.push_back({5,f,0,0,0,0,ratio*wall,low ? 1.0 : -1.0});
                }
            }
            measured=proposed || row || iter;
            if( measured && safe )
            {
                if( wide ) for( const auto& e : incident )
                {
                    const vector d=originalPoint(e.first)-originalPoint(e.second);
                    if( (d&(pts[e.first]-pts[e.second]))<0.3*magSqr(d) )
                    { safe=false;break; }
                }
                // Bound cumulative wall motion, including any return
                // to a shared vertex from the next damaged site.
                if( irregular_ && safe ) for( label j=0; j<nv; ++j )
                {
                    const auto& wall=surface[j];
                    if( wall.patch<0 || pts[vars[j]]==original[j] ) continue;
                    const point& x=pts[vars[j]];
                    const point& start=anchors_.at(vars[j]).first;
                    point nearest=x;
                    scalar d=GREAT;
                    if( mag(x-start)>limit[j]+VSMALL
                     || nearest_->find(regions_[wall.patch],x,nearest,d)<0
                     || d>wall.maxDistSq )
                    { safe=false; break; }
                }
                if( proposed && safe )
                {
                    for( const auto& kv : recut )
                        if( !closed(kv.second,kv.first,{}) ) safe=false;
                    for( const auto& kv : *proposed )
                    {
                        const vector before=faces_[kv.first].normal(p_);
                        const scalar area=mag(faces_[kv.first].area(p_));
                        const bool wall=nei_[kv.first]<0;
                        scalar sum=0;
                        for( const face& child : kv.second )
                        {
                            if( !positivePanel(child,before,area,wall ? 0.9 : 0.8) ) safe=false;
                            sum+=mag(child.area(p_));
                        }
                        // A wall represents an input surface. A divider
                        // can bend more, within the volume, angle, skew
                        // and weight limits on both sides of each child.
                        if( !(mag(sum-area)<=(wall ? 0.02 : 0.125)*area) ) safe=false;
                    }
                }
                if( safe )
                {
                    if( coupledFit_ )
                    {
                        movedInterior_=0;
                        for( label j=0; j<nv; ++j )
                            if( pts[vars[j]]!=original[j] ) ++movedInterior_;
                    }
                    return true;
                }
                break;
            }
            if( vars.empty() ) break;
            for( const auto& c : constraints )
                bounds[{c.id,c.type*(c.factor<0 ? -1 : 1),c.part}]=c;
            if( bounds.size()>maxBounds || active.size()>(wide ? 8u : 5u) ) break;
            constraints.clear();
            for( const auto& kv : bounds ) constraints.push_back(kv.second);
            for( label f : active )
            {
                label index=-1;
                pieces(f,[&](const face& g)
                {
                    const label part=proposed && proposed->count(f) ? ++index : -1;
                    const label n=g.size();
                    const point fc=g.centre(p_);
                    auto tri=[&](label i,label j,label k,label side)
                    {
                        const vector a=pts[g[j]]-pts[g[i]];
                        const vector b=(k<0 ? fc : pts[g[k]])-pts[g[i]];
                        // Straight runs of edges occur on the walls of a split
                        // layer. A collinear fan has no usable normal yet. Use
                        // a scale-relative floor so its derivative stays finite.
                        const scalar area=Foam::max(mag(a^b),1e-10*sqr(scale));
                        return Constraint{0,f,i,j,k,side,(irregular_ ? 1e-7 : 1e-6)*scale,(side ? -1 : 1)/area,part};
                    };
                    const label ns=nei_[f]>=0 ? 2 : 1;
                    scalar best=-GREAT;
                    label base=0,second=0;scalar runner=-GREAT;
                    for( label i=0; i<n; ++i )
                    {
                        scalar least=GREAT;
                        for( label side=0; side<ns; ++side )
                        {
                            const auto x=tri(i,(i+1)%n,-1,side);
                            if( value(x)<1e-4*scale ) constraints.push_back(x);
                            for( label j=1; j+1<n; ++j )
                                least=Foam::min(least,value(tri(i,(i+j)%n,(i+j+1)%n,side)));
                        }
                        if( least>best ) { runner=best;second=base;best=least;base=i; }
                        else if( least>runner ) { runner=least;second=i; }
                    }
                    if( coupledFit_ && !iter && f==seed ) triedTargetBase_=base==targetBase_;
                    // The nearest feasible centre can need a different base
                    // than the one least inverted at the old centres.
                    if( coupledFit_ && alternate && f==seed && targetBase_>=0 )
                        base=targetBase_;
                    else if( alternate && f==seed && best<=0 )
                        base=n==4 ? (base+1)%n : second;
                    if( wide && part<0 && best<0 )
                    {
                        const auto it=initial.emplace(f,base);
                        if( iter<18 ) base=it.first->second;
                    }
                    for( label side=0; side<ns; ++side )
                        for( label j=1; j+1<n; ++j )
                        {
                            const auto x=tri(base,(base+j)%n,(base+j+1)%n,side);
                            if( value(x)<1e-4*scale ) constraints.push_back(x);
                        }
                });
            }
            if( coupledFit_ && !proposed && !row && iter<6 )
                for( const auto& kv : aim_ )
                {
                    const scalar d=mag(kv.second);
                    if( d>1e-10*scale && saved.count(kv.first) )
                        constraints.push_back({6,kv.first,0,0,0,0,1.01*d,1/d});
                }
            if( constraints.empty() || constraints.size()>maxRows ) break;
            Row current;
            std::vector<Mask> depends;
            std::set<label> needed;
            current.reserve(constraints.size());
            depends.reserve(constraints.size());
            for( const auto& d : constraints )
            {
                current.push_back(value(d));
                if( !std::isfinite(current.back()) ) { viable=false;break; }
                if( d.type==1 || d.type==6 )
                {
                    needed.insert(d.id);
                    depends.push_back(mask(d.id));
                }
                else
                {
                    needed.insert(own_[d.id]);
                    if( nei_[d.id]>=0 ) needed.insert(nei_[d.id]);
                    depends.push_back(mask(own_[d.id])|mask(nei_[d.id]));
                }
            }
            if( !viable ) break;
            // Given up once the bounds that are broken come no nearer: eight steps without a tenth less in all. (On a disc
            // of 360 sides 97 of 100 fits failed, most of them after all of their steps, and took 70 s of 72; those that
            // succeed do so within a dozen steps.)
            scalar wrong=0;
            for( scalar x : current ) wrong+=Foam::max(scalar(0),-x);
            if( wrong<0.9*leastWrong ) { leastWrong=wrong;leastAt=iter; }
            else if( iter-leastAt>=8 ) break;
            std::vector<Row> jac(current.size(),Row(nd,0));
            const scalar eps=1e-6;
            // All three derivatives touch the same cell set. An unrelated
            // constraint has identically zero derivative, so never evaluate
            // it at the perturbed point. Restore the exact baseline centres
            // before moving on to any other point, even on an invalid step.
            std::vector<std::pair<label,Volume>> touched;
            std::vector<size_t> rows;
            rows.reserve(current.size());
            for( label i=0; i<nv; ++i )
            {
                const Mask bit=Mask(1)<<i;
                rows.clear();
                for( size_t k=0; k<current.size(); ++k )
                    if( depends[k]&bit ) rows.push_back(k);
                if( rows.empty() ) continue;
                touched.clear();
                for( label c : needed ) if( mask(c)&bit )
                {
                    touched.emplace_back(c,centres_.at(c));
                    if( !(proposed && recut.count(c)) ) sidesOf(c);
                }
                for( label j=0; j<3; ++j )
                {
                    scalar& x=pts[vars[i]][j];
                    const scalar prior=x;
                    x+=eps*limit[i];
                    for( const auto& kv : touched ) centreMoved(kv.first,bit);
                    for( size_t k : rows )
                    {
                        const scalar change=value(constraints[k])-current[k];
                        if( !(mag(change)<0.01*Foam::sqrt(VGREAT)*eps) ) { viable=false;break; }
                        jac[k][3*i+j]=change/eps;
                    }
                    x=prior;
                    if( !viable ) break;
                }
                for( const auto& kv : touched ) centres_.at(kv.first)=kv.second;
                if( !viable ) break;
            }
            if( !viable ) break;
            if( irregular_ ) for( label j=0; j<nv; ++j )
            {
                if( surface[j].patch<0 ) continue;
                const vector n=surface[j].normal;
                for( auto& row : jac )
                {
                    const vector grad(row[3*j],row[3*j+1],row[3*j+2]);
                    const vector tangent=grad-(grad&n)*n;
                    for( label i=0; i<3; ++i ) row[3*j+i]=tangent[i];
                }
            }
            // Reuse the same norms for all sweeps. Keep the original
            // summation order and the same division for each component.
            Row step(nd,0),norm(current.size(),0);
            for( size_t k=0; k<current.size(); ++k )
                for( scalar x : jac[k] ) norm[k]+=sqr(x);
            for( label sweep=0; sweep<(irregular_ ? 25 : wide ? 16 : 12); ++sweep )
            for( size_t k=0; k<current.size(); ++k )
            {
                if( !(norm[k]>1e-28*sqr(scale)) ) continue;
                scalar v=current[k];
                for( label j=0; j<nd; ++j ) v+=step[j]*jac[k][j];
                if( v<0 )
                    for( label j=0; j<nd; ++j ) step[j]-=v*jac[k][j]/norm[k];
            }
            scalar movement=0;
            moved=0;
            for( label j=0; j<nv; ++j )
            {
                const vector delta(step[3*j],step[3*j+1],step[3*j+2]);
                const point& origin=anchors_.at(vars[j]).first;
                const vector offset=pts[vars[j]]-origin+(slide ? 0.87 : 1.012)*limit[j]*delta;
                point x=origin+offset/Foam::max(scalar(1),mag(offset)/limit[j]);
                if( irregular_ && surface[j].patch>=0 && x!=pts[vars[j]] )
                {
                    // A point that starts on its own patch must stay on it.
                    // For an offset snapped point never increase the gap.
                    point q=x;
                    scalar d=GREAT;
                    if( nearest_->find(regions_[surface[j].patch],x,q,d)<0
                     || (d>surface[j].maxDistSq && mag(q-origin)>limit[j]) )
                        x=pts[vars[j]];
                    else if( d>surface[j].maxDistSq ) x=q;
                }
                // Use exact scalar comparisons, not the tolerant vector
                // comparison. Even a sub-tolerance shift needs a recheck.
                const point& was=pts[vars[j]];
                if( x.x()!=was.x() || x.y()!=was.y() || x.z()!=was.z() ) moved|=Mask(1)<<j;
                movement=Foam::max(movement,mag(x-was)/limit[j]);
                pts[vars[j]]=x;
            }
            if( movement<1e-8 ) break;
            for( const auto& kv : affected ) if( moved&kv.second ) { centre(kv.first);sides.erase(kv.first); }
        }
        if( proposed ) for( const auto& kv : *proposed ) cuts_.erase(kv.first);
        for( label j=0; j<nv; ++j ) pts[vars[j]]=original[j];
        for( const auto& kv : saved ) centres_[kv.first]=kv.second;
        return false;
    }

    void fitCells()
    {
        for( bool adjacent : {false,true} )
            for( label f : sites_ )
                if( measure(f).bad && (fit(f,adjacent,false) || (adjacent && fit(f,adjacent,true))) ) ++optimized_;
        // For difficult slivers, let the free point travel further
        // along its layer. Keep every incident edge pointing forward
        // with at least 30 percent of its original projected length.
        for( label f : sites_ )
            if( measure(f).bad && (fit(f,true,false,true) || fit(f,true,true,true)) )
                ++optimized_;
    }

    // At most this many trials, 24 for one face.
    label joinTrials_=0;
    void joinNeighbours(label budget)
    {
        for( label f : sites_ )
        {
            if( !budget ) break;
            if( removed_.found(f) || !measure(f).bad ) continue;
            const label a=root(own_[f]), b=root(nei_[f]);
            std::set<Shell> tried;
            bool done=false;
            // The widest shared areas are usually the next caps in a
            // layer run. Prefer them to narrow lateral connections.
            auto neighbours=[&](label c)
            {
                std::map<label,scalar> areas;
                for( label edge : shell(c) )
                {
                    const label first=root(own_[edge]), second=root(nei_[edge]);
                    if( second<0 ) continue;
                    const label other=first==c ? second : first;
                    if( other==a || other==b ) continue;
                    if( strict_ ) noteRead(other);
                    areas[other]+=mag(faces_[edge].area(p_));
                }
                std::vector<std::pair<scalar,label>> order;
                for( const auto& kv : areas ) order.emplace_back(-kv.second,kv.first);
                std::sort(order.begin(),order.end());
                Shell result;
                for( const auto& kv : order )
                {
                    result.push_back(kv.second);
                    if( result.size()==4 ) break;
                }
                return result;
            };
            const Shell x=neighbours(a), y=b>=0 ? neighbours(b) : Shell{};
            QualityCache cache;
            auto test=[&](Shell region)
            {
                if( done || !budget ) return;
                std::sort(region.begin(),region.end());
                if( std::adjacent_find(region.begin(),region.end())!=region.end()
                 || !tried.insert(region).second ) return;
                --budget;
                ++joinTrials_;
                done=joinGroup(f,region,cache);
                if( done ) ++groupedJoins_;
            };
            if( b>=0 )
            {
                for( label i : x ) test({a,b,i});
                for( label i : y ) test({a,b,i});
                for( size_t i=0; i<x.size() && i<2; ++i )
                    for( size_t j=0; j<y.size() && j<2; ++j )
                        test({a,b,x[i],y[j]});
            }
            for( label c : {a,b} )
            {
                if( c<0 || done ) break;
                const Shell& side=c==a ? x : y;
                for( size_t i=1; i<side.size(); ++i )
                    for( size_t j=0; j<i; ++j ) test({c,side[j],side[i]});
            }
        }
    }

    // Collapse one interior edge only if its full star can be rebuilt.
    // Suppress a candidate if it would erase a triangle, identify two
    // existing edges, touch a wall, or overlap a previous contraction.
    bool contract(label seed, label from, label to)
    {
        // (a neighbour may have fixed either end)
        for( label v : {from,to} ) for( label f : star(v) ) noteCells(f,false);
        if( fixed_.found(from) || fixed_.found(to) ) return false;
        polyMeshGenModifier mod(mesh_);
        for( const auto& kv : mod.pointSubsetsAccess() )
            if( kv.second.contains(from) || kv.second.contains(to) ) return false;
        for( const auto& kv : mod.faceSubsetsAccess() )
            for( label f : star(from) ) if( kv.second.contains(f) ) return false;

        std::map<label,Shell> region;
        std::map<label,face> proposed;
        labelHashSet ends;
        for( label v : {from,to} )
        {
            for( label f : star(v) )
            {
                if( removed_.found(f) ) continue;
                if( cuts_.count(f) || nei_[f] < 0 ) return false;
                const face& g = faces_[f];
                const label k = findIndex(g,v);
                for( label u : {g.prevLabel(k),g.nextLabel(k)} )
                {
                    if( v == from ) ends.insert(u);
                    else if( ends.found(u) ) return false;
                }
                if( v != from ) continue;
                if( g.size() > 32 ) return false;
                face changed(g);
                if( findIndex(g,to) >= 0 )
                {
                    if( g.size() < 4 || (g.prevLabel(k) != to && g.nextLabel(k) != to) )
                        return false;
                    for( label j=k+1; j<g.size(); ++j ) changed[j-1] = g[j];
                    changed.setSize(g.size()-1);
                }
                else changed[k] = to;
                if( (g.area(p_) & changed.area(p_)) <= VSMALL ) return false;
                proposed.emplace(f,std::move(changed));
                for( label c : {root(own_[f]),root(nei_[f])} )
                    if( !region.count(c) ) region.emplace(c,shell(c));
            }
        }
        if( !proposed.count(seed) || region.size() > 32 ) return false;
        Baseline old;
        std::map<label,Volume> previous;
        for( const auto& kv : region )
        {
            previous.emplace(kv.first,volume(kv.first));
            for( label f : kv.second )
                if( !old.count(f) ) old.emplace(f,measure(f));
        }

        for( auto& kv : proposed ) cuts_[kv.first].push_back(std::move(kv.second));
        bool valid = true;
        scalar delta = 0, total = 0;
        for( const auto& kv : region )
        {
            const scalar v = previous.at(kv.first).vol;
            if( !rebuild(kv.first,kv.second,v,false) ) { valid = false; break; }
            total += v;
            delta += volume(kv.first).vol - v;
        }
        if( valid && mag(delta) <= 1e-6*total && improves(old,seed,false) )
        {
            for( const auto& kv : region )
                if( !closed(kv.second,kv.first,{}) ) { valid = false; break; }
            if( valid )
            {
                ++contracted_;
                for( const auto& kv : proposed )
                {
                    for( label v : faces_[kv.first] ) fixedNow(v);
                    noteCells(kv.first,true);
                }
                return true;
            }
        }
        for( const auto& kv : proposed ) cuts_.erase(kv.first);
        for( const auto& kv : previous ) centres_[kv.first] = kv.second;
        return false;
    }

    void contractEdges()
    {
        for( label f : sites_ )
        {
            if( removed_.found(f) || cuts_.count(f) || nei_[f] < 0
             || faces_[f].size() > 16 || !measure(f).bad ) continue;
            const face& g = faces_[f];
            std::vector<std::pair<scalar,Edge>> choices;
            forAll(g,i)
            {
                const label a = g[i], b = g.nextLabel(i);
                choices.emplace_back(magSqr(p_[b]-p_[a]), orderedEdge(a,b));
            }
            std::sort(choices.begin(),choices.end());
            for( const auto& entry : choices )
            {
                const auto& e = entry.second;
                if( contract(f,e.first,e.second) || contract(f,e.second,e.first) ) break;
            }
        }
    }


    // A chord must not duplicate an existing edge, including one in a
    // third cell. Only index edges whose two ends occur at repair sites.
    void indexEdges(bool expanded=false)
    {
        std::vector<char> marked(mesh_.points().size(),0);
        for( label f : sites_ ) for( label v : faces_[f] ) marked[v] = 1;
        for( const auto& kv : support_ ) for( label v : kv.second ) marked[v]=1;
        if( expanded ) for( label f : sites_ )
            for( label c : {own_[f],nei_[f]} )
                if( c>=0 ) for( label side : cells_[c] )
                    for( label v : faces_[side] ) marked[v]=1;
        const int nt = threadBudget::requested();
        # ifdef USE_OMP
        # pragma omp parallel num_threads(nt) if(faces_.size()>100000)
        # endif
        {
            std::set<Edge> local;
            std::unordered_map<label, Shell> incident;
            # ifdef USE_OMP
            # pragma omp for schedule(static)
            # endif
            for( label f=0; f<faces_.size(); ++f )
            {
                const face& g = faces_[f];
                forAll(g,i)
                    if( marked[g[i]] )
                    {
                        incident[g[i]].push_back(f);
                        if( marked[g.nextLabel(i)] )
                            local.insert(orderedEdge(g[i],g.nextLabel(i)));
                    }
            }
            # ifdef USE_OMP
            # pragma omp critical(tessera_cavity_edges)
            # endif
            {
                edges_.insert(local.begin(), local.end());
                for( const auto& kv : incident )
                {
                    Shell& r = star_[kv.first];
                    r.insert(r.end(),kv.second.begin(),kv.second.end());
                }
            }
        }
    }

    // One compaction regardless of how many individual trials were made.
    // Preserve patch ordering and subset membership. polyMeshGen derives
    // the owner from the lower cell number, so flip any reversed interface.
    void publish()
    {
        polyMeshGenModifier mod(mesh_);
        auto& faces = mod.facesAccess();
        auto& cells = mod.cellsAccess();
        const label nc = cells.size(), nf = faces.size();
        labelList cellMap(nc), start(nf+1,1);
        forAllConstIter(labelHashSet, removed_,it) start[it.key()+1] = 0;
        for( const auto& kv : cuts_ ) start[kv.first+1] = kv.second.size();
        start[0] = 0;
        for( label f=0; f<nf; ++f ) start[f+1] += start[f];
        // Every join keeps the lower cell label. Scan the sparse, sorted
        // deletion list once instead of searching the tree for each cell.
        auto erased = parent_.begin();
        label next = 0;
        for( label c=0; c<nc; ++c )
        {
            if( erased != parent_.end() && erased->first == c )
            {
                cellMap[c] = cellMap[erased->second];
                ++erased;
            }
            else cellMap[c] = next++;
        }

        mesh_.updateCellSubsets(cellMap);
        for( auto& kv : mod.faceSubsetsAccess() )
        {
            // No face belonging to a subset can be removed.
            auto& subset = kv.second;
            std::vector<label> extras;
            for( const auto& item : cuts_ )
                if( subset.contains(item.first) )
                    for( label i=start[item.first]+1; i<start[item.first+1]; ++i )
                        extras.push_back(i);
            subset.updateSubset(start);
            for( label f : extras ) subset.addElement(f);
        }
        forAll(mod.boundariesAccess(),i)
        {
            auto& patch = mod.boundariesAccess()[i];
            const label first = patch.patchStart();
            patch.patchSize() = start[first + patch.patchSize()] - start[first];
            patch.patchStart() = start[first];
        }
        for( const auto& kv : shells_ )
        {
            cell& c = cells[kv.first];
            c.setSize(kv.second.size());
            std::copy(kv.second.begin(),kv.second.end(),c.begin());
        }
        const int nt = threadBudget::requested();
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nt) schedule(static) if(nc>100000)
        # endif
        for( label c=0; c<nc; ++c )
        {
            cell& s = cells[c];
            label n=0;
            bool unchanged=true;
            for( label f : s )
            {
                const label count=start[f+1]-start[f];
                n+=count;
                if( count!=1 ) unchanged=false;
            }
            if( unchanged )
            {
                for( label& f : s ) f = start[f];
                continue;
            }
            cell expanded(n);
            n = 0;
            for( label f : s ) for( label k=start[f]; k<start[f+1]; ++k ) expanded[n++] = k;
            s.transfer(expanded);
        }
        if( next != nc )
        {
            erased = parent_.begin();
            for( label c=erased->first; c<nc; ++c )
            {
                if( erased != parent_.end() && erased->first == c ) ++erased;
                else cells[cellMap[c]].transfer(cells[c]);
            }
            cells.setSize(next);
        }

        // Compact first, expand from the back second. The two sweeps avoid
        // allocating a second full mesh, even for mixed joins and splits.
        for( auto& kv : cuts_ )
            if( nei_[kv.first] >= 0 && cellMap[own_[kv.first]] > cellMap[nei_[kv.first]] )
                for( face& part : kv.second ) part.flip();
        label kept = 0;
        for( label f=0; f<nf; ++f )
        {
            if( start[f] == start[f+1] ) continue;
            if( nei_[f] >= 0 && cellMap[own_[f]] > cellMap[nei_[f]] ) faces[f].flip();
            if( kept != f ) faces[kept].transfer(faces[f]);
            ++kept;
        }
        mod.clearTopologyAddressing();
        faces.setSize(start[nf]);
        if( cuts_.empty() ) return;
        auto replacement = cuts_.rbegin();
        for( label f=nf; f-- > 0; )
        {
            if( start[f] == start[f+1] ) continue;
            --kept;
            if( replacement == cuts_.rend() || replacement->first != f )
            {
                if( start[f] != kept ) faces[start[f]].transfer(faces[kept]);
            }
            else
            {
                auto& parts = replacement->second;
                ++replacement;
                label dest = start[f];
                for( face& part : parts ) faces[dest++].transfer(part);
            }
        }
    }


    // A split of one curved cap can displace the centroid of a thin
    // layer by many times its thickness. Carry the same tessellation
    // through adjacent cells before evaluating any one of the changes.
    // Walk across the cavity even if ring sizes change or the sides
    // contain an incomplete row of layer panels.
    label railLayouts_=0,railTrials_=0,railWins_=0;
    void reportRails() const
    {
        if( railLayouts_ )
            Info<< "Staggered wall layouts " << railLayouts_ << " checked " << railTrials_
                << " accepted " << railWins_ << endl;
    }

    label bands_ = 0, panels_ = 0, boundaryTiles_ = 0, attempts_ = 0, balanced_ = 0;

    bool unpairedWall(label f) const
    {
        const label patch=mesh_.faceIsInPatch(f);
        if( patch<0 ) return false;
        const auto& type=mesh_.boundaries()[patch].patchType();
        return type=="wall" || type=="patch" || type=="symmetry" || type=="symmetryPlane";
    }

    bool tryPanels(label seed, const Shell& group, const Pieces& chord={})
    {
        ++attempts_;
        const bool split=!chord.empty();
        std::map<label,Volume> saved;
        Baseline old;
        for( label f : group )
        {
            if( cuts_.count(f) || removed_.found(f) || (nei_[f]<0 && !unpairedWall(f)) )
                return false;
            for( label c : {root(own_[f]),root(nei_[f])} )
            {
                if( c<0 || saved.count(c) ) continue;
                for( label h : cells_[c] ) if( cuts_.count(h) ) return false;
                saved.emplace(c,volume(c));
                for( label h : shell(c) ) if( !old.count(h) ) old.emplace(h,measure(h));
            }
        }
        auto& pts=polyMeshGenModifier(mesh_).pointsAccess();
        const label first=pts.size();
        bool good=true;
        bool projected=false;
        for( label f : group )
        {
            if( split ) { cuts_[f]=chord; continue; }
            const face& g=faces_[f];
            // Preserve the old perimeter. Place internal hubs at the
            // face centre and project wall hubs to their input patch.
            const label hub=pts.size();
            const vector area=g.area(p_);
            const point initial=g.centre(p_);
            point x=initial;
            if( nei_[f]<0 )
            {
                const label patch=mesh_.faceIsInPatch(f);
                const auto& type=mesh_.boundaries()[patch].patchType();
                const scalar tolerance=type=="wall" || type=="patch" ? 0.025 : 1e-8;
                scalar d=GREAT;
                if( nearest_->find(regions_[patch],initial,x,d)<0
                 || d>sqr(tolerance)*mag(area) ) { good=false; break; }
                projected |= x!=initial;
            }
            pts.append(x);
            forAll(g,i)
            {
                face t(3);
                t[0]=g[i]; t[1]=g.nextLabel(i); t[2]=hub;
                if( (t.area(p_)&area)<=1e-10*magSqr(area) ) { good=false; break; }
                cuts_[f].push_back(std::move(t));
            }
            if( !good ) break;
        }
        if( good ) for( const auto& kv : saved )
        {
            if( !rebuild(kv.first,shell(kv.first),kv.second.vol,!split && !projected)
             || mag(volume(kv.first).vol-kv.second.vol)>0.05*kv.second.vol )
            { good=false; break; }
        }
        if( good ) good=improves(old,seed,false);
        if( good ) for( label f : group )
        {
            const auto& was=old.at(f);
            const point o=volume(root(own_[f])).centre;
            const point n=nei_[f]<0 ? o : volume(root(nei_[f])).centre;
            for( const face& part : cuts_.at(f) )
            {
                Quality q;
                localRepair::checkPiece(part,p_,o,n,nei_[f]>=0,q);
                if( q.bad || q.invalid || q.weight<0.05 || q.skew>target_ || q.angle>angleLimit_
                 || (nei_[f]<0 && !(q.distance>=0.2*was.distance && q.distance<=1.8*was.distance)) )
                { good=false; break; }
            }
            if( !good ) break;
        }
        if( good ) for( const auto& kv : saved )
        {
            if( !closed(shell(kv.first),kv.first,{}) ) { good=false; break; }
        }
        if( good )
        {
            ++bands_;
            panels_+=group.size();
            for( label f : group ) if( nei_[f]<0 ) ++boundaryTiles_;
            return true;
        }
        for( label f : group ) cuts_.erase(f);
        pts.setSize(first);
        for( const auto& kv : saved ) centres_[kv.first]=kv.second;
        return false;
    }


    // On a thin warped interface, triangulation can conserve volume
    // yet shift the centroids sideways by more than the layer depth.
    // Move the new interior hub in the tangent plane until the two
    // recomputed centres recover their relative lateral position.
    bool tunePanel(label f)
    {
        const label a=own_[f], b=nei_[f];
        const face& g=faces_[f];
        if( b<0 || g.size()<4 || g.size()>20 || cuts_.count(f) ) return false;
        const Shell x=shell(a),y=shell(b);
        for( const auto* sides : {&x,&y} )
            for( label h : *sides ) if( cuts_.count(h) ) return false;
        const Volume va=volume(a),vb=volume(b);
        const scalar scale=Foam::sqrt(mag(g.area(p_)));
        if( !(scale>Foam::sqrt(VSMALL)) ) return false;
        const scalar depth=Foam::min(va.vol,vb.vol)/sqr(scale);
        if( !(depth>VSMALL) ) return false;
        const vector normal=g.normal(p_);
        const point centre=g.centre(p_);
        const vector u=normalised(normal^(p_[g[0]]-centre)), v=normal^u;
        const vector original=vb.centre-va.centre;
        const Baseline old=baseline(x,y);
        auto& pts=polyMeshGenModifier(mesh_).pointsAccess();
        const label id=pts.size();
        pts.append(centre);
        forAll(g,i)
        {
            face part(3);
            part[0]=g[i]; part[1]=g.nextLabel(i); part[2]=id;
            cuts_[f].push_back(std::move(part));
        }
        auto residual=[&](const point& z, vector& shift)
        {
            pts[id]=z;
            if( !rebuild(a,x,va.vol,false) || !rebuild(b,y,vb.vol,false) ) return false;
            const vector d=volume(b).centre-volume(a).centre-original;
            shift=vector(u&d,v&d,0)/scale;
            return true;
        };
        for( scalar offset : {0.0,0.2,-0.2,0.39,-0.39} )
        {
            point z=centre+offset*depth*normal;
            for( label k=0; k<7; ++k )
            {
                vector r,du,dv;
                if( !residual(z,r) ) break;
                if( measure(f).weight>=0.05 && improves(old,f,false) )
                {
                    bool good=true;
                    for( const auto& part : cuts_.at(f) )
                        if( (part.area(p_)&normal)<=1e-8*sqr(scale) ) good=false;
                    if( good && closed(x,a,{}) && closed(y,b,{}) )
                    {
                        ++panels_;
                        ++bands_;
                        ++balanced_;
                        return true;
                    }
                }
                if( mag(r)<1e-6 ) break;
                const scalar eps=1e-4;
                if( !residual(z+u*eps*scale,du) || !residual(z+v*eps*scale,dv) ) break;
                du=(du-r)/eps;
                dv=(dv-r)/eps;
                const scalar det=du.x()*dv.y()-du.y()*dv.x();
                if( mag(det)<1e-14 ) break;
                const vector delta=
                    ((r.y()*dv.x()-r.x()*dv.y())*u+(r.x()*du.y()-r.y()*du.x())*v)/det;
                z+=scale*delta/Foam::max(scalar(1),mag(delta)/0.3);
                if( !(mag(z-centre)<scale) ) break;
            }
        }
        pts.setSize(id);
        centres_[a]=va;
        centres_[b]=vb;
        cuts_.erase(f);
        return false;
    }



    bool span(label seed)
    {
        const face& base=faces_[seed];
        if( base.size()<4 || base.size()>32 || cuts_.count(seed) ) return false;
        const vector direction=base.normal(p_);
        const scalar area=mag(base.area(p_));
        Shell group{seed};
        for( size_t i=0; i<group.size(); ++i )
        {
            for( label c : {root(own_[group[i]]),root(nei_[group[i]])} )
            {
                if( c<0 ) continue;
                for( label h : shell(c) )
                {
                    if( group.size()>=24 || cuts_.count(h)
                     || std::find(group.begin(),group.end(),h)!=group.end() ) continue;
                    const face& g=faces_[h];
                    if( g.size()<4 || g.size()>32 || mag(g.normal(p_)&direction)<0.90
                     || mag(g.area(p_))<0.4*area || mag(g.area(p_))>2.5*area ) continue;
                    bool connected=false;
                    for( label v : g ) if( faces_[group[i]].which(v)>=0 ) connected=true;
                    if( !connected ) group.push_back(h);
                }
            }
        }
        // Prefer a smaller change. A severely twisted cap can require
        // the whole run, including sound neighbours on both sides.
        for( size_t n=1; n<=group.size() && n<=4; ++n )
            if( tryPanels(seed,Shell(group.begin(),group.begin()+n)) ) return true;
        return group.size()>4 && tryPanels(seed,group);
    }

    // Try a chord on an unpaired wall. Keep the patch perimeter and
    // check both old and new triangulations against the same local slab.
    // A candidate may not duplicate an existing edge or reverse the
    // projected winding. Sample the chord on its own input region.
    bool wallChord(label f)
    {
        const face& g=faces_[f];
        const label n=g.size();
        if( nei_[f]>=0 || n<4 || n>32 || !unpairedWall(f) ) return false;
        const label patch=mesh_.faceIsInPatch(f);
        if( regions_[patch].empty() ) return false;
        const vector normal=g.normal(p_);
        const point centre=g.centre(p_);
        const scalar area=mag(g.area(p_));
        if( !(area>VSMALL) ) return false;
        scalar bow=0;
        for( label v : g ) bow=Foam::max(bow,mag((p_[v]-centre)&normal));
        const scalar scale=Foam::sqrt(area);
        const auto& type=mesh_.boundaries()[patch].patchType();
        if( bow>0.05*scale || (type!="wall" && type!="patch" && bow>1e-8*scale) )
            return false;
        auto fits=[&](const point& x)
        {
            point near=x;
            scalar d=GREAT;
            return nearest_->find(regions_[patch],x,near,d)>=0 && d<=0.0025*area;
        };
        for( label length=2; length<=n/2; ++length )
        for( label i=0; i<(2*length==n ? n/2 : n); ++i )
        {
            const label j=(i+length)%n;
            const Edge edge=orderedEdge(g[i],g[j]);
            if( edges_.count(edge) ) continue;
            Pieces pair{face(length+1),face(n-length+1)};
            forAll(pair[0],k) pair[0][k]=g[(i+k)%n];
            forAll(pair[1],k) pair[1][k]=g[(j+k)%n];
            bool valid=true;
            for( const face& part : pair )
            {
                const point x=part.centre(p_);
                forAll(part,k)
                {
                    const vector a=p_[part[k]]-x,b=p_[part.nextLabel(k)]-x;
                    if( ((a^b)&normal)<=1e-10*area ) { valid=false; break; }
                }
                if( !valid || !fits(x) ) { valid=false; break; }
            }
            if( !valid ) continue;
            for( scalar t : {0.25,0.5,0.75} )
                if( !fits(t*p_[g[i]]+(1-t)*p_[g[j]]) ) { valid=false; break; }
            if( valid && tryPanels(f,{f},pair) )
            {
                edges_.insert(edge);
                return true;
            }
        }
        // A single chord can leave incompatible bases on both sides.
        // Check the owner with all three panels present in one transaction.
        return localRepair::staggeredPanels(g,p_,[&](const Pieces& parts,label a,label b,label mid)
        {
            ++railLayouts_;
            const Edge left=orderedEdge(a,mid),right=orderedEdge(b,mid);
            if( edges_.count(left) || edges_.count(right) ) return false;
            scalar sum=0;
            for( const face& part:parts )
            {
                const point x=part.centre(p_);
                const vector av=part.area(p_);
                const scalar size=mag(av);
                if( size<1e-6*area || (av&normal)<0.9*size || !fits(x) ) return false;
                sum+=size;
                forAll(part,k)
                    if( (((p_[part[k]]-x)^(p_[part.nextLabel(k)]-x))&normal)<=1e-10*area )
                        return false;
            }
            if( mag(sum-area)>0.02*area ) return false;
            for( label v:{a,b} ) for( scalar t:{0.25,0.5,0.75} )
                if( !fits(t*p_[v]+(1-t)*p_[mid]) ) return false;
            ++railTrials_;
            if( !tryPanels(f,{f},parts) ) return false;
            edges_.insert(left);
            edges_.insert(right);
            ++railWins_;
            return true;
        });
    }

    // Retrace a wall as several polygons. The existing single-chord and
    // fan searches exclude a bent chord outside the polygon's star kernel.
    // Here the ends stay fixed and a bend is projected to the named input.
    // Re-evaluate the true owner for each complete tiling before deciding.
    bool constrainedWall(label f)
    {
        if( nei_[f]>=0 || !nearest_ || cuts_.count(f) ) return false;
        const label patch=mesh_.faceIsInPatch(f);
        if( patch<0 || regions_[patch].empty() ) return false;
        const auto& type=mesh_.boundaries()[patch].patchType();
        if( type!="wall" && type!="patch" ) return false;
        const face& g=faces_[f];
        const label n=g.size();
        const vector normal=g.normal(p_);
        const scalar area=mag(g.area(p_));
        if( n<4 || n>24 || !(area>VSMALL) ) return false;
        auto& pts=polyMeshGenModifier(mesh_).pointsAccess();
        const scalar h=measure(f).distance;
        if( !(h>VSMALL) ) return false;
        for( label side : cells_[own_[f]] ) if( cuts_.count(side) ) return false;
        const label hub=pts.size();
        auto near=[&](const point& x, scalar bound)
        {
            point q=x;
            scalar d=GREAT;
            return nearest_->find(regions_[patch],x,q,d)>=0 && d<=bound;
        };
        auto check=[&](const Pieces& parts)
        {
            scalar sum=0;
            std::set<Edge> newEdges;
            for( const face& part : parts )
            {
                const vector a=part.area(p_);
                const scalar size=mag(a);
                sum+=size;
                if( (a&normal)<0.9*size || size<1e-6*area ) return false;
                const point fc=part.centre(p_);
                const scalar bound=0.0025*size;
                if( !near(fc,bound) ) return false;
                forAll(part,i)
                {
                    const label v=part[i],w=part.nextLabel(i);
                    const point& x=pts[v];
                    const point& y=pts[w];
                    if( (((x-fc)^(y-fc))&normal)<=1e-10*area ) return false;
                    if( v!=hub && g.nextLabel(g.which(v))==w ) continue;
                    const Edge e=orderedEdge(v,w);
                    if( edges_.count(e) ) return false;
                    newEdges.insert(e);
                    for( scalar t : {0.25,0.5,0.75} )
                        if( !near((1-t)*x+t*y,bound) ) return false;
                }
            }
            if( mag(sum-area)>0.02*area || !tryPanels(f,{f},parts) ) return false;
            edges_.insert(newEdges.begin(),newEdges.end());
            return true;
        };
        auto arc=[&](label i,label len,bool bent)
        {
            face part(len+1+label(bent));
            for( label k=0; k<=len; ++k ) part[k]=g[(i+k)%n];
            if( bent ) part[len+1]=hub;
            return part;
        };
        // A middle panel can join two ears while preserving short edges
        // which make a full triangulation too skew. Try the smaller
        // ears first. The two cuts never cross in perimeter order.
        label tested=0;
        for( label a=2; a<=4 && a+2<=n; ++a )
        for( label b=2; b<=4 && a+b<=n; ++b )
        for( label i=0; i<n && tested<128; ++i )
        for( label j=i+a; j+b<=i+n && tested<128; ++j )
        {
            if( j==i+a && j+b==i+n ) continue;
            face middle(n-a-b+2);
            label k=0;
            for( label t=i+a; t<=j; ++t ) middle[k++]=g[t%n];
            for( label t=j+b; t<=i+n; ++t ) middle[k++]=g[t%n];
            ++tested;
            if( check({arc(i,a,false),arc(j,b,false),middle}) ) return true;
        }
        for( label len=2; len<=n/2; ++len )
        for( label i=0; i<(2*len==n ? n/2 : n); ++i )
        {
            const label j=(i+len)%n;
            const point x=pts[g[i]], y=pts[g[j]];
            for( scalar t : {0.5,0.25,0.75} )
            {
                const point start=(1-t)*x+t*y;
                point q=start;
                scalar d=GREAT;
                if( nearest_->find(regions_[patch],start,q,d)<0 || !(d<0.0025*area) ) continue;
                bool coincides=false;
                for( label v : g ) if( magSqr(q-pts[v])<1e-10*area ) coincides=true;
                if( coincides ) continue;
                pts.append(q);
                if( check({arc(i,len,true),arc(j,n-len,true)}) ) return true;
                pts.setSize(hub);
            }
        }
        return false;
    }

    // A fan centre disappears when all of its triangles are interior
    // to a cavity. Only prune it when the complete star is accounted
    // for and it belongs to no named point set.
    // All candidate pieces have the parent's winding and a visible
    // centre. For an internal split the perimeter can move during the
    // solve, so check again against its actual final plane.
    bool positivePanel(const face& g,const vector& normal,scalar parentArea,scalar minCos) const
    {
        const vector a=g.area(p_);
        if( !(mag(a)>1e-6*parentArea && (a&normal)>minCos*mag(a)) ) return false;
        const point fc=g.centre(p_);
        forAll(g,i)
        {
            const vector u=p_[g[i]]-fc, v=p_[g.nextLabel(i)]-fc;
            if( !(((u^v)&normal)>1e-10*parentArea) ) return false;
        }
        return true;
    }

    struct Partition
    {
        Pieces children;
        std::set<Edge> chords;
        std::vector<point> added;
        scalar cost;
    };

    // Rank by the disturbance to the two signed volumes before fitting.
    // A layout can start outside the acceptance band. Its incident cells
    // have to recover together, using the new faces in every derivative.
    std::vector<Partition> partitions
    (
        label f,bool straightOnly,cartesianMeshGenerator::topologyStats& stats
    )
    {
        std::vector<Partition> out;
        const bool wall=nei_[f]<0;
        const face& g=faces_[f];
        const label n=g.size();
        if( n<4 || n>12 || cuts_.count(f) ) return out;
        label patch=-1;
        if( wall )
        {
            if( !nearest_ || !unpairedWall(f) ) return out;
            patch=mesh_.faceIsInPatch(f);
            const auto& type=mesh_.boundaries()[patch].patchType();
            if( (type!="wall" && type!="patch") || regions_[patch].empty() ) return out;
        }
        const scalar area=mag(g.area(p_));
        if( !(area>VSMALL) ) return out;
        const vector normal=g.normal(p_);
        const point fc=g.centre(p_);
        auto& pts=polyMeshGenModifier(mesh_).pointsAccess();
        const label hub=endOfPoints();
        scalar surfaceLimit=GREAT;
        auto near=[&](const point& x,scalar bound)
        {
            point q=x;
            scalar d=GREAT;
            return nearest_->find(regions_[patch],x,q,d)>=0 && d<=Foam::min(bound,surfaceLimit);
        };
        const scalar height=wall ? measure(f).distance : 0;
        auto inspect=[&](Pieces parts)
        {
            // With a fixed wall perimeter and a fixed projected pivot,
            // discard partitions whose children cannot share even a
            // hypothetical centre inside the admissible height bands.
            localRepair::centreWindow window(volume(own_[f]).centre,Foam::sqrt(area));
            std::set<Edge> chords;
            scalar sum=0;
            for( const face& child : parts )
            {
                if( !positivePanel(child,normal,area,wall ? 0.9 : 0.5) ) return;
                const scalar a=mag(child.area(p_));
                sum+=a;
                if( wall )
                {
                    const point centre=child.centre(p_);
                    if( !near(centre,0.0025*a) || !window.childHeight(centre,child.normal(p_),height) )
                        return;
                    forAll(child,k)
                        if( !window.triangle(pts[child[k]],pts[child.nextLabel(k)],centre,1) )
                            return;
                }
                forAll(child,k)
                {
                    const label v=child[k],w=child.nextLabel(k);
                    if( v<hub && g.nextLabel(g.which(v))==w ) continue;
                    const Edge e=orderedEdge(v,w);
                    if( isEdge(e) ) return;
                    chords.insert(e);
                    if( wall ) for( scalar t : {0.25,0.5,0.75} )
                        if( !near((1-t)*pts[v]+t*pts[w],0.0025*a) ) return;
                }
            }
            vector shift;
            // A movable divider can start outside the final bounds.
            // Recheck every piece after fitting, before releasing it.
            if( mag(sum-area)>(wall ? 0.02 : 0.25)*area || (wall && !window.target(shift)) ) return;
            scalar cost=0;
            bool valid=true;
            cuts_.emplace(f,parts);
            for( label c : {own_[f],nei_[f]} ) if( c>=0 )
            {
                const Volume prior=volume(c);
                Volume now;
                if( !panelVolume(c,shell(c),now) || !(prior.vol>VSMALL) )
                { valid=false; break; }
                cost+=mag(now.vol/prior.vol-1)+mag(now.centre-prior.centre)/Foam::sqrt(area);
            }
            cuts_.erase(f);
            if( !valid || !std::isfinite(cost) ) return;
            std::vector<point> added;
            for( label v=hub; v<endOfPoints(); ++v ) added.push_back(pts[v]);
            out.push_back({std::move(parts),std::move(chords),std::move(added),cost});
        };
        auto arc=[&](label start,label length,bool bent)
        {
            face part(length+1+label(bent));
            for( label k=0; k<=length; ++k ) part[k]=g[(start+k)%n];
            if( bent ) part[length+1]=hub;
            return part;
        };
        auto pivot=[&](point start)
        {
            point q=start;
            if( wall )
            {
                scalar d=GREAT;
                if( nearest_->find(regions_[patch],start,q,d)<0 || !(d<0.0025*area) ) return false;
            }
            for( label c : {own_[f],nei_[f]} ) if( c>=0 )
                for( label h : cells_[c] )
                    for( label v : faces_[h] )
                        if( magSqr(q-pts[v])<1e-10*area ) return false;
            for( label v=hub; v<endOfPoints(); ++v )
                if( magSqr(q-pts[v])<1e-10*area ) return false;
            addPoint(q);
            return true;
        };
        for( label length=2; length<=n/2; ++length )
        for( label i=0; i<(2*length==n ? n/2 : n); ++i )
        {
            const label j=(i+length)%n;
            inspect({arc(i,length,false),arc(j,n-length,false)});
            if( !wall || straightOnly || n>8 ) continue;
            for( scalar t : {0.25,0.5,0.75} )
                if( pivot((1-t)*pts[g[i]]+t*pts[g[j]]) )
                {
                    inspect({arc(i,length,true),arc(j,n-length,true)});
                    dropPoints(hub);
                }
        }
        if( !straightOnly && pivot(fc) )
        {
            Pieces fan;
            forAll(g,i) fan.push_back(arc(i,1,true));
            inspect(std::move(fan));
            dropPoints(hub);
        }
        // Sample the input, not a fitted plane through the old panel.
        // A curved footprint may require a ring of independently
        // projected points. Match the original perimeter exactly so
        // adjoining wall panels and sharp patch borders stay conformal.
        if( wall && !straightOnly && n<=8 && height>VSMALL )
        {
            scalar bow=0;
            auto sample=[&](const point& x)
            {
                scalar d=GREAT;
                point q=x;
                if( nearest_->find(regions_[patch],x,q,d)<0 ) return false;
                bow=Foam::max(bow,Foam::sqrt(d));
                return true;
            };
            bool mapped=sample(fc);
            for( label v : g ) mapped &= sample(0.5*(fc+pts[v]));
            if( mapped && bow>0.25*height )
            {
                if( footprint_.counted.insert(f).second ) ++stats.surfaceSites;
                // A replacement must improve the sampled deviation
                // and keep its new edges within one half of the old
                // centre-to-wall distance from the named input.
                surfaceLimit=sqr(Foam::min(0.5*height,0.9*bow));
                for( scalar fraction : {0.45,0.7} )
                {
                    bool ok=true;
                    for( label v : g )
                        if( !pivot((1-fraction)*fc+fraction*pts[v]) )
                        { ok=false; break; }
                    if( ok )
                    {
                        Pieces belt;
                        face centre(n);
                        forAll(g,i)
                        {
                            const label j=g.fcIndex(i);
                            face panel(4);
                            panel[0]=g[i]; panel[1]=g[j];
                            panel[2]=hub+j; panel[3]=hub+i;
                            belt.push_back(std::move(panel));
                            centre[i]=hub+i;
                        }
                        Pieces capped=belt;
                        capped.push_back(std::move(centre));
                        inspect(std::move(capped));
                        if( pivot(fc) )
                        {
                            forAll(g,i)
                            {
                                face panel(3);
                                panel[0]=hub+i; panel[1]=hub+g.fcIndex(i); panel[2]=hub+n;
                                belt.push_back(std::move(panel));
                            }
                            inspect(std::move(belt));
                        }
                    }
                    dropPoints(hub);
                }
            }
        }
        std::stable_sort(out.begin(),out.end(),
            [](const Partition& a,const Partition& b){return a.cost<b.cost;});
        return out;
    }

    // Split a wall or common interface and move the adjacent interior
    // rows in one trial. Also try a second, disjoint interface on the
    // volume side of a wall. No split has to pass on its own first.
    void jointRepair(label seed,cartesianMeshGenerator::topologyStats& stats)
    {
        const bool wall=nei_[seed]<0;
        const bool small=allSites()<=128;
        if( stats.jointTrials>=share(12000) ) return;
        for( label c : {own_[seed],nei_[seed]} ) if( c>=0 )
            for( label h : cells_[c] ) if( cuts_.count(h) ) return;
        auto choices=partitions(seed,false,stats);
        if( choices.empty() ) return;
        const label first=endOfPoints();
        auto attempt=[&](const Partition& a,label other,const Partition* b)
        {
            if( stats.jointTrials>=share(12000) ) return false;
            ++stats.jointTrials;
            Layout layout{{seed,a.children}};
            if( b ) layout.emplace(other,b->children);
            for( const point& x : a.added ) addPoint(x);
            if( a.added.size()>1 ) ++stats.surfaceTrials;
            if( !fit(seed,true,false,true,true,&layout) )
            {
                dropPoints(first);
                return false;
            }
            edges_.insert(a.chords.begin(),a.chords.end());
            if( b ) edges_.insert(b->chords.begin(),b->chords.end());
            if( a.added.size()>1 ) ++stats.surfaceRepairs;
            ++stats.jointRepairs;
            stats.jointWalls+=wall;
            stats.jointInterfaces+=label(!wall)+label(b!=nullptr);
            stats.jointPoints+=movedInterior_;
            if( movedInterior_ )
            {
                ++stats.jointMovedRepairs;
                stats.jointMovedWalls+=wall;
            }
            return true;
        };
        const size_t count=Foam::min(choices.size(),size_t(small ? 8 : 3));
        for( size_t i=0; i<count; ++i )
            if( attempt(choices[i],-1,nullptr) ) return;
        if( !wall ) return;

        const face& g=faces_[seed];
        const vector n=g.normal(p_);
        scalar best=0;
        label other=-1;
        for( label h : cells_[own_[seed]] )
        {
            const face& cap=faces_[h];
            if( nei_[h]<0 || cap.size()<4 || cap.size()>12 ) continue;
            bool disjoint=true;
            for( label v : cap ) if( g.which(v)>=0 ) disjoint=false;
            if( !disjoint || mag(n&cap.normal(p_))<0.8 ) continue;
            const scalar score=mag(cap.area(p_)&n);
            if( score>best ) { other=h; best=score; }
        }
        if( other<0 || best<0.3*mag(g.area(p_)) ) return;
        const auto opposite=partitions(other,true,stats);
        for( size_t i=0; i<count && i<(small ? 4u : 2u); ++i )
            for( size_t j=0; j<opposite.size() && j<(small ? 3u : 1u); ++j )
                if( attempt(choices[i],other,&opposite[j]) ) return;
    }

    // Replace a damaged wall footprint directly from the mapped input.
    // All edits to perimeter edges are staged on their complete incident
    // stars. No original vertex is relocated or assigned to a new patch.
    struct FootprintStats
    {
        label sites=0, noSourceCut=0, layouts=0, border=0, shape=0;
        label distance=0, clearance=0, tries=0, edges=0, hubs=0;
        std::set<label> counted;
    } footprint_;

    bool sourceWall(label seed,cartesianMeshGenerator::topologyStats& stats)
    {
        if( !source_ || !nearest_ || nei_[seed]>=0 || !unpairedWall(seed)
         || stats.jointTrials>=12000 || footprint_.tries>=2000 || footprint_.sites>=3000 )
            return false;
        const label patch=mesh_.faceIsInPatch(seed);
        const auto& type=mesh_.boundaries()[patch].patchType();
        if( (type!="wall" && type!="patch") || regions_[patch].empty() ) return false;
        const face& g=faces_[seed];
        const label n=g.size();
        if( n<3 || n>12 || std::set<label>(g.begin(),g.end()).size()!=size_t(n) ) return false;
        for( label f : cells_[own_[seed]] ) if( cuts_.count(f) ) return false;
        const Quality before=measure(seed);
        if( before.invalid || !before.bad || !(before.distance>VSMALL) ) return false;
        auto& fs=footprint_;
        ++fs.sites;
        if( fs.counted.insert(seed).second ) ++stats.surfaceSites;
        const localRepair::sourceWallFootprint cut
        (
            *source_,regions_[patch],g,p_,before.distance
        );
        if( cut.chords.empty() && cut.hubs.empty() )
        { ++fs.noSourceCut;return false; }

        polyMeshGenModifier mod(mesh_);
        auto& pts=mod.pointsAccess();
        const label first=pts.size();
        const label start=fs.tries;
        auto finished=[&]()
        {
            return fs.tries-start>=(sites_.size()<=128 ? 6 : 3)
                || fs.tries>=2000 || stats.jointTrials>=12000;
        };
        auto sample=[&](const point& x)
        {
            point q=x;
            scalar d=GREAT;
            return nearest_->find(regions_[patch],x,q,d)>=0 ? d : GREAT;
        };
        // Cache the original sampled deviations for alternative layouts.
        // Use error relative to the named source as well as absolute
        // limits scaled by child area and by the first-cell height.
        std::map<label,scalar> bounds;
        auto allowed=[&](label f)
        {
            const auto it=bounds.find(f);
            if( it!=bounds.end() ) return it->second;
            const face& parent=faces_[f];
            const point fc=parent.centre(p_);
            scalar old=sample(fc);
            forAll(parent,i)
            {
                const point& x=pts[parent[i]];
                old=Foam::max(old,sample(0.5*(x+fc)));
                old=Foam::max(old,sample(0.5*(x+pts[parent.nextLabel(i)])));
            }
            const scalar d=measure(f).distance;
            if( !(old<GREAT && d>VSMALL) ) return scalar(-1);
            const scalar floor=1e-16*mag(parent.area(p_));
            return bounds.emplace
            (
                f,Foam::min(sqr(0.5*d),Foam::max(floor,(f==seed ? 0.81 : 1.0)*old))
            ).first->second;
        };
        auto attempt=[&](const Layout& layout,bool edge)
        {
            ++fs.layouts;
            for( const auto& item : layout )
            {
                const label f=item.first;
                const bool wall=nei_[f]<0;
                const face& parent=faces_[f];
                const vector normal=parent.normal(p_);
                const scalar area=mag(parent.area(p_));
                if( cuts_.count(f) || (wall && mesh_.faceIsInPatch(f)!=patch) )
                { ++fs.border;return false; }
                for( const auto& kv : mod.faceSubsetsAccess() )
                    if( kv.second.contains(f) ) { ++fs.border;return false; }
                scalar sum=0;
                for( const face& child : item.second )
                {
                    if( !positivePanel(child,normal,area,wall ? 0.9 : 0.8) )
                    { ++fs.shape;return false; }
                    const scalar a=mag(child.area(p_));
                    sum+=a;
                    if( !wall ) continue;
                    const scalar bound=Foam::min(0.0025*a,allowed(f));
                    if( !(sample(child.centre(p_))<=bound) )
                    { ++fs.distance;return false; }
                    forAll(child,i)
                    {
                        const label u=child[i],v=child.nextLabel(i);
                        if( u<first && v<first ) continue;
                        for( scalar t : {0.25,0.5,0.75} )
                            if( !(sample((1-t)*pts[u]+t*pts[v])<=bound) )
                            { ++fs.distance;return false; }
                    }
                }
                if( !(mag(sum-area)<=(wall ? 0.02 : 0.125)*area) )
                { ++fs.shape;return false; }
            }

            // A real source facet may still lie beyond the fluid cell.
            // Test a common centre for every wall child before spending
            // time on the coupled volume fit. The fit tests real centres.
            const scalar depth=before.distance;
            localRepair::centreWindow window(volume(own_[seed]).centre,Foam::sqrt(mag(g.area(p_))));
            for( const face& child : layout.at(seed) )
            {
                const point fc=child.centre(p_);
                if( !window.childHeight(fc,child.normal(p_),depth) )
                { ++fs.clearance;return false; }
                forAll(child,i)
                    if( !window.triangle(pts[child[i]],pts[child.nextLabel(i)],fc,1) )
                    { ++fs.clearance;return false; }
            }
            vector shift;
            if( !window.target(shift) ) { ++fs.clearance;return false; }
            ++fs.tries;
            ++stats.surfaceTrials;
            ++stats.jointTrials;
            if( !fit(seed,true,false,true,true,&layout,nullptr,true) ) return false;
            ++stats.surfaceRepairs;
            ++stats.jointRepairs;
            ++stats.jointWalls;
            for( const auto& kv : layout ) if( nei_[kv.first]>=0 ) ++stats.jointInterfaces;
            stats.jointPoints+=movedInterior_;
            if( movedInterior_ )
            {
                ++stats.jointMovedRepairs;
                ++stats.jointMovedWalls;
            }
            if( edge ) ++fs.edges;
            else ++fs.hubs;
            return true;
        };

        // A crease from the source crosses two old boundary edges.
        // Insert both endpoints in all incident faces, including the
        // internal side panels. Require two oppositely wound boundary
        // uses on the same smooth patch. Never cut a seam or a feature.
        const vector normal=g.normal(p_);
        label choices=0;
        for( const auto& chord : cut.chords )
        {
            if( finished() || ++choices>8 ) break;
            std::map<label,std::map<Edge,label>> insert;
            auto gather=[&](const localRepair::sourceWallFootprint::Crossing& hit,label id)
            {
                const label v=g[hit.edgeIndex],w=g.nextLabel(hit.edgeIndex);
                label boundary=0;
                for( label f : star_.at(v) )
                {
                    if( f==seed ) continue;
                    const face& adj=faces_[f];
                    const label i=adj.which(v);
                    if( i<0 || (adj.nextLabel(i)!=w && adj.prevLabel(i)!=w) ) continue;
                    if( cuts_.count(f) || adj.size()>24 || adj.size()<3 ||
                        std::set<label>(adj.begin(),adj.end()).size()!=size_t(adj.size()) )
                        return false;
                    if( nei_[f]<0 )
                    {
                        if( mesh_.faceIsInPatch(f)!=patch || adj.prevLabel(i)!=w
                         || (normal&adj.normal(p_))<0.90 ) return false;
                        ++boundary;
                    }
                    insert[f][orderedEdge(v,w)]=id;
                }
                return boundary==1;
            };
            if( !gather(chord.a,first) || !gather(chord.b,first+1) || insert.size()>12 )
            { ++fs.border;continue; }

            Layout layout;
            for( const auto& kv : insert )
            {
                const face& adj=faces_[kv.first];
                face enlarged(adj.size()+kv.second.size());
                label k=0;
                forAll(adj,i)
                {
                    enlarged[k++]=adj[i];
                    const auto it=kv.second.find(orderedEdge(adj[i],adj.nextLabel(i)));
                    if( it!=kv.second.end() ) enlarged[k++]=it->second;
                }
                layout[kv.first].push_back(std::move(enlarged));
            }
            auto arc=[&](label i,label j,label a,label b)
            {
                const label len=(j-i+n)%n;
                face part(len+2);
                part[0]=a;
                for( label k=1; k<=len; ++k ) part[k]=g[(i+k)%n];
                part[len+1]=b;
                return part;
            };
            const label i=chord.a.edgeIndex,j=chord.b.edgeIndex;
            layout[seed]={arc(i,j,first,first+1),arc(j,i,first+1,first)};
            pts.append(chord.a.position);
            pts.append(chord.b.position);
            if( attempt(layout,true) ) return true;
            pts.setSize(first);
        }

        // A hub from a clipped facet can divide the wall into two
        // polygons or a fan, keeping the old perimeter intact.
        choices=0;
        for( const auto& hub : cut.hubs )
        {
            if( finished() || ++choices>4 ) break;
            pts.append(hub.position);
            auto arc=[&](label i,label len)
            {
                face child(len+2);
                for( label k=0; k<=len; ++k ) child[k]=g[(i+k)%n];
                child[len+1]=first;
                return child;
            };
            Pieces fan;
            forAll(g,i) fan.push_back(arc(i,1));
            if( attempt({{seed,fan}},false) ) return true;
            for( label len=n/2; len>=2 && !finished(); --len )
                for( label i=0; i<(2*len==n ? n/2 : n) && !finished(); ++i )
                    if( attempt({{seed,{arc(i,len),arc((i+len)%n,n-len)}}},false) )
                        return true;
            pts.setSize(first);
        }
        return false;
    }

    bool hiddenHub(label v, const Shell& common) const
    {
        const auto& stars=stars_ ? *stars_ : star_;
        const auto at=stars.find(v);
        if( !irregular_ || at==stars.end() ) return false;
        for( label f : at->second )
            if( nei_[f]<0 || (!removed_.found(f) &&
                std::find(common.begin(),common.end(),f)==common.end()) ) return false;
        polyMeshGenModifier mod(mesh_);
        for( const auto& kv : mod.pointSubsetsAccess() )
            if( kv.second.contains(v) ) return false;
        return true;
    }


    // Apply only changes with a complete set of incident faces. Empty
    // replacements retire an entire panel. The transaction preserves
    // the original coordinates and the region on either side of a face.
    using Edit=std::map<label,face>;
    label welded_=0, flattened_=0;
    std::set<label> touched_;
    std::map<label,label> lost_;
    bool checkEdit(const Edit& edit, label seed, const std::set<label>& links,
        bool folded=false)
    {
        if( edit.empty() || edit.size()>128 || !edit.count(seed) ) return false;
        polyMeshGenModifier mod(mesh_);
        std::map<label,Volume> original;
        Baseline old;
        std::map<label,Shell> outer;
        std::map<label,label> dropped;
        for( const auto& kv : edit )
        {
            const label f=kv.first;
            if( removed_.found(f) || cuts_.count(f) ) return false;
            for( const auto& subset : mod.faceSubsetsAccess() )
                if( subset.second.contains(f) ) return false;
            if( nei_[f]<0 )
            {
                if( !unpairedWall(f) ) return false;
                if( kv.second.empty() ) ++dropped[mesh_.faceIsInPatch(f)];
            }
            if( !kv.second.empty() )
            {
                std::set<label> unique(kv.second.begin(),kv.second.end());
                if( unique.size()!=size_t(kv.second.size()) || unique.size()<3 ) return false;
                const vector u=faces_[f].area(p_),v=kv.second.area(p_);
                if( (u&v)<=0 || mag(u-v)>1e-7*mag(u) ) return false;
            }
            for( label c : {own_[f],nei_[f]} )
            {
                if( c<0 || original.count(c) ) continue;
                if( touched_.count(c) || parent_.count(c) || shells_.count(c) ) return false;
                original.emplace(c,volume(c));
                for( label h : cells_[c] )
                {
                    if( cuts_.count(h) || removed_.found(h) ) return false;
                    if( !old.count(h) ) old.emplace(h,measure(h));
                    const auto it=edit.find(h);
                    if( it==edit.end() || !it->second.empty() ) outer[c].push_back(h);
                }
            }
        }
        for( const auto& kv : dropped )
            if( kv.second+lost_[kv.first]>=mesh_.boundaries()[kv.first].patchSize() ) return false;
        // Check actual boundary rings, including the third vertex opposite
        // a removed edge. Joining two disconnected vertex fans is forbidden.
        for( label v : links )
        {
            const auto it=star_.find(v);
            if( it==star_.end() ) return false;
            std::map<label,label> ring;
            auto add=[&](const face& g)
            {
                const label i=g.which(v);
                return i<0 || ring.emplace(g.prevLabel(i),g.nextLabel(i)).second;
            };
            for( label f : it->second )
            {
                if( nei_[f]>=0 || edit.count(f) ) continue;
                if( cuts_.count(f) || removed_.found(f) || !add(faces_[f]) ) return false;
            }
            for( const auto& kv : edit )
                if( nei_[kv.first]<0 && !kv.second.empty() && !add(kv.second) ) return false;
            if( ring.empty() ) continue;
            const label first=ring.begin()->first;
            label next=first;
            for( size_t i=0; i<ring.size(); ++i )
            {
                const auto at=ring.find(next);
                if( at==ring.end() || (i && next==first) ) return false;
                next=at->second;
            }
            if( next!=first ) return false;
        }
        if( folded ) for( const auto& kv : edit ) if( kv.second.empty() )
        {
            // A cap that exactly retraces its edges has no physical area.
            // Round-off in its signed centroid can put the computed face
            // centre far outside the footprint, spoiling the old wall
            // spacing. Use the other ORIGINAL panels for that reference.
            // Keep the actual old volume, weights, angles and skew limits.
            const face& g=faces_[kv.first];
            scalar span=0;
            for( label v : g ) span=Foam::max(span,mag(p_[v]-p_[g[0]]));
            if( mag(g.centre(p_)-p_[g[0]])<=2*span ) continue;
            const label c=own_[kv.first];
            Volume ref;
            if( !panelVolume(c,outer.at(c),ref)
             || !(mag(ref.vol-original.at(c).vol)<=1e-8*original.at(c).vol) )
                return false;
            for( label f : outer.at(c) ) if( nei_[f]<0 )
            {
                const face& wall=faces_[f];
                const scalar h=(wall.centre(p_)-ref.centre)&wall.normal(p_);
                if( !(h>VSMALL) ) return false;
                old.at(f).distance=h;
            }
        }
        for( const auto& kv : edit ) if( !kv.second.empty() ) cuts_[kv.first]={kv.second};
        // Eliminating a repeated corner changes the arithmetic face
        // centre on a warped polygon. Bound the resulting cell-volume
        // change separately from the change for the whole cavity.
        bool ok=true;
        scalar net=0,total=0;
        for( const auto& kv : original )
        {
            const label c=kv.first;
            if( !rebuild(c,outer[c],kv.second.vol,false) || !closed(outer[c],c,{}) )
            { ok=false;break; }
            const scalar delta=volume(c).vol-kv.second.vol;
            if( mag(delta)>0.002*kv.second.vol ) { ok=false;break; }
            net+=delta;
            total+=kv.second.vol;
        }
        if( mag(net)>0.0005*total ) ok=false;
        label resolved=0;
        if( ok ) for( const auto& kv : old )
        {
            const label f=kv.first;
            const auto it=edit.find(f);
            const Quality& was=kv.second;
            if( it!=edit.end() && it->second.empty() )
            {
                if( was.bad || was.invalid ) ++resolved;
                continue;
            }
            const Quality now=measure(f);
            if( !now.bad && (was.bad || was.invalid) ) ++resolved;
            // No new low weights. An existing low weight may drift
            // by at most one part per thousand after deduplication.
            const scalar minWeight=was.weight<0.05 ? (folded ? 1.0 : 0.999)*was.weight : 0.05;
            if( now.invalid || (now.bad && (!was.bad || f==seed))
             || now.skew>Foam::max(target_,was.skew)+1e-9
             || now.angle>Foam::max(angleLimit_,was.angle)+1e-9
             || now.weight+1e-12<minWeight
             || (nei_[f]<0 && mag(now.distance-was.distance)>0.2*was.distance) )
            { ok=false;break; }
        }
        if( ok && resolved )
        {
            for( const auto& kv : edit ) if( kv.second.empty() ) removedNow(kv.first);
            for( const auto& kv : dropped ) lost_[kv.first]+=kv.second;
            for( auto& kv : outer )
            {
                touched_.insert(kv.first);
                shells_[kv.first]=std::move(kv.second);
            }
            return true;
        }
        for( const auto& kv : edit ) cuts_.erase(kv.first);
        for( const auto& kv : original ) centres_[kv.first]=kv.second;
        return false;
    }
    // A fully collapsed layer cap can read A B C C' B' A', where
    // primed and unprimed labels differ but the coordinates coincide.
    // A single weld leaves a folded face. Identify the two rows together,
    // including any retraced tail across the next cap, without moving a
    // point, changing a patch or deleting any finite-area surface.
    bool foldedStrip(label seed)
    {
        const face& cap=faces_[seed];
        if( nei_[seed]>=0 || cap.size()<4 || cap.size()>24 || cap.size()%2
         || removed_.found(seed) || cuts_.count(seed) || !unpairedWall(seed) ) return false;
        const label patch=mesh_.faceIsInPatch(seed);
        auto coincident=[&](label a,label b)
        {
            const point& x=p_[a];
            const point& y=p_[b];
            return x.x()==y.x() && x.y()==y.y() && x.z()==y.z();
        };
        std::map<label,label> pair;
        std::set<label> pending;
        auto connect=[&](const face& g)
        {
            forAll(g,i) for( label j=0; j<i; ++j )
            {
                const label a=g[i],b=g[j];
                if( a==b ) return false;
                if( !coincident(a,b) ) continue;
                if( pair.count(a) || pair.count(b) )
                {
                    if( !pair.count(a) || pair.at(a)!=b ) return false;
                    continue;
                }
                if( pair.size()>=24 || !star_.count(a) || !star_.count(b)
                 || fixed_.found(a) || fixed_.found(b) ) return false;
                pair[a]=b;
                pair[b]=a;
                pending.insert(a);
                pending.insert(b);
            }
            return true;
        };
        if( !connect(cap) || pair.size()!=size_t(cap.size()) ) return false;
        std::set<label> incident;
        while( !pending.empty() )
        {
            const label v=*pending.begin();
            pending.erase(pending.begin());
            for( label f : star_.at(v) )
            {
                if( incident.insert(f).second && incident.size()>128 ) return false;
                if( cuts_.count(f) || removed_.found(f) ) return false;
                if( nei_[f]>=0 ) continue;
                const face& g=faces_[f];
                if( !unpairedWall(f) ) return false;
                // Extend only along another cap that spans both rows.
                if( f!=seed && mesh_.faceIsInPatch(f)==patch && g.which(pair.at(v))>=0
                 && (g.size()>24 || !connect(g)) ) return false;
            }
        }
        polyMeshGenModifier mod(mesh_);
        std::set<label> keep;
        for( const auto& kv : pair )
        {
            for( const auto& subset : mod.pointSubsetsAccess() )
                if( subset.second.contains(kv.first) ) return false;
            keep.insert(Foam::min(kv.first,kv.second));
        }

        // Require a single winding along every surviving edge. The
        // complete cell fan is available from the two original stars.
        // Include the exterior as a single node on a boundary edge.
        std::map<Edge,std::map<label,Shell>> fans;
        Edit edit;
        std::set<label> links=keep,boundary;
        for( label f : incident )
        {
            const face& g=faces_[f];
            if( g.size()<3 || g.size()>48
             || std::set<label>(g.begin(),g.end()).size()!=size_t(g.size()) ) return false;
            const bool end=nei_[f]<0 && mesh_.faceIsInPatch(f)==patch;
            Shell points;
            bool changed=false;
            for( label v : g )
            {
                const label w=pair.count(v) ? Foam::min(v,pair.at(v)) : v;
                changed |= w!=v;
                if( points.empty() || points.back()!=w ) points.push_back(w);
            }
            if( points.size()>1 && points.front()==points.back() ) points.pop_back();
            // Cancel out-and-back edges only on the named end patch.
            // Internal faces can lose a zero edge but cannot disappear.
            while( end && points.size()>=3 )
            {
                const size_t n=points.size();
                size_t i=0;
                for( ; i<n; ++i )
                    if( points[(i+1)%n]==points[(i+n-1)%n] ) break;
                if( i==n ) break;
                if( !keep.count(points[i]) || !keep.count(points[(i+1)%n]) ) return false;
                std::rotate(points.begin(),points.begin()+i,points.end());
                points.erase(points.begin(),points.begin()+2);
            }
            if( points.size()<3 )
            {
                scalar scale=0;
                for( label v : g )
                {
                    if( !pair.count(v) ) return false;
                    scale=Foam::max(scale,magSqr(p_[v]-p_[g[0]]));
                }
                if( !end || !(scale>VSMALL && mag(g.area(p_))<=1e-12*scale) ) return false;
                edit.emplace(f,face());
                continue;
            }
            if( f==seed || std::set<label>(points.begin(),points.end()).size()!=points.size() )
                return false;
            if( changed )
            {
                face h(points.size());
                std::copy(points.begin(),points.end(),h.begin());
                edit.emplace(f,std::move(h));
            }
            for( size_t i=0; i<points.size(); ++i )
            {
                const label a=points[i],b=points[(i+1)%points.size()];
                if( !keep.count(a) && !keep.count(b) ) continue;
                if( nei_[f]<0 )
                {
                    links.insert(a);links.insert(b);
                    if( keep.count(a) ) boundary.insert(a);
                    if( keep.count(b) ) boundary.insert(b);
                }
                auto& adj=fans[orderedEdge(a,b)];
                adj[own_[f]].push_back(nei_[f]);
                adj[nei_[f]].push_back(own_[f]);
            }
        }
        if( boundary!=keep ) return false;
        for( const auto& kv : fans )
        {
            const auto& adj=kv.second;
            const label start=adj.begin()->first;
            label prev=start,cur=start;
            for( size_t k=0; k<adj.size(); ++k )
            {
                const auto& next=adj.at(cur);
                if( next.size()!=2 || (k && cur==start) ) return false;
                const label old=cur;
                cur=next[0]==prev ? next[1] : next[0];
                prev=old;
            }
            if( cur!=start ) return false;
        }
        if( !edit.count(seed) || !edit.at(seed).empty() || !checkEdit(edit,seed,links,true) )
            return false;
        for( const auto& kv : edit ) for( label v : faces_[kv.first] ) fixedNow(v);
        welded_+=keep.size();
        return true;
    }

    // Only contract adjacent, coincident endpoints. The complete star
    // must participate, even where the edge crosses several patch names.
    bool weld(label seed,label from,label to)
    {
        const auto& incident=star_.at(from);
        polyMeshGenModifier mod(mesh_);
        for( const auto& kv : mod.pointSubsetsAccess() )
            if( kv.second.contains(from) || kv.second.contains(to) ) return false;
        if( fixed_.found(from) || fixed_.found(to) ) return false;
        // A contraction can only identify two pre-existing edges when
        // the connecting triangle disappears in this same operation.
        std::set<label> other;
        for( label f : star_.at(to) )
        {
            const face& g=faces_[f];
            const label k=g.which(to);
            other.insert(g.prevLabel(k));
            other.insert(g.nextLabel(k));
        }
        for( label f : incident )
        {
            const face& g=faces_[f];
            if( g.size()==3 && g.which(to)>=0 )
                for( label v : g ) if( v!=from && v!=to ) other.erase(v);
        }
        Edit edit;
        std::set<label> check{to};
        for( label f : incident )
        {
            const face& g=faces_[f];
            const label i=g.which(from);
            if( i<0 || other.count(g.prevLabel(i)) || other.count(g.nextLabel(i)) ) return false;
            face h(g);
            if( g.which(to)>=0 )
            {
                if( g.prevLabel(i)!=to && g.nextLabel(i)!=to ) return false;
                for( label j=i+1; j<g.size(); ++j ) h[j-1]=g[j];
                h.setSize(g.size()==3 ? 0 : g.size()-1);
            }
            else h[i]=to;
            edit.emplace(f,std::move(h));
            if( nei_[f]<0 ) for( label w : {g.prevLabel(i),g.nextLabel(i)} )
                if( star_.count(w) ) check.insert(w);
        }
        if( !checkEdit(edit,seed,check) ) return false;
        for( const auto& kv : edit ) for( label v : faces_[kv.first] ) fixedNow(v);
        ++welded_;
        return true;
    }
    // A flat triangle has two short edges on one side of a seam
    // and one long edge on the other. Keep the middle vertex and
    // insert it consistently into every face using the long edge.
    bool flatTriangle(label f,label i)
    {
        const face& t=faces_[f];
        const label a=t.prevLabel(i),b=t[i],c=t.nextLabel(i);
        const vector u=p_[c]-p_[a],v=p_[b]-p_[a];
        if( !(magSqr(u)>VSMALL && (u&v)>0 && (u&v)<magSqr(u)
           && mag(u^v)<=1e-12*magSqr(u)) ) return false;
        Edit edit;
        edit.emplace(f,face());
        for( label h : star_.at(a) )
        {
            if( h==f ) continue;
            const face& g=faces_[h];
            const label k=g.which(a);
            if( g.nextLabel(k)!=c && g.prevLabel(k)!=c ) continue;
            if( g.which(b)>=0 ) return false;
            const label j=g.nextLabel(k)==c ? k : (k+g.size()-1)%g.size();
            face part(g.size()+1);
            forAll(g,l) part[l+(l>j)]=g[l];
            part[j+1]=b;
            edit.emplace(h,std::move(part));
        }
        if( edit.size()<2 || !checkEdit(edit,f,{a,b,c}) ) return false;
        ++flattened_;
        return true;
    }
    void seamPass()
    {
        for( label f : sites_ )
        {
            const face& g=faces_[f];
            if( removed_.found(f) || cuts_.count(f) || g.size()<3 ) continue;
            const Quality q=measure(f);
            if( !q.bad && !q.invalid ) continue;
            scalar width=0;
            forAll(g,i) width=Foam::max(width,mag(p_[g[i]]-p_[g.nextLabel(i)]));
            bool done=false;
            forAll(g,i)
            {
                const label a=g[i],b=g.nextLabel(i);
                if( mag(p_[a]-p_[b])<=1e-12*width && (weld(f,a,b)||weld(f,b,a)) )
                { done=true;break; }
            }
            if( !done && g.size()==3 ) forAll(g,i) if( flatTriangle(f,i) ) break;
        }
    }

    // Reassign a diagonal between two sides of the same cavity while
    // preserving the full perimeter and the patch on every exposed edge.
    label flipped_=0;
    bool flipPanel(label seed)
    {
        const label a=own_[seed],b=nei_[seed];
        if( b<0 )
        {
            if( !unpairedWall(seed) ) return false;
            const auto& type=mesh_.boundaries()[mesh_.faceIsInPatch(seed)].patchType();
            if( type!="wall" && type!="patch" ) return false;
        }
        const face& g=faces_[seed];
        if( g.size()>32 ) return false;
        const Shell x=shell(a),y=b<0 ? Shell{} : shell(b);
        for( const Shell* s : {&x,&y} )
            for( label f : *s ) if( cuts_.count(f) || removed_.found(f) ) return false;
        const Volume va=volume(a),vb=b<0 ? va : volume(b);
        const Baseline old=baseline(x,y);
        const label patch=b<0 ? mesh_.faceIsInPatch(seed) : -1;
        for( label f : x )
        {
            if( f==seed || own_[f]!=a || nei_[f]!=b || (b<0 && mesh_.faceIsInPatch(f)!=patch) ) continue;
            polyMeshGenModifier modifier(mesh_);
            bool canSwitch=true;
            for( const auto& kv : modifier.faceSubsetsAccess() )
                if( kv.second.contains(f)!=kv.second.contains(seed) ) canSwitch=false;
            if( !canSwitch ) continue;
            const face& h=faces_[f];
            if( h.size()>32 ) continue;
            label common=0,i0=-1,j0=-1;
            forAll(g,i)
            {
                const label j=h.which(g[i]);
                if( j<0 ) continue;
                ++common;
                if( g.nextLabel(i)==h.prevLabel(j) ) { i0=i;j0=j; }
            }
            if( common!=2 || i0<0 ) continue;
            const vector ag=g.area(p_),ah=h.area(p_);
            const scalar area=mag(ag+ah);
            if( !(area>VSMALL) || (ag&ah)<(b<0 ? 0.98 : 0.4)*mag(ag)*mag(ah) ) continue;
            face ring(g.size()+h.size()-2);
            const label n=ring.size();
            forAll(g,i) ring[i]=g[(i0+1+i)%g.size()];
            for( label j=1; j+1<h.size(); ++j ) ring[g.size()-1+j]=h[(j0+j)%h.size()];
            const vector normal=(ag+ah)/area;
            const point centre=ring.centre(p_);
            const auto& was=old.at(seed);
            auto near=[&](const point& z)
            {
                if( b>=0 ) return true;
                point q=z;
                scalar d=GREAT;
                return !regions_[patch].empty() && nearest_->find(regions_[patch],z,q,d)>=0 && d<0.0001*area;
            };
            if( b<0 )
            {
                scalar bow=0;
                for( label v : ring ) bow=Foam::max(bow,mag((p_[v]-centre)&normal));
                if( bow>0.02*Foam::sqrt(area) ) continue;
            }
            for( label len=2; len<=n/2; ++len )
            for( label i=0; i<(2*len==n ? n/2 : n); ++i )
            {
                const label j=(i+len)%n;
                const Edge e=orderedEdge(ring[i],ring[j]);
                if( edges_.count(e) ) continue;
                face u(len+1),v(n-len+1);
                forAll(u,k) u[k]=ring[(i+k)%n];
                forAll(v,k) v[k]=ring[(j+k)%n];
                auto good=[&](const face& part)
                {
                    const point c=part.centre(p_);
                    forAll(part,k)
                    {
                        const vector t=(p_[part[k]]-c)^(p_[part.nextLabel(k)]-c);
                        if( (t&normal)<1e-10*area ) return false;
                    }
                    return near(c);
                };
                if( !good(u) || !good(v) || !near(0.5*(p_[e.first]+p_[e.second]))
                 || !near(0.75*p_[e.first]+0.25*p_[e.second])
                 || !near(0.25*p_[e.first]+0.75*p_[e.second]) ) continue;
                cuts_[seed]={std::move(u)};
                cuts_[f]={std::move(v)};
                bool ok=rebuild(a,x,va.vol,false) && (b<0 || rebuild(b,y,vb.vol,false));
                if( ok ) ok=improves(old,seed,false)
                    && mag(volume(a).vol-va.vol)<=0.05*va.vol
                    && (b<0 || mag(volume(b).vol-vb.vol)<=0.05*vb.vol);
                if( ok ) for( label id : {seed,f} )
                {
                    const Quality q=measure(id);
                    if( q.bad || q.invalid || q.skew>target_ || q.angle>angleLimit_ || q.weight<0.05
                     || (b<0 && (q.distance<0.8*was.distance || q.distance>1.2*was.distance)) ) ok=false;
                }
                if( ok && closed(x,a,{}) && (b<0 || closed(y,b,{})) )
                {
                    ++flipped_;
                    edges_.insert(e);
                    return true;
                }
                cuts_.erase(seed);cuts_.erase(f);
                centres_[a]=va;
                if( b>=0 ) centres_[b]=vb;
            }
        }
        return false;
    }

    // Build a connected region around a failing face. Try removing
    // the common interface and extending along consecutive bad caps
    // as one operation. No intermediate partially merged cell escapes.
    label broadGroups_=0, broadTrials_=0;
    bool broadJoin(label seed)
    {
        const label a=root(own_[seed]), b=root(nei_[seed]);
        std::set<Shell> tried;
        QualityCache cache;
        std::vector<Shell> front{{a}};
        if( b>=0 ) front.push_back({b});
        for( label n=2; n<=8 && !front.empty(); ++n )
        {
            using Rank=std::pair<scalar,Shell>;
            std::vector<Rank> rank;
            for( const Shell& inside : front )
            {
                std::map<label,scalar> adj;
                for( label c : inside )
                {
                    for( label f : shell(c) )
                    {
                        label i=root(own_[f]),j=root(nei_[f]);
                        label outside=(i==c ? j : i);
                        if( outside<0 || std::binary_search(inside.begin(),inside.end(),outside) ) continue;
                        adj[outside]+=(f==seed ? 3 : priorQuality(f,cache).bad ? 2 : 1)*mag(faces_[f].area(p_));
                    }
                }
                std::vector<std::pair<scalar,label>> order;
                for( const auto& kv : adj ) order.emplace_back(-kv.second,kv.first);
                std::sort(order.begin(),order.end());
                label offered=0;
                for( const auto& kv : order )
                {
                    if( ++offered>6 ) break;
                    Shell s=inside;
                    s.insert(std::lower_bound(s.begin(),s.end(),kv.second),kv.second);
                    if( !tried.insert(s).second ) continue;
                    if( broadTrials_>=share(50000) ) return false;
                    ++broadTrials_;
                    if( joinGroup(seed,s,cache,8) )
                    {
                        ++broadGroups_;
                        return true;
                    }
                    rank.emplace_back(kv.first,std::move(s));
                }
            }
            std::sort(rank.begin(),rank.end());
            front.clear();
            for( size_t i=0; i<rank.size() && i<5; ++i )
                front.push_back(std::move(rank[i].second));
        }
        return false;
    }

    // A worker for places of apart: what was changed so far, no more. The
    // centres are a cache but for the cells with changed sides.
    cavityRepair(const cavityRepair& all, const std::unordered_map<label,Volume>* changed)
    :
        mesh_(all.mesh_), p_(all.p_), faces_(all.faces_), cells_(all.cells_),
        own_(all.own_), nei_(all.nei_), geom_(all.geom_),
        target_(all.target_), angleLimit_(all.angleLimit_),
        source_(all.source_), nearest_(all.nearest_), regions_(all.regions_),
        cuts_(all.cuts_), shells_(all.shells_), parent_(all.parent_), size_(all.size_),
        removed_(all.removed_), fixed_(all.fixed_),
        stars_(&all.star_), around_(changed), base_(&all), siteCount_(all.sites_.size()), before_(&all.edges_),
        irregular_(all.irregular_), interiorOnly_(all.interiorOnly_), growth_(all.growth_),
        support_(all.support_), coupledFit_(all.coupledFit_),
        anchors_(all.anchors_), referenceVolumes_(all.referenceVolumes_),
        referenceDistances_(all.referenceDistances_)
    {}

    // The sites in groups that are more than 2*rings + 1 cells apart, or
    // joined in `with`; each in the order of sites_, the groups by their first.
    std::vector<labelList> places(const label rings, const std::vector<Edge>& with) const
    {
        const label n=sites_.size();
        Shell up(n);
        for( label i=0; i<n; ++i ) up[i]=i;
        auto top=[&](label i)
        {
            while( up[i]!=i ) i=up[i]=up[up[i]];
            return i;
        };
        auto unite=[&](label i,label j)
        {
            i=top(i); j=top(j);
            if( i!=j ) up[Foam::max(i,j)]=Foam::min(i,j);
        };
        for( const auto& e : with ) unite(e.first,e.second);
        Shell of(cells_.size(),-1), front, next;
        for( label i=0; i<n; ++i )
            for( label c : {own_[sites_[i]],nei_[sites_[i]]} )
            {
                if( c<0 ) continue;
                if( of[c]<0 ) { of[c]=i; front.push_back(c); }
                else unite(of[c],i);
            }
        for( label ring=0; ring<rings; ++ring )
        {
            next.clear();
            for( label c : front )
                for( label f : cells_[c] )
                {
                    const label d=own_[f]==c ? nei_[f] : own_[f];
                    if( d<0 ) continue;
                    if( of[d]<0 ) { of[d]=of[c]; next.push_back(d); }
                    else unite(of[d],of[c]);
                }
            front.swap(next);
        }
        Shell count(n,0), at(n,-1);
        for( label i=0; i<n; ++i ) ++count[top(i)];
        std::vector<labelList> result;
        for( label i=0; i<n; ++i )
        {
            const label t=top(i);
            if( at[t]<0 )
            {
                at[t]=result.size();
                result.push_back(labelList(count[t]));
                count[t]=0;
            }
            result[at[t]][count[t]++]=sites_[i];
        }
        return result;
    }

    // Do work for all the sites: on a large mesh in places far from each
    // other, many at once, each thread with a worker. A place gives what it would give alone: if one
    // read a cell that another may have changed, these go back to how they
    // were and are done again as one place. The rest keep what they have,
    // as nothing they read has changed. So the result does not depend on
    // the number of threads or on which came first.
    bool manyPlaces() const
    {
        return sites_.size()>=64 && !std::getenv("CFMESH_REPAIR_SERIAL");
    }

    // The sites in turns. Where faces fail all along an edge they are one place, for one thread, however long the edge
    // (the trailing edge of a wing: 560 of 2000 faces, three quarters of the time with one thread at work). Such a place
    // is cut across into sections eight cells long: every other one first, then those between them, which find the first
    // ones done. Sections of one turn are too far apart to touch; if they do, they are one place again (places).
    std::vector<labelList> turns() const
    {
        const label large=48, width=8;
        const std::vector<labelList> all=places(2,{});
        std::vector<char> second(faces_.size(),0);
        bool any=false;
        Shell level;
        for( const labelList& place : all )
        {
            if( place.size()<large ) continue;
            if( level.empty() ) level.assign(cells_.size(),-1);
            // the cells within two of a failed face, from one end of the place to the other
            std::set<label> of;
            for( const label f : place ) { of.insert(own_[f]); if( nei_[f]>=0 ) of.insert(nei_[f]); }
            Shell front(of.begin(),of.end()), next;
            for( label ring=0; ring<2; ++ring )
            {
                next.clear();
                for( const label c : front )
                    for( const label f : cells_[c] )
                    {
                        const label d=own_[f]==c ? nei_[f] : own_[f];
                        if( d>=0 && of.insert(d).second ) next.push_back(d);
                    }
                front.swap(next);
            }
            label end=own_[place[0]], most=0;
            for( label sweep=0; sweep<3; ++sweep )
            {
                for( const label c : of ) level[c]=-1;
                level[end]=0;
                front.assign(1,end);
                for( label at=0; !front.empty(); ++at )
                {
                    most=at;
                    end=*std::min_element(front.begin(),front.end());
                    next.clear();
                    for( const label c : front )
                        for( const label f : cells_[c] )
                        {
                            const label d=own_[f]==c ? nei_[f] : own_[f];
                            if( d>=0 && level[d]<0 && of.count(d) ) { level[d]=at+1; next.push_back(d); }
                        }
                    front.swap(next);
                }
            }
            if( most>=2*width )
                for( const label f : place )
                    if( (Foam::max(level[own_[f]],label(0))/width)%2 ) { second[f]=1; any=true; }
            for( const label c : of ) level[c]=-1;
        }
        std::vector<labelList> result;
        if( !any ) return result;
        for( const char turn : {0,1} )
        {
            DynList<label> mine;
            forAll(sites_,i) if( second[sites_[i]]==turn ) mine.append(sites_[i]);
            result.push_back(labelList(mine.size()));
            forAll(mine,i) result.back()[i]=mine[i];
        }
        return result;
    }

    template<class Work>
    void apart(const char* name, const Work& work, const bool strict=false, const label pointsPerSite=0)
    {
        if( !manyPlaces() )
        {
            work(*this);
            return;
        }
        const std::vector<labelList> in=turns();
        if( in.empty() ) { atOnce(name,work,strict,pointsPerSite); return; }
        const labelList all(sites_);
        for( const labelList& mine : in )
        {
            sites_=mine;
            atOnce(name,work,strict,pointsPerSite);
        }
        sites_=all;
    }

    template<class Work>
    void atOnce(const char* name, const Work& work, const bool strict, const label pointsPerSite)
    {
        const int nt=threadBudget::requested();
        const auto start=std::chrono::steady_clock::now();
        // Only these points can move.
        auto& pts=mesh_.points();
        std::unordered_map<label,point> before;
        before.reserve(star_.size());
        for( const auto& kv : star_ ) before.emplace(kv.first,p_[kv.first]);
        const auto putBack=[&](const Outcome& o)
        {
            for( label c : o.writes )
                for( label f : cells_[c] )
                    for( label v : faces_[f] )
                    {
                        const auto it=before.find(v);
                        if( it!=before.end() ) pts[v]=it->second;
                    }
        };
        std::unordered_map<label,Volume> changed;
        auto keep=[&](label c)
        {
            const auto it=centres_.find(c);
            if( c>=0 && it!=centres_.end() ) changed.emplace(c,it->second);
        };
        for( const auto& kv : cuts_ ) { keep(root(own_[kv.first])); keep(root(nei_[kv.first])); }
        for( const auto& kv : shells_ ) keep(kv.first);

        std::vector<Edge> with;
        std::map<label,label> siteAt;
        forAll(sites_,i) siteAt[sites_[i]]=i;
        std::vector<labelList> groups;
        std::vector<std::unique_ptr<Outcome>> done;
        label again=0;
        const label oldPoints=pts.size();
        label nextPoint=oldPoints;
        for( label attempt=0; attempt<6; ++attempt )
        {
            auto next=places(2,with);
            const label n=next.size();
            // what did not clash stays; what did is part of a larger place now
            std::vector<std::unique_ptr<Outcome>> stay(n);
            std::unordered_map<label,label> old;
            for( label i=0; i<label(groups.size()); ++i ) old[groups[i][0]]=i;
            for( label i=0; i<n; ++i )
            {
                const auto it=old.find(next[i][0]);
                if( it!=old.end() && groups[it->second].size()==next[i].size() )
                    stay[i]=std::move(done[it->second]);
            }
            for( const auto& w : done ) if( w ) putBack(*w);
            groups.swap(next);
            done.swap(stay);
            // the largest first; the result does not depend on the order
            Shell order;
            size_t largest=0;
            for( label i=0; i<n; ++i )
            {
                if( !done[i] ) order.push_back(i);
                largest=std::max(largest,size_t(groups[i].size()));
            }
            std::stable_sort(order.begin(),order.end(),
                [&](label a,label b){ return groups[a].size()>groups[b].size(); });
            const label nOrder=order.size();
            if( attempt ) again+=nOrder;
            // (the numbers each may use for new points; what stays keeps those it has)
            Shell firstPoint(nOrder,-1);
            if( pointsPerSite )
            {
                for( label k=0; k<nOrder; ++k )
                {
                    firstPoint[k]=nextPoint;
                    nextPoint+=pointsPerSite*(label(groups[order[k]].size())+2);
                }
                pts.setSize(nextPoint);
            }
            std::string failure;
            std::vector<std::unique_ptr<cavityRepair>> workers(nt);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nt) schedule(dynamic,1)
            # endif
            for( label k=0; k<nOrder; ++k )
            {
                const label i=order[k];
                try
                {
                    # ifdef USE_OMP
                    auto& mine=workers[omp_get_thread_num()];
                    # else
                    auto& mine=workers[0];
                    # endif
                    if( !mine ) mine.reset(new cavityRepair(*this,&changed));
                    cavityRepair& r=*mine;
                    r.strict_=strict;
                    r.place_=i;
                    r.sites_=groups[i];
                    r.newEnd_=firstPoint[k];
                    r.newLimit_=pointsPerSite ? firstPoint[k]+pointsPerSite*(label(groups[i].size())+2) : label(-1);
                    work(r);
                    done[i].reset(new Outcome);
                    done[i]->firstPoint=firstPoint[k];
                    done[i]->endPoint=r.newEnd_;
                    r.hand(*done[i]);
                }
                catch( const std::exception& e )
                {
                    # ifdef USE_OMP
                    # pragma omp critical(tessera_cavity_places)
                    # endif
                    failure=e.what();
                }
            }
            if( failure.size() ) throw std::runtime_error(failure);

            // did a place read what another may have changed?
            std::unordered_map<label,label> writer;
            std::set<Edge> clash;
            for( label i=0; i<n; ++i )
                for( label c : done[i]->writes )
                {
                    const label first=writer.emplace(c,i).first->second;
                    if( first!=i ) clash.insert(orderedEdge(first,i));
                }
            for( label i=0; i<n; ++i )
                for( label c : done[i]->reads )
                {
                    const auto it=writer.find(c);
                    if( it!=writer.end() && it->second!=i ) clash.insert(orderedEdge(it->second,i));
                }
            // or draw a chord between two points of another's face? (Two
            // walls that touch are far from each other through the cells.)
            if( strict )
            {
                std::unordered_map<label,label> placeOf;
                for( label i=0; i<n; ++i ) for( label f : groups[i] ) placeOf[f]=i;
                for( label i=0; i<n; ++i )
                    for( const Edge& e : done[i]->edges )
                    {
                        if( e.second>=oldPoints ) continue;             // (to a new point: no other has it)
                        label first=i;                                  // (it may be on a face that is no place's)
                        for( label f : star(e.first) )
                        {
                            const auto it=placeOf.find(f);
                            if( it==placeOf.end() || faces_[f].which(e.second)<0 ) continue;
                            if( first!=it->second ) clash.insert(orderedEdge(first,it->second));
                        }
                    }
            }
            if( clash.empty() )
            {
                if( pointsPerSite ) numberPoints(done,oldPoints);
                for( const auto& w : done ) take(*w);
                char took[32];
                std::snprintf(took,sizeof(took),", %.1f s",
                    std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count());
                Info<< "Local repairs, " << name << ": " << n << " places at once, the largest of "
                    << label(largest) << " faces, " << again << " put together and done again" << took << endl;
                return;
            }
            for( const auto& e : clash )
                with.emplace_back(siteAt.at(groups[e.first][0]),siteAt.at(groups[e.second][0]));
        }
        Info<< "Local repairs, " << name << ": the places did not stay apart, one after another" << endl;
        for( const auto& kv : before ) pts[kv.first]=kv.second;
        pts.setSize(oldPoints);
        work(*this);
    }

    // The new points of the places, behind the points there were: in the order of the faces that have them, not of the
    // places. Which faces make one place may depend on what a place saw of another before the two clashed. A new point
    // that no face has is left out.
    struct Outcome;
    void numberPoints(std::vector<std::unique_ptr<Outcome>>& done, const label oldPoints)
    {
        auto& pts=mesh_.points();
        std::vector<point> all;
        std::vector<std::pair<label,Pieces*>> cuts;
        for( const auto& w : done )
            if( w->firstPoint!=w->endPoint )
                for( auto& kv : w->cuts ) cuts.emplace_back(kv.first,&kv.second);
        std::stable_sort(cuts.begin(),cuts.end(),
            [](const std::pair<label,Pieces*>& a,const std::pair<label,Pieces*>& b){ return a.first<b.first; });
        std::unordered_map<label,label> now;
        for( const auto& cut : cuts )
            for( face& part : *cut.second )
                for( label& v : part )
                {
                    if( v<oldPoints ) continue;
                    const auto it=now.emplace(v,oldPoints+label(all.size()));
                    if( it.second ) all.push_back(pts[v]);
                    v=it.first->second;
                }
        for( const auto& w : done )
        {
            if( w->firstPoint==w->endPoint ) continue;
            std::set<Edge> edges;
            for( const Edge& e : w->edges )
            {
                label end[2]={e.first,e.second};
                bool there=true;
                for( label& v : end )
                {
                    if( v<oldPoints ) continue;
                    const auto it=now.find(v);
                    if( it==now.end() ) there=false;
                    else v=it->second;
                }
                if( there ) edges.insert(orderedEdge(end[0],end[1]));
            }
            w->edges.swap(edges);
        }
        pts.setSize(oldPoints+label(all.size()));
        for( size_t i=0; i<all.size(); ++i ) pts[oldPoints+label(i)]=all[i];
    }

    // What a place changed and nothing else: of a large mesh thousands of
    // places are kept until all are done.
    struct Outcome
    {
        Shell reads, writes, removed, fixed;
        std::vector<std::pair<label,Volume>> centres;
        std::map<label,Shell> shells;
        std::map<label,label> size, parent;
        std::map<label,Pieces> cuts;
        std::set<Edge> edges;
        std::vector<std::pair<label,std::pair<point,scalar>>> anchors;
        std::vector<std::pair<label,scalar>> volumes, distances;
        label firstPoint=-1, endPoint=-1;           // (the numbers of its new points)
        cartesianMeshGenerator::topologyStats tally;
        std::set<label> counted;
        label optimized, slides, coupled, pairCells, grouped, contracted, joinTrials, broad, trials, broadTrials;
    };

    // The outcome of the place a worker has done; it is ready for the next.
    void hand(Outcome& o)
    {
        for( const auto& e : reads_ ) o.reads.push_back(e.second);
        for( const auto& e : writes_ ) o.writes.push_back(e.second);
        std::sort(o.writes.begin(),o.writes.end());
        o.writes.erase(std::unique(o.writes.begin(),o.writes.end()),o.writes.end());
        for( label c : o.writes )
        {
            const auto it=centres_.find(c);
            if( it!=centres_.end() ) o.centres.emplace_back(c,it->second);
            const auto shell=shells_.find(c);
            if( shell!=shells_.end() ) o.shells.emplace(c,shell->second);
            const auto size=size_.find(c);
            if( size!=size_.end() ) o.size.emplace(c,size->second);
            const auto up=parent_.find(c);
            if( up!=parent_.end() ) o.parent.emplace(c,up->second);
            for( label f : cells_[c] )
            {
                const auto cut=cuts_.find(f);
                if( cut!=cuts_.end() ) o.cuts.emplace(f,cut->second);
            }
        }
        for( label v : newAnchors_ ) o.anchors.emplace_back(v,anchors_.at(v));
        for( label c : newVolumes_ ) o.volumes.emplace_back(c,referenceVolumes_.at(c));
        for( label f : newDistances_ ) o.distances.emplace_back(f,referenceDistances_.at(f));
        o.removed.swap(newRemoved_);
        o.fixed.swap(newFixed_);
        if( strict_ ) o.edges.swap(edges_);
        o.optimized=optimized_; o.slides=slides_; o.coupled=coupled_; o.pairCells=pairCells_; o.grouped=groupedJoins_;
        o.contracted=contracted_; o.joinTrials=joinTrials_; o.broad=broadGroups_; o.trials=trials_; o.broadTrials=broadTrials_;
        optimized_=slides_=coupled_=pairCells_=groupedJoins_=contracted_=joinTrials_=broadGroups_=trials_=broadTrials_=0;
        o.tally=tally_; tally_=cartesianMeshGenerator::topologyStats();
        o.counted.swap(footprint_.counted);
        reads_.clear(); writes_.clear(); edges_.clear();
        // Back to the state all places start from. A place that found cells joined or faces taken away by
        // the place the same thread had done before would leave them out, and nobody would know that the two
        // have to do with each other: the mesh would depend on which thread did which place.
        if( base_ )
        {
            const auto back=[](auto& mine,const auto& all,const label key)
            {
                const auto was=all.find(key);
                if( was==all.end() ) mine.erase(key);
                else mine[key]=was->second;
            };
            for( label c : o.writes )
            {
                back(shells_,base_->shells_,c);
                back(size_,base_->size_,c);
                back(parent_,base_->parent_,c);
                back(centres_,base_->centres_,c);
                for( label f : cells_[c] ) back(cuts_,base_->cuts_,f);
            }
            for( label f : o.removed ) removed_.erase(f);
            for( label v : o.fixed ) fixed_.erase(v);
            for( label v : newAnchors_ ) anchors_.erase(v);
            for( label c : newVolumes_ ) referenceVolumes_.erase(c);
            for( label f : newDistances_ ) referenceDistances_.erase(f);
        }
        newAnchors_.clear(); newVolumes_.clear(); newDistances_.clear();
    }

    // Take over what a place of apart changed. No two changed the same.
    void take(const Outcome& o)
    {
        for( label c : o.writes )
        {
            const auto shell=o.shells.find(c);
            if( shell!=o.shells.end() ) shells_[c]=shell->second;
            else shells_.erase(c);
            for( label f : cells_[c] )
            {
                const auto cut=o.cuts.find(f);
                if( cut==o.cuts.end() ) cuts_.erase(f);
                else cuts_[f]=cut->second;
            }
        }
        for( const auto& kv : o.centres ) centres_[kv.first]=kv.second;
        for( const auto& kv : o.size ) size_[kv.first]=kv.second;
        for( const auto& kv : o.parent ) parent_[kv.first]=kv.second;
        for( label f : o.removed ) removed_.insert(f);
        for( label v : o.fixed ) fixed_.insert(v);
        edges_.insert(o.edges.begin(),o.edges.end());
        anchors_.insert(o.anchors.begin(),o.anchors.end());
        referenceVolumes_.insert(o.volumes.begin(),o.volumes.end());
        referenceDistances_.insert(o.distances.begin(),o.distances.end());
        optimized_+=o.optimized;
        slides_+=o.slides;
        coupled_+=o.coupled;
        pairCells_+=o.pairCells;
        groupedJoins_+=o.grouped;
        contracted_+=o.contracted;
        joinTrials_+=o.joinTrials;
        broadGroups_+=o.broad;
        trials_+=o.trials;
        broadTrials_+=o.broadTrials;
        footprint_.counted.insert(o.counted.begin(),o.counted.end());
        using Stats=cartesianMeshGenerator::topologyStats;
        for( label Stats::* n : {&Stats::clearanceSites,&Stats::wallTargetsMissed,&Stats::clearanceTargets,
            &Stats::coupledFits,&Stats::coupledPoints,&Stats::rowTrials,&Stats::regrownRows,&Stats::rowPoints,
            &Stats::jointTrials,&Stats::jointRepairs,&Stats::jointWalls,&Stats::jointInterfaces,&Stats::jointPoints,
            &Stats::jointMovedRepairs,&Stats::jointMovedWalls,&Stats::surfaceTrials,&Stats::surfaceRepairs,
            &Stats::surfaceSites} )
            tally_.*n+=o.tally.*n;
    }

    static labelList ordered(const labelHashSet& failed)
    {
        labelList ids(failed.toc());
        Foam::sort(ids);
        if( ids.size() > 20000 ) ids.setSize(20000);
        return ids;
    }

public:
    cavityRepair(polyMeshGen& mesh, const labelHashSet& failed, scalar target,
        const meshOctree* tree,const std::vector<Shell>& regions)
    :
        mesh_(mesh), p_(mesh.points()), faces_(mesh.faces()), cells_(mesh.cells()),
        own_(mesh.owner()), nei_(mesh.neighbour()),
        geom_(mesh,skewnessSmoother::geometryOnly()),
        target_(Foam::min(target,scalar(3.5))), angleLimit_(70),
        sites_(ordered(failed)),source_(tree),regions_(regions)
    {
        if( tree ) nearest_.emplace(*tree);
    }



    // A snapped layer can turn inside out where it meets a symmetry
    // plane. Restore a complete run of reflex corners together. Only
    // interior points of a single flat symmetry patch may move.
    label unfoldPlane()
    {
        indexEdges(true);
        for( auto& kv : star_ ) std::sort(kv.second.begin(),kv.second.end());
        std::map<label,label> corners;
        for( label f : sites_ )
        {
            if( nei_[f]>=0 || !measure(f).bad ) continue;
            const label patch=mesh_.faceIsInPatch(f);
            if( patch<0 || mesh_.boundaries()[patch].patchType()!="symmetryPlane" ) continue;
            const face& g=faces_[f];
            const vector n=g.normal(p_);
            forAll(g,i)
            {
                const label v=g[i];
                const vector a=p_[v]-p_[g.prevLabel(i)], b=p_[g.nextLabel(i)]-p_[v];
                if( ((a^b)&n)<0 ) corners.emplace(v,patch);
            }
        }
        if( corners.empty() || corners.size()>64 ) return 0;
        polyMeshGenModifier mod(mesh_);
        std::map<label,point> initial;
        std::map<label,vector> steps;
        std::map<label,Volume> saved;
        Baseline old;
        for( const auto& kv : corners )
        {
            const label v=kv.first;
            const Shell& incident=star_.at(v);
            const vector n=faces_[incident.back()].normal(p_);
            std::set<label> around;
            bool flat=true;
            for( const auto& subset : mod.pointSubsetsAccess() )
                // The surface optimizer flags suspect vertices for
                // inspection. Preserve their labels and membership.
                if( subset.second.name()!="invertedBoundaryPoints"
                 && subset.second.contains(v) ) flat=false;
            for( label f : incident )
            {
                if( nei_[f]>=0 ) continue;
                const face& g=faces_[f];
                if( mesh_.faceIsInPatch(f)!=kv.second || (g.normal(p_)&n)<1-1e-12 )
                { flat=false; break; }
                const label k=g.which(v);
                around.insert(g.prevLabel(k));
                around.insert(g.nextLabel(k));
            }
            if( !flat || around.size()<3 || around.size()>32 ) continue;
            // Use the widest pair on opposite sides of the point. The
            // short edges through a folded layer have reversed direction.
            scalar span=0;
            vector shift=Zero;
            for( label a : around ) for( label b : around )
            {
                if( a>=b ) continue;
                const scalar d=mag(p_[a]-p_[b]);
                const vector x=p_[a]-p_[v], y=p_[b]-p_[v];
                if( d<=span || (x&y)>=0 || mag(x)>2*mag(y) || mag(y)>2*mag(x) ) continue;
                span=d;
                shift=0.5*(x+y);
            }
            if( !(span>VSMALL) ) continue;
            shift-=(shift&n)*n;
            if( mag(shift)<=1e-12*span ) continue;
            initial.emplace(v,p_[v]);
            steps.emplace(v,shift/Foam::max(scalar(1),mag(shift)/(0.4*span)));
            for( label f : incident ) for( label c : {own_[f],nei_[f]} )
            {
                if( c<0 || saved.count(c) ) continue;
                saved.emplace(c,volume(c));
                for( label h : cells_[c] ) if( !old.count(h) ) old.emplace(h,measure(h));
            }
        }
        if( steps.empty() || saved.size()>256 ) return 0;
        auto& pts=mesh_.points();
        for( scalar fraction : {0.15,0.25,0.375} )
        {
            for( const auto& step : steps )
                pts[step.first]=initial.at(step.first)+fraction*step.second;
            bool ok=true,solved=false;
            scalar total=0,delta=0;
            for( const auto& kv : saved )
            {
                Volume now;
                geom_.cellCentreAndVolume(kv.first,now.centre,now.vol);
                const scalar dv=now.vol-kv.second.vol;
                if( !(now.vol>VSMALL && mag(dv)<=0.15*kv.second.vol) )
                { ok=false; break; }
                total+=kv.second.vol;
                delta+=dv;
                centres_[kv.first]=now;
            }
            if( mag(delta)>0.0005*total ) ok=false;
            if( ok ) for( const auto& kv : old )
            {
                const Quality& was=kv.second;
                const Quality q=measure(kv.first);
                if( q.invalid || q.bad || q.skew>Foam::max(target_,was.skew)+1e-9
                 || q.angle>Foam::max(angleLimit_,was.angle)+1e-9
                 || q.weight+1e-12<Foam::min(scalar(0.05),was.weight)
                 || (nei_[kv.first]<0 && mag(q.distance-was.distance)>0.2*was.distance) )
                { ok=false; break; }
                if( was.bad ) solved=true;
            }
            if( ok && solved )
            {
                for( const auto& kv : saved ) volumeNow(kv.first,kv.second.vol);
                for( const auto& kv : old ) if( nei_[kv.first]<0 )
                    distanceNow(kv.first,kv.second.distance);
                for( const auto& kv : steps ) fixedNow(kv.first);
                return label(steps.size());
            }
            for( const auto& kv : saved ) centres_[kv.first]=kv.second;
            for( const auto& kv : initial ) pts[kv.first]=kv.second;
        }
        return 0;
    }


    // A point in the interior of a straight edge may be redundant
    // after layers or cells have been joined. It can prevent a common
    // triangulation base on a polygon with several subdivided sides.
    // Require the SAME two neighbours on every incident face. Never
    // remove a branch, a locked vertex or a change of direction.
    bool trimEdgePoints(label f, label& count)
    {
        const face& g=faces_[f];
        if( g.size()<4 || g.size()>96 ) return false;
        polyMeshGenModifier mod(mesh_);
        std::set<label> eligible;
        auto insideSegment=[&](label v, label a, label b)
        {
            const vector u=p_[b]-p_[a],w=p_[v]-p_[a];
            return magSqr(u)>VSMALL && (u&w)>0 && (u&w)<magSqr(u)
                && mag(u^w)<1e-10*magSqr(u);
        };
        forAll(g,i)
        {
            const label v=g[i],a=g.prevLabel(i),b=g.nextLabel(i);
            if( fixed_.found(v) || !insideSegment(v,a,b) ) continue;
            const auto it=star_.find(v);
            if( it==star_.end() || it->second.size()<2 ) continue;
            bool ok=true;
            for( const auto& kv : mod.pointSubsetsAccess() )
                if( kv.second.contains(v) ) ok=false;
            for( label h : it->second )
            {
                const face& q=faces_[h];
                const label j=q.which(v);
                if( j<0 || q.size()<=3 || orderedEdge(q.prevLabel(j),q.nextLabel(j))!=orderedEdge(a,b) )
                    ok=false;
            }
            if( ok ) eligible.insert(v);
        }
        if( eligible.empty() ) return false;
        // Check each complete replacement chain as well. Local tests
        // alone could accumulate error along a gently curved boundary.
        auto attempt=[&](const std::set<label>& drop)
        {
            Edit edit;
            std::set<label> check;
            std::set<Edge> chord;
            for( label v : drop ) for( label h : star_.at(v) )
            {
                if( edit.count(h) ) continue;
                const face& q=faces_[h];
                face part(q.size());
                label n=0;
                for( label u : q ) if( !drop.count(u) ) part[n++]=u;
                if( n<3 ) return false;
                part.setSize(n);
                forAll(q,k)
                {
                    const label a=q[k];
                    if( drop.count(a) || !drop.count(q.nextLabel(k)) ) continue;
                    label j=(k+1)%q.size();
                    while( drop.count(q[j]) ) j=(j+1)%q.size();
                    const label b=q[j];
                    if( !star_.count(a) || !star_.count(b) ||
                        fixed_.found(a) || fixed_.found(b) || edges_.count(orderedEdge(a,b)) ) return false;
                    const vector axis=p_[b]-p_[a];
                    scalar last=0;
                    for( label i=(k+1)%q.size(); i!=j; i=(i+1)%q.size() )
                    {
                        const scalar x=axis&(p_[q[i]]-p_[a]);
                        if( x<=last || !insideSegment(q[i],a,b) ) return false;
                        last=x;
                    }
                    check.insert(a);check.insert(b);
                    chord.insert(orderedEdge(a,b));
                }
                edit.emplace(h,std::move(part));
            }
            if( chord.empty() || !checkEdit(edit,f,check) ) return false;
            count+=drop.size();
            edges_.insert(chord.begin(),chord.end());
            for( const auto& kv : edit )
                for( label v : faces_[kv.first] ) fixedNow(v);
            return true;
        };
        if( attempt(eligible) ) return true;
        if( eligible.size()==1 ) return false;
        // A pair of unrelated sides can have different constraints
        // in the cells across the edge. Try each run separately.
        forAll(g,i)
        {
            if( eligible.count(g[i]) || !eligible.count(g.nextLabel(i)) ) continue;
            std::set<label> chain;
            for( label j=(i+1)%g.size(); eligible.count(g[j]); j=(j+1)%g.size() )
                chain.insert(g[j]);
            if( chain.size()>1 && chain.size()<eligible.size() && attempt(chain) ) return true;
        }
        for( label v : eligible ) if( attempt({v}) ) return true;
        return false;
    }

    // A failing face may run along a layer instead of across it.
    // Trace the first interior row from the actual wall. Only use
    // unambiguous prism rails, even when the cap is too distorted
    // for the metric stack search. No boundary point participates.
    bool regrowRow
    (
        label seed,cartesianMeshGenerator::topologyStats& stats,
        const labelHashSet& layerPatches
    )
    {
        if( faces_[seed].size()>16 || !measure(seed).bad ) return false;
        std::set<label> walls;
        for( label c : {own_[seed],nei_[seed]} )
            if( c>=0 ) for( label h : cells_[c] )
                if( nei_[h]<0 ) walls.insert(h);
        if( walls.empty() ) return false;
        polyMeshGenModifier mod(mesh_);
        struct Rail
        {
            label v;
            point start;
            vector projected,normal;
        };
        std::vector<Rail> rails;
        std::set<label> seen;
        for( label wall : walls )
        {
            const label c=own_[wall], patch=mesh_.faceIsInPatch(wall);
            const face& g=faces_[wall];
            if( patch<0 || !layerPatches.found(patch)
             || g.size()>16 || cells_[c].size()!=g.size()+2 ) continue;
            const scalar area=mag(g.area(p_));
            if( !(area>VSMALL) || !(volume(c).vol>0) ) continue;
            const scalar height=volume(c).vol/area;
            if( height>0.8*Foam::sqrt(area) ) continue;
            for( label w : g )
            {
                std::set<label> edge;
                for( label h : cells_[c] )
                {
                    const face& side=faces_[h];
                    const label i=side.which(w);
                    if( i<0 || h==wall ) continue;
                    for( label v : {side.prevLabel(i),side.nextLabel(i)} )
                        if( g.which(v)<0 ) edge.insert(v);
                }
                if( edge.size()!=1 ) continue;
                const label v=*edge.begin();
                const auto& incident=star(v);
                if( incident.empty() || incident.back()>=mesh_.nInternalFaces()
                 || !seen.insert(v).second ) continue;
                bool locked=false;
                for( const auto& kv : mod.pointSubsetsAccess() )
                    if( kv.second.contains(v) ) locked=true;
                if( locked ) continue;
                // Area-weighted wall normal. The other side of a
                // sharp intersection must not dictate the direction.
                vector axis=Zero;
                for( label h : star(w) ) if( place_>=0 ) noteRead(own_[h]);
                for( label h : star(w) )
                    if( nei_[h]<0 && mesh_.faceIsInPatch(h)==patch
                     && (g.normal(p_)&faces_[h].normal(p_))>0.8 )
                        axis-=faces_[h].area(p_);
                if( !(mag(axis)>VSMALL) ) continue;
                axis/=mag(axis);
                const vector travel=p_[v]-p_[w];
                const scalar oldHeight=travel&axis;
                if( !(oldHeight>0 && mag(travel)<6*height) ) continue;
                rails.push_back({v,p_[v],oldHeight*axis-travel,height*axis-travel});
            }
        }
        if( rails.empty() || rails.size()>12 ) return false;

        // The existing volume fitter may move the next row as well.
        // A direct projection that clears the seed can otherwise make
        // a neighbouring panel fail. Use the original geometry for
        // every bound, including the cumulative wall-height limits.
        targetBase_=-1;
        const label n=rails.size();
        const bool small=allSites()<=32;
        for( label select=-1; select<(small && n>1 ? n : 0); ++select )
            for( bool uniform : {false,true} )
            {
                if( stats.rowTrials>=share(3500) ) return false;
                std::map<label,point> row;
                for( label i=0; i<n; ++i )
                {
                    const auto& r=rails[i];
                    if( select>=0 && i!=select ) continue;
                    const vector step=uniform ? r.normal : r.projected;
                    if( magSqr(step)>VSMALL ) row[r.v]=r.start+0.35*step;
                }
                if( row.empty() ) continue;
                ++stats.rowTrials;
                if( fit(seed,true,false,true,true,nullptr,&row) )
                {
                    ++stats.regrownRows;
                    stats.rowPoints+=movedInterior_;
                    return true;
                }
            }
        return false;
    }

    // The preceding repairs change the real cell centres and face labels.
    bool constrained
    (
        cartesianMeshGenerator::topologyStats& stats,
        const labelHashSet& layerPatches=labelHashSet()
    )
    {
        sectionTimer sub_; sub_.next("constrained: fits");
        irregular_=true;
        interiorOnly_=true;
        coupledFit_=true;
        for( label f : sites_ ) if( faces_[f].size()<=24 ) nextRow(f);
        indexEdges(true);
        for( auto& kv : star_ ) std::sort(kv.second.begin(),kv.second.end());
        // Finish point moves before staging panels. The optimiser's
        // derivatives use the current, unsplit face addressing.
        tally_=stats;
        apart("walls and layers, fits",[](cavityRepair& r)
        {
            auto& stats=r.tally_;
            for( label f : r.sites_ )
            {
                if( !r.measure(f).bad ) continue;
                ++stats.clearanceSites;
                const bool wall=r.nei_[f]<0;
                if( wall && !r.centreTargets(f,true) )
                {
                    ++stats.wallTargetsMissed;
                    continue;
                }
                const bool guided=r.centreTargets(f,false);
                if( guided ) ++stats.clearanceTargets;
                if( r.fit(f,true,false,true,true)
                 || (guided && !r.triedTargetBase_ && r.fit(f,true,true,true,true)) )
                {
                    ++stats.coupledFits;
                    stats.coupledPoints+=r.movedInterior_;
                }
            }
        });
        sub_.next("constrained: first rows");
        apart("walls and layers, first rows",[&](cavityRepair& r)
        {
            for( label f : r.sites_ )
            {
                if( r.tally_.rowTrials>=r.share(3500) ) break;
                r.regrowRow(f,r.tally_,layerPatches);
            }
        });
        stats=tally_;
        if( stats.rowTrials )
            Info<< "Regional first rows: " << stats.regrownRows << " of " << stats.rowTrials
                << " trials, " << stats.rowPoints << " regenerated interior points" << endl;
        sub_.next("constrained: walls cut");
        for( label f : sites_ )
        {
            if( nei_[f]>=0 || !measure(f).bad ) continue;
            if( constrainedWall(f) ) ++stats.wallSplits;
        }
        sub_.next("constrained: joint repair");
        // Keep the simpler improvements. Only unresolved faces enter
        // joint topology and coordinate optimisation.
        tally_=stats;
        apart("walls and layers, together",[](cavityRepair& r)
        {
            for( bool wall : {true,false} )
                for( label f : r.sites_ )
                    if( (r.nei_[f]<0)==wall && !r.cuts_.count(f) && r.measure(f).bad )
                        r.jointRepair(f,r.tally_);
        },true,20);
        stats=tally_;
        sub_.next("constrained: source walls");
        // Recover a true input facet or crease only where the original
        // face and its projected partitions left a failing wall behind.
        for( label f : sites_ ) if( nei_[f]<0 && !cuts_.count(f) ) sourceWall(f,stats);
        stats.sourceSites+=footprint_.sites;
        stats.sourceNoCut+=footprint_.noSourceCut;
        stats.sourceLayouts+=footprint_.layouts;
        stats.sourceShape+=footprint_.shape;
        stats.sourceDistance+=footprint_.distance;
        stats.sourceClearance+=footprint_.clearance;
        stats.sourceFits+=footprint_.tries;
        stats.sourceCreases+=footprint_.edges;
        stats.sourceHubs+=footprint_.hubs;
        if( footprint_.sites )
            Info<< "Source wall footprints: " << footprint_.sites << " sites, "
                << footprint_.noSourceCut << " without a shallow mapped cut, "
                << footprint_.layouts << " layouts, " << footprint_.border << " border skips, "
                << footprint_.shape << " shape, " << footprint_.distance << " distance, "
                << footprint_.clearance << " clearance, " << footprint_.tries << " fits tried, "
                << footprint_.edges << " edge recuts, " << footprint_.hubs << " facet hubs accepted"
                << endl;
        // A nearby source patch can cut back through an entire first
        // cell. Report this scale comparison separately from validity.
        // It is a projected offset, not a count of crossed layers.
        if( nearest_ ) for( label f : sites_ )
        {
            if( nei_[f]>=0 || cuts_.count(f) || !unpairedWall(f) || !measure(f).bad ) continue;
            const label patch=mesh_.faceIsInPatch(f);
            const auto& type=mesh_.boundaries()[patch].patchType();
            if( (type!="wall" && type!="patch") || regions_[patch].empty() ) continue;
            const point fc=faces_[f].centre(p_);
            point near=fc;
            scalar d=GREAT;
            const scalar vol=volume(own_[f]).vol;
            if( vol>VSMALL && nearest_->find(regions_[patch],fc,near,d)>=0
             && ((fc-near)&faces_[f].area(p_))>vol ) ++stats.deepWallOffsets;
        }
        if( stats.deepWallOffsets ) Info<< "Inward wall offset exceeds cell volume / face area on "
            << stats.deepWallOffsets << " unresolved faces" << endl;
        Info<< "Joint repair: " << stats.jointTrials << " trials, "
            << stats.jointRepairs << " accepted, " << stats.jointWalls
            << " walls, " << stats.jointInterfaces << " internal interfaces, "
            << stats.jointPoints << " point moves" << endl;
        Info<< "Constrained repair: " << stats.clearanceSites << " sites, "
            << stats.clearanceTargets << " centre targets, " << stats.coupledFits
            << " interior fits (" << stats.coupledPoints << " point moves), "
            << stats.wallTargetsMissed << " walls without a target, "
            << stats.wallSplits << " wall subdivisions" << endl;
        sub_.next("constrained: published");
        if( !cuts_.empty() ) publish();
        if( stats.coupledFits || stats.regrownRows || !cuts_.empty() )
        {
            mesh_.clearAddressingData();
            return true;
        }
        return false;
    }

    // After a join or a last-resort validity repair the incident
    // cells and centres have changed. Reuse the row optimizer on the
    // new cells. Keep every boundary vertex fixed and limit the
    // additional change of wall-normal distance to five percent.
    label refitInterior(bool indexed)
    {
        irregular_=true;
        interiorOnly_=true;
        if( !indexed ) indexEdges(true);
        for( auto& kv : star_ ) std::sort(kv.second.begin(),kv.second.end());
        const label before=optimized_;
        apart("fits inside",[](cavityRepair& r)
        {
            for( bool alternate : {false,true} )
                for( label f : r.sites_ )
                    if( r.measure(f).bad && r.fit(f,true,alternate,true,true) ) ++r.optimized_;
        });
        return optimized_-before;
    }

    bool straightEdges(cartesianMeshGenerator::topologyStats& stats)
    {
        irregular_=true;
        // Joins and exact projection change the two centres and may
        // expose a different ring. Reuse the existing panel operators on
        // the fresh addressing, without another round of wall motion.
        const bool revisit=stats.irregularJoins || stats.cavityGroups ||
            stats.weldedEdges || stats.planePoints;
        Shell strips;
        for( label f : sites_ )
        {
            const face& g=faces_[f];
            if( nei_[f]>=0 || g.size()<4 || g.size()>24 || g.size()%2 ) continue;
            forAll(g,i) if( p_[g[i]]==p_[g.nextLabel(i)] )
            { strips.push_back(f);break; }
        }
        indexEdges(revisit || !strips.empty());
        label points=0;
        for( label f : sites_ )
        {
            if( cuts_.count(f) || !measure(f).bad ) continue;
            if( trimEdgePoints(f,points) ) ++stats.straightRepairs;
        }
        if( points )
        {
            stats.straightPoints=points;
            Info<< "Straight edges: removed " << points << " redundant points in "
                << stats.straightRepairs << " repairs" << endl;
        }
        label fits=0;
        if( revisit && !points )
        {
            fits=refitInterior(true);
            stats.irregularFits+=fits;
            for( label f : sites_ )
            {
                if( attempts_>=40000 ) break;
                if( measure(f).bad && !span(f) && !wallChord(f) && !tunePanel(f) )
                    flipPanel(f);
            }
            stats.irregularPanels+=panels_;
            stats.irregularRegions+=bands_;
            reportRails();
            stats.irregularWalls+=boundaryTiles_;
            stats.balancedPanels+=balanced_;
            stats.panelFlips+=flipped_;
            Info<< "Rechecked joined cells: " << fits << " interior adjustments, " << panels_ << " panels and "
                << flipped_ << " diagonal changes" << endl;
        }
        // Run after the individual edge repairs. A folded strip has to
        // publish every changed cell and incident patch in one operation.
        label caps=0;
        for( label f : strips ) if( foldedStrip(f) ) ++caps;
        stats.foldedCandidates+=strips.size();
        stats.foldedCaps+=caps;
        if( !strips.empty() )
            Info<< "Folded layer caps: " << caps << " of " << label(strips.size())
                << " candidates, " << welded_ << " coincident pairs joined" << endl;
        stats.weldedEdges+=welded_;
        if( cuts_.empty() && removed_.empty() )
        {
            if( fits ) mesh_.clearAddressingData();
            return fits>0;
        }
        publish();
        if( points || welded_ ) polyMeshGenModifier(mesh_).removeUnusedVertices();
        mesh_.clearAddressingData();
        return true;
    }

    bool projectedSeams(cartesianMeshGenerator::topologyStats& stats)
    {
        indexEdges(true);
        seamPass();
        if( !welded_ && !flattened_ ) return false;
        stats.weldedEdges+=welded_;
        stats.flatTriangles+=flattened_;
        Info<< "Exact symmetry projection: removed " << welded_
            << " collapsed edges and " << flattened_ << " flat triangles" << endl;
        publish();
        if( welded_ )
        {
            polyMeshGenModifier(mesh_).removeUnusedVertices();
            polyMeshGenModifier(mesh_).renumberMesh();
        }
        mesh_.clearAddressingData();
        return true;
    }

    label slides_=0;
    void joinAround()
    {
        // Retain the original spacing where possible. A second pass
        // can sacrifice a local layer if the wall remains in place.
        for( scalar growth : {1.2,2.5} )
        {
            growth_=growth;
            for( label seed : sites_ )
            {
                if( removed_.found(seed) || !measure(seed).bad ) continue;
                QualityCache cache;
                if( join(seed,seed,cache) ) continue;
                bool done=false;
                for( label c : {root(own_[seed]),root(nei_[seed])} )
                {
                    if( c<0 || done ) break;
                    Shell sides=shell(c);
                    std::sort(sides.begin(),sides.end());
                    for( label f : sides )
                        if( f!=seed && join(seed,f,cache) ) { done=true; break; }
                }
            }
            joinNeighbours(share(50000));
        }
        // Try larger connected sets once, with the conservative
        // first-height limit. Never reuse an accepted subdivision.
        growth_=1.2;
        for( label f : sites_ )
        {
            if( broadTrials_>=share(50000) ) break;
            if( !removed_.found(f) && measure(f).bad ) broadJoin(f);
        }
    }

    bool irregular(cartesianMeshGenerator::topologyStats& stats)
    {
        irregular_=true;
        indexEdges(true);
        for( auto& kv : star_ ) std::sort(kv.second.begin(),kv.second.end());
        apart("irregular fits",[](cavityRepair& r)
        {
            for( bool alternate : {false,true} )
                for( label f : r.sites_ )
                    if( r.measure(f).bad && r.fit(f,true,alternate,true) ) ++r.optimized_;
            // Run the wider fit after the conservative attempts. No motion
            // is published until all incident cells pass the same checks.
            for( bool alternate : {false,true} )
                for( label f : r.sites_ )
                    if( r.measure(f).bad && r.fit(f,true,alternate,true,true) )
                    { ++r.optimized_; ++r.slides_; }
        });
        stats.slideFits+=slides_;
        for( label f : sites_ )
        {
            if( attempts_>=40000 ) break;
            if( measure(f).bad && !span(f) && !wallChord(f) ) tunePanel(f);
        }

        for( label f : sites_ ) if( measure(f).bad ) flipPanel(f);
        stats.panelFlips=flipped_;
        apart("irregular joins",[](cavityRepair& r) { r.joinAround(); });
        stats.cavityGroups=broadGroups_;
        stats.cavityTrials=broadTrials_;
        seamPass();
        stats.weldedEdges=welded_;
        stats.flatTriangles=flattened_;
        stats.irregularFits=optimized_;
        for( const auto& kv : anchors_ )
        {
            const label v=kv.first;
            if( star_.at(v).back()>=mesh_.nInternalFaces() && p_[v]!=kv.second.first )
                ++stats.adjustedWallPoints;
        }
        stats.balancedPanels=balanced_;
        stats.irregularPanels=panels_;
        stats.irregularRegions=bands_;
        stats.irregularJoins=parent_.size();
        reportRails();
        stats.irregularWalls=boundaryTiles_;
        for( const auto& kv : referenceDistances_ )
        {
            if( cuts_.count(kv.first) || removed_.found(kv.first) || kv.second<=VSMALL ) continue;
            const scalar ratio=measure(kv.first).distance/kv.second;
            if( ratio>1.2+1e-10 ) ++stats.thickenedFaces;
            stats.maxSpacingRatio=Foam::max(stats.maxSpacingRatio,ratio);
        }
        Info<< "Irregular cavities: " << bands_ << " groups, " << panels_
            << " panels (" << balanced_ << " balanced), " << parent_.size() << " cell joins, "
            << stats.thickenedFaces << " enlarged first heights" << endl;
        Info<< "Connected cavities: " << broadGroups_ << " groups, "
            << flipped_ << " shifted diagonals, " << welded_ << " coincident edges, "
            << flattened_ << " flat triangles" << endl;
        if( cuts_.empty() && parent_.empty() && removed_.empty() )
        {
            if( optimized_ ) mesh_.clearAddressingData();
            return optimized_>0;
        }
        publish();
        if( !parent_.empty() || welded_ )
        {
            polyMeshGenModifier(mesh_).removeUnusedVertices();
            polyMeshGenModifier(mesh_).renumberMesh();
        }
        mesh_.clearAddressingData();
        return true;
    }



    bool neighbours(cartesianMeshGenerator::topologyStats& stats)
    {
        indexEdges(true);
        for( auto& kv : star_ ) std::sort(kv.second.begin(),kv.second.end());
        // (every fit before the first join: a fit takes the cells as they are in the mesh, and the sections of a long
        // place that come second lie beside the first ones. Joined there, the cells it looked for were gone: a car)
        apart("fits",[](cavityRepair& r) { r.fitCells(); });
        apart("columns",[](cavityRepair& r) { r.joinColumns(); });
        Info<< "Constrained fits: " << optimized_ << endl;
        Info<< "Neighbouring columns: " << coupled_ << " connected repairs across "
            << pairCells_ << " cells in " << trials_ << " trials" << endl;
        partitionFaces();
        stats.columnRepairs=coupled_;
        stats.columnCells=pairCells_;
        stats.pairedJoins=parent_.size();
        stats.retiledFaces=tiled_;
        stats.optimizedFaces=optimized_;
        if( parent_.empty() && cuts_.empty() )
        {
            if( optimized_ ) mesh_.clearAddressingData();
            return optimized_>0;
        }
        publish();
        if( !parent_.empty() ) polyMeshGenModifier(mesh_).renumberMesh();
        mesh_.clearAddressingData();
        return true;
    }

    void divideAndJoin()
    {
        // Try dividing faces before sacrificing any cells.
        // Revisit rejected sites once after nearby centres have changed.
        for( label round=0; round<2; ++round )
        {
            const size_t before = cuts_.size()+parent_.size();
            for( label seed : sites_ )
                if( !removed_.found(seed) && measure(seed).bad ) divide(seed);
            for( label seed : sites_ )
            {
                if( removed_.found(seed) || !measure(seed).bad ) continue;
                QualityCache cache;
                if( join(seed,seed,cache) ) continue;
                bool done = false;
                for( label c : {root(own_[seed]),root(nei_[seed])} )
                {
                    if( c < 0 || done ) break;
                    Shell sides = shell(c);
                    std::sort(sides.begin(),sides.end());
                    for( label f : sides )
                        if( f != seed && join(seed,f,cache) ) { done = true; break; }
                }
            }
            if( cuts_.size()+parent_.size() == before ) break;
        }
    }

    // joinNeighbours for all the sites in their order, 50000 trials in all.
    // In places the trials cannot be counted down from face to face: so
    // the next faces that cannot use up what is left, again and again.
    void joinNeighboursApart()
    {
        label budget=50000;
        const label most=24;
        if( !manyPlaces() ) { joinNeighbours(budget); return; }
        const labelList all(sites_);
        label at=0;
        while( at<all.size() && budget>0 )
        {
            const bool last=budget/most<64;
            DynList<label> next;
            for( ; at<all.size() && (last || next.size()<budget/most); ++at )
                if( !removed_.found(all[at]) && measure(all[at]).bad ) next.append(all[at]);
            sites_.setSize(next.size());
            forAll(next,i) sites_[i]=next[i];
            const label before=joinTrials_;
            if( last ) joinNeighbours(budget);
            else apart("connected groups",[&](cavityRepair& r) { r.joinNeighbours(budget); },true);
            budget-=joinTrials_-before;
        }
        sites_=all;
    }

    void run(cartesianMeshGenerator::topologyStats& stats)
    {
        indexEdges();
        apart("divided faces and joins",[](cavityRepair& r) { r.divideAndJoin(); },true);
        joinNeighboursApart();
        apart("collapsed edges",[](cavityRepair& r) { r.contractEdges(); },true);
        stats.tested = sites_.size();
        stats.joined = parent_.size();
        stats.groups = groupedJoins_;
        stats.contracted = contracted_;
        for( const auto& kv : cuts_ ) stats.divided += kv.second.size() > 1;
        const label changes = cuts_.size()+parent_.size();
        label left = 0;
        for( label f : sites_ ) if( !removed_.found(f) && measure(f).bad ) ++left;
        if( changes )
        {
            publish();
            if( contracted_ ) polyMeshGenModifier(mesh_).removeUnusedVertices();
            // Joined cells change the order of neighbours even when
            // the external face numbering itself remains monotone.
            if( !parent_.empty() ) polyMeshGenModifier(mesh_).renumberMesh();
            mesh_.clearAddressingData();
        }
        Info<< "Local topology reconstruction: " << sites_.size() << " sites, "
            << stats.divided << " divided faces, " << label(parent_.size())
            << " cell joins (" << groupedJoins_ << " connected groups), " << removed_.size() << " removed interfaces, "
            << contracted_ << " collapsed edges, " << left << " sites still failing" << endl;
    }
};
} // End anonymous namespace

cartesianMeshGenerator::topologyStats cartesianMeshGenerator::reconstructLocalTopology
(
    const labelHashSet& failed,
    const scalar target
)
{
    topologyStats stats;
    if( failed.empty() || Pstream::parRun() || mesh_.procBoundaries().size() ) return stats;
    const auto start = std::chrono::steady_clock::now();
    stats.initial = failed.size();
    scopeTimer timer_("cartesianMeshGenerator::reconstructLocalTopology");
    if( !octreePtr_ ) return stats;
    const auto regions=surfaceRegionsByPatch();
    cavityRepair(mesh_,failed,target,octreePtr_,regions).run(stats);
    stats.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    return stats;
}

bool cartesianMeshGenerator::rebuildNeighbours
(
    const labelHashSet& failed, const scalar target, topologyStats& stats
)
{
    if( failed.empty() || !octreePtr_ || Pstream::parRun() || mesh_.procBoundaries().size() )
        return false;
    scopeTimer timer_("cartesianMeshGenerator::rebuildNeighbours");
    const auto start=std::chrono::steady_clock::now();
    stats.neighbourStarts=failed.size();
    const auto regions=surfaceRegionsByPatch();
    const bool changed=cavityRepair(mesh_,failed,target,octreePtr_,regions).neighbours(stats);
    stats.neighbourSeconds=std::chrono::duration<double>
        (std::chrono::steady_clock::now()-start).count();
    return changed;
}
bool cartesianMeshGenerator::rebuildIrregularRegions
(
    const labelHashSet& failed, const scalar target, topologyStats& stats
)
{
    if( failed.empty() || !octreePtr_ || Pstream::parRun() || mesh_.procBoundaries().size() )
        return false;
    scopeTimer timer_("cartesianMeshGenerator::rebuildIrregularRegions");
    const auto start=std::chrono::steady_clock::now();
    stats.irregularStarts=failed.size();
    const auto regions=surfaceRegionsByPatch();
    const bool changed=cavityRepair(mesh_,failed,target,octreePtr_,regions).irregular(stats);
    stats.irregularSeconds=std::chrono::duration<double>
        (std::chrono::steady_clock::now()-start).count();
    return changed;
}

bool cartesianMeshGenerator::straightenSymmetryRows
(
    const labelHashSet& failed, const scalar target, topologyStats& stats
)
{
    if( failed.empty() || failed.size()>32 || !octreePtr_
     || Pstream::parRun() || mesh_.procBoundaries().size() ) return false;
    bool found=false;
    forAllConstIter(labelHashSet,failed,it)
    {
        if( it.key()<mesh_.nInternalFaces() ) continue;
        const label p=mesh_.faceIsInPatch(it.key());
        if( p>=0 && mesh_.boundaries()[p].patchType()=="symmetryPlane" ) { found=true; break; }
    }
    if( !found ) return false;
    const auto start=std::chrono::steady_clock::now();
    const auto regions=surfaceRegionsByPatch();
    stats.planePoints=cavityRepair(mesh_,failed,target,octreePtr_,regions).unfoldPlane();
    stats.irregularSeconds+=std::chrono::duration<double>
        (std::chrono::steady_clock::now()-start).count();
    if( !stats.planePoints ) return false;
    Info<< "Symmetry repair: straightened a folded row at "
        << stats.planePoints << " interior points" << endl;
    mesh_.clearAddressingData();
    return true;
}

bool cartesianMeshGenerator::repairProjectedSeams
(
    const labelHashSet& failed, const scalar target, topologyStats& stats
)
{
    if( failed.empty() || !octreePtr_ || Pstream::parRun() || mesh_.procBoundaries().size() )
        return false;
    const auto start=std::chrono::steady_clock::now();
    const auto regions=surfaceRegionsByPatch();
    const bool changed=cavityRepair(mesh_,failed,target,octreePtr_,regions).projectedSeams(stats);
    stats.irregularSeconds+=std::chrono::duration<double>
        (std::chrono::steady_clock::now()-start).count();
    return changed;
}
bool cartesianMeshGenerator::trimStraightEdges
(
    const labelHashSet& failed, const scalar target, topologyStats& stats
)
{
    if( failed.empty() || !octreePtr_ || Pstream::parRun() || mesh_.procBoundaries().size() )
        return false;
    const auto start=std::chrono::steady_clock::now();
    const auto regions=surfaceRegionsByPatch();
    const bool changed=cavityRepair(mesh_,failed,target,octreePtr_,regions).straightEdges(stats);
    stats.irregularSeconds+=std::chrono::duration<double>
        (std::chrono::steady_clock::now()-start).count();
    return changed;
}
bool cartesianMeshGenerator::constrainedRepair
(
    const labelHashSet& failed, const scalar target, topologyStats& stats
)
{
    if( failed.empty() || !octreePtr_ || Pstream::parRun() || mesh_.procBoundaries().size() )
        return false;
    const auto regions=surfaceRegionsByPatch();
    // A mapped STL layer surface can retain the generic patch type.
    labelHashSet layerPatches;
    forAll(mesh_.boundaries(),i)
    {
        const auto& patch=mesh_.boundaries()[i];
        if( !regions[i].empty() && finalLayerNames_.found(patch.patchName())
         && (patch.patchType()=="wall" || patch.patchType()=="patch") )
            layerPatches.insert(i);
    }
    return cavityRepair(mesh_,failed,target,octreePtr_,regions).constrained(stats,layerPatches);
}

label cartesianMeshGenerator::refitRescuedCells
(
    polyMeshGen& mesh, const labelHashSet& failed, scalar target
)
{
    // This path is called after the generator and octree are released.
    // Only interior point motion is available on the reread mesh.
    const std::vector<Shell> regions;
    const label fits=cavityRepair(mesh,failed,target,nullptr,regions).refitInterior(false);
    if( fits ) mesh.clearAddressingData();
    return fits;
}

} // End namespace Foam
