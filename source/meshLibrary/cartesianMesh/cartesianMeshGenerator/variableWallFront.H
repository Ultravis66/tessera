/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/
// Private members of stackRepair. Extend the strip planner, keeping
// each connecting edge in a single orientation from one end to the
// other. All trial coordinates live in reserved, disjoint point slices.

    struct Front
    {
        std::deque<Strip> links;
        Ids walls, rows;
        // At most one column may need a replacement transition. rows
        // records its longer height, with one fewer subdivided band.
        label bridge=-1;
        bool rightShort=false;
        label start=0, count=0, team=1, attempts=0, repaired=0;
        label doubles=0, doubleTrials=0, fitted=0, heights=0;
        // Subdivide the historical spacing count without changing
        // trial ordering or the acceptance test. One writer per path.
        label railRoom=0, outsideFootprint=0, wallSpacing=0;
        label childVolume=0, transitionVolume=0;
        label receiverTrials=0, receiverClosed=0, receiverWins=0;
        // First rejected example in deterministic trial order.
        label railWall=-1, railHold=0, railPanels=0;
        scalar railShift=0, railLimit=0, proposedSpacing=0, originalSpacing=0;
        scalar childRatio=0, transitionRatio=0;
        label rejected[nReasons]={};
        Trial winner;
        struct Stop
        {
            label wall=-1, side=-1;
            const char* reason=nullptr;
        };
        Stop stops[2];

        const Stack& column(label k) const
        {
            if( k==bridge && !rightShort ) return links[k].a;
            return k ? links[k-1].b : links.front().a;
        }
        void reject(rejection reason)
        {
            ++attempts;
            ++rejected[reason];
        }
    };

    static label footprint(const Stack& s)
    {
        return s.caps.front().source.front();
    }

    static void reverseStrip(Strip& e)
    {
        std::swap(e.a,e.b);
        std::swap(e.patch,e.otherPatch);
        std::swap(e.levelsA,e.levelsB);
        std::swap(e.i,e.j);
        for( Panel& p : e.panels )
        {
            std::swap(p.a,p.b);
            std::swap(p.x,p.y);
        }
    }

    bool incidentFailure(label cell) const
    {
        for( label f : cells_[cell] ) if( bad_.found(f) ) return true;
        return false;
    }

    // An unchanged midpoint has to fit some child. Even the largest
    // possible child may occupy at most 102% of the original footprint.
    // Follow forced edges first, then adjacent damage. Never hop across
    // a gap. Only a verified CAD partition may cross a patch label.
    void extendFront(Front& path,bool left,std::set<label>& seen)
    {
        Front::Stop& stop=path.stops[left ? 0 : 1];
        while( path.links.size()<11 )
        {
            const Strip& last=left ? path.links.front() : path.links.back();
            const Stack& end=left ? last.a : last.b;
            const label back=left ? last.i : last.j;
            const label patch=left ? last.patch : last.otherPatch;
            const face& rim=end.caps.front().ring;
            const Band& row=end.bands.front();
            const scalar bound=0.0025*1.02*mag(rim.area(points_));
            label pick=-1,peer=-1;
            scalar best=0;
            // A twisted side panel can be buried above healthy wall
            // cells. Use the whole reachable column when continuing it.
            const bool damaged=incidentFailure(row.cell);
            forAll(rim,k) if( k!=back )
            {
                const label h=onEdge(row.sides[k],rim[k],rim.nextLabel(k));
                if( h<0 ) continue;
                const label c=across(h,row.cell);
                const point mid=0.5*(pts_[rim[k]]+pts_[rim.nextLabel(k)]);
                const scalar d=wallDistance2(regions_[patch],mid);
                if( c<0 || fixed_.found(c) || seen.count(c) )
                {
                    if( d>bound ) stop={footprint(end),k,
                        c<0 ? "patch perimeter" : fixed_.found(c) ? "reserved cell" : "closed loop"};
                    continue;
                }
                scalar score=0;
                if( d>bound ) score=4+d/bound;
                else if( bad_.found(h) ) score=3;
                else if( damaged && incidentFailure(c) ) score=1;
                if( score<3 )
                {
                    for( size_t j=1; j<end.bands.size() && score<3; ++j )
                    {
                        const Band& band=end.bands[j];
                        if( band.sides.empty() ) break; // terminal core cell
                        for( label g : band.sides[k] )
                            if( bad_.found(g) ) { score=3; break; }
                    }
                }
                if( score>best )
                {
                    best=score;
                    peer=c;
                    pick=k;
                }
            }
            if( pick<0 ) break;
            Stack full;
            const char* reason="no current stack";
            Strip edge;
            if( !discover(footprint(end),full,true)
             || !planStrip(full,pick,patch,peer,edge,true,true,&reason,best>4) )
            {
                if( best>4 ) stop={footprint(end),pick,reason};
                break;
            }
            seen.insert(peer);
            if( left )
            {
                reverseStrip(edge);
                path.links.push_front(std::move(edge));
            }
            else path.links.push_back(std::move(edge));
        }
    }

    // Propagate one common stop through the actual panel maps. A row
    // number in the first column need not equal the one in the last.
    // At a bridge the outgoing seam may finish one complete band
    // earlier or later. Each seam still has to end at an exact match.
    bool frontRows(Front& path,label upper,label bridge=-1) const
    {
        const auto& first=path.links.front();
        upper=Foam::min(upper,label(first.levelsA.size()-1));
        // Test both signs at the same depth before shortening a
        // bridge. A normal front has a single zero-shift trial.
        for( label r=upper; r>0; --r )
        for( label shift=bridge<0 ? 0 : 1; shift>=-1; shift-=2 )
        {
            Ids rows{r};
            for( const Strip& e : path.links )
            {
                const bool join=label(rows.size())-1==bridge;
                const label h=rows.back()+(join ? shift : 0);
                if( h<1 || size_t(h)>=e.levelsA.size() ) break;
                if( join ) rows.back()=Foam::max(rows.back(),h);
                const label n=e.levelsA[h];
                const auto it=std::lower_bound(e.levelsB.begin(),e.levelsB.end(),n);
                if( it==e.levelsB.end() || *it!=n ) break;
                rows.push_back(it-e.levelsB.begin());
            }
            if( rows.size()!=path.links.size()+1 ) continue;
            if( bridge>=0 )
            {
                // Independently discovered paths must refer to the
                // same ordered corners, caps and parents up to the
                // shorter seam. Only the longer path owns the next cap.
                const Stack& l=path.links[bridge-1].b;
                const Stack& b=path.links[bridge].a;
                if( path.links[bridge-1].j==path.links[bridge].i ) return false;
                for( label k=0; k<rows[bridge]; ++k )
                {
                    const face& a=l.caps[k].ring;
                    const face& z=b.caps[k].ring;
                    if( l.bands[k].cell!=b.bands[k].cell
                     || l.caps[k].source!=b.caps[k].source
                     || a.size()!=z.size() || !std::equal(a.begin(),a.end(),z.begin()) )
                        return false;
                }
            }
            std::set<label> used;
            bool distinct=true, damaged=false;
            for( label i=0; i<label(rows.size()) && distinct; ++i )
            {
                const Stack& s=i==bridge && shift>0 ? path.links[i].a : path.column(i);
                for( label k=0; k<=rows[i]; ++k )
                {
                    const label c=s.bands[k].cell;
                    if( !used.insert(c).second ) { distinct=false; break; }
                    damaged=damaged || incidentFailure(c);
                }
            }
            if( !distinct ) continue;
            if( !damaged ) return false;
            path.bridge=bridge;
            path.rightShort=shift<0;
            path.rows.swap(rows);
            return true;
        }
        return false;
    }

    // Retain the normal common stop whenever possible. Otherwise
    // select just one transition, with the normal per-front trial cap.
    bool transitionRows(Front& path) const
    {
        for( label k=1; k<label(path.links.size()); ++k )
            if( frontRows(path,48,k) ) return true;
        return false;
    }

    void planFronts(label f,std::vector<Front>& jobs)
    {
        std::vector<Strip> arms;
        planWall(f,arms,true,true);
        for( Strip& arm : arms )
        {
            // frontRows checks damage through the common stop. Filtering
            // on the first row here would discard buried defects.
            Front path;
            std::set<label> seen{own_[f],arm.b.bands.front().cell};
            path.links.push_back(std::move(arm));
            extendFront(path,false,seen);
            extendFront(path,true,seen);
            if( footprint(path.links.front().a)>footprint(path.links.back().b) )
            {
                std::reverse(path.links.begin(),path.links.end());
                for( Strip& e : path.links ) reverseStrip(e);
            }
            path.walls.push_back(footprint(path.links.front().a));
            for( const Strip& e : path.links ) path.walls.push_back(footprint(e.b));
            if( !frontRows(path,48) && !transitionRows(path) ) continue;
            jobs.push_back(std::move(path));
        }
    }

    struct RailPoint
    {
        scalar t;
        point wall;
        scalar shift, lo, hi;
    };

    struct Split
    {
        label size;
        RailPoint nodes[2];
        scalar score;
    };

    using Options = std::vector<Split>;

    // One source query per sample. Reuse the endpoint checks when
    // screening pairs, and test the middle segment in its own right.
    // Denser sampling is limited to strongly curved or obstructed edges.
    Options edgeOptions(const Strip& edge,const Ids& region,bool dense)
    {
        const face& a=edge.a.caps.front().ring;
        const face& b=edge.b.caps.front().ring;
        const point x=pts_[a[edge.i]], y=pts_[a.nextLabel(edge.i)];
        // (an edge without length, where feet of the layers were put in one point: nothing to split)
        if( !(magSqr(y-x)>VSMALL) ) return Options();
        const scalar bound=0.0025*Foam::min(mag(a.area(points_)),mag(b.area(points_)));
        const scalar half=1.02*bound;
        std::vector<RailPoint> samples;
        Options singles,pairs;
        auto error=[&](const point& p)
        {
            const scalar d=wallDistance2(region,p);
            return edge.crossesPatch() ? Foam::max(d,wallDistance2(regions_[edge.otherPatch],p)) : d;
        };
        auto sample=[&](scalar t)
        {
            const point base=x+t*(y-x);
            point q=base;
            scalar d=GREAT;
            if( !projectEdge(edge,region,base,q,d) || !(d<=bound) ) return;
            const scalar pos=((q-x)&(y-x))/magSqr(y-x);
            if( !(pos>0 && pos<1) ) return;
            const scalar lo=error(0.5*(q+x));
            const scalar hi=error(0.5*(q+y));
            const RailPoint p{t,q,d,lo,hi};
            samples.push_back(p);
            if( lo<=half && hi<=half )
                singles.push_back(Split{1,{p,p},Foam::max(lo,hi)});
        };
        for( scalar t : {0.5,0.2,0.8,0.33,0.67,0.125,0.875} ) sample(t);
        if( dense || singles.empty() )
        {
            for( label k=1; k<64; ++k ) if( k!=32 && k!=8 && k!=56 ) sample(k/64.);
        }
        for( const auto& u : samples ) if( u.lo<=half )
            for( const auto& v : samples ) if( v.hi<=half && v.t-u.t>=0.12 )
            {
                if( ((v.wall-u.wall)&(y-x))<=0 ) continue;
                const scalar d=error(0.5*(u.wall+v.wall));
                if( !(d<=half) ) continue;
                const scalar maxD=Foam::max(d,Foam::max(u.lo,v.hi));
                const scalar balance=Foam::max(v.t-u.t,Foam::max(u.t,1-v.t));
                pairs.push_back(Split{2,{u,v},maxD+bound*0.05*balance});
            }
        auto less=[](const Split& u,const Split& v) { return u.score<v.score; };
        std::stable_sort(pairs.begin(),pairs.end(),less);
        Options result;
        // Keep alternative placements near both ends instead of
        // filling the queue with almost identical neighbours.
        auto append=[&](const Options& choices,label limit)
        {
            for( const Split& p : choices )
            {
                bool near=false;
                for( const Split& q : result )
                {
                    if( p.size!=q.size ) continue;
                    if( mag(p.nodes[0].t-q.nodes[0].t)<0.08
                     && mag(p.nodes[1].t-q.nodes[1].t)<0.08 ) { near=true; break; }
                }
                if( near ) continue;
                result.push_back(p);
                if( !--limit ) break;
            }
        };
        append(singles,dense ? 10 : 5);
        append(pairs,dense ? 10 : 4);
        return result;
    }

    // Node labels are reserved for the largest height and two inserts.
    // Only vertices reached by the winning cell shells are published.
    static label railNode(const Strip& e,label panel,label slot)
    {
        return e.start+2*panel+slot;
    }

    struct Cut
    {
        label a=-1, b=-1;
        label width() const { return a<0 ? 1 : 2; }
        label sector(label k) const { return a<0 || (k>=a && k<b) ? 0 : 1; }

        face part(const face& ring,label slot) const
        {
            if( a<0 ) return ring;
            const label n=ring.size();
            face g(slot ? n-b+a+1 : b-a+1);
            forAll(g,k) g[k]=ring[((slot ? b : a)+k)%n];
            return g;
        }
    };

    // Represent each ring by the same ordered list of original and
    // inserted rails, including the reversed order on the second side.
    struct FrontRing
    {
        struct Rail
        {
            label corner,link,slot;
            bool reverse;
        };
        std::vector<Rail> rails;
        Ids at;
        Cut cut;
        label stop;

        // All lower sectors feed a single transition cell. A bridge
        // has one more whole cell above it, on the longer seam.
        label slot(label row,label sector=0) const
        {
            return row<stop ? row*cut.width()+sector : stop*cut.width()+row-stop;
        }

        FrontRing(const Front& path,label i,label left,label right)
        :
            stop(path.rows[i]-(path.bridge==i))
        {
            const face& wall=path.column(i).caps.front().ring;
            forAll(wall,k)
            {
                at.push_back(rails.size());
                rails.push_back({k,-1,-1,false});
                if( left && k==path.links[i-1].j )
                    for( label u=left; u-- > 0; ) rails.push_back({k,i-1,u,true});
                if( right && k==path.links[i].i )
                    for( label u=0; u<right; ++u ) rails.push_back({k,i,u,false});
            }
        }

        face ring(const Front& path,label i,label row) const
        {
            const face& old=path.column(i).caps[row].ring;
            face g(rails.size());
            label n=0;
            for( const Rail& r : rails )
            {
                if( r.link<0 ) g[n++]=old[r.corner];
                else
                {
                    const Strip& e=path.links[r.link];
                    const Ids& levels=r.reverse ? e.levelsB : e.levelsA;
                    // The lid above a bridge keeps only its longer seam.
                    if( row>stop && size_t(row)==levels.size() ) continue;
                    g[n++]=railNode(e,levels[row],r.slot);
                }
            }
            if( n!=g.size() ) g.setSize(n);
            return g;
        }

        Ids leg(const Front& path,label i,label k,label row) const
        {
            const Rail& r=rails[k];
            if( r.link<0 ) return path.column(i).bands[row].rails[r.corner];
            const Strip& e=path.links[r.link];
            const Ids& levels=r.reverse ? e.levelsB : e.levelsA;
            Ids result;
            for( label j=levels[row]; j<=levels[row+1]; ++j )
                result.push_back(railNode(e,j,r.slot));
            return result;
        }
    };

    struct Choice { label split; Cut cut; };
    using Routes=std::vector<std::vector<std::vector<Choice>>>;

    // Test the actual area of each child. A previously unmeasured
    // chord may not use a cached zero distance from a different layout.
    void wallChoices
    (
        const Front& path,label i,const Split* left,const Split* right,
        label split,std::vector<Choice>& out
    )
    {
        const label wall=path.walls[i];
        const Ids& region=regions_[i ? path.links[i-1].otherPatch : path.links.front().patch];
        const scalar area=mag(faces_[wall].area(points_));
        const vector normal=faces_[wall].normal(points_);
        const label nl=left ? left->size : 0, nr=right ? right->size : 0;
        FrontRing frame(path,i,nl,nr);
        for( label u=0; u<nl; ++u )
            pts_[railNode(path.links[i-1],0,u)]=left->nodes[u].wall;
        for( label u=0; u<nr; ++u )
            pts_[railNode(path.links[i],0,u)]=right->nodes[u].wall;
        const face ring=frame.ring(path,i,0);
        const label n=ring.size();
        std::vector<scalar> rim(n);
        forAll(ring,k)
        {
            const point x=0.5*(pts_[ring[k]]+pts_[ring.nextLabel(k)]);
            rim[k]=wallDistance2(region,x);
            if( !(rim[k]<=0.0025*1.02*area) ) return;
        }
        auto fits=[&](Cut chord)
        {
            scalar sum=0;
            const scalar d=chord.a<0 ? 0 : wallDistance2
            (
                region,0.5*(pts_[ring[chord.a]]+pts_[ring[chord.b]])
            );
            for( label u=0; u<chord.width(); ++u )
            {
                const face part=chord.part(ring,u);
                const vector av=part.area(points_);
                const scalar size=mag(av);
                if( !(size>0.08*area && (av&normal)>0.90*size) ) return;
                const scalar limit=0.0025*size;
                if( !(d<=limit) ) return;
                forAll(ring,k)
                    if( chord.sector(k)==u && !(rim[k]<=limit) ) return;
                if( !(wallDistance2(region,part.centre(points_))<=limit) ) return;
                sum+=size;
            }
            if( mag(sum-area)<=0.02*area ) out.push_back({split,chord});
        };
        const bool damaged=bad_.found(wall);
        if( !damaged ) fits(Cut());
        for( label a=0; a<n; ++a ) for( label b=a+2; b<n; ++b )
        {
            if( !a && b==n-1 ) continue;
            if( frame.rails[a].link<0 && frame.rails[b].link<0 ) continue;
            fits(Cut{a,b});
        }
        if( damaged ) fits(Cut());
    }

    // Eliminate incompatible pairs of edge choices backwards. Only
    // positions with a feasible continuation into the last column
    // survive. Work is quadratic per wall, not exponential in length.
    bool surfaceRoutes(Front& path,const std::vector<Options>& choices,Routes& routes)
    {
        const label m=path.links.size();
        routes.resize(m+1);
        for( label i=m; i>=0; --i )
        {
            const label nl=i ? choices[i-1].size() : 1;
            const label nr=i<m ? choices[i].size() : 1;
            routes[i].resize(nl);
            bool any=false;
            for( label a=0; a<nl; ++a )
            for( label b=0; b<nr; ++b )
            {
                if( i<m && routes[i+1][b].empty() ) continue;
                auto& options=routes[i][a];
                wallChoices(path,i,i ? &choices[i-1][a] : nullptr,
                    i<m ? &choices[i][b] : nullptr,b,options);
                any|=!options.empty();
            }
            if( !any ) return false;
        }
        return true;
    }

    // Keep the displacement through the first complete row on both
    // sides. Fade it to zero at the intact transition. Several panels
    // may meet one band on the coarser side.
    struct Receiver
    {
        label link=-1, cut=-1;
        bool first=false;
    };

    // When a single cell spans an entire seam there is no room to
    // return the displacement to zero. Try a genuine upper child at
    // an existing panel break. Do not use the shorter hold unless the
    // split is actually built and passes the checks for both cells.
    bool growRails(Front& path,label link,const Split& split,label profile,Receiver& receiver)
    {
        const Strip& e=path.links[link];
        const label m=e.panels.size();
        label hold=Foam::max(e.levelsA[1],e.levelsB[1]);
        scalar room=m==hold ? 0.2*e.h[1] : 0.75*(e.h[m]-e.h[hold]);
        const bool first=!link && e.levelsA[1]==m;
        const bool last=link+1==label(path.links.size()) && e.levelsB[1]==m;
        if( m==hold && first!=last && receiver.link<0 )
        {
            const label shortest=first ? e.levelsB[1] : e.levelsA[1];
            const face& ring=e.a.caps.front().ring;
            scalar required=0;
            for( label j=0; j<split.size; ++j )
            {
                const RailPoint& p=split.nodes[j];
                const vector move=p.wall-((1-p.t)*pts_[ring[e.i]]+p.t*pts_[ring.nextLabel(e.i)]);
                for( const face* f : {&ring,&e.b.caps.front().ring} )
                    required=Foam::max(required,mag(move&f->normal(points_)));
            }
            if( required>room )
            {
                for( label k=m-1; k>=shortest; --k )
                {
                    const scalar available=0.75*(e.h[m]-e.h[k]);
                    if( required>available ) continue;
                    receiver={link,k,first};
                    ++path.receiverTrials;
                    hold=k;
                    room=available;
                    break;
                }
            }
        }
        const face& wall=e.a.caps.front().ring;
        for( label j=0; j<split.size; ++j )
        {
            const RailPoint& p=split.nodes[j];
            const point base=(1-p.t)*pts_[wall[e.i]]+p.t*pts_[wall.nextLabel(e.i)];
            const vector delta=p.wall-base;
            for( const face* f : {&wall,&e.b.caps.front().ring} )
            {
                const scalar shift=mag(delta&f->normal(points_));
                if( !(shift<=room) )
                {
                    if( !path.railRoom )
                    {
                        path.railWall=footprint(e.a);
                        path.railHold=hold;
                        path.railPanels=m;
                        path.railShift=shift;
                        path.railLimit=room;
                    }
                    ++path.railRoom;
                    return false;
                }
            }
            pts_[railNode(e,0,j)]=p.wall;
            for( label k=1; k<=m; ++k )
            {
                const Panel& side=e.panels[k-1];
                const point x=(1-p.t)*pts_[side.x.back()]+p.t*pts_[side.y.back()];
                scalar w=k==m ? 0 : k<=hold ? 1 : (e.h[m]-e.h[k])/(e.h[m]-e.h[hold]);
                if( profile==1 ) w*=w;
                if( profile==2 ) w=w*(2-w);
                pts_[railNode(e,k,j)]=x+w*delta;
            }
        }
        return true;
    }

    bool makeFrontColumn
    (
        const Front& path,label i,const FrontRing& frame,StripSide& side
    )
    {
        Trial& t=side.mesh;
        const Stack& s=path.column(i);
        const Strip* left=i ? &path.links[i-1] : nullptr;
        const Strip* right=i<label(path.links.size()) ? &path.links[i] : nullptr;
        const label m=path.rows[i],w=frame.cut.width();
        t.width=w;
        for( label k=0; k<=m; ++k )
        {
            const Cap& cap=s.caps[k];
            const face ring=frame.ring(path,i,k);
            const vector axis=cap.ring.normal(points_);
            const scalar area=mag(cap.ring.area(points_));
            const label pieces=k>frame.stop ? 1 : w;
            if( cap.hub>=0 )
            {
                if( pieces>label(cap.source.size()) ) return false;
                t.replacesHubs=true;
                t.retired.insert(t.retired.end(),cap.source.begin()+pieces,cap.source.end());
            }
            for( label u=0; u<pieces; ++u )
            {
                face part=pieces==1 ? ring : frame.cut.part(ring,u);
                const vector av=part.area(points_);
                const scalar size=mag(av);
                if( !(size>0.08*area && (av&axis)>0.90*size) ) return false;
                const label src=cap.source[cap.hub>=0 ? u : 0];
                const label slot=frame.slot(k,u);
                if( k>=frame.stop )
                {
                    part.flip();
                    t.add(std::move(part),frame.slot(k-1,u),slot,-1,src);
                    continue;
                }
                const label c=s.bands[k].cell;
                t.slot(c);
                side.share.push_back(oldCell(c).v*size/area);
                t.add(std::move(part),slot,k ? slot-w : -1,-1,src);
            }
            if( k==m ) break;
            const Band& band=s.bands[k];
            if( k==frame.stop )
            {
                // Replace this band by a single polyhedron. Its lower
                // cap receives every sector, its upper cap is whole.
                // Only the longer seam still needs subdivided panels.
                t.slot(band.cell);
                side.share.push_back(oldCell(band.cell).v);
            }
            for( label j=0; j<label(band.sides.size()); ++j )
            {
                if( left && j==left->j && size_t(k+1)<left->levelsB.size() ) continue;
                if( right && j==right->i && size_t(k+1)<right->levelsA.size() ) continue;
                const label slot=frame.slot(k,frame.cut.sector(frame.at[j]));
                for( label f : band.sides[j] )
                {
                    // sewFront inserts the ending rail points in the
                    // first panel only. Retain any other original tiles.
                    if( (left && f==left->common) || (right && f==right->common) ) continue;
                    t.add(outward(f,band.cell),slot,-1,across(f,band.cell),f);
                }
            }
            if( w==2 && k<frame.stop )
            {
                const Ids low=frame.leg(path,i,frame.cut.a,k);
                const Ids high=frame.leg(path,i,frame.cut.b,k);
                face divider(low.size()+high.size());
                auto it=std::copy(high.begin(),high.end(),divider.begin());
                std::reverse_copy(low.begin(),low.end(),it);
                t.add(std::move(divider),k*w,k*w+1,-1,-1);
            }
        }
        const label c=s.bands[m].cell;
        t.slot(c);
        side.share.push_back(oldCell(c).v);
        const Ids& lid=s.caps[m].source;
        for( label h : cells_[c] )
        {
            if( (left && h==left->common) || (right && h==right->common)
             || std::find(lid.begin(),lid.end(),h)!=lid.end() ) continue;
            t.add(outward(h,c),frame.slot(m),-1,across(h,c),h);
        }
        return true;
    }

    // A double insertion replaces a common panel with three panels.
    // Both sides use the same rail labels. The last unsplit panel gets
    // the new vertices in its own directed edge order.
    bool sewFront
    (
        const Strip& e,label count,const FrontRing& a,const FrontRing& b,
        label startA,label startB,Trial& t
    )
    {
        const label m=e.panels.size();
        for( label k=0; k<m; ++k )
        {
            const Panel& panel=e.panels[k];
            for( label j=0; j<=count; ++j )
            {
                face g((j ? 2 : panel.x.size())+(j<count ? 2 : panel.y.size()));
                label n=0;
                if( !j ) for( label v : panel.x ) g[n++]=v;
                else
                {
                    g[n++]=railNode(e,k,j-1);
                    g[n++]=railNode(e,k+1,j-1);
                }
                if( j<count )
                {
                    g[n++]=railNode(e,k+1,j);
                    g[n++]=railNode(e,k,j);
                }
                else std::reverse_copy(panel.y.begin(),panel.y.end(),g.begin()+n);
                const label u=startA+a.slot(panel.a,a.cut.sector(a.at[e.i]+j));
                const label v=startB+b.slot(panel.b,b.cut.sector(b.at[e.j]+count-j));
                t.add(std::move(g),u,v,-1,panel.source);
            }
        }
        const face& lid=e.a.caps.back().ring;
        const label x=lid[e.i],y=lid.nextLabel(e.i);
        const face old=outward(e.common,e.a.bands.back().cell);
        face next(old.size()+count);
        label n=0;
        forAll(old,j)
        {
            next[n++]=old[j];
            if( edgeKey(old[j],old.nextLabel(j))!=edgeKey(x,y) ) continue;
            if( j+1!=n ) return false;
            for( label u=0; u<count; ++u )
                next[n++]=railNode(e,m,old[j]==x ? u : count-1-u);
        }
        if( n!=next.size() ) return false;
        t.add(std::move(next),startA+a.slot(e.levelsA.size()-1),
            startB+b.slot(e.levelsB.size()-1),-1,e.common);
        return true;
    }

    // The closing surface is a fan from the original edge midpoint.
    // This choice is symmetric under reversal even with two inserts
    // off the old chord. Integrate once and use opposite orientations.
    void closeFront(const Strip& e,label count,WallSweep& sweep) const
    {
        const face& wall=e.a.caps.front().ring;
        const point& x=pts_[wall[e.i]];
        const point& y=pts_[wall.nextLabel(e.i)];
        const vector ref=(x+y)*0.5-sweep.origin;
        vector prev=x-sweep.origin;
        scalar flux=0;
        for( label j=0; j<=count; ++j )
        {
            const vector next=(j<count ? pts_[railNode(e,0,j)] : y)-sweep.origin;
            flux+=(ref&(prev^next))/6;
            prev=next;
        }
        sweep.closure[footprint(e.a)]-=flux;
        sweep.closure[footprint(e.b)]+=flux;
    }

    rejection rebuildFront
    (
        Front& path,const std::vector<const Split*>& split,
        const std::vector<Cut>& cuts,label profile,Trial& trial
    )
    {
        const label m=path.links.size();
        Receiver receiver;
        for( label i=0; i<m; ++i )
            if( !growRails(path,i,*split[i],profile,receiver) ) return depth;
        std::vector<FrontRing> frames;
        std::vector<StripSide> columns(m+1);
        WallSweep sweep;
        sweep.origin=pts_[railNode(path.links.front(),0,0)];
        Ids start;
        for( label i=0; i<=m; ++i )
        {
            frames.emplace_back(path,i,i ? split[i-1]->size : 0,i<m ? split[i]->size : 0);
            frames.back().cut=cuts[i];
            StripSide& side=columns[i];
            if( !makeFrontColumn(path,i,frames.back(),side) ) return surface;
            start.push_back(trial.parent.size());
            sweep.transitions.push_back(side.mesh.parent.back());
            if( i==path.bridge )
                sweep.transitions.push_back(path.column(i).bands[frames.back().stop].cell);
            if( !i ) trial=std::move(side.mesh);
            else
            {
                trial.retired.insert(trial.retired.end(),
                    side.mesh.retired.begin(),side.mesh.retired.end());
                if( !stitch(trial,side.mesh,false) ) return shellError;
                const Strip& edge=path.links[i-1];
                const label n=split[i-1]->size;
                if( !sewFront(edge,n,frames[i-1],frames[i],start[i-1],start[i],trial) )
                    return shellError;
                closeFront(edge,n,sweep);
            }
        }
        std::vector<Edge> halves;
        if( receiver.link>=0 )
        {
            const auto& seam=path.links[receiver.link];
            const Stack& tall=receiver.first ? seam.a : seam.b;
            const label c=tall.bands.front().cell;
            const face& floor=tall.caps.front().ring;
            const face& top=tall.caps[1].ring;
            const point origin=floor.centre(points_);
            const vector axis=-floor.normal(points_);
            const scalar height=(top.centre(points_)-origin)&axis;
            if( !(height>VSMALL) ) return shellError;
            const scalar at=height*seam.h[receiver.cut]/seam.h.back();
            const label end=trial.parent.size();
            for( label slot=0; slot<end; ++slot ) if( trial.parent[slot]==c )
            {
                bool low=false, high=false;
                for( const Piece& p:trial.pieces ) if( p.a==slot || p.b==slot )
                {
                    low|=p.original==seam.panels[receiver.cut-1].source;
                    high|=p.original==seam.panels[receiver.cut].source;
                }
                if( !low && !high ) continue;
                if( !low || !high ) return shellError;
                auto upper=[&](const Piece& p)
                {
                    if( p.original==footprint(tall) ) return false;
                    for( label h:tall.caps[1].source ) if( p.original==h ) return true;
                    for( label k=0; k<label(seam.panels.size()); ++k )
                        if( p.original==seam.panels[k].source ) return k>=receiver.cut;
                    return ((p.g.centre(points_)-origin)&axis)>at;
                };
                const label added=divideReceiver(trial,slot,points_,upper);
                if( added<0 ) return shellError;
                halves.emplace_back(slot,added);
            }
            if( halves.empty() ) return shellError;
            ++path.receiverClosed;
        }
        const rejection result=check(trial,Stack(),path.repaired,0,true,
            nullptr,nullptr,-1,-1,-1,-1,nullptr,&sweep);
        // This check uses an empty axial stack and no sibling. The
        // only depth exits here are the two wall checks for a refill.
        if( result==depth )
        {
            if( sweep.outsideFootprint ) ++path.outsideFootprint;
            else if( ++path.wallSpacing==1 )
            {
                path.proposedSpacing=sweep.proposedSpacing;
                path.originalSpacing=sweep.originalSpacing;
            }
        }
        if( result!=ok ) return result;
        size_t k=0;
        for( label i=0; i<=m; ++i )
        {
            const auto& share=columns[i].share;
            const size_t transition=frames[i].slot(frames[i].stop);
            for( size_t j=0; j<share.size(); ++j )
            {
                scalar v=trial.cells[k].v;
                for( const Edge& pair:halves ) if( pair.first==label(k) )
                {
                    const scalar other=trial.cells[pair.second].v;
                    if( !(Foam::min(v,other)>0.05*(v+other)) )
                    {
                        if( ++path.childVolume==1 ) path.childRatio=Foam::min(v,other)/(v+other);
                        return depth;
                    }
                    v+=other;
                }
                ++k;
                const scalar ratio=v/share[j];
                if( !(ratio>0.25 && ratio<3) || (j>=transition && mag(ratio-1)>0.1) )
                {
                    if( j>=transition )
                    {
                        if( ++path.transitionVolume==1 ) path.transitionRatio=ratio;
                    }
                    else if( ++path.childVolume==1 ) path.childRatio=ratio;
                    return depth;
                }
            }
        }
        if( !halves.empty() ) ++path.receiverWins;
        return ok;
    }

    void evaluateFront(Front& path)
    {
        # ifdef USE_OMP
        path.team=omp_get_num_threads();
        # endif
        const label m=path.links.size();
        // Never spend a dense projection search on a footprint whose
        // unchanged perimeter already rules out every child layout.
        for( label i=0; i<=m; ++i )
        {
            const Ids& region=regions_[i ? path.links[i-1].otherPatch : path.links.front().patch];
            const face& rim=path.column(i).caps.front().ring;
            const scalar bound=0.0025*1.02*mag(rim.area(points_));
            forAll(rim,k)
            {
                if( (i && path.links[i-1].j==k) || (i<m && path.links[i].i==k) ) continue;
                const point x=0.5*(pts_[rim[k]]+pts_[rim.nextLabel(k)]);
                if( !(wallDistance2(region,x)<=bound) ) { path.reject(surface); return; }
            }
        }
        std::vector<Options> choices(m);
        for( label i=0; i<m; ++i )
        {
            auto& e=path.links[i];
            const face& a=e.a.caps.front().ring;
            const point mid=0.5*(pts_[a[e.i]]+pts_[a.nextLabel(e.i)]);
            const scalar area=Foam::min(mag(a.area(points_)),mag(e.b.caps.front().ring.area(points_)));
            const Ids& region=regions_[e.patch];
            const bool dense=wallDistance2(region,mid)>0.0025*area;
            choices[i]=edgeOptions(e,region,dense);
            if( choices[i].empty() ) { path.reject(surface); return; }
        }
        Routes routes;
        if( !surfaceRoutes(path,choices,routes) ) { path.reject(surface); return; }
        path.fitted=1;
        const label full=path.rows.front();
        // Sample complete, compatible routes only. The sequence depends
        // on the layout indices, never the worker number or queue order.
        for( label target : {full,(full+1)/2,label(2)} )
        {
            if( path.heights )
            {
                if( path.bridge>=0 ) break;
                if( target>=path.rows.front() || target<2 ) continue;
                if( !frontRows(path,target) ) break;
            }
            for( label k=0; k<m; ++k )
                endAt(path.links[k],path.rows[k]-(k==path.bridge && path.rightShort));
            ++path.heights;
            const label budget=(m>2 ? 48 : 16)/(path.heights==1 ? 1 : 2);
            std::set<Ids> tried;
            for( label trial=0; trial<2*budget && label(tried.size())<budget; ++trial )
            {
                std::vector<const Split*> split;
                std::vector<Cut> cuts;
                label prev=0,doubles=0;
                unsigned pos=unsigned(trial);
                Ids key;
                for( label i=0; i<=m; ++i )
                {
                    const auto& options=routes[i][prev];
                    label ix=pos%options.size();
                    // Start with coherent runs. An alternating saddle
                    // needs every intermediate chord simultaneously.
                    if( trial<4 )
                    {
                        const bool pair=(m<3 && path.bridge<0) || trial>=2;
                        const bool connect=i>0 && i<m && trial%2;
                        label best=100000;
                        for( label h=0; h<label(options.size()); ++h )
                        {
                            const auto& o=options[h];
                            label score=o.split;
                            if( i<m && (choices[i][o.split].size==2)!=pair ) score+=100;
                            if( connect )
                            {
                                const FrontRing frame(path,i,split.back()->size,choices[i][o.split].size);
                                const auto& rails=frame.rails;
                                if( o.cut.a<0 || rails[o.cut.a].link<0 || rails[o.cut.b].link<0
                                 || rails[o.cut.a].link==rails[o.cut.b].link ) score+=50;
                            }
                            else if( o.cut.a>=0 && !bad_.found(path.walls[i]) ) score+=25;
                            if( score<best ) { ix=h; best=score; }
                        }
                    }
                    pos=pos*1664525u+1013904223u;
                    const auto& c=options[ix];
                    prev=c.split;
                    key.push_back(ix);
                    cuts.push_back(c.cut);
                    if( i==m ) break;
                    split.push_back(&choices[i][prev]);
                    if( split.back()->size==2 ) ++doubles;
                }
                // Single-point pairs and three-column chains have
                // already been evaluated by the less expensive stages.
                if( m<3 && !doubles && path.bridge<0 ) continue;
                const label profile=trial%3;
                key.push_back(profile);
                if( !tried.insert(key).second ) continue;
                Trial t;
                if( doubles ) ++path.doubleTrials;
                const rejection reason=rebuildFront(path,split,cuts,profile,t);
                if( reason==ok )
                {
                    ++path.attempts;
                    path.doubles=doubles;
                    path.winner=std::move(t);
                    return;
                }
                path.reject(reason);
            }
        }
        if( !path.attempts ) path.reject(surface);
    }

    void publishFront(Front& path,label base,label& used,label* rejected,bool trace)
    {
        Trial& t=path.winner;
        stats_.frontWorkers=Foam::max(stats_.frontWorkers,path.team);
        for( label i=0; i<label(path.walls.size()); ++i )
            for( label k=0; k<=path.rows[i]; ++k )
                if( fixed_.found(path.column(i).bands[k].cell) ) return;
        if( extraCells_>=150000 ) return;
        ++stats_.frontCandidates;
        stats_.frontMaxColumns=Foam::max(stats_.frontMaxColumns,label(path.walls.size()));
        stats_.frontTrials+=path.attempts;
        stats_.volumeTrials+=path.attempts;
        stats_.frontDoubleTrials+=path.doubleTrials;
        stats_.frontSurfaceFits+=path.fitted;
        for( label r=1; r<nReasons; ++r )
        {
            rejected[r]+=path.rejected[r];
            if( r==surface ) stats_.frontRejectSurface+=path.rejected[r];
            else stats_.frontRejectCells+=path.rejected[r];
        }
        if( trace )
        {
            for( const auto& stop : path.stops ) if( stop.reason )
                Info<< "Blocked wall link at " << faces_[stop.wall].centre(points_)
                    << " wall " << stop.wall << " edge " << stop.side << " reason "
                    << stop.reason << endl;
            Info<< "Variable front at " << faces_[path.walls.front()].centre(points_)
                << " columns " << label(path.walls.size()) << " walls";
            for( label f : path.walls ) Info<< ' ' << f;
            Info<< " rows";
            for( label n : path.rows ) Info<< ' ' << n;
            Info<< " fit " << path.fitted << " heights " << path.heights
                << " attempts " << path.attempts << " doubleTrials " << path.doubleTrials
                << " surface " << path.rejected[surface] << " shell " << path.rejected[shellError]
                << " volume " << path.rejected[volumeError] << " invalid " << path.rejected[invalid]
                << " tets " << path.rejected[faceTet] << " weight " << path.rejected[weight]
                << " angle " << path.rejected[angle] << " skew " << path.rejected[skew]
                << " spacing " << path.rejected[depth] << " doubles " << path.doubles
                << " accepted " << label(!t.parent.empty());
            if( path.receiverTrials )
                Info<< " receiverTrials " << path.receiverTrials << " closed " << path.receiverClosed
                    << " receiverWins " << path.receiverWins;
            if( path.rejected[depth] )
                Info<< " railRoom " << path.railRoom
                    << " outsideFootprint " << path.outsideFootprint
                    << " wallSpacing " << path.wallSpacing
                    << " childVolume " << path.childVolume
                    << " transitionVolume " << path.transitionVolume;
            if( path.railRoom )
                Info<< " firstRailWall " << path.railWall << " hold " << path.railHold
                    << " panels " << path.railPanels << " shift " << path.railShift
                    << " limit " << path.railLimit;
            if( path.wallSpacing )
                Info<< " firstWallSpacing " << path.proposedSpacing
                    << " original " << path.originalSpacing;
            if( path.childVolume ) Info<< " firstChildRatio " << path.childRatio;
            if( path.transitionVolume ) Info<< " firstTransitionRatio " << path.transitionRatio;
            for( const auto& e : path.links )
                if( e.a.bands.back().sides.empty() || e.b.bands.back().sides.empty() )
                    Info<< " coreStop " << e.common;
            if( path.bridge>=0 )
                Info<< " transition " << path.walls[path.bridge]
                    << " left " << path.rows[path.bridge]-!path.rightShort
                    << " right " << path.rows[path.bridge]-path.rightShort;
            Info<< endl;
        }
        if( t.parent.empty() ) return;
        // Compact in ascending label order. Writing a later label first
        // could overwrite another live point in this same scratch slice.
        Ids address(path.count,-1);
        for( const Piece& p : t.pieces ) for( label v : p.g )
            if( v>=base ) address[v-path.start]=0;
        for( label i=0; i<path.count; ++i ) if( address[i]>=0 )
        {
            pts_[used]=pts_[path.start+i];
            address[i]=used++;
        }
        for( Piece& p : t.pieces ) for( label& v : p.g )
            if( v>=base ) v=address[v-path.start];
        for( label c : t.parent ) fixed_.insert(c);
        for( const Piece& p : t.pieces ) if( p.external>=0 ) fixed_.insert(p.external);
        prune_|=t.replacesHubs;
        const label children=t.parent.size()-path.walls.size();
        extraCells_+=children;
        for( label n : path.rows ) extraCells_-=n;
        for( const auto& e:path.links ) if( e.crossesPatch() ) { ++seamWins_; break; }
        ++stats_.frontRepairs;
        stats_.frontColumns+=path.walls.size();
        if( path.doubles ) ++stats_.frontDoubleRepairs;
        stats_.frontRepairedFaces+=path.repaired;
        ++stats_.volumeRepairs;
        stats_.volumeFaces+=path.repaired;
        stats_.volumeCells+=children;
        accepted_.push_back(std::move(t));
    }

    void runFrontBatch(std::vector<Front>& jobs,label* rejected,bool trace)
    {
        const label n=jobs.size(),base=pts_.size();
        if( !n ) return;
        label end=base;
        for( auto& path : jobs )
        {
            path.start=end;
            for( Strip& e : path.links )
            {
                e.start=end;
                end+=2*(e.panels.size()+1);
            }
            path.count=end-path.start;
        }
        pts_.setSize(end);
        # ifdef USE_OMP
        const int nt=Foam::max(1,Foam::min(int(n),threadBudget::requested()));
        # pragma omp parallel for num_threads(nt) schedule(dynamic,1) if(n>=4)
        # endif
        for( label i=0; i<n; ++i ) evaluateFront(jobs[i]);
        label used=base;
        for( auto& path : jobs ) publishFront(path,base,used,rejected,trace);
        pts_.setSize(used);
        jobs.clear();
    }

    // A failed cap can already be traced in regenerate(). A failed
    // side, however, leads tangentially along the layer. Walk the other
    // faces of its incident cells to look for a wall in the normal
    // direction. Only add seeds to the final, bounded front search.
    void buriedSeeds(const labelList& damage,Ids& seeds,int workers)
    {
        std::set<label> probes;
        for( label f : damage )
        {
            if( nei_[f]<0 ) continue;
            for( label c : {own_[f],nei_[f]} )
            {
                if( fixed_.found(c) ) continue;
                bool boundary=false;
                for( label h : cells_[c] )
                    if( nei_[h]<0 ) { boundary=true; break; }
                if( boundary ) continue;
                for( label h : cells_[c] )
                    if( h!=f && faces_[h].size()>=3 && faces_[h].size()<=12 )
                        probes.insert(h);
            }
            if( probes.size()>=16384 ) break;
        }
        if( probes.empty() ) return;
        Ids search(probes.begin(),probes.end());
        std::vector<Ids> hits(search.size());
        const label n=search.size();
        # ifdef USE_OMP
        const int nt=Foam::min(int(n),workers);
        # pragma omp parallel num_threads(nt) if(n>=4)
        # endif
        {
            Cache& cache=scratch();
            cache.cells.clear(); cache.faces.clear();
            # ifdef USE_OMP
            # pragma omp for schedule(dynamic,8)
            # endif
            for( label i=0; i<n; ++i )
            {
                Stack path;
                if( !discover(search[i],path,true) ) continue;
                for( const Cap* end : {&path.caps.front(),&path.caps.back()} )
                    for( label h : end->source )
                        if( nei_[h]<0 && !fixed_.found(own_[h]) ) hits[i].push_back(h);
            }
        }
        std::set<label> known(seeds.begin(),seeds.end());
        for( const auto& group : hits ) for( label h : group )
            if( known.insert(h).second ) seeds.push_back(h);
    }

    void variableFronts(const labelList& sites,const labelList& damage,label* rejected)
    {
        scopeTimer timer("cartesianMeshGenerator::variableFronts");
        const bool trace=std::getenv("CFMESH_TRACE_STACKS")!=nullptr;
        Ids seeds;
        for( bool direct : {true,false} ) for( label f : sites )
            if( nei_[f]<0 && bad_.found(f)==direct && !fixed_.found(own_[f])
             && faces_[f].size()>=3 && faces_[f].size()<=12 ) seeds.push_back(f);
        const int workers=Foam::max(1,threadBudget::requested());
        scratch_.resize(workers);
        buriedSeeds(damage,seeds,workers);
        std::set<Ids> seen;
        std::vector<Front> jobs;
        label longLeft=1024, shortLeft=1024;
        for( size_t start=0; start<seeds.size() && (longLeft || shortLeft)
              && extraCells_<150000; start+=128 )
        {
            const label n=std::min(size_t(128),seeds.size()-start);
            std::vector<std::vector<Front>> ready(n);
            # ifdef USE_OMP
            const int nt=Foam::min(int(n),workers);
            # pragma omp parallel num_threads(nt) if(n>=4)
            # endif
            {
                Cache& cache=scratch();
                cache.cells.clear(); cache.faces.clear();
                # ifdef USE_OMP
                # pragma omp for schedule(dynamic,1)
                # endif
                for( label i=0; i<n; ++i ) planFronts(seeds[start+i],ready[i]);
            }
            for( auto& row : ready ) for( auto& path : row )
            {
                label& limit=path.links.size()>2 ? longLeft : shortLeft;
                if( !limit || !seen.insert(path.walls).second ) continue;
                --limit;
                jobs.push_back(std::move(path));
                if( jobs.size()==96 ) runFrontBatch(jobs,rejected,trace);
            }
            runFrontBatch(jobs,rejected,trace);
        }
        scratch_.clear();
        if( stats_.frontCandidates )
            Info<< "Variable wall fronts: " << stats_.frontRepairs << " of "
                << stats_.frontCandidates << " groups, longest " << stats_.frontMaxColumns
                << " columns, " << stats_.frontSurfaceFits << " surface fits, "
                << stats_.frontTrials << " trials, " << stats_.frontDoubleTrials
                << " multi-point, " << stats_.frontRepairedFaces << " cleared, team "
                << stats_.frontWorkers << endl;
    }
