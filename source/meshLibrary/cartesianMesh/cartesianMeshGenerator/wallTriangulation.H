/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/
// Private members of stackRepair. A compact surface proposal is made
// on a worker. Mesh labels and the actual adjacent cells are checked
// again during deterministic publication.
    struct WallTile
    {
        std::vector<face> parts;
        point inner[3];
    };
    struct WallJob
    {
        label seed,patch;
        scalar gap;
        std::vector<WallTile> tiles;
        label layouts=0;
    };

    // Integrate intersections of the input facets with a child's
    // triangular prism. Test the distance at ALL clipped vertices (the
    // extrema on a linear facet), as well as area and named coverage.
    // Refuse competing sheets or a feature passing through a child.
    bool coversTile
    (
        const face& panel,const pointField& x,const Ids& regions,
        const Ids& source,scalar gap
    ) const
    {
        const vector normal=panel.normal(x);
        const scalar area=mag(panel.area(x));
        if( !(area>VSMALL && gap>VSMALL) ) return false;
        const scalar tol=Foam::min(0.05*Foam::sqrt(area),0.5*gap);
        const point centre=panel.centre(x);
        scalar covered=0;
        const triSurf& surf=sourceTree_.surface();
        const auto& points=surf.points();
        vector firstNormal=Zero;
        for( label t:source )
        {
            const auto& tri=surf[t];
            const point& a=points[tri[0]];
            const point& b=points[tri[1]];
            const point& c=points[tri[2]];
            // Clip before testing distances to keep large input triangles
            // from being discarded by their distant corners.
            std::vector<point> polygon{a,b,c};
            forAll(panel,i)
            {
                if( polygon.size()<3 ) break;
                const point& start=x[panel[i]];
                const vector inward=normal^(x[panel.nextLabel(i)]-start);
                std::vector<point> next;
                point u=polygon.back();
                scalar du=(u-start)&inward;
                for( const point& v:polygon )
                {
                    const scalar dv=(v-start)&inward;
                    if( (du<0)!=(dv<0) ) next.push_back(u+(du/(du-dv))*(v-u));
                    if( dv>=0 ) next.push_back(v);
                    u=v; du=dv;
                }
                polygon.swap(next);
            }
            if( polygon.size()<3 ) continue;
            scalar lo=GREAT,hi=-GREAT;
            for( const point& q:polygon )
            {
                const scalar d=(q-centre)&normal;
                lo=Foam::min(lo,d); hi=Foam::max(hi,d);
            }
            if( lo>2*gap || hi< -2*gap ) continue;
            vector av=Zero;
            for( size_t i=1; i+1<polygon.size(); ++i )
                av+=(polygon[i]-polygon[0])^(polygon[i+1]-polygon[0]);
            if( mag(av)<1e-8*area ) continue;
            if( lo< -tol || hi>tol || mag(av&normal)<0.95*mag(av)
             || std::find(regions.begin(),regions.end(),tri.region())==regions.end() )
                return false;
            const vector dir=av/mag(av);
            if( !covered ) firstNormal=dir;
            if( (firstNormal&dir)<0.97 ) return false;
            covered+=0.5*mag(av&normal);
        }
        if( !(mag(covered-area)<0.01*area) ) return false;
        for( label j=-1; j<3; ++j )
        {
            const point q=j<0 ? centre : 0.5*(x[panel[j]]+x[panel.nextLabel(j)]);
            point on=q;
            scalar d;
            if( nearest_.find(regions,q,on,d)<0 || d>sqr(tol) ) return false;
        }
        return true;
    }

    void planWall(WallJob& job) const
    {
        const face& g=faces_[job.seed];
        const Ids& regions=regions_[job.patch];
        const label n=g.size();
        pointField x(n+3);
        face rim(n);
        const point c=g.centre(points_);
        const vector normal=g.normal(points_);
        const scalar area=mag(g.area(points_));
        if( !(area>VSMALL && job.gap>VSMALL) ) return;
        scalar radius=0;
        forAll(g,i)
        {
            rim[i]=i; x[i]=points_[g[i]];
            radius=Foam::max(radius,mag(x[i]-c));
        }
        if( radius>3*Foam::sqrt(area) ) return;
        const vector box=1.1*vector(radius,radius,radius);
        DynList<label> hits;
        sourceTree_.findTrianglesInBox(boundBox(c-box,c+box),hits);
        std::set<label> source;
        forAll(hits,i)
        {
            if( hits[i]>=0 && hits[i]<sourceTree_.surface().size() ) source.insert(hits[i]);
            if( source.size()>256 ) return;
        }
        if( source.empty() ) return;
        const Ids triangles(source.begin(),source.end());
        const vector axis=job.gap*normal;
        independentDivider(rim,x,n,c-axis,c+axis,[&](const std::vector<face>& parts)
        {
            ++job.layouts;
            WallTile tile;
            for( label j=0; j<3; ++j )
            {
                scalar d;
                if( nearest_.find(regions,x[n+j],tile.inner[j],d)<0
                 || !(d<=Foam::min(0.0025*area,0.25*sqr(job.gap))) ) return false;
                x[n+j]=tile.inner[j];
            }
            scalar sum=0;
            for( const face& panel:parts )
            {
                const vector av=panel.area(x);
                const scalar size=mag(av);
                if( size<1e-4*area || (av&normal)<0.9*size
                 || !coversTile(panel,x,regions,triangles,job.gap) ) return false;
                sum+=size;
            }
            if( mag(sum-area)>0.02*area ) return false;
            tile.parts=parts;
            job.tiles.push_back(std::move(tile));
            return job.tiles.size()==3;
        });
    }

    // Sweep exactly the same triangulation through up to two rows.
    // Keep the side rails (including hanging vertices) and rebuild
    // the cell receiving the last cap. For an irregular polyhedron
    // without a matching cap, rebuild just its wall-facing shell.
    rejection sweepTile(const WallJob& job,const WallTile& tile,const Stack& s,label rows)
    {
        const label f=job.seed,n=faces_[f].size(), first=pts_.size();
        Trial t;
        const label count=tile.parts.size();
        const label outer=rows ? across(s.caps[rows].source.front(),s.bands[rows-1].cell)
                               : own_[f];
        if( outer<0 || fixed_.found(outer) ) return shellError;
        const label oldCap=rows ? s.caps[rows].source.front() : f;
        const label top=t.slot(outer);
        for( label h:cells_[outer] ) if( h!=oldCap )
            t.add(outward(h,outer),top,-1,across(h,outer),h);
        const point centre=faces_[f].centre(points_);
        auto id=[&](label k,label v)
        {
            if( v>=n ) return first+3*k+v-n;
            return k ? s.caps[k].ring[v] : faces_[f][v];
        };
        for( label k=0; k<=rows; ++k )
        {
            const vector shift=k ? s.caps[k].ring.centre(points_)-centre : vector(Zero);
            for( const point& q:tile.inner ) pts_.append(q+shift);
        }
        Ids prev(count,-1);
        std::vector<scalar> share(1,0);
        for( label k=0; k<=rows; ++k )
        {
            const label src=k ? s.caps[k].source.front() : f;
            const scalar a=mag(faces_[src].area(points_));
            if( !(a>VSMALL) ) return surface;
            Ids next(count,top);
            for( label j=0; j<count; ++j )
            {
                face cap=tile.parts[j];
                for( label& v:cap ) v=id(k,v);
                if( k<rows )
                {
                    next[j]=t.slot(s.bands[k].cell);
                    share.push_back(oldCell(s.bands[k].cell).v*mag(cap.area(points_))/a);
                }
                t.add(std::move(cap),next[j],prev[j],-1,src);
            }
            if( k==rows ) break;
            const Band& band=s.bands[k];
            std::map<Edge,label> inside;
            for( label j=0; j<count; ++j )
            {
                const face& tri=tile.parts[j];
                forAll(tri,i)
                {
                    const label u=tri[i],v=tri.nextLabel(i);
                    if( u<n && v==(u+1)%n )
                    {
                        for( label h:band.sides[u] )
                            t.add(outward(h,band.cell),next[j],-1,across(h,band.cell),h);
                        continue;
                    }
                    auto other=inside.find({v,u});
                    if( other==inside.end() )
                    {
                        if( !inside.emplace(Edge{u,v},next[j]).second ) return shellError;
                        continue;
                    }
                    // A radial divider can meet a stepped exterior rail.
                    // Traverse that rail in full in the corresponding direction.
                    Ids edge;
                    if( u<n ) edge=band.rails[u];
                    else edge={id(k,u),id(k+1,u)};
                    if( v<n ) edge.insert(edge.end(),band.rails[v].rbegin(),band.rails[v].rend());
                    else { edge.push_back(id(k+1,v)); edge.push_back(id(k,v)); }
                    face side(edge.size());
                    std::copy(edge.begin(),edge.end(),side.begin());
                    t.add(std::move(side),next[j],other->second,-1,-1);
                    inside.erase(other);
                }
            }
            if( !inside.empty() ) return shellError;
            prev.swap(next);
        }
        WallSweep sweep;
        sweep.origin=centre;
        sweep.closure[f]=0;
        if( rows ) sweep.transitions.push_back(outer);
        label repaired=0;
        const rejection reason=check(t,Stack(),repaired,0,true,nullptr,nullptr,
            -1,-1,-1,-1,nullptr,&sweep);
        if( reason!=ok ) return reason;
        for( size_t j=1; j<share.size(); ++j )
            if( !(t.cells[j].v>=0.2*share[j] && t.cells[j].v<=4*share[j]) ) return depth;
        if( rows && mag(t.cells[top].v-oldCell(outer).v)>0.1*oldCell(outer).v )
            return volumeError;
        for( label c:t.parent ) fixed_.insert(c);
        for( const auto& part:t.pieces ) if( part.external>=0 ) fixed_.insert(part.external);
        extraCells_+=rows*(count-1);
        ++stats_.volumeRepairs;
        stats_.volumeCells+=t.parent.size();
        stats_.volumeFaces+=repaired;
        accepted_.push_back(std::move(t));
        return ok;
    }

    void tiledWalls(const labelList& sites,label* rejected)
    {
        scopeTimer timer("cartesianMeshGenerator::tiledWalls");
        std::vector<WallJob> jobs;
        for( label f:sites )
        {
            if( jobs.size()>=2048 ) break;
            if( !bad_.found(f) || nei_[f]>=0 || fixed_.found(own_[f])
             || faces_[f].size()<4 || faces_[f].size()>12 ) continue;
            const label patch=mesh_.faceIsInPatch(f);
            if( patch<0 || regions_[patch].empty() ) continue;
            const auto& type=mesh_.boundaries()[patch].patchType();
            if( type!="wall" && type!="patch" ) continue;
            jobs.push_back({f,patch,oldFace(f).distance,{}});
        }
        const label count=jobs.size();
        if( !count ) return;
        #ifdef USE_OMP
        const int nt=Foam::max(1,Foam::min(int(count),threadBudget::requested()));
        #pragma omp parallel for num_threads(nt) schedule(dynamic,1) if(count>=4)
        #endif
        for( label j=0; j<count; ++j ) planWall(jobs[j]);
        label layouts=0,fit=0,accepted=0,extruded=0;
        for( const auto& job:jobs )
        {
            layouts+=job.layouts;
            if( job.tiles.empty() || fixed_.found(own_[job.seed]) || extraCells_>=150000 ) continue;
            ++fit;
            Stack s;
            label rows=0;
            if( discover(job.seed,s,true) )
                for( const Band& b:s.bands )
                {
                    const Cap& cap=s.caps[rows+1];
                    if( cap.hub>=0 || cap.source.size()!=1
                     || across(cap.source.front(),b.cell)<0 ) break;
                    if( ++rows==2 ) break;
                }
            const label before=pts_.size();
            bool done=false;
            for( label k=rows; k>=0 && !done; --k )
                for( const auto& tile:job.tiles )
                {
                    ++stats_.volumeTrials;
                    const rejection r=sweepTile(job,tile,s,k);
                    if( r==ok ) { ++accepted; extruded+=k>0; done=true; break; }
                    ++rejected[r];
                    pts_.setSize(before);
                }
        }
        Info<< "Wall triangulation: " << count << " sites, " << layouts
            << " layouts, " << fit << " source fits, " << accepted << " accepted, "
            << extruded << " with layer rows" << endl;
    }
