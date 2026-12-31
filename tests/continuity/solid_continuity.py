#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Cast sections through a reference wall set and the written boundary.

Only input triangles and the exported points, faces and boundary are used.
Coordinates in the CSV are in input units. The basis is (station, ray, slice).
Run with --help. No OpenFOAM installation or mesher sources are required.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import argparse, csv, hashlib, json, re, sys
from pathlib import Path
import numpy as np
import vtk
from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray, vtk_to_numpy
vtk.vtkSMPTools.Initialize(1)

def read_surface(path):
    """ASCII FMS or multi-solid ASCII STL. Preserve patch labels."""
    s=path.read_text()
    if path.suffix.lower()=='.fms':
        s=re.sub(r'//[^\n]*|/\*.*?\*/','',s,flags=re.S)
        h=re.match(r'\s*(\d+)\s*\(([^()]*)\)\s*(\d+)\s*\(',s)
        if not h: raise ValueError('expected FMS patch and point counts')
        names=h[2].split()[::2]
        a=h.end()
        h2=re.search(r'\)\s*(\d+)\s*\(\s*\(\s*\(',s[a:])
        pts=np.fromstring(s[a:a+h2.start()].replace('(',' ').replace(')',' '),sep=' ').reshape(-1,3)
        tris=np.array(re.findall(r'\(\s*\(\s*(\d+)\s+(\d+)\s+(\d+)\s*\)\s*(\d+)\s*\)',s[a+h2.start():]),dtype=np.int64)
        if len(names)!=int(h[1]) or len(pts)!=int(h[3]) or len(tris)!=int(h2[1]): raise ValueError('inconsistent FMS counts')
        return pts[tris[:,:3]],np.array(names)[tris[:,3]]
    if path.suffix.lower()!='.stl': raise ValueError('expected .fms or ASCII .stl')
    coords=[]; regions=[]
    for name,part in re.findall(r'^[ \t]*solid\s+(\S+)[^\n]*\n(.*?)^[ \t]*endsolid',s,re.M|re.S|re.I):
        v=re.findall(r'\bvertex\s+([^\s]+)\s+([^\s]+)\s+([^\s]+)',part,re.I)
        if len(v)%3 or len(v)//3!=len(re.findall(r'\bfacet\s+normal',part,re.I)):raise ValueError('inconsistent STL triangle count')
        coords.extend(v);regions.extend([name]*(len(v)//3))
    if not coords: raise ValueError('empty or non-ASCII STL')
    return np.array(coords,dtype=float).reshape(-1,3,3),np.array(regions)

def foam_data(file):
    buf=file.read_bytes()
    h=buf.index(b'}',buf.index(b'FoamFile'))
    head=buf[:h]
    start=re.compile(rb'(\d+)\s*\(').search(buf,h)
    return buf,head,b'binary' in head,int(start[1]),start.end()

def read_boundary(case,method="vtk"):
    root=case/'constant/polyMesh'
    patches=[]
    for k,fields in re.findall(r'([\w.-]+)\s*\{([^{}]*)\}',(root/'boundary').read_text()):
        a=re.search(r'\bstartFace\s+(\d+)',fields); n=re.search(r'\bnFaces\s+(\d+)',fields)
        if a and n and int(n[1]): patches.append((int(a[1]),int(n[1]),k))
    patches.sort()
    first=patches[0][0]; total=sum(n for a,n,k in patches)
    if any(a+n!=b for (a,n,k),(b,_,_) in zip(patches,patches[1:])): raise ValueError('patch ranges are not contiguous')
    b,h,binary,n,start=foam_data(root/'points')
    if binary:
        pts=np.frombuffer(b,('>' if b'MSB' in h else '<')+('f4' if b'scalar=32' in h else 'f8'),3*n,start).reshape(-1,3).astype(float,copy=False)
    else:
        pts=np.fromstring(b[start:b.rindex(b')')].replace(b'(',b' ').replace(b')',b' '),sep=' ').reshape(n,3)
    b,h,binary,n,pos=foam_data(root/'faces')
    dt=np.dtype(('>' if b'MSB' in h else '<')+('i8' if b'label=64' in h else 'i4'))
    if b'faceCompactList' in h:
        if binary:
            o=np.frombuffer(b,dt,n,pos); pos+=n*dt.itemsize
        else:
            stop=b.index(b')',pos)
            o=np.fromstring(b[pos:stop],dtype=np.int64,sep=' ');pos=stop+1
        t=re.compile(rb'(\d+)\s*\(').search(b,pos)
        v=np.frombuffer(b,dt,int(t[1]),t.end()) if binary else np.fromstring(b[t.end():b.index(b')',t.end())],dtype=np.int64,sep=' ')
        v=v[o[first]:]; o=o[first:]-o[first]
    else:
        if n!=first+total:raise ValueError('boundary does not end at the last face')
        # Binary label data can contain parentheses. Skip every face by
        # its size, never by a regex in the binary payload.
        sizes=[]; ids=bytearray()
        for i in range(n):
            l=b.index(b'(',pos)+1; size=int(b[pos:l-1])
            r=l+size*dt.itemsize if binary else b.index(b')',l)
            if b[r]!=41: raise ValueError('malformed face %d'%i)
            if i>=first:
                sizes.append(size)
                if binary: ids.extend(b[l:r])
                else: ids.extend(b[l:r]+b' ')
            pos=r+1
        o=np.r_[0,np.cumsum(sizes)]
        v=np.frombuffer(ids,dt) if binary else np.fromstring(bytes(ids),dtype=np.int64,sep=' ')
    if len(o)!=total+1 or o[-1]!=len(v) or np.any(np.diff(o)<3) or min(v)<0 or max(v)>=len(pts):raise ValueError('invalid boundary list')
    if method in ('centres','means'):
        # Cross-check warped polygons. This is derived from the exported
        # vertices, with no face centres or normals taken from the solver.
        sizes=np.diff(o)
        sel=np.flatnonzero(sizes>3)
        tri=np.flatnonzero(sizes==3)
        labels=np.repeat(sel,sizes[sel])
        a=np.arange(len(labels))+np.repeat(o[sel]-np.cumsum(sizes[sel])+sizes[sel],sizes[sel])
        end=np.where(a+1==o[labels+1],o[labels],a+1)
        p0,p1=pts[v[a]],pts[v[end]]
        base=np.cumsum(sizes[sel])-sizes[sel]
        cen=np.add.reduceat(p0,base,axis=0)/sizes[sel,None]
        if method=='centres':
            c=np.repeat(cen,sizes[sel],axis=0)
            weights=np.linalg.norm(np.cross(p0-c,p1-c),axis=1)
            cen=np.add.reduceat(weights[:,None]*(p0+p1+c)/3,base,axis=0)/np.add.reduceat(weights,base)[:,None]
        coords=np.vstack([pts[v[o[tri,None]+np.arange(3)]],np.stack([p0,p1,np.repeat(cen,sizes[sel],axis=0)],axis=1)])
        who=np.r_[tri,labels]
        regions=np.repeat([k for _,_,k in patches],[m for _,m,k in patches])
        return coords,regions[who],first+who
    # Ear clipping handles concave polygons without extending the face
    # across an exterior region as an unsigned centroid fan could.
    u,inv=np.unique(v,return_inverse=True)
    poly=vtk.vtkPolyData(); points=vtk.vtkPoints()
    points.SetData(numpy_to_vtk(np.ascontiguousarray(pts[u]),deep=1));poly.SetPoints(points)
    cells=vtk.vtkCellArray()
    cells.SetData(numpy_to_vtkIdTypeArray(np.ascontiguousarray(o,np.int64),deep=1),numpy_to_vtkIdTypeArray(np.ascontiguousarray(inv.reshape(-1),np.int64),deep=1))
    poly.SetPolys(cells)
    labels=numpy_to_vtk(np.arange(total,dtype=np.int64),deep=1);labels.SetName('face')
    poly.GetCellData().AddArray(labels)
    tr=vtk.vtkTriangleFilter();tr.SetInputData(poly)
    if hasattr(tr,"SetTolerance"):tr.SetTolerance(0.0)
    tr.Update()
    mesh=tr.GetOutput()
    who=vtk_to_numpy(mesh.GetCellData().GetArray('face'))
    triangles=vtk_to_numpy(mesh.GetPolys().GetConnectivityArray()).reshape(-1,3)
    # VTK can reject a valid, very high aspect ratio polygon or discard
    # an edge as collinear. Restore its complete outline with a local fan.
    # Report affected faces so ambiguous sections can be re-examined.
    missed=np.flatnonzero(np.bincount(who,minlength=total)!=np.diff(o)-2)
    if len(missed):
        print('Boundary triangulation: using centroid fans on',len(missed),'faces. First IDs',list(missed[:5]+first))
    regular=~np.isin(who,missed)
    coords=pts[u[triangles[regular]]]
    who=who[regular]
    if len(missed):
        counts=np.diff(o)[missed]
        f=np.repeat(missed,counts)
        slots=np.arange(len(f))+np.repeat(o[missed]-np.cumsum(counts)+counts,counts)
        nextslot=np.where(slots+1==o[f+1],o[f],slots+1)
        p0,p1=pts[v[slots]],pts[v[nextslot]]
        cen=np.add.reduceat(p0,np.cumsum(counts)-counts,axis=0)/counts[:,None]
        fan=np.stack((p0,p1,np.repeat(cen,counts,axis=0)),axis=1)
        coords=np.vstack([coords,fan]);who=np.r_[who,f]
    if len(np.unique(who))!=total:raise ValueError('lost boundary face')
    regions=np.repeat([k for _,_,k in patches],[m for _,m,k in patches])
    return coords, regions[who],who+first

def valid(tris):
    area=np.linalg.norm(np.cross(tris[:,1]-tris[:,0],tris[:,2]-tris[:,0]),axis=1)
    if not np.all(np.isfinite(area)): raise ValueError('nonfinite triangles')
    return area>0

def segments(t,z):
    # Half-open intervals count the shared diagonal only once.
    i,j=np.where((t[:,:,2]<=z)!=(np.roll(t[:,:,2],-1,axis=1)<=z))
    a,b=t[i,j],t[i,(j+1)%3]
    p=a+(b-a)*((z-a[:,2])/(b[:,2]-a[:,2]))[:,None]
    return p[:,:2].reshape(-1,2,2)

class Sections:
    def __init__(self,t,wall,labels,zs):
        self.t=t; self.wall=wall;self.ids=labels
        self.sign=np.sign(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0])[:,1]).astype(np.int8)
        # Incremental slab index, independent of any grid information.
        start=np.searchsorted(zs,t[:,:,2].min(1))
        stop=np.searchsorted(zs,t[:,:,2].max(1))
        self.bylo=np.argsort(start,kind='stable'); self.byhi=np.argsort(stop,kind='stable')
        self.left=np.r_[0,np.cumsum(np.bincount(start,minlength=len(zs)+1))]
        self.right=np.r_[0,np.cumsum(np.bincount(stop,minlength=len(zs)+1))]
        self.active=set()
    def hits(self,k,z,us):
        self.active.update(self.bylo[self.left[k]:self.left[k+1]].tolist())
        self.active.difference_update(self.byhi[self.right[k]:self.right[k+1]].tolist())
        ix=np.fromiter(self.active,dtype=int)
        lines=segments(self.t[ix],z)
        lo=np.searchsorted(us,lines[:,:,0].min(1));hi=np.searchsorted(us,lines[:,:,0].max(1))
        count=hi-lo
        line=np.repeat(np.arange(len(ix)),count)
        u=np.arange(len(line))+np.repeat(lo-np.cumsum(count)+count,count)
        a,b=lines[line,0],lines[line,1]
        depth=a[:,1]+(us[u]-a[:,0])*(b[:,1]-a[:,1])/(b[:,0]-a[:,0])
        order=np.lexsort((depth,u));u=u[order]; depth=depth[order];idx=ix[line[order]]
        n=np.bincount(u,minlength=len(us))
        starts=np.repeat(np.cumsum(n)-n,n)
        return u,depth,self.wall[idx],self.sign[idx],self.ids[idx],np.arange(len(u))-starts,n

def basis(name,angle):
    a=np.deg2rad(angle); c,s=np.cos(a),np.sin(a)
    frame=np.array([[c,s,0.],[-s,c,0.],[0.,0.,1.]])
    if sorted(name)!=list('xyz'):raise ValueError('frame must permute xyz')
    return frame[:,['xyz'.index(q) for q in name]]

def scan(source,mesh,frame,angle,span,rays,out,section=False,sheet=False,shift=(0,0,0),sweep=0.):
    B=basis(frame,angle);origin=np.asarray(shift)
    # Shear the station coordinate only. In a swept section the last
    # five percent and witness ray must follow each local trailing edge.
    to_world=B.T
    if sweep:
        B[:,0]-=np.tan(np.deg2rad(sweep))*B[:,2]
        to_world=np.linalg.inv(B)
    V=[((t-origin)@B,w,l) for t,w,l in (source,mesh)]
    # Reflections reverse triangle winding. Reorient the transformed
    # triangles so increasing depth keeps the physical normal sign.
    if np.linalg.det(B)<0:
        V=[(t[:,[0,2,1]],w,l) for t,w,l in V]
    b=V[0][0][V[0][1]].reshape(-1,3)
    lo=b.min(0);hi=b.max(0)
    if np.any((hi-lo)[[0,2]]<=0): return dict(frame=frame,skipped='zero projected area')
    zs=lo[2]+(np.arange(span)+.500137)*(hi[2]-lo[2])/span
    us=lo[0]+(np.arange(rays)+.500331)*(hi[0]-lo[0])/rays
    if section:
        # Resolve the final 5% every 25 micrometres per metre of chord.
        # Also test the original 4.70 mm witness at every span station.
        pitch=hi[0]-lo[0]
        us=np.sort(np.r_[us,hi[0]-pitch*((np.arange(2000)+.50019)*.000025),hi[0]-.0047*pitch])
        probe=np.argmin(abs(us-(hi[0]-.0047*pitch)))
    L=len(us);sr,sm=[Sections(*v,zs) for v in V]
    counts=dict(rays=len(zs)*L,reference_intervals=0,reference_odd_rays=0,expected_one_sided=0,missing_sheet=0,odd=0,reversed=0,split=0,missing=0,displaced=0,bounded_missing=0,edge_loss=0,midpoint_outside=0,probe_reference=0,probe_missing=0,probe_two_hits=0)
    sections_failed=set();max_width=0.;samples=[]; outcome=0
    for k,z in enumerate(zs):
        ui,di,wi,si,fi,rank,ni=sr.hits(k,z,us)
        um,dm,wm,sg,fm,order,nm=sm.hits(k,z,us)
        nr=np.bincount(ui[wi],minlength=L)
        nw=np.bincount(um[wm],minlength=L)
        counts['reference_odd_rays']+=int(np.sum(nr%2))
        if sheet:
            use=(nr==1)&(ni==2)
            counts['expected_one_sided']+=int(sum(use))
            lost=use&(nw!=1)
            counts['missing_sheet']+=int(sum(lost))
            if np.any(lost):
                sections_failed.add(k)
            for i in np.flatnonzero(lost):
                t=np.flatnonzero((ui==i)&wi)[0]
                p=origin+np.array([us[i],di[t],z])@to_world
                idx=(um==i)&wm
                extent=float(np.ptp(dm[idx])) if nw[i] else 0.
                out.writerow([frame,k,z,us[i],'sheet',1,nw[i],di[t],di[t],*p,fi[t],fi[t],';'.join(map(str,fm[idx])),i,rank[t],0,extent,0,0,abs(1-nw[i]),';'.join(map(str,dm[idx]))])
            continue
        # The reference encloses fluid. A solid is bounded by the exit
        # from one fluid interval and the entry to the next, both on the
        # selected wall set. Ignore intersections that cross the outer box.
        if len(ui)<2: continue
        j=np.flatnonzero(wi[:-1]&wi[1:]&(ui[:-1]==ui[1:])&(rank[:-1]%2==1)&(ni[ui[:-1]]%2==0)&(di[1:]>di[:-1]))
        if not len(j): continue
        u=ui[j]; a=di[j]; b=di[j+1]; mid=(a+b)/2
        counts['reference_intervals']+=len(u)
        # Read fluid/solid state from the *entire* written boundary. A wall
        # pair bounds solid if the first exits fluid and the next enters it.
        # With no hit at all there is no wall, even though zero is even.
        hull=np.flatnonzero(wm[:-1]&wm[1:]&(um[:-1]==um[1:])&(order[:-1]%2==1)&(dm[1:]>dm[:-1]))
        nseg=np.bincount(um[hull],minlength=L)
        first=np.cumsum(nseg)-nseg
        m=np.repeat(np.arange(len(u)),nseg[u])
        g=hull[np.arange(len(m))+np.repeat(first[u]-np.cumsum(nseg[u])+nseg[u],nseg[u])]
        intersects=(dm[g]<b[m])&(dm[g+1]>a[m])
        m=m[intersects];g=g[intersects]
        mult=np.bincount(m,minlength=len(u))
        inside=np.zeros(len(u),bool)
        inside[m[(dm[g]<mid[m])&(dm[g+1]>mid[m])]]=True
        counts['midpoint_outside']+=int((~inside).sum())
        # An unmatched selected patch where it was paired on input,
        # or an odd full-boundary count, is reported separately.
        odd=(nm[u]%2!=0)|((nr[u]%2==0)&(nw[u]%2!=0))
        rev=np.zeros(len(u),bool)
        rev[m[(sg[g]!=1)|(sg[g+1]!=-1)]]=True
        split=mult>1
        no=(mult==0)&~odd
        missing=no&(nw[u]==0)
        displaced=no&~missing
        # Find interior dropouts bracketed by retained solid on the same
        # continuous run of reference rays, separately for each depth rank.
        bounded=np.zeros(len(u),bool)
        if np.any(no):
            for idx in np.unique(rank[j][no]):
                ii=np.flatnonzero(rank[j]==idx)
                groups=np.split(ii,1+np.where((np.diff(u[ii])!=1)|(a[ii[1:]]>=b[ii[:-1]])|(b[ii[1:]]<=a[ii[:-1]]))[0])
                for run in groups:
                    present=run[mult[run]>0]
                    if len(present)>1: bounded[run[(run>present[0])&(run<present[-1])]]=True
            bounded &= no
        else: bounded[:]=False
        edge=no&~bounded
        fail=odd|split|rev|no|~inside
        if np.any(fail):sections_failed.add(k)
        if section:
            counts['probe_reference']+=int((u==probe).sum())
            counts['probe_missing']+=int(np.sum((u==probe)&missing))
            counts['probe_two_hits']+=int(np.sum((u==probe)&(nw[u]==2)&(mult==1)&~rev&~odd))
        for key,mask in [('odd',odd),('reversed',rev),('split',split),('missing',missing),('displaced',displaced),('bounded_missing',bounded),('edge_loss',edge)]:
            counts[key]+=int(mask.sum())
        if np.any(fail):
            max_width=max(max_width,float((b-a)[fail].max()))
            # Retain the physical dimensions of each anomaly. Include an
            # uncovered midpoint even when the intervals partially overlap.
            # Depth rank distinguishes successive blades on a single ray.
            offset=np.cumsum(mult)-mult
            mesh_start=np.cumsum(nm)-nm
            for i in np.flatnonzero(fail):
                why='+'.join(name for name,v in [('odd',odd),('reversed',rev),('split',split),('missing',missing),('displaced',displaced),('interior',bounded),('silhouette',edge),('midpoint',~inside)] if v[i])
                p=origin+np.array([us[u[i]],mid[i],z])@to_world
                idx=slice(mesh_start[u[i]],mesh_start[u[i]]+nm[u[i]])
                w=wm[idx]
                indices=g[offset[i]:offset[i]+mult[i]]
                lo=np.maximum(a[i],dm[indices])
                hi=np.minimum(b[i],dm[indices+1])
                lost=max(0.,b[i]-a[i]-np.sum(hi-lo))
                gap=max(lo[1:]-hi[:-1],default=0.)
                inverted=np.sum((hi-lo)[(sg[indices]!=1)|(sg[indices+1]!=-1)])
                extra=abs(int(nw[u[i]])-int(nr[u[i]])) if odd[i] else 0
                widths=[max(0.,b[i]-a[i]),lost,gap,inverted,extra]
                row=[frame,k,z,us[u[i]],why,int(nr[u[i]]),int(nw[u[i]]),a[i],b[i],*p,int(fi[j[i]]),int(fi[j[i]+1]),';'.join(map(str,fm[idx][w])),int(u[i]),int(rank[j[i]]),*widths,';'.join(map(str,dm[idx][w]))]
                out.writerow(row)
                if len(samples)<3:samples.append(dict(reason=why,ray_midpoint=p.tolist(),reference_length=float(b[i]-a[i])))
    counts.update(frame=frame,sections=span,sections_with_mismatch=len(sections_failed),max_reference_width_missing=max_width,examples=samples)
    return counts

def digest(p):
    h=hashlib.sha256()
    with p.open('rb') as stream:
        for b in iter(lambda:stream.read(1<<20),b''):h.update(b)
    return h.hexdigest()

def main():
    ap=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('case',type=Path,help='OpenFOAM case containing a constant/polyMesh')
    ap.add_argument('--surface',type=Path,help='original fluid-domain surface, default surfaceFile in system/meshDict')
    ap.add_argument('--walls',nargs='+',required=True,help='selected input wall patch names')
    ap.add_argument('--mesh-walls',nargs='+',help='corresponding output patch names, if different')
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--frame',nargs='+',default=['xyz','yzx','zxy'],help='station, ray and slice axes, e.g. xyz casts along y')
    ap.add_argument('--turn',type=float,default=0.,help='clockwise turn of section, degrees')
    ap.add_argument('--sweep',type=float,default=0.,help='sweep angle, station increases with slice position')
    ap.add_argument('--origin',nargs=3,type=float,default=(0,0,0))
    ap.add_argument('--sections',type=int,default=200)
    ap.add_argument('--rays',type=int,default=600)
    ap.add_argument('--triangulation',choices=['vtk','centres','means'],default='vtk',help='independent polygon interpretation for warped walls')
    ap.add_argument('--airfoil',action='store_true',help='dense last 5 percent chord and extra witness line')
    ap.add_argument('--sheet',action='store_true',help='check just a single wall, no enclosed solid is expected')
    a=ap.parse_args()
    if min(a.sections,a.rays)<1:ap.error('sections and rays must be positive')
    if a.surface is None:
        txt=(a.case/'system/meshDict').read_text()
        a.surface=a.case/re.search(r'(?m)^\s*surfaceFile\s+"?([^";]+)',txt)[1]
    if a.mesh_walls is None:a.mesh_walls=a.walls
    x,r=read_surface(a.surface)
    q=valid(x)
    if not np.all(q): raise ValueError(f'input contains {int(sum(~q))} zero-area triangles')
    p,m,labels=read_boundary(a.case,a.triangulation)
    for asked,have in [(a.walls,r),(a.mesh_walls,m)]:
        diff=set(asked)-set(have)
        if diff: raise ValueError('unknown or empty patches '+str(sorted(diff))+' in '+str(sorted(set(have))))
    selected=np.isin(r,a.walls); written=np.isin(m,a.mesh_walls)
    src=(x,selected,np.arange(len(x)));mesh=(p,written,labels)
    data=dict(case=str(a.case),triangulation=a.triangulation,surface=str(a.surface),reference_sha256=digest(a.surface),input_triangles=len(x),input_selected=int(selected.sum()),input_zero_area=int((~q).sum()),written_triangles=len(p),written_selected=int(written.sum()),written_zero_area=int(sum(~valid(p))),walls=a.walls,mesh_walls=a.mesh_walls,turn=a.turn,origin=a.origin,sheet=a.sheet,sweep=a.sweep,airfoil=a.airfoil,sections=a.sections,rays=a.rays,frames=[])
    a.out.mkdir(parents=True,exist_ok=True)
    with (a.out/'mismatches.csv').open('w',newline='') as f:
        out=csv.writer(f)
        out.writerow(['frame','slice_index','slice','station','kind','wall_hits_source','wall_hits_mesh','reference_from','reference_to','mid_x','mid_y','mid_z','triangle_in','triangle_out','mesh_wall_faces','station_index','depth_rank','reference_width','uncovered','split_gap','reversed_width','hit_difference','mesh_depths'])
        for frame in a.frame:
            t=scan(src,mesh,frame,a.turn,a.sections,a.rays,out,a.airfoil,a.sheet,a.origin,a.sweep)
            data['frames'].append(t)
    measures=['reference_intervals','expected_one_sided','missing_sheet','odd','reversed','split','missing','displaced','bounded_missing','edge_loss','midpoint_outside','probe_reference','probe_missing','probe_two_hits']
    totals={k:sum(b.get(k,0) for b in data['frames']) for k in measures}
    issue=any(totals[k] for k in ['missing_sheet','odd','reversed','split','missing','displaced','midpoint_outside'])
    tested=totals['expected_one_sided' if a.sheet else 'reference_intervals']
    code=2 if not tested or data['written_zero_area'] else int(issue)
    data.update(totals=totals,exit=code)
    with (a.out/'degenerate.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['patch','face','x','y','z','diameter'])
        for i in np.flatnonzero(~valid(p)):
            writer.writerow([m[i],labels[i],*p[i].mean(0),max(np.linalg.norm(p[i]-np.roll(p[i],1,axis=0),axis=1))])
    (a.out/'report.json').write_text(json.dumps(data,indent=2)+'\n')
    print(a.case,code,totals,flush=True)
    return code
if __name__=='__main__':
    sys.exit(main())
