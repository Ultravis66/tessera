#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Known tilted columns with unequal widths, thickness and a distinguishable bulk cell."""
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tools/summary'))
from layer_stack_audit import Mesh, audit, generation, measure, patch_targets, usable_stack
from layer_report import polygon_geometry


def write_list_file(path, kind, values):
    path.write_text(f'FoamFile\n{{\n format ascii; class {kind}; object {path.name};\n}}\n'
                    + str(len(values))+'\n(\n'+'\n'.join(values)+'\n)\n')


def fixture(root, heights, widths, levels):
    """Extrude true local normals (.6,0,.8) plus tangential lean and write native lists."""
    pm=root/'constant/polyMesh';pm.mkdir(parents=True);(root/'system').mkdir()
    x=np.r_[0,np.cumsum(widths)]
    points=[]
    def point(i,j,k):
        return (k*2+j)*len(x)+i
    for z in levels:
        for j in range(2):
            for i,xi in enumerate(x):
                h=z(heights[i]);u=xi+.5*h
                points.append((.8*u+.6*h,j,-.6*u+.8*h))
    write_list_file(pm/'points','vectorField',['(%s)' % ' '.join(map(str,p)) for p in points])
    all_faces={}
    # Oriented outwards from each cell. Duplicate faces become owner/neighbour pairs.
    for k in range(len(levels)-1):
        for i in range(len(widths)):
            cell=k*len(widths)+i
            a,b,c,d=(point(i,0,k),point(i+1,0,k),point(i+1,1,k),point(i,1,k))
            e,f,g,h=(point(i,0,k+1),point(i+1,0,k+1),point(i+1,1,k+1),point(i,1,k+1))
            for verts,name in [([a,d,c,b],'base' if k==0 else 'other'),([e,f,g,h],'other'),
                               ([a,b,f,e],'other'),([b,c,g,f],'other'),([c,d,h,g],'other'),([d,a,e,h],'other')]:
                key=tuple(sorted(verts))
                if key in all_faces:all_faces[key][2]=cell
                else:all_faces[key]=[verts,cell,None,name]
    interior=[f for f in all_faces.values() if f[2] is not None]
    base=[f for f in all_faces.values() if f[2] is None and f[3]=='base']
    other=[f for f in all_faces.values() if f[2] is None and f[3]!='base']
    faces=interior+base+other
    write_list_file(pm/'faces','faceList',[f'{len(v)}('+' '.join(map(str,v))+')' for v,_,_,_ in faces])
    write_list_file(pm/'owner','labelList',[str(f[1]) for f in faces])
    write_list_file(pm/'neighbour','labelList',[str(f[2]) for f in interior])
    write_list_file(pm/'boundary','polyBoundaryMesh',[
        f'base {{ type wall; nFaces {len(base)}; startFace {len(interior)}; }}',
        f'other {{ type patch; nFaces {len(other)}; startFace {len(interior)+len(base)}; }}'])
    (root/'system/meshDict').write_text('boundaryLayers { boundaryLayerArchitecture legacyEnhanced; '
        'patchBoundaryLayers { base { nLayers 2; thicknessRatio 1.5; targetLayerThickness 0.15; } } }')
    (root/'log.cartesianMesh').write_text('Starting refining boundary layers\nFinished refining boundary layers\n')
    return pm


class LayerAuditTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup)
        self.root=Path(self.temp.name)

    def test_tilted_nonuniform_and_weighting(self):
        fixture(self.root,[.1,.1,.2,.2],[1,1,2],[lambda h:0,lambda h:.4*h,lambda h:h,lambda h:h+1])
        result=audit(self.root,vtk=self.root/'wall.vtk')['patches']['base']
        self.assertEqual(result['status']['geometric']['faces'],3)
        self.assertAlmostEqual(result['measuredAreaPct'],100)
        stats=result['stackNormalHeight']['areaWeightedMetres']
        self.assertAlmostEqual(stats['min'],.10);self.assertAlmostEqual(stats['max'],.20)
        self.assertAlmostEqual(result['firstNormalHeight']['areaWeightedMetres']['max'],.08)
        for tol in (10,20):
            self.assertAlmostEqual(result['stackNormalHeight'][f'within{tol}Pct']['lowerPctOfWholePatch'],25)
        jump=result['neighbourJump']
        self.assertEqual(jump['measuredSharedEdges'],2)
        self.assertAlmostEqual(jump['edgeLengthWeightedJumpMetres']['max'],.05)
        self.assertIn('CELL_DATA 3',(self.root/'wall.vtk').read_text())

    def test_uniform_bulk_ring_needs_an_independent_end(self):
        fixture(self.root,[.1,.1],[1],[lambda h:0,lambda h:h,lambda h:2*h,lambda h:3*h,lambda h:4*h])
        untagged=audit(self.root)['patches']['base']
        self.assertEqual(untagged['status']['ambiguous-end']['faces'],1)
        tags=self.root/'tagged';write_list_file(tags,'cellSet',['0'])
        tagged=audit(self.root,cell_set=tags)['patches']['base']
        self.assertEqual(tagged['status']['tagged']['faces'],1)
        self.assertAlmostEqual(tagged['stackNormalHeight']['areaWeightedMetres']['p50'],.1)
        self.assertEqual(tagged['layerCountAreaWeighted']['p50'],1)
        self.assertEqual(tagged['usableRequestedStack']['countCoverage']['upperPctOfWholePatch'],0)

    def test_four_regular_layers_then_smaller_cut_bulk_cell(self):
        fixture(self.root,[.1,.1],[1],[lambda h:0,lambda h:.1*h,lambda h:.25*h,
            lambda h:.475*h,lambda h:.8125*h,lambda h:1.10*h,lambda h:1.7*h])
        md=self.root/'system/meshDict'
        md.write_text(md.read_text().replace('nLayers 2','nLayers 4'))
        r=audit(self.root)['patches']['base']
        self.assertEqual(r['status']['geometric']['faces'],1)
        self.assertAlmostEqual(r['stackNormalHeight']['areaWeightedMetres']['p50'],.08125)
        # Changing the comparison target cannot change a measured endpoint.
        r2=audit(self.root,totals={'base':5.})['patches']['base']
        self.assertEqual(r['stackNormalHeight']['areaWeightedMetres'],r2['stackNormalHeight']['areaWeightedMetres'])

    def test_early_bulk_cannot_complete_shorter_layer(self):
        fixture(self.root,[.1,.1],[1],[lambda h:0,lambda h:h,lambda h:5*h,lambda h:20*h])
        r=audit(self.root)['patches']['base']
        self.assertEqual(r['status']['ambiguous-spacing']['faces'],1)
        tags=self.root/'noLayerOnBase';write_list_file(tags,'cellSet',['1'])
        self.assertEqual(audit(self.root,cell_set=tags)['patches']['base']['status']['no-tagged-cell']['faces'],1)

    def test_advancing_caps_cannot_validate_a_bad_signed_volume(self):
        fixture(self.root,[.1,.1],[1],[lambda h:0,lambda h:.4*h,lambda h:h,lambda h:h+1])
        mesh=Mesh(self.root,area_centres=True);base=mesh.patch('base')['start']
        tags=np.array([True,True,False])
        self.assertEqual(measure(mesh,base,2,None,'completed')[0],'geometric')
        for bad in (-.1,0.,np.nan,np.inf):
            mesh.cVol[1]=bad
            for membership in (None,tags):
                self.assertEqual(measure(mesh,base,2,membership,'completed'),
                                 ('invalid-cell-volume',None,None,None))

    def test_rollback_and_missing_log(self):
        fixture(self.root,[.1,.1],[1],[lambda h:0,lambda h:.4*h,lambda h:h,lambda h:h+1])
        log=self.root/'log.cartesianMesh'
        log.write_text('Starting refining boundary layers\nINITIAL REFBL ROLLBACK: restored\n')
        tags=self.root/'layercells';write_list_file(tags,'cellSet',['0','1'])
        r=audit(self.root,cell_set=tags)['patches']['base']
        self.assertEqual(r['status']['rolled-back']['faces'],1)
        self.assertIsNone(r['stackNormalHeight']['areaWeightedMetres'])
        self.assertEqual(r['stackNormalHeight']['within10Pct']['upperPctOfWholePatch'],100)
        self.assertEqual(r['usableRequestedStack']['knownUnusableAreaPct'],100)
        self.assertEqual(r['usableRequestedStack']['stackNormalHeight']['within10Pct']['upperPctOfWholePatch'],0)
        log.unlink();r=audit(self.root)['patches']['base']
        self.assertEqual(r['status']['unconfirmed-generation']['faces'],1)
        self.assertIsNotNone(audit(self.root,cell_set=tags)['patches']['base']['stackNormalHeight']['areaWeightedMetres'])

    def test_usable_bounds_distinguish_invalid_from_unresolved(self):
        entries=[('tagged',3,.02,.1),('invalid-cell-volume',None,None,None),
                 ('ambiguous-end',None,None,None),('tagged',1,.1,.1)]
        summary, states=usable_stack(entries,np.array([1.,2.,3.,4.]),{'first':.02,'stack':.1},3)
        self.assertEqual(states.tolist(),[1,0,-1,0])
        self.assertEqual(summary['knownUnusableAreaPct'],60)
        self.assertEqual(summary['unresolvedAreaPct'],30)
        self.assertEqual(summary['countCoverage'],{'lowerPctOfWholePatch':10,'upperPctOfWholePatch':40})
        self.assertEqual(summary['stackNormalHeight']['within10Pct']['upperPctOfWholePatch'],40)

    def test_only_the_written_pass_proves_offset_generation(self):
        log=self.root/'log'
        log.write_text('Offset layers: the layers were built with the cut\nQuality pass 0: good\n'
                       'Starting refining boundary layers\nINITIAL REFBL ROLLBACK: restored\n'
                       'Quality pass 1: bad\nQuality loop: kept pass 1 with 0 errors\n')
        self.assertEqual(generation(log)['state'],'unsplit')

    def test_native_mesher_resolves_target_independently_of_empty_patch(self):
        pm=fixture(self.root,[.1,.1],[1],[lambda h:0,lambda h:.4*h,lambda h:h,lambda h:h+1])
        boundary=pm/'boundary'
        original=boundary.read_text()
        boundary.write_text(original.replace('other { type patch','other { type empty'))
        log=self.root/'log.cartesianMesh'
        markers=log.read_text()
        log.write_text('Exec   : /opt/build/bin/cartesianMesh -case example\n'+markers)
        r=audit(self.root)
        self.assertEqual(r['mesherScope']['source'],'native-exec')
        self.assertAlmostEqual(r['patches']['base']['targets']['stack'],.15)
        boundary.write_text(original)
        log.write_text('Exec   : cartesian2DMesh -case example\n'+markers)
        r=audit(self.root)
        self.assertEqual(r['mesherScope']['mesher'],'cartesian2DMesh')
        self.assertIsNone(r['patches']['base']['targets']['stack'])
        log.write_text('Exec   : unknownMesher -case example\n'+markers)
        self.assertIsNone(audit(self.root)['mesherScope']['mesher'])

    def test_target_semantics_and_offsets(self):
        cfg={'method':'constraintPlanner','thicknessRatio':2,'nLayers':3,'maxFirstLayerThickness':.1}
        global_={'targetLayerThickness':.12}
        def target(per=None, overrides=None, three=True):
            return patch_targets('wall',cfg,global_,per or {},overrides or {},{},three)
        self.assertAlmostEqual(target()['first'],.04)
        self.assertIsNone(target({'wall':{'targetLayerThickness':0}})['stack'])
        self.assertIsNone(target(three=False)['stack'])
        self.assertEqual(target(overrides={'wall':.3})['stackSource'],'diagnostic override')
        cfg['maxFirstLayerThickness']=None
        self.assertAlmostEqual(target()['first'],.12/7)
        cfg.update(method='offsetLayers',maxFirstLayerThickness=.01)
        self.assertAlmostEqual(target()['stack'],.07)
        self.assertEqual(target()['stackSource'],'nominal offset stack')

    def test_warped_face_volume_uses_oriented_triangles(self):
        p=np.array([[0.,0.,.1],[1.,-.3,.4],[2.,.1,.8],[1.5,1.,-.3],[0.,1.,0.]])
        flux=np.zeros(1)
        weighted,area=polygon_geometry(p,np.array([0,5]),np.arange(5),0,1,True,flux)
        centre=np.mean(p,axis=0)
        # Direct signed tetrahedral volume of each oriented fan triangle.
        direct=sum(np.dot(centre,np.cross(a,b))/6 for a,b in zip(p,np.roll(p,-1,axis=0)))
        self.assertAlmostEqual(flux[0],direct)
        self.assertGreater(abs(weighted[0]@area[0]/3-direct),1e-5)

    def test_projected_centres_for_warped_and_concave_faces(self):
        # An L with its arithmetic mean outside the polygon, a warped
        # pentagon and a degenerate face. Keep their weights independent.
        lshape=np.array([[0.,0.,0.],[4,0,0],[4,1,0],[1,1,0],[1,4,0],[0,4,0]])
        bent=np.array([[0.,0.,.1],[1.,-.3,.4],[2.,.1,.8],[1.5,1.,-.3],[0.,1.,0.]])
        line=np.array([[0.,0.,0.],[1,1,1],[2,2,2]])
        points=np.vstack([lshape,bent,line,bent[::-1]])
        centres,_=polygon_geometry(points,np.array([0,6,11,14,19]),np.arange(19),0,4,True)
        origin=bent.mean(axis=0)
        nxt=np.roll(bent,-1,axis=0)
        triangles=np.cross(bent-origin,nxt-origin)
        normal=triangles.sum(axis=0)
        normal/=np.linalg.norm(normal)
        projected=np.average((bent+nxt+origin)/3,axis=0,weights=triangles@normal)
        np.testing.assert_allclose(centres,[[19/14,19/14,0],projected,[1,1,1],projected])

    def test_polygon_area_centroid_not_vertex_average(self):
        p=np.array([[0.,0.,0.],[2,0,0],[1,1,0],[0,1,0]])
        c,_=polygon_geometry(p,np.array([0,4]),np.arange(4),0,1,True)
        np.testing.assert_allclose(c[0],[7/9,4/9,0])

if __name__=='__main__':
    unittest.main()
