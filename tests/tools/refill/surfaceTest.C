/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/
// Keep the two private repair implementations in separate translation units.
#include "meshOctreeCreator.H"
#include "cartesianMeshGeneratorTopology.C"
using namespace Foam;

bool surfaceTest(polyMeshGen& mesh,const labelHashSet& bad,meshOctree& tree)
{
    meshOctreeCreator(tree).createOctreeWithRefinedBoundary(3);
    const pointField original(mesh.points().snapshot());
    const label n=mesh.faces().size();
    cartesianMeshGenerator::topologyStats stats;
    std::vector<Shell> regions(1);
    if( mesh.cells().size()==2 )
    {
        if( bad.size()!=3 || !bad.found(6) ) return false;
        regions[0].push_back(0);
        const label subset=mesh.addFaceSubset("target");
        mesh.addFaceToSubset(subset,6);
        std::vector<face> before;
        forAll(mesh.faces(),i) before.push_back(mesh.faces()[i]);
        const auto unchanged=[&]()
        {
            if( mesh.faces().size()!=n || mesh.points().size()!=original.size() ) return false;
            forAll(original,i) if( original[i]!=mesh.points()[i] ) return false;
            forAll(mesh.faces(),i) if( mesh.faces()[i]!=before[i] ) return false;
            return true;
        };
        // No wall-only solution is allowed, even when the split by
        // itself would clear the seed. No trial point may leak out.
        const label lock=mesh.addPointSubset("fixed");
        mesh.addPointToSubset(lock,18);
        if( cavityRepair(mesh,bad,3.5,&tree,regions).constrained(stats)
         || !stats.jointTrials || !unchanged() ) return false;
        mesh.removePointSubset(lock);
        stats=cartesianMeshGenerator::topologyStats();
        const bool changed=cavityRepair(mesh,bad,3.5,&tree,regions).constrained(stats);
        if( !stats.jointTrials || stats.coupledFits || stats.wallSplits ) return false;
        if( original[3].z()>0.3 )
        {
            if( changed || stats.jointRepairs || !unchanged() ) return false;
            Info<< "Joint trial rolled back" << endl;
            return true;
        }
        if( !changed || stats.jointRepairs!=1 || stats.jointMovedRepairs!=1
         || stats.jointWalls!=1 || stats.jointMovedWalls!=1 || stats.jointPoints!=1 || stats.jointInterfaces
         || mesh.faces().size()<=n || original[18]==mesh.points()[18] ) return false;
        for( label i=0; i<18; ++i ) if( original[i]!=mesh.points()[i] ) return false;
        polyMeshGenModifier mod(mesh);
        const auto& named=mod.faceSubsetsAccess().at(subset);
        for( label i=6; i<=6+mesh.faces().size()-n; ++i )
            if( !named.contains(i) || mesh.faceIsInPatch(i)!=0 ) return false;
        return true;
    }
    if( mesh.cells().size()==18 )
    {
        const label locked=mesh.addPointSubset("fixed");
        forAll(original,i) mesh.addPointToSubset(locked,i);
        if( cavityRepair(mesh,bad,3.5,&tree,regions).constrained(stats) ) return false;
        forAll(original,i) if( original[i]!=mesh.points()[i] ) return false;
        mesh.removePointSubset(locked);
        if( !cavityRepair(mesh,bad,3.5,&tree,regions).constrained(stats)
         || !stats.coupledFits || stats.coupledPoints<2 || stats.wallSplits
         || mesh.faces().size()!=n || mesh.points().size()!=original.size() ) return false;
        for( label f=mesh.nInternalFaces(); f<n; ++f )
            for( label v : mesh.faces()[f] )
                if( original[v]!=mesh.points()[v] ) return false;
        return true;
    }
    // Without a patch-to-surface association every trial must roll back.
    if( cavityRepair(mesh,bad,3.5,&tree,regions).constrained(stats)
     || mesh.faces().size()!=n || mesh.points().size()!=original.size() )
        return false;
    regions[0].push_back(0);
    if( !cavityRepair(mesh,bad,3.5,&tree,regions).constrained(stats)
     || stats.wallSplits!=1 || mesh.faces().size()<=n ) return false;
    forAll(original,i) if( mesh.points()[i]!=original[i] ) return false;
    const pointField& pts=mesh.points();
    scalar area=0;
    forAll(mesh.faces(),f)
    {
        if( mesh.faceIsInPatch(f)!=0 ) return false;
        const face& g=mesh.faces()[f];
        if( mag(g.centre(pts).z())<1e-12 )
        {
            for( label v : g ) if( mag(mesh.points()[v].z())>1e-12 ) return false;
            area+=mag(g.area(pts));
        }
    }
    return mag(area-5)<1e-10;
}
