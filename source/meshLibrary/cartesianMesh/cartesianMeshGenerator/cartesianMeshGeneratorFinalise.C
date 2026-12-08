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

/*---------------------------------------------------------------------------*\
    cartesianMeshGenerator: final stages after boundary-layer refinement
    (split from cartesianMeshGenerator.C; see docs/ARCHITECTURE.md)
\*---------------------------------------------------------------------------*/

// ===========================================================================
// FILE INDEX
//
// finaliseMesh() runs, in order:
//   splitEdgeGeometryPass          V10 split-edge geometry restore (transaction)
//   validateBeforeRenumber         validity counts
//   mergePeriodicFaceFans          V9C proof / V9D commit on periodic patches
//   renumberAndRenameBoundaries    renumber, renameBoundary, addressing audits
//   postRenameNegativeCellRescue   late negative-cell rescue (postBLRescue*)
//   reportLayerCoverage            layer coverage per wall
// auditFinalAddressing(stage)      owner/neighbour rebuild and check (V4.6)
// ===========================================================================

#include "scopeTimer.H"
#include "cartesianMeshGenerator.H"
#include "runSummary.H"
#include "cartesianMeshGeneratorHelpers.H"
#include "cutCellMesher.H"
#include "threadBudget.H"

#include <unordered_map>
#include <vector>

namespace Foam
{

// ---------------------------------------------------------------------------
// Everything after boundary-layer refinement: final validation, the V10
// split-edge pass, the V9C/V9D periodic face-fan merge, renumbering and
// boundary renaming (each with addressing audits), and the closing reports.
// ---------------------------------------------------------------------------
void cartesianMeshGenerator::finaliseMesh()
{
    scopeTimer timer_("cartesianMeshGenerator::finaliseMesh");

    splitEdgeGeometryPass();
    validateBeforeRenumber();
    mergePeriodicFaceFans();
    renumberAndRenameBoundaries();
    postRenameNegativeCellRescue();
    reportLayerCoverage();
    // cut cells: last local repair of faces that would fail checkMesh
    cutCellFinalRepair();
}


// ---------------------------------------------------------------------------
// Wall check: how far the finished boundary stands from the input surface.
// A point of a sound wall face lies on the surface: it is a point where the
// surface cut a grid edge, or the foot of a layer column. A point off it is
// wall that no step put there on purpose: a cell absorbed into the wall, a
// face of the layers' outer edge that got no column or was not taken for one.
// checkMesh sees none of this, and each cause found so far was found by eye;
// so the mesher measures the result itself, whatever the cause, says what it
// found, and (offset layers) hands every place where the wall stands off by
// more than 0.15 of the layer thickness to the retreat, which thins the
// layers there and meshes again.
// Measured: every point of a wall face against all walls of the surface (a
// face may reach across the junction of two patches, a blade's foot on a hub,
// with every point on the surface: those are counted apart, by the distance
// from their own patch); every point of a face on a flat boundary that is cut
// exactly against that boundary.
// ---------------------------------------------------------------------------
namespace
{
void wallCheck
(
    const polyMeshGen& mesh, const meshOctree& octree,
    const std::vector<std::vector<label>>& regions,
    const boolList& wallRegions,
    const dictionary& thickness, const bool feedRetreat
)
{
    scopeTimer timer_("cartesianMeshGenerator::wallCheck");
    const pointFieldPMG& points = mesh.points();
    const faceListPMG& faces = mesh.faces();
    const PtrList<boundaryPatch>& bnd = mesh.boundaries();
    scalar farthest = 0; point farAt(vector::zero); label farPatch = -1;
    label nMeasured = 0, nOff = 0, nBridge = 0, nSpots = 0;
    scalar farSpots = 0;        // (the farthest point of the faces handed to the retreat)
    std::vector<label> offOf(bnd.size(), 0);
    std::vector<scalar> farOf(bnd.size(), 0);
    // (boundaryLayers/retreatClear: a face off the surface by a twentieth of its size and of the layers'
    // thickness goes to the retreat, also on a patch without layers next to a wall with them; the walls
    // with layers, to tell)
    const bool strict = cutCellMesher::layerRetreatClear();
    boolList layeredMask(octree.surface().patches().size(), false);
    scalar maxT = 0;
    forAll(bnd, p)
    {
        const scalar Tp = thickness.lookupOrDefault<scalar>(bnd[p].patchName(), 0);
        if( Tp <= 0 || size_t(p) >= regions.size() ) continue;
        maxT = max(maxT, Tp);
        for( const label r : regions[p] ) if( r < layeredMask.size() ) layeredMask[r] = true;
    }
    const scalar tiny = 1e-7*mag(octree.rootBox().max() - octree.rootBox().min());
    auto nearLayers = [&](const point& x, const scalar size, point& q) -> bool
    {
        if( maxT <= 0 ) return false;
        scalar d2; label t, r = -1;
        octree.findNearestSurfacePointWithin(q, d2, t, r, x, 2*maxT + size, &layeredMask);
        return r >= 0;
    };
    forAll(bnd, p)
    {
        if( size_t(p) >= regions.size() || regions[p].empty() ) continue;
        bool isWall = false;
        for( const label r : regions[p] ) if( r < wallRegions.size() && wallRegions[r] ) isWall = true;
        const label start = bnd[p].patchStart(), n = bnd[p].patchSize();
        // the patch's points, each measured once
        std::unordered_map<label, label> at;
        std::vector<label> pts;
        for( label f = start; f < start + n; ++f )
            forAll(faces[f], i)
                if( at.emplace(faces[f][i], label(pts.size())).second ) pts.push_back(faces[f][i]);
        std::vector<scalar> dist(pts.size(), 0), distOwn(pts.size(), 0);
        std::vector<point> foot(pts.size());
        boolList ownRegions(wallRegions.size(), false);
        for( const label r : regions[p] ) if( r < ownRegions.size() ) ownRegions[r] = true;
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256)
        # endif
        for( label i = 0; i < label(pts.size()); ++i )
        {
            const point x = points[pts[i]];
            // one search for a point on its own patch (nearly every point);
            // a second, among the patch's own triangles, only where the
            // nearest wall is another patch's
            point q; scalar d2; label t, r = -1;
            octree.findNearestSurfacePoint(q, d2, t, r, x, 10, true, isWall ? &wallRegions : &ownRegions);
            if( r < 0 ) { foot[i] = x; continue; }
            dist[i] = std::sqrt(d2);
            distOwn[i] = dist[i];
            foot[i] = q;
            if( isWall && !ownRegions[r] )
            {
                point qo; scalar o2; label to, ro = -1;
                octree.findNearestSurfacePoint(qo, o2, to, ro, x, 10, false, &ownRegions);
                if( ro >= 0 ) distOwn[i] = std::sqrt(o2);
            }
        }
        const scalar T = thickness.lookupOrDefault<scalar>(bnd[p].patchName(), 0);
        for( label f = start; f < start + n; ++f )
        {
            const face& fc = faces[f];
            if( fc.size() < 3 ) continue;
            scalar d = 0, dOwn = 0; label worst = at[fc[0]];
            forAll(fc, i)
            {
                const label k = at[fc[i]];
                if( dist[k] > d ) { d = dist[k]; worst = k; }
                dOwn = max(dOwn, distOwn[k]);
            }
            vector a(vector::zero);
            for( label i = 1; i + 1 < fc.size(); ++i )
                a += 0.5*((points[fc[i]] - points[fc[0]]) ^ (points[fc[i + 1]] - points[fc[0]]));
            const scalar size = std::sqrt(mag(a));
            ++nMeasured;
            if( d > farthest ) { farthest = d; farAt = points[pts[worst]]; farPatch = p; }
            farOf[p] = max(farOf[p], d);
            if( d > 0.05*size ) { ++nOff; ++offOf[p]; }
            else if( dOwn > 0.05*size ) ++nBridge;
            // (boundaryLayers/retreatClear: a face off the surface by a twentieth of its size and of the layers'
            // thickness; else by 0.15 of the layers' thickness)
            const bool lump = strict ? d > 0.05*size && d > tiny && d > 0.05*(T > 0 ? T : maxT) : d > 0.15*T;
            // (on a patch without layers: noted at the nearest point of the layered wall, where the layers go)
            point at = foot[worst];
            if( feedRetreat && lump && (T > 0 || (strict && nearLayers(foot[worst], size, at))) )
            {
                cutCellMesher::failedLayerSpots().push_back(cutCellMesher::layerRetreat{at, d, T > 0 ? T : maxT});
                ++nSpots;
                farSpots = max(farSpots, d);
            }
        }
    }
    if( !nMeasured ) return;
    // (for the retreat: a round of thinning that made this worse is taken back)
    // (boundaryLayers/retreatClear: the faces handed to the retreat and their farthest point, which the rounds compare)
    cutCellMesher::lastWallCheck() = std::pair<label, scalar>(nSpots, strict ? farSpots : farthest);
    Info<< "Wall check: of " << nMeasured << " boundary faces " << nOff
        << " have a point farther from the input surface than a twentieth of the face's own size";
    if( farPatch >= 0 )
        Info<< "; the farthest point stands " << farthest << " m off, at " << farAt << " on " << bnd[farPatch].patchName();
    Info<< endl;
    if( nOff )
    {
        Info<< "Wall check: by patch (faces, farthest point):";
        forAll(bnd, p) if( offOf[p] ) Info<< " " << bnd[p].patchName() << " " << offOf[p] << " " << farOf[p];
        Info<< endl;
    }
    if( nBridge )
        Info<< "Wall check: " << nBridge << " more faces lie on the surface with every point, but reach from their own patch onto"
            << " another (across the junction of two walls, which the mesh does not follow sharply there)" << endl;
    if( nSpots )
        Info<< "Wall check: " << nSpots << " faces stand off a wall with offset layers by more than "
            << (strict ? "a twentieth of their size and of the layers'" : "0.15 of the layers'")
            << " thickness there (places for the layers to retreat from)" << endl;
}
}


bool cartesianMeshGenerator::cutCellFinalRepair()
{
    if( !cutCellMesher::enabled(meshDict_) )
        return false;
    // with the thickness of the offset layers on each patch, so the repair
    // can tell a whole layer column from a sliver
    dictionary thickness;
    if( surfacePtr_ )
    {
        forAll(surfacePtr_->patches(), pI)
        {
            const word& name = surfacePtr_->patches()[pI].name();
            const scalar t = cutCellMesher::offsetLayerThickness(meshDict_, *surfacePtr_, name);
            if( t <= 0 ) continue;
            // under the surface patch's name and, for a patch the mesher
            // split (name_<number>), under the name the mesh patch gets back
            wordList names(1, name);
            const std::string::size_type us = name.rfind('_');
            if( us != std::string::npos && us + 1 < name.size()
             && name.find_first_not_of("0123456789", us + 1) == std::string::npos )
                names.append(word(name.substr(0, us)));
            forAll(names, i)
            {
                const scalar had = thickness.lookupOrDefault<scalar>(names[i], 0);
                thickness.set(names[i], max(had, t));
            }
        }
    }
    // Supply the cutting policy to the shared repair routine. Offset runs
    // can have an empty thickness table when no patch requests layers.
    // schema-path: cutSettings = /cutCell
    dictionary cutSettings(meshDict_.subOrEmptyDict("cutCell"));
    if( !cutSettings.found("recoverSharpEdges") )
        cutSettings.add("recoverSharpEdges", !cutCellMesher::offsetLayers(meshDict_));
    // Use the actual rename/merge destinations, including regex rules and
    // generated subpatches. An unmapped destination cannot authorise a removal.
    std::vector<std::vector<label>> regions;
    cutCellMesher::wallDistanceTest withinDistance;
    const bool haveSource = octreePtr_ && &octreePtr_->surface() == surfacePtr_;
    if( haveSource )
    {
        regions.resize(mesh_.boundaries().size());
        const auto& patches = octreePtr_->surface().patches();
        forAll(patches, r)
        {
            const word& name = patches[r].name();
            const auto dest = cutPatchDestinations_.find(name);
            const word& target = dest == cutPatchDestinations_.end() ? name : dest();
            forAll(mesh_.boundaries(), p)
                if( mesh_.boundaries()[p].patchName() == target ) regions[p].push_back(r);
        }
    }
    if( haveSource && cutSettings.found("maxWallRepairDistance") )
    {
        withinDistance = [&](const point& x, label patch, scalar tolerance)
        {
            if( patch < 0 || size_t(patch) >= regions.size() ) return false;
            for( const label r : regions[patch] )
                if( octreePtr_->regionWithinDistance(x, r, tolerance) ) return true;
            return false;
        };
    }
    const bool repaired = cutCellMesher::finalRepair
    (
        mesh_, cutSettings,
        thickness.size() ? &thickness : nullptr, finalHeightPatches_, withinDistance
    );
    // schema-path: cutSettings = /cutCell
    if( haveSource && cutSettings.lookupOrDefault<bool>("wallCheck", true) )
        wallCheck
        (
            mesh_, *octreePtr_, regions,
            cutCellMesher::lastCutRegions().size() == octreePtr_->surface().patches().size()
          ? cutCellMesher::lastCutRegions()
          : boolList(octreePtr_->surface().patches().size(), true),
            thickness,
            cutCellMesher::offsetLayers(meshDict_) && thickness.size()
         && cutSettings.lookupOrDefault<bool>("wallCheckRetreat", true)
        );
    // Searches of the surface whose box held more octree leaves than a box
    // search collects (meshOctreeCube::maxLeavesInBox): said once they
    // happen, since a search that reads a list cut short can miss triangles.
    // The nearest-triangle searches go down the tree there and miss none.
    {
        static label reported = 0;
        const label nShort = meshOctree::boxSearchesCutShort();
        if( nShort > reported )
        {
            reported = nShort;
            const label nTree = meshOctree::boxSearchesByTree();
            Info<< "Surface search: " << nShort << " searches of the surface so far held more than "
                << label(meshOctreeCube::maxLeavesInBox) << " octree leaves in their box, where the list of leaves stops; "
                << nTree << " of them, for the nearest triangle, went down the tree instead and missed none";
            if( nShort > nTree )
                Info<< "; " << nShort - nTree << " read the short list and may have missed triangles";
            Info<< endl;
            if( meshOctree::treeSearchesChecked() )
                Info<< "Surface search: " << meshOctree::treeSearchesChecked() << " searches down the tree compared with every"
                    << " triangle of the surface (CFMESH_NEAREST_CHECK): " << meshOctree::treeSearchesWrong()
                    << " gave another distance" << endl;
        }
    }
    // the size of the grid cells at each place the layers could not be kept
    // (the retreat refines there where thinning gains nothing)
    if( haveSource )
        for( cutCellMesher::layerRetreat& s : cutCellMesher::failedLayerSpots() )
        {
            if( s.h > 0 ) continue;
            const label leaf = octreePtr_->findLeafContainingVertex(s.at);
            if( leaf >= 0 ) s.h = octreePtr_->returnLeaf(leaf).size(octreePtr_->rootBox());
        }
    return repaired;
}


// ---------------------------------------------------------------------------
// Owner/neighbour addressing rebuilt from scratch and checked (V4.6 audit).
// Snapshot/retry paths can leave stale addressing; returns false if broken.
// ---------------------------------------------------------------------------
bool cartesianMeshGenerator::auditFinalAddressing(const word& stage)
{
            const label nFaces = mesh_.faces().size();
            const label nCells = mesh_.cells().size();

            const PtrList<boundaryPatch>& bnd =
                mesh_.boundaries();

            const label boundaryStart =
                bnd.size()
              ? bnd[0].patchStart()
              : nFaces;

            const labelList& owner = mesh_.owner();
            const labelList& neighbour = mesh_.neighbour();

            label firstNegative = -1;
            label nNegative = 0;
            label nInternalNegative = 0;
            label nBoundaryPositive = 0;
            label nBadOwner = 0;
            label nBadNeighbour = 0;
            label nPositiveAfterFirstNegative = 0;

            forAll(owner, faceI)
            {
                if
                (
                    owner[faceI] < 0
                 || owner[faceI] >= nCells
                )
                    ++nBadOwner;
            }

            forAll(neighbour, faceI)
            {
                const label nei = neighbour[faceI];

                if( nei < 0 )
                {
                    ++nNegative;

                    if( firstNegative < 0 )
                        firstNegative = faceI;

                    if( faceI < boundaryStart )
                        ++nInternalNegative;
                }
                else
                {
                    if( firstNegative >= 0 )
                        ++nPositiveAfterFirstNegative;

                    if( faceI >= boundaryStart )
                        ++nBoundaryPositive;

                    if( nei >= nCells )
                        ++nBadNeighbour;
                }
            }

            const label expectedFirstNegative =
                boundaryStart < nFaces
              ? boundaryStart
              : -1;

            const bool valid =
                owner.size() == nFaces
             && neighbour.size() == nFaces
             && firstNegative == expectedFirstNegative
             && nInternalNegative == 0
             && nBoundaryPositive == 0
             && nPositiveAfterFirstNegative == 0
             && nBadOwner == 0
             && nBadNeighbour == 0;

            Info
                << "CFMITCH V4.6 FINAL ADDRESSING:"
                << " stage=" << stage
                << " valid=" << (valid ? "yes" : "no")
                << " faces=" << nFaces
                << " owner=" << owner.size()
                << " neighbour=" << neighbour.size()
                << " boundaryStart=" << boundaryStart
                << " firstNegative=" << firstNegative
                << " negative=" << nNegative
                << " internalNegative=" << nInternalNegative
                << " boundaryPositive=" << nBoundaryPositive
                << " positiveAfterFirstNegative="
                << nPositiveAfterFirstNegative
                << " badOwner=" << nBadOwner
                << " badNeighbour=" << nBadNeighbour
                << endl;

            return valid;
}


// ---------------------------------------------------------------------------
// V10 split-edge pass: restores constrained split-edge geometry after layer
// refinement as one transaction (no surface point or topology change).
// ---------------------------------------------------------------------------
void cartesianMeshGenerator::splitEdgeGeometryPass()
{


}


// ---------------------------------------------------------------------------
// Validity counts (negative cells, pyramids) just before renumbering.
// ---------------------------------------------------------------------------
void cartesianMeshGenerator::validateBeforeRenumber()
{

        // Validate immediately before renumbering.
        {
            mesh_.clearAddressingData();
            labelHashSet negBeforeRenumber;
            labelHashSet pyrBeforeRenumber;
            polyMeshGenChecks::checkCellVolumes(mesh_, false, &negBeforeRenumber);
            polyMeshGenChecks::checkFacePyramids(mesh_, false, -SMALL, &pyrBeforeRenumber);
            Info << "Pre-renumber validation: negVol=" << negBeforeRenumber.size()
                 << " badPyramids=" << pyrBeforeRenumber.size() << endl;

            CFMitchOFHardQuality preRenumberOF;
            evaluateOpenFOAMHardQuality(mesh_, preRenumberOF);
            printOpenFOAMCandidateQuality("PRE_RENUMBER", preRenumberOF);

            // Print pre-renumber bad pyramid face/cell IDs so they can be
            // queried against postRefBL_cellProvenance.csv (also pre-renumber).
            if( pyrBeforeRenumber.size() > 0 )
            {
                const labelList& own = mesh_.owner();
                const labelList& nei = mesh_.neighbour();

                labelHashSet badCells;

                Info << "Pre-renumber bad pyramid face/cell map:" << endl;

                Info << "  pyrBeforeRenumber raw IDs:";
                forAllConstIter(labelHashSet, pyrBeforeRenumber, it2)
                    Info << " " << it2.key();
                Info << endl;

                forAllConstIter(labelHashSet, pyrBeforeRenumber, it)
                {
                    const label faceI = it.key();

                    label ownCell = -1;
                    label neiCell = -1;

                    if( faceI >= 0 && faceI < own.size() )
                    {
                        ownCell = own[faceI];
                        badCells.insert(ownCell);
                    }

                    if( faceI >= 0 && faceI < nei.size() )
                    {
                        neiCell = nei[faceI];
                        badCells.insert(neiCell);
                    }

                    Info << "  badPyrFace=" << faceI
                         << " owner=" << ownCell
                         << " neighbour=" << neiCell
                         << endl;
                }

                Info << "Pre-renumber bad pyramid candidate cells:";
                forAllConstIter(labelHashSet, badCells, it)
                    Info << " " << it.key();
                Info << endl;
            }
        }
}


// ---------------------------------------------------------------------------
// V9C proof / V9D commit: merge fans of boundary faces on periodic patches
// into single faces where the merged face is proven valid and better.
// ---------------------------------------------------------------------------
void cartesianMeshGenerator::mergePeriodicFaceFans()
{

        // CFMitch V4.6
        //
        // Snapshot/retry paths can recreate owner/neighbour addressing
        // for an earlier topology.  renumberMesh() consumes those arrays
        // before clearing them, so invalidate them at the last possible
        // point before renumbering.

        // ============================================================
        // ============================================================
        // CFMITCH V9C CONNECTED VIRTUAL PERIODIC MERGE
        //
        // Non-destructive proof pass.
        //
        // V9B proved that the exact Foundation/OpenFOAM selector identifies:
        //
        //     155 total skew > 4 faces
        //      46 periodic boundary owner groups
        //
        // V9A rejected all 46 because it incorrectly treated all same-owner,
        // same-patch faces as one cluster and used an excessively tight
        // coplanarity gate.
        //
        // V9C:
        //
        //   1. selects exact Foundation skew > 4 faces;
        //   2. groups periodic boundary faces by owner;
        //   3. splits each owner group into SHARED-EDGE connected components;
        //   4. validates manifold component topology;
        //   5. reconstructs the single exterior perimeter;
        //   6. constructs the hypothetical merged polygon;
        //   7. reconstructs the owner cell centre for the hypothetical
        //      post-merge topology using the Foundation primitiveMesh
        //      centre/volume construction;
        //   8. evaluates exact Foundation uncoupled-boundary skewness.
        //
        // IMPORTANT:
        //
        //   * NO faces are replaced.
        //   * NO faces are removed.
        //   * NO points are moved.
        //   * NO points are removed.
        //
        // This pass is diagnostic/proof only.  V9D may physically apply only
        // components which V9C proves safe/useful.
        // ============================================================
        {
            bool v9cEnabled = false;

            // CFMITCH V11B diagnostic only.
            // Continue normal-threshold-rejected periodic components
            // through virtual proof, but NEVER physically stage them.
            bool v11bProbeNormalRejected = false;

            // CFMITCH V11C production candidate:
            // allow a normal/plane-rejected periodic fan to be physically
            // staged only after the complete exact virtual proof succeeds.
            bool v11cCommitProvenNormalRejected = false;

            if( meshDict_.isDict("boundaryLayers") )
            {
                const dictionary& v9cBL =
                    meshDict_.subDict("boundaryLayers");

                if
                (
                    v9cBL.found
                    (
                        "cfmitchV9MergePeriodicFaceFans"
                    )
                )
                {
                    v9cEnabled =
                        Switch
                        (
                            v9cBL.lookup
                            (
                                "cfmitchV9MergePeriodicFaceFans"
                            )
                        );
                }
            }

            if( meshDict_.isDict("boundaryLayers") )
            {
                const dictionary& v11bBL =
                    meshDict_.subDict("boundaryLayers");

                if
                (
                    v11bBL.found
                    (
                        "cfmitchV11BProbeNormalRejected"
                    )
                )
                {
                    v11bProbeNormalRejected =
                        Switch
                        (
                            v11bBL.lookup
                            (
                                "cfmitchV11BProbeNormalRejected"
                            )
                        );
                }
            }

            if( meshDict_.isDict("boundaryLayers") )
            {
                const dictionary& v11cBL =
                    meshDict_.subDict("boundaryLayers");

                if
                (
                    v11cBL.found
                    (
                        "cfmitchV11CCommitProvenNormalRejected"
                    )
                )
                {
                    v11cCommitProvenNormalRejected =
                        Switch
                        (
                            v11cBL.lookup
                            (
                                "cfmitchV11CCommitProvenNormalRejected"
                            )
                        );
                }
            }

            if( v9cEnabled )
            {
                if( Pstream::parRun() )
                {
                    FatalErrorIn
                    (
                        "CFMITCH V9C virtual periodic merge"
                    )
                        << "V9C is currently serial-only"
                        << abort(FatalError);
                }

                wordList v9cPeriodicPatchNames;

                // Same semantic-role location used by PatchRoleMap.
                if( meshDict_.isDict("boundaryLayers") )
                {
                    const dictionary& v9cBL =
                        meshDict_.subDict("boundaryLayers");

                    if( v9cBL.isDict("patchRoles") )
                    {
                        const dictionary& v9cRoles =
                            v9cBL.subDict("patchRoles");

                        if( v9cRoles.found("periodic") )
                        {
                            v9cRoles.lookup("periodic")
                                >> v9cPeriodicPatchNames;
                        }
                    }
                }

                Info
                    << "CFMITCH V9C CONFIG:"
                    << " enabled=yes"
                    << " semanticPeriodicPatches="
                    << v9cPeriodicPatchNames
                    << " mode=virtual-only"
                    << endl;

                if( v9cPeriodicPatchNames.size() == 0 )
                {
                    FatalErrorIn
                    (
                        "CFMITCH V9C virtual periodic merge"
                    )
                        << "Enabled but "
                        << "boundaryLayers.patchRoles.periodic is empty"
                        << abort(FatalError);
                }

                // --------------------------------------------------------
                // Exact current OpenFOAM/Foundation defect population.
                // fanSkewFaces is populated only when collectFanData=true.
                // --------------------------------------------------------

                CFMitchOFHardQuality v9cOFBefore;

                evaluateOpenFOAMHardQuality
                (
                    mesh_,
                    v9cOFBefore,
                    false,
                    nullptr,
                    true
                );

                Info
                    << "CFMITCH V9C EXACT SELECTOR:"
                    << " skewGt4="
                    << v9cOFBefore.highSkewFaces
                    << " maxSkew="
                    << v9cOFBefore.maxSkew
                    << " selectedFaceSet="
                    << v9cOFBefore.fanSkewFaces.size()
                    << endl;

                const faceListPMG& v9cFaces =
                    mesh_.faces();

                const label v9cFaceCountBefore =
                    v9cFaces.size();

                const cellListPMG& v9cCells =
                    mesh_.cells();

                const pointFieldPMG& v9cPoints =
                    mesh_.points();

                const labelList& v9cOwner =
                    mesh_.owner();

                const labelList& v9cNeighbour =
                    mesh_.neighbour();

                const PtrList<boundaryPatch>& v9cBoundaries =
                    mesh_.boundaries();

                const scalar v9cRootVSmall =
                    Foam::sqrt(VSMALL);

                // --------------------------------------------------------
                // Exact Foundation/OpenFOAM face::areaAndCentre geometry.
                // --------------------------------------------------------

                const auto v9cFaceGeometry =
                [&v9cPoints]
                (
                    const face& f,
                    point& fc,
                    vector& fa
                ) -> bool
                {
                    const label nPoints =
                        f.size();

                    if( nPoints < 3 )
                    {
                        fc = vector::zero;
                        fa = vector::zero;
                        return false;
                    }

                    if( nPoints == 3 )
                    {
                        const point& p0 =
                            v9cPoints[f[0]];

                        const point& p1 =
                            v9cPoints[f[1]];

                        const point& p2 =
                            v9cPoints[f[2]];

                        fa =
                            scalar(0.5)
                           *((p1-p0)^(p2-p0));

                        fc =
                            (scalar(1.0)/scalar(3.0))
                           *(p0+p1+p2);

                        return mag(fa) > VSMALL;
                    }

                    point pAvg(vector::zero);

                    forAll(f, fp)
                    {
                        pAvg +=
                            v9cPoints[f[fp]];
                    }

                    pAvg /= scalar(nPoints);

                    vector sumA(vector::zero);

                    forAll(f, fp)
                    {
                        const point& p0 =
                            v9cPoints[f[fp]];

                        const point& p1 =
                            v9cPoints
                            [
                                f.nextLabel(fp)
                            ];

                        sumA +=
                            (p1-p0)^(pAvg-p0);
                    }

                    const scalar magSumA =
                        mag(sumA);

                    if( magSumA <= VSMALL )
                    {
                        fc = pAvg;
                        fa = vector::zero;
                        return false;
                    }

                    const vector sumAHat =
                        sumA/magSumA;

                    scalar sumAn = 0;
                    vector sumAnc(vector::zero);

                    forAll(f, fp)
                    {
                        const point& p0 =
                            v9cPoints[f[fp]];

                        const point& p1 =
                            v9cPoints
                            [
                                f.nextLabel(fp)
                            ];

                        const vector a =
                            (p1-p0)^(pAvg-p0);

                        const vector c =
                            p0+p1+pAvg;

                        const scalar an =
                            a & sumAHat;

                        sumAn += an;
                        sumAnc += an*c;
                    }

                    fa =
                        scalar(0.5)*sumA;

                    if( sumAn > VSMALL )
                    {
                        fc =
                            (scalar(1.0)/scalar(3.0))
                           *sumAnc/sumAn;
                    }
                    else
                    {
                        fc = pAvg;
                    }

                    return mag(fa) > VSMALL;
                };

                // --------------------------------------------------------
                // Exact Foundation cell-centre construction for ONE cell.
                //
                // If removedFaces != nullptr, those current faces are
                // omitted and a single hypothetical merged boundary face is
                // inserted using mergedFc/mergedFa.
                // --------------------------------------------------------

                const auto v9cCellCentre =
                [
                    &v9cFaces,
                    &v9cCells,
                    &v9cOwner,
                    &v9cNeighbour,
                    &v9cFaceGeometry
                ]
                (
                    const label cellI,
                    const labelHashSet* removedFaces,
                    const point* mergedFc,
                    const vector* mergedFa,
                    point& cc,
                    scalar& signedVol
                ) -> bool
                {
                    if
                    (
                        cellI < 0
                     || cellI >= label(v9cCells.size())
                    )
                    {
                        return false;
                    }

                    const cell& c =
                        v9cCells[cellI];

                    point cEst(vector::zero);
                    label nVirtualFaces = 0;

                    forAll(c, cfI)
                    {
                        const label faceI =
                            c[cfI];

                        if
                        (
                            removedFaces
                         && removedFaces->found(faceI)
                        )
                        {
                            continue;
                        }

                        if
                        (
                            faceI < 0
                         || faceI >= label(v9cFaces.size())
                        )
                        {
                            return false;
                        }

                        point fc(vector::zero);
                        vector fa(vector::zero);

                        if
                        (
                            !v9cFaceGeometry
                            (
                                v9cFaces[faceI],
                                fc,
                                fa
                            )
                        )
                        {
                            return false;
                        }

                        cEst += fc;
                        ++nVirtualFaces;
                    }

                    if( mergedFc && mergedFa )
                    {
                        cEst += *mergedFc;
                        ++nVirtualFaces;
                    }

                    if( nVirtualFaces < 4 )
                        return false;

                    cEst /= scalar(nVirtualFaces);

                    vector weightedCentre(vector::zero);
                    scalar vol3 = 0;

                    forAll(c, cfI)
                    {
                        const label faceI =
                            c[cfI];

                        if
                        (
                            removedFaces
                         && removedFaces->found(faceI)
                        )
                        {
                            continue;
                        }

                        point fc(vector::zero);
                        vector fa(vector::zero);

                        if
                        (
                            !v9cFaceGeometry
                            (
                                v9cFaces[faceI],
                                fc,
                                fa
                            )
                        )
                        {
                            return false;
                        }

                        scalar pyr3Vol = 0;

                        if
                        (
                            faceI < label(v9cOwner.size())
                         && v9cOwner[faceI] == cellI
                        )
                        {
                            pyr3Vol =
                                fa & (fc-cEst);
                        }
                        else if
                        (
                            faceI
                          < label(v9cNeighbour.size())
                         && v9cNeighbour[faceI] == cellI
                        )
                        {
                            pyr3Vol =
                                fa & (cEst-fc);
                        }
                        else
                        {
                            return false;
                        }

                        const point pc =
                            scalar(0.75)*fc
                          + scalar(0.25)*cEst;

                        weightedCentre +=
                            pyr3Vol*pc;

                        vol3 += pyr3Vol;
                    }

                    if( mergedFc && mergedFa )
                    {
                        // All V9C merged components are boundary faces whose
                        // owner is cellI, so use owner orientation.
                        const scalar pyr3Vol =
                            (*mergedFa)
                          & ((*mergedFc)-cEst);

                        const point pc =
                            scalar(0.75)*(*mergedFc)
                          + scalar(0.25)*cEst;

                        weightedCentre +=
                            pyr3Vol*pc;

                        vol3 += pyr3Vol;
                    }

                    signedVol =
                        vol3/scalar(3.0);

                    if( Foam::mag(vol3) > VSMALL )
                    {
                        cc =
                            weightedCentre/vol3;
                    }
                    else
                    {
                        cc = cEst;
                    }

                    return true;
                };

                // --------------------------------------------------------
                // Exact Foundation uncoupled boundary skew formula.
                // --------------------------------------------------------

                const auto v9cBoundarySkew =
                [
                    &v9cPoints,
                    v9cRootVSmall
                ]
                (
                    const face& f,
                    const point& fc,
                    const vector& fa,
                    const point& ownCc
                ) -> scalar
                {
                    const vector Cpf =
                        fc-ownCc;

                    vector normal =
                        fa;

                    normal /=
                        mag(normal)
                      + v9cRootVSmall;

                    const vector d =
                        normal*(normal & Cpf);

                    const vector sv =
                        Cpf
                      - (
                            (fa & Cpf)
                           /(
                                (fa & d)
                              + v9cRootVSmall
                            )
                        )*d;

                    const vector svHat =
                        sv
                       /(mag(sv)+v9cRootVSmall);

                    scalar fd =
                        scalar(0.4)*mag(d)
                      + v9cRootVSmall;

                    forAll(f, fp)
                    {
                        fd =
                            Foam::max
                            (
                                fd,
                                Foam::mag
                                (
                                    svHat
                                  & (
                                        v9cPoints[f[fp]]
                                      - fc
                                    )
                                )
                            );
                    }

                    return
                        mag(sv)/fd;
                };

                // --------------------------------------------------------
                // Exact undirected shared-edge test.
                //
                // CFMITCH V9C NEXTLABEL EDGE FIX
                //
                // face::nextLabel(i) returns the NEXT POINT LABEL, not the
                // next local face index.  Do not index the face again.
                // --------------------------------------------------------

                const auto v9cShareEdge =
                []
                (
                    const face& a,
                    const face& b
                ) -> bool
                {
                    forAll(a, ai)
                    {
                        label a0 = a[ai];
                        label a1 = a.nextLabel(ai);

                        if( a1 < a0 )
                            std::swap(a0, a1);

                        forAll(b, bi)
                        {
                            label b0 = b[bi];
                            label b1 = b.nextLabel(bi);

                            if( b1 < b0 )
                                std::swap(b0, b1);

                            if
                            (
                                a0 == b0
                             && a1 == b1
                            )
                            {
                                return true;
                            }
                        }
                    }

                    return false;
                };

                label v9cOwnerGroups = 0;
                label v9cBadOwnerGroups = 0;
                label v9cComponents = 0;
                label v9cBadComponents = 0;
                label v9cSingletonBadComponents = 0;

                label v9cRejectedNormal = 0;
                label v9cRejectedPlane = 0;
                label v9cRejectedManifold = 0;
                label v9cRejectedPerimeter = 0;
                label v9cRejectedCellCentre = 0;
                label v9cRejectedVirtualSkew = 0;

                label v9cValidVirtualComponents = 0;
                label v9cEligibleComponents = 0;

                label v9cPeriodicBadFacesSeen = 0;
                label v9cEligibleOldBadFaces = 0;

                scalar v9cWorstEligibleMergedSkew = 0;
                scalar v9cLargestCentreShift = 0;

                // ========================================================
                // CFMITCH V9D PROVEN PERIODIC MERGE
                //
                // V9C remains the eligibility/proof engine.
                //
                // V9D stages ONLY components for which V9C proves:
                //   * coherent local plane/orientation
                //   * valid single perimeter
                //   * positive virtual owner volume
                //   * exact Foundation merged boundary skew < 4
                //   * strict skew improvement
                //
                // One existing component face is retained as the keeper
                // and rewritten to the outer perimeter polygon.  Every
                // sibling fragment is removed later in one batch.
                //
                // No point coordinates are modified.
                // ========================================================

                std::map<label, face> v9dReplacementFaces;

                boolList v9dRemoveFace
                (
                    v9cFaces.size(),
                    false
                );

                label v9dStoredComponents = 0;
                label v9dFacesToRemove = 0;

                // --------------------------------------------------------
                // Process semantic periodic patches.
                // --------------------------------------------------------

                forAll(v9cBoundaries, patchI)
                {
                    const boundaryPatch& bp =
                        v9cBoundaries[patchI];

                    bool isPeriodicRole = false;

                    forAll(v9cPeriodicPatchNames, roleI)
                    {
                        if
                        (
                            v9cPeriodicPatchNames[roleI]
                         == bp.patchName()
                        )
                        {
                            isPeriodicRole = true;
                            break;
                        }
                    }

                    if( !isPeriodicRole )
                        continue;

                    std::map<label, DynamicList<label> >
                        ownerFaces;

                    const label patchStart =
                        bp.patchStart();

                    const label patchEnd =
                        patchStart
                      + bp.patchSize();

                    for
                    (
                        label faceI=patchStart;
                        faceI<patchEnd;
                        ++faceI
                    )
                    {
                        if
                        (
                            faceI < 0
                         || faceI >= label(v9cOwner.size())
                        )
                        {
                            continue;
                        }

                        const label ownCell =
                            v9cOwner[faceI];

                        if
                        (
                            ownCell < 0
                         || ownCell >= label(v9cCells.size())
                        )
                        {
                            continue;
                        }

                        ownerFaces[ownCell].append(faceI);
                    }

                    for
                    (
                        std::map
                        <
                            label,
                            DynamicList<label>
                        >::const_iterator ownerIter =
                            ownerFaces.begin();
                        ownerIter != ownerFaces.end();
                        ++ownerIter
                    )
                    {
                        ++v9cOwnerGroups;

                        const label ownCell =
                            ownerIter->first;

                        const DynamicList<label>& group =
                            ownerIter->second;

                        bool ownerHasBad = false;

                        forAll(group, gi)
                        {
                            if
                            (
                                v9cOFBefore
                               .fanSkewFaces
                               .found(group[gi])
                            )
                            {
                                ownerHasBad = true;
                                break;
                            }
                        }

                        if( !ownerHasBad )
                            continue;

                        ++v9cBadOwnerGroups;

                        // ----------------------------------------------
                        // Split same-owner/same-patch faces into exact
                        // SHARED-EDGE connected components.
                        // ----------------------------------------------

                        boolList assigned
                        (
                            group.size(),
                            false
                        );

                        forAll(group, seedLocal)
                        {
                            if( assigned[seedLocal] )
                                continue;

                            DynamicList<label> queue;
                            DynamicList<label> component;

                            assigned[seedLocal] = true;
                            queue.append(seedLocal);

                            label qHead = 0;

                            while
                            (
                                qHead
                              < label(queue.size())
                            )
                            {
                                const label localI =
                                    queue[qHead++];

                                const label faceI =
                                    group[localI];

                                component.append(faceI);

                                forAll(group, testLocal)
                                {
                                    if
                                    (
                                        assigned[testLocal]
                                    )
                                    {
                                        continue;
                                    }

                                    if
                                    (
                                        v9cShareEdge
                                        (
                                            v9cFaces[faceI],
                                            v9cFaces
                                            [
                                                group[testLocal]
                                            ]
                                        )
                                    )
                                    {
                                        assigned[testLocal] =
                                            true;

                                        queue.append
                                        (
                                            testLocal
                                        );
                                    }
                                }
                            }

                            ++v9cComponents;

                            label oldBadFaces = 0;

                            forAll(component, ci)
                            {
                                if
                                (
                                    v9cOFBefore
                                   .fanSkewFaces
                                   .found(component[ci])
                                )
                                {
                                    ++oldBadFaces;
                                }
                            }

                            if( oldBadFaces == 0 )
                                continue;

                            ++v9cBadComponents;

                            v9cPeriodicBadFacesSeen +=
                                oldBadFaces;

                            if( component.size() < 2 )
                            {
                                ++v9cSingletonBadComponents;

                                Info
                                    << "CFMITCH V9C VIRTUAL MERGE:"
                                    << " patch="
                                    << bp.patchName()
                                    << " owner=" << ownCell
                                    << " componentFaces="
                                    << component.size()
                                    << " oldBadFaces="
                                    << oldBadFaces
                                    << " eligible=no"
                                    << " reason=singleton"
                                    << endl;

                                continue;
                            }

                            // ------------------------------------------
                            // Reference plane and coplanarity.
                            // ------------------------------------------

                            point refFc(vector::zero);
                            vector refFa(vector::zero);

                            if
                            (
                                !v9cFaceGeometry
                                (
                                    v9cFaces[component[0]],
                                    refFc,
                                    refFa
                                )
                            )
                            {
                                ++v9cRejectedNormal;
                                continue;
                            }

                            const scalar magRefFa =
                                mag(refFa);

                            if( magRefFa <= VSMALL )
                            {
                                ++v9cRejectedNormal;
                                continue;
                            }

                            const vector refN =
                                refFa/magRefFa;

                            const face& refFace =
                                v9cFaces[component[0]];

                            const point refP =
                                v9cPoints[refFace[0]];

                            scalar clusterScale = 0;
                            scalar maxPlaneError = 0;
                            scalar minNormalCos = GREAT;

                            bool normalOK = true;
                            bool v11bNormalGeometryOK = true;
                            bool v11bNormalThresholdFailed = false;

                            forAll(component, ci)
                            {
                                point fc(vector::zero);
                                vector fa(vector::zero);

                                if
                                (
                                    !v9cFaceGeometry
                                    (
                                        v9cFaces
                                        [
                                            component[ci]
                                        ],
                                        fc,
                                        fa
                                    )
                                )
                                {
                                    normalOK = false;
                                    v11bNormalGeometryOK = false;
                                    break;
                                }

                                const scalar ma =
                                    mag(fa);

                                if( ma <= VSMALL )
                                {
                                    normalOK = false;
                                    v11bNormalGeometryOK = false;
                                    break;
                                }

                                const scalar normalCos =
                                    (fa & refFa)
                                   /(ma*magRefFa+VSMALL);

                                minNormalCos =
                                    Foam::min
                                    (
                                        minNormalCos,
                                        normalCos
                                    );

                                if
                                (
                                    normalCos
                                  < scalar(1.0)
                                  - scalar(1e-6)
                                )
                                {
                                    normalOK = false;
                                    v11bNormalThresholdFailed = true;
                                    if( !v11bProbeNormalRejected && !v11cCommitProvenNormalRejected )
                                        break;
                                }

                                const face& f =
                                    v9cFaces[component[ci]];

                                forAll(f, fp)
                                {
                                    const point& p =
                                        v9cPoints[f[fp]];

                                    clusterScale =
                                        Foam::max
                                        (
                                            clusterScale,
                                            mag(p-refP)
                                        );

                                    maxPlaneError =
                                        Foam::max
                                        (
                                            maxPlaneError,
                                            Foam::mag
                                            (
                                                refN
                                              & (p-refP)
                                            )
                                        );
                                }
                            }

                            const bool v11bProbeComponent =
                                (v11bProbeNormalRejected || v11cCommitProvenNormalRejected)
                             && v11bNormalGeometryOK
                             && v11bNormalThresholdFailed
                             && !normalOK;

                            if
                            (
                                !normalOK
                             && !v11bProbeComponent
                            )
                            {
                                ++v9cRejectedNormal;

                                Info
                                    << "CFMITCH V9C VIRTUAL MERGE:"
                                    << " patch="
                                    << bp.patchName()
                                    << " owner=" << ownCell
                                    << " componentFaces="
                                    << component.size()
                                    << " oldBadFaces="
                                    << oldBadFaces
                                    << " minNormalCos="
                                    << minNormalCos
                                    << " eligible=no"
                                    << " reason=normal"
                                    << endl;

                                continue;
                            }

                            if( v11bProbeComponent )
                            {
                                ++v9cRejectedNormal;

                                Info
                                    << "CFMITCH V11B NORMAL_GATE_BYPASS:"
                                    << " patch=" << bp.patchName()
                                    << " owner=" << ownCell
                                    << " componentFaces=" << component.size()
                                    << " oldBadFaces=" << oldBadFaces
                                    << " minNormalCos=" << minNormalCos
                                    << " probeOnly=yes"
                                    << endl;
                            }

                            // Semantic periodic patches are planar.
                            // 1e-4 of component span remains extremely
                            // conservative (~10-50 nm for these Rotor faces)
                            // while avoiding V9A's picometre-scale gate.
                            const scalar planeTol =
                                Foam::max
                                (
                                    scalar(1e-10),
                                    scalar(1e-4)
                                   *Foam::max
                                    (
                                        clusterScale,
                                        scalar(1e-12)
                                    )
                                );

                            if
                            (
                                maxPlaneError
                              > planeTol
                              && !v11bProbeComponent
                            )
                            {
                                ++v9cRejectedPlane;

                                Info
                                    << "CFMITCH V9C VIRTUAL MERGE:"
                                    << " patch="
                                    << bp.patchName()
                                    << " owner=" << ownCell
                                    << " componentFaces="
                                    << component.size()
                                    << " oldBadFaces="
                                    << oldBadFaces
                                    << " planeError="
                                    << maxPlaneError
                                    << " planeTol="
                                    << planeTol
                                    << " minNormalCos="
                                    << minNormalCos
                                    << " eligible=no"
                                    << " reason=plane"
                                    << endl;

                                continue;
                            }

                            // ------------------------------------------
                            // Component edge incidence.
                            // ------------------------------------------

                            typedef
                                std::pair<label,label>
                                V9CEdge;

                            std::map<V9CEdge,label>
                                edgeCount;

                            bool manifoldOK = true;

                            forAll(component, ci)
                            {
                                const face& f =
                                    v9cFaces
                                    [
                                        component[ci]
                                    ];

                                forAll(f, fp)
                                {
                                    label a =
                                        f[fp];

                                    label b =
                                        f.nextLabel(fp);

                                    if( a == b )
                                    {
                                        manifoldOK = false;
                                        break;
                                    }

                                    if( b < a )
                                        std::swap(a,b);

                                    const V9CEdge e(a,b);

                                    std::map
                                    <
                                        V9CEdge,
                                        label
                                    >::iterator eIter =
                                        edgeCount.find(e);

                                    if
                                    (
                                        eIter
                                     == edgeCount.end()
                                    )
                                    {
                                        edgeCount.insert
                                        (
                                            std::make_pair
                                            (
                                                e,
                                                label(1)
                                            )
                                        );
                                    }
                                    else
                                    {
                                        ++(eIter->second);

                                        if
                                        (
                                            eIter->second > 2
                                        )
                                        {
                                            manifoldOK =
                                                false;

                                            break;
                                        }
                                    }
                                }

                                if( !manifoldOK )
                                    break;
                            }

                            if( !manifoldOK )
                            {
                                ++v9cRejectedManifold;

                                Info
                                    << "CFMITCH V9C VIRTUAL MERGE:"
                                    << " patch="
                                    << bp.patchName()
                                    << " owner=" << ownCell
                                    << " componentFaces="
                                    << component.size()
                                    << " oldBadFaces="
                                    << oldBadFaces
                                    << " eligible=no"
                                    << " reason=nonManifold"
                                    << endl;

                                continue;
                            }

                            // ------------------------------------------
                            // Boundary edges occur exactly once.
                            // A single-disk component must have degree 2
                            // at every perimeter point and form one loop.
                            // ------------------------------------------

                            std::map
                            <
                                label,
                                DynamicList<label>
                            > perimeterNeighbours;

                            label nPerimeterEdges = 0;

                            V9CEdge firstPerimeterEdge
                            (
                                -1,
                                -1
                            );

                            for
                            (
                                std::map
                                <
                                    V9CEdge,
                                    label
                                >::const_iterator eIter =
                                    edgeCount.begin();
                                eIter != edgeCount.end();
                                ++eIter
                            )
                            {
                                if( eIter->second != 1 )
                                    continue;

                                const label a =
                                    eIter->first.first;

                                const label b =
                                    eIter->first.second;

                                if( nPerimeterEdges == 0 )
                                {
                                    firstPerimeterEdge =
                                        eIter->first;
                                }

                                perimeterNeighbours[a]
                                    .append(b);

                                perimeterNeighbours[b]
                                    .append(a);

                                ++nPerimeterEdges;
                            }

                            bool perimeterOK =
                                nPerimeterEdges >= 3;

                            if( perimeterOK )
                            {
                                for
                                (
                                    std::map
                                    <
                                        label,
                                        DynamicList<label>
                                    >::const_iterator pIter =
                                        perimeterNeighbours
                                       .begin();
                                    pIter
                                     != perimeterNeighbours
                                       .end();
                                    ++pIter
                                )
                                {
                                    if
                                    (
                                        pIter->second.size()
                                     != 2
                                    )
                                    {
                                        perimeterOK = false;
                                        break;
                                    }
                                }
                            }

                            DynamicList<label> perimeter;

                            if( perimeterOK )
                            {
                                labelHashSet visited;

                                const label startPoint =
                                    firstPerimeterEdge.first;

                                label previousPoint = -1;
                                label currentPoint =
                                    startPoint;

                                for
                                (
                                    label step=0;
                                    step<nPerimeterEdges;
                                    ++step
                                )
                                {
                                    if
                                    (
                                        visited.found
                                        (
                                            currentPoint
                                        )
                                    )
                                    {
                                        perimeterOK =
                                            false;

                                        break;
                                    }

                                    visited.insert
                                    (
                                        currentPoint
                                    );

                                    perimeter.append
                                    (
                                        currentPoint
                                    );

                                    std::map
                                    <
                                        label,
                                        DynamicList<label>
                                    >::const_iterator pIter =
                                        perimeterNeighbours
                                       .find(currentPoint);

                                    if
                                    (
                                        pIter
                                     == perimeterNeighbours
                                       .end()
                                     || pIter->second.size()
                                        != 2
                                    )
                                    {
                                        perimeterOK =
                                            false;

                                        break;
                                    }

                                    const DynamicList<label>&
                                        nbr =
                                            pIter->second;

                                    label nextPoint =
                                        nbr[0];

                                    if
                                    (
                                        nextPoint
                                     == previousPoint
                                    )
                                    {
                                        nextPoint =
                                            nbr[1];
                                    }

                                    previousPoint =
                                        currentPoint;

                                    currentPoint =
                                        nextPoint;
                                }

                                if
                                (
                                    currentPoint
                                 != startPoint
                                 || perimeter.size()
                                    != nPerimeterEdges
                                 || visited.size()
                                    != nPerimeterEdges
                                )
                                {
                                    perimeterOK = false;
                                }
                            }

                            if( !perimeterOK )
                            {
                                ++v9cRejectedPerimeter;

                                Info
                                    << "CFMITCH V9C VIRTUAL MERGE:"
                                    << " patch="
                                    << bp.patchName()
                                    << " owner=" << ownCell
                                    << " componentFaces="
                                    << component.size()
                                    << " oldBadFaces="
                                    << oldBadFaces
                                    << " perimeterEdges="
                                    << nPerimeterEdges
                                    << " eligible=no"
                                    << " reason=perimeter"
                                    << endl;

                                continue;
                            }

                            // ------------------------------------------
                            // Build the hypothetical merged polygon.
                            // ------------------------------------------

                            face merged
                            (
                                perimeter.size()
                            );

                            forAll(perimeter, pi)
                            {
                                merged[pi] =
                                    perimeter[pi];
                            }

                            point mergedFc(vector::zero);
                            vector mergedFa(vector::zero);

                            if
                            (
                                !v9cFaceGeometry
                                (
                                    merged,
                                    mergedFc,
                                    mergedFa
                                )
                            )
                            {
                                ++v9cRejectedPerimeter;
                                continue;
                            }

                            // Orient like the existing boundary faces.
                            if
                            (
                                (mergedFa & refFa)
                              < scalar(0)
                            )
                            {
                                face reversed
                                (
                                    merged.size()
                                );

                                forAll(merged, mi)
                                {
                                    reversed[mi] =
                                        merged
                                        [
                                            merged.size()
                                          - 1
                                          - mi
                                        ];
                                }

                                merged = reversed;

                                if
                                (
                                    !v9cFaceGeometry
                                    (
                                        merged,
                                        mergedFc,
                                        mergedFa
                                    )
                                )
                                {
                                    ++v9cRejectedPerimeter;
                                    continue;
                                }
                            }

                            if
                            (
                                (mergedFa & refFa)
                              <= scalar(0)
                            )
                            {
                                ++v9cRejectedPerimeter;
                                continue;
                            }

                            // ------------------------------------------
                            // Exact current owner centre.
                            // ------------------------------------------

                            point oldOwnCc(vector::zero);
                            scalar oldSignedVol = 0;

                            if
                            (
                                !v9cCellCentre
                                (
                                    ownCell,
                                    nullptr,
                                    nullptr,
                                    nullptr,
                                    oldOwnCc,
                                    oldSignedVol
                                )
                            )
                            {
                                ++v9cRejectedCellCentre;
                                continue;
                            }

                            // Current exact max skew of every fragment in
                            // this component.
                            scalar oldMaxSkew = 0;

                            forAll(component, ci)
                            {
                                point fc(vector::zero);
                                vector fa(vector::zero);

                                if
                                (
                                    !v9cFaceGeometry
                                    (
                                        v9cFaces
                                        [
                                            component[ci]
                                        ],
                                        fc,
                                        fa
                                    )
                                )
                                {
                                    continue;
                                }

                                oldMaxSkew =
                                    Foam::max
                                    (
                                        oldMaxSkew,
                                        v9cBoundarySkew
                                        (
                                            v9cFaces
                                            [
                                                component[ci]
                                            ],
                                            fc,
                                            fa,
                                            oldOwnCc
                                        )
                                    );
                            }

                            // ------------------------------------------
                            // Virtual topology:
                            //
                            // remove every fragment in the component,
                            // insert exactly one merged boundary polygon,
                            // and reconstruct this cell's Foundation centre.
                            // ------------------------------------------

                            labelHashSet removedFaces;

                            forAll(component, ci)
                            {
                                removedFaces.insert
                                (
                                    component[ci]
                                );
                            }

                            point virtualOwnCc(vector::zero);
                            scalar virtualSignedVol = 0;

                            if
                            (
                                !v9cCellCentre
                                (
                                    ownCell,
                                    &removedFaces,
                                    &mergedFc,
                                    &mergedFa,
                                    virtualOwnCc,
                                    virtualSignedVol
                                )
                            )
                            {
                                ++v9cRejectedCellCentre;
                                continue;
                            }

                            const scalar centreShift =
                                mag
                                (
                                    virtualOwnCc
                                  - oldOwnCc
                                );

                            v9cLargestCentreShift =
                                Foam::max
                                (
                                    v9cLargestCentreShift,
                                    centreShift
                                );

                            const scalar virtualSkew =
                                v9cBoundarySkew
                                (
                                    merged,
                                    mergedFc,
                                    mergedFa,
                                    virtualOwnCc
                                );

                            ++v9cValidVirtualComponents;

                            const bool volumeSignOK =
                                oldSignedVol > scalar(0)
                             && virtualSignedVol
                                > scalar(0);

                            const bool virtualSkewOK =
                                virtualSkew
                              < scalar(4.0);

                            const bool improves =
                                virtualSkew
                              < oldMaxSkew;

                            const bool v11bWouldPassVirtualProof =
                                volumeSignOK
                             && virtualSkewOK
                             && improves;

                            // CFMITCH V11B HARD SAFETY INTERLOCK:
                            // probe components can NEVER enter V9D staging.
                            const bool v11cEscalatedEligible =
                                v11bProbeComponent
                             && v11cCommitProvenNormalRejected
                             && v11bWouldPassVirtualProof;

                            // CFMITCH V11C:
                            // The normal/plane tests remain conservative pre-screens.
                            // A failed pre-screen may be overridden only by the complete
                            // exact virtual topology proof already used by V9C/V9D.
                            const bool eligible =
                                (
                                    !v11bProbeComponent
                                 && v11bWouldPassVirtualProof
                                )
                             || v11cEscalatedEligible;

                            if( v11cEscalatedEligible )
                            {
                                Info
                                    << "CFMITCH V11C ESCALATED MERGE:"
                                    << " patch=" << bp.patchName()
                                    << " owner=" << ownCell
                                    << " componentFaces=" << component.size()
                                    << " oldBadFaces=" << oldBadFaces
                                    << " oldMaxSkew=" << oldMaxSkew
                                    << " virtualMergedSkew=" << virtualSkew
                                    << " oldVol=" << oldSignedVol
                                    << " virtualVol=" << virtualSignedVol
                                    << " relativeVolumeChange="
                                    << Foam::mag(virtualSignedVol-oldSignedVol)
                                      /(Foam::mag(oldSignedVol)+VSMALL)
                                    << " centreShift=" << centreShift
                                    << " planeError=" << maxPlaneError
                                    << " planeTol=" << planeTol
                                    << " minNormalCos=" << minNormalCos
                                    << " proof=passed"
                                    << " staging=yes"
                                    << endl;
                            }

                            if( v11bProbeComponent )
                            {
                                Info
                                    << "CFMITCH V11B NORMAL_REJECT_PROBE:"
                                    << " patch=" << bp.patchName()
                                    << " owner=" << ownCell
                                    << " ownerFaces=" << v9cCells[ownCell].size()
                                    << " componentFaces=" << component.size()
                                    << " perimeterPoints=" << merged.size()
                                    << " oldBadFaces=" << oldBadFaces
                                    << " oldMaxSkew=" << oldMaxSkew
                                    << " virtualMergedSkew=" << virtualSkew
                                    << " oldVol=" << oldSignedVol
                                    << " virtualVol=" << virtualSignedVol
                                    << " centreShift=" << centreShift
                                    << " clusterScale=" << clusterScale
                                    << " planeError=" << maxPlaneError
                                    << " planeTol=" << planeTol
                                    << " planeErrorRatio="
                                    << maxPlaneError/(planeTol + VSMALL)
                                    << " minNormalCos=" << minNormalCos
                                    << " planeWouldPass="
                                    << (maxPlaneError <= planeTol ? "yes" : "no")
                                    << " volumeSignOK="
                                    << (volumeSignOK ? "yes" : "no")
                                    << " virtualSkewOK="
                                    << (virtualSkewOK ? "yes" : "no")
                                    << " improves="
                                    << (improves ? "yes" : "no")
                                    << " wouldPassVirtualProof="
                                    << (v11bWouldPassVirtualProof ? "yes" : "no")
                                    << " committed="
                                    << (v11cEscalatedEligible ? "yes" : "no")
                                    << endl;
                            }

                            if( eligible )
                            {
                                ++v9cEligibleComponents;

                                v9cEligibleOldBadFaces +=
                                    oldBadFaces;

                                v9cWorstEligibleMergedSkew =
                                    Foam::max
                                    (
                                        v9cWorstEligibleMergedSkew,
                                        virtualSkew
                                    );

                                // ----------------------------------------
                                // V9D physical staging.
                                //
                                // Components are disjoint because each
                                // boundary face has exactly one owner and
                                // the V9C traversal partitions each
                                // same-owner/same-patch group.
                                // ----------------------------------------

                                if( component.size() < 2 )
                                {
                                    FatalErrorIn
                                    (
                                        "CFMITCH V9D staging"
                                    )
                                        << "Eligible component unexpectedly "
                                        << "contains fewer than two faces"
                                        << abort(FatalError);
                                }

                                const label keeperFace =
                                    component[0];

                                if
                                (
                                    keeperFace < 0
                                 || keeperFace >= label(v9dRemoveFace.size())
                                )
                                {
                                    FatalErrorIn
                                    (
                                        "CFMITCH V9D staging"
                                    )
                                        << "Keeper face out of range: "
                                        << keeperFace
                                        << abort(FatalError);
                                }

                                if
                                (
                                    v9dReplacementFaces.find(keeperFace)
                                 != v9dReplacementFaces.end()
                                 || v9dRemoveFace[keeperFace]
                                )
                                {
                                    FatalErrorIn
                                    (
                                        "CFMITCH V9D staging"
                                    )
                                        << "Overlapping keeper face "
                                        << keeperFace
                                        << abort(FatalError);
                                }

                                v9dReplacementFaces.insert
                                (
                                    std::make_pair
                                    (
                                        keeperFace,
                                        merged
                                    )
                                );


                                for
                                (
                                    label ci=1;
                                    ci<label(component.size());
                                    ++ci
                                )
                                {
                                    const label removeFaceI =
                                        component[ci];

                                    if
                                    (
                                        removeFaceI < 0
                                     || removeFaceI
                                        >= label(v9dRemoveFace.size())
                                    )
                                    {
                                        FatalErrorIn
                                        (
                                            "CFMITCH V9D staging"
                                        )
                                            << "Removal face out of range: "
                                            << removeFaceI
                                            << abort(FatalError);
                                    }

                                    if
                                    (
                                        removeFaceI == keeperFace
                                     || v9dRemoveFace[removeFaceI]
                                     || v9dReplacementFaces.find(removeFaceI)
                                        != v9dReplacementFaces.end()
                                    )
                                    {
                                        FatalErrorIn
                                        (
                                            "CFMITCH V9D staging"
                                        )
                                            << "Overlapping V9D face "
                                            << removeFaceI
                                            << abort(FatalError);
                                    }

                                    v9dRemoveFace[removeFaceI] =
                                        true;

                                    ++v9dFacesToRemove;
                                }

                                ++v9dStoredComponents;

                                Info
                                    << "CFMITCH V9D STAGE:"
                                    << " patch="
                                    << bp.patchName()
                                    << " owner="
                                    << ownCell
                                    << " keeperFace="
                                    << keeperFace
                                    << " componentFaces="
                                    << component.size()
                                    << " removeFaces="
                                    << component.size()-1
                                    << " perimeterPoints="
                                    << merged.size()
                                    << " oldBadFaces="
                                    << oldBadFaces
                                    << " oldMaxSkew="
                                    << oldMaxSkew
                                    << " virtualMergedSkew="
                                    << virtualSkew
                                    << endl;
                            }
                            else if
                            (
                                !v11bProbeComponent
                             && (!virtualSkewOK || !improves)
                            )
                            {
                                ++v9cRejectedVirtualSkew;
                            }

                            Info
                                << "CFMITCH V9C VIRTUAL MERGE:"
                                << " patch="
                                << bp.patchName()
                                << " owner="
                                << ownCell
                                << " ownerFaces="
                                << v9cCells[ownCell].size()
                                << " componentFaces="
                                << component.size()
                                << " perimeterPoints="
                                << merged.size()
                                << " oldBadFaces="
                                << oldBadFaces
                                << " oldMaxSkew="
                                << oldMaxSkew
                                << " virtualMergedSkew="
                                << virtualSkew
                                << " oldVol="
                                << oldSignedVol
                                << " virtualVol="
                                << virtualSignedVol
                                << " centreShift="
                                << centreShift
                                << " planeError="
                                << maxPlaneError
                                << " planeTol="
                                << planeTol
                                << " minNormalCos="
                                << minNormalCos
                                << " eligible="
                                << (eligible ? "yes" : "no")
                                << " reason="
                                << (
                                       eligible
                                     ? "proven"
                                     : (
                                           !volumeSignOK
                                         ? "volume"
                                         : (
                                               !virtualSkewOK
                                             ? "mergedSkew"
                                             : "noImprovement"
                                           )
                                       )
                                   )
                                << endl;

                            if
                            (
                                oldMaxSkew
                              > scalar(7.0)
                             || virtualSkew
                              > scalar(4.0)
                            )
                            {
                                Info
                                    << "CFMITCH V9C PERIMETER:"
                                    << " patch="
                                    << bp.patchName()
                                    << " owner="
                                    << ownCell
                                    << " points=";

                                forAll(merged, mi)
                                {
                                    Info
                                        << (
                                               mi == 0
                                             ? "("
                                             : " "
                                           )
                                        << merged[mi];
                                }

                                Info << ")" << endl;
                            }
                        }
                    }
                }

                const label v9cPredictedTotalGt4 =
                    Foam::max
                    (
                        label(0),
                        v9cOFBefore.highSkewFaces
                      - v9cEligibleOldBadFaces
                    );

                Info
                    << "CFMITCH V9C SUMMARY:"
                    << " ownerGroups="
                    << v9cOwnerGroups
                    << " badOwnerGroups="
                    << v9cBadOwnerGroups
                    << " components="
                    << v9cComponents
                    << " badComponents="
                    << v9cBadComponents
                    << " periodicBadFacesSeen="
                    << v9cPeriodicBadFacesSeen
                    << " singletonBadComponents="
                    << v9cSingletonBadComponents
                    << " rejectedNormal="
                    << v9cRejectedNormal
                    << " rejectedPlane="
                    << v9cRejectedPlane
                    << " rejectedManifold="
                    << v9cRejectedManifold
                    << " rejectedPerimeter="
                    << v9cRejectedPerimeter
                    << " rejectedCellCentre="
                    << v9cRejectedCellCentre
                    << " rejectedVirtualSkew="
                    << v9cRejectedVirtualSkew
                    << " validVirtualComponents="
                    << v9cValidVirtualComponents
                    << " eligibleComponents="
                    << v9cEligibleComponents
                    << " eligibleOldBadFaces="
                    << v9cEligibleOldBadFaces
                    << " predictedTotalGt4="
                    << v9cPredictedTotalGt4
                    << " worstEligibleMergedSkew="
                    << v9cWorstEligibleMergedSkew
                    << " largestCentreShift="
                    << v9cLargestCentreShift
                    << " topologyChanged=no"
                    << endl;

                Info
                    << "CFMITCH V9C COMPLETE:"
                    << " virtual proof complete"
                    << endl;

                // ========================================================
                // CFMITCH V9D PHYSICAL COMMIT
                // ========================================================

                if
                (
                    v9dStoredComponents
                 != v9cEligibleComponents
                 || label(v9dReplacementFaces.size())
                    != v9cEligibleComponents
                )
                {
                    FatalErrorIn
                    (
                        "CFMITCH V9D physical commit"
                    )
                        << "Staging mismatch:"
                        << " eligibleComponents="
                        << v9cEligibleComponents
                        << " storedComponents="
                        << v9dStoredComponents
                        << " replacementFaces="
                        << v9dReplacementFaces.size()
                        << abort(FatalError);
                }

                Info
                    << "CFMITCH V9D PLAN:"
                    << " components="
                    << v9dStoredComponents
                    << " replacementFaces="
                    << v9dReplacementFaces.size()
                    << " facesToRemove="
                    << v9dFacesToRemove
                    << " exactGt4Before="
                    << v9cOFBefore.highSkewFaces
                    << " predictedGt4After="
                    << v9cPredictedTotalGt4
                    << " coordinatesMoved=no"
                    << endl;

                if( v9dStoredComponents > 0 )
                {

                    const meshStateSnapshot v9dSnapshot(mesh_);
                    polyMeshGenModifier v9dModifier(mesh_);

                    faceListPMG& v9dFacesAccess =
                        v9dModifier.facesAccess();

                    for
                    (
                        std::map<label,face>::const_iterator
                            repIter =
                                v9dReplacementFaces.begin();
                        repIter != v9dReplacementFaces.end();
                        ++repIter
                    )
                    {
                        const label keeperFace =
                            repIter->first;

                        if
                        (
                            keeperFace < 0
                         || keeperFace
                            >= label(v9dFacesAccess.size())
                        )
                        {
                            FatalErrorIn
                            (
                                "CFMITCH V9D physical commit"
                            )
                                << "Keeper face out of range during commit: "
                                << keeperFace
                                << abort(FatalError);
                        }

                        v9dFacesAccess[keeperFace] =
                            repIter->second;
                    }


                    Info
                        << "CFMITCH V9D COMMIT:"
                        << " rewrittenFaces="
                        << v9dReplacementFaces.size()
                        << " removingSiblingFaces="
                        << v9dFacesToRemove
                        << endl;

                    // Native polyMeshGenModifier machinery updates:
                    //   * boundary patch start/size
                    //   * cell face addressing
                    //   * face subsets
                    //   * topology-derived addressing


                    v9dModifier.removeFaces
                    (
                        v9dRemoveFace
                    );

                    // Interior fan-centre points which were referenced only
                    // by the removed fragments are now intentionally orphaned.
                    // Compact them; retained XYZ coordinates are unchanged.
                    v9dModifier.removeUnusedVertices();


                    v9dModifier.clearTopologyAddressing();

                    mesh_.clearAddressingData();

                    // ----------------------------------------------------
                    // Hard native topology/geometry checks.
                    // ----------------------------------------------------

                    const bool v9dUnusedPoints =
                        polyMeshGenChecks::checkPoints
                        (
                            mesh_,
                            false
                        );

                    labelHashSet v9dNegVol;
                    labelHashSet v9dBadPyr;
                    labelHashSet v9dOpenCells;

                    polyMeshGenChecks::checkCellVolumes
                    (
                        mesh_,
                        false,
                        &v9dNegVol
                    );

                    polyMeshGenChecks::checkFacePyramids
                    (
                        mesh_,
                        false,
                        -SMALL,
                        &v9dBadPyr
                    );

                    polyMeshGenChecks::checkClosedCells
                    (
                        mesh_,
                        false,
                        0.5,
                        &v9dOpenCells
                    );

                    // ----------------------------------------------------
                    // Exact Foundation/OpenFOAM post-commit evaluator.
                    // ----------------------------------------------------

                    CFMitchOFHardQuality v9dOFAfter;

                    evaluateOpenFOAMHardQuality
                    (
                        mesh_,
                        v9dOFAfter,
                        false,
                        nullptr,
                        true
                    );

                    printOpenFOAMCandidateQuality
                    (
                        "V9D_POST_COMMIT",
                        v9dOFAfter
                    );

                    const scalar v9dSkewTol =
                        scalar(1e-12)
                       *Foam::max
                        (
                            scalar(1),
                            Foam::mag
                            (
                                v9cOFBefore.maxSkew
                            )
                        );

                    const bool v9dHardClean =
                        v9dNegVol.size() == 0
                     && v9dBadPyr.size() == 0
                     && v9dOpenCells.size() == 0
                     && !v9dUnusedPoints
                     && v9dOFAfter.signedNegVolCells == 0
                     && v9dOFAfter.pyramidErrors == 0
                     && v9dOFAfter.errorNonOrthFaces.size() == 0
                     && v9dOFAfter.zeroFaceCells == 0
                     && v9dOFAfter.centreFallbackCells == 0;

                    const bool v9dSkewImproved =
                        v9dOFAfter.highSkewFaces
                          < v9cOFBefore.highSkewFaces
                     && v9dOFAfter.maxSkew
                          <= v9cOFBefore.maxSkew
                           + v9dSkewTol;

                    Info
                        << "CFMITCH V9D RESULT:"
                        << " hardClean="
                        << (v9dHardClean ? "yes" : "no")
                        << " negVol="
                        << v9dNegVol.size()
                        << " badPyramids="
                        << v9dBadPyr.size()
                        << " openCells="
                        << v9dOpenCells.size()
                        << " unusedPoints="
                        << (v9dUnusedPoints ? "bad" : "ok")
                        << " nonOrthErrors="
                        << v9dOFAfter.errorNonOrthFaces.size()
                        << " skewGt4="
                        << v9cOFBefore.highSkewFaces
                        << "->"
                        << v9dOFAfter.highSkewFaces
                        << " predicted="
                        << v9cPredictedTotalGt4
                        << " maxSkew="
                        << v9cOFBefore.maxSkew
                        << "->"
                        << v9dOFAfter.maxSkew
                        << " faces="
                        << v9cFaceCountBefore
                        << "->"
                        << mesh_.faces().size()
                        << " pointsAfter="
                        << mesh_.points().size()
                        << " coordinatesMoved=no"
                        << endl;

                    if
                    (
                        !v9dHardClean
                     || !v9dSkewImproved
                    )
                    {
                        // The merge made the mesh worse: undo it and continue.
                        WarningIn("cartesianMeshGenerator::generateMesh()")
                            << "Periodic face merge rejected (hardClean="
                            << v9dHardClean << ", skewImproved="
                            << v9dSkewImproved << "); restoring the mesh"
                            << " from before the merge" << endl;

                        if( !v9dSnapshot.restore(mesh_) )
                        {
                            FatalErrorIn("cartesianMeshGenerator::generateMesh()")
                                << "Could not restore the mesh after a rejected"
                                << " periodic face merge" << exit(FatalError);
                        }
                    }

                    if
                    (
                        !auditFinalAddressing
                        (
                            "V9D_POST_MERGE"
                        )
                    )
                    {
                        FatalErrorIn
                        (
                            "CFMITCH V9D physical commit"
                        )
                            << "Invalid addressing after V9D merge"
                            << abort(FatalError);
                    }

                    Info
                        << "CFMITCH V9D ACCEPTED:"
                        << " components="
                        << v9dStoredComponents
                        << " removedFaces="
                        << v9dFacesToRemove
                        << " skewGt4="
                        << v9cOFBefore.highSkewFaces
                        << "->"
                        << v9dOFAfter.highSkewFaces
                        << " maxSkew="
                        << v9cOFBefore.maxSkew
                        << "->"
                        << v9dOFAfter.maxSkew
                        << endl;
                }
                else
                {
                    Info
                        << "CFMITCH V9D:"
                        << " no proven components to commit"
                        << endl;
                }
            }
        }
}


// ---------------------------------------------------------------------------
// Renumber (bandwidth) and apply renameBoundary, rebuilding and auditing
// owner/neighbour addressing after each.
// ---------------------------------------------------------------------------
void cartesianMeshGenerator::renumberAndRenameBoundaries()
{
    scopeTimer timer_("cartesianMeshGenerator::renumberAndRenameBoundaries");



        polyMeshGenModifier(mesh_).clearTopologyAddressing();

        if( !auditFinalAddressing("PRE_RENUMBER_REBUILT") )
        {
            FatalErrorIn
            (
                "cartesianMeshGenerator final addressing"
            )
                << "Invalid addressing before renumberMesh"
                << abort(FatalError);
        }


        renumberMesh();


        polyMeshGenModifier(mesh_).clearTopologyAddressing();

        if( !auditFinalAddressing("POST_RENUMBER_REBUILT") )
        {
            FatalErrorIn
            (
                "cartesianMeshGenerator final addressing"
            )
                << "Invalid addressing after renumberMesh"
                << abort(FatalError);
        }

        // Compact any points orphaned by renumbering before validation.
        {
            mesh_.clearAddressingData();
            const bool unusedAfterRenumber =
                polyMeshGenChecks::checkPoints(mesh_, false);
            if( unusedAfterRenumber )
            {
                Info << "Post-renumber cleanup: removing unused vertices" << endl;
                polyMeshGenModifier(mesh_).removeUnusedVertices();
                mesh_.clearAddressingData();
                const bool unusedAfterCleanup =
                    polyMeshGenChecks::checkPoints(mesh_, false);
                Info << "Post-renumber cleanup: unusedPoints bad->"
                     << (unusedAfterCleanup ? "bad" : "ok") << endl;
            }
            else
            {
                Info << "Post-renumber cleanup: no unused vertices found" << endl;
            }
        }

        // Validate immediately after renumbering.
        {
            mesh_.clearAddressingData();
            labelHashSet negAfterRenumber;
            labelHashSet pyrAfterRenumber;
            polyMeshGenChecks::checkCellVolumes(mesh_, false, &negAfterRenumber);
            polyMeshGenChecks::checkFacePyramids(mesh_, false, -SMALL, &pyrAfterRenumber);
            Info << "Post-renumber validation: negVol=" << negAfterRenumber.size()
                 << " badPyramids=" << pyrAfterRenumber.size() << endl;

            CFMitchOFHardQuality postRenumberOF;
            evaluateOpenFOAMHardQuality
            (
                mesh_, postRenumberOF, false
            );
            printOpenFOAMCandidateQuality("POST_RENUMBER", postRenumberOF);
        }

        replaceBoundaries();


        // Boundary replacement may invalidate face-classification caches.
        polyMeshGenModifier(mesh_).clearTopologyAddressing();

        if( !auditFinalAddressing("POST_REPLACE_REBUILT") )
        {
            FatalErrorIn
            (
                "cartesianMeshGenerator final addressing"
            )
                << "Invalid addressing after replaceBoundaries"
                << abort(FatalError);
        }
}


// ---------------------------------------------------------------------------
// Final validity count after renaming; optional local rescue of negative
// cells introduced late (meshDict postBLRescue*).
// ---------------------------------------------------------------------------
void cartesianMeshGenerator::postRenameNegativeCellRescue()
{

        // FINAL DEBUG:
        // Validate mesh immediately after boundary replacement/renaming.
        // This tells us whether final checkMesh failures are already present
        // in-memory before mesh_.write(), or appear only after write/read.
        {
            labelHashSet finalNegCells;
            labelHashSet finalBadPyrFaces;

            polyMeshGenChecks::checkCellVolumes(mesh_, false, &finalNegCells);
            polyMeshGenChecks::checkFacePyramids
            (
                mesh_,
                false,
                -SMALL,
                &finalBadPyrFaces
            );


            Info << "FINAL internal validation after replaceBoundaries: "
                 << "negVol=" << finalNegCells.size()
                 << " badPyramids=" << finalBadPyrFaces.size()
                 << endl;


            //- MESHHISTORY logged here -- after BL and replaceBoundaries
            //- so it reflects true final mesh state.
            if( finalNegCells.size() > 0
             && (
                    meshHistory_ == MeshHistory::CleanNatural
                 || meshHistory_ == MeshHistory::CleanPromoted
                )
            )
            {
                Info << "MESHHISTORY: final validation found "
                     << finalNegCells.size()
                     << " negVol cells after BL/replaceBoundaries -- demoting "
                     << meshHistoryName(meshHistory_)
                     << " to DirtyRecoverable" << endl;
                meshHistory_ = MeshHistory::DirtyRecoverable;
            }
            Info << "MESHHISTORY meshHistory="
                 << meshHistoryName(meshHistory_)
                 << endl;

            // Write final negative-volume cell centres for spatial diagnostics.

            // Defect atlas: bad pyramid face centroids with full patch
            // attribution (direct + nearest boundary for internal faces).
            // Mirrors negVol dump strategy so both CSVs are joinable.


        }
}


// ---------------------------------------------------------------------------
// Report how much of each layered wall received its boundary layers.
// ---------------------------------------------------------------------------
void cartesianMeshGenerator::reportLayerCoverage()
{

        // BL effective coverage report
        if( blLayerScale_.size() > 0 )
        {
            const meshSurfaceEngine mse(mesh_);
            const labelList& bPoints = mse.boundaryPoints();
            const VRWGraph& pointFaces = mse.pointFaces();
            const labelList& facePatch = mse.boundaryFacePatches();
            const PtrList<boundaryPatch>& boundaries = mesh_.boundaries();

            labelList patchTotal(boundaries.size(), 0);
            labelList patchBL(boundaries.size(), 0);

            forAll(bPoints, bpI)
            {
                const bool hasBL =
                    bpI < label(blLayerScale_.size())
                 && blLayerScale_[bpI] >= 0.01;

                labelHashSet countedPatches;
                forAllRow(pointFaces, bpI, pfI)
                {
                    const label pI = facePatch[pointFaces(bpI, pfI)];
                    if( pI < 0 || pI >= label(boundaries.size()) ) continue;
                    if( countedPatches.found(pI) ) continue;
                    countedPatches.insert(pI);
                    ++patchTotal[pI];
                    if( hasBL ) ++patchBL[pI];
                }
            }

            Info << "BL effective coverage per patch:" << endl;
            forAll(boundaries, patchI)
            {
                const scalar pct =
                    patchTotal[patchI] > 0
                  ? 100.0 * patchBL[patchI] / patchTotal[patchI]
                  : 0.0;
                Info << "  " << boundaries[patchI].patchName()
                     << ": " << patchBL[patchI] << "/" << patchTotal[patchI]
                     << " (" << pct << "%)" << endl;
                runSummary::coverage
                (
                    boundaries[patchI].patchName(), patchBL[patchI], patchTotal[patchI]
                );
            }
        }


}


} // End namespace Foam
