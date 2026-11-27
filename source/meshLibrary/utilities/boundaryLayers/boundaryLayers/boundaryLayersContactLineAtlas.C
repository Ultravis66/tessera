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
    BL contact line atlas -- edge-based boundary contact classification.
    Output: blContactLineAtlas.csv (diagnostic only, no policy changes)

    buildBLContactPointPolicy(): builds per-point contact class map,
    consumed by blblSharp suppression block when useContactLinePolicy=true.

    buildBLCapCellCandidates(): identifies HardBLBL blade/endwall contacts
    for cap cell topology (diagnostic only, gated by useHardBLBLCapCells).

    writeCapCellRoutingAtlas(): proves pKey/otherVrts_ routing before
    any asymmetric vertex assignment.
\*---------------------------------------------------------------------------*/

#include "boundaryLayers.H"
#include "meshSurfaceEngine.H"
#include "meshSurfacePartitioner.H"
#include "OFstream.H"
#include "PatchRoleMap.H"
#include "IOdictionary.H"

namespace Foam
{

namespace
{
    label contactTypeToClass(const word& contactType)
    {
        if( contactType == "TripleJunction" )          return 1;
        if( contactType == "HardBLBL" )                return 2;
        if( contactType == "ModerateBLBL" )            return 3;
        if( contactType == "MildBLBL" )                return 4;
        if( contactType == "SmoothBLBL" )              return 5;
        if( contactType == "FlowBoundaryTermination" ) return 6;
        if( contactType == "PeriodicSeam" )            return 7;
        return 0;
    }
}

// Patch roles come from the meshDict registered with the case (empty if absent).
static dictionary meshDictionary(const polyMeshGen& mesh)
{
    const Time& runTime = mesh.returnTime();
    if( runTime.foundObject<IOdictionary>("meshDict") )
        return runTime.lookupObject<IOdictionary>("meshDict");
    return dictionary();
}

static word classifyContactEdge
(
    const label nBL,
    const label nTerm,
    const label nNeutral,
    const scalar angleDeg,
    const bool tripleJunction,
    const bool flowTermination
)
{
    if( tripleJunction )             return "TripleJunction";
    if( nBL == 2 )
    {
        if( angleDeg < 15.0 )        return "SmoothBLBL";
        if( angleDeg < 40.0 )        return "MildBLBL";
        if( angleDeg < 75.0 )        return "ModerateBLBL";
        return "HardBLBL";
    }
    if( nBL == 1 && nTerm == 1 )
    {
        if( flowTermination )
            return "FlowBoundaryTermination";
        return "LayerTermination";
    }
    if( nBL == 1 && nNeutral == 1 )  return "PeriodicSeam";
    return "Unknown";
}

struct ContactEdgeResult
{
    label  bp0, bp1;
    label  pA, pB;
    scalar minDot, angleDeg;
    bool   tripleJunction;
    bool   bp0TripleJunction;
    bool   bp1TripleJunction;
    word   contactType;
    word   nonTripleContactType;
};

static bool classifyEdge
(
    const label eI,
    const edgeList& edges,
    const VRWGraph& edgeFaces,
    const labelList& boundaryFacePatches,
    const vectorField& faceNormals,
    const Map<label>& globalToBP,
    const VRWGraph& pPatches,
    const boolList& isBL,
    const boolList& isTerm,
    const boolList& isNeutral,
    const boolList& isFlowTermination,
    const label nPatches,
    ContactEdgeResult& result
)
{
    if( edgeFaces.sizeOfRow(eI) != 2 ) return false;

    const label fA = edgeFaces(eI, 0);
    const label fB = edgeFaces(eI, 1);
    if( fA < 0 || fB < 0 ) return false;
    if( fA >= label(boundaryFacePatches.size()) ) return false;
    if( fB >= label(boundaryFacePatches.size()) ) return false;

    result.pA = boundaryFacePatches[fA];
    result.pB = boundaryFacePatches[fB];
    if( result.pA < 0 || result.pB < 0 ) return false;
    if( result.pA >= nPatches || result.pB >= nPatches ) return false;
    if( result.pA == result.pB ) return false;

    label nBL = 0, nTerm = 0, nNeutral = 0;
    if( isBL[result.pA] ) ++nBL;
    else if( isTerm[result.pA] ) ++nTerm;
    else ++nNeutral;
    if( isBL[result.pB] ) ++nBL;
    else if( isTerm[result.pB] ) ++nTerm;
    else ++nNeutral;
    if( nBL == 0 ) return false;

    vector nA = faceNormals[fA]; nA /= mag(nA) + VSMALL;
    vector nB = faceNormals[fB]; nB /= mag(nB) + VSMALL;
    result.minDot = nA & nB;
    result.angleDeg =
        Foam::acos(Foam::max(scalar(-1), Foam::min(scalar(1), result.minDot)))
        * 180.0 / M_PI;

    const edge& e = edges[eI];
    Map<label>::const_iterator it0 = globalToBP.find(e[0]);
    Map<label>::const_iterator it1 = globalToBP.find(e[1]);
    result.bp0 = (it0 != globalToBP.end()) ? it0() : -1;
    result.bp1 = (it1 != globalToBP.end()) ? it1() : -1;

    result.tripleJunction = false;
    result.bp0TripleJunction = false;
    result.bp1TripleJunction = false;
    // Per-endpoint triple-junction detection.
    // REQUIREMENT: the edge itself must be a BL/BL edge (both pA and pB
    // are BL patches). A BL/neutral edge (blade/periodic) can never be a
    // true triple junction -- it is always PeriodicSeam. Only a BL/BL
    // edge endpoint that also touches a neutral or term patch is genuine.
    // Without this gate, blade/periodic endpoints that also touch hub get
    // incorrectly stamped TripleJunction causing hard suppression.
    //
    // A point is triple if the edge is BL/BL AND the endpoint touches:
    //   (a) 3+ BL patches, OR
    //   (b) 2+ BL patches AND at least 1 non-BL patch (term or neutral)
    const bool edgeIsBLBL = isBL[result.pA] && isBL[result.pB];
    for( label ei = 0; ei < 2; ++ei )
    {
        const label bpI = (ei == 0) ? result.bp0 : result.bp1;
        if( bpI < 0 ) continue;
        label nBLPatches      = 0;
        label nTermPatches    = 0;
        label nNeutralPatches = 0;
        forAllRow(pPatches, bpI, pI)
        {
            const label patchI = pPatches(bpI, pI);
            if( patchI < 0 || patchI >= nPatches ) continue;
            if( isBL[patchI] )           ++nBLPatches;
            else if( isTerm[patchI] )    ++nTermPatches;
            else if( isNeutral[patchI] ) ++nNeutralPatches;
        }
        const bool isTriple =
            edgeIsBLBL &&
            (
                (nBLPatches >= 3) ||
                (nBLPatches >= 2 && (nTermPatches + nNeutralPatches) >= 1)
            );
        if( ei == 0 ) result.bp0TripleJunction = isTriple;
        else          result.bp1TripleJunction = isTriple;
        if( isTriple ) result.tripleJunction = true;
    }

    const label termPatch =
        isTerm[result.pA] ? result.pA :
        (isTerm[result.pB] ? result.pB : -1);
    const bool flowTermination =
        termPatch >= 0 && termPatch < nPatches && isFlowTermination[termPatch];

    // Non-triple fallback: used for per-endpoint stamping so only the
    // actual junction point gets class 1, not its neighbor.
    result.nonTripleContactType = classifyContactEdge
    (
        nBL, nTerm, nNeutral,
        result.angleDeg,
        false,
        flowTermination
    );
    result.contactType = classifyContactEdge
    (
        nBL, nTerm, nNeutral,
        result.angleDeg,
        result.tripleJunction,
        flowTermination
    );

    return true;
}

// ---------------------------------------------------------------------------
// Build per-point policy map
// ---------------------------------------------------------------------------
void boundaryLayers::buildBLContactPointPolicy() const
{
    blContactPointClass_.clear();

    const meshSurfaceEngine& mse = surfaceEngine();
    const edgeList& edges = mse.edges();
    const VRWGraph& edgeFaces = mse.edgeFaces();
    const labelList& boundaryFacePatches = mse.boundaryFacePatches();
    const vectorField& faceNormals = mse.faceNormals();
    const labelList& bPoints = mse.boundaryPoints();
    const meshSurfacePartitioner& mPart = surfacePartitioner();
    const VRWGraph& pPatches = mPart.pointPatches();

    Map<label> globalToBP;
    forAll(bPoints, bpI)
        globalToBP.insert(bPoints[bpI], bpI);

    const label nPatches = patchNames_.size();
    boolList isBL(nPatches, false);
    boolList isTerm(nPatches, false);
    boolList isNeutral(nPatches, false);
    forAll(patchNames_, pI)
    {
        if( pI >= label(patchRole_.size()) ) continue;
        if( patchRole_[pI] == 0 ) isBL[pI] = true;
        else if( patchRole_[pI] == 1 ) isTerm[pI] = true;
        else if( patchRole_[pI] == 2 ) isNeutral[pI] = true;
    }

    // Flow inlets/outlets are the patches with the "inletOutlet" role.
    const PatchRoleMap roles(meshDictionary(mesh_));
    boolList isFlowTermination(nPatches, false);
    forAll(patchNames_, pI)
        isFlowTermination[pI] = roles.hasRole(patchNames_[pI], "inletOutlet");

    label nClassified = 0;

    forAll(edges, eI)
    {
        ContactEdgeResult r;
        if( !classifyEdge(eI, edges, edgeFaces, boundaryFacePatches,
                faceNormals, globalToBP, pPatches,
                isBL, isTerm, isNeutral, isFlowTermination, nPatches, r) )
            continue;

        // Per-endpoint stamping: triple junction points get class 1,
        // their non-triple neighbors get the non-triple contact class.
        // This prevents over-suppression bleeding along the contact line.
        const label baseCls = contactTypeToClass(r.nonTripleContactType);

        for( label ei = 0; ei < 2; ++ei )
        {
            const label bpI = (ei == 0) ? r.bp0 : r.bp1;
            if( bpI < 0 ) continue;
            const bool pointTriple =
                (ei == 0) ? r.bp0TripleJunction : r.bp1TripleJunction;
            const label cls = pointTriple ? 1 : baseCls;
            if( cls == 0 ) continue;
            if( !blContactPointClass_.found(bpI) )
            {
                blContactPointClass_.insert(bpI, cls);
                ++nClassified;
            }
            else if( cls < blContactPointClass_[bpI] )
            {
                blContactPointClass_[bpI] = cls;
            }
        }
    }

    Info << "BL contact-line policy: classified " << nClassified
         << " boundary points from edge atlas" << endl;
}

// ---------------------------------------------------------------------------
// Write diagnostic CSV atlas
// ---------------------------------------------------------------------------


// ---------------------------------------------------------------------------
// Build HardBLBL cap cell candidate map (no geometry change)
// ---------------------------------------------------------------------------
void boundaryLayers::buildBLCapCellCandidates() const
{
    blCapCellEndwallPatch_.clear();
    blCapCellBladePatch_.clear();
    blCapCellEndwallPKey_.clear();
    blCapCellBladePKey_.clear();

    if( !useHardBLBLCapCells_ ) return;

    const meshSurfaceEngine& mse = surfaceEngine();
    const edgeList& edges = mse.edges();
    const VRWGraph& edgeFaces = mse.edgeFaces();
    const labelList& boundaryFacePatches = mse.boundaryFacePatches();
    const vectorField& faceNormals = mse.faceNormals();
    const labelList& bPoints = mse.boundaryPoints();
    Map<label> globalToBP;
    forAll(bPoints, bpI)
        globalToBP.insert(bPoints[bpI], bpI);

    const meshSurfacePartitioner& mPart = surfacePartitioner();
    const VRWGraph& pPatches = mPart.pointPatches();

    const label nPatches = patchNames_.size();
    boolList isBL(nPatches, false);
    boolList isEndwall(nPatches, false);
    boolList isBlade(nPatches, false);
    const PatchRoleMap roles(meshDictionary(mesh_));

    forAll(patchNames_, pI)
    {
        if( pI >= label(patchRole_.size()) ) continue;
        if( patchRole_[pI] == 0 )
        {
            isBL[pI] = true;
            const word& pn = patchNames_[pI];
            if( roles.hasRole(pn, "hub") || roles.hasRole(pn, "shroud") )
                isEndwall[pI] = true;
            else if( roles.hasRole(pn, "blade") )
                isBlade[pI] = true;
        }
    }

    label nCandidates = 0;
    label nDuplicateSame = 0;
    label nConflicts = 0;
    label nContaminated = 0;

    forAll(edges, eI)
    {
        if( edgeFaces.sizeOfRow(eI) != 2 ) continue;

        const label fA = edgeFaces(eI, 0);
        const label fB = edgeFaces(eI, 1);
        if( fA < 0 || fB < 0 ) continue;
        if( fA >= label(boundaryFacePatches.size()) ) continue;
        if( fB >= label(boundaryFacePatches.size()) ) continue;

        const label pA = boundaryFacePatches[fA];
        const label pB = boundaryFacePatches[fB];
        if( pA < 0 || pB < 0 || pA >= nPatches || pB >= nPatches ) continue;
        if( pA == pB || !isBL[pA] || !isBL[pB] ) continue;

        // HardBLBL only (angle > 75deg)
        vector nA = faceNormals[fA]; nA /= mag(nA) + VSMALL;
        vector nB = faceNormals[fB]; nB /= mag(nB) + VSMALL;
        const scalar minDot = nA & nB;
        const scalar angleDeg =
            Foam::acos(Foam::max(scalar(-1), Foam::min(scalar(1), minDot)))
            * 180.0 / M_PI;
        if( angleDeg < 75.0 ) continue;

        // Must be blade/endwall pair
        if( !((isEndwall[pA] && isBlade[pB]) || (isEndwall[pB] && isBlade[pA])) )
            continue;

        const label endwallPatch = isEndwall[pA] ? pA : pB;
        const label bladePatch   = isBlade[pA]   ? pA : pB;

        const edge& e = edges[eI];
        for( label ei = 0; ei < 2; ++ei )
        {
            const label gp = (ei == 0) ? e[0] : e[1];
            Map<label>::const_iterator it = globalToBP.find(gp);
            if( it == globalToBP.end() ) continue;
            const label bpI = it();

            // Skip endpoints that touch periodic, inlet, outlet, or any
            // patch beyond the blade/endwall pair. These are triple/corner
            // junction points where cap topology is unsafe.
            bool contaminated = false;
            forAllRow(pPatches, bpI, pI)
            {
                const label patchI = pPatches(bpI, pI);
                if( patchI < 0 || patchI >= nPatches ) continue;
                if( patchI == endwallPatch || patchI == bladePatch ) continue;
                // Any other patch (neutral/term/extra BL) contaminates
                contaminated = true;
                break;
            }
            if( contaminated ) { ++nContaminated; continue; }

            if( !blCapCellEndwallPatch_.found(bpI) )
            {
                blCapCellEndwallPatch_.insert(bpI, endwallPatch);
                blCapCellBladePatch_.insert(bpI, bladePatch);
                blCapCellEndwallPKey_.insert(bpI, -1);
                blCapCellBladePKey_.insert(bpI, -1);
                ++nCandidates;
            }
            else
            {
                //- Point already assigned -- check for conflicts
                const bool sameEndwall =
                    (blCapCellEndwallPatch_[bpI] == endwallPatch);
                const bool sameBlade =
                    (blCapCellBladePatch_[bpI] == bladePatch);
                if( sameEndwall && sameBlade )
                    ++nDuplicateSame;
                else
                {
                    ++nConflicts;
                    if( nConflicts <= 3 )
                        Info << "CAP_CONFLICT: bpI=" << bpI
                             << " existing=(" << patchNames_[blCapCellEndwallPatch_[bpI]]
                             << "+" << patchNames_[blCapCellBladePatch_[bpI]] << ")"
                             << " new=(" << patchNames_[endwallPatch]
                             << "+" << patchNames_[bladePatch] << ")" << endl;
                }
            }
        }
    }

    Info << "BL cap cell candidates: " << nCandidates
         << " new, " << nDuplicateSame << " duplicate-same,"
         << " " << nConflicts << " conflicts,"
         << " " << nContaminated << " contaminated-skipped" << endl;
}

// ---------------------------------------------------------------------------
// Write cap cell pKey routing diagnostic CSV
// Called after patchKey_ is populated inside createNewVertices
// ---------------------------------------------------------------------------


// ---------------------------------------------------------------------------
// Cap cell geometry dry-run atlas (no new vertices, no behavior change)
// Computes proposed endwall cap vertex position and writes CSV for inspection.
// ---------------------------------------------------------------------------


} // End namespace Foam
