/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | cfMesh: A library for mesh generation
   \\    /   O peration     |
    \\  /    A nd           | Author: Franjo Juretic (franjo.juretic@c-fields.com)
     \\/     M anipulation  | Copyright (C) Creative Fields, Ltd.
-------------------------------------------------------------------------------
License
    This file is part of cfMesh.

    cfMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version.

    cfMesh is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with cfMesh.  If not, see <http://www.gnu.org/licenses/>.

Application
    Generates cartesian mesh

Description
    - takes a triangulated surface and generates a cartesian mesh

\*---------------------------------------------------------------------------*/

#include <set>
#include "argList.H"
#include "cartesianMeshGenerator.H"
#include <cstdlib>
#include <memory>
#include <chrono>
#include <functional>
#include "threadBudget.H"
#include "runSummary.H"
#include "meshQualitySettings.H"
#include "cutCellMesher.H"
#include "flatFaces.H"
#include "scopeTimer.H"
#include "polyMeshGen.H"
#include <stdexcept>
#include "OStringStream.H"

#include <algorithm>
#include <map>
#include <tuple>

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace
{

// A late validity repair runs after the source octree has gone away.
// Retain the snapped measurements only if all patch faces still have
// exactly the measured geometry. Point and cell renumbering is harmless.
// Only the rare on-disk rescue allocates this snapshot.
class MeasuredBoundary
{
    std::vector<word> names, types;
    std::vector<label> sizes;
    std::vector<scalar> coordinates;

public:
    explicit MeasuredBoundary(const polyMeshGen& mesh)
    {
        for( const auto& patch:mesh.boundaries() )
        {
            names.push_back(patch.patchName());
            types.push_back(patch.patchType());
            sizes.push_back(patch.patchSize());
            for( label i=0; i<patch.patchSize(); ++i )
            {
                const face& f=mesh.faces()[patch.patchStart()+i];
                sizes.push_back(f.size());
                for( const label v:f )
                    for( direction j=0; j<3; ++j )
                        coordinates.push_back(mesh.points()[v][j]);
            }
        }
    }

    bool matches(const polyMeshGen& mesh) const
    {
        const auto& bnd=mesh.boundaries();
        if( size_t(bnd.size())!=names.size() ) return false;
        size_t k=0, at=0;
        forAll(bnd,p)
        {
            const auto& patch=bnd[p];
            if( patch.patchName()!=names[p] || patch.patchType()!=types[p]
             || patch.patchSize()!=sizes[k++] ) return false;
            for( label i=0; i<patch.patchSize(); ++i )
            {
                const face& f=mesh.faces()[patch.patchStart()+i];
                if( f.size()!=sizes[k++] ) return false;
                for( const label v:f )
                    for( direction j=0; j<3; ++j )
                        if( mesh.points()[v][j]!=coordinates[at++] ) return false;
            }
        }
        return true;
    }
};

//- Optional meshDict block that turns on the skewness-driven refinement loop:
//
//  meshQuality
//  {
//      targetMaxSkewness     3.5;   // refine wherever a face exceeds this
//      maxRefinementPasses   4;     // remeshing passes after the first one
//      faceTetPasses         0;     // passes made for face-tet failures alone
//      minRefinementCellSize 1e-5;  // never refine below this cell size
//                                   // (default maxCellSize/256, and at least
//                                   //  3x the widest open seam in the surface)
//  }
// Settings of the quality loop: see meshQualitySettings.H (on by default)
struct qualitySettings : public meshQualitySettings
{
    word closedWall;
    scalar recoveryTolerance = 0;
    bool compareSheet = false, fullSheetRun = false;

    explicit qualitySettings(const dictionary& meshDict) : meshQualitySettings(meshDict)
    {
        if( meshDict.isDict("boundaryLayers") )
        {
            const dictionary& bl = meshDict.subDict("boundaryLayers");
            // Existing dictionaries explicitly requesting two-pass recovery
            // retain that path. Only a paired comparison changes the first run.
            if( bl.lookupOrDefault<Switch>("compareSheetRecovery",false)
             && bl.lookupOrDefault<Switch>("preRefBLAutoRepair",false) )
            {
                const word method=bl.lookupOrDefault<word>
                    ("boundaryLayerArchitecture","legacyEnhanced");
                compareSheet=method=="legacyEnhanced" || method=="constraintPlanner";
                const dictionary& workflow=meshDict.subOrEmptyDict("workflowControls");
                fullSheetRun=active && !Pstream::parRun() && !workflow.found("stopAfter")
                    && !workflow.lookupOrDefault<bool>("restartFromLatestStep",false);
            }
        }
        // Preserve the historical handling of a missing or non-dictionary cutCell entry.
        if( !meshDict.isDict("cutCell") ) return;
        // schema-path: cutCell = /cutCell
        const dictionary& cutCell = meshDict.subDict("cutCell");
        closedWall = cutCell.lookupOrDefault<word>("recoverClosedWall", word());
        if( closedWall.empty() ) return;
        recoveryTolerance = cutCell.lookupOrDefault<scalar>("recoveryMaxDistance", 0);
        if( !cutCells || !active || !std::isfinite(recoveryTolerance) || recoveryTolerance <= 0 )
            throw std::runtime_error("recoverClosedWall needs cut cells, meshQuality enabled and a positive recoveryMaxDistance.");
        const dictionary& workflow = meshDict.isDict("workflowControls") // schema-path: workflow = /workflowControls
            ? meshDict.subDict("workflowControls") : dictionary::null;
        if( meshDict.found("anisotropicSources") || workflow.found("stopAfter")
         || workflow.lookupOrDefault<bool>("restartFromLatestStep", false) )
            throw std::runtime_error("Closed-wall recovery requires a complete run in the original coordinate system.");
    }

    scalar seamRefinementCellSize = 0;   // floor near open seams of the surface
};


// Reuse meshLayerWalk's column definition with in-memory areas and volumes.
// Do not trade away another patch, first-height distribution or depth for a
// better aggregate failure count. Missing measurements cannot authorise a swap.
using sheetProfile = std::vector<cartesianMeshGenerator::sheetPatch>;
const label sheetTrialLimit=200000;
bool protectsSheet(const sheetProfile& before, const sheetProfile& after)
{
    if( before.empty() || before.size()!=after.size() ) return false;
    const auto similar=[](scalar a, scalar b)
    {
        return a==0 || (b>=0.95*a && b<=1.05*a);
    };
    bool covered=false, safe=true;
    for(size_t i=0; i<before.size(); ++i)
    {
        const auto& a=before[i];
        const auto& b=after[i];
        const bool ok=a.name==b.name && mag(b.area-a.area)<=0.005*a.area
            && b.covered+1e-6>=a.covered && b.full+1e-6>=a.full
            && b.overCap<=a.overCap+1e-6
            && similar(a.h05,b.h05) && similar(a.h50,b.h50) && similar(a.h95,b.h95);
        safe=safe && ok;
        covered=covered || b.covered>0;
        Info<< "Sheet comparison: " << a.name
            << " coverage " << a.covered << " -> " << b.covered
            << " full " << a.full << " -> " << b.full
            << " above first cap " << a.overCap << " -> " << b.overCap
            << " first height (p05 median p95) (" << a.h05 << " " << a.h50 << " " << a.h95
            << ") -> (" << b.h05 << " " << b.h50 << " " << b.h95 << ")"
            << (ok ? "" : " REJECTED") << endl;
    }
    return safe && covered;
}


qualitySettings readQualitySettings(const Time& runTime)
{
    // Not registered: the generator registers its own meshDict.
    const IOdictionary meshDict
    (
        IOobject
        (
            "meshDict",
            runTime.system(),
            runTime,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );
    return qualitySettings(meshDict);
}


//- Add one sphere refinement per cluster of skewed faces, at half the local cell
//  size. Returns the number of spheres added.
label addRefinementSpheres
(
    const std::vector<cartesianMeshGenerator::skewSite>& sites,
    const qualitySettings& settings,
    const cartesianMeshGenerator& generator,
    const label pass,
    dictionary& refinements,
    const bool wider=false,
    const bool compact=false
)
{
    // Cluster sites on a grid of twice the smallest local cell size.
    scalar grid = GREAT;
    for(const auto& s : sites)
        grid = Foam::min(grid, 2*s.cellSize);

    std::map<std::tuple<long, long, long>, std::vector<label>> clusters;
    for( label i = 0; i < label(sites.size()); ++i )
    {
        const point& c = sites[i].centre;
        clusters
        [
            std::make_tuple
            (
                long(std::floor(c.x()/grid)),
                long(std::floor(c.y()/grid)),
                long(std::floor(c.z()/grid))
            )
        ].push_back(i);
    }

    label nAdded = 0, number = 0;
    for(const auto& cluster : clusters)
    {
        point centre(point::zero);
        scalar h = GREAT;
        for(const label i : cluster.second)
        {
            centre += sites[i].centre;
            h = Foam::min(h, sites[i].cellSize);
        }
        centre /= scalar(cluster.second.size());

        scalar cellSize = 0.5*h;
        bool contact=false;
        for( label i : cluster.second ) if( sites[i].contact ) contact=true;
        scalar radius = (contact ? 4 : wider ? 5 : compact ? 2 : 3)*h;
        for(const label i : cluster.second)
            radius = Foam::max(radius, mag(sites[i].centre - centre) + 2*h);
        // (a box of the octree is divided when its middle lies in the sphere: a small face in the corner of a box four
        // times its size asked for nothing, and the mesh came out the same)
        const scalar box = generator.octreeCellSizeAt(centre);
        if( box < GREAT ) radius = Foam::max(radius, 0.87*box);
        // (and finer than the box there: half of a face twice as long as its box asked for the size it had, and the
        // next mesh was the same)
        if( box < GREAT && cellSize > 0.75*box ) cellSize = 0.5*box;
        // (but not more than eight times as fine at once: the sphere is as wide as that box. For a sliver of a face, 128 times
        // smaller than its cell, a snapped mesh of 9000 cells became one of 5.3 million)
        if( box < GREAT ) cellSize = Foam::max(cellSize, 0.125*box);

        // Near an open seam, refining to cells smaller than the seam floor
        // lets the outside flood fill leak into the domain.
        scalar floor = settings.minRefinementCellSize;
        if
        (
            settings.seamRefinementCellSize > floor
         && generator.distanceToOpenSeam(centre)
          < radius + 4*settings.seamRefinementCellSize
        )
            floor = settings.seamRefinementCellSize;

        // Octree widths are coordinate differences. A nominal half
        // step can round just below the floor. Round up to it only
        // within floating-point tolerance, never below the floor.
        if( contact && cellSize<floor && floor-cellSize<=1e-12*floor )
            cellSize=floor;
        if( cellSize < floor )
            continue;

        dictionary sphere;
        sphere.add("type", word("sphere"));
        sphere.add("centre", centre);
        sphere.add("radius", radius);
        sphere.add("cellSize", cellSize);
        // (the next number that is free: the same pass may have asked for others already, and a name twice is left out)
        word name;
        do name = "qualityPass" + Foam::name(pass) + "_" + Foam::name(number++);
        while( refinements.found(name) );
        refinements.add(name, sphere);
        ++nAdded;
    }

    return nAdded;
}


word worstLocation(const std::vector<cartesianMeshGenerator::skewSite>& sites)
{
    if( sites.empty() )
        return word();
    label worst = 0;
    for( label i = 0; i < label(sites.size()); ++i )
        if( sites[i].skewness > sites[worst].skewness )
            worst = i;
    OStringStream os;
    os << " at " << sites[worst].centre << " (local size " << sites[worst].cellSize << ")";
    return word(os.str(), false);
}

} // End anonymous namespace


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

static int generateMesh(Time& runTime)
{

    // thread count requested by the user, before any stage pins one thread
    threadBudget::record();
    const std::string casePath = runTime.path();
    runSummary::set("case", casePath);
    runSummary::set("threads", threadBudget::requested());

    qualitySettings settings = readQualitySettings(runTime);

    // The generator is heap-allocated: it is large and must not live on main's stack.
    autoPtr<cartesianMeshGenerator> generator;
    dictionary refinements;
    scalar bestSkewness = GREAT;
    scalar bestNonOrtho = 0;
    label bestErrors = labelMax;
    bool bestLayers = false;
    label nonImproving = 0;
    label bestFaceTets = labelMax;
    label bestLinks = -1;
    label bestLowWeight = labelMax;
    label bestPass = -1;
    label bareAtErrors = 0;             // how often the layers were left out where checkMesh rejects a face
    label errorsAtBare = 0;             // the wrong faces there were then, and the rest of that mesh
    label faceTetsAtBare = -1;
    scalar skewAtBare = 0;
    label floorLowered = 0;             // how often the smallest size was halved for places that still fail
    scalar referenceVolume = 0;
    labelList referencePatchSizes;
    sourceSymmetryPlanes bestSymmetryPlanes;
    scalar bestVolume = 0;
    labelList bestPatchSizes;

    if( settings.active )
    {
        runSummary::set("targetMaxSkewness", settings.targetMaxSkewness);
        runSummary::set("maxAcceptableSkewness", settings.maxAcceptableSkewness);
        cutCellMesher::acceptedSkewness() = settings.maxAcceptableSkewness;
        cutCellMesher::smallestRefinedCell() = settings.minRefinementCellSize;
    }

    const auto requireWalls = [&]()
    {
        const word missing = generator->missingRequiredCutWall();
        if( missing.empty() ) return true;
        const std::string reason = "Input wall " + std::string(missing)
            + " has no faces in the cut mesh. Check local resolution or the fluid domain.";
        if( bestPass < 0 ) throw std::runtime_error(reason);
        Info<< "Quality loop: " << reason.c_str() << " Keeping the previous complete pass." << endl;
        return false;
    };

    // The mesh with the soundest wall of those made so far in this quality pass, in the rounds of the retreat
    // and in the fallback (boundaryLayers/layerFallback), with what it takes to make it again. Not only the
    // mesh each series of rounds ends with: thinning the layers further can damage a wall that was sound.
    struct fallbackState
    {
        cutCellMesher::wallDamage damage;
        std::pair<label, scalar> check = std::pair<label, scalar>(0, 0);
        label pass = -1;
        std::vector<cutCellMesher::layerRetreat> spots, bare;
        bool edges = false, keepCells = false;
        std::vector<cutCellMesher::layerRetreat> keepPlaces;
        dictionary refinements;
        std::vector<std::shared_ptr<cutCellMesher::meshPiece>> windows;     // made since the last whole mesh
    };
    fallbackState soundest;
    // The last whole mesh, and what the windows made since have for it: the whole mesh is put together from
    // them (cutCellMesher::splicePieces). CFMESH_WINDOW_REMAKE in the environment: it is made again instead.
    std::shared_ptr<cutCellMesher::meshPiece> lastWhole;
    std::vector<std::shared_ptr<cutCellMesher::meshPiece>> windowPieces;
    bool putTogether = false;                   // the generator holds the next mesh already
    const bool mayPutTogether = !std::getenv("CFMESH_WINDOW_REMAKE");
    std::set<size_t> thinnedFrom;   // the damaged places from which rounds of thinning were begun in this quality pass
    label fallbackStage = 0;        // 0 not begun, 1 the sharp edges, 2 and up: bare places, wider each time
    label fallbackPass = 0, nFallbackKept = 0;
    word retreatPrefix("layerRetreat");
    label retreatRound = 0, nStripRounds = 0;
    using repairClock=std::chrono::steady_clock;
    auto spliceStart=repairClock::now();
    label keptWallCellsIn = -1;                 // the quality pass that switched cutCellMesher::keepWallCells on
    label nDamagedInARow = 0;                   // meshes with a damaged wall since the stage began
    const label damagedRounds = 3;
    bool fallbackRemaking = false, fallbackDone = false;
    const label lastFallbackStage = 4;
    // The stage that keeps the bad cells at the wall, tried in this series; the stage at hand is that one
    bool keepStageDone = false, keepStageNow = false;
    // Rounds on a window (cutCellMesher::remeshWindow): what to do at the places where a mesh failed is settled
    // on the grid round them alone, then the whole mesh is made once with it. Every round used to make the whole
    // mesh: a propeller of 18.7 million cells took 14 of them, two hours, for places that are a few percent of
    // its cells. Small meshes are made whole as before. CFMESH_RETREAT_WINDOWS: the number of cells from which
    // windows are used (0: never). (200 000: of the eight meshes of a rotor with 880 000 cells, 4.3 s each, the last
    // four were for 60, 5, 5 and 1 places)
    const label windowFrom = cutCellMesher::windowsFrom();
    // The size from which a finished mesh is not made again for the last few places that could be better
    const label largeFrom = 1000000;
    cutCellMesher::localRepairRounds() = false;
    label nWholeAgain = 0;                      // whole meshes made after windows in this quality pass
    // Moving the feet of a column that does not fit (cutLayerColumns.H) and thinning the layers there: where the wall
    // is damaged beside a moved column, its feet stay from then on, and the rounds and stages mend the wall. What does
    // not fit once they are done (heldColumns) is tried once more with its feet moved, last of all, and stays so only
    // where that leaves no damage. (0 not yet, 1 the mesh at hand is that try, 2 done)
    label lastFeet = 0, lastFeetTries = 0, nFeetTried = 0, nFeetBack = 0;
    std::vector<cutCellMesher::layerRetreat> heldColumns, feetSpotsWere;
    // What the rounds, the stages of the fallback and the further quality passes of a mesh may cost, counted
    // in whole meshes (boundaryLayers/repairBudget, 0: no limit): every mesh after the first counts 1 if it is whole,
    // a tenth and its share of the cells if it is a window, a fifth if it is put together from windows. Used up:
    // no further round, stage or pass; the mesh with the soundest wall is made whole and written. (A propeller whose
    // layers ended all round a thin rim went through 39 meshes in two hours and was stopped by the clock; one that
    // was sound but for 3 wall faces spent 20 of its 30 minutes on them.) Counted in meshes, not in seconds, so
    // that the same case gives the same mesh on any machine.
    // The budget is for repair that gets nowhere. Each time the damaged wall faces of a mesh are at most half of
    // what they were when the count last began, the count begins again; in all the repair may cost eight times the
    // budget. (With one count from the first mesh on, 1.5 ended two meshes that were being mended: a high-lift
    // wing of 11 M cells at 7 damaged faces, after 22551, 1878, 657, 47, 142, which the next stage mended, and one
    // of 15 M at 2145, after 31432 and 5104. Both had passed before there was a budget.)
    scalar repairBudget = -1, repairSpent = 0, repairAtProgress = 0;
    label progressMark = -1;
    bool firstMesh = true, budgetSaid = false;
    const label maxWholeAgain = 4;
    label wholeCells = 0;
    std::vector<cutCellMesher::remeshWindow> windowsUsed;       // since the last whole mesh
    label placesBefore = -1;                    // places left in the window before, where its wall was sound
    label damageExpected = 0;                   // what the windows left, where nothing more could be done
    bool windowIsWhole = false;                 // the last window asked for would have been nearly the whole mesh
    fallbackState wholeBest;                    // the whole mesh with the soundest wall of this quality pass
    cutCellMesher::remeshWindow& window = cutCellMesher::window();
    window.clear();
    cutCellMesher::wallDamage bestDamage;       // of the mesh written
    cutCellMesher::missingPart bestMissing;

    bool refinedWall = false;
    label refinedLost = 0;          // rounds of finer cells where part of the surface is missing, and how many there may be
    label lostRounds = 2;
    label damagedBefore = -1;       // wall faces off the surface in the pass before
    label errorsBefore = 0;         // validity errors of the pass before
    label bareRounds = 0;           // passes that left sheet layers out where the wall was not right
    label bareFrom = 0;             // wall faces off the surface in the mesh before the last of those
    label barePass = -1;            // the last of those passes, and the places that had no layers before it
    std::vector<cutCellMesher::layerRetreat> bareBefore;

    const label hopeless = 1000;    // wall faces off the surface in a snapped mesh, from which another mesh does not help
    // Finer cells where the mesh leaves out part of the surface. The number of places
    const auto refineLostPlaces = [&](const cutCellMesher::wallDamage& damaged, const label pass) -> label
    {
        ++refinedLost;
        label nLost = 0, nFloor = 0, nLater = 0;
        for( const auto& p : damaged.lost )
        {
            // (never under the size the user asked for; under the usual one only as far as a cell needs to fit)
            const scalar size = settings.minRefinementAsked || damaged.missingCells > 0
                ? max(p.cellSize, settings.minRefinementCellSize) : p.cellSize;
            if( size > p.cellSize ) ++nFloor;
            // (a quarter of the cells there at a time, and more rounds: in the corner of a pocket the cell that fits is as
            // small as one likes. Asked for at once, a 64th, a snapped box of 4000 cells became one of 6.5 million, and
            // the pocket is there with cells a quarter of the size.)
            const scalar now = max(size, p.radius/(4*2.6));
            if( now > size ) ++nLater;
            dictionary sphere;
            sphere.add("type", word("sphere"));
            sphere.add("centre", p.at);
            sphere.add("radius", p.radius);
            sphere.add("cellSize", now);
            refinements.add(word("lostPatch" + Foam::name(pass) + "_" + Foam::name(nLost++)), sphere);
        }
        Info<< "Quality loop: finer cells in " << nLost << " places where the mesh leaves out part of the surface";
        if( nFloor ) Info<< "; in " << nFloor << " of them not as fine as would fit (meshQuality/minRefinementCellSize)";
        if( nLater ) Info<< "; in " << nLater << " of them finer still in the next mesh, if the surface is not in this one";
        lostRounds = nLater ? 4 : max(label(2), refinedLost);
        Info<< endl;
        return nLost;
    };
    bool lostBefore = false;        // the pass before had lost most of a patch
    label tetRetries = 0;
    label squashedRetries = 0, bestSquashed = 0;
    fallbackState junction;
    std::vector<cutCellMesher::layerRetreat> taper;
    scalar junctionWeight=0;
    bool trialTaper=false;
    // One optional final replay, using the saved pass's refinements rather
    // than the last (possibly rejected) grid. Never hold two meshes in RAM.
    fallbackState sheet;
    sheetProfile bestSheet;
    bool trialSheet=false, sheetWithoutLocal=false;
    scalar sheetWeight=0;
    const bool mayCompare=settings.compareSheet && settings.fullSheetRun
        && settings.closedWall.empty();
    if( settings.compareSheet )
        runSummary::set("sheetRecoveryComparison",mayCompare ? "no eligible failure" : "ineligible workflow");
    label wallAttempt = 0;
    bool wallOnceMore = false;
    bool noEarlyStop = false;       // a mesh given up half made was not made again for that: no more of it
    HashTable<word> protectedPatches;
    bool retryWithoutLocalLayers = false;
    const scalar smallestAtStart = settings.minRefinementCellSize;
    const label passesAsked = settings.maxRefinementPasses;
    // The sheet methods put a cell on every wall face, also where no layers fit: there it has next to no height, and where
    // the edge of a body is thinner than its cells some of them cannot be mended, whatever is left out beside them. (Two
    // sharp bodies through each other: no layers at any of 4305 wall points, and the same turned face.) Offset layers
    // are cut with the mesh and have no cells where none fit. They are made in place of the others when the best mesh
    // would be rejected, or its walls touch, with the first cell asked for, or as high as the sheet's were.
    const auto offsetInstead = [&](label& pass) -> bool
    {
        const dictionary& bl = generator->meshDict().subOrEmptyDict("boundaryLayers");
        if
        (
            bestPass < 0 || passesAsked < 1 || !(bestErrors || bestDamage.faces || bestDamage.holes || bestSkewness >= min(settings.maxAcceptableSkewness, scalar(4))
              || (bestLinks > 0 && wholeCells < largeFrom))
         || !settings.cutCells || Pstream::parRun() || !(bestLayers || generator->hasBoundaryLayers())
         || !generator->meshDict().found("boundaryLayers") || !cutCellMesher::offsetLayersInstead().empty()
         || cutCellMesher::offsetLayers(generator->meshDict())
         || !bl.lookupOrDefault<bool>("layerFallback", true)
         || generator->meshDict().subOrEmptyDict("anisotropicSources").size()
        ) return false;
        cutCellMesher::offsetLayersInstead() = generator->wallCellHeights();
        if( cutCellMesher::offsetLayersInstead().empty() ) return false;
        runSummary::set("layersOffsetFromPass", pass + 1);
        Info<< "Quality loop: the best mesh with "
            << bl.lookupOrDefault<word>("boundaryLayerArchitecture", "legacyEnhanced") << " is not right ("
            << bestErrors << " validity errors, " << bestDamage.faces << " damaged wall faces, " << bestDamage.holes
            << " holes, " << Foam::max(bestLinks, label(0)) << " places where walls touch, skewness " << bestSkewness << "); the layers of the next one are cut with the mesh, as offsetLayers"
            << " does (boundaryLayers/layerFallback no prevents it)" << endl;
        // (what was kept, left out or refined for the other layers does not hold for these: cells made finer in five
        // meshes for the sheet's bad cells made one of 150 000 cells, and 17 rounds, of one of 10 000. But the cells that
        // brought back a part of the wall that was missing: without them it is missing again)
        {
            dictionary found;
            forAllConstIter(IDLList<entry>, refinements, it)
                if( word(it().keyword()).compare(0, 9, "lostPatch") == 0 ) found.add(it());
            refinements = found;
        }
        // (nor is a trial of the sheet's going on, or to come)
        trialTaper = trialSheet = false;
        taper.clear();
        bestSheet = sheetProfile();
        cutCellMesher::layerRetreatSpots().clear();
        cutCellMesher::layerBareSpots().clear();
        cutCellMesher::layerEdgeFallback() = false;
        settings.minRefinementCellSize = smallestAtStart;
        floorLowered = 0;
        refinedLost = 0;
        lostRounds = 2;
        lostBefore = false;
        damagedBefore = -1;
        tetRetries = 0;
        squashedRetries = 0;
        repairBudget = -1;
        repairSpent = repairAtProgress = 0;
        progressMark = -1;
        cutCellMesher::keepWallCells() = false;
        cutCellMesher::keepWallPlaces().clear();
        cutCellMesher::sheetBareSpots().clear();
        keptWallCellsIn = -1;
        bareRounds = 0;
        refinedWall = false;
        nonImproving = 0;
        errorsBefore = 0;
        retryWithoutLocalLayers = false;
        ++pass;
        settings.maxRefinementPasses = pass + passesAsked;
        return true;
    };
    for(label pass = 0; ; )
    {
        const bool spliced=putTogether;
        const auto roundStart=spliced ? spliceStart : repairClock::now();
        if( !putTogether )
        {
            // Offset repairs may change only the extrusion on a whole-mesh retry, and
            // the retries of the other cut meshes only how the cells are cut.
            // The generator checks the complete refinement settings before reuse.
            cartesianMeshGenerator::keepOctree
            (
                window.active() || lastWhole ||
                (generator.valid() && cutCellMesher::enabled(generator->meshDict()))
            );
            // (what this loop would make the finished mesh again for; see below)
            cutCellMesher::stopEarly().missingWall = !noEarlyStop && !trialTaper && !trialSheet;
            cutCellMesher::stopEarly().damagedWall = cutCellMesher::stopEarly().missingWall && !cutCellMesher::keepWallCells()
                && !(fallbackDone && pass == fallbackPass);
            generator.clear();
            runSummary::beginPass(pass);
            cutCellMesher::wallCheckSizes().clear();
            generator.reset(new cartesianMeshGenerator
            (
                runTime, refinements, !retryWithoutLocalLayers, settings.compareSheet && !trialSheet
            ));
            if( !window.active() ) lastWhole.reset();
            else if( lastWhole ) windowPieces.push_back(generator->piece(&window));
            if( !firstMesh )
                repairSpent += window.active()
                    ? 0.1 + scalar(generator->nCells())/scalar(Foam::max(wholeCells, label(1))) : scalar(1);
        }
        else repairSpent += 0.2;
        firstMesh = false;
        // (offset layers only: the rounds and stages are theirs. A snapped mesh has only its quality passes, which
        // maxRefinementPasses limits, and the budget was never tried on one)
        if( repairBudget < 0 )
            repairBudget = cutCellMesher::offsetLayers(generator->meshDict())
              ? generator->meshDict().subOrEmptyDict("boundaryLayers").lookupOrDefault<scalar>("repairBudget", 1.5)
              : scalar(0);
        // (a small mesh, made whole every time in seconds, may cost sixteen times as many: its rounds are what
        // keeps its wall, and the most any test case takes is 14 meshes. A blade root of 240 000 cells with a wall
        // that no stage could mend went through 37 meshes in 13 minutes, each quality pass through all the stages
        // again, and was stopped by hand)
        // (The same work whatever the size: sixteen times as many up to a million cells, four times at four million,
        // once from sixteen million on. It was sixteen times under the size from which rounds go on windows and
        // once above it: of fifteen struts through a duct wall made on windows, 170 000 cells, three ran out of
        // meshes with 3 to 18 damaged faces left, and the stages they had not come to leave none.)
        const auto budgetAllowed = [&]()
        {
            return repairBudget*Foam::max(scalar(1), Foam::min(scalar(16), 16e6/Foam::max(scalar(wholeCells), scalar(1))));
        };
        const auto budgetSpent = [&]()
        {
            return repairBudget > 0
             && (repairSpent - repairAtProgress >= budgetAllowed() || repairSpent >= 8*budgetAllowed());
        };
        putTogether = false;
        if( !window.active() ) windowPieces.clear();
        const auto wholeFromWindows = [&]()
        {
            // (the window is done with: the next mesh is the whole one)
            window.clear();
            ++nWholeAgain;
            spliceStart=repairClock::now();
            putTogether = mayPutTogether && lastWhole && windowPieces.size() && generator->spliceWindows(*lastWhole, windowPieces);
            lastWhole.reset();
        };
        size_t damageSites = 0;
        {
            const auto& d=cutCellMesher::lastWallDamage();
            // A fingerprint of the damaged places. (Equal places can still improve after a later stage of the
            // fallback; only the rounds of thinning are not gone through again from the same places, see below.)
            std::vector<size_t> sites;
            if( d.places.size()<=4096 )
            {
                for( const auto& spot : d.places )
                {
                    size_t k=0;
                    for( label j=0; j<3; ++j ) k=k*131+std::hash<scalar>()(spot.at[j]);
                    sites.push_back(k);
                }
            }
            std::sort(sites.begin(),sites.end());
            size_t fingerprint=0;
            for( size_t key : sites ) fingerprint=131*fingerprint+key;
            damageSites=fingerprint;
            Info<< "Repair progress: pass=" << pass << " kind=" << (spliced ? "splice" : window.active() ? "window" : "whole")
                << " cells=" << generator->nCells() << " seconds="
                << std::chrono::duration<double>(repairClock::now()-roundStart).count()
                << " costMeshes=" << repairSpent << " wallFaces=" << d.faces-d.predictedInvalid-d.touching-d.missingInFaces
                << " measured=" << label(d.measured) << " predictedInvalid=" << d.predictedInvalid << " touching=" << d.touching << " missing=" << d.missing << " stage=" << (pass==fallbackPass ? fallbackStage : 0)
                << " places=" << label(d.places.size()) << " siteHash=" << std::to_string(fingerprint).c_str() << endl;

            scopeTimer::round(spliced ? "splice" : window.active() ? "window" : "whole");
        }
        // The optional junction trial is a single rebuild. A displaced
        // wall disqualifies it instead of starting another retreat loop.
        if( trialTaper && (cutCellMesher::lastWallDamage().faces
            || cutCellMesher::lastMissingPart().lost()) )
        {
            Info<< "Junction taper rejected by the wall check" << endl;
            if( offsetInstead(pass) ) continue;
            break;
        }
        if( !trialTaper && !trialSheet )
        {
            // Offset layers that could not be kept somewhere (a lump of wall as high as the
            // layers is left there): once more, with the layers thinned towards those places.
            const cutCellMesher::wallDamage damage = cutCellMesher::lastWallDamage();
            std::vector<cutCellMesher::layerRetreat>& failedNow = cutCellMesher::failedLayerSpots();
            if( window.active() )
                // (what fails at the open rim of the window is the window's doing. A face without a column is
                // noted at the wall point nearest to it: one of the rim is as far from that as the rim is wide)
                failedNow.erase
                (
                    std::remove_if(failedNow.begin(), failedNow.end(),
                        [&](const cutCellMesher::layerRetreat& s)
                        {
                            return !window.inCore(s.at)
                                || (s.src == 1 && s.full > 0 && s.depth > 1.5*s.full + 2*s.h);
                        }),
                    failedNow.end()
                );
            else
            {
                wholeCells = generator->nCells();
                // (from here on every mesh, whole or window, with the same rounds of repair at every place)
                if( wholeCells >= windowFrom ) cutCellMesher::localRepairRounds() = true;
            }
            // (after a stage without layers, only what is near a damaged wall: the columns without layers elsewhere
            // are no damage, and thinning towards them - 507 places, for 23 faces at 12 of them - damaged others)
            // (nor after the whole mesh put together from the windows: for one face at a seam of a car all 527 places
            // went into the next window, two million cells and 100 s, and as many were left)
            if( (window.active() || nWholeAgain > 0) && fallbackStage > 0 && damage.faces )
                failedNow.erase
                (
                    std::remove_if(failedNow.begin(), failedNow.end(),
                        [&](const cutCellMesher::layerRetreat& s)
                        {
                            const scalar reach = 2*(s.full + s.depth + s.h);
                            for( const cutCellMesher::layerRetreat& d : damage.places )
                                if( magSqr(d.at - s.at) < sqr(reach) ) return false;
                            return true;
                        }),
                    failedNow.end()
                );
            const std::vector<cutCellMesher::layerRetreat> failedHere(failedNow);
            // (within a cell of a damaged wall face no feet are moved from then on. Within the layers' thickness and the
            // depth of the damage, three cells and more, a car kept half the pockets that moving them had closed. In
            // the last try, only where a column was moved.) Whether there are any such places
            const auto keepFeetAtDamage = [&]() -> bool
            {
                const size_t before = cutCellMesher::keepFeetSpots().size();
                if( damage.faces )
                    for( const cutCellMesher::layerRetreat& d : damage.places )
                    {
                        bool beside = lastFeet != 1;
                        for( const point& c : cutCellMesher::lastMovedColumns() )
                            if( beside || magSqr(d.at - c) < sqr(d.h) ) { beside = true; break; }
                        if( !beside ) continue;
                        cutCellMesher::keepFeetSpots().push_back(d);
                        cutCellMesher::keepFeetSpots().back().clear = d.h;
                    }
                return cutCellMesher::keepFeetSpots().size() > before;
            };
            const auto useWindow = [&](const std::vector<cutCellMesher::layerRetreat>& places)
            {
                if( wholeCells < windowFrom || nWholeAgain >= maxWholeAgain ) return;
                std::vector<cutCellMesher::layerRetreat> at(places);
                for( cutCellMesher::layerRetreat& s : at ) s.h = Foam::max(s.h, generator->octreeCellSizeAt(s.at));
                const bool fromWhole = !window.active();
                window.set(at);
                if( fromWhole )
                {
                    // (a packed bed of spheres fails all over: a window of nine tenths of the mesh costs as much
                    // as the whole of it)
                    const scalar share = generator->shareOfCells([&](const point& x) { return window.inOuter(x); });
                    if( share > 0.8 )
                    {
                        windowIsWhole = true;
                        Info<< "Remesh window: " << 100*share << " % of the cells lie round the places; making the"
                            << " whole mesh" << endl;
                        window.clear();
                        return;
                    }
                    if( mayPutTogether ) lastWhole = generator->piece(nullptr);
                    windowPieces.clear();
                }
                windowsUsed.push_back(window);
            };
            // The columns of that last try, in those that did no harm and those that did. (A column that has no place this
            // time either changed nothing: neither.) The places with damage round them now, and those that overlap with
            // them, go back as they were. A column changes the mesh a few cells round itself: what the window has farther
            // off is not taken from it. (On a wheel damage 9 cm from three columns, mended before in other windows, had all
            // three taken back)
            const scalar feetShare = 0.4;
            const auto partHeldColumns = [&]
            (
                std::vector<cutCellMesher::layerRetreat>& good, std::vector<cutCellMesher::layerRetreat>& bad
            )
            {
                std::vector<cutCellMesher::layerRetreat> moved;
                for( const cutCellMesher::layerRetreat& s : heldColumns )
                    for( const point& c : cutCellMesher::lastMovedColumns() )
                        if( magSqr(c - s.at) < sqr(1e-3*s.h) ) { moved.push_back(s); break; }
                const size_t n = moved.size();
                std::vector<scalar> reach(n);
                std::vector<char> harm(n, 0);
                std::vector<size_t> next;
                for( size_t i = 0; i < n; ++i )
                {
                    reach[i] = cutCellMesher::remeshWindow::reach(moved[i], feetShare);
                    for( const cutCellMesher::layerRetreat& d : damage.places )
                        if( magSqr(d.at - moved[i].at) < sqr(reach[i]) ) { harm[i] = 1; next.push_back(i); break; }
                }
                while( next.size() )
                {
                    const size_t i = next.back(); next.pop_back();
                    for( size_t j = 0; j < n; ++j )
                        if( !harm[j] && magSqr(moved[i].at - moved[j].at) < sqr(reach[i] + reach[j]) )
                            { harm[j] = 1; next.push_back(j); }
                }
                for( size_t i = 0; i < n; ++i ) (harm[i] ? bad : good).push_back(moved[i]);
            };
            const auto keepPieceRound = [&](const std::vector<cutCellMesher::layerRetreat>& good)
            {
                if( windowPieces.size() ) windowPieces.pop_back();
                if( good.empty() ) return;
                cutCellMesher::remeshWindow w;
                w.set(good, feetShare);
                windowPieces.push_back(generator->piece(&w));
            };
            if( lastFeet == 1 && lastFeetTries < 2 && !window.active() && keepFeetAtDamage() )
            {
                // (the same places again, without those that did the damage)
                ++lastFeetTries;
                continue;
            }
            if( !spliced && lastFeet != 1 )
            {
                keepFeetAtDamage();
                if( !window.active() ) heldColumns.clear();
                heldColumns.erase
                (
                    std::remove_if(heldColumns.begin(), heldColumns.end(),
                        [&](const cutCellMesher::layerRetreat& s) { return window.inCore(s.at); }),
                    heldColumns.end()
                );
                for( const cutCellMesher::layerRetreat& s : cutCellMesher::columnsNotMoved() )
                    if( !window.active() || window.inCore(s.at) ) heldColumns.push_back(s);
            }
            else if( lastFeet == 1 )
            {
                std::vector<cutCellMesher::layerRetreat> good, bad;
                partHeldColumns(good, bad);
                nFeetTried += label(good.size());
                if( window.active() && lastFeetTries < 2 && bad.size() && keepFeetAtDamage() )
                {
                    // The places that did harm once more, without the columns that did it; the others are done with. (All
                    // of them were made again each time: a car, 67 places, a window of 1.5 million cells three times, for
                    // two places.)
                    ++lastFeetTries;
                    keepPieceRound(good);
                    heldColumns = bad;
                    useWindow(heldColumns);
                    continue;
                }
                lastFeet = 2;
                heldColumns = good;
                heldColumns.insert(heldColumns.end(), bad.begin(), bad.end());
                nFeetTried += label(bad.size());
                nFeetBack += label(bad.size());
                Info<< "Offset layers: the feet of columns that thinning the layers did not mend were moved last, at "
                    << nFeetTried << " places (" << lastFeetTries + 1 << " tries); at " << nFeetBack
                    << " of them that damaged the wall or a cell, and is taken back" << endl;
                if( window.active() )
                {
                    keepPieceRound(good);
                    for( const cutCellMesher::layerRetreat& s : feetSpotsWere )
                        for( const cutCellMesher::layerRetreat& b : bad )
                            if( magSqr(s.at - b.at) < sqr(cutCellMesher::remeshWindow::reach(b, feetShare)) )
                                { cutCellMesher::keepFeetSpots().push_back(s); break; }
                    wholeFromWindows();
                    damageExpected = 0;
                    continue;
                }
                if( damage.faces )
                {
                    // (made whole: all of them, or none)
                    cutCellMesher::keepFeetSpots() = feetSpotsWere;
                    continue;
                }
            }
            // Wall that a mesh left out on a strip thinner than its cells: the cells there one level finer, and the next
            // window round all of them
            const auto refineStrips = [&]
            (
                const std::vector<cutCellMesher::layerRetreat>& damaged, const word& prefix,
                std::vector<cutCellMesher::layerRetreat>& places
            )
            {
                label n = 0;
                const scalar gap = generator->surfaceGapSize();
                for( const cutCellMesher::layerRetreat& s
                   : cutCellMesher::lastThinWithoutLayers().finerFor(damaged) )
                {
                    const scalar cellSize = 0.5*s.h, radius = 1.5*s.h;
                    if( 3*gap > cellSize && generator->distanceToOpenSeam(s.at) < radius + 12*gap ) continue;
                    dictionary sphere;
                    sphere.add("type", word("sphere"));
                    sphere.add("centre", s.at);
                    sphere.add("radius", radius);
                    sphere.add("cellSize", cellSize);
                    refinements.add(word(prefix + "strip" + Foam::name(n)), sphere);
                    places.push_back(s);
                    ++n;
                }
                if( n )
                    Info<< "Thin strips: where the mesh left out part of the wall the cells are refined one level at " << n
                        << " points along them (cutCell/thinPartLevels 0 switches this off)" << endl;
            };
            const auto keepState = [&](fallbackState& state)
            {
                state.damage = damage;
                state.check = cutCellMesher::lastWallCheck();
                state.pass = pass;
                state.spots = cutCellMesher::layerRetreatSpots();
                state.bare = cutCellMesher::layerBareSpots();
                state.edges = cutCellMesher::layerEdgeFallback();
                state.keepCells = cutCellMesher::keepWallCells();
                state.keepPlaces = cutCellMesher::keepWallPlaces();
                state.refinements = refinements;
                state.windows = windowPieces;
            };
            if( repairBudget > 0 )
            {
                if( progressMark < 0 || (progressMark == 0 && damage.faces > 0) ) progressMark = damage.faces;
                else if( progressMark > 0 && 2*damage.faces <= progressMark )
                {
                    if( repairSpent - repairAtProgress >= 0.5*budgetAllowed() )
                        Info<< "Repair budget: the damaged wall faces are at most half of what they were ("
                            << progressMark << ", now " << damage.faces << "): what the repair costs is counted anew"
                            << " from here (" << repairSpent << " whole meshes in all so far)" << endl;
                    progressMark = damage.faces;
                    repairAtProgress = repairSpent;
                    budgetSaid = false;
                }
            }
            // Wall lost for want of thin parts: they are kept from here on. The mesh is made again for it at once, but a
            // large one with offset layers that lacks no more than a few places has rounds to come that make those places
            // again, and goes on from what it has (a high-lift wing of 13 million cells, 28 places).
            const bool keepThinFromHere = cutCellMesher::lostThinPart() && cutCellMesher::mayKeepThinParts(generator->meshDict());
            const bool keepThinInRounds = keepThinFromHere && !generator->stoppedEarly() && generator->fewPlacesLost();
            // (a mesh given up half made, or to be made again for its thin parts, was not measured to its end. It has no
            // damaged face for that reason alone, and must not be taken for the soundest)
            const bool halfMade = generator->stoppedEarly() || (keepThinFromHere && !keepThinInRounds);
            if( !halfMade && !window.active() && !fallbackRemaking && (wholeBest.pass != pass || damage.betterThan(wholeBest.damage)) )
                keepState(wholeBest);
            if( pass != fallbackPass ) nWholeAgain = lastFeet = lastFeetTries = nFeetTried = nFeetBack = 0;
            else if( !window.active() && nWholeAgain > 0 && !fallbackRemaking )
            {
                // The whole mesh, made as the rounds on the windows left it. Sound: done. Not sound (a place the
                // windows did not hold, or that came out otherwise at its rim): the rounds begin anew from it.
                label nIn = 0, nRim = 0;
                for( const cutCellMesher::layerRetreat& s : damage.places )
                {
                    bool in = false, rim = false;
                    for( const auto& w : windowsUsed ) { in = in || w.inCore(s.at); rim = rim || w.inOuter(s.at); }
                    if( in ) ++nIn; else if( rim ) ++nRim;
                }
                Info<< "Remesh window: the whole mesh has " << damage.faces << " damaged wall faces (" << nIn
                    << " of them inside the windows, " << nRim << " at their rim)" << endl;
                windowsUsed.clear();
                soundest = fallbackState();
                fallbackRemaking = damage.faces <= damageExpected || nWholeAgain >= maxWholeAgain || budgetSpent();
                fallbackDone = fallbackRemaking;
                if( fallbackRemaking && wholeBest.damage.betterThan(damage) )
                {
                    refinements = wholeBest.refinements;
                    cutCellMesher::layerRetreatSpots() = wholeBest.spots;
                    cutCellMesher::layerBareSpots() = wholeBest.bare;
                    cutCellMesher::layerEdgeFallback() = wholeBest.edges;
                    cutCellMesher::keepWallCells() = wholeBest.keepCells;
                    cutCellMesher::keepWallPlaces() = wholeBest.keepPlaces;
                    Info<< "Remesh window: an earlier whole mesh had a sounder wall (" << wholeBest.damage.faces
                        << " damaged faces); making it once more" << endl;
                    continue;
                }
                damageExpected = 0;
                fallbackStage = 0;
                keepStageDone = keepStageNow = false;
                nDamagedInARow = 0;
                // (the rounds are counted from here: what those before refined stays when one of these is taken back)
                cutCellMesher::layerRetreatMemory() = cutCellMesher::retreatMemory();
                retreatPrefix = word("fallback" + Foam::name(++nFallbackKept) + "_layerRetreat");
                retreatRound = 0;
            }
            if( pass != fallbackPass )
            {
                // the cells refined by the quality loop meet the wall anew, and may damage it anew
                fallbackPass = pass;
                thinnedFrom.clear();
                fallbackStage = 0;
                keepStageDone = keepStageNow = false;
                fallbackDone = false;
                nDamagedInARow = 0;
            }
            nDamagedInARow = damage.faces ? nDamagedInARow + 1 : 0;
            const bool fallback = !fallbackDone && cutCellMesher::layerFallback()
                               && cutCellMesher::offsetLayers(generator->meshDict())
                               && cutCellMesher::layerRetreatRounds() > 0;
            bool soundestIsThis = false;            // the soundest mesh so far is the one at hand
            if( fallback && !halfMade && (soundest.pass != pass || damage.betterThan(soundest.damage)
             || (!damage.faces && !soundest.damage.faces && cutCellMesher::lastWallCheck() < soundest.check)) )
            {
                keepState(soundest);
                soundestIsThis = true;
            }
            if( keepThinInRounds )
            {
                cutCellMesher::keepThinParts() = true;
                Info<< "Wall fallback: " << damage.missing << " places where the mesh leaves out part of the wall, up to "
                    << damage.missingCells << " cells deep; the rounds from here on keep parts thinner than a cell"
                    << " (as cutCell/cutThinParts yes; boundaryLayers/layerFallback no does not)" << endl;
            }
            else if( keepThinFromHere )
            {
                // a part well under a cell thick, gone or nearly gone: the grid edges that pass through it have
                // both ends in the flow. Once more, with those edges cut against the triangles.
                cutCellMesher::keepThinParts() = true;
                // (a whole patch, or stretches of an edge that the check from the surface to the mesh did not find)
                Info<< "Wall fallback: ";
                if( cutCellMesher::lastMissingPart().lost() )
                    Info<< 100*cutCellMesher::lastMissingPart().share << " % of patch "
                        << cutCellMesher::lastMissingPart().patch << " is in the mesh, the rest is thinner than its cells;";
                else
                    Info<< damage.missing << " places where the mesh leaves out part of the wall, up to "
                        << damage.missingCells << " cells deep;";
                Info<< " meshing again with parts thinner than a cell kept (as cutCell/cutThinParts and"
                    << " recoverSharpEdges yes; boundaryLayers/layerFallback no keeps the mesh as it is)" << endl;
                continue;
            }
            if( damage.faces && !fallbackDone && cutCellMesher::enabled(generator->meshDict())
             && !cutCellMesher::offsetLayers(generator->meshDict())
             && generator->meshDict().subOrEmptyDict("boundaryLayers").lookupOrDefault<bool>("layerFallback", true) )
            {
                // Cut cells without offset layers: the repair of the cut takes bad cells out at the wall, and
                // each leaves a dent as large as itself (a corner of a turned cube, the rim of a plate). Where
                // there are a few, once more with those cells merged or left as they are. (More than a few: a part
                // thinner than its cells along its length, a sharp trailing edge, which this does not help.)
                if( !cutCellMesher::keepWallCells() && generator->fewDamagedWalls(damage) )
                {
                    soundest.damage = damage;
                    cutCellMesher::keepWallCells() = true;
                    keptWallCellsIn = pass;
                    Info<< "Wall fallback: " << damage.faces << " damaged wall faces, up to " << damage.cells
                        << " cells off the surface; meshing again without taking bad cells out at the wall"
                        << " (boundaryLayers/layerFallback no keeps the mesh as it is)" << endl;
                    continue;
                }
                fallbackDone = true;
                // (kept only if it is sound, or better both in number and in distance; or as good, with every cell
                // valid: the mesh before would cost as much again and be no better)
                const bool asGood = damage.faces == soundest.damage.faces && damage.cells <= (1 + 1e-6)*soundest.damage.cells
                                 && cutCellMesher::lastInvalidPlaces().empty();
                if( cutCellMesher::keepWallCells() && damage.faces && keptWallCellsIn == pass && !asGood
                 && !(damage.faces < soundest.damage.faces && damage.cells <= soundest.damage.cells) )
                {
                    cutCellMesher::keepWallCells() = false;
                    Info<< "Wall fallback: that left " << damage.faces << " damaged wall faces, up to " << damage.cells
                        << " cells off the surface: the mesh before is made once more" << endl;
                    continue;
                }
            }
            if( generator->stoppedEarly() )
            {
                noEarlyStop = true;
                continue;
            }
            // (three meshes in a row with a damaged wall: thinning is not what helps there, and each further
            // round costs a mesh. On to the next stage)
            const bool spent = budgetSpent();
            if( spent && !budgetSaid && (damage.faces || cutCellMesher::failedLayerSpots().size() || window.active()) )
            {
                budgetSaid = true;
                Info<< "Repair budget: the rounds on this mesh have cost " << repairSpent - repairAtProgress
                    << " whole meshes since the damaged wall faces last halved (" << repairSpent << " in all), of "
                    << budgetAllowed() << " allowed (boundaryLayers/repairBudget " << repairBudget
                    << ", sixteen times that up to a million cells, falling to once at sixteen million; eight times"
                    << " that in all; 0: no limit)."
                    << " No further round or stage: the mesh with the soundest wall is kept" << endl;
            }
            // (Nor from places from which they were begun before: a stage of the fallback that changed nothing at the
            // damage would be followed by the same meshes. A coarse Rotor 37 went through 16 meshes, seven of them
            // made before.)
            const bool thinnedBefore = fallback && fallbackStage > 0 && !window.active() && damage.faces && damageSites
                                    && thinnedFrom.count(damageSites);
            if( thinnedBefore )
                Info<< "Layer fallback: the same damaged places as before; the rounds of thinning are not repeated" << endl;
            const bool giveUpThinning = fallback && (nDamagedInARow >= damagedRounds || thinnedBefore);
            if( giveUpThinning ) cutCellMesher::layerRetreatLeft() = 0;
            // (a window with a sound wall: the places left are columns without layers. Where the last round
            // mended few of them the next ones do not either: 166, 162, 160 on a rotor, seven minutes each)
            const label nPlacesNow = window.active() && !damage.faces ? label(failedHere.size()) : label(-1);
            // (nor any round after a stage without layers has left nothing damaged: thinning more layers for the
            // columns that are missing brought 28 bad places back)
            // (nor a round that costs a whole mesh, for a wall that is sound and has one face in a thousand a little off:
            // a bed of spheres went from 1584 such faces to 107 in four rounds, and on to 74 in ten more)
            const bool soundWhole = !window.active() && (windowIsWhole || wholeCells < windowFrom)
                && damage.measured && !damage.faces && !damage.missing && damage.checked && 1000*damage.off <= damage.checked;
            const bool settled = soundWhole || (lastFeet && !window.active()) || (placesBefore >= 0 && nPlacesNow > 0.8*placesBefore)
                || (nPlacesNow >= 0 && fallbackStage > 0);
            placesBefore = nPlacesNow;
            const label nRetreat =
                fallbackRemaking || giveUpThinning || settled || spent || !damage.allowances.empty() ? 0 : cutCellMesher::nextLayerRetreat();
            if( !nRetreat && damage.missing && fallback && !giveUpThinning && !spent && !fallbackRemaking )
            {
                // Nothing for the layers to do, but wall missing on a strip thinner than its cells: finer cells there
                // alone, before the stages that take the layers away
                std::vector<cutCellMesher::layerRetreat> next(damage.places);
                const size_t before = next.size();
                refineStrips(damage.places, word("strips" + Foam::name(++nStripRounds) + "_"), next);
                if( next.size() > before || keepThinInRounds )
                {
                    useWindow(next);
                    continue;
                }
            }
            if( nRetreat && cutCellMesher::layerRetreatUndone() )
            {
                // The last round made the wall worse and was taken back (nextLayerRetreat says
                // so in the log): the cells it refined go back with it, and the mesh is made
                // once more as it was before that round.
                // (boundaryLayers/retreatClear: or the best mesh of the rounds, with the refinement of
                // the rounds it was made with)
                const label keep = cutCellMesher::layerRetreatKeepRounds();
                for( label r = keep >= 0 ? keep : retreatRound - 1; r < retreatRound; ++r )
                {
                    const word prefix(retreatPrefix + Foam::name(r) + "_");
                    const wordList names(refinements.toc());
                    forAll(names, i)
                        if( names[i].size() > prefix.size() && names[i].substr(0, prefix.size()) == prefix )
                            refinements.remove(names[i]);
                }
                if( window.active() )
                {
                    // (as it was before rounds that had other windows: the whole mesh)
                    window.clear();
                    ++nWholeAgain;
                    damageExpected = 0;
                }
                continue;
            }
            if( nRetreat && damage.faces && damageSites && !window.active() ) thinnedFrom.insert(damageSites);
            if( nRetreat )
            {
                // Where thinning gains nothing (the layers are as thin as the cells allow at a
                // sharp edge, or were thinned towards the place already), the cells are refined
                // one level instead, as the quality loop does at a skewed face.
                label nSpheres = 0;
                const scalar gap = generator->surfaceGapSize();
                for( const cutCellMesher::layerRetreat& s : cutCellMesher::layerRefineSpots() )
                {
                    const scalar cellSize = 0.5*s.h;
                    const scalar radius = Foam::max(3*s.h, s.depth + 2*s.h);
                    // (never down to the width of an open seam of the surface: see the quality loop)
                    scalar floor = settings.minRefinementCellSize;
                    if( 3*gap > floor && generator->distanceToOpenSeam(s.at) < radius + 12*gap ) floor = 3*gap;
                    if( cellSize < floor ) continue;
                    dictionary sphere;
                    sphere.add("type", word("sphere"));
                    sphere.add("centre", s.at);
                    sphere.add("radius", radius);
                    sphere.add("cellSize", cellSize);
                    refinements.add(word(retreatPrefix + Foam::name(retreatRound) + "_" + Foam::name(nSpheres)), sphere);
                    ++nSpheres;
                }
                std::vector<cutCellMesher::layerRetreat> strips;
                refineStrips(damage.places, word(retreatPrefix + Foam::name(retreatRound) + "_"), strips);
                ++retreatRound;
                Info<< "Offset layers: the layers could not be kept at " << nRetreat
                    << " places; meshing again with the layers thinned towards them";
                if( nSpheres )
                    Info<< ", and with the cells refined one level at " << nSpheres << " of them, where thinning gains nothing"
                        << " (the layers are as thin as the cells allow at a sharp edge there; boundaryLayers/retreatRefinement"
                        << " no leaves the cells as they are)";
                Info<< " (boundaryLayers/retreatFromFailedColumns 0 keeps the mesh as it is)" << endl;
                // (the places of the mesh just made alone: everywhere else it failed nowhere, and stays as it is)
                // (and where its wall or a cell is damaged without a failed column: what the next window does not
                // cover is not seen again before the whole mesh, 26 faces of a propeller)
                std::vector<cutCellMesher::layerRetreat> places(failedHere);
                for( const cutCellMesher::layerRetreat& d : damage.places )
                    if( !window.active() || window.inCore(d.at) ) places.push_back(d);
                places.insert(places.end(), strips.begin(), strips.end());
                useWindow(places);
                continue;
            }
            if( cutCellMesher::layerRetreatLeft() )
                Info<< "Offset layers: the layers could not be kept at " << cutCellMesher::layerRetreatLeft()
                    << " places of this mesh, and no round is left to thin them or refine the cells there (a lump of wall as"
                    << " high as the layers stands at each; boundaryLayers/retreatFromFailedColumns allows up to 12 rounds)" << endl;

            // The rounds are over. Where the wall is still damaged, thinning the layers was not enough: end them
            // there instead, and keep the mesh with the soundest wall (cutCellMesher::layerFallback).
            const dictionary layers = generator->meshDict().subOrEmptyDict("boundaryLayers");
            if( fallbackRemaking )
            {
                fallbackRemaking = false;
                cutCellMesher::failedLayerSpots().clear();
            }
            else if( fallback && (damage.faces || fallbackStage > 0) )
            {
                const auto describe = [](const cutCellMesher::wallDamage& d)
                {
                    OStringStream os;
                    if( d.faces ) os << d.faces << " damaged wall faces, up to " << d.cells << " cells off the surface";
                    else os << "no damaged wall";
                    return os.str();
                };
                if( keepStageNow )
                    Info<< "Layer fallback: without taking bad cells out at the wall that left " << describe(damage).c_str()
                        << "; the soundest mesh so far has " << describe(soundest.damage).c_str() << endl;
                else if( fallbackStage > 0 )
                    Info<< "Layer fallback: stage " << fallbackStage << " left " << describe(damage).c_str()
                        << "; the soundest mesh so far has " << describe(soundest.damage).c_str() << endl;
                // (a sound mesh among those made so far: that one, and no further stage)
                // (nor with the budget used up)
                const bool sound = damage.faces == 0 || soundest.damage.faces == 0 || spent;
                // Stage 1 ends the stacks at sharp edges along a grid direction: only with such an edge near
                // a damaged place (else it makes the same meshes over again: a propeller, 25 minutes)
                const auto alignedEdgeNear = [&]()
                {
                    for( const auto& e : cutCellMesher::lastKnifeEdges() )
                    {
                        const vector ab = e.second - e.first;
                        const scalar len = mag(ab);
                        if( len < VSMALL || cmptMax(cmptMag(ab)) < (1 - 1e-8)*len ) continue;
                        for( const cutCellMesher::layerRetreat& s : soundest.damage.places )
                        {
                            const vector d = s.at - e.first;
                            const scalar u = Foam::max(scalar(0), Foam::min(scalar(1), (d & ab)/sqr(len)));
                            if( mag(d - u*ab) <= 2*(s.full + s.depth + s.h) ) return true;
                        }
                    }
                    return false;
                };
                // What is left where the layers are gone is not the layers' doing: a few dents, often where the repair
                // of the cut took bad cells out at the wall. Keeping those cells comes next then, before the stages
                // that take the layers away farther round the place and refine the cells there. (A propeller's blade
                // tip kept a dent of 0.1 mm through every wider stage, and those used the budget up; the root of
                // a blade on a hub without layers was sound only after this stage, the last one then.)
                const bool keepStageCan = soundest.damage.faces <= 100 && (!soundest.keepCells || !soundest.keepPlaces.empty());
                const bool wasKeepStage = keepStageNow;
                keepStageNow = false;
                if( !sound && !wasKeepStage && !keepStageDone && keepStageCan && fallbackStage >= 2 )
                {
                    nDamagedInARow = 0;
                    keepStageNow = keepStageDone = true;
                }
                else if( !sound )
                {
                    nDamagedInARow = 0;
                    ++fallbackStage;
                    // (stage 1 only where the option is not set already and can act)
                    // (nor on a mesh large enough for windows: it acts at every sharp edge, not at the damage alone, and
                    // left a turbine 1077 damaged faces for 820, and its hub alone 219 for 1)
                    if( fallbackStage == 1 && (cutCellMesher::localRepairRounds()
                     || !(cutCellMesher::edgeFallbackCanAct(layers) && alignedEdgeNear())) ) ++fallbackStage;
                }
                // Renaming the same spheres forced an otherwise reusable octree to be rebuilt.
                // Keep their names and start a new namespace for later rounds and undo operations.
                const auto keepRefinements = [&]()
                {
                    retreatPrefix=word("fallback" + Foam::name(++nFallbackKept) + "_layerRetreat");
                };
                if( !sound && !keepStageNow && fallbackStage == 1 )
                {
                    // from the start, with the stacks ended at the sharp edges
                    const wordList names(refinements.toc());
                    forAll(names, i)
                        if( names[i].size() > retreatPrefix.size()
                         && names[i].substr(0, retreatPrefix.size()) == retreatPrefix ) refinements.remove(names[i]);
                    cutCellMesher::layerRetreatSpots().clear();
                    cutCellMesher::layerRetreatMemory() = cutCellMesher::retreatMemory();
                    cutCellMesher::layerEdgeFallback() = true;
                    retreatRound = 0;
                    Info<< "Layer fallback: " << describe(damage).c_str() << " where the layers could not be kept; meshing again"
                        << " with the failed stacks ended at the sharp edges (as knifeEdgePartFraction 1;"
                        << " boundaryLayers/layerFallback no keeps the mesh as it is)" << endl;
                    continue;
                }
                if( !sound && !keepStageNow && fallbackStage <= lastFallbackStage )
                {
                    // from the soundest mesh, without layers where its wall is damaged
                    refinements = soundest.refinements;
                    windowPieces = soundest.windows;
                    keepRefinements();
                    cutCellMesher::layerRetreatSpots() = soundest.spots;
                    for( cutCellMesher::layerRetreat& s : cutCellMesher::layerRetreatSpots() ) s.round = -1;
                    cutCellMesher::layerEdgeFallback() = soundest.edges;
                    cutCellMesher::keepWallCells() = soundest.keepCells;
                    cutCellMesher::keepWallPlaces() = soundest.keepPlaces;
                    cutCellMesher::layerBareSpots() = soundest.bare;
                    cutCellMesher::layerRetreatMemory() = cutCellMesher::retreatMemory();
                    retreatRound = 0;
                    const scalar cells = 1.75*Foam::pow(scalar(2), fallbackStage - 2);
                    label nPlaces = 0;
                    std::vector<cutCellMesher::layerRetreat>& bare = cutCellMesher::layerBareSpots();
                    const size_t before = bare.size();
                    std::vector<cutCellMesher::layerRetreat> places(soundest.damage.places);
                    std::sort(places.begin(), places.end(),
                              [](const cutCellMesher::layerRetreat& a, const cutCellMesher::layerRetreat& b) { return a.depth > b.depth; });
                    for( cutCellMesher::layerRetreat s : places )
                    {
                        s.clear = cells*s.h;
                        bool covered = false;
                        for( size_t i = before; i < bare.size() && !covered; ++i )
                            covered = mag(bare[i].at - s.at) < 0.5*bare[i].clear;
                        if( covered ) continue;
                        bare.push_back(s);
                        ++nPlaces;
                    }
                    // (a large mesh, and the stage before did not mend the place: no layers are left there to blame.
                    // A cell wraps round an edge thinner than itself, say: one level finer there. A propeller's
                    // blade tip, two cells that stayed the same through every stage without layers)
                    label nFiner = 0;
                    if( wholeCells >= windowFrom && fallbackStage > 2 )
                        for( size_t i = before; i < bare.size(); ++i )
                        {
                            const scalar size = 0.5*Foam::max(bare[i].h, generator->octreeCellSizeAt(bare[i].at));
                            scalar floor = settings.minRefinementCellSize;
                            const scalar gap = generator->surfaceGapSize();
                            if( 3*gap > floor && generator->distanceToOpenSeam(bare[i].at) < 8*size + 12*gap ) floor = 3*gap;
                            if( size < floor ) continue;
                            dictionary sphere;
                            sphere.add("type", word("sphere"));
                            sphere.add("centre", bare[i].at);
                            sphere.add("radius", 8*size);
                            sphere.add("cellSize", size);
                            refinements.add(word("fallbackFiner" + Foam::name(fallbackPass) + "_" + Foam::name(nWholeAgain)
                                          + "_" + Foam::name(fallbackStage) + "_" + Foam::name(nFiner)), sphere);
                            ++nFiner;
                        }
                    if( nFiner )
                        Info<< "Layer fallback: the cells are refined one level at " << nFiner << " of these places" << endl;
                    Info<< "Layer fallback: " << describe(soundest.damage).c_str() << " where the layers could not be kept;"
                        << " meshing again without layers within " << cells << " cells of " << nPlaces
                        << " places there (boundaryLayers/layerFallback no keeps the mesh as it is)" << endl;
                    // (the places of the stages before are in the windows before, which stay, or in the whole mesh at hand:
                    // a car put together from its windows had one damaged face, and the next window was made round that
                    // place and the 177 before it, 2.2 million cells)
                    const bool haveOthers = mayPutTogether && (lastWhole || (!window.active() && soundestIsThis));
                    std::vector<cutCellMesher::layerRetreat> next(bare.begin() + (haveOthers ? before : 0), bare.end());
                    refineStrips(soundest.damage.places, word("fallbackStrip" + Foam::name(fallbackPass) + "_" + Foam::name(nWholeAgain)
                               + "_" + Foam::name(fallbackStage) + "_"), next);
                    useWindow(next);
                    continue;
                }
                if( !sound && keepStageNow )
                {
                    // the soundest mesh once more, without the repair taking bad cells out at the wall: the few
                    // dents left are often of that making (a blade tip's trailing edge in a tip gap)
                    refinements = soundest.refinements;
                    windowPieces = soundest.windows;
                    keepRefinements();
                    cutCellMesher::layerRetreatSpots() = soundest.spots;
                    for( cutCellMesher::layerRetreat& s : cutCellMesher::layerRetreatSpots() ) s.round = -1;
                    cutCellMesher::layerBareSpots() = soundest.bare;
                    cutCellMesher::layerEdgeFallback() = soundest.edges;
                    // (in a large mesh only round the places: elsewhere the cells taken out are what keeps it sound)
                    if( wholeCells >= windowFrom )
                    {
                        cutCellMesher::keepWallPlaces() = soundest.keepPlaces;
                        for( cutCellMesher::layerRetreat s : soundest.damage.places )
                        {
                            s.clear = 6*Foam::max(s.h, generator->octreeCellSizeAt(s.at)) + s.depth;
                            cutCellMesher::keepWallPlaces().push_back(s);
                        }
                    }
                    cutCellMesher::keepWallCells() = true;
                    cutCellMesher::layerRetreatMemory() = cutCellMesher::retreatMemory();
                    retreatRound = 0;
                    Info<< "Layer fallback: " << describe(soundest.damage).c_str() << " left; meshing again without taking"
                        << " bad cells out at the wall (boundaryLayers/layerFallback no keeps the mesh as it is)" << endl;
                    std::vector<cutCellMesher::layerRetreat> next(soundest.damage.places);
                    refineStrips(soundest.damage.places, word("fallbackStrip" + Foam::name(fallbackPass) + "_" + Foam::name(nWholeAgain)
                               + "_keep_"), next);
                    useWindow(next);
                    continue;
                }
                fallbackDone = true;
                if( soundest.damage.betterThan(damage) )
                {
                    refinements = soundest.refinements;
                    cutCellMesher::layerRetreatSpots() = soundest.spots;
                    cutCellMesher::layerBareSpots() = soundest.bare;
                    cutCellMesher::layerEdgeFallback() = soundest.edges;
                    cutCellMesher::keepWallCells() = soundest.keepCells;
                    cutCellMesher::keepWallPlaces() = soundest.keepPlaces;
                    cutCellMesher::layerRetreatMemory().roundsDone = cutCellMesher::layerRetreatRounds();
                    cutCellMesher::layerRetreatMemory().afterRound = false;
                    cutCellMesher::layerRetreatMemory().remade = true;
                    fallbackRemaking = true;
                    Info<< "Layer fallback: making the mesh with the soundest wall once more ("
                        << describe(soundest.damage).c_str() << ")" << endl;
                    if( window.active() )
                    {
                        // (made whole, and checked as a whole: no more damage than here, and it is the one)
                        cutCellMesher::wallCheckSizes() = soundest.damage.places;
                        windowPieces = soundest.windows;
                        wholeFromWindows();
                        damageExpected = soundest.damage.faces;
                        fallbackRemaking = false;
                    }
                    continue;
                }
            }
            if( !lastFeet && !damage.faces && heldColumns.size() && !budgetSpent() && nWholeAgain < maxWholeAgain
             && (!window.active() || (mayPutTogether && lastWhole)) )
            {
                lastFeet = 1;
                feetSpotsWere.swap(cutCellMesher::keepFeetSpots());
                cutCellMesher::keepFeetSpots().clear();
                for( cutCellMesher::layerRetreat& s : heldColumns ) s.h = Foam::max(s.h, generator->octreeCellSizeAt(s.at));
                useWindow(heldColumns);
                continue;
            }
            if( window.active() )
            {
                wholeFromWindows();
                damageExpected = damage.faces;
                Info<< "Remesh window: the places are settled; making the whole mesh with them" << endl;
                continue;
            }
        }

        // Only a newly recovered split needs this extra admission gate.
        // If it fails after the normal repairs, repeat the same pass with
        // recovery disabled before writing any mesh or ranking the result.
        const auto rejectLocalRepair = [&](const cartesianMeshGenerator::passQuality& q)
        {
            const scalar limit = Foam::min(scalar(4), settings.maxAcceptableSkewness);
            if( q.errors == 0 && q.maxSkew < limit ) return false;
            Info<< "Local layer repair rejected at final quality gate: "
                << q.errors << " validity errors, max skewness " << q.maxSkew
                << ", limit " << limit << ". Rebuilding the original sheet." << endl;
            retryWithoutLocalLayers = true;
            return true;
        };

        if( !settings.active )
        {
            requireWalls();
            generator->constrainSymmetryPlanes();
            if( generator->recoveredLocalLayers() &&
                rejectLocalRepair(generator->evaluatePass(settings.targetMaxSkewness)) )
                continue;
            break;
        }

        if( pass == 0 )
        {
            // Never refine down to the width of a seam gap in the input
            // surface: the outside flood fill would leak into the domain.
            const scalar gap = generator->surfaceGapSize();
            if( gap > 0 )
            {
                Info<< "Quality loop: input surface has open seams up to " << gap
                    << " wide; near them refinement stops at cells of " << 3*gap << endl;
                settings.seamRefinementCellSize = 3*gap;
            }
        }

        // Targeted repairs, cheapest first; each is timed for the log
        using clock = std::chrono::steady_clock;
        auto seconds = [](const clock::time_point& a)
        {
            return std::chrono::duration<double>(clock::now() - a).count();
        };
        clock::time_point t0 = clock::now();

        // Move points around the skewed faces
        generator->reduceSkewness(settings.targetMaxSkewness);
        generator->traceWalls("the skewness smoothing");

        // Skewed faces where layer families meet (blade/hub corners): split
        // the adjacent layer columns into prisms along the better diagonal.
        // Before the face-tet repair, which turns column quads into triangle
        // fans that the column builder cannot use.
        generator->splitFoldedColumns(settings.targetMaxSkewness, true);
        generator->traceWalls("the skewness splits");
        const double tSmooth = seconds(t0); t0 = clock::now();

        // Faces failing the face-tet decomposition test (-allGeometry); a few
        // rounds, since splits held back by the guard often pass next time
        // (on a large mesh while a round still splits a twentieth of what the first did: each goes over all of it, and
        // on a propeller of 18.7 million cells the third split 79 faces, after 246716 and 2336, in 25 s)
        // What the first round leaves in a large snapped mesh lies in a few places: from there on these repairs work on the
        // cells round them (startOnPart), by themselves until finishQuality puts them back. What needs the whole wall is
        // done before. Where the part does not fit any more, the mesh is as it was then, and they are done on all of it.
        double tFaceTet = 0, tFold = 0, tCutRepair = 0, tFaceTetLast = 0;
        bool cutRepaired = false;
        cartesianMeshGenerator::passQuality pq;
        label firstSplit = -1;
        const auto repairs = [&](const bool mayPart)
        {
            bool onPart = false;
            for(label round = firstSplit < 0 ? 0 : 1; round < 3; ++round)
            {
                const label n = generator->repairFaceTets(settings.targetMaxSkewness);
                if( round == 0 ) firstSplit = n;
                if( n == 0 || (generator->nCells() > 1000000 && 20*n <= firstSplit) )
                    break;
                if( round == 0 && mayPart && !settings.cutCells && generator->nCells() >= 200000 )
                {
                    generator->mendSnappedWalls();
                    generator->constrainSymmetryPlanes();
                    onPart = generator->startOnPart(settings.targetMaxSkewness);
                }
            }
            tFaceTet += seconds(t0); generator->traceWalls("the face-tet splits"); t0 = clock::now();

            // What face splitting cannot fix: thin cells bent along a fold.
            // Split those columns into prisms, then split faces again.
            // (not for a handful of columns of a large mesh: 63 of that propeller, 11 faces split after them in 27 s)
            const label nFolds = generator->splitFoldedColumns(settings.targetMaxSkewness);
            if( nFolds > (generator->nCells() > 1000000 ? generator->nCells()/100000 : label(0)) )
                generator->repairFaceTets(settings.targetMaxSkewness);
            tFold += seconds(t0); generator->traceWalls("the fold splits"); t0 = clock::now();

            // Cut cells: the repairs above are built for the snapped mesh and
            // can leave a cut mesh with new checkMesh failures; the cut-cell
            // repair gate has the last word before the pass is measured
            cutRepaired = generator->cutCellFinalRepair(true);
            // (a snapped mesh has no such repair: its wall points that stand off the input go back onto it here)
            if( !settings.cutCells && !onPart ) generator->mendSnappedWalls();
            generator->constrainSymmetryPlanes();
            tCutRepair += seconds(t0); generator->traceWalls("the cut-cell repair"); t0 = clock::now();

            // Face-tet failures once more, with the wider search and the thin
            // faces, now that nothing works on the mesh after it: a split is kept
            // only where it leaves no cell worse, so the pass is no worse for it.
            // After the points are back on the symmetry planes, not before: on a
            // snapped S-bend 3163 points went back by up to 0.034 after this step
            // and left one of its triangles invalid. Its own new points on a
            // symmetry plane are put on the plane after it (they are on the input
            // surface already, so this moves them by rounding at most).
            // One round: a second and a third cost as much each and add little
            // (Rotor 37: 578 faces split in the first, 17 in the second; a
            // propeller 1265, 28 and 3).
            if( generator->repairFaceTets(settings.targetMaxSkewness, true) > 0 )
                generator->constrainSymmetryPlanes();
            // Then once more over the faces still failing, each split around a
            // point whose split alone leaves its cells no worse: in the round
            // above such splits were undone by bad ones in the same cells
            // (face-tet failures left: Rotor 37 2045 -> 1481, a propeller 1089 ->
            // 915). Checked against the mesh the round above left, so no number
            // of that mesh gets worse.
            generator->removeWallFlaps();
            tFaceTetLast += seconds(t0); generator->traceWalls("the last splits"); t0 = clock::now();
            pq = generator->finishQuality(settings.targetMaxSkewness);
            return !onPart || generator->partFitted();
        };
        try { if( !repairs(true) ) repairs(false); }
        catch( ... ) { generator->leavePart(); throw; }
        if( !trialSheet && generator->recoveredLocalLayers() && rejectLocalRepair(pq) ) continue;
        const std::vector<cartesianMeshGenerator::skewSite>& sites = pq.sites;
        const scalar skew = pq.maxSkew;
        const double tMeasure = seconds(t0);
        // (CFMESH_TRACE_WALLS: the skewed faces left, one a line, for finding what made them)
        if( std::getenv("CFMESH_TRACE_WALLS") && !Pstream::parRun() )
        {
            std::ofstream os("skewed_faces_" + std::to_string(pass) + ".txt");
            for( const auto& s : sites ) os << s.centre.x() << ' ' << s.centre.y() << ' ' << s.centre.z() << ' ' << s.skewness << '\n';
        }
        Info<< "Quality pass " << pass << " repair times: smoothing and skew split " << tSmooth
            << " s, face-tet splits " << tFaceTet << " s and " << tFaceTetLast << " s after the cut-cell repair, fold splits " << tFold
            << " s, last local repairs and measuring " << tMeasure << " s";
        if( cutRepaired || tCutRepair > 1 )
            Info<< ", cut-cell repair " << tCutRepair << " s";
        Info<< endl;

        // A remeshing pass must still cover the whole domain: same volume (to
        // within 1%) and no patch that had faces may lose them all.
        scalar volume = 0;
        labelList patchSizes;
        generator->domainSummary(volume, patchSizes);
        // (Where the pass before had lost most of a patch, its volume is no measure: this one's is, if it has more.)
        if( (pass == 0 && wallAttempt == 0) || (lostBefore && volume > referenceVolume) )
        {
            referenceVolume = volume;
            referencePatchSizes = patchSizes;
        }
        bool complete = mag(volume - referenceVolume) <= 0.01*referenceVolume
                     && patchSizes.size() == referencePatchSizes.size();
        forAll(referencePatchSizes, patchI)
            if( complete && referencePatchSizes[patchI] > 0 && patchSizes[patchI] == 0 )
                complete = false;

        if( !settings.closedWall.empty() )
        {
            dictionary boxes;
            const bool represented = generator->assessClosedWall
            (
                settings.closedWall, settings.recoveryTolerance, wallAttempt,
                max(settings.minRefinementCellSize, settings.seamRefinementCellSize), boxes, protectedPatches
            );
            const bool acceptable = generator->hasBoundaryLayers() && pq.errors == 0
                && skew < min(scalar(4), settings.maxAcceptableSkewness);
            if( !represented || !acceptable || !complete )
            {
                // Only an earlier pass that cleared all three gates was eligible to write.
                if( bestPass >= 0 ) break;
                if( !complete )
                    throw std::runtime_error("Closed-wall recovery changed the retained domain.");

                // Carry ordinary quality refinements into the same rebuild as
                // any wall boxes. A geometrically intact but invalid first pass
                // can still improve, and must never become the fallback mesh.
                bool qualityRetry = false;
                if( !acceptable && pass < settings.maxRefinementPasses )
                {
                    auto sitesToRepair = sites;
                    sitesToRepair.insert(sitesToRepair.end(), pq.errorSites.begin(), pq.errorSites.end());
                    qualityRetry = addRefinementSpheres(sitesToRepair, settings, *generator, pass, refinements);
                    if( qualityRetry ) ++pass;
                }
                if( !boxes.empty() )
                {
                    refinements.merge(boxes);
                    ++wallAttempt;
                    runSummary::set("closedWallRecoveryRetries", wallAttempt);
                    Info<< "Retrying closed wall " << settings.closedWall
                        << " with local refinement, attempt " << wallAttempt << " of 3" << endl;
                }
                else if( !qualityRetry )
                {
                    if( represented )
                        throw std::runtime_error("Closed wall passed geometry but failed layer or mesh quality checks.");
                    throw std::runtime_error("Closed wall " + std::string(settings.closedWall)
                        + " is unresolved within the local refinement limits.");
                }
                retryWithoutLocalLayers = false;
                continue;
            }
        }

        // A wall without a face in the first mesh: cells that fit there, before that is an error. (A snapped mesh does the
        // same below, for a patch it has lost most of.) And where offset layers have taken the place of others: they close an
        // opening that the sheet's went through.
        if( settings.cutCells && !Pstream::parRun() && (bestPass < 0 || !cutCellMesher::offsetLayersInstead().empty())
         && refinedLost < lostRounds && pass < settings.maxRefinementPasses && !budgetSpent()
         && (!generator->missingRequiredCutWall().empty() || cutCellMesher::lastMissingPart().nearlyAll()) )
        {
            cutCellMesher::lastWallDamage() = cutCellMesher::wallDamage();
            generator->findLostPatches();
            const cutCellMesher::wallDamage lost = cutCellMesher::lastWallDamage();
            cutCellMesher::lastWallDamage() = cutCellMesher::wallDamage();
            if( !lost.lost.empty() )
            {
                refineLostPlaces(lost, pass);
                lostBefore = true;
                ++pass;
                continue;
            }
        }
        if( !requireWalls() ) complete = false;

        // Ranking, in the order of the acceptance gate: boundary layers kept;
        // regular checkMesh errors (negative cells, inverted pyramids, faces
        // at 90 degrees or more); skewness under checkMesh's limit of 4;
        // face-tet failures (checkMesh -allGeometry); skewness.
        const label errors = pq.errors;
        const label faceTets = pq.faceTets;
        const label nSquashed = pq.squashedSites.size();

        // A pass that lost its boundary layers ranks below any that kept them
        const bool layers = generator->hasBoundaryLayers();

        Info<< "Quality pass " << pass << ": "
            << (layers ? "" : "NO BOUNDARY LAYERS, ")
            << errors << " validity errors, " << faceTets << " face-tet failures, "
            << pq.lowWeightFaces << " faces between cells of very different size (interpolation weight under 0.05, least "
            << pq.minWeight << "), "
            << label(sites.size())
            << " faces above skewness " << settings.targetMaxSkewness
            << ", max skewness " << skew << worstLocation(sites)
            << ", volume " << volume << ", patch faces " << patchSizes
            << (complete ? "" : "  INCOMPLETE DOMAIN: pass rejected") << endl;

        {
            runSummary::passResult r;
            r.layers = layers;
            r.validityErrors = errors;
            r.faceTets = faceTets;
            r.topologyInitial = pq.topology.initial;
            r.topologyTested = pq.topology.tested;
            r.dividedFaces = pq.topology.divided;
            r.cellJoins = pq.topology.joined;
            r.connectedGroups = pq.topology.groups;
            r.collapsedEdges = pq.topology.contracted;
            r.tTopology = pq.topology.seconds;
            r.stackStarts = pq.topology.stackStarts;
            r.stackTrials = pq.topology.stackTrials;
            r.stacks = pq.topology.stacks;
            r.stackCells = pq.topology.stackCells;
            r.sectors = pq.topology.sectors;
            r.panelStacks = pq.topology.panelStacks;
            r.stackFaces = pq.topology.stackFaces;
            r.separatedEdges = pq.topology.separatedEdges;
            r.neighbourStarts = pq.topology.neighbourStarts;
            r.columnRepairs = pq.topology.columnRepairs;
            r.columnCells = pq.topology.columnCells;
            r.pairedJoins = pq.topology.pairedJoins;
            r.retiledFaces = pq.topology.retiledFaces;
            r.optimizedFaces = pq.topology.optimizedFaces;
            r.collapsedColumns = pq.topology.collapsedColumns;
            r.restoredColumns = pq.topology.restoredColumns;
            r.restoredLayers = pq.topology.restoredLayers;
            r.restoredFaces = pq.topology.restoredFaces;
            r.irregularStarts = pq.topology.irregularStarts;
            r.irregularFits = pq.topology.irregularFits;
            r.adjustedWallPoints = pq.topology.adjustedWallPoints;
            r.irregularPanels = pq.topology.irregularPanels;
            r.irregularRegions = pq.topology.irregularRegions;
            r.irregularWalls = pq.topology.irregularWalls;
            r.irregularJoins = pq.topology.irregularJoins;
            r.balancedPanels = pq.topology.balancedPanels;
            r.thickenedFaces = pq.topology.thickenedFaces;
            r.slideFits = pq.topology.slideFits;
            r.panelFlips = pq.topology.panelFlips;
            r.cavityGroups = pq.topology.cavityGroups;
            r.cavityTrials = pq.topology.cavityTrials;
            r.weldedEdges = pq.topology.weldedEdges;
            r.flatTriangles = pq.topology.flatTriangles;
            r.junctionSites = trialTaper ? label(taper.size()) : 0;
            r.planePoints = pq.topology.planePoints;
            r.straightPoints = pq.topology.straightPoints;
            r.straightRepairs = pq.topology.straightRepairs;
            r.adaptiveColumns = pq.topology.adaptiveColumns;
            r.refills = pq.topology.refills;
            r.refillCells = pq.topology.refillCells;
            r.refillFaces = pq.topology.refillFaces;
            r.refillTrials = pq.topology.refillTrials;
            r.clearanceSites = pq.topology.clearanceSites;
            r.clearanceTargets = pq.topology.clearanceTargets;
            r.wallTargetsMissed = pq.topology.wallTargetsMissed;
            r.coupledFits = pq.topology.coupledFits;
            r.coupledPoints = pq.topology.coupledPoints;
            r.wallSplits = pq.topology.wallSplits;
            r.jointTrials = pq.topology.jointTrials;
            r.regionalTrials = pq.topology.regionalTrials;
            r.surfaceSites = pq.topology.surfaceSites;
            r.surfaceTrials = pq.topology.surfaceTrials;
            r.surfaceRepairs = pq.topology.surfaceRepairs;
            r.rowTrials = pq.topology.rowTrials;
            r.regrownRows = pq.topology.regrownRows;
            r.rowPoints = pq.topology.rowPoints;
            r.regionalRepairs = pq.topology.regionalRepairs;
            r.regionalBands = pq.topology.regionalBands;
            r.regionalFaces = pq.topology.regionalFaces;
            r.hybridTrials = pq.topology.hybridTrials;
            r.sourceSites = pq.topology.sourceSites;
            r.sourceNoCut = pq.topology.sourceNoCut;
            r.sourceLayouts = pq.topology.sourceLayouts;
            r.sourceShape = pq.topology.sourceShape;
            r.sourceDistance = pq.topology.sourceDistance;
            r.sourceClearance = pq.topology.sourceClearance;
            r.sourceFits = pq.topology.sourceFits;
            r.sourceCreases = pq.topology.sourceCreases;
            r.sourceHubs = pq.topology.sourceHubs;
            r.foldedCandidates = pq.topology.foldedCandidates;
            r.foldedCaps = pq.topology.foldedCaps;
            r.sharedStrips = pq.topology.sharedStrips;
            r.sharedCandidates = pq.topology.sharedCandidates;
            r.sharedTrials = pq.topology.sharedTrials;
            r.sharedFanTrials = pq.topology.sharedFanTrials;
            r.sharedFanRepairs = pq.topology.sharedFanRepairs;
            r.sharedRepairedFaces = pq.topology.sharedRepairedFaces;
            r.sharedWorkers = pq.topology.sharedWorkers;
            r.sharedRejectSurface = pq.topology.sharedRejectSurface;
            r.sharedRejectCells = pq.topology.sharedRejectCells;
            r.sharedStaggeredCandidates = pq.topology.sharedStaggeredCandidates;
            r.sharedStaggered = pq.topology.sharedStaggered;
            r.chainCandidates = pq.topology.chainCandidates;
            r.chainTrials = pq.topology.chainTrials;
            r.chainRepairs = pq.topology.chainRepairs;
            r.chainRepairedFaces = pq.topology.chainRepairedFaces;
            r.chainStaggered = pq.topology.chainStaggered;
            r.chainRejectSurface = pq.topology.chainRejectSurface;
            r.chainRejectCells = pq.topology.chainRejectCells;
            r.chainWorkers = pq.topology.chainWorkers;
            r.frontCandidates = pq.topology.frontCandidates;
            r.frontTrials = pq.topology.frontTrials;
            r.frontRepairs = pq.topology.frontRepairs;
            r.frontRepairedFaces = pq.topology.frontRepairedFaces;
            r.frontMaxColumns = pq.topology.frontMaxColumns;
            r.frontColumns = pq.topology.frontColumns;
            r.frontDoubleTrials = pq.topology.frontDoubleTrials;
            r.frontDoubleRepairs = pq.topology.frontDoubleRepairs;
            r.frontSurfaceFits = pq.topology.frontSurfaceFits;
            r.frontWorkers = pq.topology.frontWorkers;
            r.frontRejectSurface = pq.topology.frontRejectSurface;
            r.frontRejectCells = pq.topology.frontRejectCells;
            r.volumeRejectedSurface = pq.topology.volumeRejectedSurface;
            r.volumeRejectedShellError = pq.topology.volumeRejectedShellError;
            r.volumeRejectedVolumeError = pq.topology.volumeRejectedVolumeError;
            r.volumeRejectedInvalid = pq.topology.volumeRejectedInvalid;
            r.volumeRejectedFaceTet = pq.topology.volumeRejectedFaceTet;
            r.volumeRejectedWeight = pq.topology.volumeRejectedWeight;
            r.volumeRejectedAngle = pq.topology.volumeRejectedAngle;
            r.volumeRejectedSkew = pq.topology.volumeRejectedSkew;
            r.volumeRejectedDepth = pq.topology.volumeRejectedDepth;
            r.volumeSites = pq.topology.volumeSites;
            r.volumeTrials = pq.topology.volumeTrials;
            r.volumeRepairs = pq.topology.volumeRepairs;
            r.volumeCells = pq.topology.volumeCells;
            r.volumeFaces = pq.topology.volumeFaces;
            r.volumeCrossings = pq.topology.volumeCrossings;
            r.unequalBands = pq.topology.unequalBands;
            r.coreSites = pq.topology.coreSites;
            r.coreTrials = pq.topology.coreTrials;
            r.coreRepairs = pq.topology.coreRepairs;
            r.coreCells = pq.topology.coreCells;
            r.coreFaces = pq.topology.coreFaces;
            r.hybridRepairs = pq.topology.hybridRepairs;
            r.hybridPyramids = pq.topology.hybridPyramids;
            r.hybridTets = pq.topology.hybridTets;
            r.hybridFaces = pq.topology.hybridFaces;
            r.jointRepairs = pq.topology.jointRepairs;
            r.jointWalls = pq.topology.jointWalls;
            r.jointInterfaces = pq.topology.jointInterfaces;
            r.jointPoints = pq.topology.jointPoints;
            r.jointMovedRepairs = pq.topology.jointMovedRepairs;
            r.jointMovedWalls = pq.topology.jointMovedWalls;
            r.deepWallOffsets = pq.topology.deepWallOffsets;
            r.multiTrials = pq.topology.multiTrials;
            r.multiRefills = pq.topology.multiRefills;
            r.multiParents = pq.topology.multiParents;
            r.multiCells = pq.topology.multiCells;
            r.multiFaces = pq.topology.multiFaces;
            r.maxSpacingRatio = pq.topology.maxSpacingRatio;
            r.irregularSeconds = pq.topology.irregularSeconds;
            r.restoreSeconds = pq.topology.restoreSeconds;
            r.neighbourSeconds = pq.topology.neighbourSeconds;
            r.stackSeconds = pq.topology.stackSeconds;
            r.lowWeightFaces = pq.lowWeightFaces;
            r.minWeight = pq.minWeight;
            r.aboveTarget = label(sites.size());
            r.maxSkew = skew;
            label worst = -1;
            for( label i = 0; i < label(sites.size()); ++i )
                if( worst < 0 || sites[i].skewness > sites[worst].skewness )
                    worst = i;
            if( worst >= 0 )
                r.worstAt = sites[worst].centre;
            r.complete = complete;
            r.tSmooth = tSmooth; r.tFaceTet = tFaceTet; r.tFold = tFold; r.tMeasure = tMeasure;
            runSummary::passDone(r);
        }

        if( !complete )
        {
            runSummary::write(casePath);
            // Refinement broke the domain; the best complete pass is kept.
            if( offsetInstead(pass) ) continue;
            break;
        }

        // Skewness tiers: 0 at or below the target, 1 below the acceptance
        // limit (3.8 by default; checkMesh fails at 4), 2 failing. Above the
        // target the lower skewness wins; at or below it, fewer face tets.
        auto tierOf = [&](const scalar s)
        {
            return s >= min(settings.maxAcceptableSkewness, scalar(4)) ? 2
                 : s > settings.targetMaxSkewness ? 1 : 0;
        };
        const label tier = tierOf(skew), bestTier = tierOf(bestSkewness);
        // (a damaged wall is the wrong shape, which no better cell makes up for)
        if( !settings.cutCells && !Pstream::parRun() )
        {
            generator->measureSnappedWalls(false);
            generator->findLostPatches();
        }
        const cutCellMesher::wallDamage damaged = cutCellMesher::lastWallDamage();
        // (the rounds at the start of a pass are for cut cells: nothing of a snapped mesh is left for them)
        if( !settings.cutCells ) cutCellMesher::lastWallDamage() = cutCellMesher::wallDamage();
        const bool compareLinks = pq.badLinks>=0 && bestLinks>=0;
        // Only replace a usable mesh if the junction repair clears
        // every failure, preserves the domain and does not add a poor
        // interpolation weight. The native written-mesh gate still runs.
        bool admissible=true;
        if( trialTaper )
        {
            admissible=!errors && !damaged.faces && !faceTets && layers
                && !pq.badLinks && !tier && nSquashed<=bestSquashed && pq.lowWeightFaces<=bestLowWeight
                && pq.minWeight>=0.999*junctionWeight
                && mag(volume-bestVolume)<=0.0005*bestVolume
                && patchSizes.size()==bestPatchSizes.size();
            forAll(patchSizes,i)
                if( admissible && mag(patchSizes[i]-bestPatchSizes[i])>0.02*bestPatchSizes[i] )
                    admissible=false;
        }
        if( trialSheet )
        {
            // A smaller count of failures is progress, not final acceptance.
            // The independent written-mesh checks still have to clear it.
            const bool improved = faceTets<bestFaceTets || errors<bestErrors
                || pq.badLinks<bestLinks || (bestTier==2 && tier<2) || (!bestLayers && layers);
            const bool quality = !errors && !pq.badLinks && layers && tier<2 && tier<=bestTier && nSquashed<=bestSquashed
                && faceTets<=bestFaceTets && pq.lowWeightFaces<=bestLowWeight
                && pq.minWeight>=0.999*sheetWeight
                && pq.maxNonOrtho<=max(bestNonOrtho,scalar(70))+1e-6;
            const bool walls = (!settings.cutCells || damaged.measured)
                && !damaged.faces && !damaged.unresolved
                && !cutCellMesher::lastMissingPart().lost()
                && mag(volume-bestVolume)<=0.0005*bestVolume
                && patchSizes.size()==bestPatchSizes.size();
            bool sameDomain=walls;
            forAll(patchSizes,i)
                if( sameDomain && mag(patchSizes[i]-bestPatchSizes[i])>0.02*bestPatchSizes[i] )
                    sameDomain=false;
            const bool spacing=generator->nCells()<sheetTrialLimit
                && !errors && protectsSheet(bestSheet,generator->sheetPatches());
            admissible=improved && quality && sameDomain && spacing;
            Info<< "Sheet comparison: standard pass " << bestPass
                << " face tets " << bestFaceTets << " -> " << faceTets
                << " improved a metric=" << improved << " quality=" << quality
                << " domain=" << sameDomain << " wall spacing=" << spacing << endl;
        }
        const bool better = admissible && (
            bestPass < 0
         || (layers != bestLayers ? layers
          : (errors == 0) != (bestErrors == 0) ? errors == 0
          : (damaged.faces == 0) != (bestDamage.faces == 0) ? damaged.faces == 0
          // (a hole through a part of the wall lets the flow through, whatever the cells are like)
          : damaged.holes != bestDamage.holes && !errors && tier < 2 && bestTier < 2 ? damaged.holes < bestDamage.holes
          // (a valid mesh with a pocket in it, a few places of its wall not right, before one without the pocket)
          : damaged.lostPatch != bestDamage.lostPatch && !errors && tier < 2 && bestTier < 2 ? !damaged.lostPatch
          : (tier == 2) != (bestTier == 2) ? tier < bestTier
          : errors != bestErrors ? errors < bestErrors
          : damaged.unresolved != bestDamage.unresolved ? damaged.unresolved < bestDamage.unresolved
          : damaged.faces && damaged.betterThan(bestDamage, !settings.cutCells) ? true
          : damaged.faces && bestDamage.betterThan(damaged, !settings.cutCells) ? false
          : compareLinks && (pq.badLinks==0)!=(bestLinks==0) ? pq.badLinks==0
          : nSquashed != bestSquashed ? nSquashed < bestSquashed
          : (faceTets == 0) != (bestFaceTets == 0) ? faceTets == 0
          : compareLinks && pq.badLinks!=bestLinks ? pq.badLinks<bestLinks
          : tier != bestTier ? tier < bestTier
          : tier > 0 && skew != bestSkewness ? skew < bestSkewness
          : faceTets != bestFaceTets ? faceTets < bestFaceTets
          : pq.lowWeightFaces != bestLowWeight ? pq.lowWeightFaces < bestLowWeight
          : skew < bestSkewness));
        // A pass that comes out exactly as the best one did (the same
        // counts, the same worst skewness, the same volume and patch faces)
        // is the same mesh: the refinement asked for after that pass
        // changed nothing, and another try would not either. (A sphere with
        // 10 thick offset layers, 1.9 M cells: three identical passes, 50 s
        // each, where one was enough.)
        const bool sameAsBest =
            bestPass >= 0 && !better && layers == bestLayers && errors == bestErrors
         && pq.badLinks==bestLinks && nSquashed==bestSquashed && damaged.faces == bestDamage.faces && faceTets == bestFaceTets && pq.lowWeightFaces == bestLowWeight && mag(skew - bestSkewness) <= 1e-12*max(scalar(1), mag(skew))
         && mag(volume - bestVolume) <= 1e-12*max(scalar(1), mag(volume)) && patchSizes == bestPatchSizes;
        if( better )
        {
            // Write each new best mesh now rather than regenerating it later
            taper.clear();
            if( !trialTaper && pq.tetAtJunction && settings.cutCells
             && settings.closedWall.empty() && layers && !tier && !errors
             && !pq.badLinks && !damaged.faces && !cutCellMesher::lastMissingPart().lost()
             && cutCellMesher::layerFallback() && cutCellMesher::layerRetreatRounds()>0
             && wholeCells<largeFrom && !window.active() && windowPieces.empty() )
            {
                // Save settings only. The current best mesh stays on disk.
                junction.refinements=refinements;
                junction.spots=cutCellMesher::layerRetreatSpots();
                junction.bare=cutCellMesher::layerBareSpots();
                junction.edges=cutCellMesher::layerEdgeFallback();
                junction.keepCells=cutCellMesher::keepWallCells();
                junction.keepPlaces=cutCellMesher::keepWallPlaces();
                junctionWeight=pq.minWeight;
                for( const point& x : pq.tetSites )
                {
                    const scalar h=generator->octreeCellSizeAt(x);
                    if( h>VSMALL && h<GREAT )
                        taper.push_back(cutCellMesher::layerRetreat{x,0,0,h,1.75*h});
                }
            }
            if( mayCompare && !trialSheet )
            {
                bestSheet.clear();
                std::string reason="no eligible failure";
                if( errors || faceTets || pq.badLinks>0 || tier==2 || !layers )
                {
                    if( generator->nCells()>=sheetTrialLimit ) reason="size limit";
                    else if( settings.cutCells && !damaged.measured ) reason="wall check unavailable";
                    else if( damaged.faces ) reason="wall damage";
                    else if( damaged.unresolved ) reason="unmeasured wall points";
                    else if( cutCellMesher::lastMissingPart().lost() ) reason="missing wall";
                    else if( window.active() || !windowPieces.empty() ) reason="active repair window";
                    else
                    {
                        bestSheet=generator->sheetPatches();
                        reason=bestSheet.empty() ? "unavailable wall profile" : "eligible";
                        sheet.refinements=refinements;
                        sheet.spots=cutCellMesher::layerRetreatSpots();
                        sheet.bare=cutCellMesher::layerBareSpots();
                        sheet.edges=cutCellMesher::layerEdgeFallback();
                        sheet.keepCells=cutCellMesher::keepWallCells();
                        sheet.keepPlaces=cutCellMesher::keepWallPlaces();
                        sheetWithoutLocal=retryWithoutLocalLayers;
                        sheetWeight=pq.minWeight;
                    }
                }
                runSummary::set("sheetRecoveryComparison",reason);
                Info<< "Sheet comparison: standard pass " << pass << " " << reason.c_str() << endl;
            }
            bestVolume = volume;
            bestPatchSizes = patchSizes;
            bestLayers = layers;
            bestErrors = errors;
            bestFaceTets = faceTets;
            bestLinks = pq.badLinks;
            bestSquashed = nSquashed;
            bestDamage = damaged;
            bestMissing = cutCellMesher::lastMissingPart();
            bestLowWeight = pq.lowWeightFaces;
            bestSkewness = skew;
            bestNonOrtho = pq.maxNonOrtho;
            bestSymmetryPlanes = generator->symmetryPlanes();
            bestPass = pass;
            // finishQuality has applied the exact symmetry projection and
            // checked any collapsed edges. Write the points it measured.
            // (snapped, of a sound mesh: but for wall points that can go nearer to the surface without harm)
            if( !settings.cutCells && !errors )
                generator->wallPointsBackAtLast(skew, pq.maxNonOrtho, faceTets, damaged.faces);
            generator->writeMesh();
            runSummary::keptCurrentPass();
            Info<< "Quality loop: pass " << pass << " is the best so far; written" << endl;
        }
        runSummary::write(casePath);

        // Once the best pass meets the target, stop at the first pass that is
        // not better; otherwise allow one more try.
        nonImproving = better ? 0 : nonImproving + 1;
        // A small unresolved patch can straddle the rim of the
        // refined cells. Allow one wider neighbourhood on the first
        // stall, still within the pass count and the repair budget.
        const bool tryWider = tetRetries>0 && nonImproving==1 && errors==0
            && sites.empty() && !damaged.faces
            && tier<2 && bestFaceTets>0 && bestFaceTets<=4 && layers
            && faceTets>0 && faceTets<=32 && generator->nCells()<200000;
        if( trialSheet )
        {
            runSummary::set("sheetRecoveryComparison",better ? "retained" : "rejected");
            Info<< "Sheet comparison: " << (better ? "candidate retained" : "standard pass retained") << endl;
            if( offsetInstead(pass) ) continue;
            break;
        }
        const auto startSheetTrial = [&]()
        {
            if( bestSheet.empty() ) return false;
            if( pass>=settings.maxRefinementPasses )
            {
                runSummary::set("sheetRecoveryComparison","pass limit");
                Info<< "Sheet comparison skipped: no quality pass left" << endl;
                return false;
            }
            refinements=sheet.refinements;
            cutCellMesher::layerRetreatSpots()=sheet.spots;
            cutCellMesher::layerBareSpots()=sheet.bare;
            cutCellMesher::layerEdgeFallback()=sheet.edges;
            cutCellMesher::keepWallCells()=sheet.keepCells;
            cutCellMesher::keepWallPlaces()=sheet.keepPlaces;
            cutCellMesher::layerRetreatMemory()=cutCellMesher::retreatMemory();
            retryWithoutLocalLayers=sheetWithoutLocal;
            trialSheet=true;
            ++pass;
            runSummary::set("sheetRecoveryComparison","candidate incomplete");
            runSummary::set("sheetRecoveryStandardPass",bestPass);
            Info<< "Sheet comparison: one recovery candidate from standard pass " << bestPass << endl;
            return true;
        };
        // Sheet layers stand between the wall and the grid: at a sharp edge or in a narrow corner no point goes on to the
        // edge with them there. Where the wall is not right the next mesh has no layers, and only what is still wrong after
        // that gets finer cells. (Offset layers retreat from such places in their rounds, layerRetreat. A wedge of 11
        // degrees: right without layers, and with them the mesh stopped 1.6 cells short of the edge. A compressor with cut
        // cells: right without layers, 39 faces off with them, and two whole meshes with finer cells there left 25.)
        // The number of places that had them until now
        const auto leaveBare = [&](const cutCellMesher::wallDamage& wall) -> label
        {
            const dictionary& bl = generator->meshDict().subOrEmptyDict("boundaryLayers");
            // (a snapped mesh with a thousand faces off the surface has angles or gaps all over that its cells do not fill:
            // the next one has them too. Packed spheres: 1377 faces, and 1710 without layers at 335 places)
            if( (!wall.faces && wall.lost.empty()) || wall.faces > (settings.cutCells ? 4096 : hopeless) || bareRounds >= 2 || Pstream::parRun()
             || cutCellMesher::offsetLayers(generator->meshDict()) || !generator->hasBoundaryLayers()
             || (settings.cutCells && !generator->meshDict().found("boundaryLayers"))
             || !bl.lookupOrDefault<bool>("layerFallback", true) || pass >= settings.maxRefinementPasses || budgetSpent() ) return 0;
            // (a patch that is lost altogether needs cells that fit there first)
            if( !wall.lost.empty() && !(wall.missingCells > 0) && refinedLost < lostRounds ) return 0;
            // (a second time only where the first was a third of the way at least)
            if( bareRounds && wall.faces > 0.7*bareFrom ) return 0;
            const std::vector<cutCellMesher::layerRetreat> before(cutCellMesher::sheetBareSpots());
            const label n = cutCellMesher::leaveBare(wall, pass);
            // (without any layers there the next mesh would be the same one: finer cells are asked for at once)
            if( n && !settings.cutCells && !generator->layersAtBareSpots(pass) )
            {
                cutCellMesher::sheetBareSpots() = before;
                return 0;
            }
            if( n )
            {
                ++bareRounds;
                bareFrom = wall.faces;
                barePass = pass + 1;
                bareBefore = before;
                Info<< "Quality loop: no layers in the next mesh at " << n << " places where the wall is not right" << endl;
            }
            return n;
        };
        // Cells that are not valid after another mesh, whatever that one changed:
        // legacyEnhanced gives its layers the height of the dictionary whatever room there is, and in a narrow corner
        // finer cells only move the place about. The layers are planned to the room from here on, as constraintPlanner
        // does. (A coarse compressor: 11, 8, 5, 8 and 12 wrong faces in five meshes; without layers at those places 12
        // and 32, where the layers ended; none with the planner.)
        const auto planLayers = [&]() -> bool
        {
            const bool tooSkewed = wholeCells >= largeFrom && tierOf(pq.maxSkew) >= 2;
            if
            (
                (!errors && !tooSkewed) || pass >= settings.maxRefinementPasses || !layers || !generator->hasBoundaryLayers()
             || cutCellMesher::sheetLayersPlanned()
             || !generator->meshDict().subOrEmptyDict("boundaryLayers").lookupOrDefault<bool>("layerFallback", true)
             || generator->meshDict().subOrEmptyDict("boundaryLayers").lookupOrDefault<word>
                (
                    "boundaryLayerArchitecture", "legacyEnhanced"
                ) != "legacyEnhanced"
             || (settings.cutCells && !generator->meshDict().found("boundaryLayers"))
            ) return false;
            cutCellMesher::sheetLayersPlanned() = true;
            runSummary::set("layersPlannedFromPass", pass + 1);
            Info<< "Quality loop: legacyEnhanced left " << errors << " validity errors"
                << (tooSkewed ? " and faces too skewed" : "") << "; from here on the layers are planned to"
                << " the room there is, as constraintPlanner does (boundaryLayers/layerFallback no keeps to legacyEnhanced)" << endl;
            // (what was kept, left out or refined for the other layers does not hold for these)
            cutCellMesher::keepWallCells() = false;
            cutCellMesher::keepWallPlaces().clear();
            cutCellMesher::sheetBareSpots().clear();
            keptWallCellsIn = -1;
            bareRounds = 0;
            refinedWall = false;
            nonImproving = 0;
            errorsBefore = 0;
            retryWithoutLocalLayers = false;
            ++pass;
            return true;
        };
        // The same for a few faces that checkMesh rejects and finer cells did not mend: they only moved the place about.
        // Without layers the cells there were valid before the layers were put in. (Rotor 37 with the planner: 1, 9, 1, 14
        // and 1 wrong faces in five meshes, each time somewhere else along the blade.)
        const auto leaveBareAtErrors = [&]() -> bool
        {
            const dictionary& bl = generator->meshDict().subOrEmptyDict("boundaryLayers");
            if( bareAtErrors >= 4 || passesAsked < 1 || !layers || Pstream::parRun() || !generator->hasBoundaryLayers()
             || cutCellMesher::offsetLayers(generator->meshDict())
             || (settings.cutCells && !generator->meshDict().found("boundaryLayers"))
             || !bl.lookupOrDefault<bool>("layerFallback", true) ) return false;
            std::vector<cartesianMeshGenerator::skewSite> wrong;
            for( const auto& s : sites ) if( tierOf(s.skewness) >= 2 ) wrong.push_back(s);
            wrong.insert(wrong.end(), pq.errorSites.begin(), pq.errorSites.end());
            if( wrong.empty() || wrong.size() > 64 || errors > 64 ) return false;
            // (nor is a snapped mesh followed that is worse than a sound one before it, in its cells and at its wall)
            if( !settings.cutCells && !bestErrors && tierOf(bestSkewness) < 2 && damaged.faces >= bestDamage.faces ) return false;
            // (it did not help the last time: the ends of the layers are the trouble. Rotor 37 with snapped cells: 4, 10, 11,
            // 10 and 6 wrong faces, and the first mesh was the one kept.)
            // (nor when the mesh that came is the same one: no layers are where the wrong faces are)
            if( bareAtErrors > 0 && errors >= errorsAtBare
             && (errors > 4 || (faceTets == faceTetsAtBare && mag(skew - skewAtBare) <= 1e-12*max(scalar(1), skew))) ) return false;
            auto& bare = cutCellMesher::sheetBareSpots();
            for( const auto& s : wrong )
            {
                const scalar cell = generator->octreeCellSizeAt(s.centre);
                const scalar h = cell > 0 && cell < GREAT ? cell : s.cellSize;
                if( h <= 0 || h >= GREAT ) continue;
                bool known = false;
                for( auto& b : bare )
                    if( magSqr(b.at - s.centre) < sqr(Foam::max(b.h, h)) )
                    {
                        if( b.round != pass ) b.depth *= 2;
                        b.round = pass;
                        known = true;
                        break;
                    }
                if( known ) continue;
                bare.push_back(cutCellMesher::layerRetreat{s.centre, 5*h, 0, h});
                bare.back().round = pass;
            }
            ++bareAtErrors;
            errorsAtBare = errors;
            faceTetsAtBare = faceTets;
            skewAtBare = skew;
            Info<< "Quality loop: no layers in the next mesh at " << label(wrong.size())
                << " places where checkMesh rejects a face since the layers were put in" << endl;
            ++pass;
            return true;
        };
        const auto startBareTrial = [&]()
        {
            if( !bestLayers || bestErrors != 0 || !leaveBare(bestDamage) ) return false;
            ++pass;
            return true;
        };
        // A mesh that left layers out and was no better: the wall gets finer cells there. With cut cells the layers come
        // back (an intake of 32 orifices: 150 faces off, 120 and cells turned inside out without the layers, none with finer
        // cells), snapped cells need both (a notch of ten degrees: 192 faces off, 174 without layers, none with finer cells
        // as well).
        const auto startFinerWall = [&]()
        {
            if( pass != barePass || refinedWall || !bestLayers || !bestDamage.faces || bestDamage.faces > 256
             || bestDamage.places.empty() || pass >= settings.maxRefinementPasses || budgetSpent()
             || generator->cornersTooNarrow(bestDamage.places) ) return false;
            std::vector<cartesianMeshGenerator::skewSite> at;
            for( const auto& place : bestDamage.places )
                if( place.h > 0 && place.h < GREAT )
                    at.push_back(cartesianMeshGenerator::skewSite{-1, place.at, place.h*(1 + 1e-9), GREAT});
            if( !addRefinementSpheres(at, settings, *generator, pass, refinements) ) return false;
            if( settings.cutCells ) cutCellMesher::sheetBareSpots() = bareBefore;
            bareRounds = 2;
            refinedWall = true;
            Info<< "Quality loop: leaving the layers out there did not help; finer cells at " << bestDamage.faces
                << " wall faces of pass " << bestPass << endl;
            ++pass;
            return true;
        };
        // A snapped mesh with a few faces off still, and the one after it no better: once more, with finer cells at the faces
        // of that one. What is right in the one and not in the other changes with every cell where parts are thinner than
        // the cells: twelve bodies with splinters stood off by 14 faces in the best mesh and by none in the next but one.
        const auto startOnceMore = [&]()
        {
            if( settings.cutCells || wallOnceMore || !bestDamage.faces || bestDamage.faces > 128 || bestErrors
             || !damaged.faces || damaged.faces > 256 || damaged.places.empty() || pass >= settings.maxRefinementPasses
             || budgetSpent() || generator->cornersTooNarrow(damaged.places) ) return false;
            std::vector<cartesianMeshGenerator::skewSite> at;
            for( const auto& place : damaged.places )
                if( place.h > 0 && place.h < GREAT )
                    at.push_back(cartesianMeshGenerator::skewSite{-1, place.at, place.h*(1 + 1e-9), GREAT});
            if( !addRefinementSpheres(at, settings, *generator, pass, refinements) ) return false;
            wallOnceMore = true;
            Info<< "Quality loop: pass " << pass << " did not improve on pass " << bestPass << "; once more, with finer cells at its "
                << damaged.faces << " wall faces that are not right" << endl;
            ++pass;
            return true;
        };
        if( trialTaper )
        {
            Info<< "Junction taper " << (better ? "accepted" : "rejected") << endl;
            if( offsetInstead(pass) ) continue;
            break;
        }
        // A successful local repair can make a useful refinement tie
        // on failed faces. If the patch tessellation changed, allow
        // one more normal-radius step from those new sites. A tie
        // never displaces the saved mesh. Identical passes still stop.
        const bool changedPatchTie = tetRetries>0 && tetRetries<settings.faceTetPasses
            && nonImproving==1 && !tryWider && !sameAsBest
            && faceTets>0 && faceTets<=32 && faceTets==bestFaceTets
            && !pq.tetSites.empty() && sites.empty() && patchSizes!=bestPatchSizes
            && !tier && !bestTier && !errors && !bestErrors && !pq.badLinks && !bestLinks
            && !damaged.faces && !bestDamage.faces && layers && bestLayers
            && generator->nCells()<200000;
        // The pass with finer cells at a damaged wall mended it, and a few
        // cells there are not valid yet: they get their own refinement
        // before the damaged wall is taken back.
        const bool wallMended = !settings.cutCells && refinedWall && bestDamage.faces && !damaged.faces
            && pass<settings.maxRefinementPasses && errors>0 && errors<=32 && !pq.errorSites.empty() && nonImproving<=2;
        if( wallMended && nonImproving>0 )
            Info<< "Quality loop: pass " << pass << " mended the wall of pass " << bestPass
                << "; going on from it for its " << errors << " validity errors" << endl;
        // (a patch that is not in the mesh yet: finer cells a quarter of the size at a time, see refineLostPlaces)
        const bool stillLost = lostBefore && !damaged.lost.empty() && refinedLost < lostRounds && lostRounds > 2
            && pass<settings.maxRefinementPasses;
        // (walls that touch, and the mesh after it has a few bad cells instead: once more, for those)
        const bool linksLeft = settings.cutCells && bestLinks > 0 && !bestErrors && !bestDamage.faces && !bestDamage.holes
            && nonImproving == 1 && errors <= 32 && !sameAsBest && pass<settings.maxRefinementPasses
            && generator->nCells() < 200000 && !budgetSpent();
        const bool stalled=pass>0 && nonImproving>0 && !changedPatchTie && !wallMended && !stillLost && !linksLeft
            && (tierOf(bestSkewness)==0 || nonImproving>=2
                // (a snapped mesh that passes, and the next with cells that are not valid: finer cells make it worse there.
                // The coarse Rotor 37: 0, 12, 40, 28 and 29 wrong faces)
                || (!settings.cutCells && errors > 4 && !bestErrors && tierOf(bestSkewness) < 2 && damaged.faces >= bestDamage.faces));
        if( !tryWider && (sameAsBest || stalled) && !taper.empty()
         && pass<settings.maxRefinementPasses && !budgetSpent() )
        {
            refinements=junction.refinements;
            cutCellMesher::layerRetreatSpots()=junction.spots;
            auto& bare=cutCellMesher::layerBareSpots();
            bare=junction.bare;
            bare.insert(bare.end(),taper.begin(),taper.end());
            cutCellMesher::layerEdgeFallback()=junction.edges;
            cutCellMesher::keepWallCells()=junction.keepCells;
            cutCellMesher::keepWallPlaces()=junction.keepPlaces;
            cutCellMesher::layerRetreatMemory()=cutCellMesher::retreatMemory();
            trialTaper=true;
            Info<< "Quality loop: one local layer taper at a patch junction, "
                << label(taper.size()) << " residual sites" << endl;
            ++pass;
            continue;
        }
        if( sameAsBest && !tryWider && !stillLost )
        {
            if( startSheetTrial() || startFinerWall() || startBareTrial() || leaveBareAtErrors() || (bestErrors && planLayers())
             || offsetInstead(pass) || startOnceMore() ) continue;
            Info<< "Quality loop: pass " << pass << " gave the same mesh as pass " << bestPass
                << " (the refinement asked for changed nothing); stopping" << endl;
            break;
        }
        // (a best pass between the target and the limit also gets one more try)
        if( !tryWider && stalled )
        {
            if( startSheetTrial() || startFinerWall() || startBareTrial() || leaveBareAtErrors() || (bestErrors && planLayers())
             || offsetInstead(pass) || startOnceMore() ) continue;
            Info<< "Quality loop: pass " << pass << " did not improve on pass "
                << bestPass << "; stopping" << endl;
            break;
        }

        // (walls that touch, still after two meshes with finer cells there: more of those only made it larger. A box with a
        // pocket behind a mouth of a cell: 45 000 cells, 200 000 in the sixth mesh, and the walls touched in each)
        if( pass >= 2 && pq.badLinks > 0 && bestLinks > 0 && !errors && !damaged.faces && offsetInstead(pass) ) continue;

        // After preserving a damaged cut cell failed, put the unresolved
        // wall sites into one ordinary refinement pass. Respect the user's
        // pass count, cell-size floor and the floor near open input seams.
        // Offset layers have their own retreat and refinement loop.
        // A snapped mesh too: a point drawn onto the wrong side of a junction
        // stands off its own wall, and finer cells there tell the two apart.
        // (again while the smallest size may still go lower for such places, see below)
        // (a snapped mesh: only while it helps. In a corner too narrow for its cells finer ones stand off as well, and more
        // of them: 34, 42, 56, 157 and 167 faces in the five meshes made of a blade that meets a plane at 20 degrees)
        const bool wallHelps = settings.cutCells || damagedBefore < 0 || damaged.faces <= 0.75*damagedBefore;
        damagedBefore = damaged.faces;
        const bool wallAgain = !settings.minRefinementAsked && floorLowered < 2 && wallHelps;
        // (a patch that is lost: cells that fit there, twice at most)
        // (with cut cells finer cells come first: they keep the layers, and a cut wall has no corners that cells cannot follow)
        const bool leftBare = layers && (!settings.cutCells || refinedWall || damaged.faces > 256) && leaveBare(damaged) > 0;
        // (not in a snapped mesh that stands off by hundreds of faces and that nothing helped: 27 spheres a fifth of a cell
        // apart, five whole meshes for the same 2100 faces)
        const bool refineLost = !leftBare && !damaged.lost.empty() && refinedLost < lostRounds
            && (settings.cutCells || damaged.lostPatch || damaged.faces <= (bareRounds ? 256 : hopeless));
        const bool refineWall = !leftBare && (!refinedWall || wallAgain) && damaged.faces
            && damaged.faces <= 256 && !damaged.places.empty()
            && !(settings.cutCells && cutCellMesher::offsetLayers(generator->meshDict()))
            && generator->meshDict().subOrEmptyDict("boundaryLayers")
                .lookupOrDefault<bool>("layerFallback", true)
            && generator->distanceToOpenSeam(damaged.at) >= 2*damaged.farthest
            // (the coarse Rotor 37 at its periodic planes, 24 degrees: 131, 155, 216 and 251 faces in the meshes that
            // followed, two of its two and a half minutes)
            && !generator->cornersTooNarrow(damaged.places);
        // A small residual can be a layer ending at a cut or a
        // snapped feature. Request one finer octree level there,
        // within the same pass count, open-seam floors and budget.
        // Leave large jobs and distributed damage to local repairs.
        // Off unless asked for (faceTetPasses): the flow solvers do not use
        // the decomposition these faces fail, and a finer octree level there
        // also thins the layers beside them, to a quarter in places. Over the
        // 62 regression cases such passes took a quarter of the time.
        const bool retryTets = !pq.tetSites.empty() && tetRetries<settings.faceTetPasses
            && generator->nCells()<1000000 && sites.empty() && !errors
            && layers && !damaged.faces && tier<2 && bestFaceTets>0;
        // (a large mesh with offset layers had its rounds for them already,
        // on windows: another pass would make all of it again)
        const bool retryLinks = pq.badLinks>0 && pq.badLinks<=32
            && !errors && !damaged.faces && bestLinks!=0
            && (wholeCells<largeFrom || !cutCellMesher::offsetLayers(generator->meshDict()));
        // (a face without area that no change beside it could do without)
        const bool retrySquashed = nSquashed && bestSquashed && nSquashed<=32 && squashedRetries<2 && !errors && !damaged.faces && tier<2
            && (wholeCells<largeFrom || !cutCellMesher::offsetLayers(generator->meshDict()));
        // (nor another mesh for the last tenths of the skewness of such a one)
        if( !settings.cutCells && !leftBare && !refineLost && damaged.faces > (bareRounds ? 256 : hopeless) && !errors && tier < 2 ) break;
        if( leftBare && sites.empty() && errors == 0 )
        {
            ++pass;
            retryWithoutLocalLayers = false;
            continue;
        }
        if( (sites.empty() && errors == 0 && layers && !refineWall && !refineLost && !retryTets && !retryLinks && !retrySquashed)
         || pass >= settings.maxRefinementPasses )
        {
            if( startSheetTrial() || startFinerWall() || startBareTrial() || leaveBareAtErrors() || (bestErrors && planLayers())
             || offsetInstead(pass) ) continue;
            break;
        }
        // (a large mesh that passes: another pass is all its rounds again, half an hour on a rotor, for a worst
        // skewness a little closer to the target when already below the configured limit. Wall faces that still
        // stand off the surface are no reason either: the rounds for them are over, and with offset layers a pass
        // asks for nothing at them. A car made all of its rounds again for two faces of skewness 3.7 and
        // came to the same 225 wall faces, a third of its time.)
        // Windows can be requested on small test or production meshes.
        // The actual cell count already bounds the face-tet retry above.
        // (The other kinds of mesh have no such rounds, but the pass brings as little: Rotor 37 with 1.3 million cells was
        // made again in 33 s for three faces of skewness 3.56, and came out with 3.61. On small meshes it does help.)
        // (nor is one of some size for less than a tenth: a wing tip of 330 000 cells took 22 s from 3.539 to 3.537)
        const bool closeEnough = wholeCells >= 100000 && skew < settings.targetMaxSkewness + 0.1;
        if( !retryTets && !retryLinks && !retrySquashed && (wholeCells >= largeFrom || closeEnough) && errors == 0 && layers && tier < 2
         && (cutCellMesher::offsetLayers(generator->meshDict()) || (!refineWall && !refineLost && !leftBare)) )
        {
            Info<< "Quality loop: within the skewness limit, " << (closeEnough ? "too close to the target" : "too large")
                << " to make again for " << label(sites.size())
                << " faces above the skewness aimed at" << endl;
            break;
        }

        if( budgetSpent() )
        {
            Info<< "Quality loop: the repair budget of this mesh is used up (" << repairSpent - repairAtProgress
                << " whole meshes since the damaged wall faces last halved, " << repairSpent << " in all, of "
                << budgetAllowed() << ", boundaryLayers/repairBudget); no further pass" << endl;
            break;
        }

        std::vector<cartesianMeshGenerator::skewSite> refineAt(sites);
        refineAt.insert(refineAt.end(), pq.errorSites.begin(), pq.errorSites.end());
        // (A few faces only the layers put wrong, fewer of them than before: the layers are left out there first. A
        // propeller with one such face went through the same two meshes again with the planner before it was mended.)
        const bool fewAndMending = settings.cutCells && cutCellMesher::lastCutFailures() == 0 && errors <= 4
                                && errors < errorsBefore && bareAtErrors < 3;
        // (Finer cells there did not mend them; a large mesh with more than a few, or with faces above the limit of the
        // skewness, is not made again to find out. The compressor: three and four meshes, one or two with this.)
        if( (errorsBefore > 0 || (wholeCells >= largeFrom && (errors > 4 || tierOf(pq.maxSkew) >= 2))) && !fewAndMending && planLayers() ) continue;
        // Every cell was valid before the layers went in: it is the layers that do not fit there, and finer cells only make
        // more ends of layers. (Rotor 37 with the planner: 10 wrong faces, 60 with finer cells there, 1 without the layers.)
        if( errors > 0 && settings.cutCells && cutCellMesher::lastCutFailures() == 0 && leaveBareAtErrors() )
        {
            errorsBefore = errors;
            retryWithoutLocalLayers = false;
            continue;
        }
        // (a large mesh does not go through all the passes with finer cells first)
        if( errors > 0 && errorsBefore > 0 && wholeCells >= largeFrom && leaveBareAtErrors() )
        {
            errorsBefore = errors;
            retryWithoutLocalLayers = false;
            continue;
        }
        errorsBefore = errors;
        // The face that fails is often a small piece of a cell (of a cut cell, or of a layer that was split): half its longest edge is under
        // the smallest size, and the place was passed over without a word whenever another could be refined
        // (a propeller: one wrong face in every pass, and finer cells only at the wall faces off the surface).
        // It is refined at the size of the cell it lies in.
        {
            label nByCell = 0;
            for( auto& s : refineAt )
            {
                // (the site of a validity error carries GREAT)
                if( tierOf(s.skewness) < 2 || 0.5*s.cellSize >= settings.minRefinementCellSize ) continue;
                const scalar cell = generator->octreeCellSizeAt(s.centre);
                if( cell >= GREAT || 0.5*cell < settings.minRefinementCellSize*(1 - 1e-9) ) continue;
                s.cellSize = Foam::max(cell, 2*settings.minRefinementCellSize);
                ++nByCell;
            }
            std::vector<point> failing;
            for( const auto& s : refineAt ) if( tierOf(s.skewness) >= 2 ) failing.push_back(s.centre);
            if( !failing.empty() )
            {
                Info<< "Quality loop: faces that checkMesh rejects at";
                for( size_t i = 0; i < failing.size() && i < 5; ++i )
                    Info<< " " << failing[i] << " (cells of " << generator->octreeCellSizeAt(failing[i]) << ")";
                Info<< (failing.size() > 5 ? " ..." : "");
                if( nByCell ) Info<< "; " << nByCell << " of them smaller than the cells there, refined at the size of the cells";
                Info<< endl;
            }
        }

        if( retryLinks )
        {
            for( const point& x : pq.contactSites )
            {
                const scalar h=generator->octreeCellSizeAt(x);
                if( h>VSMALL && h<GREAT )
                    refineAt.push_back(cartesianMeshGenerator::skewSite{-1,x,h,GREAT,true});
            }
            Info<< "Quality loop: " << pq.badLinks << " boundary contacts" << endl;
        }
        if( retrySquashed )
        {
            ++squashedRetries;
            for( const auto& s : pq.squashedSites ) if( s.cellSize>VSMALL && s.cellSize<GREAT ) refineAt.push_back(s);
            Info<< "Quality loop: " << nSquashed << (nSquashed>1 ? " faces" : " face") << " without area left; finer cells there" << endl;
        }
        if( retryTets )
        {
            ++tetRetries;
            if( changedPatchTie )
                Info<< "Quality loop: failure count tied after patch changes, "
                    << "trying one more local refinement" << endl;
            for( const point& x : pq.tetSites )
            {
                const scalar h=generator->octreeCellSizeAt(x);
                if( h>VSMALL && h<GREAT )
                    refineAt.push_back(cartesianMeshGenerator::skewSite{-1,x,h,GREAT});
            }
            Info<< "Quality loop: " << (tryWider ? "wider " : "")
                << "local refinement at " << label(pq.tetSites.size())
                << " residual face-tet sites" << endl;
        }
        if( refineWall )
        {
            refinedWall = true;
            for( const auto& place : damaged.places )
                if( place.h > 0 && place.h < GREAT )
                {
                    // Octree spacing is a difference of coordinates. A nominal
                    // 0.78125 mm edge was 4.4e-17 m short on a rotor. Round
                    // up at the floor only, never refine below that floor.
                    const scalar hMin = 2*settings.minRefinementCellSize;
                    const scalar h = place.h < hMin && hMin-place.h <= 1e-12*hMin
                        ? hMin : place.h;
                    refineAt.push_back(cartesianMeshGenerator::skewSite{-1, place.at, h, GREAT});
                }
            Info<< "Quality loop: requesting local refinement at " << damaged.faces
                << " unresolved " << (settings.cutCells ? "cut" : "snapped") << " wall faces" << endl;
        }
        // Limit the first refinement around one failing face to two
        // cell widths. A larger region can disturb sound layer endings.
        // Leave contact repairs and subsequent requests unchanged.
        const bool isolated = retryTets && !retryLinks && pass==0
            && pq.faceTets==1 && refineAt.size()==1
            && (!settings.cutCells || cutCellMesher::offsetLayers(generator->meshDict()));
        label nSpheres = addRefinementSpheres(refineAt, settings, *generator, pass,
            refinements, tryWider && retryTets, isolated);
        lostBefore = refineLost;
        if( refineLost )
        {
            nSpheres += refineLostPlaces(damaged, pass);
        }
        if( nSpheres && isolated )
        {
            runSummary::set("isolatedRefinementRadius", 2.0);
            Info<< "Quality loop: isolated face, refinement radius 2 cell widths" << endl;
        }

        // The last resort before giving up. A site's size is the longest edge
        // of its face, which stands for the size of the cells there. It does
        // not where the face is a small piece of a layer stack or of a cut
        // cell: half of an edge of a few micrometres is under the smallest
        // size the loop may ask for, and where that held for every site the
        // loop stopped with "remaining faces are at the minimum refinement
        // cell size" at cells sixteen times that size, keeping a mesh that
        // checkMesh rejects. When no site can be refined at its own size, a
        // face that checkMesh rejects (a validity error, or skewness above 4)
        // and that is under half the octree cell it lies in is refined at
        // that cell's size. A pass in which the loop could refine anything
        // goes as it did before, and so does one whose mesh checkMesh accepts.
        if( !nSpheres )
        {
            std::vector<cartesianMeshGenerator::skewSite> failingAt;
            for(const auto& s : refineAt)
            {
                // (the site of a validity error carries GREAT)
                if( tierOf(s.skewness) < 2 )
                    continue;
                const scalar cell = generator->octreeCellSizeAt(s.centre);
                if( s.cellSize < 0.5*cell )
                {
                    failingAt.push_back(s);
                    failingAt.back().cellSize = cell;
                }
            }
            if( !failingAt.empty() )
                nSpheres = addRefinementSpheres(failingAt, settings, *generator, pass, refinements);
            if( nSpheres )
                Info<< "Quality loop: " << label(failingAt.size()) << " failing faces are under half"
                    << " the size of the cells they lie in; refining there at the size of those cells" << endl;
        }
        // A mesh that checkMesh rejects, or with a few wall faces off the
        // surface, whose places are all at the smallest size: there alone the
        // cells may be up to two levels finer. What fails is one arrangement
        // of a cell and the surface in thousands (a propeller's blade edge
        // thinner than the cells: two cells of 2.7 million), and finer cells
        // give another. A size given in the dictionary is kept to.
        // (Such a place does not wait until nothing else can be refined. The passes brought finer cells to
        // places within the limits, and the loop stopped for want of progress: a wind turbine kept five faces of
        // skewness 5.5 that finer cells mend at once.)
        const bool nothing = !nSpheres;
        std::vector<cartesianMeshGenerator::skewSite> stuck;
        if( !nothing )
            for(const auto& s : refineAt)
            {
                if( tierOf(s.skewness) < 2 ) continue;
                const scalar cell = generator->octreeCellSizeAt(s.centre);
                const scalar h = cell < GREAT ? Foam::max(s.cellSize, cell) : s.cellSize;
                if( 0.5*h >= settings.minRefinementCellSize*(1 - 1e-9) ) continue;
                stuck.push_back(s);
                stuck.back().cellSize = h;
            }
        if
        (
            (nothing || !stuck.empty()) && !leftBare && !settings.minRefinementAsked && floorLowered < 2
         && (errors > 0 || tierOf(pq.maxSkew) >= 2 || (damaged.faces > 0 && damaged.faces <= 256))
        )
        {
            std::vector<cartesianMeshGenerator::skewSite> lastAt(stuck);
            for(const auto& s : refineAt)
                if( nothing && tierOf(s.skewness) >= 2 )
                {
                    lastAt.push_back(s);
                    const scalar cell = generator->octreeCellSizeAt(s.centre);
                    if( cell < GREAT ) lastAt.back().cellSize = Foam::max(s.cellSize, cell);
                }
            if( nothing && damaged.faces <= 256 )
                for( const auto& place : damaged.places )
                    if( place.h > 0 && place.h < GREAT )
                        lastAt.push_back(cartesianMeshGenerator::skewSite{-1, place.at, place.h, GREAT});
            // (a cell's size is a difference of coordinates: it may be short of its nominal one by a rounding)
            label nFiner = 0;
            while( !nFiner && floorLowered < 2 )
            {
                settings.minRefinementCellSize *= floorLowered ? 0.5 : 0.5*(1 - 1e-9);
                ++floorLowered;
                nFiner = addRefinementSpheres(lastAt, settings, *generator, pass, refinements);
            }
            nSpheres += nFiner;
            if( nFiner )
                Info<< "Quality loop: " << label(lastAt.size()) << " places still fail at the smallest cell size; there alone"
                    << " cells down to " << settings.minRefinementCellSize << " are made (meshQuality/minRefinementCellSize"
                    << " sets a size that is never gone below)" << endl;
        }
        if( !nSpheres && !leftBare )
        {
            if( startSheetTrial() || startFinerWall() || startBareTrial() || leaveBareAtErrors() || (bestErrors && planLayers())
             || offsetInstead(pass) ) continue;
            Info<< "Quality loop: remaining faces are at the minimum refinement "
                << "cell size" << endl;
            break;
        }
        ++pass;
        retryWithoutLocalLayers = false;
    }

    if( !settings.active )
    {
        generator->constrainSymmetryPlanes(true);
        generator->writeMesh();
        runSummary::keptCurrentPass();
        bestDamage = cutCellMesher::lastWallDamage();
        bestMissing = cutCellMesher::lastMissingPart();
    }
    else
        Info<< "Quality loop: kept pass " << bestPass << " with " << bestErrors
            << " validity errors, " << bestFaceTets << " face-tet failures and max"
            << " skewness " << bestSkewness << endl;
    if( settings.active && !bestLayers )
        Info<< "Quality loop: the kept mesh has NO boundary layers" << endl;

    // Last-resort validity gate. When the kept mesh still has faces regular
    // checkMesh rejects (inverted pyramids, negative cells, faces at 90
    // degrees) the local repair written for cut cells is run on the written
    // mesh, limited to those failures: it merges an offending cell with a
    // neighbour (a layer cell with the one above it) or moves a free point.
    // It never takes cells away at the wall. A mesh that passes is not read.
    const bool skewOnly = bestErrors == 0 && bestSkewness >= min(settings.maxAcceptableSkewness, scalar(4));
    if
    (
        settings.active && settings.validityGate && !settings.cutCells
     && bestPass >= 0 && (skewOnly || bestErrors > 0) && bestErrors != labelMax
    )
    {
        generator.clear();

        dictionary gate;
        gate.add("finalRepair", true);
        gate.add("repairMaxSkewness", skewOnly
            ? min(settings.maxAcceptableSkewness, scalar(4)) : settings.maxAcceptableSkewness);
        gate.add("repairMaxNonOrtho", skewOnly ? max(scalar(70), bestNonOrtho) : scalar(89));
        gate.add("absorbFraction", scalar(0));
        gate.add("absorbInvalidFraction", scalar(0));
        gate.add("finalAbsorbFraction", scalar(0));
        gate.add("dropFraction", scalar(0));

        if( skewOnly )
            Info<< "Validity gate: kept mesh reaches the skewness limit ("
                << bestSkewness << "). Retrying with fixed boundary faces" << endl;
        else
            Info<< "Validity gate: the kept mesh has " << bestErrors
                << " validity errors; repairing them locally" << endl;

        polyMeshGen pmg(runTime);
        pmg.read();
        const MeasuredBoundary measured(pmg);
        scalar finalSkew = 0;
        const bool repaired = skewOnly
            ? cutCellMesher::repairSnappedSkew(pmg, gate, finalSkew)
            : cutCellMesher::finalRepair(pmg, gate);
        // The rescue evaluated the geometry before this check. If it displaced
        // a symmetry point, retain the already evaluated mesh on disk.
        if( repaired && bestSymmetryPlanes.apply(pmg) )
            Info<< "Validity gate: repair moved the symmetry boundary; kept the previous mesh" << endl;
        else if( repaired )
        {
            if( !skewOnly )
            {
                const label fits=cartesianMeshGenerator::finishValidityRepair
                    (pmg,settings.targetMaxSkewness);
                if( fits ) runSummary::set("validityGateInteriorFits",double(fits));
            }
            flatFaces::fold(pmg, "the validity gate", settings.targetMaxSkewness);
            bestSymmetryPlanes.apply(pmg, true);
            if( !measured.matches(pmg) )
            {
                runSummary::set("snappedMeasuredFaces",0);
                Info<< "Validity gate: changed boundary. Source comparison requires review" << endl;
            }
            pmg.write();
            runSummary::set("validityGate", skewOnly ? "repairedSkewness" : "repaired");
            if( skewOnly ) runSummary::set("finalMaxSkewness", finalSkew);
            Info<< "Validity gate: repaired mesh written (" << pmg.cells().size()
                << " cells)" << endl;
        }
        else
        {
            if( skewOnly ) runSummary::set("validityGate", "keptPrevious");
            Info<< "Validity gate: retained the kept mesh" << endl;
        }
    }

    // checkMesh passes a mesh whose wall is in the wrong place: the mesher says so itself, and the runner
    // (tests/tools/run_mesher.sh) and the GUI take it for a failed mesh.
    if( settings.active && bestPass < 0 )
        throw std::runtime_error("No complete mesh passed the domain and required wall checks.");
    // (what is left on a snapped mesh has its own entries in the summary, and a verdict of its own)
    if( !settings.cutCells )
    {
        const bool measured = bestDamage.measured;
        bestDamage = cutCellMesher::wallDamage();
        bestDamage.measured = measured;
    }
    runSummary::set("wallDamagedFaces", bestDamage.faces-bestDamage.predictedInvalid-bestDamage.touching-bestDamage.missingInFaces);
    runSummary::set("wallMissingPlaces", bestDamage.missing);
    runSummary::set("wallMissingCells", bestDamage.missingCells);
    runSummary::set("wallHoles", bestDamage.holes);
    if( bestDamage.holes )
        Info<< "Wall check: WARNING: there are holes in this mesh through a part of the wall that is thinner than the cells there ("
            << bestDamage.holes << " points of the surface lie in them). Use cells of half its thickness there" << endl;
    if( bestDamage.missing )
        Info<< "Wall check: WARNING: in " << bestDamage.missing << (bestDamage.missing == 1 ? " place" : " places")
            << " the mesh leaves out a part of the wall, up to " << bestDamage.missingCells
            << " cells deep: it is thinner than the cells there. Smaller cells there keep it" << endl;
    runSummary::set("wallPredictedInvalid", bestDamage.predictedInvalid);
    runSummary::set("wallOffsetWarnings", label(bestDamage.allowances.size()));
    for( const auto& offset : bestDamage.allowances )
        Info<< "Wall allowance: patch=" << offset.patch << " at=" << offset.at
            << " metres=" << offset.depth << " cells=" << offset.depth/offset.h << endl;
    runSummary::set("wallDamageCells", bestDamage.cells);
    // (lower than damage, and no reason to reject the mesh: but a user should know of them)
    runSummary::set("wallStepFaces", bestDamage.steps);
    if( bestDamage.steps )
    {
        runSummary::set("wallStepDistance", bestDamage.stepDistance);
        runSummary::set("wallStepPatch", std::string(bestDamage.stepPatch));
        Info<< "Wall check: " << bestDamage.steps << " wall faces of this mesh stand a little off the input surface, up to "
            << bestDamage.stepDistance << " m, where a column of the layers is missing: the worst at " << bestDamage.stepAt
            << " on " << bestDamage.stepPatch << endl;
    }
    runSummary::set("wallUnmeasuredPoints", bestDamage.unresolved);
    if( bestDamage.unresolved )
        Info<< "Wall check: " << bestDamage.unresolved << " wall points could not be measured" << endl;
    if( bestDamage.faces )
    {
        runSummary::set("wallDamageDistance", bestDamage.farthest);
        runSummary::set("wallDamagePatch", std::string(bestDamage.patch));
        Info<< "Wall check: THE WALL OF THIS MESH IS DAMAGED: " << bestDamage.faces << " wall faces stand up to "
            << bestDamage.cells << " grid cells (" << bestDamage.farthest << " m) off the input surface, the worst at "
            << bestDamage.at << " on " << bestDamage.patch;
        // (a hole in the input is closed by the mesh, somewhere: no setting puts that on the surface)
        if( generator.valid() && generator->distanceToOpenSeam(bestDamage.at) < 2*bestDamage.farthest )
        {
            runSummary::set("wallDamageAtHole", 1);
            Info<< ". The input surface has an open edge there: close the hole in the geometry" << endl;
        }
        else
            Info<< ". Refine the cells there, or ask for thinner or fewer layers on that patch" << endl;
    }

    if( bestMissing.lost() )
    {
        runSummary::set("wallMissingPatch", std::string(bestMissing.patch));
        runSummary::set("wallMissingShare", 1 - bestMissing.share);
        Info<< "Wall check: PART OF THE SURFACE IS MISSING FROM THIS MESH: " << 100*(1 - bestMissing.share)
            << " % of patch " << bestMissing.patch << ", which is thinner than the cells there. Use cells of half its"
            << " thickness or less there. A sheet without any thickness cannot be kept: give it one in the geometry" << endl;
    }

    runSummary::set("status", "meshWritten");
    const scalar cpuSeconds = runTime.elapsedCpuTime();
    const auto wallSeconds = runTime.elapsedClockTime();
    Info<< "ExecutionTime = " << cpuSeconds << " s\n"
        << "ClockTime = " << wallSeconds << " s" << endl;
    runSummary::set("executionTime_s", cpuSeconds);
    runSummary::set("clockTime_s", wallSeconds);
    runSummary::write(casePath);

    Info<< "End\n" << endl;

    // (the mesh is written: the end of the program frees it at once, list by list it takes a second)
    generator.ptr();

    return 0;
}

int main(int argc, char *argv[])
{
    threadBudget::waitAsleep(argv);
#   include "setRootCase.H"
#   include "createTime.H"
    try
    {
        return generateMesh(runTime);
    }
    catch (const std::exception& error)
    {
        Info<< "Mesh generation refused: " << error.what() << endl;
        runSummary::set("status", "refused");
        runSummary::set("error", error.what());
        runSummary::write(runTime.path());
        return 2;
    }
}


// ************************************************************************* //
