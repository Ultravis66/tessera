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

#include "argList.H"
#include "cartesianMeshGenerator.H"
#include <chrono>
#include "threadBudget.H"
#include "runSummary.H"
#include "meshQualitySettings.H"
#include "cutCellMesher.H"
#include "polyMeshGen.H"
#include <limits>
#include <stdexcept>
#include "OStringStream.H"

#include <map>
#include <tuple>

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace
{

//- Optional meshDict block that turns on the skewness-driven refinement loop:
//
//  meshQuality
//  {
//      targetMaxSkewness     3.5;   // refine wherever a face exceeds this
//      maxRefinementPasses   4;     // remeshing passes after the first one
//      minRefinementCellSize 1e-5;  // never refine below this cell size
//                                   // (default maxCellSize/256, and at least
//                                   //  3x the widest open seam in the surface)
//  }
// Settings of the quality loop: see meshQualitySettings.H (on by default)
struct qualitySettings : public meshQualitySettings
{
    word closedWall;
    scalar recoveryTolerance = 0;

    explicit qualitySettings(const dictionary& meshDict) : meshQualitySettings(meshDict)
    {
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
    dictionary& refinements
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

    label nAdded = 0;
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

        const scalar cellSize = 0.5*h;
        scalar radius = 3*h;
        for(const label i : cluster.second)
            radius = Foam::max(radius, mag(sites[i].centre - centre) + 2*h);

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

        if( cellSize < floor )
            continue;

        dictionary sphere;
        sphere.add("type", word("sphere"));
        sphere.add("centre", centre);
        sphere.add("radius", radius);
        sphere.add("cellSize", cellSize);
        refinements.add
        (
            word("qualityPass" + Foam::name(pass) + "_" + Foam::name(nAdded)),
            sphere
        );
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
    label bestPass = -1;
    scalar referenceVolume = 0;
    labelList referencePatchSizes;
    sourceSymmetryPlanes bestSymmetryPlanes;
    scalar bestVolume = 0;
    labelList bestPatchSizes;

    if( settings.active )
    {
        runSummary::set("targetMaxSkewness", settings.targetMaxSkewness);
        runSummary::set("maxAcceptableSkewness", settings.maxAcceptableSkewness);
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

    label wallAttempt = 0;
    HashTable<word> protectedPatches;
    bool retryWithoutLocalLayers = false;
    for(label pass = 0; ; )
    {
        generator.clear();
        runSummary::beginPass(pass);
        generator.reset(new cartesianMeshGenerator(runTime, refinements, !retryWithoutLocalLayers));
        {
            // Offset layers that could not be kept somewhere (a lump of wall as high as the
            // layers is left there): once more, with the layers thinned towards those places.
            const label nRetreat = cutCellMesher::nextLayerRetreat();
            static label retreatRound = 0;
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
                    const word prefix("layerRetreat" + Foam::name(r) + "_");
                    const wordList names(refinements.toc());
                    forAll(names, i)
                        if( names[i].size() > prefix.size() && names[i].substr(0, prefix.size()) == prefix )
                            refinements.remove(names[i]);
                }
                continue;
            }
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
                    refinements.add(word("layerRetreat" + Foam::name(retreatRound) + "_" + Foam::name(nSpheres)), sphere);
                    ++nSpheres;
                }
                ++retreatRound;
                Info<< "Offset layers: the layers could not be kept at " << nRetreat
                    << " places; meshing again with the layers thinned towards them";
                if( nSpheres )
                    Info<< ", and with the cells refined one level at " << nSpheres << " of them, where thinning gains nothing"
                        << " (the layers are as thin as the cells allow at a sharp edge there; boundaryLayers/retreatRefinement"
                        << " no leaves the cells as they are)";
                Info<< " (boundaryLayers/retreatFromFailedColumns 0 keeps the mesh as it is)" << endl;
                continue;
            }
            if( cutCellMesher::layerRetreatLeft() )
                Info<< "Offset layers: the layers could not be kept at " << cutCellMesher::layerRetreatLeft()
                    << " places of this mesh, and no round is left to thin them or refine the cells there (a lump of wall as"
                    << " high as the layers stands at each; boundaryLayers/retreatFromFailedColumns allows up to 12 rounds)" << endl;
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

        // Skewed faces where layer families meet (blade/hub corners): split
        // the adjacent layer columns into prisms along the better diagonal.
        // Before the face-tet repair, which turns column quads into triangle
        // fans that the column builder cannot use.
        generator->splitFoldedColumns(settings.targetMaxSkewness, true);
        const double tSmooth = seconds(t0); t0 = clock::now();

        // Faces failing the face-tet decomposition test (-allGeometry); a few
        // rounds, since splits held back by the guard often pass next time
        for(label round = 0; round < 3; ++round)
            if( generator->repairFaceTets(settings.targetMaxSkewness) == 0 )
                break;
        const double tFaceTet = seconds(t0); t0 = clock::now();

        // What face splitting cannot fix: thin cells bent along a fold.
        // Split those columns into prisms, then split faces again.
        if( generator->splitFoldedColumns(settings.targetMaxSkewness) > 0 )
            generator->repairFaceTets(settings.targetMaxSkewness);
        const double tFold = seconds(t0); t0 = clock::now();

        // Cut cells: the repairs above are built for the snapped mesh and
        // can leave a cut mesh with new checkMesh failures; the cut-cell
        // repair gate has the last word before the pass is measured
        const bool cutRepaired = generator->cutCellFinalRepair();
        generator->constrainSymmetryPlanes();
        const double tCutRepair = seconds(t0); t0 = clock::now();

        const cartesianMeshGenerator::passQuality pq =
            generator->evaluatePass(settings.targetMaxSkewness);
        if( generator->recoveredLocalLayers() && rejectLocalRepair(pq) ) continue;
        const std::vector<cartesianMeshGenerator::skewSite>& sites = pq.sites;
        const scalar skew = pq.maxSkew;
        const double tMeasure = seconds(t0);
        Info<< "Quality pass " << pass << " repair times: smoothing and skew split " << tSmooth
            << " s, face-tet splits " << tFaceTet << " s, fold splits " << tFold
            << " s, measuring " << tMeasure << " s";
        if( cutRepaired || tCutRepair > 1 )
            Info<< ", cut-cell repair " << tCutRepair << " s";
        Info<< endl;

        // A remeshing pass must still cover the whole domain: same volume (to
        // within 1%) and no patch that had faces may lose them all.
        scalar volume = 0;
        labelList patchSizes;
        generator->domainSummary(volume, patchSizes);
        if( pass == 0 && wallAttempt == 0 )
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

        if( !requireWalls() ) complete = false;

        // Ranking, in the order of the acceptance gate: boundary layers kept;
        // regular checkMesh errors (negative cells, inverted pyramids, faces
        // at 90 degrees or more); skewness under checkMesh's limit of 4;
        // face-tet failures (checkMesh -allGeometry); skewness.
        const label errors = pq.errors;
        const label faceTets = pq.faceTets;

        // A pass that lost its boundary layers ranks below any that kept them
        const bool layers = generator->hasBoundaryLayers();

        Info<< "Quality pass " << pass << ": "
            << (layers ? "" : "NO BOUNDARY LAYERS, ")
            << errors << " validity errors, " << faceTets << " face-tet failures, "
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
            break;
        }

        // Skewness tiers: 0 at or below the target, 1 below the acceptance
        // limit (3.8 by default; checkMesh fails at 4), 2 failing. Above the
        // target the lower skewness wins; at or below it, fewer face tets.
        auto tierOf = [&](const scalar s)
        {
            return s >= settings.maxAcceptableSkewness ? 2
                 : s > settings.targetMaxSkewness ? 1 : 0;
        };
        const label tier = tierOf(skew), bestTier = tierOf(bestSkewness);
        const bool better =
            bestPass < 0
         || (layers != bestLayers ? layers
          : errors != bestErrors ? errors < bestErrors
          : tier != bestTier ? tier < bestTier
          : tier > 0 ? skew < bestSkewness
          : faceTets != bestFaceTets ? faceTets < bestFaceTets
          : skew < bestSkewness);
        // A pass that comes out exactly as the best one did (the same
        // counts, the same worst skewness, the same volume and patch faces)
        // is the same mesh: the refinement asked for after that pass
        // changed nothing, and another try would not either. (A sphere with
        // 10 thick offset layers, 1.9 M cells: three identical passes, 50 s
        // each, where one was enough.)
        const bool sameAsBest =
            bestPass >= 0 && !better && layers == bestLayers && errors == bestErrors
         && faceTets == bestFaceTets && mag(skew - bestSkewness) <= 1e-12*max(scalar(1), mag(skew))
         && mag(volume - bestVolume) <= 1e-12*max(scalar(1), mag(volume)) && patchSizes == bestPatchSizes;
        if( better )
        {
            // Write each new best mesh now rather than regenerating it later
            bestVolume = volume;
            bestPatchSizes = patchSizes;
            bestLayers = layers;
            bestErrors = errors;
            bestFaceTets = faceTets;
            bestSkewness = skew;
            bestNonOrtho = pq.maxNonOrtho;
            bestSymmetryPlanes = generator->symmetryPlanes();
            bestPass = pass;
            generator->writeMesh();
            runSummary::keptCurrentPass();
            Info<< "Quality loop: pass " << pass << " is the best so far; written" << endl;
        }
        runSummary::write(casePath);

        // Once the best pass meets the target, stop at the first pass that is
        // not better; otherwise allow one more try.
        nonImproving = better ? 0 : nonImproving + 1;
        if( sameAsBest )
        {
            Info<< "Quality loop: pass " << pass << " gave the same mesh as pass " << bestPass
                << " (the refinement asked for changed nothing); stopping" << endl;
            break;
        }
        // (a best pass between the target and the limit also gets one more try)
        if( pass > 0 && nonImproving > 0 && (tierOf(bestSkewness) == 0 || nonImproving >= 2) )
        {
            Info<< "Quality loop: pass " << pass << " did not improve on pass "
                << bestPass << "; stopping" << endl;
            break;
        }

        if( (sites.empty() && errors == 0 && layers) || pass >= settings.maxRefinementPasses )
            break;

        std::vector<cartesianMeshGenerator::skewSite> refineAt(sites);
        refineAt.insert(refineAt.end(), pq.errorSites.begin(), pq.errorSites.end());

        label nSpheres = addRefinementSpheres(refineAt, settings, *generator, pass, refinements);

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
                if( s.skewness <= 4 )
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
        if( !nSpheres )
        {
            Info<< "Quality loop: remaining faces are at the minimum refinement "
                << "cell size" << endl;
            break;
        }
        ++pass;
        retryWithoutLocalLayers = false;
    }

    if( !settings.active )
    {
        generator->writeMesh();
        runSummary::keptCurrentPass();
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
    const bool skewOnly = bestErrors == 0 && bestSkewness > 4;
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
            Info<< "Validity gate: kept mesh exceeds skewness 4 ("
                << bestSkewness << "). Retrying with fixed boundary faces" << endl;
        else
            Info<< "Validity gate: the kept mesh has " << bestErrors
                << " validity errors; repairing them locally" << endl;

        polyMeshGen pmg(runTime);
        pmg.read();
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
            const unsigned int prec = IOstream::defaultPrecision();
            IOstream::defaultPrecision(std::numeric_limits<scalar>::max_digits10);
            pmg.write();
            IOstream::defaultPrecision(prec);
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

    runSummary::set("status", "meshWritten");
    const scalar cpuSeconds = runTime.elapsedCpuTime();
    const auto wallSeconds = runTime.elapsedClockTime();
    Info<< "ExecutionTime = " << cpuSeconds << " s\n"
        << "ClockTime = " << wallSeconds << " s" << endl;
    runSummary::set("executionTime_s", cpuSeconds);
    runSummary::set("clockTime_s", wallSeconds);
    runSummary::write(casePath);

    Info<< "End\n" << endl;

    return 0;
}

int main(int argc, char *argv[])
{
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
