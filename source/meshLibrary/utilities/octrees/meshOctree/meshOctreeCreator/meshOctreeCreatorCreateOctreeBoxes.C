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

Description

\*---------------------------------------------------------------------------*/

#include "meshOctreeCreator.H"
#include "scopeTimer.H"
#include "meshOctreeModifier.H"
#include "IOdictionary.H"
#include "boundBox.H"
#include "triSurf.H"
#include "meshOctreeAutomaticRefinement.H"
#include "gapFill.H"
#include "narrowGaps.H"
#include "patchKinds.H"
#include "runSummary.H"
#include "threadBudget.H"
#include "cutCellMesher.H"
#include "helperFunctions.H"
#include <limits>
#include <unordered_map>
#include <vector>

# ifdef USE_OMP
#include <omp.h>
# endif

//#define DEBUGOctree

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
// Private member functions

void meshOctreeCreator::setRootCubeSizeAndRefParameters()
{
    meshOctreeModifier octreeModifier(octree_);
    if( octreeModifier.isRootInitialisedAccess() )
        return;
    if( !meshDictPtr_ )
    {
        WarningIn("void meshOctreeCreator::setRootCubeSizeAndRefParameters()")
            << "meshDict is not available" << endl;
        return;
    }

    const scalar maxSize
    (
        scalingFactor_ *
        readScalar(meshDictPtr_->lookup("maxCellSize"))
    );

    octreeModifier.searchRangeAccess() = 0.25 * maxSize;

    const triSurf& surface = octree_.surface();
    boundBox& rootBox = octreeModifier.rootBoxAccess();
    point c = (rootBox.max() + rootBox.min()) / 2.0;

    // The octree is centred on the geometry, so a box-shaped domain whose
    // half lengths are whole numbers of cells has grid planes lying exactly
    // in its boundary planes. For the cut-cell mesher that is the worst
    // place: every grid point there is pushed off the boundary, leaving a
    // layer of cells a fifth of the normal thickness and tilted boundary
    // faces along the domain's edges. rootBoxShift (a fraction of
    // maxCellSize) moves the grid; a third puts such planes a third or two
    // thirds into a cell at every refinement level. Default: a third where
    // the walls are cut (cut cells, offset layers), none for the snapped
    // mesher, whose grid points are moved onto the boundary anyway.
    {
        bool cutsWalls = false;
        if( meshDictPtr_->found("cutCell") && meshDictPtr_->isDict("cutCell") )
            cutsWalls =
                meshDictPtr_->subDict("cutCell").lookupOrDefault<bool>("enabled", false);
        if
        (
            !cutsWalls
         && meshDictPtr_->found("boundaryLayers")
         && meshDictPtr_->isDict("boundaryLayers")
        )
            cutsWalls =
                meshDictPtr_->subDict("boundaryLayers").lookupOrDefault<word>
                (
                    "boundaryLayerArchitecture",
                    "legacyEnhanced"
                ) == "offsetLayers";

        const scalar shift
        (
            meshDictPtr_->lookupOrDefault<scalar>
            (
                "rootBoxShift",
                cutsWalls ? 1.0/3.0 : 0.0
            )
        );
        if( mag(shift) > SMALL )
        {
            c += shift * maxSize * point(1, 1, 1);
            Info << "Root box shifted by " << shift
                << " x maxCellSize in every direction" << endl;
        }
    }

    scalar size = rootBox.max().x() - rootBox.min().x();
    if( (rootBox.max().y() - rootBox.min().y()) > size )
        size = rootBox.max().y() - rootBox.min().y();
    if( (rootBox.max().z() - rootBox.min().z()) > size )
        size = rootBox.max().z() - rootBox.min().z();

    size += 0.5 * maxSize;

    globalRefLevel_ = 0;
    bool finished;
    do
    {
        finished = false;

        const scalar lSize = size / Foam::pow(2, label(globalRefLevel_));

        if( lSize < (maxSize * (1.0-SMALL)) )
        {
            const scalar bbSize =
                0.5 * maxSize * Foam::pow(2, label(globalRefLevel_));
            rootBox.max() = c + point(bbSize, bbSize, bbSize);
            rootBox.min() = c - point(bbSize, bbSize, bbSize);
            finished = true;
        }
        else
        {
            ++globalRefLevel_;
        }
    } while( !finished );

    //- exchange data
    if( Pstream::parRun() )
    {
        label l = globalRefLevel_;
        reduce(l, maxOp<label>());
        globalRefLevel_ = l;
    }

    Info << "Root box " << rootBox << endl;
    Info << "Requested cell size corresponds to octree level "
        << label(globalRefLevel_) << endl;

    octreeModifier.isRootInitialisedAccess() = true;

    //surfRefLevel_ = globalRefLevel_;
    forAll(surfRefLevel_, triI)
        surfRefLevel_[triI].append(std::make_pair(globalRefLevel_, 0.0));

    //- set other refinement parameters
    //- set boundary ref level
    if( meshDictPtr_->found("boundaryCellSize") )
    {
        direction boundaryRefLevel_ = globalRefLevel_;
        scalar cs(readScalar(meshDictPtr_->lookup("boundaryCellSize")));
        cs *= (scalingFactor_ + SMALL);

        octreeModifier.searchRangeAccess() = cs;

        label addLevel(0);
        do
        {
            finished = false;

            const scalar lSize = maxSize / Foam::pow(2, addLevel);

            if( lSize <= cs )
            {
                finished = true;
            }
            else
            {
                ++addLevel;
            }
        } while( !finished );

        boundaryRefLevel_ += addLevel;

        //- exchange data
        if( Pstream::parRun() )
        {
            label l = boundaryRefLevel_;
            reduce(l, maxOp<label>());
            boundaryRefLevel_ = l;
        }

        Info << "Requested boundary cell size corresponds to octree level "
            << label(boundaryRefLevel_) << endl;

        scalar thickness(0.0);
        if( meshDictPtr_->found("boundaryCellSizeRefinementThickness") )
        {
            const scalar s =
                readScalar
                (
                    meshDictPtr_->lookup("boundaryCellSizeRefinementThickness")
                );
            thickness = mag(s);
        }

        forAll(surfRefLevel_, triI)
            surfRefLevel_[triI][0] =
                std::make_pair(boundaryRefLevel_, thickness);
    }

    //- the triangles of each patch in order, made on first use: a loop over
    //- all triangles for every patch named was 558 loops over 8.5 million
    //- triangles on a car
    labelListList patchTriangles;
    auto trianglesOfPatch = [&](const label patchI) -> const labelList&
    {
        if( patchTriangles.empty() )
        {
            patchTriangles.setSize(surface.patches().size());
            labelList n(surface.patches().size(), 0);
            forAll(surface, triI)
            {
                const label r = surface[triI].region();
                if( r >= 0 && r < n.size() ) ++n[r];
            }
            forAll(n, r)
                patchTriangles[r].setSize(n[r]);
            n = 0;
            forAll(surface, triI)
            {
                const label r = surface[triI].region();
                if( r >= 0 && r < n.size() ) patchTriangles[r][n[r]++] = triI;
            }
        }
        return patchTriangles[patchI];
    };

    //- set patch-wise ref levels
    if( meshDictPtr_->found("patchCellSize") )
    {
        patchRefinementList refPatches;

        if( meshDictPtr_->isDict("patchCellSize") )
        {
            const dictionary& dict = meshDictPtr_->subDict("patchCellSize");
            const wordList patchNames = dict.toc();

            const wordList allPatches = surface.patchNames();

            refPatches.setSize(allPatches.size());

            label counter(0);

            forAll(patchNames, patchI)
            {
                if( !dict.isDict(patchNames[patchI]) )
                    continue;

                const dictionary& patchDict = dict.subDict(patchNames[patchI]);
                const scalar cs = readScalar(patchDict.lookup("cellSize"));

                labelList matchedIDs = surface.findPatches(patchNames[patchI]);
                forAll(matchedIDs, matchI)
                {
                    refPatches[counter] =
                        patchRefinement(allPatches[matchedIDs[matchI]], cs);
                    ++counter;
                }
            }

            refPatches.setSize(counter);
        }
        else
        {
            patchRefinementList prl(meshDictPtr_->lookup("patchCellSize"));
            refPatches.transfer(prl);
        }

        forAll(refPatches, patchI)
        {
            const label regionI = refPatches[patchI].patchInSurface(surface);

            if( regionI < 0 )
                continue;

            scalar cs = refPatches[patchI].cellSize();
            cs *= (scalingFactor_ + SMALL);

            label addLevel(0);
            do
            {
                finished = false;

                const scalar lSize = maxSize / Foam::pow(2, addLevel);

                if( lSize <= cs )
                {
                    finished = true;
                }
                else
                {
                    ++addLevel;
                }
            } while( !finished );

            if( Pstream::parRun() )
                reduce(addLevel, maxOp<label>());

            const direction level = globalRefLevel_ + addLevel;

            std::pair<direction, scalar> pp(level, 0.0);
            for( const label triI : trianglesOfPatch(regionI) )
                surfRefLevel_[triI].append(pp);
        }
    }

    if( meshDictPtr_->found("subsetCellSize") )
    {
        patchRefinementList refPatches;

        if( meshDictPtr_->isDict("subsetCellSize") )
        {
            const dictionary& dict = meshDictPtr_->subDict("subsetCellSize");
            const wordList patchNames = dict.toc();

            refPatches.setSize(patchNames.size());
            label counter(0);

            forAll(patchNames, patchI)
            {
                if( !dict.isDict(patchNames[patchI]) )
                    continue;

                const dictionary& patchDict = dict.subDict(patchNames[patchI]);
                const scalar cs = readScalar(patchDict.lookup("cellSize"));

                refPatches[counter] = patchRefinement(patchNames[patchI], cs);
                ++counter;
            }

            refPatches.setSize(counter);
        }
        else
        {
            patchRefinementList srl(meshDictPtr_->lookup("subsetCellSize"));
            refPatches.transfer(srl);
        }

        forAll(refPatches, patchI)
        {
            const word subsetName = refPatches[patchI].patchName();

            const label subsetID = surface.facetSubsetIndex(subsetName);
            if( subsetID < 0 )
            {
                Warning << "Surface subset " << subsetName
                    << " does not exist" << endl;
                continue;
            }

            scalar cs = refPatches[patchI].cellSize();
            cs *= (scalingFactor_+ SMALL);

            label addLevel(0);
            do
            {
                finished = false;

                const scalar lSize = maxSize / Foam::pow(2, addLevel);

                if( lSize <= cs )
                {
                    finished = true;
                }
                else
                {
                    ++addLevel;
                }
            } while( !finished );

            if( Pstream::parRun() )
                reduce(addLevel, maxOp<label>());

            labelLongList subsetFaces;
            surface.facetsInSubset(subsetID, subsetFaces);
            const direction level = globalRefLevel_ + addLevel;

            const std::pair<direction, scalar> pp(level, 0.0);
            forAll(subsetFaces, tI)
                surfRefLevel_[subsetFaces[tI]].append(pp);
        }
    }

    if( meshDictPtr_->found("localRefinement") )
    {
        if( meshDictPtr_->isDict("localRefinement") )
        {
            const dictionary& dict = meshDictPtr_->subDict("localRefinement");
            const wordList entries = dict.toc();

            //- map patch name to its index
            std::map<word, label> patchToIndex;
            forAll(surface.patches(), patchI)
                patchToIndex[surface.patches()[patchI].name()] = patchI;

            //- map a facet subset name to its index
            std::map<word, label> setToIndex;
            DynList<label> setIDs;
            surface.facetSubsetIndices(setIDs);
            forAll(setIDs, i)
                setToIndex[surface.facetSubsetName(setIDs[i])] = setIDs[i];

            //- set refinement for these entries
            forAll(entries, dictI)
            {
                if( !dict.isDict(entries[dictI]) )
                    continue;

                const word& pName = entries[dictI];
                const dictionary& patchDict = dict.subDict(pName);

                label nLevel(0);

                if( patchDict.found("additionalRefinementLevels") )
                {
                    nLevel =
                        readLabel
                        (
                            patchDict.lookup("additionalRefinementLevels")
                        );
                }
                else if( patchDict.found("cellSize") )
                {
                    const scalar cs =
                        readScalar(patchDict.lookup("cellSize"));

                    do
                    {
                        finished = false;

                        const scalar lSize = maxSize / Foam::pow(2, nLevel);

                        if( lSize <= cs )
                        {
                            finished = true;
                        }
                        else
                        {
                            ++nLevel;
                        }
                    } while( !finished );
                }

                scalar refinementThickness(0.0);
                if( patchDict.found("refinementThickness") )
                {
                    refinementThickness =
                        readScalar(patchDict.lookup("refinementThickness"));
                }

                const direction level = globalRefLevel_ + nLevel;

                const labelList matchedPatches = surface.findPatches(pName);

                std::pair<direction, scalar> rp(level, refinementThickness);

                forAll(matchedPatches, matchI)
                {
                    //- patch-based refinement
                    const label patchI = matchedPatches[matchI];

                    for( const label triI : trianglesOfPatch(patchI) )
                        surfRefLevel_[triI].append(rp);
                }
                if( setToIndex.find(pName) != setToIndex.end() )
                {
                    //- this is a facet subset
                    const label subsetId = setToIndex[pName];

                    labelLongList facetsInSubset;
                    surface.facetsInSubset(subsetId, facetsInSubset);

                    forAll(facetsInSubset, i)
                    {
                        const label triI = facetsInSubset[i];
                        surfRefLevel_[triI].append(rp);
                    }
                }
            }
        }
    }

    //- (for shapeCheck, which counts in these)
    {
        std::vector<scalar>& asked = cutCellMesher::sizesAsked();
        asked.assign(surface.patches().size(), scalar(0));
        forAll(surface, triI)
        {
            const label r = surface[triI].region();
            if( r < 0 || r >= label(asked.size()) ) continue;
            direction level = globalRefLevel_;
            forAll(surfRefLevel_[triI], i) level = Foam::max(level, surfRefLevel_[triI][i].first);
            asked[r] = Foam::max(asked[r], maxSize/Foam::pow(2, label(level) - label(globalRefLevel_)));
        }
    }

    //- Use the local gap on each triangle and account for available sheets.
    {
        const List<gapFill::entry> gaps = gapFill::read(*meshDictPtr_);
        for (const gapFill::entry& e : gaps)
        {
            scalarField g;
            const scalar maxGap = gapFill::resolve(surface, e, maxSize, g);
            if( maxGap <= 0 )
            {
                Warning << "gapFill " << e.name << ": no gap between " << e.from
                    << " and " << e.to << " narrower than "
                    << (e.maxGap > 0 ? e.maxGap : maxSize)
                    << ", nothing to fill" << endl;
                continue;
            }

            // The count asked is cells from wall to wall. The snapped
            // mesher counts the layer cells it keeps on the walls
            // (refinementLevels). With cut cells there are none, so the grid
            // supplies them all. With offset layers the layer cells of each
            // layered wall count, and the grid supplies the rest across the
            // share of the gap the layers leave free (boundaryLayers/
            // maxGapFraction per layered wall); at least two grid cells.
            const bool cutFamily = cutCellMesher::enabled(*meshDictPtr_);
            const label layersFrom = cutFamily ? cutCellMesher::offsetLayerCount(*meshDictPtr_, surface, e.from) : 0;
            const label layersTo = cutFamily ? cutCellMesher::offsetLayerCount(*meshDictPtr_, surface, e.to) : 0;
            const label nLayered = (layersFrom > 0) + (layersTo > 0);
            const scalar share = nLayered ? cutCellMesher::offsetLayerGapShare(*meshDictPtr_) : 0;
            const scalar freeShare = max(scalar(0.2), 1 - nLayered*share);
            const label gridCells = cutFamily
              ? max(label(2), e.cells - layersFrom - layersTo)
              : gapFill::snappedGridCells(*meshDictPtr_, e);

            label rimCells=gridCells, nRim=0;
            const boolList rim = cutFamily ? boolList()
              : gapFill::splitRim(*meshDictPtr_, e, surface, gridCells, rimCells);
            label nTri = 0, lMin = 255, lMax = 0;
            scalar gMin = GREAT, gMax = 0;
            forAll(g, triI)
            {
                if( g[triI] >= maxGap )
                    continue;

                label nLevel = cutFamily
                  ? gapFill::gridLevels(g[triI], gridCells, freeShare, maxSize)
                  : gapFill::refinementLevels(e, g[triI], maxSize, gridCells);

                if( !rim.empty() )
                {
                    const auto& tri=surface[triI];
                    if( rim[tri[0]] || rim[tri[1]] || rim[tri[2]] )
                    {
                        const label levelAtRim=gapFill::refinementLevels
                            (e, g[triI], maxSize, rimCells);
                        if( levelAtRim>nLevel ) { ++nLevel; ++nRim; }
                    }
                }

                // Octree neighbour lookups use 1 << level. Check before
                // converting to direction, which can silently wrap.
                if( label(globalRefLevel_) + nLevel >= std::numeric_limits<int>::digits )
                {
                    FatalErrorInFunction
                        << "gapFill " << e.name << " at source triangle " << triI
                        << " measured a gap of " << g[triI] << " between " << e.from
                        << " and " << e.to << ". Octree level "
                        << label(globalRefLevel_) + nLevel << " exceeds the coordinate range. "
                        << "Check the source clearance and cellsAcrossGap." << exit(FatalError);
                }
                const direction level = globalRefLevel_ + nLevel;
                surfRefLevel_[triI].append
                (
                    std::pair<direction, scalar>(level, g[triI])
                );
                ++nTri;
                lMin = Foam::min(lMin, label(level));
                lMax = Foam::max(lMax, label(level));
                gMin = Foam::min(gMin, g[triI]);
                gMax = Foam::max(gMax, g[triI]);
            }
            if( nRim )
                Info<< "gapFill " << e.name << " added one level on " << nRim
                    << " triangles where layer splitting can stop at a neutral side" << endl;
            Info << "gapFill " << e.name << ": " << e.from << " <-> " << e.to
                << ", gap " << gMin << " .. " << gMax << " (refined below "
                << maxGap << "), " << nTri << " triangles, octree levels "
                << lMin << " .. " << lMax << " (cell "
                << maxSize / Foam::pow(2, lMax - globalRefLevel_) << " .. "
                << maxSize / Foam::pow(2, lMin - globalRefLevel_)
                << "), ";
            if( !cutFamily )
                Info<< "snapped: target " << gridCells << " grid rows before extraction, "
                    << e.cells << " cells across the finished gap" << endl;
            else if( !nLayered )
                Info<< "cut cells: the grid puts " << gridCells << " cells across (at least "
                    << 0.84*gridCells << ", under " << 1.68*gridCells << ": its cells halve)" << endl;
            else
            {
                Info<< "offset layers: ";
                if( layersFrom > 0 ) Info<< layersFrom << " layer cells on " << e.from << " + ";
                if( layersTo > 0 ) Info<< layersTo << " layer cells on " << e.to << " + ";
                Info<< gridCells << " grid cells = " << (layersFrom + layersTo + gridCells) << " across";
                if( layersFrom + layersTo + gridCells != e.cells )
                    Info<< " (" << e.cells << " asked: the layers alone are " << (layersFrom + layersTo)
                        << ", and at least two grid cells go between them)";
                Info<< "; the layers take " << share << " of the gap per layered wall" << endl;
            }
        }
    }

    //- cut cells: parts thinner than the cells. The cut takes one crossing
    //- of the surface per grid edge, so a wall part (or a gap between two
    //- walls) thinner than a cell is not followed. Where two wall sheets
    //- face each other across less than thinPartCells cells, the surface is
    //- refined until that many fit, by at most thinPartLevels levels (an
    //- edge that tapers to nothing is thinner than any cell). A wall with
    //- offset layers is cut at the layers' outer edge: what the cut sees
    //- there is the part with its layers on both sides, and that is what
    //- is compared with the cells. (Refining a wing's trailing edge under
    //- its layers made the cells there far smaller than the layers are
    //- thick: 40 cells absorbed instead of 4 and the wing's area 2.5 % off.)
    // schema-path: cc = /cutCell
    // (A snapped mesh only where the key asks for it: on the blades of a coarse compressor row it took three times the
    // cells, 1.14 million for 0.41, and as many wall faces were off the surface.)
    {
        const dictionary cc = meshDictPtr_->subOrEmptyDict("cutCell");
        const label maxLevels = cc.lookupOrDefault<label>("thinPartLevels", cutCellMesher::enabled(*meshDictPtr_) ? 2 : 0);
        const scalar across = cc.lookupOrDefault<scalar>("thinPartCells", 1);
        if( maxLevels > 0 && across > 0 )
        {
            scopeTimer thinTimer_("octree: thin parts");
            sectionTimer sub_;
            sub_.next("  thin: reach");
            const pointField& pts = surface.points();
            scalarField radius(surface.size(), 0);
            List<direction> level(surface.size(), globalRefLevel_);
            //- which patches are walls: those the surface file says are,
            //- those that renameBoundary says are, and those that get offset
            //- layers. An STL carries no types, every patch of it reads as
            //- "patch", and this step then never ran (Rotor 37 from an STL,
            //- 2 mm cells on blades 0.7 to 1.5 mm thick: six holes through
            //- the blades, with nothing refined).
            const std::vector<char> kind(patchKinds(surface, *meshDictPtr_));
            scalarField layerThick(cutCellMesher::offsetLayerThicknesses(*meshDictPtr_, surface));
            forAll(surface, triI)
            {
                forAll(surfRefLevel_[triI], i)
                    level[triI] = Foam::max(level[triI], surfRefLevel_[triI][i].first);
                const label r = surface[triI].region();
                //- A layered wall is measured against one and a half times
                //- the asked number of cells: near edges, gaps and flat
                //- boundaries its layers are thinner than asked, so the part
                //- with its layers is thinner than the sum used below (the
                //- same blades at 1 cell: one hole left, where a blade 1.6 mm
                //- thick with 0.45 mm of layers a side runs into a periodic
                //- plane through 2 mm cells; at 1.5 cells none, and the faces
                //- of the periodic planes tilted at the blades from 0.14 and
                //- 0.21 % of their area to 0.003 and 0.015 %).
                //- (a wall that lies inside a part since a gap was sealed is none)
                if( r >= 0 && r < surface.patches().size() && !narrowGaps::sealedIn(surface).buried(triI)
                 && (surface.patches()[r].geometricType() == "wall" || kind[r] == 2 || layerThick[r] > 0) )
                    radius[triI] = (layerThick[r] > 0 ? 1.5 : 1.0)*across*maxSize
                        /Foam::pow(2, label(level[triI]) - label(globalRefLevel_));
            }
            //- Where the layers end, a layered wall is measured against
            //- twice the asked number: within that distance of a patch
            //- without layers (a flat boundary, a wall that has none). The
            //- layers' outer edge closes round the end of the wall there,
            //- just past a flat boundary that is cut exactly, and that
            //- takes cells to follow in every direction. (The blades above
            //- in 1 mm cells, 0.72 mm thick where one meets a periodic
            //- plane, 1.62 cells with its layers: the face of the outer
            //- edge in the cell at the plane came down to the wall inside
            //- the blade's section and got no layers, two pockets 0.45 mm
            //- deep and a cell wide beside the plane. With 2 cells there,
            //- none. Twice everywhere cost a propeller 67 % more cells
            //- for nothing that could be measured.)
            {
                DynamicList<label> bare;
                forAll(surface, triI)
                {
                    const label r = surface[triI].region();
                    if( r >= 0 && r < surface.patches().size() && layerThick[r] <= 0 ) bare.append(triI);
                }
                //- (the patches without layers in a hash grid of the size
                //- of the largest reach; a triangle that spans more than 8
                //- of its cells, a side of a box, is looked at every time)
                scalar g = 0;
                forAll(surface, triI)
                    if( radius[triI] > 0 && layerThick[surface[triI].region()] > 0 ) g = Foam::max(g, radius[triI]*2.0/1.5);
                if( bare.size() && g > 0 )
                {
                    point origin = pts[0];
                    forAll(pts, i) origin = Foam::min(origin, pts[i]);
                    auto key = [&](const label a, const label b, const label c) -> unsigned long long
                    {
                        return (static_cast<unsigned long long>(a & 0x1fffff) << 42)
                             | (static_cast<unsigned long long>(b & 0x1fffff) << 21)
                             |  static_cast<unsigned long long>(c & 0x1fffff);
                    };
                    //- (by index in bare, with the bounds of each one's
                    //- points, widened far above rounding: one whose bounds
                    //- lie beyond the reach is not within it, and most are
                    //- passed over without their nearest point; the tires
                    //- of a car on a finely meshed road spent 100 CPU s there)
                    std::unordered_map<unsigned long long, std::vector<label>> grid;
                    std::vector<label> large;
                    scalar tol = 0;
                    forAll(pts, i) tol = Foam::max(tol, cmptMax(cmptMag(pts[i])));
                    tol = 1e-9*tol + VSMALL;
                    std::vector<std::pair<point, point>> bounds(bare.size());
                    forAll(bare, i)
                    {
                        const labelledTri& t = surface[bare[i]];
                        bounds[i].first = Foam::min(pts[t[0]], Foam::min(pts[t[1]], pts[t[2]])) - vector(tol, tol, tol);
                        bounds[i].second = Foam::max(pts[t[0]], Foam::max(pts[t[1]], pts[t[2]])) + vector(tol, tol, tol);
                        const vector lo = (Foam::min(pts[t[0]], Foam::min(pts[t[1]], pts[t[2]])) - origin)/g;
                        const vector hi = (Foam::max(pts[t[0]], Foam::max(pts[t[1]], pts[t[2]])) - origin)/g;
                        const label i0 = label(std::floor(lo.x())), i1 = label(std::floor(hi.x()));
                        const label j0 = label(std::floor(lo.y())), j1 = label(std::floor(hi.y()));
                        const label k0 = label(std::floor(lo.z())), k1 = label(std::floor(hi.z()));
                        if( i1 - i0 > 8 || j1 - j0 > 8 || k1 - k0 > 8 ) { large.push_back(i); continue; }
                        for( label a = i0; a <= i1; ++a )
                            for( label b = j0; b <= j1; ++b )
                                for( label c = k0; c <= k1; ++c )
                                    grid[key(a, b, c)].push_back(i);
                    }
                    auto within = [&](const label i, const point& c, const scalar reach) -> bool
                    {
                        scalar s = 0;
                        for( direction d = 0; d < 3; ++d )
                        {
                            const scalar gap = Foam::max
                            (
                                Foam::max(bounds[i].first[d] - c[d], c[d] - bounds[i].second[d]),
                                scalar(0)
                            );
                            s += gap*gap;
                        }
                        return s <= reach*reach*(1 + 1e-9)
                            && mag(help::nearestPointOnTheTriangle(bare[i], surface, c) - c) <= reach;
                    };
                    # ifdef USE_OMP
                    # pragma omp parallel for schedule(dynamic, 64)
                    # endif
                    forAll(surface, triI)
                    {
                        const label r = surface[triI].region();
                        if( radius[triI] <= 0 || layerThick[r] <= 0 ) continue;
                        const scalar reach = radius[triI]*2.0/1.5;
                        const point c = (pts[surface[triI][0]] + pts[surface[triI][1]] + pts[surface[triI][2]])/3.0;
                        bool near = false;
                        const vector q = (c - origin)/g;
                        for( label a = label(std::floor(q.x())) - 1; a <= label(std::floor(q.x())) + 1 && !near; ++a )
                            for( label b = label(std::floor(q.y())) - 1; b <= label(std::floor(q.y())) + 1 && !near; ++b )
                                for( label cc = label(std::floor(q.z())) - 1; cc <= label(std::floor(q.z())) + 1 && !near; ++cc )
                                {
                                    const auto it = grid.find(key(a, b, cc));
                                    if( it == grid.end() ) continue;
                                    for( const label i : it->second )
                                        if( within(i, c, reach) ) { near = true; break; }
                                }
                        for( size_t i = 0; i < large.size() && !near; ++i )
                            near = within(large[i], c, reach);
                        if( near ) radius[triI] = reach;
                    }
                }
            }
            std::vector<signed char> side;
            sub_.next("  thin: thickness");
            scalarField thick = gapFill::triangleThickness(surface, radius, &side);
            sub_.next("  thin: levels");
            // On a wall known only by the type its patch gets in the mesh, a part and not a gap: with fluid between, it is
            // for the step below (narrow gaps), which makes the cells there as fine as the gap needs. (27 spheres 0.02
            // apart with layers: refined for thin parts first, 14 wall faces were off the surface.)
            const auto byKind = [&](const label triI)
            {
                const label r = surface[triI].region();
                return kind[r] == 2 && surface.patches()[r].geometricType() != "wall";
            };
            bool look = false;
            forAll(surface, triI) if( side[triI] && thick[triI] < radius[triI] && byKind(triI) ) { look = true; break; }
            if( look )
            {
                narrowGaps::sides toFluid;
                narrowGaps::fluidSides(surface, toFluid);
                forAll(surface, triI)
                    if( side[triI] && side[triI] == toFluid.fluid[triI] && byKind(triI) ) thick[triI] = GREAT;
            }
            // On a taper the cut sees the part plus the two capped stacks.
            // Only change the existing thin-part test on the triangles
            // touching the edge. Keep its level and distance bounds.
            // schema-path: bl = /boundaryLayers
            const dictionary bl = meshDictPtr_->subOrEmptyDict("boundaryLayers");
            const scalar fraction = cutCellMesher::offsetLayers(*meshDictPtr_)
                ? cutCellMesher::partFraction(bl) : 0;
            boolList taper;
            if( fraction > 0 && !cutCellMesher::layerRetreatSpots().empty()
             && bl.lookupOrDefault<bool>("knifeEdgeFans", true)
             && !bl.lookupOrDefault<bool>("knifeEdgeFansOblique", false) )
            {
                taper.setSize(surface.size(), false);
                const scalar angle = bl.lookupOrDefault<scalar>("knifeEdgeAngle", 70);
                const scalar opposed = Foam::min(scalar(-0.5), Foam::cos(angle*constant::mathematical::pi/180));
                const auto& ef = surface.edgeFacets();
                const auto& pf = surface.pointFacets();
                const auto& normals = surface.facetNormals();
                const auto& edges = surface.edges();
                std::vector<cutCellMesher::taperSegment> candidates;
                forAll(edges, e)
                {
                    if( ef.sizeOfRow(e) != 2 ) continue;
                    const label a = ef(e, 0), b = ef(e, 1);
                    if( (normals[a] & normals[b]) > opposed ) continue;
                    const scalar ta = layerThick[surface[a].region()], tb = layerThick[surface[b].region()];
                    if( ta <= 0 || tb <= 0 ) continue;
                    const scalar h = maxSize/Foam::pow(2, label(Foam::max(level[a], level[b])) - label(globalRefLevel_));
                    if( Foam::max(ta, tb) <= h ) continue;
                    // Only the cut knows which way the normals face.
                    // Test opposition here and convexity after orientation.
                    candidates.push_back({edges[e][0], edges[e][1], h, Foam::max(ta, tb)});
                }
                cutCellMesher::failedLayerEdges(surface, candidates, bl.lookupOrDefault<scalar>("knifeEdgeSlope", 0.5));
                for( const auto& e : candidates )
                {
                    if( !e.recover ) continue;
                    if( !e.trimA ) forAllRow(pf, e.a, i) taper[pf(e.a, i)] = true;
                    if( !e.trimB ) forAllRow(pf, e.b, i) taper[pf(e.b, i)] = true;
                }
            }
            // Listed besides: the parts that are thinner than their cells once the layers are gone. With its whole
            // layers added the duct of the JBC hull, 0.2 to 0.6 mm thick at its edge in cells of 1 mm, was hardly thin,
            // and once they were gone the cells were too large for what was left of it. They are refined where a mesh
            // left out wall (thinWithoutLayers::finerFor), not here wherever the layers got thinner: these grow back
            // beside such a place, and on cells half the size they are far too thick. (A strut of 1.4 mm in cells of
            // 1 mm through a duct: 76 damaged wall faces where there had been none after the same round.)
            auto& bareThin = cutCellMesher::lastThinWithoutLayers();
            bareThin = cutCellMesher::thinWithoutLayers();
            bareThin.across = across;
            bareThin.levels = maxLevels;
            bareThin.partOf.assign(surface.size(), -1);
            // the levels finer that a part gets here, none if it is not thin
            const auto finerBy = [&](const label triI) -> label
            {
                if( thick[triI] >= radius[triI] ) return 0;
                label nLevel = 1;
                while( nLevel < maxLevels && thick[triI]*Foam::pow(2, nLevel) < radius[triI] ) ++nLevel;
                return nLevel;
            };
            forAll(surface, triI)
            {
                if( radius[triI] <= 0 || thick[triI] >= GREAT ) continue;
                const labelledTri& t = surface[triI];
                const scalar T = layerThick[t.region()], both = 2*T, bare = thick[triI];
                thick[triI] += taper.size() && taper[triI] ? Foam::min(both, fraction*bare) : both;
                const scalar cell = maxSize/Foam::pow(2, label(level[triI]) - label(globalRefLevel_));
                if( T <= 0 || bare >= across*cell/Foam::pow(2, finerBy(triI)) ) continue;
                bareThin.partOf[triI] = label(bareThin.parts.size());
                bareThin.parts.push_back({triI, pts[t[0]], pts[t[1]], pts[t[2]], bare, cell, T});
            }
            {
                // the strips: those that share a point hang together
                labelList stripOf(pts.size(), -1);
                std::vector<label> up(bareThin.parts.size());
                for( size_t i = 0; i < up.size(); ++i ) up[i] = label(i);
                auto top = [&](label i) { while( up[i] != i ) i = up[i] = up[up[i]]; return i; };
                for( size_t i = 0; i < up.size(); ++i )
                    for( label k = 0; k < 3; ++k )
                    {
                        label& s = stripOf[surface[bareThin.parts[i].tri][k]];
                        if( s < 0 ) { s = label(i); continue; }
                        const label a = top(s), b = top(label(i));
                        if( a != b ) up[Foam::max(a, b)] = Foam::min(a, b);
                    }
                for( size_t i = 0; i < up.size(); ++i )
                    bareThin.parts[i].strip = top(label(i)) == label(i) ? bareThin.nStrips++ : bareThin.parts[top(label(i))].strip;
            }
            label nTri = 0, lMax = 0;
            scalar tMin = GREAT, areaThin = 0, areaWall = 0;
            forAll(surface, triI)
            {
                if( radius[triI] <= 0 ) continue;
                const scalar a = 0.5*mag
                (
                    (pts[surface[triI][1]] - pts[surface[triI][0]])
                  ^ (pts[surface[triI][2]] - pts[surface[triI][0]])
                );
                areaWall += a;
                const label nLevel = finerBy(triI);
                if( !nLevel ) continue;
                surfRefLevel_[triI].append
                (
                    std::pair<direction, scalar>(direction(level[triI] + nLevel), thick[triI])
                );
                ++nTri; areaThin += a;
                lMax = Foam::max(lMax, nLevel);
                tMin = Foam::min(tMin, thick[triI]);
            }
            if( nTri )
                Info<< (cutCellMesher::enabled(*meshDictPtr_) ? "Cut cells" : "Snapped mesh") << ": thin parts: " << nTri << " wall triangles (" << 100*areaThin/Foam::max(areaWall, VSMALL)
                    << " % of the wall area) lie on a part or gap thinner than " << across
                    << " cells (a wall with offset layers: thinner than " << 1.5*across
                    << " cells with its layers, " << 2*across << " where its layers end; thinnest " << tMin << "); refined there by up to " << lMax
                    << " levels (cutCell/thinPartLevels " << maxLevels << ", 0 switches this off)" << endl;
        }
    }

    //- gaps between walls, told from the parts by the side the fluid is on (narrowGaps.H). The cells there
    //- are made finer until enough of them fit, and layers that would not are left out.
    cutCellMesher::bareInGaps() = cutCellMesher::gapWalls();
    if( !Pstream::parRun() )
    {
        const narrowGaps::settings gaps = narrowGaps::read(*meshDictPtr_, cutCellMesher::smallestRefinedCell());
        if( gaps.seal || (gaps.below > 0 && gaps.levels > 0) )
        {
            scopeTimer timer_("octree: narrow gaps");
            const scalarField layerThick(cutCellMesher::offsetLayerThicknesses(*meshDictPtr_, surface));
            //- (a pair with a gapFill of its own gets the cells asked for there)
            boolList taken(surface.patches().size(), false);
            for( const gapFill::entry& e : gapFill::read(*meshDictPtr_) )
                for( const word& name : {e.from, e.to} )
                {
                    const labelList ids = surface.findPatches(name);
                    forAll(ids, i) taken[ids[i]] = true;
                }
            //- (a wall: by the type in the surface file, by its layers, or by the type the patch gets in the mesh. An STL
            //- has no types)
            boolList isWall(surface.patches().size(), false);
            {
                // schema-path: rename = /renameBoundary
                const dictionary rename = meshDictPtr_->subOrEmptyDict("renameBoundary");
                // schema-path: names = /renameBoundary/newPatchNames
                const dictionary names = newPatchNamesAsked(*meshDictPtr_);
                forAll(isWall, r)
                {
                    const word& name = surface.patches()[r].name();
                    word type = rename.lookupOrDefault<word>("defaultType", surface.patches()[r].geometricType());
                    if( names.isDict(name) ) type = names.subDict(name).lookupOrDefault<word>("type", type);
                    isWall[r] = !taken[r] && (type == "wall" || layerThick[r] > 0);
                }
            }
            const narrowGaps::sealing& sealed = narrowGaps::sealedIn(surface);
            scalarField wall(surface.size(), 0), layers(surface.size(), 0), rows(surface.size(), 0);
            const scalarList nLayers(cutCellMesher::offsetLayerRows(*meshDictPtr_, surface));
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static)
            # endif
            forAll(surface, triI)
            {
                const label r = surface[triI].region();
                if( r < 0 || r >= surface.patches().size() || !isWall[r] || sealed.buried(triI) ) continue;
                direction level = globalRefLevel_;
                forAll(surfRefLevel_[triI], i) level = Foam::max(level, surfRefLevel_[triI][i].first);
                wall[triI] = maxSize/Foam::pow(2, label(level) - label(globalRefLevel_));
                layers[triI] = layerThick[r];
                rows[triI] = nLayers[r];
            }
            boolList staysOpen(surface.patches().size(), false);
            forAll(gaps.open, i)
            {
                const labelList ids = surface.findPatches(gaps.open[i]);
                forAll(ids, k) staysOpen[ids[k]] = true;
            }
            const narrowGaps::plan& found = narrowGaps::make(surface, gaps, wall, layers, rows, staysOpen);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static)
            # endif
            forAll(surface, triI)
            {
                if( !found.finer[triI] ) continue;
                direction level = globalRefLevel_;
                forAll(surfRefLevel_[triI], i) level = Foam::max(level, surfRefLevel_[triI][i].first);
                // (no distance: that has the cells next to those of the wall divided as well, at each level. Every cell in a
                // gap two of them wide lies at one of its walls)
                surfRefLevel_[triI].append(std::pair<direction, scalar>(direction(level + found.finer[triI]), 0));
            }
            cutCellMesher::bareInGaps() = cutCellMesher::gapWalls{found.bare, found.stamp};
            if( found.nGap )
            {
                const auto neat = [](const scalar x)
                {
                    char text[32];
                    snprintf(text, sizeof(text), "%.4g", double(x));
                    return word(text, false);
                };
                Info<< "Narrow gaps: " << found.nGap << " wall triangles face another wall across fewer than " << gaps.below
                    << (gaps.below == 1 ? " cell" : " cells") << " of fluid (narrowest " << neat(found.narrowest) << " m). ";
                if( found.nFiner )
                    Info<< "The cells are finer at " << found.nFiner << " of them, by up to " << found.mostLevels
                        << " levels, about " << label(Foam::min(found.cells, scalar(2e9))) << " cells more, so that "
                        << gaps.cells << " fit (narrowGaps/narrowerThan 0 switches this off)";
                else Info<< "None gets finer cells";
                if( found.bare.size() && cutCellMesher::enabled(*meshDictPtr_) )
                    Info<< "; no layers on " << label(found.bare.size()) << " of them, "
                        << neat(100*found.areaBare/max(found.areaLayers, VSMALL)) << " % of the area of the walls with layers,"
                        << " where the gap leaves under a quarter of the thickness asked for";
                Info<< endl;
                if( found.nHeld )
                    Info<< "Narrow gaps: at " << found.nHeld << " more the cells stay as they are, to add no more than "
                        << gaps.share << " of the cells along the walls (narrowGaps/maxAddedCells)" << endl;
                if( found.nTooNarrow )
                    Info<< "Narrow gaps: " << found.nTooNarrow << " triangles (" << neat(found.areaTooNarrow)
                        << " m2) face a gap too narrow for the smallest cells made, " << neat(gaps.smallest) << " m" << endl;
                if( found.nToSeal && !gaps.seal )
                    Info<< "Narrow gaps: WARNING: " << found.nToSeal << " triangles face a gap narrower than the cells there,"
                        << " and narrowGaps/seal is off. Expect wall missing from the mesh there, or pockets" << endl;
            }
            runSummary::set("narrowGapTriangles", double(found.nGap));
            runSummary::set("narrowGapsRefined", double(found.nFiner));
            runSummary::set("narrowGapsTooNarrow", double(found.nTooNarrow));
        }
    }

}

void meshOctreeCreator::refineInsideAndUnknownBoxes()
{
    const direction cType = meshOctreeCube::INSIDE + meshOctreeCube::UNKNOWN;

    refineBoxes(globalRefLevel_, cType);
}

void meshOctreeCreator::setSizes()
{
    if( sizesSet_ ) return;
    sizesSet_ = true;
    //- set root cube size in order to achieve desired maxCellSize
    Info << "Setting root cube size and refinement parameters" << endl;
    { scopeTimer timer_("octree: sizes and levels"); setRootCubeSizeAndRefParameters(); }
}

void meshOctreeCreator::refineFurther(const label globalLevel)
{
    globalRefLevel_ = direction(globalLevel);
    further_ = true;
    { scopeTimer timer_("octree: refining in objects"); refineBoxesContainedInObjects(); }
    { scopeTimer timer_("octree: refining next to the boundary"); refineBoxesNearDataBoxes(1); }
}

void meshOctreeCreator::createOctreeBoxes()
{
    setSizes();

    //- refine to required boundary resolution
    Info << "Refining boundary" << endl;
    { scopeTimer timer_("octree: refining the boundary"); refineBoundary(); }

    //- refine parts intersected by surface meshes acting as refinement sources
    { scopeTimer timer_("octree: refining along surfaces"); refineBoxesIntersectingSurfaces(); }

    //- refine parts intersected by edge meshes acting as refinement sources
    refineBoxesIntersectingEdgeMeshes();

    //- perform automatic octree refinement
    if( !Pstream::parRun() )
    {
        Info << "Performing automatic refinement" << endl;
        meshOctreeAutomaticRefinement autoRef(octree_, *meshDictPtr_, false);

        if( hexRefinement_ )
            autoRef.activateHexRefinement();

        { scopeTimer timer_("octree: automatic refinement"); autoRef.automaticRefinement(); }
    }

    //- set up inside-outside information
    { scopeTimer timer_("octree: inside and outside"); createInsideOutsideInformation(); }

    //- refine INSIDE and UNKNOWN boxes to to the given cell size
    { scopeTimer timer_("octree: refining the inside"); refineInsideAndUnknownBoxes(); }

    //- refine boxes inside the geometry objects
    { scopeTimer timer_("octree: refining in objects"); refineBoxesContainedInObjects(); }

    //- make sure that INSIDE and UNKNOWN neighbours of DATA boxes
    //- have the same or higher refinement level
    { scopeTimer timer_("octree: refining next to the boundary"); refineBoxesNearDataBoxes(1); }

    //- distribute octree such that each processor has the same number
    //- of leaf boxes which will be used as mesh cells
    if( Pstream::parRun() )
    {
        loadDistribution(true);
    }
}

void meshOctreeCreator::createOctreeWithRefinedBoundary
(
    const direction maxLevel,
    const label nTrianglesInLeaf
)
{
    const triSurf& surface = octree_.surface();
    surface.facetEdges();
    surface.edgeFacets();
    const boundBox& rootBox = octree_.rootBox();
    meshOctreeModifier octreeModifier(octree_);
    List<meshOctreeSlot>& slots = octreeModifier.dataSlotsAccess();

    while( true )
    {
        const LongList<meshOctreeCube*>& leaves =
            octreeModifier.leavesAccess();

        label nMarked(0);

        //- (see meshOctreeModifier::refineSelectedBoxes)
        if( slots.size() > 1 )
            meshOctreeSlot::reserveForRefinement
            (
                slots,
                leaves,
                [&](const label leafI)
                { return leaves[leafI]->level() < maxLevel; }
            );

        # ifdef USE_OMP
        # pragma omp parallel reduction(+ : nMarked)
        # endif
        {
            # ifdef USE_OMP
            meshOctreeSlot* slotPtr = &slots[omp_get_thread_num()];
            # else
            meshOctreeSlot* slotPtr = &slots[0];
            # endif

            # ifdef USE_OMP
            # pragma omp for schedule(dynamic, 20)
            # endif
            forAll(leaves, leafI)
            {
                meshOctreeCube& oc = *leaves[leafI];

                DynList<label> ct;
                octree_.containedTriangles(leafI, ct);

                if( (oc.level() < maxLevel) && (ct.size() > nTrianglesInLeaf) )
                {
                    oc.refineCube(surface, rootBox, slotPtr);
                    ++nMarked;
                }
            }
        }

        if( nMarked == 0 )
            break;

        octreeModifier.createListOfLeaves();

    }
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
