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
#include "meshOctreeModifier.H"
#include "IOdictionary.H"
#include "boundBox.H"
#include "triSurf.H"
#include "meshOctreeAutomaticRefinement.H"
#include "gapFill.H"
#include "cutCellMesher.H"
#include "helperFunctions.H"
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
            forAll(surface, triI)
            {
                if( surface[triI].region() == regionI )
                    surfRefLevel_[triI].append(pp);
            }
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

                    forAll(surface, triI)
                    {
                        if( surface[triI].region() == patchI )
                        {
                            surfRefLevel_[triI].append(rp);
                        }
                    }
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

    //- gapFill: refine across narrow gaps between two patches so the octree
    //- puts gapFill::coreCells(cellsAcrossGap) cells there (the boundary
    //- layers add the rest). Each triangle is refined by its own local gap.
    {
        const List<gapFill::entry> gaps = gapFill::read(*meshDictPtr_);
        for (const gapFill::entry& e : gaps)
        {
            scalarField g;
            const scalar maxGap = gapFill::resolve(surface, e, maxSize, g);
            if( maxGap <= 0 )
            {
                Warning << "gapFill " << e.name << ": no gap between " << e.from
                    << " and " << e.to << " narrower than " << maxSize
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
            const label gridCells = max(label(2), e.cells - layersFrom - layersTo);

            label nTri = 0, lMin = 255, lMax = 0;
            scalar gMin = GREAT, gMax = 0;
            forAll(g, triI)
            {
                if( g[triI] >= maxGap )
                    continue;

                const label nLevel = cutFamily
                  ? gapFill::gridLevels(g[triI], gridCells, freeShare, maxSize)
                  : gapFill::refinementLevels(e, g[triI], maxSize);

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
            Info << "gapFill " << e.name << ": " << e.from << " <-> " << e.to
                << ", gap " << gMin << " .. " << gMax << " (refined below "
                << maxGap << "), " << nTri << " triangles, octree levels "
                << lMin << " .. " << lMax << " (cell "
                << maxSize / Foam::pow(2, lMax - globalRefLevel_) << " .. "
                << maxSize / Foam::pow(2, lMin - globalRefLevel_)
                << "), ";
            if( !cutFamily )
                Info<< (e.layersInGap
                    ? "octree cells + one layer sheet split to make "
                    : "no boundary layers in the gap, octree cells close to ")
                    << e.cells << " across" << endl;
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
    if( cutCellMesher::enabled(*meshDictPtr_) )
    {
        const dictionary cc = meshDictPtr_->subOrEmptyDict("cutCell");
        const label maxLevels = cc.lookupOrDefault<label>("thinPartLevels", 2);
        const scalar across = cc.lookupOrDefault<scalar>("thinPartCells", 1);
        if( maxLevels > 0 && across > 0 )
        {
            const pointField& pts = surface.points();
            scalarField radius(surface.size(), 0);
            List<direction> level(surface.size(), globalRefLevel_);
            //- which patches are walls: those the surface file says are, and
            //- those that get offset layers. An STL carries no types, every
            //- patch of it reads as "patch", and this step then never ran
            //- (Rotor 37 from an STL, 2 mm cells on blades 0.7 to 1.5 mm
            //- thick: six holes through the blades, with nothing refined).
            scalarField layerThick(surface.patches().size(), 0);
            forAll(layerThick, r)
                layerThick[r] = cutCellMesher::offsetLayerThickness(*meshDictPtr_, surface, surface.patches()[r].name());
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
                if( r >= 0 && r < surface.patches().size()
                 && (surface.patches()[r].geometricType() == "wall" || layerThick[r] > 0) )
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
                    std::unordered_map<unsigned long long, std::vector<label>> grid;
                    std::vector<label> large;
                    forAll(bare, i)
                    {
                        const labelledTri& t = surface[bare[i]];
                        const vector lo = (Foam::min(pts[t[0]], Foam::min(pts[t[1]], pts[t[2]])) - origin)/g;
                        const vector hi = (Foam::max(pts[t[0]], Foam::max(pts[t[1]], pts[t[2]])) - origin)/g;
                        const label i0 = label(std::floor(lo.x())), i1 = label(std::floor(hi.x()));
                        const label j0 = label(std::floor(lo.y())), j1 = label(std::floor(hi.y()));
                        const label k0 = label(std::floor(lo.z())), k1 = label(std::floor(hi.z()));
                        if( i1 - i0 > 8 || j1 - j0 > 8 || k1 - k0 > 8 ) { large.push_back(bare[i]); continue; }
                        for( label a = i0; a <= i1; ++a )
                            for( label b = j0; b <= j1; ++b )
                                for( label c = k0; c <= k1; ++c )
                                    grid[key(a, b, c)].push_back(bare[i]);
                    }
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
                                    for( const label tb : it->second )
                                        if( mag(help::nearestPointOnTheTriangle(tb, surface, c) - c) <= reach ) { near = true; break; }
                                }
                        for( size_t i = 0; i < large.size() && !near; ++i )
                            near = mag(help::nearestPointOnTheTriangle(large[i], surface, c) - c) <= reach;
                        if( near ) radius[triI] = reach;
                    }
                }
            }
            scalarField thick = gapFill::triangleThickness(surface, radius);
            {
                forAll(surface, triI)
                    if( radius[triI] > 0 && thick[triI] < GREAT )
                        thick[triI] += 2*layerThick[surface[triI].region()];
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
                if( thick[triI] >= radius[triI] ) continue;
                label nLevel = 1;
                while( nLevel < maxLevels && thick[triI]*Foam::pow(2, nLevel) < radius[triI] ) ++nLevel;
                surfRefLevel_[triI].append
                (
                    std::pair<direction, scalar>(direction(level[triI] + nLevel), thick[triI])
                );
                ++nTri; areaThin += a;
                lMax = Foam::max(lMax, nLevel);
                tMin = Foam::min(tMin, thick[triI]);
            }
            if( nTri )
                Info<< "Cut cells: thin parts: " << nTri << " wall triangles (" << 100*areaThin/Foam::max(areaWall, VSMALL)
                    << " % of the wall area) lie on a part or gap thinner than " << across
                    << " cells (a wall with offset layers: thinner than " << 1.5*across
                    << " cells with its layers, " << 2*across << " where its layers end; thinnest " << tMin << "); refined there by up to " << lMax
                    << " levels (cutCell/thinPartLevels " << maxLevels << ", 0 switches this off)" << endl;
        }
    }

}

void meshOctreeCreator::refineInsideAndUnknownBoxes()
{
    const direction cType = meshOctreeCube::INSIDE + meshOctreeCube::UNKNOWN;

    refineBoxes(globalRefLevel_, cType);
}

void meshOctreeCreator::createOctreeBoxes()
{
    //- set root cube size in order to achieve desired maxCellSize
    Info << "Setting root cube size and refinement parameters" << endl;
    setRootCubeSizeAndRefParameters();

    //- refine to required boundary resolution
    Info << "Refining boundary" << endl;
    refineBoundary();

    //- refine parts intersected by surface meshes acting as refinement sources
    refineBoxesIntersectingSurfaces();

    //- refine parts intersected by edge meshes acting as refinement sources
    refineBoxesIntersectingEdgeMeshes();

    //- perform automatic octree refinement
    if( !Pstream::parRun() )
    {
        Info << "Performing automatic refinement" << endl;
        meshOctreeAutomaticRefinement autoRef(octree_, *meshDictPtr_, false);

        if( hexRefinement_ )
            autoRef.activateHexRefinement();

        autoRef.automaticRefinement();
    }

    //- set up inside-outside information
    createInsideOutsideInformation();

    //- refine INSIDE and UNKNOWN boxes to to the given cell size
    refineInsideAndUnknownBoxes();

    //- refine boxes inside the geometry objects
    refineBoxesContainedInObjects();

    //- make sure that INSIDE and UNKNOWN neighbours of DATA boxes
    //- have the same or higher refinement level
    refineBoxesNearDataBoxes(1);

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
