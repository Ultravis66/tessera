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
Namespace
    Foam::runSummary

Description
    Collects the facts of a mesher run (step times, quality passes, layer
    coverage, the kept pass) and writes them as run_summary.json in the case
    folder, for tools (GUI, AI assistants, scripts) that should not have to
    parse the log. Written after every pass, so a crash or a run in progress
    still leaves a summary.

    The mesh-quality-loop passes are numbered from 0; facts reported by the
    mesher's stages (steps, coverage, cells) go to the current pass.

SourceFiles
    runSummary.C

\*---------------------------------------------------------------------------*/

#ifndef runSummary_H
#define runSummary_H

#include "label.H"
#include "scalar.H"
#include "point.H"

#include <string>

namespace Foam
{
namespace runSummary
{

//- Start pass 'pass' (0 for a run without the quality loop)
void beginPass(const label pass);

//- A workflow step of the current pass finished after 'seconds'
void step(const std::string& name, const double seconds);

//- Boundary-layer coverage of a patch in the current pass
void coverage(const std::string& patch, const label withLayers, const label total);

//- Cell count of the current pass's mesh
void cells(const label nCells);

//- Quality-loop result of the current pass
struct passResult
{
    bool layers = true;
    label validityErrors = 0;
    label faceTets = 0;
    label topologyInitial = 0, topologyTested = 0, dividedFaces = 0, cellJoins = 0, connectedGroups = 0, collapsedEdges = 0;
    double tTopology = 0; // included in tMeasure
    label separatedEdges = 0, neighbourStarts = 0, columnRepairs = 0, columnCells = 0;
    label pairedJoins = 0, retiledFaces = 0, optimizedFaces = 0;
    label collapsedColumns = 0, restoredColumns = 0, restoredLayers = 0, restoredFaces = 0;
    label irregularStarts = 0, irregularFits = 0, adjustedWallPoints = 0;
    label irregularPanels = 0, irregularRegions = 0, irregularWalls = 0;
    label irregularJoins = 0, balancedPanels = 0, thickenedFaces = 0;
    label slideFits = 0, panelFlips = 0, cavityGroups = 0;
    label cavityTrials = 0, weldedEdges = 0, flatTriangles = 0, planePoints = 0;
    label straightPoints = 0, straightRepairs = 0;
    label adaptiveColumns = 0, refills = 0, refillCells = 0, refillFaces = 0, refillTrials = 0;
    label clearanceSites = 0, clearanceTargets = 0, wallTargetsMissed = 0;
    label coupledFits = 0, coupledPoints = 0, wallSplits = 0;
    label jointTrials = 0, jointRepairs = 0, jointWalls = 0;
    label regionalTrials = 0, regionalRepairs = 0, regionalBands = 0, regionalFaces = 0;
    label surfaceSites = 0, surfaceTrials = 0, surfaceRepairs = 0;
    label rowTrials = 0, regrownRows = 0, rowPoints = 0;
    label hybridTrials = 0, hybridRepairs = 0, hybridPyramids = 0, hybridTets = 0, hybridFaces = 0;
    label sourceSites = 0, sourceNoCut = 0;
    label sourceLayouts = 0, sourceShape = 0;
    label sourceDistance = 0, sourceClearance = 0;
    label sourceFits = 0, sourceCreases = 0;
    label sourceHubs = 0, foldedCandidates = 0;
    label foldedCaps = 0, sharedStrips = 0;
    label sharedCandidates = 0, sharedTrials = 0;
    label sharedFanTrials = 0, sharedFanRepairs = 0;
    label sharedRepairedFaces = 0, sharedWorkers = 0;
    label sharedRejectSurface = 0, sharedRejectCells = 0;
    label sharedStaggeredCandidates = 0, sharedStaggered = 0;
    label chainCandidates = 0, chainTrials = 0, chainRepairs = 0;
    label chainRepairedFaces = 0, chainStaggered = 0;
    label chainRejectSurface = 0, chainRejectCells = 0, chainWorkers = 0;
    label frontCandidates = 0, frontTrials = 0, frontRepairs = 0;
    label frontRepairedFaces = 0, frontMaxColumns = 0, frontColumns = 0;
    label frontDoubleTrials = 0, frontDoubleRepairs = 0, frontSurfaceFits = 0;
    label frontWorkers = 0, frontRejectSurface = 0, frontRejectCells = 0;
    label volumeRejectedSurface = 0, volumeRejectedShellError = 0;
    label volumeRejectedVolumeError = 0, volumeRejectedInvalid = 0;
    label volumeRejectedFaceTet = 0, volumeRejectedWeight = 0;
    label volumeRejectedAngle = 0, volumeRejectedSkew = 0;
    label volumeRejectedDepth = 0;
    label volumeSites = 0, volumeTrials = 0, volumeRepairs = 0;
    label volumeCells = 0, volumeFaces = 0, volumeCrossings = 0;
    label unequalBands = 0, coreSites = 0, coreTrials = 0;
    label coreRepairs = 0, coreCells = 0, coreFaces = 0;
    label jointInterfaces = 0, jointPoints = 0, jointMovedRepairs = 0;
    label jointMovedWalls = 0, deepWallOffsets = 0;
    label multiTrials = 0, multiRefills = 0, multiParents = 0, multiCells = 0, multiFaces = 0;
    label junctionSites = 0;
    double maxSpacingRatio = 0, irregularSeconds = 0;
    double restoreSeconds = 0;
    double neighbourSeconds = 0;
    label stackStarts = 0, stackTrials = 0, stacks = 0, stackCells = 0, sectors = 0, panelStacks = 0, stackFaces = 0;
    double stackSeconds = 0;
    label lowWeightFaces = 0;   // internal faces with an interpolation weight under 0.05
    scalar minWeight = 0.5;
    label aboveTarget = 0;
    scalar maxSkew = 0;
    point worstAt = point::zero;
    bool complete = true;
    double tSmooth = 0, tFaceTet = 0, tFold = 0, tMeasure = 0;
};
void passDone(const passResult&);

//- The current pass was written as the best mesh so far
void keptCurrentPass();

//- Free-form top-level facts
void set(const std::string& key, const std::string& value);
void set(const std::string& key, const double value);
//- (the value as it is to stand in the file: a list, an object)
void setJson(const std::string& key, const std::string& value);
//- A text as it is to stand in the file
std::string quoted(const std::string& text);

//- Write <casePath>/run_summary.json (called after each pass and at the end)
void write(const std::string& casePath);

} // End namespace runSummary
} // End namespace Foam

#endif
