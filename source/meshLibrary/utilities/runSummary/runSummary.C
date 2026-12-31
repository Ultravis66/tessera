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
    runSummary: see runSummary.H
\*---------------------------------------------------------------------------*/

#include "runSummary.H"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <sstream>
#include <vector>

namespace Foam
{
namespace runSummary
{

namespace
{

struct passData
{
    label pass = 0;
    std::vector<std::pair<std::string, double>> steps;
    std::vector<std::pair<std::string, std::pair<label, label>>> coverage;
    label nCells = -1;
    bool done = false;
    passResult result;
    bool kept = false;
};

std::vector<passData> passes;
std::map<std::string, std::string> facts;   // already JSON-encoded values

passData& current()
{
    if( passes.empty() )
        beginPass(0);
    return passes.back();
}

std::string quote(const std::string& s)
{
    std::string out = "\"";
    for(const char c : s)
    {
        if( c == '"' || c == '\\' ) { out += '\\'; out += c; }
        else if( c == '\n' ) out += "\\n";
        else if( static_cast<unsigned char>(c) < 0x20 ) out += ' ';
        else out += c;
    }
    return out + "\"";
}

std::string number(const double v)
{
    if( !std::isfinite(v) )
        return "null";
    char buf[32];
    std::snprintf(buf, sizeof(buf), "%.10g", v);
    return buf;
}

} // End anonymous namespace


void beginPass(const label pass)
{
    // Final quality can reject a local layer recovery before the pass is
    // scored. A fresh generation of that pass replaces its partial record.
    if( !passes.empty() && passes.back().pass == pass && !passes.back().done )
        passes.pop_back();
    passes.emplace_back();
    passes.back().pass = pass;
}

void step(const std::string& name, const double seconds)
{
    current().steps.emplace_back(name, seconds);
}

void coverage(const std::string& patch, const label withLayers, const label total)
{
    auto& cov = current().coverage;
    for(auto& c : cov)
        if( c.first == patch )
        {
            c.second = std::make_pair(withLayers, total);
            return;
        }
    cov.emplace_back(patch, std::make_pair(withLayers, total));
}

void cells(const label nCells)
{
    current().nCells = nCells;
}

void passDone(const passResult& r)
{
    current().result = r;
    current().done = true;
}

void keptCurrentPass()
{
    for(auto& p : passes)
        p.kept = false;
    current().kept = true;
}

void set(const std::string& key, const std::string& value)
{
    facts[key] = quote(value);
}

void setJson(const std::string& key, const std::string& value)
{
    facts[key] = value;
}

std::string quoted(const std::string& text)
{
    return quote(text);
}

void set(const std::string& key, const double value)
{
    facts[key] = number(value);
}

void write(const std::string& casePath)
{
    std::ostringstream os;
    os << "{\n";
    for(const auto& f : facts)
        os << "  " << quote(f.first) << ": " << f.second << ",\n";

    label kept = -1;
    for(const auto& p : passes)
        if( p.kept )
            kept = p.pass;
    os << "  \"keptPass\": " << (kept >= 0 ? std::to_string(kept) : "null") << ",\n";

    os << "  \"passes\": [";
    for(std::size_t i = 0; i < passes.size(); ++i)
    {
        const passData& p = passes[i];
        os << (i ? "," : "") << "\n    {\"pass\": " << p.pass
           << ", \"kept\": " << (p.kept ? "true" : "false");
        if( p.nCells >= 0 )
            os << ", \"cells\": " << p.nCells;
        double total = 0;
        os << ",\n     \"steps\": [";
        for(std::size_t s = 0; s < p.steps.size(); ++s)
        {
            total += p.steps[s].second;
            os << (s ? ", " : "") << "{\"name\": " << quote(p.steps[s].first)
               << ", \"s\": " << number(p.steps[s].second) << "}";
        }
        os << "],\n     \"stepsTotal_s\": " << number(total);
        os << ",\n     \"layerCoverage\": {";
        for(std::size_t c = 0; c < p.coverage.size(); ++c)
        {
            const auto& cv = p.coverage[c];
            const double pct = cv.second.second > 0
                ? 100.0*cv.second.first/cv.second.second : 0.0;
            os << (c ? ", " : "") << quote(cv.first) << ": {\"withLayers\": "
               << cv.second.first << ", \"total\": " << cv.second.second
               << ", \"pct\": " << number(pct) << "}";
        }
        os << "}";
        if( p.done )
        {
            const passResult& r = p.result;
            os << ",\n     \"quality\": {\"layers\": " << (r.layers ? "true" : "false")
               << ", \"validityErrors\": " << r.validityErrors
               << ", \"faceTets\": " << r.faceTets
               << ", \"reconstruction\": {\"before\": " << r.topologyInitial
               << ", \"tested\": " << r.topologyTested
               << ", \"dividedFaces\": " << r.dividedFaces
               << ", \"cellJoins\": " << r.cellJoins
               << ", \"connectedGroups\": " << r.connectedGroups
               << ", \"collapsedEdges\": " << r.collapsedEdges
               << ", \"separatedEdges\": " << r.separatedEdges
               << ", \"neighbourStarts\": " << r.neighbourStarts
               << ", \"columnRepairs\": " << r.columnRepairs
               << ", \"columnCells\": " << r.columnCells
               << ", \"collapsedColumns\": " << r.collapsedColumns
               << ", \"restoredColumns\": " << r.restoredColumns
               << ", \"restoredLayers\": " << r.restoredLayers
               << ", \"restoredFaces\": " << r.restoredFaces
               << ", \"pairedJoins\": " << r.pairedJoins
               << ", \"retiledFaces\": " << r.retiledFaces
               << ", \"optimizedFaces\": " << r.optimizedFaces
               << ", \"irregularStarts\": " << r.irregularStarts
               << ", \"irregularFits\": " << r.irregularFits
               << ", \"adjustedWallPoints\": " << r.adjustedWallPoints
               << ", \"irregularPanels\": " << r.irregularPanels
               << ", \"irregularRegions\": " << r.irregularRegions
               << ", \"irregularWalls\": " << r.irregularWalls
               << ", \"irregularJoins\": " << r.irregularJoins
               << ", \"balancedPanels\": " << r.balancedPanels
               << ", \"thickenedFaces\": " << r.thickenedFaces
               << ", \"slideFits\": " << r.slideFits
               << ", \"panelFlips\": " << r.panelFlips
               << ", \"cavityGroups\": " << r.cavityGroups
               << ", \"cavityTrials\": " << r.cavityTrials
               << ", \"weldedEdges\": " << r.weldedEdges
               << ", \"flatTriangles\": " << r.flatTriangles
               << ", \"junctionSites\": " << r.junctionSites
               << ", \"planePoints\": " << r.planePoints
               << ", \"straightPoints\": " << r.straightPoints
               << ", \"straightRepairs\": " << r.straightRepairs
               << ", \"adaptiveColumns\": " << r.adaptiveColumns
               << ", \"refills\": " << r.refills
               << ", \"refillCells\": " << r.refillCells
               << ", \"refillFaces\": " << r.refillFaces
               << ", \"refillTrials\": " << r.refillTrials
               << ", \"clearanceSites\": " << r.clearanceSites
               << ", \"clearanceTargets\": " << r.clearanceTargets
               << ", \"wallTargetsMissed\": " << r.wallTargetsMissed
               << ", \"coupledFits\": " << r.coupledFits
               << ", \"coupledPoints\": " << r.coupledPoints
               << ", \"wallSplits\": " << r.wallSplits
               << ", \"jointTrials\": " << r.jointTrials
               << ", \"regionalTrials\": " << r.regionalTrials
               << ", \"surfaceSites\": " << r.surfaceSites
               << ", \"surfaceTrials\": " << r.surfaceTrials
               << ", \"surfaceRepairs\": " << r.surfaceRepairs
               << ", \"rowTrials\": " << r.rowTrials
               << ", \"regrownRows\": " << r.regrownRows
               << ", \"rowPoints\": " << r.rowPoints
               << ", \"regionalRepairs\": " << r.regionalRepairs
               << ", \"regionalBands\": " << r.regionalBands
               << ", \"regionalFaces\": " << r.regionalFaces
               << ", \"hybridTrials\": " << r.hybridTrials
               << ", \"sourceSites\": " << r.sourceSites
               << ", \"sourceNoCut\": " << r.sourceNoCut
               << ", \"sourceLayouts\": " << r.sourceLayouts
               << ", \"sourceShape\": " << r.sourceShape
               << ", \"sourceDistance\": " << r.sourceDistance
               << ", \"sourceClearance\": " << r.sourceClearance
               << ", \"sourceFits\": " << r.sourceFits
               << ", \"sourceCreases\": " << r.sourceCreases
               << ", \"sourceHubs\": " << r.sourceHubs
               << ", \"foldedCandidates\": " << r.foldedCandidates
               << ", \"foldedCaps\": " << r.foldedCaps
               << ", \"sharedStrips\": " << r.sharedStrips
               << ", \"sharedCandidates\": " << r.sharedCandidates
               << ", \"sharedTrials\": " << r.sharedTrials
               << ", \"sharedFanTrials\": " << r.sharedFanTrials
               << ", \"sharedFanRepairs\": " << r.sharedFanRepairs
               << ", \"sharedRepairedFaces\": " << r.sharedRepairedFaces
               << ", \"sharedWorkers\": " << r.sharedWorkers
               << ", \"sharedRejectSurface\": " << r.sharedRejectSurface
               << ", \"sharedRejectCells\": " << r.sharedRejectCells
               << ", \"sharedStaggeredCandidates\": " << r.sharedStaggeredCandidates
               << ", \"sharedStaggered\": " << r.sharedStaggered
               << ", \"chainCandidates\": " << r.chainCandidates
               << ", \"chainTrials\": " << r.chainTrials
               << ", \"chainRepairs\": " << r.chainRepairs
               << ", \"chainRepairedFaces\": " << r.chainRepairedFaces
               << ", \"chainStaggered\": " << r.chainStaggered
               << ", \"chainRejectSurface\": " << r.chainRejectSurface
               << ", \"chainRejectCells\": " << r.chainRejectCells
               << ", \"chainWorkers\": " << r.chainWorkers
               << ", \"frontCandidates\": " << r.frontCandidates
               << ", \"frontTrials\": " << r.frontTrials
               << ", \"frontRepairs\": " << r.frontRepairs
               << ", \"frontRepairedFaces\": " << r.frontRepairedFaces
               << ", \"frontMaxColumns\": " << r.frontMaxColumns
               << ", \"frontColumns\": " << r.frontColumns
               << ", \"frontDoubleTrials\": " << r.frontDoubleTrials
               << ", \"frontDoubleRepairs\": " << r.frontDoubleRepairs
               << ", \"frontSurfaceFits\": " << r.frontSurfaceFits
               << ", \"frontWorkers\": " << r.frontWorkers
               << ", \"frontRejectSurface\": " << r.frontRejectSurface
               << ", \"frontRejectCells\": " << r.frontRejectCells
               << ", \"volumeRejectedSurface\": " << r.volumeRejectedSurface
               << ", \"volumeRejectedShellError\": " << r.volumeRejectedShellError
               << ", \"volumeRejectedVolumeError\": " << r.volumeRejectedVolumeError
               << ", \"volumeRejectedInvalid\": " << r.volumeRejectedInvalid
               << ", \"volumeRejectedFaceTet\": " << r.volumeRejectedFaceTet
               << ", \"volumeRejectedWeight\": " << r.volumeRejectedWeight
               << ", \"volumeRejectedAngle\": " << r.volumeRejectedAngle
               << ", \"volumeRejectedSkew\": " << r.volumeRejectedSkew
               << ", \"volumeRejectedDepth\": " << r.volumeRejectedDepth
               << ", \"volumeSites\": " << r.volumeSites
               << ", \"volumeTrials\": " << r.volumeTrials
               << ", \"volumeRepairs\": " << r.volumeRepairs
               << ", \"volumeCells\": " << r.volumeCells
               << ", \"volumeFaces\": " << r.volumeFaces
               << ", \"volumeCrossings\": " << r.volumeCrossings
               << ", \"unequalBands\": " << r.unequalBands
               << ", \"coreSites\": " << r.coreSites
               << ", \"coreTrials\": " << r.coreTrials
               << ", \"coreRepairs\": " << r.coreRepairs
               << ", \"coreCells\": " << r.coreCells
               << ", \"coreFaces\": " << r.coreFaces
               << ", \"hybridRepairs\": " << r.hybridRepairs
               << ", \"hybridPyramids\": " << r.hybridPyramids
               << ", \"hybridTets\": " << r.hybridTets
               << ", \"hybridFaces\": " << r.hybridFaces
               << ", \"jointRepairs\": " << r.jointRepairs
               << ", \"jointWalls\": " << r.jointWalls
               << ", \"jointInterfaces\": " << r.jointInterfaces
               << ", \"jointPoints\": " << r.jointPoints
               << ", \"jointMovedRepairs\": " << r.jointMovedRepairs
               << ", \"jointMovedWalls\": " << r.jointMovedWalls
               << ", \"deepWallOffsets\": " << r.deepWallOffsets
               << ", \"multiTrials\": " << r.multiTrials
               << ", \"multiRefills\": " << r.multiRefills
               << ", \"multiParents\": " << r.multiParents
               << ", \"multiCells\": " << r.multiCells
               << ", \"multiFaces\": " << r.multiFaces
               << ", \"maxSpacingRatio\": " << number(r.maxSpacingRatio)
               << ", \"irregularSeconds\": " << number(r.irregularSeconds)
               << ", \"restoreSeconds\": " << number(r.restoreSeconds)
               << ", \"neighbourSeconds\": " << number(r.neighbourSeconds)
               << ", \"stackStarts\": " << r.stackStarts
               << ", \"stackTrials\": " << r.stackTrials
               << ", \"stacks\": " << r.stacks
               << ", \"stackCells\": " << r.stackCells
               << ", \"sectors\": " << r.sectors
               << ", \"panelStacks\": " << r.panelStacks
               << ", \"stackFaces\": " << r.stackFaces
               << ", \"stackSeconds\": " << number(r.stackSeconds)
               << ", \"seconds\": " << number(r.tTopology) << "}"
               << ", \"lowWeightFaces\": " << r.lowWeightFaces
               << ", \"minWeight\": " << number(r.minWeight)
               << ", \"aboveTarget\": " << r.aboveTarget
               << ", \"maxSkew\": " << number(r.maxSkew)
               << ", \"worstAt\": [" << number(r.worstAt.x()) << ", "
               << number(r.worstAt.y()) << ", " << number(r.worstAt.z()) << "]"
               << ", \"complete\": " << (r.complete ? "true" : "false") << "}"
               << ",\n     \"repairTimes_s\": {\"smoothing\": " << number(r.tSmooth)
               << ", \"faceTets\": " << number(r.tFaceTet)
               << ", \"folds\": " << number(r.tFold)
               << ", \"measuring\": " << number(r.tMeasure) << "}";
        }
        os << "}";
    }
    os << "\n  ]\n}\n";

    // write to a temporary file, then rename: readers never see half a file
    const std::string path = casePath + "/run_summary.json";
    const std::string tmp = path + ".tmp";
    {
        std::ofstream f(tmp);
        f << os.str();
    }
    std::rename(tmp.c_str(), path.c_str());
}

} // End namespace runSummary
} // End namespace Foam
