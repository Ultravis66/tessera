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
