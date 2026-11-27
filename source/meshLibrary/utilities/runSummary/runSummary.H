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

//- Write <casePath>/run_summary.json (called after each pass and at the end)
void write(const std::string& casePath);

} // End namespace runSummary
} // End namespace Foam

#endif
