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
Struct
    Foam::meshQualitySettings

Description
    The meshQuality settings (quality loop, crease splits), read in one place.

    The quality loop is ON by default: a mesh is repaired towards
    targetMaxSkewness (3.5), and a pass at or above maxAcceptableSkewness (3.8,
    below checkMesh's 4) counts as failing, so the loop keeps refining it.
    Switch it off with

        meshQuality { enabled false; }

\*---------------------------------------------------------------------------*/

#ifndef meshQualitySettings_H
#define meshQualitySettings_H

#include "dictionary.H"
#include "Switch.H"

namespace Foam
{

struct meshQualitySettings
{
    bool active = true;
    scalar targetMaxSkewness = 3.5;
    scalar maxAcceptableSkewness = 3.8;
    label maxRefinementPasses = 4;
    scalar minRefinementCellSize = 0;

    //- repair the kept mesh locally when it still fails regular checkMesh
    bool validityGate = true;

    //- cut cells have their own repair gate
    bool cutCells = false;

    explicit meshQualitySettings(const dictionary& meshDict)
    {
        const scalar maxCellSize = meshDict.found("maxCellSize")
            ? readScalar(meshDict.lookup("maxCellSize")) : 1.0;
        minRefinementCellSize = maxCellSize/256.0;

        if( meshDict.isDict("cutCell") )
        {
            const dictionary& cutDict = meshDict.subDict("cutCell");
            cutCells = cutDict.lookupOrDefault<Switch>("enabled", false);
        }
        if( meshDict.isDict("boundaryLayers") )
        {
            // the offsetLayers method is built on cut cells
            const dictionary& blDict = meshDict.subDict("boundaryLayers");
            if( blDict.lookupOrDefault<word>("boundaryLayerArchitecture", "legacyEnhanced") == "offsetLayers" )
                cutCells = true;
        }
        if( !meshDict.isDict("meshQuality") )
            return;
        const dictionary& d = meshDict.subDict("meshQuality");
        active = d.lookupOrDefault<Switch>("enabled", true);
        targetMaxSkewness = d.lookupOrDefault<scalar>("targetMaxSkewness", 3.5);
        maxAcceptableSkewness = d.lookupOrDefault<scalar>
        (
            "maxAcceptableSkewness", Foam::max(3.8, targetMaxSkewness)
        );
        maxRefinementPasses = d.lookupOrDefault<label>("maxRefinementPasses", 4);
        validityGate = d.lookupOrDefault<Switch>("validityGate", true);
        minRefinementCellSize = d.lookupOrDefault<scalar>
        (
            "minRefinementCellSize", minRefinementCellSize
        );
    }
};

} // End namespace Foam

#endif
