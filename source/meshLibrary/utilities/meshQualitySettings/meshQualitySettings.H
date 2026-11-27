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
