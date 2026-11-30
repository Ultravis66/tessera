/*---------------------------------------------------------------------------*\
    This file is part of cfMesh.

    cfMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version.

Description
    Per-item diagnostics (one line per cell, point, edge or repair candidate)
    go through DiagInfo and are written only with

        verboseLog true;

    in meshDict. Progress, summaries, warnings and errors always use Info.
    DiagInfo is used exactly like Info; when the log is not verbose its
    arguments are not evaluated.

\*---------------------------------------------------------------------------*/

#ifndef diagnosticLog_H
#define diagnosticLog_H

#include "messageStream.H"

namespace Foam
{
namespace diagnosticLog
{
    //- write the per-item diagnostics? (set once from meshDict)
    inline bool& verbose()
    {
        static bool on = false;
        return on;
    }
}
namespace surfaceMappingSettings
{
    //- move an edge vertex that the mapping left in the air onto the edge
    //- between its patches? (set once from meshDict, moveStrandedEdgeVertices)
    inline bool& moveStrandedEdgeVertices()
    {
        static bool on = true;
        return on;
    }
}
}

#define DiagInfo if( !Foam::diagnosticLog::verbose() ) {} else Foam::Info

#endif
