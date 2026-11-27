/*---------------------------------------------------------------------------*\
Class
    Foam::cellReplacer

Description
    Replaces selected cells by new cells given as lists of outward-oriented
    point faces. Faces shared with remaining cells are matched by their
    points. Boundary faces keep their patch; a boundary face that belonged to
    a replaced cell may be given as several replacement faces (same patch).

    New cells are appended in the order given, so their labels are
    firstNewCell .. firstNewCell + nNewCells - 1 (returned by replace()).

SourceFiles
    cellReplacer.C

\*---------------------------------------------------------------------------*/

#ifndef cellReplacer_H
#define cellReplacer_H

#include "polyMeshGen.H"
#include "LongList.H"
#include "faceList.H"
#include "boolList.H"

#include <map>

namespace Foam
{

class cellReplacer
{
    polyMeshGen& mesh_;

public:

    explicit cellReplacer(polyMeshGen& mesh)
    :
        mesh_(mesh)
    {}

    //- Remove the marked cells, add newCells, and rebuild the boundary
    //- with boundarySplit (old boundary face label -> replacement faces).
    //- Returns the label of the first new cell.
    label replace
    (
        const boolList& removeCell,
        const LongList<faceList>& newCells,
        const std::map<label, faceList>& boundarySplit
    );
};

} // End namespace Foam

#endif
