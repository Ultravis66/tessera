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
Class
    Foam::gapFill

Description
    Narrow gaps between two surface patches (a blade tip and the casing, a
    seal, two parts close together) filled with a set number of cells.

        gapFill
        {
            tipGap                              // any name
            {
                patches        (blade_tip shroud);  // the two facing patches
                cellsAcrossGap 6;                   // cells from one to the other,
                                                    // boundary-layer cells included
                maxGap         0.002;               // optional: only where the
                                                    // patches are closer than this
                                                    // (default 3 x the narrowest gap)
                layersInGap    false;               // optional, see below
            }
        }

    The mesher measures the gap from the surface (it is never entered) and
    counts the cells across the finished mesh (run summary, face set
    gapCellsOffTarget).

    layersInGap false (default): no graded boundary layers in the gap: each
    wall keeps one unsplit layer cell there and the octree supplies the rest,
    at the level whose cells come closest to cellsAcrossGap - 2 (octree cells
    halve, so the total lands near cellsAcrossGap rather than exactly on it).
    layersInGap true: the first patch keeps one boundary-layer sheet in the
    gap, split so that sheet + octree cells = cellsAcrossGap exactly.

    This class holds the settings and the surface measurement.

SourceFiles
    gapFill.C

\*---------------------------------------------------------------------------*/

#ifndef gapFill_H
#define gapFill_H

#include "dictionary.H"
#include "scalarField.H"
#include "labelList.H"
#include "wordList.H"

namespace Foam
{

class triSurf;
class polyMeshGen;

class gapFill
{
public:

    struct entry
    {
        word name;
        word from;              // first patch
        word to;                // second patch
        label cells = 6;        // cells across, boundary layers included
        scalar maxGap = -1;     // < 0: 3 x the narrowest gap found
        bool layersInGap = false;
    };

    //- the gapFill entries of meshDict (empty when there are none)
    static List<entry> read(const dictionary& meshDict);

    //- cells the octree should put across the gap (the rest are layers):
    //- about half, at least 2, and at most cells - 1
    static label coreCells(const label cells);

    //- additional octree levels (beyond maxCellSize) for a triangle whose
    //- local gap is gap
    static label refinementLevels(const entry& e, const scalar gap, const scalar maxCellSize);


    //- additional octree levels for a triangle whose local gap is gap, when
    //- the grid is to put gridCells cells across the share freeShare of it
    //- (cut cells: all of the gap; offset layers: what the layers leave)
    static label gridLevels
    (
        const scalar gap,
        const label gridCells,
        const scalar freeShare,
        const scalar maxCellSize
    );

    //- local gap of every surface triangle of patch 'a' to patch 'b' and of
    //- 'b' to 'a' (distance from the triangle centre to the nearest triangle
    //- of the other patch); GREAT for triangles farther than searchRadius
    //- or on neither patch
    static scalarField triangleGaps
    (
        const triSurf& surf,
        const word& a,
        const word& b,
        const scalar searchRadius
    );

    //- thickness of the part (or of the gap) at every surface triangle:
    //- the distance from its centre to the nearest triangle that faces the
    //- other way and lies across from it (within 45 degrees of its normal,
    //- on either side), looked for within radius[triangle]. GREAT where
    //- there is none, and for triangles with radius <= 0 (they are not
    //- looked for from, nor found).
    static scalarField triangleThickness
    (
        const triSurf& surf,
        const scalarField& radius
    );

    //- the triangle gaps of an entry and the gap below which it is filled
    //- (maxGap, or 3 x the narrowest gap found within searchRadius);
    //- returns a negative limit when the patches are nowhere that close
    static scalar resolve
    (
        const triSurf& surf,
        const entry& e,
        const scalar searchRadius,
        scalarField& gaps
    );

    //- cells crossed by a ray from the centre of every face of patch 'from'
    //- along its inward normal, until it leaves the mesh through patch 'to'
    //- within maxLength; -1 where it does not (lengths: distance travelled)
    static labelList cellsAcross
    (
        const polyMeshGen& mesh,
        const word& from,
        const word& to,
        const scalar maxLength,
        scalarField* lengths = nullptr
    );
};

} // End namespace Foam

#endif
