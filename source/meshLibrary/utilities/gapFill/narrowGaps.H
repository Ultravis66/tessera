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

Class
    narrowGaps

Description
    Gaps between walls that are too narrow for the cells asked for, found
    before the grid is made and without naming the walls (gapFill is for a
    named pair and a set number of cells).

    A gap and a thin part look the same to a search for two walls close
    together. They are told apart by the side the fluid is on: each closed
    piece of the surface is a body with the fluid outside it, but for the
    piece that encloses the domain. It matters for walls with layers. On a
    part the layers add to what the grid sees, in a gap they take from it: a
    brake disc 4.3 mm from its shield, with 17 mm of layers asked for on
    both, passed for a part 38 mm thick and got cells of 16 mm.

    What is done with a gap:
    - one narrower than narrowerThan cells gets finer ones, until cellsAcross
      fit, by at most maxLevels levels and down to the smallest cell a repair
      may make. (Not every gap with fewer than three: a car has a square
      metre of wall that faces another across one to three cells, which gave
      no trouble. Finer cells there took it from 9.7 to 15.3 million cells.
      Each halving makes four times as many cells in every layer.);
    - where the layers would be squeezed to under a quarter of what is asked,
      they are left out from the start (cutCellMesher::bareInGaps);
    - one that is still narrower than the cells there will be is sealed: filled
      before the grid is made (sealGaps.C). No cell fits into it, so the mesh
      would have wall missing there, or pockets here and there; which gaps
      were sealed is written in the log and in the summary.

    Every search runs on all threads, and the widths are kept from one round
    to the next as long as the surface and the sizes asked for are the same.

SourceFiles
    narrowGaps.C
    sealGaps.C

\*---------------------------------------------------------------------------*/

#ifndef narrowGaps_H
#define narrowGaps_H

#include "dictionary.H"
#include "scalarField.H"
#include "labelList.H"
#include "point.H"
#include "boolList.H"
#include "wordList.H"

#include <functional>
#include <vector>

namespace Foam
{

class triSurf;
class polyMeshGen;

class narrowGaps
{
public:

    struct settings
    {
        scalar below = 1;           // gaps narrower than this many cells; 0: off
        scalar cells = 2;           // cells to fit across those
        label levels = 4;           // the most levels finer than the wall
        scalar smallest = 0;        // no cell smaller than this
        scalar share = 0.5;         // added cells, of those along the walls
        bool seal = true;
        scalar sealCells = 1;       // gaps narrower than this many of the cells there will be are sealed
        scalar sealBelow = 0;       // and those narrower than this, whatever the cells
        wordList open;              // patches whose gaps are never sealed (names or expressions)
    };

    static settings read(const dictionary& meshDict, const scalar smallest);

    //- For each triangle: 1 where its normal points into the fluid, -1 where
    //- it points away from it, 0 where that is not known (a piece that is
    //- not closed). And the piece it belongs to.
    struct sides
    {
        std::vector<signed char> fluid;
        std::vector<label> piece;
        label nPieces = 0, nOpen = 0, enclosing = -1;
    };
    static void fluidSides(const triSurf&, sides&);

    //- The same number for the same points and triangles
    static unsigned long long stamp(const triSurf&);

    struct plan;

    //- The width of the gap in front of each triangle, looked for within
    //- reach[triangle] (0: not looked for from there, but found from the other
    //- side), or GREAT. Large triangles that face the gap in part count as
    //- not facing it: the small ones opposite see it, or they are divided
    //- first (found.inPart, for those larger than a cell: wall, the cells
    //- there; looked at only where the gap is below "matters"). kind(triangle,
    //- width): the same for two widths that ask for the same there.
    static void widths
    (
        const triSurf&, const sides&, const scalarField& reach, const scalarField& wall, const scalarField& matters,
        const std::function<label(const label, const scalar)>& kind, plan& found
    );

    //- What is to be done, per triangle
    struct plan
    {
        std::vector<signed char> finer;             // levels finer than the wall, 0 for none
        scalarField width;
        label nGap = 0, nFiner = 0, nTooNarrow = 0, nHeld = 0, mostLevels = 0;
        scalar narrowest = GREAT, narrowestFiner = GREAT, cells = 0, along = 0, smallest = 0, areaTooNarrow = 0;
        scalar areaBare = 0, areaLayers = 0;        // of the walls that ask for layers: without them, and all
        std::vector<label> bare;                    // where the layers are left out
        scalarField there;                          // the cells there will be; 0: not a wall, or its gaps stay open
        labelList opposite;                         // the triangle across the gap
        label nToSeal = 0;                          // narrower than the cells there will be
        struct place { point x; scalar width, share; label kind; };     // share: of the triangle's area
        struct large { label tri; scalar cell; std::vector<place> at; };
        std::vector<large> inPart;                  // large triangles that face a gap in part: where they do
        unsigned long long stamp = 0;               // another for another plan
    };
    //- wall: the cell each triangle asks for (0: no wall); layers: the
    //- thickness asked for on it, in rows of cells. Kept while they and the surface stay the same.
    static const plan& make
    (
        const triSurf&, const settings&, const scalarField& wall, const scalarField& layers, const scalarField& rows,
        const boolList& staysOpen
    );
    static plan& last();

    //- Divide the large triangles that face a gap in part, there, into some
    //- the size of a cell. (A notch drawn with two triangles a side had one
    //- width all over, or none: no finer cells in its narrow half, which the
    //- mesh then filled. Drawn with small triangles it was meshed to the
    //- bottom.) A piece that faces it all over, and all of it asks for
    //- the same (as fine cells, or none that fit), stays whole.
    //- The surface stays the same in every point. Returns the number of
    //- triangles divided.
    static label divide(triSurf&, const plan&);

    //- Take out the walls between two parts that stand against each other
    //- with the same triangles: material on both sides, and no gap. The two
    //- become one part. Moves no point. Returns the triangles taken out.
    static label joinTouching(triSurf&);

    //- Mark the walls that lie on another one with material on both sides
    //- (two parts that stand against each other, whatever their triangles):
    //- buried, as those of a sealed gap. Moves nothing. Returns how many.
    static label markTouching(const triSurf&);

    //- A place where a gap was sealed
    struct sealedPlace
    {
        word from, to;                              // the wall taken over, and the one opposite
        label n = 0;                                // triangles
        scalar area = 0, least = GREAT, widest = 0; // of the wall, and the width of the gap
        scalar limit = 0;                           // narrower than this was sealed
        scalar cell = 0;                            // the cells there
        bool itself = false;                        // a gap in one part (a slot, a hole)
        struct mouth { point at; vector into; scalar length; };
        std::vector<mouth> mouths;                  // places along its end, the way into the gap there, the length each stands for
        scalar openLength = 0;                      // of the end that lies in the flow (reportSealed)
        scalar depth = 0;                           // how far it is through the gap from there to the flow again, 0: it does not come out
        bool passage = false;                       // flow would go through: that way is short against the width
    };
    struct sealing
    {
        std::vector<sealedPlace> places;
        // per triangle: 1 one of a part that may lie inside the same part now, 2 one that lies inside a part (a wall
        // taken over, or one that a filled gap lay in front of): no wall any more, and not to be measured as one. 4 one
        // that closes a filled gap at its end: no wall of the user's, and a hole in it opens only the gap
        std::vector<char> flags;
        label triangles = 0;
        bool itself(const label t) const { return t < label(flags.size()) && (flags[t] & 1); }
        bool buried(const label t) const { return t < label(flags.size()) && (flags[t] & 2); }
        bool cap(const label t) const { return t < label(flags.size()) && (flags[t] & 4); }
    };
    static sealing& lastSealed();
    //- How far a seal runs on into a gap that widens: to this many times the width that is sealed
    static scalar sealOn() { return 1.5; }
    //- The same, or nothing if the surface is another one by now (its triangles have other numbers)
    static const sealing& sealedIn(const triSurf&);

    //- Fill the gaps in the plan that are narrower than the cells there will
    //- be: the wall on one side is taken over to the other, and into it.
    //- Returns the number of triangles taken over.
    static label seal(triSurf&, const settings&, const plan&);

    //- Say what was sealed, in the log and in the summary. With the mesh: which of the gaps flow would go through
    static void reportSealed(const polyMeshGen* mesh = nullptr);
};

} // End namespace Foam

#endif
