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
    Foam::layerCellRows

Description
    Boundary layers of the legacy family (legacyEnhanced, constraintPlanner)
    taken from more than the first row of cells at the wall.

        boundaryLayers
        {
            layerCellRows 3;    // 1 (default): the layers as they always were
        }

    These methods make one sheet of cells on the wall, at most half the
    shortest wall edge thick (nothing behind the first row of cells moves),
    and split it into the layers asked for. The stack is therefore a part of
    one cell, whatever thickness was asked for: on a cut-cell mesh about a
    tenth of it.

    With layerCellRows N the finished sheet is made thicker before it is
    split: its inner side moves into the mesh, and the cells of the next rows
    are pressed together to make room. The sheet may take up to half of the
    first N rows; where the first-layer thickness, the number of layers and
    their ratio are given, it stops at the stack they ask for.

    How:
    - every hair (the edge from a wall point to the sheet's inner side) gets
      a length: the stack asked for on its patch, at most half of N rows of
      the cells behind it, and less where today's sheet was already taken
      down (the ends of the layers, gaps, junctions);
    - the lengths change along the wall by a limited slope;
    - the points behind the sheet move with it, by less the farther they
      are, and not at all beyond the band of rows. Points on flat boundary
      patches (symmetry planes, periodic planes, inlets) move within their
      plane; points on other boundaries stay, and so do the hairs that end
      on them;
    - every cell that a moved point belongs to is checked. Where one would
      turn inside out or lose most of its volume, the hairs that moved its
      points are shortened and the step is repeated: where there is no room
      the sheet keeps today's thickness.

    Nothing is added to or taken from the mesh: only points move.

SourceFiles
    layerCellRows.C

\*---------------------------------------------------------------------------*/

#ifndef layerCellRows_H
#define layerCellRows_H

#include "polyMeshGen.H"
#include "dictionary.H"
#include "Map.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                        Class layerCellRows Declaration
\*---------------------------------------------------------------------------*/

class layerCellRows
{
    // Private data

        //- the mesh with its one-cell layer sheet
        polyMeshGen& mesh_;

        //- meshDict
        const dictionary& meshDict_;

        //- rows of cells the stack may take
        label rows_;

        //- share of those rows the stack may take
        scalar share_;

        //- largest change of the sheet's thickness per length along the wall
        scalar slope_;

        //- how far the layer generator took the sheet down at a wall point
        //- (0 to 1, by the point's label; 1 where the point is not listed)
        const Map<scalar>* layerScale_;

        //- the wall points taken down only for a sharp edge between two
        //- walls with layers
        const labelHashSet* scaledForEdge_;

        //- per patch: the number of layers the sheet can carry (the number
        //- asked for, or fewer); set by apply()
        labelList patchLayerLimit_;

        //- by the number of a boundary face: the layers that fit there in a
        //- gap between two walls, where fewer do than are asked for
        Map<label> faceLayerLimit_;

    // Private member functions

        //- Disallow bitwise copy construct
        layerCellRows(const layerCellRows&);

        //- Disallow bitwise assignment
        void operator=(const layerCellRows&);

public:

    //- Layer sizing after global and patch settings have been resolved.
    struct patchSizing
    {
        // The macro sheet can exist on patches excluded by the splitter.
        labelList count;
        // Populated for physical targets, includes effective exclusions.
        labelList splitCount;
        scalarList ratio, first, target;
        bool hasTargets;

        patchSizing(const polyMeshGen& mesh, const dictionary& boundaryLayers);
        static scalar growthRatio(const scalar height, const label layers, const scalar first);
    };

    // Constructors

        layerCellRows(polyMeshGen& mesh, const dictionary& meshDict);

    // Member functions

        //- boundaryLayers/layerCellRows, 1 if it is not given
        static label rowsAsked(const dictionary& meshDict);

        //- the layer generator's scale at the wall points, and those where
        //- it is only for a sharp edge between two walls with layers
        void setLayerScale(const Map<scalar>& scale, const labelHashSet& forEdge)
        {
            layerScale_ = &scale;
            scaledForEdge_ = &forEdge;
        }

        //- per patch, the number of layers the sheet can carry (empty before
        //- apply() has run)
        const labelList& patchLayerLimit() const
        {
            return patchLayerLimit_;
        }

        //- the layers of single wall faces (by their number on the
        //- boundary) that stand in a gap too narrow for those asked for
        const Map<label>& faceLayerLimit() const
        {
            return faceLayerLimit_;
        }

        //- Mend the sheet where it has left a cell turned inside out, then
        //- (rows > 1) make it thicker. afterCreation: right after the layers
        //- are made, mending only. Returns the number of points moved or of
        //- hairs made longer.
        label apply(const bool afterCreation = false);
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
