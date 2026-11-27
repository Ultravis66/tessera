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
    Foam::sharpEdgeFaceSplitter

Description
    Splits boundary faces along sharp convex edges of layered walls, before
    boundary layers are grown, so that the layer cells on the two sides of
    the edge get unequal widths.

    Why: for two equal thin layer cells meeting at a wedge of half-angle a,
    OpenFOAM's skewness of the face between them is about 2.5/tan(a),
    whatever the cell size, so refinement cannot fix it (a 43 degree blade
    edge gives 5.9). If the cell on one side is r times as wide as the
    other, the skewness is

        (2r/(1+r)) cos(a) / (0.2 sqrt((1-r)^2 cos^2(a) + (1+r)^2 sin^2(a)))

    which falls quickly with r. The splitter cuts each face on one side of
    such an edge into a strip of relative width r next to the edge and the
    remainder; layer extrusion then makes a narrow column along the edge.

    Edges are split where equal cells would exceed the skewness target:
    turning angle above 180 - 2 atan(2.5/target) degrees (109 for 3.5).
    New points are projected onto the face's own surface patch.

SourceFiles
    sharpEdgeFaceSplitter.C

\*---------------------------------------------------------------------------*/

#ifndef sharpEdgeFaceSplitter_H
#define sharpEdgeFaceSplitter_H

#include "polyMeshGen.H"
#include "HashSet.H"

#include <utility>
#include <vector>

namespace Foam
{

class meshOctree;

class sharpEdgeFaceSplitter
{
    polyMeshGen& mesh_;
    const meshOctree& octree_;
    std::vector<std::pair<label, labelList>> splitFaces_;

public:

    sharpEdgeFaceSplitter(polyMeshGen&, const meshOctree&);

    //- Relative strip width that brings the edge skewness to the given
    //- value for a wedge of the given half-angle (radians)
    static scalar stripRatio(const scalar halfAngle, const scalar skewness);

    //- Split faces of the given patches along convex edges sharper than
    //- the skewness target allows. Returns the number of faces split.
    //- Faces owned by excludedCells are left alone.
    label split
    (
        const labelHashSet& layeredPatches,
        const scalar targetSkewness,
        const labelHashSet& excludedCells = labelHashSet()
    );

    //- Owner cell and points (original plus new) of each face split by
    //- the last split()
    const std::vector<std::pair<label, labelList>>& splitFaces() const
    {
        return splitFaces_;
    }
};

} // End namespace Foam

#endif
