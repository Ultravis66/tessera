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
    Foam::skewnessSmoother

Description
    Lowers OpenFOAM's face skewness by moving interior points, one at a time.

    For every interior point of a cell next to a face above the target, the
    smoother evaluates the faces of the point's cells with the same formulas
    as checkMesh (face centres/areas, cell centres, skewness,
    non-orthogonality, face pyramids) and searches along the negative
    gradient of sum((skew/target)^8). A move is kept only when that sum
    drops, the local maximum skewness does not rise, no cell turns negative,
    no pyramid inverts, no face becomes more than 70 degrees non-orthogonal
    that was not before, and the local maximum non-orthogonality does not
    rise above max(before, 70). Inverted pyramids and negative cells are
    penalised in the objective and counted: a move that removes one is kept
    if the local maximum skewness stays below max(before, target), so the
    smoother also repairs isolated validity errors.

    Boundary points move only when every boundary face around them is
    coplanar (within 1 degree): they slide in that plane, carrying their
    column of boundary-layer points with them, so the surface is unchanged.
    This matters at sharp convex edges, where the skewness of the faces
    across the edge depends on the ratio of the cell sizes on both sides.

SourceFiles
    skewnessSmoother.C

\*---------------------------------------------------------------------------*/

#ifndef skewnessSmoother_H
#define skewnessSmoother_H

#include "polyMeshGen.H"
#include "boolList.H"

#include <unordered_set>
#include <vector>
#include <unordered_map>

namespace Foam
{

class skewnessSmoother
{
    polyMeshGen& mesh_;

    //- Points on the mesh boundary (never moved)
    boolList boundaryPoint_;
    label quadBacktracks_=0;

    //- Points moved so far, with their position before the first move
    std::unordered_set<label> movedPoints_;
    std::unordered_map<label, point> original_;

    // Local geometry with OpenFOAM's formulas



        //- Local measures over a set of cells and the faces bounding them
        struct localQuality
        {
            scalar objective = 0;      // sum((skew/target)^8)
            scalar maxSkew = 0;
            scalar maxNonOrth = 0;     // degrees
            label nSevere = 0;         // faces > 70 degrees
            label nInvalid = 0;        // negative cells + inverted pyramids
        };

        localQuality evaluate
        (
            const labelList& cells,
            const labelList& faces,
            const scalar target,
            std::vector<label>* failedQuads=nullptr
        ) const;

    //- Unit normal of a boundary point if all its boundary faces are
    //- coplanar within the tolerance, otherwise the zero vector
    vector flatBoundaryNormal(const label pointI) const;

    //- Boundary-layer points stacked above a boundary point along normal n
    labelList layerColumn(const label pointI, const vector& n) const;

    //- Try to move a group of points by one displacement, projected with
    //- (I - n n) when n is nonzero; returns true if they moved
    bool improveGroup
    (
        const labelList& group,
        const vector& n,
        const scalar target,
        const bool protectQuads
    );

public:

    explicit skewnessSmoother(polyMeshGen&);

    //- For cellCentreAndVolume only (smooth() needs the full one): without
    //- the scan of the boundary, which costs a list over every point of the
    //- mesh for each local measurement
    struct geometryOnly {};
    skewnessSmoother(polyMeshGen&, geometryOnly);

    //- Cell centre and volume as OpenFOAM computes them (volume < 0 if the
    //- cell is inverted)
    void cellCentreAndVolume(const label cellI, point& c, scalar& v) const;

    //- Centre and area vector of a face, as OpenFOAM computes them
    void faceCentreAndArea(const label faceI, point& c, vector& a) const;

    //- Run up to maxSweeps sweeps over the points around faces whose
    //- skewness exceeds target. Returns the number of points moved.
    label smooth
    (
        const scalar target, const label maxSweeps = 20,
        const bool protectQuads = false
    );

    //- Points moved by smooth()
    const std::unordered_set<label>& movedPoints() const
    {
        return movedPoints_;
    }

    //- Position of each moved point before smooth() moved it
    const std::unordered_map<label, point>& originalPositions() const
    {
        return original_;
    }
};

} // End namespace Foam

#endif
