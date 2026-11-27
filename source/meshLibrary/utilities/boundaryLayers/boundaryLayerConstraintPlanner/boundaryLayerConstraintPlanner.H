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
  CFMitch - cfMesh Boundary-Layer Constraint Planner
\*---------------------------------------------------------------------------*/

#ifndef boundaryLayerConstraintPlanner_H
#define boundaryLayerConstraintPlanner_H

#include "polyMeshGen.H"
#include "meshSurfaceEngine.H"
#include "boundaryLayerPlan.H"
#include "LongList.H"
#include "Map.H"
#include "HashSet.H"
#include "edge.H"
#include "word.H"

#include <map>

namespace Foam
{

class boundaryLayerConstraintPlanner
{
public:

    enum architectureType
    {
        LEGACY_ENHANCED,
        CONSTRAINT_PLANNER
    };


private:

    polyMeshGen& mesh_;

    architectureType architecture_;


    static architectureType parseArchitecture
    (
        const word& architectureName
    );


public:

    boundaryLayerConstraintPlanner
    (
        polyMeshGen& mesh,
        const word& architectureName
    );

    ~boundaryLayerConstraintPlanner() = default;


    architectureType architecture() const
    {
        return architecture_;
    }


    bool plannerEnabled() const
    {
        return architecture_ == CONSTRAINT_PLANNER;
    }


    static word architectureName
    (
        const architectureType architecture
    );


    void report() const;


    //- Resolve height-compatible boundary-face layer counts and then
    //- enforce same-patch layer-count compatibility.
    //
    //- Stable constraints are keyed by persistent mesh-point labels.
    //- Current face indices are deliberately rebuilt from mse.
    boundaryLayerPlan solveLayerCounts
    (
        const meshSurfaceEngine& mse,
        const LongList<edge>& splitEdges,
        const Map<scalar>& stableHeightScaleAtMeshPoint,
        const labelList& requestedFaceLayers,
        const scalar globalThicknessRatio,
        const std::map<word, scalar>& thicknessRatioForPatch,
        const labelList& vtFaceRing,
        const labelHashSet& directLayerCapFaces,
        const label maxLayerStep
    ) const;
};

} // End namespace Foam

#endif
