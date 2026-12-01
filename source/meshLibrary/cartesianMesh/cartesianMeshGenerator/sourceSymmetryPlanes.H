/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/

#ifndef sourceSymmetryPlanes_H
#define sourceSymmetryPlanes_H

#include "point.H"
#include "wordList.H"
#include <map>

namespace Foam
{
class triSurf;
class polyMeshGen;

// Constraints in the final mesh's coordinate system, keyed by the actual
// output patch names from renameBoundaryPatches. No name implies a role.
class sourceSymmetryPlanes
{
    struct sourcePlane
    {
        point origin = point::zero;
        vector normal = vector::zero;
        scalar largest = 0, span = 0, residual = 0;
    };
    std::map<word, sourcePlane> planes_;

public:
    void fit(const triSurf& surface, const wordList& destinations);
    // Returns true if at least one vertex needed correction.
    bool apply(polyMeshGen& mesh) const;
};
}
#endif
