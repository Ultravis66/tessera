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
  CFMitch - resolved boundary-layer plan
\*---------------------------------------------------------------------------*/

#ifndef boundaryLayerPlan_H
#define boundaryLayerPlan_H

#include "labelList.H"

namespace Foam
{

class boundaryLayerPlan
{
    //- Final number of layers assigned to each current boundary face
    labelList faceLayers_;


public:

    explicit boundaryLayerPlan
    (
        const labelList& requestedFaceLayers
    )
    :
        faceLayers_(requestedFaceLayers)
    {}


    labelList& faceLayers()
    {
        return faceLayers_;
    }


    const labelList& faceLayers() const
    {
        return faceLayers_;
    }
};

} // End namespace Foam

#endif
