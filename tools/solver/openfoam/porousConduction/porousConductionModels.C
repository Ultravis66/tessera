/*---------------------------------------------------------------------------*\
  Tessera: add-on library for OpenFOAM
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

#include "compressibleMomentumTransportModels.H"
#include "fluidThermo.H"
#include "ThermophysicalTransportModel.H"
#include "laminarThermophysicalTransportModel.H"
#include "RASThermophysicalTransportModel.H"
#include "LESThermophysicalTransportModel.H"
#include "fluidThermoThermophysicalTransportModels.H"
#include "porousConduction.H"

makeLaminarThermophysicalTransportModel(porousFourier);
makeRASLESThermophysicalTransportModel(RAS, porousEddyDiffusivity);
makeRASLESThermophysicalTransportModel(LES, porousEddyDiffusivity);


// ************************************************************************* //
