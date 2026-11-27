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

/*---------------------------------------------------------------------------*\
    rotatingFrameWork: the work a rotating frame (MRF) does on the gas.

    OpenFOAM's compressible solvers carry the absolute total enthalpy with the
    relative flux inside an MRF zone and have no rotating-frame term in the
    energy equation, so at steady state a rotor adds no energy to the gas. In
    the absolute-velocity form the missing term is

        S = -(Omega x (x - origin)) . grad(p)      [W/m^3]

    Usage, constant/fvModels:

        rotatingFrameWork
        {
            type    rotatingFrameWork;
            libs    ("librotatingFrameWork.so");
            origin  (0 0 0);
            axis    (0 0 1);
            omega   1800;        // rad/s, as in MRFProperties
        }
\*---------------------------------------------------------------------------*/
#ifndef rotatingFrameWork_H
#define rotatingFrameWork_H

#include "fvModel.H"

namespace Foam
{
namespace fv
{

class rotatingFrameWork
:
    public fvModel
{
    vector origin_;
    vector Omega_;
    word pName_;

    void readCoeffs(const dictionary& dict);

public:

    TypeName("rotatingFrameWork");

    rotatingFrameWork
    (
        const word& name,
        const word& modelType,
        const fvMesh& mesh,
        const dictionary& dict
    );

    rotatingFrameWork(const rotatingFrameWork&) = delete;

    virtual wordList addSupFields() const;

    virtual void addSup
    (
        const volScalarField& rho,
        const volScalarField& he,
        fvMatrix<scalar>& eqn
    ) const;

    virtual bool movePoints();
    virtual void topoChange(const polyTopoChangeMap&);
    virtual void mapMesh(const polyMeshMap&);
    virtual void distribute(const polyDistributionMap&);
    virtual bool read(const dictionary& dict);

    void operator=(const rotatingFrameWork&) = delete;
};

}
}

#endif
