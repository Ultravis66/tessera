/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/

#include "Time.H"
#include "pointFieldPMG.H"

#include <iostream>

int main()
{
    using namespace Foam;

    const Time time(".", ".", false);
    pointFieldPMG points
    (
        IOobject("checkpointPoints", time.constant(), time, IOobject::NO_READ, IOobject::NO_WRITE, false),
        0
    );
    const point first(1, 2, 3);
    const point second(4, 5, 6);
    points.append(first);
    points.append(second);

    // Paint the spare storage so the prior capacity-sized copy is safe
    // to exercise and will be detected even if its values look plausible.
    pointField& storage = points;
    if( storage.size() <= points.size() )
    {
        std::cerr << "Fixture must have spare point storage\n";
        return 1;
    }
    for( label i = points.size(); i < storage.size(); ++i )
        storage[i] = point(-1, -2, -3);

    const pointField checkpoint = points.snapshot();
    points[0] = point::zero;
    points[1] = point::zero;
    points.append(point(7, 8, 9));
    points = checkpoint;
    if( points.size() != 2 || points[0] != first || points[1] != second )
    {
        std::cerr << "Rollback restored " << points.size()
                  << " points, expected two with their original coordinates\n";
        return 1;
    }

    std::cout << "Rollback restored two live points and their original coordinates\n";
    return 0;
}
