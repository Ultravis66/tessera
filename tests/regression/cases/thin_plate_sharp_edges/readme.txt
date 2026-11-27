A plate 1 x 1 x 0.03 given as one patch, turned 17 and 11 degrees off the grid, in a cube of
fluid; cells 0.1 (the plate is 0.3 cells thick), thin-part refinement off. Cut cells, no
boundary layers, with cutCell/cutThinParts and recoverSharpEdges on. About 9 300 cells;
under a second.

Why it is here: the plate lies between grid points that are all in the fluid, so the
distance field does not see it. Without the two settings it keeps 24 % of its area. With
cutThinParts alone 84 % (the rim, where the plate ends inside a cell, is lost); with both
the area is within 0.5 % and 1.2 % of it is tilted more than 30 degrees. The case exercises
the grid edges cut twice, the faces cut in two by the plate, and the rim recovered as two
sharp edges 0.3 of a cell apart. The mesh must pass checkMesh.
