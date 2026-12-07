A plate 0.03 thick, turned off the grid, in a box of cells 0.1, read from an STL, with three
offset layers (a stack of 0.016) on the plate. About 59 000 cells; two seconds.

Why it is here: the refinement of thin parts (cutCell/thinPartCells) measured only patches of
type wall, and an STL carries no types, so on a surface read from one nothing was refined.
The plate with its layers is 0.062 thick, under a cell: without the refinement the mesh passes
checkMesh with the plate's area 29.6 % short and 42 % of it tilted more than 30 degrees. A
patch that gets offset layers now counts as a wall: the plate is refined by two levels, its
area is within 0.5 % and 0.5 % of it is tilted. The mesh must pass checkMesh.
