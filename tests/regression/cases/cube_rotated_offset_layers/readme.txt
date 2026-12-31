A cube of side 0.6 turned 45 degrees about y and 36 about z, so that every face and edge is
oblique to the grid, in a box of cells 0.0866 (0.0433 at the boundary), with five offset layers
on the cube. About 52 000 cells; two seconds. The same case as cube_rotated in the robustness
suite (tests/robustness/cases.py), path cut_layers.

Why it is here: the cube's edges are sharp and slant through the grid, so they get no fan. A
column of the layers in front of such an edge, with neither layers nor one valid cell under it
and no neighbour to join, now stands on the edge (cutLayerColumns: endOnKnifeEdge) instead of
leaving a sliver of wall beside it for the final repair to remove; its feet become points of the
edge line, as a fan's feet are, so that the faces on both sides of the edge divide it the same
way. One column does that here (log: "1 cells without layers that no neighbour helped, in front
of a sharp convex edge, stand on the edge"). The mesh must pass checkMesh, and
checkMesh -allTopology must find no open cell.
