A box 1 x 1 x 0.25 given as ONE patch, turned 17 and 11 degrees off the grid, in a cube of
fluid; cells 0.1 (the box is 2.5 cells thick). Cut cells, no boundary layers, with
cutCell/recoverSharpEdges (and cutThinParts) on. About 9 000 cells; under a second.

Why it is here: no other regression case has a sharp edge inside one patch. Without
recoverSharpEdges every edge of the box is chamfered one cell wide: 11 % of its area tilted
more than 30 degrees and the area 8.3 % short. With it the box is exact (0 % tilted, area
within 0.01 %, edges within 1e-7), and no cell is absorbed. The case exercises the cut lines
followed along the triangles, the cut faces split along the sharp edges and at the box's
corner points, and the cells split in two along an edge. The mesh must pass checkMesh.
