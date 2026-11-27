A wedge (chord 1, span 1, 0.2 thick at the back, a knife edge at the front) turned 17 and 11
degrees against the grid, in a box, cells 0.1; offset layers 1.5 cells thick (6 layers, first
0.012, ratio 1.3) with boundaryLayers/knifeEdgeThickness 0.5.

Why it is here: its nine sharp convex edges are all oblique to the grid, so none gets a fan;
the layers thin towards them instead and the hairs that stand on an edge are bent to leave it
between its two walls. Without the thinning 180 columns (27 % of the layered area) are single
cells without layers, with it 45. Must pass checkMesh.
Made by a small generator script that is not part of the repository (the wedge as a multi-solid
STL in constant/) plus the boundaryLayers block.
