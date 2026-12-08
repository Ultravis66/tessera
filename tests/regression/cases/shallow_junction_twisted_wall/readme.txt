A twisted wall with offset layers between four flat side planes (inlet and outlet 8 mm apart,
periodic_1 and periodic_2 12 mm apart). Its slope across grows along the inlet from 0.8 to 4:
it meets the inlet at 51 degrees at one end and at 14 degrees at the other, leaning over the
flow, and it meets periodic_1 at a shallow angle too near the outlet. Cells 1 mm, four layers
on the wall (first 0.05 mm, ratio 1.3, 0.31 mm in all). About 30 800 cells; one second.

Why it is here: the closing cells at a shallow junction (see shallow_junction_flat_wall) where
the angle changes along the line. Above boundaryLayers/maxLayerSkewAngle (45 degrees) the hairs
stay in the plane, below it they stand square to the wall, and where the two kinds meet the
row of closing cells ends in a cell that closes in a point; the same at the corner where the
wall runs from the inlet into periodic_1. The log reports 32 hairs standing square, 34 closing
cells (26 on the inlet, 8 on periodic_1) and 2 hairs kept in the plane because their closing
cell would not be valid. No wall point is more than 0.1 mm off the wall (release 2.0.0: 25
points up to 0.31 mm off in 6 places, and 47 columns made as one cell where there are now 25).
The mesh must pass checkMesh.
Made by a small generator script that is not part of the repository.
