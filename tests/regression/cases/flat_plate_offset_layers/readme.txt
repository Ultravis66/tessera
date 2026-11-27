Flat plate (1.2 long, 0.08 wide) on the floor of a box, with a slip run-in floor (0.2 long) ahead
of it in the same plane. Offset layers on the plate (14 layers, first cell 0.15 mm, ratio 1.2),
surface cells 2.5 mm. About 250 000 cells; 10 s on four threads.

Why it is here: the layers end at the plate's leading edge, over a floor that lies in the plate's
plane. Their rounded front end has to stand on that floor. When it stood on the leading edge
instead, changes elsewhere in the layer code (evening out the columns' feet, convex cap faces)
left cells there that the repair could not remove, and the mesh failed checkMesh on skew faces
while every other regression case still passed. The mesh must pass checkMesh in one attempt.
