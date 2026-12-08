A flat wall with offset layers that leaves the domain through two flat side planes (inlet and
outlet, 8 mm apart) at 20 degrees, the line where it meets each plane oblique to the grid.
Cells 1 mm, four layers on the wall (first 0.05 mm, ratio 1.3, 0.31 mm in all). At the inlet
the wall leans over the flow: the corner between wall and plane is 20 degrees wide. At the
outlet it leans away (160 degrees). About 26 800 cells; one second.

Why it is here: a blade that leaves through a periodic side at a shallow angle meets the plane
like this (NASA Rotor 37: 18.9 degrees). A hair of the layers kept in the plane runs from the
layers' outer edge to the line where wall and plane meet: 2.9 layer thicknesses long and 70
degrees off the wall's normal, at any thickness. Two things went wrong there.
The foot of such a hair was found by going to and fro between the wall and the plane, which
closes in by the square of the cosine of the angle with each turn. At 20 degrees the twelve
turns left the foot in the plane but off the wall, and the wall face of every column at that
hair stood off the wall with it (release 2.0.0 on this case: 21 wall points up to 0.35 mm off
the wall in 4 places, on a mesh that passes checkMesh). The feet now go onto the line where
the two meet: the log reports 26 such feet.
And a column at a hair that leans 70 degrees gets no layers: it is made as one cell (32 of
them in release 2.0.0). Where the hair in the plane would lean more than
boundaryLayers/maxLayerSkewAngle it now stands square to the wall like every other, and one
closing cell per face fills the wedge between the column's side, the plane and the wall
(boundaryLayers/junctionCells): the log reports 23 hairs standing square and 24 closing cells,
and one hair kept in the plane because its closing cell would not be valid.
No wall point is more than 0.1 mm off the wall. The mesh must pass checkMesh.
Made by a small generator script that is not part of the repository.
