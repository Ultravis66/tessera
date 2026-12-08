A blade (a plate 20 x 2 mm, 12.5 mm from the floor to its square top, turned 20 degrees against
the grid) that leans over a floor (patch hub): it meets the floor at 40 degrees on one long side
and at 140 on the other. Blade and floor are made separately, as in blade_on_hub_seam: the floor
has a hole under the blade with four rim points of its own, 0.02 mm inside the blade's
footprint, and the blade's open bottom rim has twelve others. Cells 2 mm (0.5 mm at the blade),
four layers on blade and floor (first 0.05 mm, ratio 1.3, 0.31 mm in all). About 41 100 cells;
seven seconds.

Why it is here: a blade that passes through a casing at a slant meets it like this (NASA Rotor
37 with the blades through the casing: about 40 degrees on one side). In a corner sharper than
about 50 degrees the two feet of a wall face that runs across the corner stand closer to each
other than to the corner, and no corner cell was made: the corner had to lie within the edge's
own length of its middle. Release 2.0.0 leaves 71 wall faces with their centre more than 0.1 mm
off the walls on the flow side, 63 of them across the junction of blade and floor (up to
0.47 mm).
The corner may now lie up to four lengths off, if the lines from it to both feet lie on the
walls and the feet stand on the corner's two walls (one on each side of the plane midway
between them). Corner cells in so sharp a corner are small and skewed: one that is valid
neither alone nor as part of its column's cell becomes one cell with the corner cell next to
it. The log reports 63 wall faces that follow the edge (62 with a corner cell under them, 1
with the corner as part of the column's cell), 3 corner cells that are one cell with their
neighbour, 2 pieces without width, and 5 faces that stay across the corner (2 have not two
points on the corner, 3 whose cell would not be valid).
Two wall faces have their centre more than 0.1 mm off the walls (0.14 and 0.15 mm, one at each
end of the blade); no wall point is off the surface. The mesh must pass checkMesh.
Made by a small generator script that is not part of the repository.
