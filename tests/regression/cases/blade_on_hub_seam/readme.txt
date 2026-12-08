A blade (a plate 40 x 4 mm, 25 mm tall, turned 20 degrees against the grid) standing on a floor
(patch hub) whose triangles do not match the blade's: the floor has a hole under the blade with
four rim points of its own, 0.02 mm inside the blade's footprint, and the blade's open bottom
rim has twelve others. Cells 4 mm (2 mm at the blade), offset layers of 4 cells (first 0.1 mm,
ratio 1.3, 0.62 mm in all) on blade and floor.

Why it is here: surfaces made separately and never stitched together meet like this (the blade
root of NASA Rotor 37). No edge of the triangulation joins the two walls, so the concave corner
between them was not seen and the layers' outer edge cut it off: the mesh's wall stood up to a
layer thickness off the surface all along the blade's foot. With boundaryLayers/concaveSeamReach
(0.3, on) the blade's open rim is taken for a concave edge: the log reports 12 seam edges and 35
outer-edge faces divided there, and along the blade's long sides the layers of both walls run
into the corner. Within 2.5 layer thicknesses and a cell of the blade's upright edges the outer
edge is not divided, as at every concave edge that runs into a sharp convex one, and the wall
faces there ran straight across the corner. With boundaryLayers/cornerCells (on) the corner
under each of them is a cell of its own: the log reports 24 wall faces that follow the edge now
and 1 that stays across the corner (wall faces across the junction with their centre more than
0.1 mm off the surface: 2, where release 2.0.0 has 32). The floor's layers end at the box's
sides, which have none, in the sides' own planes (the log: "50 points of the layers' outer edge
lie on a wall without layers ... their hairs are kept in that wall"); before, they ended there in
a ramp as high as they are (52 floor faces rising 0.62 mm up the sides, as in release 2.0.0), and
the sides had 1.2 % too little area. At the box's four corners, where the floor meets a side and
the inlet or outlet, the floor's corner column has its hair along the box's corner line, down to
the floor (the log: "4 points of the layers' outer edge lie in a flat boundary and on a wall
without layers that is not one plane"), and the mesh reaches each corner. Before, that hair had
no length (the log's "4 points ... each is its own foot"): the column's layers ended in one point
0.9 to 1.6 mm up the corner line, and the floor's faces rose to it, up to 0.94 mm off the floor
(release 2.0.0 cuts those corners off up to 2.3 mm). Must pass checkMesh.
Made by a small generator script that is not part of the repository.
