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
into the corner. The corner stays cut off within 2.5 layer thicknesses and a cell of the blade's
upright edges, as at every concave edge that runs into a sharp convex one. Must pass checkMesh.
Made by a small generator script that is not part of the repository.
