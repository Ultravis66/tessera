The geometry of blade_on_hub_seam (a plate 40 x 4 mm, 25 mm tall, standing on the floor of a
box; the floor's hole under it has four points of its own, 0.02 mm inside the blade's foot)
with cut cells and three sheet layers by the constraint planner on blade and floor.

Why it is here: the floor is a flat boundary that is cut exactly by its plane, and the
blade's four upright edges end in that plane. In the cell where such an edge ends, the cut
face had the edge's point on the grid face above and none below (the surface stops inside
the cell), so it was not divided along the edge, and the clip by the plane ended it on one
straight line across the corner: a wall face folded round the edge that overhangs the floor
at its foot (132 degrees between it and the floor). The layer sheet on blade and floor stood
on that face: 28 of its cells stayed inside out, and the mesh failed 4 checks (faces without
area, faces at 140 degrees, inverted pyramids) with 13 650 cells. The same happened with a
floor stitched to the blade's foot, point for point.

The sharp edge is now followed from its point on the face down to the plane; the point
where it arrives is put into the face's edge in the plane and into the floor's face, and
the wall face is divided along the edge. The log reports "3 wall faces divided along a
sharp edge of the wall down to where it ends on an exactly cut flat boundary (0 left
whole)", no cell of the layer sheet is inside out ("PREREFBL Q0: negVol=0"), and the mesh
passes in one pass. This is done only where the flat boundary itself gets sheet layers, as
the floor does here. Must pass checkMesh.
