A sphere of 5 mm radius with offset layers hangs through a flat inlet plane, most of it inside
the domain: it meets the plane at 10 degrees all round a circle, leaning over the flow. The
cap of a second sphere reaches in through the outlet: there the wall leans away from the flow
(170 degrees). Box 14 x 12 x 12 mm, cells 0.5 mm, four layers on the spheres (first 0.05 mm,
ratio 1.3, 0.31 mm in all). The surface is a geometry.fms of 3 560 triangles. About 21 600
cells; one second.

Why it is here: the closing cells at a shallow junction (see shallow_junction_flat_wall) over a
curved wall, at every direction to the grid. Between a hair's foot and the line where wall and
plane meet the wall is curved: one flat wall face from the feet to that line stands 0.09 of
the layers' thickness inside the sphere, more than a closing cell's wall face may stand off
the wall, and every hair went back into the plane. The wall face is now divided along the wall
(up to three pieces, their corners on the wall), and the cell's faces at the hairs follow it:
the log reports 32 hairs standing square and 32 closing cells, none sent back. No wall point is
more than 0.1 mm off the wall (release 2.0.0: 57 points 0.3 mm off in 4 places, round the cap
at the outlet). The mesh must pass checkMesh.
Made by a small generator script that is not part of the repository.
