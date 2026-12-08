A blade (1.5 mm thick, 7 mm tall, with a round trailing edge) that stands on a floor (patch hub)
and leaves the domain through the flat side plane y = 0 (periodic_1) at 20 degrees: its middle
line starts in that plane and ends 18 mm on, inside the domain (30 x 12 x 12 mm). maxCellSize
0.5 mm, five layers on blade and floor (first 0.05 mm, ratio 1.3, 0.45 mm in all). About 49 400
cells; seven seconds.

Why it is here: a blade of a periodic row that the periodic side cuts stands like this (NASA
Rotor 37: about 19 degrees, with the hub under it). Where blade, floor and plane meet, the corner
between the two layered walls runs out through the plane at a slant, and a wall face with feet
on both walls ran straight across it. Release 2.0.0 leaves 13 wall faces with their centre more
than 0.1 mm off the walls on the flow side, 8 of them at that point (up to 0.48 mm, a wall
point 0.55 mm off), and 3 on the solid side.
With boundaryLayers/cornerCells (on) such a face follows the corner, and the volume under it is
a cell of its own. Next to a flat boundary three more things are needed, and this case has each:
- The corner's point under an edge that lies in the flat boundary is the point where the corner
  meets that plane. The corner's nearest point lies inside the domain when the corner crosses
  the plane at a slant, and the end of the corner cell then leaned in from the boundary.
- A piece of the wall face between two feet and the corner whose points lie in one line is no
  face: an edge next to it takes its points (the log reports 2 such pieces).
- A wall face between two corners whose feet stand in one plane with the corner has nothing on
  the walls: it becomes a face inside the mesh (the log reports 1).
The log reports 6 wall faces that follow the edge with a corner cell under them, and none that
stays across the corner. On the side where the blade leans over the flow, 14 hairs stand square
to the wall and 15 closing cells fill the wedge (boundaryLayers/junctionCells).
No wall face has its centre more than 0.1 mm off the walls and no wall point is off the
surface. The mesh must pass checkMesh.
Made by a small generator script that is not part of the repository.
