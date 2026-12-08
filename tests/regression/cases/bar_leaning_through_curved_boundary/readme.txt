A spherical domain of radius 1 (patch far, no layers) and a bar of radius 0.15 with flat ends
(patch body, five offset layers) from (0.5, 0.1, 0) to (1.2, 0.6, 0): the bar leaves the domain
through the sphere, leaning 12 degrees from the sphere's normal there, and the two surfaces are
left as they are, not trimmed against each other. Cut cells, cells of 0.0896 and 0.0448, layers
0.0045 first, ratio 1.2 (0.033 in all).

Why it is here: the bar's layers run into a wall without layers (the far field) on a line that
is no edge of the surface. Release 2.0.0 and the build before the twelfth round of
docs/design/layer_fallbacks.md ended them there in a ramp as high as they are. The build before:
112 boundary faces with a point off the surface, the farthest 31 mm, and 44 that lie on the
surface but reach from one patch onto the other (release 2.0.0: 53 and 28 faces with their
centre more than 2 mm off the surface, a point 33 mm off). Now the points of the layers' outer
edge that lie on the far field keep their hairs in it (log: "36 points of the layers' outer edge
lie on a wall without layers that the layered wall runs into (a concave junction)"), and the cut
puts the points where the outer edge meets the far field on the line where the two meet: "2
junction points taken on the line where the two meet although it passes outside the grid face
there ..., 2 made one point with another of the same cell ..., 4 found again inside their grid
face (two of one cell, outside their faces across the edge the two share, had passed each
other)". Of the twelve variants of that round this one takes every part of it, and the last is
in no other regression case. No boundary face has a point off the surface or reaches from one
patch onto the other (wall check in the log); the boundary audit's largest distance of a
boundary face from the surface is 7.2 mm on the bar and 2.6 mm on the far field (release 2.0.0:
33 and 22 mm, the build before: 16 and 32 mm).
The fluid volume is 4.123136 (the domain as triangulated, 4.158971, less the ideal bar inside
it, 0.035835) and the bar's wetted area 0.542892 (the ideal cylinder inside the sphere, with its
inner end): the mesh has 4.120071 and 0.534671 (-0.07 % and -1.5 %; the bar as triangulated
has 0.16 % less side area, and the corner at the line where the two surfaces cross is rounded at
the cell size), 27 014 cells, 1 face over 70 degrees, and passes checkMesh.
Made with tests/robustness/cases.py: sphere((0, 0, 0), 1.0, 48) and
cylinder((0.5, 0.1, 0), (1.2, 0.6, 0), 0.15).
