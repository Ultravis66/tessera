A cylinder of 5 mm radius and 40 mm length along x in a box of 47 x 30 x 30 mm, cells 1 mm, 0.5 mm at
the cylinder. Its side
is two patches that meet on a circle at x = 0 with no edge between them: "layered" has four
offset layers (first 0.1 mm, ratio 1.3, 0.62 mm in all), "bare" has none. The end caps have none
either and meet the side at a sharp edge; the bare part leaves the box through its face at
x = 12 mm, so its own end is outside. The surface is a geometry.fms of 588 triangles.

Why it is here: layers on one part of a body, ending where their wall goes on without them (a
propeller's blades on a hub without layers). The layers used to roll over that line at their
whole thickness, and a flow solver blew up there. They now thin to nothing before it
(boundaryLayers/taperToBareWall), as they do before the sharp rim at the layered end, and the
last columns, under a tenth of the thickness, are one cell (boundaryLayers/rimOneCellBelow). The
log says "the layered wall goes on as bare".
