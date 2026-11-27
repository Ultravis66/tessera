The inside of a cylinder (radius 0.35, length 0.5, 128 segments), all one patch, meshed with
cut cells of 0.05 refined to 0.025 at the surface. About 7 800 cells; under a second. It is the
turning region of the sliding-mesh test (tests/solver/sliding_mesh), without a body in it.

Why it is here: the two flat ends are cut exactly by their planes, and the curved wall meets
them in a rim. No other regression case has a curved wall that ends at an exactly cut flat
boundary. The points the clip makes on the rim lie where the plane crosses an edge of a cut
face, on chords of the wall: up to 1.2 mm inside the cylinder. They are put onto the rim
itself (the surface's edges in the plane); the log line "points where a wall meets an exactly
cut flat boundary put onto the wall's edge" counts 48 of them. The end disc's area is then
0.069 % under the surface's instead of 0.079 %, and none of its points lies outside the rim.
