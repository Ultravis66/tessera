The inside of a cylinder (radius 0.35, length 0.5, 128 segments), meshed with cut cells of 0.05 refined
to 0.025 at the wall: the curved wall is one patch and each flat end a patch of its own, and the points
of the two rims are up to 1e-6 off their end's plane (make_surface.py writes the surface; a surface from
a CAD export is like that). About 7 800 cells; under a second.

Why it is here: the flat ends are cut exactly by their planes, and the points the cut makes where the
wall meets an end are put onto the wall's rim (see cylinder_rim_cut_cells). The rim of this surface is
not exactly in the plane. Until 2026-11-26 the moved points left the plane with it, and every face of
the flat end that uses such a point was then given to the wall: the ends lost the ring of faces next to
the wall. On NASA Rotor 37 with cut cells that was 7 % of each periodic side, labelled hub, casing or
blade (checkMesh passes such a mesh; the periodic sides no longer covered each other). The moved points
now go to the rim's place in the plane.

What to look at: the areas of endA and endB in the golden file are those of the discs (pi 0.35^2 =
0.3848, less the 128-gon's 0.04 %), and the wall's is the cylinder's. Before the fix the ends lost
about a quarter of their area to the wall.
