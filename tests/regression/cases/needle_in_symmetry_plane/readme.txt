A spike (a tetrahedron 0.6 long, 0.24 wide and 0.12 high) with its base in the symmetry plane
y = 0 of a box of 1.2 x 0.5 x 1, its tip at (0.3 0 0). The surface is an .fms file with feature
edges where it turns by more than 30 degrees, as the GUI exports one, so the mesher makes a
patch of every part they enclose (10 patches). maxCellSize 0.05, 0.0125 at the spike, four
offset layers on it (first 0.001, ratio 1.3). About 24 700 cells; four seconds.

Why it is here: one triangle of the symmetry plane is a needle along the edge where the plane
meets the spike, 0.037 long and 7e-9 wide, between the points 2 % and 8 % of the way from the
tip along one edge. Its third point lies 1e-9 inside the spike's base and 7e-9 below the plane,
so the needle's normal stands 82 degrees off the plane's and the feature edges make it a patch
of its own. A plane cut 1e-6 m off a fuselage's root left such needles in the far field's cap
(CRM-HL, 5.2 % model: 2 mm long, 2e-8 m wide, a point 8.5e-8 m off the plane).
A flat boundary is cut by its plane and takes no part in the distance field, but the needle is
not flat with it and stayed in. It lies on the flow's side of the edge by its width, so it was
the nearest triangle of every grid point beside that stretch of the edge, and their side went
by its normal: inside the body. The mesher before this case ends with "THE WALL OF THIS MESH IS
DAMAGED" after 37 meshes, with wall faces up to 83 cells off the spike. On the CRM-HL one grid
point 24 mm behind the tail tip came out inside the fuselage once the cells there were 4 mm,
and no round of repairs could mend the pocket round it.
A patch of needle triangles (none wider than 1e-4 of its length) that lies in the plane of an
exactly cut flat boundary with every point (to 1e-6 of the surface's size) belongs to that
plane: the log reports 1 such patch. The mesh must pass checkMesh and end without a damaged wall face (the tip of the spike
takes three meshes: the layers are thinned towards it and the cells refined there).
Made by a small generator script that is not part of the repository.
