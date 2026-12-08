A sphere (radius 0.3, 528 triangles) centred at (0.9 0.9 0) in a box from -1 to 1. It sticks out
through the boundaries xmax and ymax and through the edge between them, and the surfaces are
left as they are, not trimmed against each other. maxCellSize 0.1, boundaryCellSize 0.05, cut
cells, five offset layers on the sphere (first 0.005, ratio 1.2). About 30 000 cells; two
seconds.

Why it is here: a flat boundary is cut exactly by its plane and kept out of the distance field
only with the whole surface on one side of the plane. A body through the boundary puts the
surface on both sides. The boundary then went into the distance field like a wall, and the side
of a grid point by its nearest triangle is wrong on both sides of it: cells inside the body
along the boundary, and cells past the boundary round the body's part out there. Release 2.0.0
meshes this case with 4.2 times the sphere's wetted area (2.090 for 0.492), 166 faces over 70
degrees of non-orthogonality and the largest 86.7, on a mesh that passes checkMesh.
Such a boundary is now cut by its plane as well, where it is plain that the other piece is a
closed body through it (cutSurfaceData.H, bodiesThrough), and the body is oriented by its own
volume: the octree takes the inside of a body that crosses the boundary for flow, and the vote
that orients a piece by the octree came out the wrong way for a sphere over an edge (2 228 votes
to 2 322; walls 0.5 m from the sphere).

The log says "6 flat boundaries are cut exactly by their plane (2 of them with closed bodies
sticking out through them ...)" and "(1 closed bodies that stick out through a flat boundary
face out of themselves ...)". The exact fluid volume is 7.938727 and the sphere's wetted area
0.492044 (tests/robustness/cases.py, sphere_within_planes): the mesh has 7.940397 and 0.48484
(+0.02 % and -1.5 %; the sphere is a polyhedron of 528 triangles), no boundary face with a
point off the surface, and passes checkMesh.
Made by tests/robustness/cases.py (the case body_through_edge) with coarser cells.
