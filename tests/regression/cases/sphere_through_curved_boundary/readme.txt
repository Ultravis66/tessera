A spherical domain of radius 1 (patch far, no layers) and a sphere of radius 0.3 with its
centre 0.9 from the domain's (patch body, five offset layers): the sphere sticks out through
the domain's boundary, and the two surfaces are left as they are, not trimmed against each
other. Cut cells, cells of 0.1 and 0.05.

Why it is here: the side of a grid point goes by its nearest triangle. Where a closed body
crosses the piece of the surface that encloses the domain, that is wrong on both sides of the
enclosing piece: past it, a point next to the body is called "in the flow" by the body, and
inside the body a point next to the enclosing piece is called so by that piece. And the octree
takes the inside of such a body for flow, so the vote that orients each piece by the octree
turned this sphere inside out. Release 2.0.0 meshes this case with 1.32 times the sphere's
wetted area (0.887 for 0.670) and 17 faces over 70 degrees of non-orthogonality, on a mesh that
passes checkMesh; without the layers it has 2.5 % too much volume (robustness case
body_through_curved_boundary).
Such a body is now found (cutDistanceField.H: a closed piece with part of its surface inside
the enclosing piece and part outside, the enclosing piece holding at least twice the share of
the body's surface that the body holds of its), oriented by its own volume, and a grid point
next to it that lies past the enclosing piece is not in the flow, nor one next to the enclosing
piece that lies inside the body (the winding number of the one piece). A flat boundary that is
cut by its plane needs none of this: sphere_through_two_boundaries.

The log says "1 closed bodies stick out through the closed piece of the surface that encloses
the domain (0 of them through flat boundaries that are cut by their plane) ...". The exact
fluid volume is 3.992362 (the domain as triangulated, 4.070552, less the lens of the two
spheres) and the sphere's wetted area 0.670206: the mesh has 3.992579 and 0.64048 (+0.005 % and
-4.4 %; the sphere as triangulated has 1.4 % less area than the true one), 4 faces over 70
degrees, and passes checkMesh. (Without layers, in the robustness case, the sphere's area is
2.7 % short.) The layers end at the ring where the two surfaces cross, which is no edge of the
surface: their outer edge runs into the domain's wall there, and their hairs are kept in that
wall, down to the ring (the log: "57 points of the layers' outer edge lie on a wall without
layers that the layered wall runs into"; and "11 junction points taken on the line where the two
meet although it passes outside the grid face there", "1 made one point with another of the
same cell"). No boundary face has a point off the surface. Before, the layers ended at the ring
in a ramp of their own height (0.037): 126 boundary faces had a point off the surface, the
farthest 29 mm, and the sphere's area was 6.9 % short.
Made with tests/robustness/cases.py: sphere((0, 0, 0), 1.0, 24) and sphere((0.9, 0, 0), 0.3, 24).
