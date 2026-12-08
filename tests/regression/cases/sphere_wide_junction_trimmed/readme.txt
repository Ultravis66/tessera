A spherical domain of radius 1 (patch far, no layers) and a sphere of radius 0.3 with its
centre 1.1 from the domain's (patch body, five offset layers 0.033 thick in all), the two
surfaces trimmed against each other: the sphere ends at the domain's boundary and the domain's
boundary has a hole where the sphere stands in it. On the flow side the far field meets the
sphere at 101 degrees. Cut cells, cells of 0.0896 and 0.0448.

Why it is here: an open edge of a layered wall taken for a sharp convex edge (the fourteenth
round of docs/design/layer_fallbacks.md). The layers thin to nothing before a rim, an edge where
the layered wall ends and the bare wall beside it falls away behind it
(boundaryLayers/rimClearCells). The trim edges of the sphere were tested against the nearest bare
triangle alone, and along this ring the trimmed far field goes on a little under the sphere's
edge: pieces of it lie in the solid, facing out of the flow, as near to the edge as the far field
beside the sphere, which faces the flow. Taken with such a piece, six trim edges
were rims and the layers thinned to nothing beside them: 32 boundary faces with a point off the
surface, the farthest 1.7 mm, after two rounds of the retreat, and the layers covering 88.9
percent of the sphere's wall (release 2.0.0: 72 faces, 33 mm, 79.9 percent). An edge is now a
rim only if it is one with every bare triangle as near (the log: "6 open edges of a layered wall
look like a sharp convex edge with the bare wall nearest to them but meet another bare wall there
as closely that they do not ...: not taken for a rim"): no boundary face has a point off the
surface, no round is needed, and the layers cover 97.8 percent. 4 faces over 70 degrees of
non-orthogonality, and the mesh passes checkMesh. The same geometry without layers has 37 faces
off, up to 14 mm.
Made with tests/robustness/cases.py: sphere((0, 0, 0), 1.0, 48) and sphere((1.1, 0, 0), 0.3),
trimmed with tools/preprocess/surface.py (op_boolean subtract of the sphere from the far field).
