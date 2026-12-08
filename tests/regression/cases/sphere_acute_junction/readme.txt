A spherical domain of radius 1 (patch far, no layers) and a sphere of radius 0.3 with its
centre 0.8 from the domain's (patch body, five offset layers 0.033 thick in all): the sphere
sticks out through the domain's boundary, the two surfaces left as they are, not trimmed against
each other. On the flow side the far field meets the sphere at 41 degrees. Cut cells, cells of
0.0896 and 0.0448.

Why it is here: the layers' end at an acute junction (the fourteenth round of
docs/design/layer_fallbacks.md). The layers' outer edge runs into the far field all round the
ring where the two surfaces cross, and a point of it there keeps its hair in the far field, down
to the ring. Two rules refused that here. The far field faces the sphere across the narrowing
wedge of flow between them, so the rule for walls that face each other across a gap took every
such point for one across a gap, its own foot; and a hair that lies in the far field leans from
the sphere's normal by as much as the two walls are from square, 49 degrees, where only
boundaryLayers/maxLayerSkewAngle (45) was allowed. The columns round the ring had no height, and
their wall faces stood off the surface as a ramp: 241 boundary faces with a point off the surface,
the farthest 7.4 mm, after four rounds of the retreat (release 2.0.0: 1308 faces, 74 mm). Now the
two walls are found to meet below each point (the log: "48 points of the layers' outer edge lie on
a wall without layers that the layered wall runs into ... (48 of them on a wall the layers keep
clear of elsewhere, across a gap: the two walls meet below them)"), a hair may lean up to 80
degrees, and no boundary face has a point off the surface, after one round. The layers cover 97.7
percent of the sphere's wall (97.9 before, 71.2 in release 2.0.0); 6 faces over 70 degrees of
non-orthogonality, and the mesh passes checkMesh. The same geometry without layers has 93 faces
off, up to 18 mm (the cut alone at the tip of the wedge).
Made with tests/robustness/cases.py: sphere((0, 0, 0), 1.0, 48) and sphere((0.8, 0, 0), 0.3).
