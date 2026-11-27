NACA 0012 turned 8 degrees in a thin slab (0.1 chords) with the standard blunt trailing edge
(0.25 % of the chord thick, closed by a flat base), offset layers on both sides (8 layers,
first cell 0.4 mm, ratio 1.3: a stack of 9.5 mm against a base of 2.5 mm).

Why it is here: the base has two sharp convex edges side by side, each along the grid (z).
Each gets a fan of wedge columns (boundaryLayers/knifeEdgeFans), and the faces of the layers'
outer edge behind the base are crossed by the rays of both. Without fans 52 columns here were
made as single cells without layers; with them 1 (a sliver at the nose). Must pass checkMesh.
Geometry: geom.naca4(0.12, 160, 1.0, 8.0, blunt=True) in
geom.slab_with_body([-0.5, -0.5, 0], [1.5, 0.5, 0.1], ...) (tools/validation/geom.py).
