A propeller duct, 0.3 mm thick at its blunt trailing edge in cells of 0.5 mm, crossed by a strut, with layers on both
and the rounds of the retreat made on windows (mesher.env). The layers cannot be kept where the two meet. The first mesh
has two parts of the wall that touch in a point and leaves out a part of the edge. Both must send the mesher back there:
the edge is refined along the whole strip that is thinner than its cells without its layers, and the mesh written must
have neither fault, no wall face off the surface, and pass checkMesh.

The shape check warns of two places in the corner between duct and strut, where the mesh cuts the corner by 1.1 cells.
