NACA 0012 wing, chord 1 and span 1.2, square flat tips, in a far-field box; offset layers on
the upper, lower and tip walls (12 layers, 40 mm in all, first cell 0.4 mm), surface cells
40 mm down to 8 mm at the trailing edge, boundaryLayers/retreatFromFailedColumns 0. About
184 000 cells; 19 s on one thread.

Why it is here: where the sharp trailing edge, with its fan of wedge columns, ends at a flat
tip, the faces round the corner had their feet put into one point beside the edge (2.1.0):
the wedges next to them were left with feet off the edge, had no column or were absorbed by
the final repair, and the wall stood off the surface by up to 8 mm at both tips (86 faces
of the wall check, 3 places). The mesh must have no face of the wall check off the surface.
