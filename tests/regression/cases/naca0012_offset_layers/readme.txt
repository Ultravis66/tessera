NACA 0012 turned 8 degrees in a thin slab (0.1 chords), offset layers on both sides
(8 layers, first cell 0.4 mm, ratio 1.3), surface cells chord/128. About 115 000 cells; 20 s on one thread.

Why it is here: the cut-cell repair once left cells of three faces on this mesh (checkMesh:
"illegal cells") where the layers meet the flat side plane. The side triangles of a flat
pyramid split were combined pair by pair. The mesh must pass checkMesh.
Made by work-in-progress script naca_repro.py: geom.naca4(0.12, 160, 1.0, 8.0) in
geom.slab_with_body([-0.5, -0.5, 0], [1.5, 0.5, 0.1], ...).
