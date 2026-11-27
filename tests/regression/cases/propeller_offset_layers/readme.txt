Marine propeller in a box, offset layers: 8 layers, first cell 0.2 mm, ratio 1.3, wall cells 6.25 mm.

Guards against open cells. Before 2026-11-21 the cut-cell repair step "pyramid split behind a
wall face" chose the direction of each new triangle by a geometric test; on a twisted wall face
one triangle came out the wrong way round and checkMesh reported two open cells (the mesher
itself said nothing). The direction now comes from the point order of the wall face, and the
repair reports any open cell it leaves.

Geometry: the propeller of tests/validation/data/propeller_surface.npz in the box of the
propeller validation case, without the refinement boxes (about 540,000 cells).
