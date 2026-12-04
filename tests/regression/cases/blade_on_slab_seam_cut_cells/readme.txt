A blade (a plate 40 x 4 mm, 18 mm tall, open at the bottom) standing on a slab (patch hub,
60 x 36 x 6 mm) inside a box. The two are surfaces made separately and never stitched: the
slab's top face has a hole under the blade whose rim, four points of its own, lies 0.1 mm
inside the blade's footprint, and no edge of the slab matches the blade's twelve bottom rim
edges. Slab and blade are turned 8 degrees about y and 5 about x, so that grid points lie at
every height above the slab's top face. Cut cells, 4 mm cells (2 mm at blade and slab), no
layers.

Why it is here: a grid point inside the blade, just above the slab's top face, is nearer the
rim of the slab's hole than any wall of the blade. The rim is an open seam (edges that one
triangle uses), where the side used to be taken from the seam's triangle: the slab's top
face says "above me is the domain", so those points came out in the flow and cells were
made inside the blade (on NASA Rotor 37 sixty cells in the blade root, which no repair could
bring under skewness 4). Such points now take their side from the winding number of the whole
surface. The log reports 51 grid points at an open seam and 8 of them on the other side than
the seam's triangle gave; with CFMESH_SEAM_WINDING=0 (the old rule) the mesh has ten cells,
45 cubic mm, in the foot of the blade. Exact volume of the domain: 2.8416e-4 m3. Must pass
checkMesh. Made by a small generator script that is not part of the repository.
