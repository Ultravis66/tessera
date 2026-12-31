NACA 0012, sharp trailing edge in a short section

The unit chord is turned clockwise by four degrees about the midpoint.
The two symmetry planes are 12.5 mm apart. The upper and lower wall
patches meet at a sharp edge. Both have 30 offset layers. A retry
uses knifeEdgePartFraction 1 to recover the failed fan in a bare taper.

The input is derived from the NACA 0012 disk of radius 2.5 m.
The rotation in tests/robustness/cases.py was applied to the entire
disk about (0.5, 0, 0) before scaling the z coordinates uniformly.
All 9264 triangles have positive area and the surface is closed.
Preserve the triangulation near the ends. A rectangular slab with
the same nominal profile may need no retry and misses this path.

A successful run prints knifeEdgePartFraction in the offset layers
log, holds points on the edge and divides grid faces in the taper.
The expected edge extends the full 12.5 mm. No sampled interval
through the solid should be missing, split or reversed.

For independent sections through a written mesh, run from the repo root

python3 -B tests/continuity/solid_continuity.py "$CASE" \
    --out "$OUTPUT" --walls upper lower --frame xyz --turn 4 \
    --origin .5 0 0 --sections 200 --rays 500 --airfoil
