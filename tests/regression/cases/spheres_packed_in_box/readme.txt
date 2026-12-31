27 spheres of radius 0.49 packed in a box of side 3, gaps of 0.02, cells of 0.1, no layers.
More grid points near the spheres lie inside them than outside, and the octree takes the inside of a
closed body for flow: by the votes alone all 27 spheres were turned inwards and their insides meshed.
Each must face out of itself (cutDistanceField.H, nestedBody).
