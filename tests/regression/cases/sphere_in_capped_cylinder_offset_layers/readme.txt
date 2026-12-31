A cylinder of radius 1 from x = -0.6 to 0.6 with flat end caps (patch far, no layers: its side
and its two caps are three parts of the surface, renamed to one patch) and a sphere of radius
0.25 at its centre (patch body, five offset layers 0.038 thick in all). Cut cells, cells of 0.1
and 0.05.

Why it is here: the wall check's measure on a patch that is cut in part and flat in part. The
caps lie in boundary planes of the domain, which the cut takes as planes and leaves out of its
distance field; the side is cut. The wall check measured every point of such a patch against the
cut parts of the surface only, so a point on a cap stood as far off "the surface" as the
cylinder's side or the sphere, whichever was nearer: 2678 of the patch's faces counted off the
surface, the farthest 0.52 m. The 596 of them nearest to the sphere were handed to the layers'
retreat as lumps of wall next to a layered wall, and the layers were thinned to a tenth over the
whole sphere for it: a first cell of 0.5 mm where 5 mm was asked, a stack of 3.6 mm for 38 mm,
a jump of 26 to the cells outside, 321 faces with an interpolation weight under 0.05 and 12 over
70 degrees of non-orthogonality, on a mesh that passes checkMesh and reports its layers as
complete. Now a patch's points are measured against the cut parts and the patch's own parts:
8 faces off the surface (2.9 mm, where the cap's rim is cut at the cylinder's edge), nothing
handed to the retreat, the layers as asked (first cell 5.05 mm, stack 37.9 mm, jump 4.5), 4
faces with a low weight, none over 70 degrees. Found on a propeller in a cylindrical rotor
region whose shaft ends inside it: all 8448 cap faces counted off, six rounds of retreat round
both shaft ends, and layer cells thin enough to stop the flow solver.
Made with tests/robustness/cases.py: cylinder((-0.6, 0, 0), (0.6, 0, 0), 1.0, 72), its triangles
with all points at x = -0.6 or all at x = 0.6 written as solids capA and capB and the rest as
side, and sphere((0, 0, 0), 0.25, 32) as body.
