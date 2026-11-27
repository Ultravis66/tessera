A sphere (diameter 1) in a box 20 x 10 x 10 with the box faces as patches inlet, outlet and
side (the four long faces as one patch); cells 0.5, 0.0625 on the sphere, three layers of the
default method on the sphere. The snapped mesher (no cut cells). About 22 600 cells; a second.

Why it is here: the corners of the box. The template mesh ends one cell in from the box, and
its corner points have to be moved to the box's corners. For a while every mesh corner of three
or more patches was left where it was (a guard for blade junctions), and each corner of the box
was cut off by a tilted face: the inlet 1.85 % short of its area, points up to a cell off its
plane. A corner whose patches are all planes is now moved to the point where the planes meet.
With that every side of the box is exactly flat (tools/summary/planarity.py: no point off its
plane, no tilted face) and has its exact area. The only other regression case with such
corners is asmoOctree.
