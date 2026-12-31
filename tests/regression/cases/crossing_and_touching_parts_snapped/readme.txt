A box that sticks out through the outer wall, and a second box that lies with its largest side flat against the first one. Snapped.

Why it is here: Crossing parts are cut along their line, and what does not bound the domain is left out. Each part was asked only at its
largest triangle whether the flow is on one side of it. Here that triangle lies against the other box, so the whole second box (62.5 of
9,146 m3) was left out, at every cell size, and checkMesh passed (December 2026, found by the shape check). A part that no cut runs
through is asked at its other triangles too now. Not the pieces of a part that is cut: asked like that they no longer closed along
the cut, and the parts stayed as they were (seen in five random shapes).
Must pass checkMesh with a volume of 9,084 m3 (cut cells) within 0.1 %, the patch "turned" in the mesh, and no place in the shape check.
