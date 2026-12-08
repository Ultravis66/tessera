The geometry of bar_leaning_through_curved_boundary: a spherical domain of radius 1 (patch far, no
layers) and a bar of radius 0.15 with flat ends (patch body) from (0.5, 0.1, 0) to (1.2, 0.6, 0),
which leaves the domain through the sphere 12 degrees from the sphere's normal there, the two
surfaces left as they are, not trimmed against each other. Cut cells, cells of 0.0896 and 0.0448.
Here the bar has 12 offset layers from 0.00224 at ratio 1.2 (0.089 in all, two cells of 0.0448),
as a user set them on their own bar (12 layers, a first layer a twentieth of the boundary cell).

Why it is here: the retreat of boundaryLayers/retreatClear (the thirteenth round of
docs/design/layer_fallbacks.md). A stack two cells thick fails round the ring where the bar
leaves the far field. The retreat before thinned the layers to a tenth there and stopped after two
rounds, with lumps lower than 0.15 of the layers left: 82 boundary faces with a point off the
surface, the farthest 45 mm (release 2.0.0: 101 faces, 37 mm). Now the first pass cannot keep
the layers at 2 places (38 faces off), the first round thins them to a tenth towards those, and the
mesh after it has no face off the surface ("nothing stands off the surface on or near the walls with
layers any more"). The layers cover 92.8 percent of the bar's wall (before 92.3). With the
thirteenth round's build the first pass failed at 20 places (88 faces off), the first round left 97
faces off up to 34 mm, and a second round thinned the layers to a fiftieth at the 7 places that
failed again next to those, for 90.2 percent; the side of a column in the far field made as one face
(the fourteenth round's change 5) makes the difference. The same geometry without layers has 42
faces off, up to 37 mm (the cut alone at the acute side of the ring).
