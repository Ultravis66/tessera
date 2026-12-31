# DrivAer: finer cells where the wall was damaged

22 December 2026, mesher `3149328a`, OpenFOAM 14, 32 threads. No solver run.

**Question.** The car passed checkMesh and failed the wall check: 213 faces in 11 places, 183 of them on one rear wheel. Do finer cells at those places cure it?

**Change.** Eleven spheres in `objectRefinements` and nothing else: 1 mm cells within 30 mm of seven places at the rear brake disc, one at the opposite rear rim and one at a front wheel; 2 mm cells at two places of the Powertrain (within 40 and 30 mm). The complete settings are in [drivaer-wall-test-meshDict](drivaer-wall-test-meshDict).

| | Before | Test |
|---|---|---|
| Verdict | FAIL (wall damage) | FAIL (wall damage) |
| Damaged wall faces | 213 | 1 |
| Worst | 1.82 cells, 14.6 mm | 0.526 cells, 1.05 mm (limit 0.5) |
| Cells | 10,798,230 | 11,920,169 |
| Highest skewness | 3.52 | 3.72 |
| Meshing time | 16:04 | 24:26 |
| Rounds | 13 | 25 |

**Result.** Finer cells cure all 11 places. The one face left is elsewhere, on the Powertrain at (1.141 0.037 -0.081). The whole mesh had no damaged face when it was put together; the smoothing, splitting and final repair after that left this one.

The opposite rear wheel was left as it was, for comparison. Its measurements hardly changed ([place by place](drivaer-wall-test.csv)).

**What stopped the mesher from doing this itself.** The smallest size of a repair is a quarter of the smallest size asked for. Asked for 4.01 mm, that is 1.0025 mm, and the next octree size below 2 mm is 1.000 mm: refused. A size asked for in the settings also lowers this limit for the whole mesh, here to 0.25 mm, so the test does not separate the two effects everywhere else on the car.

**What the wall check does not see.** It measures the corners of a face. Faces whose corners lie on the wall can still bridge a slot or a gap: at the refined wheel places 40 to 50 faces each have their centre more than 1 mm off, up to 1.41 mm, with every corner on the wall. The mesh before had some of these too, and so does the opposite wheel. They are not in the counts above.

**Open.** Compare the repair limit with the octree size that the asked size gives; keep the last steps from pushing a wall face over the limit; measure the centre of a wall face as well as its corners. None of these is built.
