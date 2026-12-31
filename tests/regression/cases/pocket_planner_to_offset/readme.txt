A pocket behind a narrow opening, the constraint planner with cut cells (tests of random pockets, number 404).
The planner's best mesh has three faces that checkMesh rejects, and offset layers take over. They close the opening the
sheet's layers went through. That mesh was rejected as incomplete and the planner's kept, FAIL(2): cells at a lost opening were
made finer only as long as no mesh had been kept.
Since 2026-12-26 the planner passes by itself in its second mesh (layer cells with two wall faces stay whole) and keeps 7.7 of
the 8.6 m2 of the pocket. The change to offset layers is tested by splinters_planner_to_offset.
