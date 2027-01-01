# Changelog

## Unreleased

### Boundary layers on large snapped meshes

- **Fixed:** when the last untangling before the layers was taken back, the layers stayed one thick cell on all walls, and the mesh passed
  without a word about it. The mesh taken back is as good for the layers as any other, so they are split now, unless it has cells that are
  turned inside out. (A wing with slats and flaps, 15 million cells: layers on 0.4 to 4 % of the walls before, on 99.6 to 100 % now.)
- **Fixed:** one edge at which two walls touch was enough for a snapped mesh to get no layers at all in the passes that mend it, so that its
  faults stayed. The wall is mended there first, and the layers are tried again.
- A mesh whose layers were left as one thick cell says so in its status (`LAYERS-UNSPLIT`).

### A copied case that is meshed again

- **Fixed:** a case made with "Copy this case", meshed again and run stopped at once with "FAILED: splitting the mesh for parallel": it still
  had the wall y+ of the mesh it was copied with, and its walls have other numbers of faces now. Start fields that do not fit the mesh are
  set aside before a new run (`.solver/fieldsOfOldMesh`), and the log of the run names them.

### Potential-flow start in a free stream

- **Fixed:** "Start from a potential-flow solution" gave still air when the outside of the domain is a far field (free stream): the run began
  with the stream at full speed against air at rest, and on a large mesh it could blow up in the first iterations. The start now goes round
  the body at the speed of the stream. (A wing in a stream of 68 m/s, 21 million cells: 2 m/s before, 67 m/s now.) It is solved on all
  cores (79 s there, more than 9 minutes before), and only the velocity is taken from it. Settled results are not touched by the start.

### Tests

- **Fixed:** the regression run (`tests/regression/run.py`) left out cases that it did not find, and ended with "all cases identical" even when
  none was left. A case that is not there is an error now, and the last line says how many cases were run. (The checks of 3.0.0 are not
  touched by this: all 102 reference cases are part of Tessera.)

## 3.0.0, 2026-12-31

### Videos

- New videos are made with 30 pictures per second unless another number is given (12 before; up to 120 as before). The player of the results
  goes up to 120 too.

### Adaptive refinement: only inside a box

- "Only inside a box" keeps the refinement by "change per cell" to a part of the domain, set by two corners. A plume, a jet or a wake
  otherwise fills more and more of the domain with fine cells, and the run becomes slower all the time. (OpenFOAM 14, add-ons built again.)

### Adaptive refinement: load balancing

- **Fixed:** when cells were moved between the processes in a step in which none was split or joined, the solver went on with wrong flows
  through the cell faces (OpenFOAM 13 and 14; helium plume in 3D: gas at 293 K fell to 150 K in one step). They are now made anew and
  corrected after every move. Balancing needs the refiner that comes with Tessera (OpenFOAM 14, add-ons built); without it the cells stay
  where they are.

### Passes per time step

- **"Outer correctors" is now called "Passes per time step (outer correctors)"** and says what it does. Any whole number from 1 up can be
  given, as before. Supersonic flow in time (density-based) showed the number but ran without it: it is used now. Two fields without an
  effect there (pressure correctors, relaxation between passes) are no longer shown.
- **New: end the passes early when converged.** The number of passes is then the most that is run; a time step ends once pressure, velocity
  and energy are below a residual or have fallen to a share of their first pass. Off unless switched on; files of other set-ups are unchanged.

### Heat transfer converges several times faster

- **The energy equation has its own under-relaxation factor**, and it is 1 by itself for liquids and for heat transfer with solids (it shared
  the 0.7 of the turbulence before). Below 1 the temperature of solids and porous blocks creeps to its value over a thousand iterations and
  more, with small residuals. CPU water block, 250 W: 350 iterations instead of 1300 to the same temperature. Heated blocks in air and in
  water, forced and natural convection: the same temperature with 0.7, 0.9 and 1. Gas flows without solids are set up as before.
- **Fixed:** in a conducting porous block with fins, single slanted cells at its corners could swing by hundreds of degrees from one iteration
  to the next once the energy was no longer under-relaxed. The heat along the cell faces is now the mean of two iterations. Results of runs
  with 0.7 were not affected. The add-ons have to be compiled again (`tools/solver/openfoam/build.sh`).

### Adaptive mesh refinement without a limit to guess

- **New criterion "Change per cell"** (Physics, Adaptive mesh refinement, OpenFOAM 14): cells are halved wherever density (or
  temperature) or velocity differs between two neighbours by more than 5 % of its whole range, and joined again behind it. It follows two
  quantities at once, as is usual for plumes, mixing layers and flames, and is the first choice for gases and flows with heat. Before,
  a gradient per metre had to be given, which is different in every case. The add-ons have to be compiled again
  (`tools/solver/openfoam/build.sh`).
- **Dynamic load balancing with an inlet**: with a speed normal to the inlet, OpenFOAM stopped the first time cells moved from one process
  to another. A flat inlet now gets the same speed as a vector. The warning about non-hexahedral cells says how to avoid them.

### The assistant works on its own

- **Full access**, a third level in the assistant's settings: it carries out a whole plan you agreed to, for hours if need be. It writes
  and runs its own check scripts, reads the web, keeps notes for the next conversation, waits for meshes and runs, and publishes to your
  GitHub after your yes each time. It cannot change Tessera itself: its scripts run locked in and can write only into their own folder.
- **It sees pictures**: of a case, of the 3D view, of its own scripts. And it can add and remove porous regions, heat sources, species,
  injectors and monitors, which it could not before.
- **Every step is shown** while it works, with a Stop, and you can write in between. The conversation is still there after the page is
  loaded again. Long answers are no longer cut, and a busy provider is asked again.
- **Fixed:** for a model used with a key, two rules held only for the command-line programs: no new cases outside the case folders, and no
  replacing of a case. They hold for every provider now.
- **Fixed: awkward names in a geometry file.** A space in the file's name ended the mesher ("my part.stl"), and names of surfaces with
  spaces, brackets or quotes went into the mesh settings as they were. They become plain names now; a name OpenFOAM cannot take is
  refused with what to do. The time of a result is checked before it goes into a command.
- Default Claude model: Opus 5.6 (it needs 30-day data retention at Anthropic; with zero data retention choose claude-opus-5-5).

### Several parts: fluids and solids together

- **Solids may touch each other.** A heated chip on a plate, a sleeve in a housing: heat passes from one solid into the next, and
  their meshes need not match. Between them, as between a solid and the fluid: perfect contact, a contact resistance, or a thin
  layer by its thickness and conductivity. Water in two heated sleeves with a contact and a layer of scale: every step of the
  temperature within 1.4 % of exact with snapped and 0.7 % with cut cells, OpenFOAM 13 and 14.
- **Cut cells: faces with the name of the patch next door.** Where a flat patch and a patch that is only flat in part lie in one plane (a heater
  in a floor whose edge is rounded), the whole plane could get the name of the flat one, on a mesh that passed every check. In a case of several
  parts no heat went through such a wall. Faces in a shared plane now go to the patch that lies under them.
- **CAD files whose bodies almost share an edge.** Where one body has an arc and its neighbour a spline a few millionths of the model
  beside it, joining them left crescent-shaped faces a thousand times longer than wide. Opening such a file could go on for ever, or
  give parts that were not closed. Such edges are taken as one now, and the notes say so.
- **"Find the parts"** makes a part of every closed volume of the surface: the bodies of a STEP file come out one by one, and the faces
  they share become patches of their own. **"Mesh all parts"** meshes them one after the other, with a Stop.
- **A porous block whose solid conducts heat** ("Solid conducts heat" at a porous region): the fins of a cold plate, metal foam, a packed
  bed. OpenFOAM has no model for it; this one comes with the solver add-ons, which have to be built again.
- **Straight fins as a porous block.** The resistance of a porous region can now be blocked in one direction and free in the two others
  ("One blocked direction"). Until now it could only be free in one, like a honeycomb, which kept a jet from entering fins from above.
- **Parts joined with fine cells beside coarse ones.** Where two parts met on a curved edge, the gap between their surfaces was laid into
  the smaller cells, and a flow could blow up there. It goes into the larger ones now. Joints that still do not meet closely are
  named when the parts are joined and before a run, with what to do. A joined case whose parts all passed no longer says that its
  checks are missing.
- **Turbulent flow beside a solid whose mesh does not match.** OpenFOAM sets omega (epsilon) at a wall by the share of the cell's wall
  area that is wall, and does not limit that share to 1. In a tiny cell at a thin wedge the joint can give it several times its own area;
  omega then grew by the same factor in every step, and the run broke off after hundreds of steps that had looked calm. The walls of
  a joined case get a condition that keeps the share at 1 or below (new add-on `libjointWalls`, to be built like the others).

### Mesher

- **A mesh that does not follow the geometry is reported: `REVIEW(shape)`.** Where the cells are too large for a gap between a
  body and an inlet, a symmetry plane or the outer boundary, the mesh could close it, and a thin part could lose its edge by
  more than a cell. All checks passed. The finished mesh is now held against the input surface both ways, on every patch,
  cut cells and snapped, with every layer method. A wall face with its middle more than 0.8 cells off the surface counts, and so
  does wall of the input with open flow in front of it that is more than a cell from any wall of the mesh. The Quality tab
  lists the places and takes you there; the warning says what to do, most often finer cells on that patch. No mesh changes,
  and it can still be run as it is. Of 1,078 random shapes 63 passed until now although a wall was closed off or missing;
  a second program, written on its own, agrees on 1,043 of the 1,059 that no other check fails, and the other 16 were looked at: most lie
  close to the limit. An open surface, a sector of a rotor for example, and 2D meshes are not measured, and the log says so
  for the first.
- **Snapped: a part that lies flat against one that crosses another is no longer lost.** Where closed parts cross, a snapped
  mesh cuts them along the line and leaves out what does not bound the flow. A part whose largest side lay against its
  neighbour was left out as a whole, and finer cells did not bring it back. Cut-cell meshes do not take this step.
- **Snapped, from an STL file: walls that only `defaultType wall` names stay walls.** Where the surface was split at its sharp
  edges, a patch without an entry of its own in `newPatchNames` came out as type `patch`. The search for narrow gaps passed over
  it: a gap closed, with no finer cells and no line under "Sealed gaps". A set-up that lists each wall with its type was not touched.
- **Offset layers on a snapped mesh.** Until now offset layers always came with cut cells. With `cutCell { enabled no; }`
  the mesh is made on the wall first, with one cell on it. That cell is stretched to the thickness that first height,
  growth and count add up to, and divided. In a gap, in a corner and at a sharp edge the layers get thinner, or there are
  fewer. The steps are those of the constraint planner with a total layer thickness, so where that is given the two methods
  make the same mesh. That is why the GUI does not offer it: there offset layers go with Cut cell, and Snapped has the
  constraint planner. A case with offset layers and no `cutCell/enabled` is meshed with cut cells, as before. A case that has `enabled no` written with offset layers was meshed with cut cells
  too, and gets the snapped mesh now.
- **Snapped meshes with layers: tight gaps, corners and sharp edges.** The five blades of the Potsdam propeller with 14
  layers took five meshes and 23 minutes and ended with 99 wall faces off the surface. Now the first mesh passes, in 2 minutes
  40 on 32 threads. Of the 96 regression shapes 84 pass with either of the two layer methods, 11 have wall faces that stand
  off the surface, and one is refused for its input. For the constraint planner that is as many as before on the shapes there were: `pocket_one_face_left`
  passes now, `shallow_junction_flat_wall`, a wedge of 20 degrees, does not any more (it had passed with its fourth mesh).
  - *Layer cells that would be spoiled by the division stay whole, and are found before it.* Where two walls meet at a small
    angle, or the wall bends, the thin cells cut from a layer cell would have a side skewed more than allowed. Before, the
    layers were divided first and the whole mesh was made again.
  - *A cell in the corner between two walls with layers gets thin both ways.* One of the walls had kept the width of the
    cell there: 70 mm where 1.8 mm were asked for.
  - *Layer columns that are made thinner no longer lean.* The point at the foot was kept and the one at the top moved along
    the wall's normal; in a corner the column ended up askew.
  - *Damaged wall is mended in place.* Wall points that had to leave the surface go back together with the points round
    them, a group at a time, and the cells turned over beside them are untangled in the same step.
  - *Cells with an error or too much skewness are polished point by point*, after the layers are divided and again at the end.
    Before, one such cell cost another whole mesh.
  - *The last repairs did nothing on many snapped meshes.* Marks left by the smoothing before the layers kept them away from
    those cells. The marks are dropped now, and cells that checkMesh rejects are repaired first.
  - *One more mesh is made when only a damaged wall is left*, with the places where it was damaged. Where there are no
    layers to leave out, it gets finer cells at once. It was the same mesh again before.
  - *A corner cell is divided also where the cell beside it has more layers.* The strip of the extra layer went to the wrong
    thin cell, the corner cell was left whole, and the skewed faces beside it could not be repaired. Cut cells had that too.
  - *Only the walls that ask for layers get them.* Blade and hub of the propeller were taken for one wall, and the hub got the
    layers of the blades. Now the edge between them is found. Who wants layers on the hub has to ask for them there.
- **Layer settings given by a name pattern work on snapped meshes.** `patchBoundaryLayers { "(floor|post)" { ... } }` was
  read for cut cells only. On a snapped mesh such walls got no layers, and nothing said so.
- **Seams between patches where only one of them has points.** Where two patches meet along a straight line, a floor beside the
  side of a box, the points of the one are put into the edges of the other now, on all meshes. A snapped mesh did not see a
  corner there and cut it off by up to two cells. The wall check goes from the mesh to the surface and did not notice.
- **Offset layers: no wall face squashed to a line beside the foot of a blade.** Where a point of the layers' outer edge lay on
  the hub, a hundredth of a millimetre beside the blade, its layer edge had no length but the points of all 14 layers. The
  side of a layer column there became a wall face of 16 points in one line, without area. The layers end at such a point
  now. The Potsdam propeller (14 million cells) had one such face among 670,485 wall faces; the rest of its mesh is the same.
- **The check after the mesher counts faces squashed to a line**, narrower than a millionth of their length. `checkMesh`
  accepts any area above zero. `squashedFaces.csv` lists them, and the run summary and the Quality tab name the patch and the
  place. This is a warning: the verdict stays as it is. The Problems tab lists them too, and a click flies to the face. The
  sides of cells in a layer even thinner than that are not counted: they are long and narrow, but sound.
- **Such faces are taken out at the end, whatever made them, on cut and snapped meshes with every layer method.** About
  fifteen steps of the mesher can leave one: a cut through three points on one line, layers that end without height, a
  polygon split across a side with a point on it. Most come from an edge whose two ends lie in one place. The last step
  before a mesh is written makes those ends one point and closes the squashed faces like a zip. The faces beside them get
  their points, and the cells stay closed. The last column of a layer that runs out is closed as a whole, if it has next to
  no height. A change is kept only where no cell or face beside it gets worse, or by a little and far from the limits; where
  nothing else helps, by no more than the limits allow. Two walls that touch along a line get points of their own there. A
  face that cannot be closed becomes part of the one beside it, or one of its points moves until it has an area; a point on
  a wall moves along the wall. If a face still stays, the mesh is made again with finer cells at that place. Of 776
  regression meshes (97 shapes, eight combinations) 78 had such faces, 759 in all. None has now. To find more causes the
  shapes were meshed with random cell sizes and layers, 8,100 meshes, and new ones that lie on the grid planes or a hair
  beside them, 5,400 meshes. The last round but one left a single face, among packed spheres: a layer ended there on a bent
  wall, and the cell at that end was sound by this face alone. Where a face would stay in the finished mesh, all inner
  points of its cell may move a little now, not just one. The last round (784 and 1,342 meshes) left none. On 1,326 of the
  shapes on the grid planes the version before left 375. Meshes without such faces and without edges of no length are the
  same as before.
- **No more minutes of silence after the layers of a snapped mesh are divided.** Where a place has hundreds of bad cells with
  many faces each, the step that polishes single cells looked at all of them again after every sweep. One run was silent for
  166 s and was taken for stalled. That step takes 50 s there now, and the mesh is the same to the last byte.
- **2D meshes pass again.** The check held every 2D mesh back as `REVIEW(incomplete)`, because the 2D mesher writes no
  run summary.
- **2D meshes and joined meshes are written with all digits, whatever the case asks for.** The 3D mesher did that already.
  The 2D mesher and the joining of parts or of a sliding mesh kept to the `controlDict`. With 6 digits, 300 m from the
  origin, the layers of a 2D mesh fell together in the file. New cases of the GUI are written in binary and never had this.
- **A 2D mesher that breaks off says so.** It wrote what there was of the mesh and ended as if all was well.
- **No more stop with "Best-state restoration mismatch".** With `legacyEnhanced` layers the smoothing goes back to its best
  points when it gets worse. Where its running count of bad faces was wrong, the mesher ended there without a mesh. Now both
  states are counted afresh and the better one stays.
- **Snapped meshes: one more try for wall faces off the surface.** Finer cells are made there as long as a quarter of these
  faces goes with each new mesh; it was 30 %. One shape had 8, then 6, and was given up; two more meshes leave none there.
- **One endless loop and four crashes less.** The search for squashed faces met them on random shapes; the versions before
  have them too. With `minCellSize`, two corners of the surface almost in one place kept the automatic refinement dividing
  their box for ever: there it ends at the smallest cell asked for now. The estimate of the curvature broke off at a point of a
  sheet, where its two sides cancel, and at one where the surface bends alike both ways. The step that makes rows of layers
  thicker broke off at a patch whose only face had no area. A step that divides layer cells could make a face that three
  cells share ("appears in more than 2 cells"): those columns stay whole.
- **Large snapped meshes: repairs work on the cells round the bad faces, not on the whole mesh.** These cells are taken out,
  repaired and put back. If the part does not fit any more, the whole mesh is repaired as before, and a line in the log
  says so.
- **Faster, and more of it on all threads.** The first mesh of one blade of that propeller (2.6 million cells, 14
  layers) takes 27 s with 32 threads, 36 s with 8 and 165 s with one. Before, it took 63 s with 32 threads and 79 s with 8,
  and had 32 errors. All five blades (15.4 million cells) take 149 s with 32 threads, 168 s with 16 and 213 s with 8.
  The machine has 16 cores: more threads than that help little. The mesh is the same, point for point, with 8, 16 and 32.
  The 96 small shapes take as long as before in all. 95 of them take a sixth less, but `spheres_packed_in_box`, whose wall
  cannot be made right with snapped cells, takes more than twice as long, because a second mesh is tried.
- **The check after the mesher is quick on large meshes.** `checkMesh` took 8 minutes for the 15 million cells of the
  propeller, 7 of them to count the connected regions of the mesh. A small library counts them in a second, with the same
  result, and the check takes 43 s. OpenFOAM itself is not changed. `QUICK_REGIONS=0` uses its own count
  (`tests/tools/run_mesher.sh`).
- **Snapped meshes: a ragged border between two patches of one wall no longer spoils the mesh** (`joinRaggedPatches`). Where
  a smooth wall was divided along its triangles, the border is a staircase finer than the cells. Such patches are meshed as
  one wall and get their names back at the end. Only patches with the same type and layer settings are joined.
- **Snapped meshes: sharp edges are counted for the whole wall, whatever its patches.** The blades of a propeller in 87 patches
  counted as rough, and their edges were cut off.
- **Snapped meshes: the wall is mended while the layers are still one cell thick.** There is more room to move the points back
  onto the surface then.
- **Layers in narrow gaps with `legacyEnhanced` and the planner.** On walls with a total layer thickness, `maxGapFraction` now
  limits the share of a gap the layers of each wall take. Where a first layer thickness is given too, only as many layers
  are made as fit. It worked with offset layers only.
- **A very small `minCellSize` no longer loses the domain.** The test of an octree box against a surface triangle dropped
  contacts under a fixed size (1e-15 m3), whatever the size of the model. With `minCellSize 0.0001` on a propeller
  0.25 m across, boxes beside small triangles counted as free, all the water became "outside" and 8 cells were left.
  The test measures against the box and the triangle now (`tests/tools/check_box_triangle.sh`).
- **Cut cells with the constraint planner or `legacyEnhanced`: no stop at "appears in more than 2 cells".** At an edge far
  thinner than its cells the cut can leave two faces of one cell on the same points, a fold of no thickness. A layer grown on
  one of them stood on the other as well, and the mesher stopped. Such pairs are taken out before the layers. Seen on a
  propeller's blade tip; the planner still cannot do that tip well, and the mesh is then made with offset layers, as before
  in such cases. No regression case has such a fold, and their meshes are the same as before.
- **Offset layers made in place of the planner's say which walls get another number of layers.** Offset layers have one number
  on every wall. That was reported only where no total thickness was asked for.
- **Repairs work with every mesh kind and layer method that can go together.** Cut cells with no layers, offset layers,
  the constraint planner or `legacyEnhanced`, and snapped meshes with no layers, the planner or `legacyEnhanced`. Moving
  dents back onto the surface, the search for missing wall, finer cells where wall is lost, the repair of rejected cells
  and the choice of the best pass were made for cut cells, most of them for offset layers. Plain `legacy` stays as it was.
  - *Sheet layers (planner, `legacyEnhanced`) are left out where the wall is not right with them*, and grow back beside it.
    With cut cells, the mesh and its wall are repaired before the layers are built, as well as after. The coarse Rotor 37
    case had 25 to 39 damaged wall faces with the planner on cut cells and has none. With cut cells the wall gets finer
    cells first, and loses layers only if that did not help.
  - *Offset layers: walls without layers keep their sharp edges.* The recovery of sharp edges was off in the whole mesh as
    soon as offset layers were asked for. A hub, a far-field box or any other body in one patch without layers had its
    edges cut off by half a cell (a box of 1.44 m3 with cells of 80 mm lost 1 % of its volume).
  - *Snapped meshes: no finer cells where they cannot help.* Where nearly all of more than 32 damaged places lie in a corner
    too narrow for snapped cells, the loop stops there and says so. The coarse Rotor 37 takes half the time.
  - *Snapped meshes: the wall stays on the surface while the cells are untangled.* The untangling moved wall points
    wherever a cell beside them was inverted, by up to a cell and a half, and the step after it brought them back by a tenth
    of the way only. Now they slide on their patch or along the line between two patches first. What has to leave the wall
    goes all the way back, unless a cell would suffer. Three bodies that run through each other: 240 of 9000 wall faces
    off, none now. The settings for the old small steps (`postOptimizerReprojPasses`, `postOptimizerReprojStepFraction`)
    still work where they are written.
  - *Snapped meshes: blunt edges are drawn on to the surface at the end.* Wall points that had to stay off the surface while
    the cells were untangled are tried once more just before the mesh is written, one by one and with the layers over them,
    `columnsToWall.H`. No face gets worse than the mesh has them already, no more wall faces stand off, and the passes before
    are the same. Over all snapped regression cases a third fewer wall faces are off their surface; where the pipes of
    `multipleOrifices` meet a flat wall, 47 faces stood off by more than 60 mm, now 2.
  - *Snapped meshes: faces get the name of the wall they lie on.* A face that spans two walls is divided, or goes to the
    wall it looks at. The points between two patches go onto the line where the patches meet.
  - *Snapped meshes: parts that run through each other are trimmed first* (`trimCrossingParts`), and an STL's sharp edges
    are found and followed (`featureAngle`). A cube from an STL lost 15 percent of its wall.
  - *Snapped meshes: round edges drawn with coarse triangles* (`joinFacetIslands`). The leading edge of a propeller blade
    was cut into hundreds of pieces narrower than a cell, each with corners of its own, and the wall faces were squashed
    between them. Such pieces belong to the wall beside them now. A snapped propeller with 14 layers (13 million cells) had
    118 wrong faces and a skewness of 397; it passes checkMesh now with 3.5, in the same time. Of 24 small blades with
    thick layers, 17 had wall faces off their surface, 2 now.
  - *Snapped meshes: layers are kept out of single cells, not given up on.* A layer cell with two wall faces kept only one of
    them whole, so the layers could not be cut, and the last resort dropped every protection in the mesh. All wall faces
    of such a cell stay whole now, and so do those of a cell that could not be cut for another reason.
  - *Snapped meshes: no mesh after one that is worse.* When a mesh passes and the next has wrong faces and no less wall
    off its surface, the loop ends. It made another one before, four minutes on that propeller.
  - *Snapped meshes: patches that got lost are looked for and get finer cells.* The box round an airfoil was missing from
    one mesh, and a terrain was meshed on its wrong side, both with PASS.
  - *Snapped meshes say why a wall is not right*: walls that meet at a small angle, or a gap under two and a half cells.
    The verdict stays `REVIEW(snapped-wall)`. The check looks at every patch now, not at walls alone.
- **Two walls that touch in a point no longer cost another mesh.** The small cell between them goes to the wall, so the
  boundary is a closed surface. Finer cells only moved the point to another place.
- **`anisotropicSources` works with cut cells.** Cells stretched by a source were cut as if they were cubes. With offset
  layers the mesher stops and says that the two do not go together. A symmetry plane that would no longer be flat is
  refused with a message as well.
- **Layers in a bore or a slot of one patch.** A wall that faces itself across a gap counts as its own neighbour there, so
  the layers of both sides fit in. They grew through each other.
- **Flat patches in one plane keep their own names in cut meshes**, also along the ridge where two of them meet at a very
  small angle. Faces went to the neighbour.
- **Thin parts of an STL are refined by the types in `renameBoundary`.** The gap between two such walls is told apart
  from a part between them. Snapped meshes refine thin parts only where `cutCell/thinPartLevels` is written.
- **A mesh with holes through a thin part fails: `FAIL(wall-holes)`.** A plate thinner than its cells could come out as a
  sieve, 39 % of it gone, with PASS: every point of it lay within a cell of some wall. The wall check now asks at each such
  point whether the flow is on the straight way through the part. Chips of up to a cell and a half out of a sharp edge are no
  holes, and neither is a notch smaller than a cell. Nor is the lid of a gap that was sealed: it is not wall of the input.
  - *Such parts are kept without being asked*: the mesh is made again with `cutThinParts`, also where finer cells were given to
    the part and it is still thinner than they are, and also with offset layers, on the walls with layers and on those without.
    With offset layers on a mesh over 200 000 cells and only a few such places, the rounds that end the layers there keep
    them, without another whole mesh.
  - *The rim of such a part stays in place.* Where its two walls end on the same points, a whole cell was thrown away and
    the wall stood off by up to one and a half cells. The two faces that lie on each other are opened now. A disc half a
    cell thick: 117 damaged wall faces, none now.
- **The wall check measures bodies whose patches have no type.** An STL without types gives every patch the type `patch`,
  and only patches of type `wall` were measured. A body like that got PASS with its wall a cell off the surface.
  Dents in such a body are moved back onto the surface now as well.
- **Faces that checkMesh rejects go to the last local repairs too.** Only faces that fail the face-tet test did. A wall face
  that looks into its own cell, because one point beside a sharp edge stands out, is put right by moving that point back
  between its neighbours. One such face out of 4.1 million cost the coarse Rotor 37 case a second whole mesh.
- **Faces are always written in OpenFOAM's order.** After the repair of walls that touch, checkMesh could report "Faces not
  in upper triangular order". The order is checked before the mesh is written.
- **`renameBoundary/defaultType` works without `defaultName`.** It was passed over: the patches keep their names and get
  that type now, unless the surface file gives them one.
- **`newPatchNames` and `objectRefinements` as a list, `( name { ... } );`, work in the interface and the tools too**, as
  they do in the mesher. The settings check called the list an error, and an edit would have replaced it.
- **Offset layers: no more rounds for a wall that is sound.** On meshes under 200 000 cells, or where the places are all over the
  mesh, a round costs a whole mesh. With no damaged or missing wall and fewer than one wall face in a thousand a little
  off, the rounds end. A box packed with spheres: 155 to 78 s.
- **Points almost at one place no longer leave an open slit in the boundary**, and faces lose edges that run out to a
  point and back.
- **Notches and wedges drawn with large triangles are meshed to the bottom.** A gap had one width for each triangle. A notch of
  two triangles a side got no finer cells in its narrow half and was filled there, without a word. Large triangles that face a
  gap in part are divided there first, down to pieces that ask for one size of cell, and where that is a finer one until the
  gap is about as wide all along the piece. The surface stays the same in every point.
- **`renameBoundary` with a surface that is split at its sharp edges**: the names and types asked for a patch go to all its
  pieces, also from an entry without `type`, and from `newPatchNames` written as a list.
- **Requests for finer cells smaller than a cell reach it.** An object refinement or a retry that lay inside one large
  cell was passed over.
- **No more crashes** on cells turned inside out along patch edges, on cavities of eight faces, and in the skewness
  smoother on snapped meshes with layers.
- **Speed of the shared steps.** The smoother of points works out the gradients of a point's tetrahedra together (a
  quarter to a third less time). Untangling, thinning of layers and repair rounds stop once a round gains nothing. The
  repair of cut cells begins with the worst ones. Trials of a new point no longer ask for memory each time. A wing tip
  with the planner on cut cells: 55 to 38 s, a round rim 68 to 50 s.
- **`legacyEnhanced` hands a mesh that does not come out valid to the planner.** It gives the layers the height of the
  dictionary whatever room there is. In a narrow corner cells stayed that are not valid, and finer cells only moved the
  place about (the coarse Rotor 37: five meshes in six minutes, all rejected by `checkMesh`). Now, when finer cells did
  not mend it, or at once on a mesh of more than a million cells with more than four such faces or a skewness above the limit,
  the layers are planned to the room there is, as
  `constraintPlanner` does. The log says so, `run_summary.json` has `layersPlannedFromPass`, and
  `boundaryLayers/layerFallback no` keeps to `legacyEnhanced`. The rotor passes, in 1 min 48 s.
- **With cut cells, `constraintPlanner` (and `legacyEnhanced` after it) hands a mesh that does not come out right to the
  offset layers.** The sheet methods put a cell on every wall face, also where no layers fit, and at the edge of a body
  thinner than its cells some of those cells could not be mended, whatever was left out beside them. When the best mesh
  would be rejected, or its walls touch (below a million cells), it is made again with the layers cut with the mesh: with
  the first cell asked for or, where none is, as high as the sheet's was on that patch. Where the walls ask for different
  numbers of layers all get the largest, each in a stack as thick as asked. The better mesh is kept. The log
  says so, `run_summary.json` has `layersOffsetFromPass`, and `boundaryLayers/layerFallback no` prevents it. Of 371
  pairs of random sharp bodies about one in 25 did not pass with these two methods; all do now, and so do 290 random
  pockets behind narrow openings.
- **Snapped meshes: fewer meshes made for nothing.** A face just above the skewness limit is mended in the mesh that has
  it, down to the limit where the target cannot be had, not only when all is done. A mesh that passes is not followed by
  more when the next one has cells that are not valid. And a mesh with a thousand wall faces off the surface, which has
  corners or gaps all over that its cells cannot fill, is not made again for those unless a whole patch is missing. The
  verdicts are the same: coarse Rotor 37 with `legacyEnhanced` 132 to 42 s, packed spheres 56 to 28 s.
- **Two walls back to back are told apart.** Where the thickness of a part goes to nothing two wall faces have the same
  points. Splitting folded layer columns then gave both to one cell, and its neighbour stayed open (`checkMesh`: open cells).
- **A sliver between layers counts as an error in the quality loop when `checkMesh` fails it for the areas of its sides.** Only
  the other half of that check, the volume of the cell, was looked at. A layer cell that is merely flat does not count.
- **Offset layers: only the places that failed are made again from 200 000 cells on**, not the whole mesh. It was from a
  million. The coarse Rotor 37 takes 24 s instead of 51 s.
  - *Of columns moved last of all, only those that did harm are tried again*, and where one face is damaged in the mesh put
    together from its windows, only that place is made again. A car made 1.5 million cells three times for two places out
    of 67, and 2.2 million for one face: 9:30 to 8:10 min.
  - *What a round needs to know about the input is found out once*: which pieces lie in which, flat walls, the trees for
    inside and outside. A round on 70 000 cells of the car's mesh takes 4.5 s instead of 7.4 s.
- **The last local repairs of a large mesh work on the cells round the faces that fail, not on the whole mesh.** They mend
  one cell in a hundred, but a dozen steps each measured and numbered all of them, 30 to 53 % of the time of a large mesh.
  From 200 000 cells those cells are taken out with a few rings of cells round them and whole layer columns, mended, and
  put back; the faces between them and the rest must come back unchanged, or the repairs run on the whole mesh. The repair
  that divides a face and moves its points together, one place after the other before, runs on all threads. On 32 threads: a
  propeller of 14 million cells 151 s instead of 187 s, a half model of 11 million 187 s instead of 212 s. For cut and
  snapped meshes, with every layer method.
- **The final repair no longer waits for one crowded place.** Its places are mended at once, each by one thread. On the coarse
  Rotor 37 one place of 43 000 cells round the blade tip held 31 threads up for 15 s. Places with more than 250 cells to mend
  are divided now, as very large ones were, and what the borders held back is mended in the next turn. On 32 threads: Rotor 37
  with `legacyEnhanced` 107 to 87 s, a wing tip 41 to 17 s, the same quality. For meshes of 300 000 cells or more, with every
  method that ends in this repair. (Not where 15 000 cells or more are to be mended: those are small ones to merge, which
  keep all threads busy as it is.)
- **Cut cells: a cell of two bodies is made two cells.** Where sharp edges of the surface meet at a point inside a cell, its
  wall, divided along them, can leave two bodies that touch only there. One saw some of its walls from behind, and no repair
  could mend it. On a turbine with fasteners each mesh had one to three of them, and whether a mesh passed was luck. Every
  body is a cell of its own now, before the repair. For cut cells with every layer method. A cell that had closed round a
  small bit of solid is filled.
- **A pocket behind an opening narrower than a cell gets the finer cells it needs.** Such an opening was closed, and the
  walls behind it were missing: cut cells stopped with "has no faces in the cut mesh", and a snapped mesh was written without
  the pocket. The border of the missing patch is refined now, by a quarter of the cell size at a time and up to four times,
  as far as `meshQuality/minRefinementCellSize` allows. Of 40 random boxes with such a pocket, cut cells meshed 32 before and
  40 now (one of them with a point where two walls touch); with offset layers 25 and 40. For every mesh kind and layer method.
  - *A pocket of which one face was left was not looked for*, and none was after offset layers had taken the place of the
    planner's: with less than a tenth of a patch in the mesh the cells at its opening are made finer, in both cases.
  - *A snapped mesh without the pocket could pass.* It counted as "not in the domain" because the wall beside the opening was
    near. Whether the flow reaches it is asked of the surface itself now, and the mesh is `REVIEW(snapped-patches)`. With only half of
    the points of a patch in place, the rest of it no longer counts as outside the domain: two thirds are needed.
  - *Finer cells for lost wall no longer run away.* In the corner of a pocket the cell that fits is as small as one likes: a
    snapped mesh of 4 000 cells became one of 6.5 million.
  - *Nor do those for a skewed face.* A sliver of a face 128 times smaller than its cell asked for cells of its own size in a
    ball as wide as the cell: 9 000 cells became 5.3 million. Eight times as fine at once is the most now, and the case takes
    12 s instead of more than 10 minutes.
  - *A hole that is left in a thin part that was kept gets finer cells* in the next mesh, and the mesh with fewer holes is the
    better one. One that still has a hole fails (`wall-holes`), as before.
- **Four crashes are gone**, all found with random shapes. With the planner or `legacyEnhanced` on cut cells, dividing folded
  layer columns could make a face that belongs to three cells. In a snapped mesh the repair of a face could divide by a
  direction with no length, and the smoothing of the wall by the size of a patch of points that all fell on one place. With
  one point to look up, or several in a line, the search for the bodies round a point divided by next to nothing.
- **Cut points are found with a tenth of the searches.** Where the first few steps did not land on the wall, the way there
  was halved up to thirty times, and that took two thirds of the time for them. Now a parabola through the last three
  points is followed where it can be trusted (Chandrupatla's method), to the same accuracy. The car: 8:10 to 7:20 min; the
  high-lift wing, with the windows above: 8:30 to 7:15 min.
- **Speed with the planner and `legacyEnhanced`.** The coarse Rotor 37 takes 92 s instead of 142 s on 32 threads, the
  coarse propeller with layers 42 s instead of 128 s.
  - *A mesh that will be made again is given up early.* A wall that is missing or damaged shows right after the cut or
    before the layers are built. The surface and the octree are kept for the next attempt.
  - *A row of layer points that is tried is measured where it moved*, not over the whole column and its neighbours
    (400 000 tries for each split of Rotor 37; a fifth of the time, the same mesh).
  - *Steps that could change nothing are left out*: ten checks of the whole mesh round a repair that cannot run while a
    cell has negative volume, and a second report of the mesh's quality made on one thread.
  - *A long edge with bad faces is repaired in sections*, every other one at the same time. It was one place for one thread.
  - *A mesh of more than a million cells within the skewness limit is kept.* It was made again when a face was between
    3.5 and 3.8, which gained nothing on that size. So is one of more than 100 000 cells under 3.6. The limit is still 3.8.
  - *A mesh made without taking cells out at the wall is kept when it is as good as the one before.* The one before was
    made once more, for the same damage (a propeller without layers: 18 s instead of 24 s).
  - *Whether a tetrahedron of a face is good follows from its volume and its longest edge* in all but a few cases. The
    sphere round it, ten times the work, is needed only for those (5 to 8 % of the time, the same mesh).
  - The checks of the layers, the reversed lists, the copies of the mesh and the splitting at sharp edges use all threads.
- **A folded layer cell is not divided into sheets.** With the planner and `legacyEnhanced`, a layer cell of which a
  sheet would be turned inside out stays one cell. With cut cells one that is turned inside out before the layers are
  divided stays one cell too, and the repair joins it to its neighbour. Before, a dozen such cells of the coarse Rotor 37 came to it as 700 folded sheets, and whether it
  could mend them was a matter of luck: four to six whole meshes, and now and then none of them valid. It is two now.
  Each later try at the division keeps to the cells the first one left whole.
- **Layers are left out where they are what makes a cell invalid.** If every cell was valid before the layers went in and
  `checkMesh` rejects a few faces after, the next mesh has no layers at those places (it was finer cells, which gave more
  ends of layers and more such faces). It stops as soon as this brings no fewer faces. `legacyEnhanced` goes on to the
  planner only then. `boundaryLayers/layerFallback no` turns it off.
- **Finer cells at a face `checkMesh` rejects are asked for once more where the cells are the smallest already.** The place
  was passed over, and the next mesh had the same face.
- **Wrongly turned wall faces: three more ways to mend them.** The cell behind one is also cut along the plane of that
  face, or along a plane through one of its edges, straight back or leaning, and a small one is joined with the wall face
  beside it if the wall keeps its direction there.
- **Two repairs no longer undo each other.** A division that leaves a piece of no volume counted as one with a single
  invalid cell, so it could look better than what was there; the next merge took it back, round after round until the
  rounds ran out. It is not allowed at all now. The coarse propeller with layers needed four meshes with the planner and
  failed with `legacyEnhanced`; both pass, with the planner in one mesh.
- **The final repair leaves no dent in the wall unless it must.** Cut cells with sheet layers or none: it takes out at
  the wall only cells that leave no dent. Where a few faces `checkMesh` would reject are left, it goes on from there with
  every cell it may take, and where very many are left, or a dent all the same, it starts over with every cell. The mesh
  with the fewest wrong places is kept. With a thousand cells turned inside out or more it takes every cell from the
  start. Before, it took any cell and the whole mesh was made again for the dents. The coarse Rotor 37 with the planner
  is made in one mesh now, 42 s on 32 threads (it was two, 107 s).
- **`legacyEnhanced` goes on to the planner before it gives up.** Three meshes with 3, 3 and 8 wrong faces ended the
  search. The planner takes over as soon as another mesh has no fewer wrong faces, and before the search ends if no mesh
  was valid.
- **The repair of many bad cells side by side no longer wastes the threads.** Each round looked ahead at every bad face at
  once, though most are mended together with the one before them: 1500 folded cells took 27 s on 32 threads and 1.4 s on
  one. It looks ahead in stretches now, which grow only while the looks are of use. A cell with very many neighbours
  tries pairs only among the 24 it shares most area with. Small meshes are repaired place by place as large ones are.
- **The search for the nearest point of a surface is exact.** Beside triangles with an obtuse angle it could return a point
  a little farther away than the nearest. It goes down one tree of boxes now and takes the triangle with the lowest number
  among equals, so meshes differ slightly from earlier ones. The trees, the rims of open surfaces, the gaps of the
  distance field and the checks after the cut repair run on all threads (a car of 11.5 million cells: the first whole
  mesh in 100 s instead of 132 s).
- **The wall no longer steps into the layers where a groove is narrower than the cells.** The hairs at the ends of one
  layer face go to the two sides of such a groove, and the column between them was not quite convex. It was left out:
  a pocket in the wall as deep as the layers, between sound columns, on a mesh that passed every check (a car: 36
  places over 1 mm, the deepest 4.5 mm, along the rims, tire grooves and underbody). Now the feet of the column are
  slid along the wall to where it is valid, provided that the columns beside it stay valid and its wall face is within
  half a cell of the surface. Beside a damaged wall the layers are thinned first, and feet are moved only once the wall
  is sound; a place that this damages is taken back.
- **Low steps in the wall are reported.** Wall faces that stand off the surface by less than half a cell are no damage,
  and only the log had them. `run_summary.json` has `wallStepFaces`, `wallStepDistance` and `wallStepPatch`, the
  runner's `STATUS` has `wallSteps` and `wallStepMax`, and the GUI says so beside the verdict.
- **Dents in the wall: more of them are mended.** Points up to two and a half cells off the surface are moved back (it
  was one). A point on a symmetry plane or an inlet slides within that plane, where it had to stay. Before a dent is
  left, a face may be as skewed as 0.98 of the accepted skewness, or as steep as 85 degrees. An airfoil with a sharp
  trailing edge had 4 to 6 damaged faces at the side plane after two passes; it passes in one, in a fifth of the time.
- **One bad face at a seam no longer sends a large mesh round all its low steps.** Of the whole mesh put together from
  windows, only the places near damage go into the next window. (A car: 2 million cells made again for one face, 100 s.)
- **Narrow gaps are found and meshed without being named.** Before the grid is made, the distance from every wall to the
  wall that faces it across the fluid is measured on all threads (`narrowGaps`; a car of 8.5 million triangles: 2 s).
  (1) Where that is less than a cell, the cells there are halved until two fit, down to the smallest cell of the quality
  loop. (2) Where the gap would squeeze the layers under a quarter of their thickness they are left out from the start,
  and grow back beside it. The mesh was made again and again to find those places. (3) The cells this adds are counted
  before the grid is made, as the octree divides them, and held under a share of the cells along the walls. (4) Two
  closed parts that stand against each other with the same triangles become one: the walls of the contact are no wall
  of the flow. A sheet without thickness stays. Snapped meshes get the finer cells too: from three cells a gap is
  followed every time, at two or fewer it was lost without a word.
- **Gaps that are still too narrow for the cells are sealed (`narrowGaps/seal`, on unless set to no).** Under one cell
  (three for snapped meshes) a gap was meshed in one place and closed in the next, as the grid happened to lie, on a
  mesh that passed every check. Now the wall on one side is taken over to the other in the mesher's copy of the surface
  before the grid is made, and what the seal cuts off from the flow is left out. The surface file is not changed.
  `sealBelow` seals every gap under a width you give, `neverSeal` names walls whose gaps stay open. The log and
  `run_summary.json` list each place, its width and where it is. If flow would really have gone through (a blade's tip
  clearance, the slot of a flap) the mesh gets `REVIEW(sealed-gaps)` instead of PASS until you refine there or write
  `narrowGaps/seal yes`. This takes the place of `narrowGaps/close` and `closeBelow`. Regression cases `seal_*`.
- **Snapped meshes are asked whether part of the surface is missing**, as cut-cell meshes are: `REVIEW(snapped-wall)`.
- **The search for the nearest wall no longer slows down with the number of patches.** Groups of triangles are passed
  over when none is of a patch asked for. Every patch from the 64th on counted as the same one, so on a car of 558
  patches almost nothing was passed over. The room between two walls is now asked for last, no farther than it can
  matter, and not at all where the layers are gone already. The mesh is the same.
- **Gaps in assemblies.** Three faults found on a turbine of 34 solids. A body that
  touches itself along an edge (a clamp of two halves) came apart into pieces that looked open, and its gaps were
  skipped: it stays one body now. A point is no longer moved where a wall at it is one long triangle that goes on past
  the gap: the wall opposite comes to it (a shaft 1.3 m long, with points at its ends only, was left in folds). A
  triangle without area no longer stops the mesher with a division by zero. Regression case `gap_clamp_long_shaft`.
- **Bolted assemblies: what stood in the way of a clean mesh, found on the same turbine.** (1) Parts that touch face to
  face with different triangles: the walls of the contact are no wall of the flow, the parts stay closed bodies, and a
  point between the two walls asks which parts it lies in, not which wall is nearest. (2) A body standing or lying in
  another was taken for the wall round the domain once a third crossed it. (3) Middles of narrow passages (a hollow
  strut, two to ten cells wide) were left out of the mesh wherever only boxes at the wall led to them, and the cells
  round the hole had a wall in mid-air: such boxes are asked which parts they lie in (`partsAround.H`). (4) The end of a
  seal runs smooth along the wall; it went in teeth half a cell high. (5) Wall that another part stands against no
  longer counts as missing from the mesh.
- **A request for finer cells at a failing face always reaches the cell it lies in.** A box of the octree is divided when
  its middle lies in the sphere asked for. A small face in the corner of a large cell asked for nothing: the next pass
  gave the same mesh, and the quality loop stopped there.
- **Cells that touch in a point only get a point each.** Nothing flows from one to the other there, but the wall went
  through that point twice and was no clean surface (`REVIEW(boundary-points)`), and the mesh was made again for it. No
  coordinate and no cell changes. On a turbine of 34 solids two such points were all that was left to find fault with.
- **Snapped meshes: no more division by zero when points put back on the surface are rejected.** Points that no face used
  any more had no position, and comparing them ended the program.
- **Speed.** Fan rays, the fit of layer columns, corner cells and cap points run on all threads, with the same mesh to
  the last bit at any thread count. A round that only asks for finer cells takes over the grid of the round before and
  divides it further, where it was made from the start each time (a car of 11 million cells: 11 s less in each round).
  A sealed surface is kept for the next passes. Joining the parts of a cut cell at the grid's planes, dividing the cells
  at sharp edges, and the first look at every face and cell the repair has to mend run on all threads. Without layers
  asked for, the layer step is left out.
- **The repair of very large regions no longer waits on one order of work.** A region of millions of connected cells is
  repaired in blocks, all at once. The blocks' borders lay where most of the cells to be mended were, since they halved
  the region by its number of cells, and smaller places waited for the last step, which joined them into one region again.
  Now each border goes where the fewest cells to be mended are near it, and all places go along. A turbine of 34 solids:
  308 000 cells above the targets, 187 left for the last step (48 600 before), 4.5 s instead of 19.
- **More of the mesher runs on all threads, for cut cells and snapped meshes.** With the same mesh at any thread count:
  reading the surface and dividing its patches, the search trees of closed bodies, building the layer cells and the faces
  between them, the search for a better place of a layer point, trials of whole layer rows, the refilling of cavities left
  by a layer that was given up, the mesh of tetrahedra the smoothing works on, dividing cells for it, and the measures of
  mesh quality. Work whose result depends on its order (moving a point changes the cells beside it) is tried ahead by all
  threads and kept in order; what an earlier change reached is tried again.
- **Snapped smoothing goes by groups of points that do not touch**, so it runs on all threads. Its result differs from
  before in the last digits and no longer depends on the number of threads.
- **Snapped meshes: finding the patches and the edges and moving points onto the surface run on all threads for small
  meshes too.** Under 200 000 faces they were held on one thread, from the time when waking the others took longer than
  the work. The same mesh; a pipe elbow of 138 000 cells in 21 s instead of 29, small cases in half the time.
- **Smoothing hands out the points to move one by one**, not in blocks of all the points of the mesh, where one thread got
  all of them and the rest waited. The check for folded faces looks at the points asked for, not at the whole surface.
- **Local repairs take many places at once on small meshes too**: from 64 bad faces, and round after round from 100 000
  cells. Two places are kept apart by five cells instead of seven. Where two get in each other's way only these are done
  again; before, all were (on a turbine 900 places for the sake of a few).
- **A sound cell is not measured twice.** The search for bad layer cells made the centre and the area of every face up to
  four times for each of its cells.
- **Statistics that nothing read are no longer collected** (reports on layer edges, partial faces and the origin of bad
  faces, among others).
- **Slivers of wall faces are joined to the face beside them** before the last repairs, so they cost no pass.
- **Speed of the whole suite.** The 76 regression cases one after the other on 32 threads (Ryzen 9 7950X3D, OpenFOAM 14)
  took 653 s when the work on small and middle-sized meshes began and take 285 s now, with 20 threads at work on
  average against 5.3. Among them: `sawOctree` 83 to 9 s, `rotor37_coarse` 180 to 96 s, `propeller_cut_cells` 53 to 21 s,
  `elbow_90degree` 41 to 21 s, `layer_fallback_acute_notch` 28 to 11 s. Large shapes: a car of 11.5 million cells
  (DrivAer) 10:20 to 8:22, the CRM high-lift wing of 15.3 million 13:47 to 10:09; TC1 (11.4 million, 5:02) and a wind
  turbine (3.1 million, 5:29) are about as before.
- **A sheet without thickness could vanish and the mesh still got PASS.** Whether a lost part was thinner than the
  cells is measured by a probe behind each triangle; with both sides of the part in one place the probe found the side
  it came from and the part counted as thick. Such a mesh gets FAIL(wall-missing) now. The regression suite keeps the
  mesher's own word on the walls (missing patch, wall faces off the surface) beside checkMesh's numbers. Two cases have
  damaged walls, as before: `rotor37_coarse` (snapped, mostly within
  2 mm of the periodic side planes, which cut through its blade at a sharp angle, REVIEW) and
  `layer_rows_airfoil_cut_cells` (a few faces at a sharp trailing edge, FAIL).
- **A crash that came once in many runs.** The numbering of joined items on all threads (surface patches, joined cells)
  could put an item that one thread had finished back under another. A turbine ended with a segmentation fault that way,
  after several runs without one. Not in any release: it came with the lists on all threads.
  `tests/regression/check_joined_sets.sh` is the test (3 of 900 rounds wrong before, none after).
- **Other faults between threads, found by reading every parallel loop after that.** None was seen to happen.
  - Refining the octree of a surface with many millions of triangles, one thread could read a list whose table another
    thread was just replacing by a larger one: a crash, or triangles missing from a box. The tables are made large
    enough before the loop. Release 2.1.0 has this too.
  - Which patch a wall face near a sharp edge gets depended on the order in which the threads came to it. The faces are
    judged in the order of their labels. Release 2.1.0 has this too.
  - A thread that repaired several places one after the other kept what it had changed at the last one, and a place could
    be left out for it. Every place starts from the same state.
  - Where fewer threads were given than asked for (`OMP_THREAD_LIMIT` on a cluster), the lists of the missing threads
    stayed empty. The number given is found out at the start and used throughout.
  - Sums that decide a cell size or which wall encloses the flow are added in a fixed order.
- **Layers thinned next to a failed place no longer leave a wafer.** Where one cell in place of the squeezed layers did not
  fit, all of them stayed in a fraction of their height: a cell 1 mm wide and 1 um thick on a car's brake disc, over the
  aspect ratio of 1000 that `checkMesh` accepts. No later step could mend it, and the rounds began again for it twice
  (4 minutes). The first layers of such a column are joined now. Layers as high as asked for are left as they are.
- **Cells that did not close after the repair.** Three parts met in a sliver of a face with no area, written the wrong way
  round; its area says nothing about that. When a later step moved one of its points it got an area, and two cells were
  open. Such faces are now turned by the edges they share with the faces beside them.
- **A patch that lies inside other parts is not reported as lost.** A bolt's shank in its hole is no wall of the flow. The
  log counts such patches in one line. So it does for patches whose wall is in the mesh as that of the patch beside it,
  measured: a wall face within a quarter of a cell.
- **A pass with invalid cells says what they are and where** ("Validity errors: ..."), and `CFMESH_TRACE_WALLS` counts the
  cells that do not close after every step of the repair.
- **Dents in the wall are mended place by place.** Where wall faces of cut cells stand up to a cell off the surface,
  their points are moved back onto it. That was undone for the whole mesh if one face anywhere could not be mended, and
  not tried at all while one stood off by more than a cell. On a car 67 of 73 faces came back and were put off again,
  round after round. Now each place (faces within eight cells of each other) is kept or put back on its own, and after
  the last round whatever is better stays. A wall face with a point beside a coarser cell is held to the smaller of the
  two sizes when faces are flattened, as the wall check does. `CFMESH_TRACE_WALLS=1` prints the damaged wall faces after
  each step of the final repairs.
- **The smallest cell of the quality loop is a quarter of the cells really made.** It was a quarter of the size asked
  for, and the octree rounds that to a power of two: cells of 1 mm were refused on a car for want of 0.0025 mm.
- **Cases that would not mesh cleanly: what was at fault in the mesher, and is mended.** (1) A cell that wraps round a
  sharp edge which runs nearly along one of its faces was left whole, and checkMesh rejected it: on a coarse propeller
  the last such faces stayed at every cell size. It is split between the two walls' own lines in that face. (2) The
  inside of a body that stands on a boundary (a car on its road) counted as part of the domain. It is left out. (3) A
  surface with far more triangles than cells (a car of 8.5 million, up to 28 000 in one cell) kept the search for thin
  parts, for gaps and for the nearest wall busy for more than ten minutes. A few spread triangles of a cell stand for
  all, and every search has a first bound. (4) A `symmetryPlane` patch with faces in two planes, both sides of a wind
  tunnel, was refused after the whole mesh had been made. It is written with the type `symmetry`. (5) At a corner where
  a curved wall meets an opening, the points of a snapped mesh went to the nearest point of the surface and wall faces
  stood up to 1.3 cells off it. They are moved along the walls that meet there: the S-bend has no displaced face and no
  face-tet failure after one pass, the 90 degree elbow is done in two passes in place of four. (6) Where wall is missing
  after the repair, the mesh is made again with thin parts kept, and flaps of wall that enclose nothing are taken out:
  fifteen struts at a grazing angle through a duct wall come out clean, with layers and without.
- **Edges thinner than the cells, at any cell size.** (1) A cell that wraps round a sharp edge is cut in two along it,
  by a face through points the cell has, where no merge or move leaves it valid; such cells used to fail the mesh check
  or were absorbed into the wall. (2) Two surface points a few hundredths of a cell apart, which leave a sliver of a
  face that can face any way, are joined: that skewness was the same at every cell size. (3) Where a cut mesh still
  fails checkMesh, or a few wall faces stand off the surface, and every such place is at the smallest cell size of the
  quality loop, those places alone get cells up to two levels finer. A `meshQuality/minRefinementCellSize` that is given
  is never gone below. (4) A grid point past a flat boundary that is cut exactly looked for its nearest wall in cells of
  the octree there, which can be far coarser than the grid: it found a body on the other side of the domain and took its
  side (a turbine in a tank: a ridge named after the blades on the side of the tank, 2 m from them). It looks as far as
  its own grid cell asks for. (5) The wall check lists the worst twelve places, not the worst face alone.
  (6) A sliver between two cells that was written the wrong way round is turned however small it is: the search for
  such faces measured the opening against the cell's whole area, checkMesh does so direction by direction.
  (7) A face that checkMesh rejects is refined at the size of the cell it lies in. It is often a small piece of a cell:
  half its own edge was under the smallest size, and the place was passed over without a word as long as any other
  could be refined (a very coarse propeller kept one wrong face through every pass). The log names these places. The
  cut along a sharp edge is tried in more directions where the wall's own and the middle one fail.
- **A large mesh is no longer made again for nothing.** Found by watching a car of 10.8 million cells, 30 minutes on
  32 threads. (1) A mesh of a million cells or more that passes was given a second pass of the quality loop when a few
  wall faces were still off the surface; on the car it took eight minutes and changed nothing. It is written as it is.
  (2) The surface was read and divided at its edges again in every round, on one thread. It is kept as long as the
  settings that shape it stay the same. (3) A place of the repair whose changes had reached its edge was worked on to
  the last round and then done again, larger. It stops as soon as that is seen. (4) A place with 500 or more cells to
  mend gets the wide border from the start, so that it is not done a second time together with its neighbour. (5) In a
  window of the mesh the wall check measured every boundary point and then left out those outside the window: 20 s of
  each window. It measures those inside. (6) With layers that end at a sharp taper, a table of every edge of the
  surface was filled in each window, 6 s on one thread; it holds the edges near a taper. `CFMESH_TIMINGS` shows the
  start of a round and the octree in parts.
- **One very large place of the repair is worked on by all threads.** Where the faces to mend hang together over more
  than 300 000 cells (a turbine with cells of half a millimetre on every hub), one thread after the other made its
  changes. Such a place is divided into blocks that are mended at once, three times with other borders between them, and
  what is left is far less. The blocks do not depend on the number of threads.
- **The feet of the layers in a flat boundary are found by all threads.** For each flat patch of the surface all of its
  triangles were looked through, and on the line where layered walls meet a flat boundary every segment was compared
  with every other, both on one thread: a car on its road spent 44 s on it in each mesh. Only the boundaries that a
  layer meets are looked at, and a segment is compared with the segments near it.
- **The steps between the large loops of the repair run on every thread.** Numbering, gathering and sorting were done
  on one thread while the others waited, longer the more of them there are. A long place of the repair shares out its
  work, and a place of more than 300 000 cells gets its wide border at once: a change that reached the narrow one had
  all of it repaired twice. One search tells whether a point is near any patch of the surface, where there was one for
  each of a wing's thousand patches. The mesher asks the system for large pages of memory (unless `GLIBC_TUNABLES` is
  set). The mesh does not depend on the number of threads through any of this.
- **The budget of the repair goes by the size of the mesh.** `boundaryLayers/repairBudget` counted sixteen times under
  a million cells and once above. It falls evenly now: sixteen times up to a million, four times at four million, once
  from sixteen million cells on.
- **What was found wrong with a mesh now sends the mesher back there.** Four checks existed, or half existed, and led
  to nothing on some meshes. (1) Two parts of the wall that touch along an edge or in a point: the search ran on one
  thread and only under a million cells. It now runs on all of them for every mesh, and on a large mesh those places are
  meshed again in the rounds on windows. Columns of layers that meet along one hair between faces without a column
  are taken out on one side of it. (2) Wall that the mesh leaves out (an edge thinner than its cells, cut off): the wall
  check went from the mesh to the surface and could not see it. A second check goes from the surface to the mesh
  (`wallMissingPlaces`, `wallMissingCells` in run_summary.json; what is left is a warning in the log and the GUI).
  On a strip that is thinner than its cells once its layers are thinned or gone, half a cell counts already (unless
  the layers are far thicker than the cells, a propeller blade's: finer cells do harm beside those), and the
  next round has cells one level finer there and along the strip, up to 10 cells to each side (the thin edge of the
  JBC duct: 8.3 % of it was more than a quarter of a cell off the mesh, now 0.6 %, and none more than half a cell).
  (3) The wall of a snapped mesh was measured for the summary only. The measurement now ranks the quality passes, and
  up to 256 displaced faces get finer cells. The summary has the wall of the mesh that is kept.
  (4) The rounds on windows went back to faces that checkMesh rejects, more skewed than 4, but the mesh fails at
  `maxAcceptableSkewness` (3.8). They now go by that limit (the TC1 high-lift wing: from a worst face at 3.92 to 3.50).
- **Dents in the wall up to a cell deep are closed.** Where a blunt edge as thin as its cells passes between the points
  of the grid, a cell is left whole there and its corner is a notch in the body. The rounds could do nothing about it
  (the CRM-HL wing: four faces 0.2 mm inside a lip 0.26 mm thick, the same through fourteen rounds and a second whole
  mesh). Where such faces are all that is left, the wall check now has their points moved back onto the input surface,
  as far as every cell round them stays valid and within the limits of the repair, on all threads, and measures the
  wall again. If one is still damaged the points go back, and the rounds go on as before.
- **The preparation of the surface for a cut runs on all threads.** The normals, the points pushed off the planes and
  the areas inside other bodies were worked out on one thread, the push for every surface patch where only those that
  are cut matter. On the JBC hull this step went from 12.1 s to 0.4 s in all, with the same mesh byte for byte.
- **Large meshes: work that was done over and over is done once.** (1) The repair of the cut
  goes in rounds. The first few do nearly all there is to do, and each of the up to 40 after them went over the whole
  mesh again for one or two changes (the CRM-HL wing, small cells outside the layers: 73 865 cells above the target
  after round 4, 73 196 after round 30, 3.4 s a round). They now go on only round the cells where something may still
  change, many places at once. The same for a place of more than 60 000 cells: a strip of 773 000 along the wing's thin
  edges kept one thread busy through all its rounds while the others waited. `CFMESH_REPAIR_ALL_ROUNDS` in the
  environment brings the old way back, for comparison. (2) Every leaf of the octree was tested against every
  `objectRefinements` entry at every level. With the 1 390 spheres round the places where the wing's layers had failed
  that was 20 of the 25 s each further mesh began with; the spheres are now found down a tree of their boxes. (3) The
  nearest point of several surface patches is found in one search of the surface instead of one for each patch: a patch
  bent round the point made its own search take in the leaves of every other surface there, up to 50 000 a search, and
  a local repair of the wing stood still for 12 minutes. (4) The last local repairs (points fitted, columns and cells
  joined round each failing face) went from face to face on one thread. On a mesh of a million cells or more, places
  far from each other are now mended at once. If one read a cell that another may have changed, the two are put
  together and done again, so the mesh does not depend on the number of threads. (5) The log says what each of the
  last local repairs took and how many faces it left. (1) to (3) give the same mesh, byte for byte (JBC hull, CRM-HL
  wing); (4) does too unless the old limit on the trials for the whole mesh was reached (the wing, the propeller).
- **A review of the repair work below changed five things.** (1) Faces that fail OpenFOAM's tetrahedron
  decomposition no longer block a simulation: they are counted and shown with the PASS. Particle tracking, sampling
  and `cellPoint` interpolation use that decomposition, no operator of the flow solvers does. Open or pinched
  boundary edges, a damaged or missing wall and invalid cells block as before. (2) The PASS belongs to the contents
  of the mesh. It went by the time and inode of the files, so writing the solver files (which gives a patch the type
  its role needs), copying a case, adding a solid or replacing the mesh round a moved body locked a sound mesh out
  of the solver. (3) A mesh is no longer made again only for the last of those faces. Those passes took a quarter of
  the time of the 62 regression cases, up to four more meshes each, and the finer cells there left the layers beside
  them at a quarter of their height in places. `meshQuality/faceTetPasses` (0) asks for them. (4) A quality pass that
  kept its boundary layers ranks above any that lost them, as it did before. (5) A cell with next to no volume counts
  as an error in the quality loop. checkMesh fails such a cell for its aspect ratio, and the loop took it for a valid
  one: the narrow patch of the saw tutorial, now refined, had one with all its points on the flat wall, which only the
  passes for face-tet failures happened to clear.
- **Repair of single faces, layer stacks, cavities and shared edges** (`docs/MESH_REPAIR_INVENTORY.md`,
  `docs/SEVEN_REPAIRS.md`): faces that fail the tetrahedron decomposition are mended where they are, by moving,
  dividing and joining the cells round them, each trial undone unless every face it touches stays within the limits.
  Over the 62 regression cases the faces left fell from 4 322 to 828, and the damaged wall faces from 159 to 0.
  Narrow named patches of a snapped mesh are refined until they are resolved (`protectNarrowPatches`, on): the strip of
  the saw tutorial had 39 % of its area. `meshFaceTets` and `meshLayerWalk` measure the written mesh.
- **The repair of the layers has a budget, so a mesh that cannot be mended finishes in minutes.** The rounds that
  thin the layers at failed places, the stages that give them up there and the further quality passes each cost a
  mesh, and nothing limited their number but the clock: a propeller with layers on its blades and none on their
  thin edges went through 39 meshes in two hours and was stopped by the two-hour limit; a blade root of 240 000
  cells went through 37 in 13 minutes, each quality pass through all the stages again. `boundaryLayers/repairBudget`
  (1.5) is what they may cost in whole meshes: on a mesh of a million cells or more a whole mesh counts 1, a
  window round failed places a tenth plus its share of the cells, a mesh put together from windows a fifth; a
  smaller mesh may take sixteen times the value in meshes (24; no test case needs more than 14). It counts for
  offset layers only; a snapped mesh's quality passes are limited by `maxRefinementPasses` as before. The budget
  is for repair that gets nowhere: each time a mesh has at most half the damaged wall faces there were when the
  count last began, the count begins again, and in all the repair may cost eight times the budget. (Counted
  once from the first mesh on, 1.5 ended two meshes that were being mended and had passed before: the TC1
  high-lift wing at 7 damaged faces after 22 551, 1 878, 657, 47 and 142, and the CRM-HL wing at 2 145 after
  31 432 and 5 104.) With the count as it is both pass from the GUI (TC1 11.4 M cells in 6:11, CRM-HL 15.1 M in
  20:22, 13 meshes), and the 62 regression cases are identical on OpenFOAM 13 and 14. Used up, the mesh
  with the soundest wall is made whole and written, and the log says so (`Repair budget: ...`). Counted in meshes,
  not seconds: the same case gives the same mesh on any machine. 0 is no limit.
- **Layers on one part of a body end cleanly where their wall goes on without them.** Where a layered wall met a
  wall without layers at anything but a sharp convex edge or a concave corner (a blade root running out into a hub
  without layers, a hub going on as a shaft), the layers rolled over the line at their whole thickness; the log
  warned, and a flow solver reached 2.6e7 m/s at such a blade root within 60 iterations. They now thin to nothing
  before that line as they do before a sharp rim (`boundaryLayers/taperToBareWall`, on; `no` for the behaviour
  before), and the log names the patch (`the layered wall goes on as hub ...`). Only towards a wall: at a flat
  boundary of the domain that is not a wall (an outlet, a run-in plane in front of a plate) they end as before.
- **Where layers thin to nothing beside a wall without layers, the last columns are one cell.** Thinning scales
  every layer alike, so the last columns before a rim held all the layers in a fraction of a micrometre: 14 cells
  of 0.04 to 0.2 um on faces of 0.25 mm, a volume ratio of 12 900 to the cell beside them, and the flow reached
  7e8 m/s in exactly those cells within 10 iterations. A stack under `boundaryLayers/rimOneCellBelow` (0.1) of
  the thickness asked for is one cell there; where one cell does not fit there is no column if the stack is lower
  than half a grid cell, and the layers stay otherwise (0: the layers to the end).
  This also applies at sharp rims (`rimClearCells`), so meshes with such rims change.
- **Layers several cells thick no longer leave dents where they cannot be kept.** Where a column of layers cannot
  be made, the layers are thinned towards the place, to a tenth of their thickness. With layers of 1.2 mm on cells
  of 0.125 mm (a propeller's blade tips) a tenth is a whole cell, and a column that still cannot be made leaves the
  wall that far off the surface: a damaged wall, which every later stage then tried to mend, in vain (22 faces,
  two faces with the wrong orientation and skewness 14 in the mesh written). They are now thinned to a tenth or to
  0.4 of a grid cell, whichever is less, and a stack thinned to under `rimOneCellBelow` is one cell, as beside a
  bare wall. The same propeller: no damaged wall, no validity error, skewness 3.5, 14.06 million cells in 5.5
  minutes. Meshes whose layers are thicker than four cells where they fail change.
- **The repair keeps the bad cells at the wall before it gives up more layers.** Of the stages that follow when
  thinning does not mend a wall, the one that keeps bad cells at the wall came last, after three that take the
  layers away in a wider strip each time and refine the cells there. It now comes right after the first of those:
  what is left where the layers are gone is not the layers' doing. A blade root on a hub without layers: sound
  after 11 meshes instead of 17, 55 s instead of 1:27.
- **A mesh put together from windows is judged with the cells it was made with.** The wall check measured it
  against the octree of the last window, which may have the cells refined where the mesh kept was made before
  that: half the cell size, so 22 damaged faces counted as 184, and a whole series of rounds began again for it.
- **Cells with one neighbour no longer stop a solver at its start.** A pyramid split off behind a wall face has
  one neighbour and one wall face, two directions where a least-squares gradient needs three; OpenFOAM divides by
  a determinant that is rounding error, and for one such cell in five it is exactly nothing (a floating-point
  exception before the first iteration). The repair for it divided the wall face into triangles round its centre
  and judged the result by the directions to their centres. OpenFOAM 13 and 14 take the direction to a wall face
  along its normal, the same for every triangle of a flat face, so the repair did nothing there: of 13 cells
  repaired on a blade tip of 900 000 cells, 11 were still singular in OpenFOAM and one stopped the solver. Such a
  pyramid is now divided into parts round the line from the centre of its wall face to its apex, one per side;
  each part has the wall, the neighbour and two other parts beside it. The same mesh has no singular cell, by
  OpenFOAM's own matrix, and the flow starts with least-squares gradients.
- **Large meshes are put together from their pieces instead of being made again.** Once the windows round the
  failed places (next entry) were settled, the whole mesh was made once more with what they had settled, and
  again where that left damage. Now each window's mesh is joined into the whole mesh made first: the faces both
  have are matched, the cells inside them exchanged, and the join is checked (the same volume, closed, open
  nowhere but at a wall). Where a window cannot be joined the whole mesh is made again as before;
  `CFMESH_WINDOW_REMAKE` in the environment asks for that. The marine propeller below (18.7 million cells) takes
  10 minutes instead of 51 from the GUI on 32 threads (with all the entries of this section), with one whole
  mesh instead of three; its wall lies as close to the surface as before. A delta wing of 6 million cells takes
  2.0 minutes instead of 4.2, a ship hull of 4.7 million 1.9 instead of 5.9.
- **The last repair mends its places apart from each other, many at once.** It took all of them as one part and
  went through them in one order, 6 of 32 threads at work. The cells round each place are repaired on one thread
  as a mesh of their own now (in meshes of the size from which windows are used; smaller ones as before).
- **Shorter steps:** the nearest-triangle search skips grid boxes and triangles that cannot be nearer than the
  best so far (40 to 60 % less work for the distance field and the cut positions); which surfaces face each other
  across a gap is kept from round to round, as is the octree; the feet of the layers are moved as soon as those
  they wait for have moved; lists are filled on several threads. The meshes are the same, bit for bit.
- **The quality pass and the last repair take about half the time, for the same mesh.** Face splits are judged
  before the mesh is touched (it was split, measured and put back for every try); the last repair stops looking
  at a place once a change passes, and no longer allocates in its inner loop.
- **A wall of many CAD faces no longer slows the quality pass down.** For every wall face the nearest point of
  its patch was looked for in each piece of the patch in turn, the far ones in a box that doubled five times: on a
  high-lift wing of 1078 pieces that was 29 of 50 minutes. Pieces whose bounding box is farther off than the
  nearest point found so far are left out; the result is the same.
- **No layers from the open rim of a mesh made round failed places.** Such a mesh ends at whole faces of the grid,
  and no layers are made near that rim. A coarse cell at the rim reaches further in than the fine cells at the wall
  are wide, and its face counted as a face of the layers' outer edge: a 20 mm face 26 mm off a turbine blade got a
  column of layers down to one point of the trailing edge, and the sides of that horn were wall faces up to 23 mm
  (18 cells) off the blade. They were counted as damage, so no such mesh passed, but the rounds went on for them:
  on a high-lift wing and a turbine the worst face stood 7 to 47 cells off in round after round. A face of the
  grid that nothing has cut and that lies off the layers' outer edge by more than a quarter of its own size is
  the rim. Whole meshes do not change.
- **A needle triangle in a symmetry plane no longer decides on which side of a wall a point lies.** A far field cut
  by a plane close to a body's root can come out with needle triangles in its flat cap, along the edge with the
  body: 2 mm long and 2e-8 m wide on a high-lift wing, with one point 8.5e-8 m off the plane. Such a needle
  faces any way, the surface's feature edges make it a patch of its own, and it was not taken for part of the
  flat boundary, which is cut by its plane and kept out of the distance field. A grid point beside it took its
  side from it. On that wing one grid point 24 mm behind the fuselage's tail tip came out inside the body once
  the cells there were 4 mm, a pocket with wall faces 23 to 28 mm off the fuselage stood round it, and no round
  of repairs could mend it: the run never ended. A patch of needles (no triangle wider than 1e-4 of its
  length) with every point in the plane of such a boundary belongs to that plane now, and the log says how many
  there are. New regression case `needle_in_symmetry_plane`: before, "THE WALL OF THIS MESH IS DAMAGED" after 37
  meshes with faces up to 83 cells off; now 24 704 cells that pass the mesh check. The other cases do not change.
- **No wall face through a corner point of the surface three times.** With the wall cut on the surface itself, a
  cut face is divided along the sharp edges that meet at a corner point inside its cell, one face for each part
  between them. The edges at the corner are taken in order round the surface's normal there, and where that
  normal looks the other way than the cut face (where a wing meets a fuselage, concave and convex edges at one
  point) the walk left the corner by the wrong edge each time and ended as one face through all the parts, the
  corner in it three times. On the high-lift wing that was one face in 51 million, and the only thing left for
  the mesh check to refuse ("faces with invalid vertex labels"). Such a result is walked again the other way
  round, and kept whole if that does not give simple faces either. Regression case `propeller_cut_cells` had
  such faces too, which the repair took out later: its mesh changes in a few faces (same 460 691 cells, same
  largest skewness and angle), the other 60 cases do not.
- **A run on a surface of millions of triangles starts far sooner.** On a car body of 8.5 million triangles in
  558 patches the step before the first cells took 805 s at 12 threads and takes about 45 s now. The search for
  the gap at each triangle goes through a tree instead of a grid of a hundred million boxes, the layer settings
  are read once instead of once for each patch, and the first levels of the grid, where a box holds all the
  triangles, use all the threads. The mesh is the same.
- **The quality loop may refine bad places round a body in a large far field.** The smallest cell it may refine
  to was `maxCellSize`/256 unless `meshQuality/minRefinementCellSize` said otherwise: 16 mm in a domain with 4 m
  cells, where the wall has 1 mm cells, so no place could be refined at all (nor could a place where the layers
  fail and thinning gains nothing). The default is now also no more than a quarter of the smallest `cellSize`
  asked for.
- **Of two meshes with a damaged wall, the one with far fewer damaged faces is kept.** The distance of the worst
  face came first: a turbine's mesh with 11336 damaged faces at 2.4 cells was kept over one with 756 at 4.4, and
  the next stage began from the worse one. A quarter of the faces or fewer wins while the worst is under three
  times as far off. On meshes large enough for windows the stage that ends the layers at every sharp edge is
  left out: it acts on the whole mesh, not at the damage, and left more damage than it found.
- **Face splitting no longer gives up on a large mesh.** Splits that make a cell worse are taken back and the
  rest tried again, six times; on a propeller 70 cells of 320 000 were still worse then, and all 260 000 splits
  were undone. It goes on now, with the cells beside those taken back as well.
- **Large meshes are no longer made whole for every try at the places where the layers failed.** From a
  million cells on, the rounds of the retreat and of the layer fallback are made on the grid round the
  failed places alone (a "remesh window": the places, and a rim round them wide enough that its open edge
  does not reach them), and the whole mesh once with what they settled; where it still has damage, the
  rounds begin again from it, up to four times. A marine propeller (VP1304, 18.9 million
  cells, 18 layers, a 0.3 mm gap under each blade root, trailing edges thinner than a cell) never came out
  sound before: tens to hundreds of damaged wall faces after an hour or two. It passes `checkMesh` now with no damaged
  wall face, in 52 minutes on 32 threads (18 windows and 3 whole meshes).
  Where more than 0.6 of the cells lie round the failed places the whole mesh is made as before. In these
  meshes the repair gives every place the same number of rounds whatever is elsewhere in the mesh.
  `CFMESH_RETREAT_WINDOWS` is the number of cells from which windows are used (0: never).
- **Where a large mesh with offset layers is made again, the last repair no longer takes cells out at the wall
  that leave it more than half a cell off the surface.** A bad cell taken out with its column left a lump, and
  the cells round the lump went after it (93 damaged wall faces before that repair, 792 after). It stays, and
  counts as a place to mend like a damaged wall face, as does every other face or cell `checkMesh` would
  reject. Where taking the layers away does not mend a place, its cells are refined one level (a cell wrapped
  round a blade edge thinner than itself). The fallback's last stage, which keeps bad cells at the wall, does so
  at the bad places alone. A place is looked at ten times at most. These rules hold from the same number of
  cells as the windows; smaller meshes are made as before.
- **A large mesh that passes is kept.** The quality loop made it again for faces between the skewness aimed at
  (3.5) and `checkMesh`'s limit (4): all its rounds once more for little.
- **Pockets of cells joined to nothing are taken out** by the last repair (100 cells at most each, and at most
  a ten-thousandth of the mesh).
- **A pyramid split no longer puts a point far outside the mesh** where the cell it splits has next to no volume.
- `CFMESH_TIMINGS=live` prints each timed step as it ends.
- **Threads that wait stay awake while the machine is the mesher's own, and sleep on a busy one.** On a busy machine, or
  with more threads than a step can use, waiting threads took the processor from the working ones: 32 threads were slower
  than 8. Asleep, 32 threads take about 0.8 ms to start a step, which is most of the time of a small mesh. The mesher
  watches how long its threads wait for a processor and chooses. `OMP_WAIT_POLICY` or `GOMP_SPINCOUNT`, if set, decide.
- **Closely packed bodies are no longer turned inside out.** Which way a closed body faces went by the grid
  points near it, weighed against the octree, which takes the inside of a body for flow; with less flow
  than solid near a body its inside was meshed. A closed body that lies inside the enclosure and crosses
  nothing now faces out of itself. A tube packed with 60 spheres: 46009 damaged wall faces before, none
  after. Where the gaps between bodies are under a cell they are closed, as before.

- **The cut-cell repair no longer repeats itself on the whole mesh where a change reached the edge
  of the part it took out.** It repairs the cells round what is above the targets (5 rings) as a
  mesh of their own; where a change reached the outer rings, it took 12 rings, and where those were
  more than a third of the mesh it threw the part's rounds away and repaired the whole mesh. Chain
  merges up layer stacks of 14 to 18 cells reach past 5 rings in nearly every pass. Now the part is
  taken larger only round the cells where a change reached its edge (12 rings there, up to three
  times), and the whole mesh only after that. A VP1304 rotor of 18.7 M cells ran the 40 rounds on
  2.1 M cells (55 to 78 s) and then again on all of them (132 to 159 s) in every pass; a propeller
  of 3.8 M cells now repairs 1.05 M instead of 3.8 M, a NACA 0012 of 0.65 M cells 0.12 M instead
  of 0.65 M. Any part whose outer rings stay as they were gives what the whole mesh gives, so the
  meshes are the same, bit for bit (both cases on 1, 8 and 32 threads, the regression on
  OpenFOAM 13 and 14). With `CFMESH_TIMINGS` the timings list the CPU time and the threads busy
  of each scope, of each step and of the parts of the repair's rounds.

- **A mesh with a wall in the wrong place no longer passes, and the mesher repairs it where it can**
  (`boundaryLayers/layerFallback`, on by default). checkMesh passes a mesh whose wall stands off the
  surface. The mesher now counts the wall faces with a point more than half a grid cell off the input
  surface, and the thin parts that most of is not in the mesh.
  - With offset layers, where the retreat's rounds do not keep the layers, or three meshes in a row have
    such a place: the stacks are ended at the sharp edges (as `knifeEdgePartFraction 1`), then left out
    within 1.75, 3.5 and 7 cells of the places that stay damaged. The soundest mesh made is the one kept.
    NACA 0012 with a thin trailing edge at 0, 4 and 12 degrees: wall up to 7.9 mm off before, 0.007 mm
    after; a finite wing 1.56 mm before, 0.000 after.
  - Cut cells without layers: a part thinner than a cell that vanished is kept (as `cutCell/cutThinParts`),
    and a mesh with up to 100 damaged wall faces is made again without taking bad cells out at the wall.
  - What is still damaged fails: `FAIL(wall-damage)` or `FAIL(wall-missing)` from `run_mesher.sh`, and a
    message in the GUI with the place, the distance and what to change. `run_summary.json` has
    `wallDamagedFaces`, `wallDamageCells`, `wallDamageDistance`, `wallDamagePatch`, `wallDamageAtHole`,
    `wallMissingPatch` and `wallMissingShare`.
- **No pockets of wall in the flow behind a surface that passes through itself by a hair.** Where the
  two sides of a thin edge cross by a thousandth of a millimetre, as the triangulation of a tiny
  rounding can leave them, the normals there point the wrong way, and every grid point that has
  that spot nearest, up to millimetres out, was taken for inside the body. With flat boundaries cut
  exactly nothing corrected that. Grid points that contradict a neighbour about their side (their
  distances from the surface add up to more than the edge between them is long) now take it from
  the winding number of the whole surface. The tip of a ship propeller's blade on 4 threads: 1.5 minutes and a sound
  mesh instead of 11 minutes and a failed one. Meshes of sound surfaces do not change.
- **The layer fallback skips its first step where it cannot act** (no sharp edge along a grid
  direction near a damaged place): it made the same meshes over again, 25 minutes for a propeller.
- **A body larger than the domain** (a block of terrain under a box): the patch types in `renameBoundary`
  now tell it from the enclosure where the surface alone does not. Walls all over against a piece with an
  inlet or a far field is a body. Before, such a mesh was wrong throughout and passed.
- **"Complex eigenvalues detected" no longer stops the mesher** (a turned cube with the legacy layers):
  where rounding makes OpenFOAM's cubic fail on a symmetric tensor with a double root, Jacobi rotations
  give the values instead.
- New setting `boundaryLayers/gradualRetraction <ratio>` (offset layers, 0 = off by default,
  otherwise 1.5 or more; 3 is a good value). A column whose layer cells would be invalid was
  made as one cell from the wall to the layers' outer edge (only a tall column could join its
  failing first layers and keep the rest), and stood beside columns with every layer: with 14
  layers from 1e-5 m a cell 400 times as high as its neighbours, its sides in one strip per
  layer. With a value, any column that fails in its first layers joins only those into its
  first cell; a small outer-edge face merged with its neighbour is taken apart again where each
  alone needs fewer joined layers; round every first cell that takes several layers the columns
  beside it join their first layers ring by ring until no first cell is more than the ratio
  times as high as its neighbour; and the side between two such cells is one face, not strips.
  Fans, columns on a fan's ray, columns pinched at the wall and columns with a bent edge at a
  sharp edge are left as they are. Measured on a propeller rotor (3.6 million cells, 14 layers
  from 1e-5 m to 4 mm), off -> 3: faces above 70 degrees 14 448 -> 373, the worst 89.8 -> 79.6;
  columns without layers 8618 -> 2159; neighbouring wall cells more than 100 times apart in
  height 22 619 -> 92; face-tet failures 8520 -> 3899; mesher time 268 -> 113 s. The price is
  the first cell: as asked on 87.4 % of the wall against 97.7 % (97.0 % with 8). Rotor 37: faces
  above 70 degrees 2204 -> 1651, wall faces off the surface 9 -> 0, 326 -> 209 s. A
  rotating-frame flow run whose forces blew up at iteration 31 on such a mesh ran 150
  iterations with 3 (111 faces above 70 degrees, no bounding, thrust 3626 N). All 30 offset-layer regression cases mesh valid with 3.
  Off, meshes are byte for byte as before. New regression case
  `bar_leaning_thick_layers_gradual_retraction`: a leaning bar with 12 thick layers and ratio 3
  (faces above 70 degrees 87 -> 12, 333 columns stepped). The 50 earlier regression cases are
  unchanged on OpenFOAM 13 and 14. Design note: twenty-first round of
  `docs/design/layer_fallbacks.md`.
- The wall check on a patch that is cut in part and flat in part. A flat part that lies in a
  boundary plane of the domain is taken as a plane by the cut and left out of its distance
  field, and the wall check measured every point of a patch with a cut part against the cut
  parts of the surface only. A point on such a flat part then stood as far off "the surface"
  as the nearest cut part, the patch's own curved side or another body. The count in the log
  was wrong, and with offset layers the faces nearest to a layered wall were handed to the
  layers' retreat (`boundaryLayers/retreatClear`) as lumps of wall next to it, which thinned
  the layers there round after round. Now a patch's points are measured against the cut parts
  and the patch's own. Measured on a propeller in a cylindrical rotor region with flat end
  caps (one patch, 2.6 million cells, 6 layers 4 mm thick): before, all 8448 cap faces counted
  off the surface by up to 0.24 m, about 2200 of them handed to the retreat, six rounds, the
  layers thinned round both ends of the shaft and to a fiftieth at places on the blades (layer
  cells 4 to 20 um thick beside cells of 1.5 mm), 335 propeller faces off the surface at the
  end, 1268 faces with an interpolation weight under 0.05, 5856 cells with a small determinant,
  a smallest cell of 2.9e-14 m3, and a rotating-frame flow run that diverged in those blade
  cells from about iteration 80. Now 24 cap faces off by up to 0.75 mm (the caps' rims), one
  round of retreat for 3 places, no propeller face off the surface, 160 such faces, 8 such
  cells, a smallest cell of 2.3e-12 m3, the layers as asked on 97.8 % of the wall; the same
  mesh settings ran 600 iterations without trouble with `retreatClear no`, which gave nearly
  the same mesh before this fix. Rotor 37 with offset layers comes out as before (the same
  points, cells and counts). New regression case `sphere_in_capped_cylinder_offset_layers`: a
  layered sphere in a capped cylinder, where the layers were thinned to a tenth over the whole
  sphere for 596 such faces (first cell 0.5 mm for 5 mm asked) and are now as asked. The 49
  earlier regression cases are unchanged on OpenFOAM 13 and 14.
- The quality loop counts the internal faces between cells of very different size: the mesh
  check's interpolation weight under 0.05, a cell twenty times smaller on one side of the face
  than on the other along its normal. The count and the least weight are in the log's
  "Quality pass" line and in `run_summary.json` (`lowWeightFaces`, `minWeight`), and between
  two passes that are equal in validity errors, skewness tier and face-tet failures the one
  with fewer such faces is kept. A layer cell that is only flat does not count: it lies
  between cells like itself (a wing section with 30 layers has 79 000 cells with a small
  determinant and none of these faces to speak of, and runs).
- New setting `boundaryLayers/retreatOneCellBelow` (offset layers, off by default). Where the
  retreat has thinned a column's stack to no more than that many first layers, the column is
  made as one cell and the layers are not squeezed into that height. The log counts such
  columns either way and names the setting. Off by default because on Rotor 37 a value of 1.5
  takes the layers off 4 % of the blade tip for no gain, on a mesh whose flow results are
  validated as it is.
- Symmetry planes: points within round-off of an input plane (64 machine epsilons of the domain's
  size: 1.4e-11 m in a 500-chord disk) were left where they were, so a few trailing-edge faces of
  a NACA 0012 section turned by 4 or 12 degrees stood off the plane by 4e-7 in their normal and
  checkMesh failed ("Symmetry plane 'side1' is not planar"). Right before the mesh is written (and
  in the validity gate's repaired mesh) those points are now put exactly onto the plane; during
  meshing they are still left alone, so the meshing path is unchanged. The turned section now
  passes checkMesh at 0, 4, 8, 10, 12 and 15 degrees (4 and 12 failed). Of the 49 regression
  cases only `sBendOctree` changes on OpenFOAM 13 and 14: 9696 points move by round-off, cells,
  non-orthogonality (73.596), skewness (3.0817), minimum volume and the boundary audit are the
  same as before.

- Offset layers where a sharp edge with a fan of wedge columns ends in a corner among edges
  without a fan (a wing's trailing edge at a flat tip). A foot in that corner lies on all the
  edges there and now counts as standing on the fan's edge: taken for one of the others, the
  columns over the corner with feet there and on the trailing edge were no wedges but columns
  on a wall face without area, pinched, made as one invalid cell each and absorbed by the
  final repair. And a face whose wall image is turned over or without area no longer has its
  feet on a fan's edge put into the mean of its feet: it is pointed only into a point where
  all of them stand already (the corner). The faces round the corner had moved the feet they
  share with the fan's wedges off the edge, and those wedges then had no column. Measured on a
  NACA 0012 wing with flat tips and 12 layers 10 mm thick (1.35 million cells): faces off the
  surface from 192 (farthest 2.1 mm, layers lost at 4 places) to none, and no wall point off
  the walls (2.1.0: up to 0.7 mm); with the layer retreat on, one meshing pass instead of
  eight (228 s to 17 s on 32 threads), where 2.1.0 still left 682 faces off after its last
  round (2.0.0: 159 faces off, farthest 2.1 mm). Coarser variants of that wing: 76 to 0, 86
  to 0, 302 to 77 (the 77 under 0.13 mm along the trailing edge), 325 to 76. Of the 74 stress
  meshes only the two blades on a hub seam change: three and two more faces of the layers'
  outer edge keep their layers, still with no face off the surface. Of the 144 runs of the
  robustness suite only two with offset layers change (`acute_notch`,
  `coincident_with_boundary`): 8 and 10 more faces keep their layers, with no face off the
  surface that 2.1.0 does not leave too. The 41 earlier regression cases are unchanged on
  OpenFOAM 13 and 14.
- Cells closed by topology at the end of meshing, as OpenFOAM's `zipUpMesh` does: where a point
  of one face lies on an edge of the next face of its cell, which does not have it, the point
  now gets into that face, wherever such points lie in a straight line along the edge. No
  point moves and no face changes its shape. `checkMesh -allTopology` called such cells open
  ("may be fixable using the zipUpMesh utility"); the standard check passed them. The corner
  above left two on the wing (a foot moved into the corner makes the side of its column run
  along the trailing edge over the feet of other columns); now none. Open cells whose points
  do not lie in a line are left as they are, as in 2.1.0 (on the regression meshes 48 at the
  fans in blocks of a turned box and 5 on a swept wing), and so are cells with an edge in more
  than two of their faces. No regression, stress or robustness mesh changes by it.
- Offset layers at a corner where a fan's edge meets another wall (a wing's trailing edge at a
  flat tip): two feet that both stand on the fan's edge and lie within a ten-thousandth of the
  shorter of their hairs of each other are now one point. A foot stood 0.00026 mm from the
  corner point beside it: on the fan's edge by the test that finds the edge, apart by the test
  for coinciding images. The wedge between them had a face without area, no column fitted
  there, and the final repair left a lump of wall one cell high at the corner. On two coarser
  variants of the wing above (cells of 4 and 6 mm at the wall, first meshing pass), faces off
  the surface from 72 (up to 3.9 mm) to 23 (up to 0.056 mm), and from 142 (up to 3.9 mm) to 64
  (up to 0.56 mm).
- Offset layers in front of a sharp convex edge without a fan (a blade's knife-sharp leading
  edge slanting through the grid, a corner of a blunt trailing edge). The hairs of such a
  column's cap points run to the edge and its feet spread along the walls on both sides: its
  wall face is a strip a few hundredths of a millimetre wide with the cell's centre far to one
  side (skewness 7 to 17 on Rotor 37). Where neither layers nor one valid cell fitted and no
  join with a neighbour helped, the final repair removed the cell: a lump of wall as high as
  the layers. Now, where every foot of such a column lies within a tenth of its hair of one
  line of sharp edges, and the feet put on that line stand in one straight line, the column
  stands on the edge like a wedge of a fan: one cell without a wall face, with its feet points
  of the line that every face along the edge takes. A row of such columns along the edge goes
  together. Kept only where every column moved is a valid cell with its boundary faces within
  the skewness limit and every column that shares a foot with them is as valid as before. On
  Rotor 37 (offset layers on every wall, cells of 1 mm at the walls) 30 columns stand on edges
  in the first meshing pass, which loses the layers at 21 places instead of 28 (5 columns
  absorbed by the final repair instead of 8); on the propeller 17, which loses them at 5 places
  instead of 7 and refines the cells nowhere (2.1.0: at 2 places).
- The layer retreat takes the layers away a round sooner where they are as thin as a tenth of
  their thickness already (towards the rim they share with a wall without layers, in a narrow
  gap): thinning them to a tenth changed nothing there, and the round after took them away. A
  lump of the wall check there, under a fifth of the layers' thickness and not at a sharp
  convex edge, now has the layers taken away at once where that round is sure to come and to
  find the lump as it is: another place of the same round thins the layers to half or less,
  and no place of the round that is not such a lump reaches as far. Rotor 37 now meshes in two
  passes instead of three (its second pass had one such place, 0.023 mm high at the rim of a
  blade's tip), with 159 faces off the surface in the end, up to 0.018 mm, as with 2.1.0, and
  182 cells fewer; on 32 threads about 40 s instead of 53 s, measured side by side. Taking the
  layers away at every such place made worse meshes of a long pipe whose layers end at its open
  ends and of a blade leaning in a gap; both are as with 2.1.0.
- Of the 74 stress meshes only the blade on a hub seam changes by these three (one point fewer
  where two feet merge, 3 more cells, still no face off the surface); of the 144 robustness runs
  three with offset layers change, all better or the same: `coincident_with_boundary` meshes
  in one pass instead of three (17 faces off the surface in its first pass and 34 in its
  second, now none), `thin_plate` in one instead of two (16 faces off in its first, now none),
  and `cube_rotated` has one column on an edge. Of the 42 regression cases only
  `box_fans_in_blocks` changes, by the merged feet (10 points fewer in its first pass, one cell
  fewer left open by topology, 47; the same faces off, cells and quality).

- Fans in blocks (`boundaryLayers/knifeEdgeFansOblique`, experimental) with layers many cells
  thick: every point of a fan's lattice now stands where its place says. A fan in blocks is a
  lattice round the sharp edge: rays at whole bands of the turn and planes at whole steps along
  the edge, with a cone of points beyond each end of the edge in a corner. A point of the
  layers' outer edge near a ray or a plane is put on it by its place (band, step) while it stays
  where the cut made it, up to a tenth of a band away; the points the fan makes on the edges of
  the cut were placed by those labels, on each line of sharp edges anew. With layers eight cells
  thick the two drifted apart: faces turned over or without area by their places, blocks with a
  point on the wrong side of a plane, the fans of two edges disagreeing about a point they share
  at a corner. Now each point put on the lattice keeps a second position, where its place says
  it stands, and everything the fan decides is decided there: which side of a ray or plane a
  point is on, where an edge of the cut crosses it, and the place of a point on the fan of
  another edge (worked out from that position, not found again by nearness). A point made on an
  edge of the cut stands on the edge at the same share of its length. A point is only put on the
  lattice where no face would turn over or lose four fifths of its area by it. Along a ray or a
  plane a face is divided at every pair of points it has there with the face between them, also
  where the face touches the line from outside at one point or reaches beyond a fan's end twice,
  and again after a division; the point where two fans' ends meet over a corner is made on the
  straight line between the two points beside it; a cut that would leave a piece without area is
  not made. A grid-aligned edge that ends in a corner where a fan in blocks ends gets one too.
  Measured on a box turned against the grid with 12 layers 0.1 m thick on wall cells of 12.5 mm
  (the case under Known limits in 2.1.0): in the first pass, cells of the columns not valid as
  built from 173 (99 of them not closed) to none and faces of the layers' outer edge without a
  column from 38 to none; in the end, faces off the surface from 2449 (up to 7.9 mm, at 75
  places after seven meshing passes, 134 s on 4 threads) to none in one pass (4 s). A second box
  (15 layers): 2235 faces off to none, 514 s to 3 s. On 81 bodies turned against the grid (five
  boxes, a cube, a triangular and a hexagonal prism, a tetrahedron; 12 layers 0.1 m thick, 15
  layers 0.15 m, 6 layers 0.05 m; wall cells of 10, 12.5 and 25 mm), whole pipeline: 80 clean in
  one pass and no face off the surface on any (the one with a second pass: 2 faces without a
  column in the first), against 6 clean, 144 627 faces off in the end and 6 not finished in 15
  minutes before; 3067 faces of the layers' outer edge without a column in the first pass to 2,
  columns made as one cell from 2126 to 171. On 18 more (a pentagonal prism, an octahedron): no
  face off the surface, one pass each.
- With the fans in blocks, a blunt convex edge that ends where sharp edges meet counts as a
  sharp edge (walls turning by 40 degrees or more; under `knifeEdgeAngle`, 70 by default, it is
  no sharp edge otherwise). The sharp edges turn a corner there; with the blunt edge as a third
  line the vertex is a corner of the lattice like a box's, each fan ending at a plane across
  its line. Left blunt, the two sharp edges were one line turning by the blunt edge's angle at
  the vertex, with no plane across it there: the points beyond were held at the vertex as
  points of one fan and the blocks beside it stood on a point. A hexagonal prism (rims sharp,
  six side edges of 60 degrees): 3 to 45 faces without a column in the first pass on nine
  variants to none on eight and 2 on one; an octagonal prism (45 degrees): 2 to 12 to none.
- With the fans in blocks, a narrow column for which one cell does not fit gets its layers. A
  face of the layers' outer edge under a tenth of a grid face that is not tall gets one cell
  rather than layers; beside a fan its points stand up to a tenth of a band off their ray with
  their feet on the sharp edge, so the column leans across its own width on the way up: as one
  cell its lowest side pieces do not see its centre, as layers every cell sees its own. Left
  without a column, one such face (4.6 mm by 42 mm, 99 mm of layers) made a hole of 45 faces in
  the layers of a hexagonal prism, which six rounds of the layer retreat widened to 17 places.
- With the fans in blocks, a line of sharp edges that turns at vertices where no other sharp
  edge ends (a round rim; a prism whose side edges turn by less than the 40 degrees from which
  they count as sharp) is one lattice all the way round. The place along the line runs between
  the planes that halve the turn at each vertex; measured on each edge by the foot of the
  perpendicular, the wedge of space beyond a vertex (52 mm wide at 0.1 m from a vertex of 30
  degrees) had the vertex's one place. Each vertex where the line turns has a plane of the
  lattice, the edges between two such planes counting as a whole number of steps, and where
  the edges are shorter than a step a plane lies at every second or third vertex; a block of a
  fan across a vertex stood on feet on both edges, a bent line, and about half of those blocks
  had their lowest cells inside out. And beside the fan's last ray the points over the wall
  stand along the line as the ray's points do: over the blunt edge under a vertex the ray's
  points stand to both sides of the vertex along the rim, the wall's points below them stood on
  the blunt edge, and the feet of the column between them crossed. Prisms of 8 to 24 sides and
  rims of 36 to 360 sides with layers 0.05 to 0.15 m thick on wall cells of 10 to 25 mm, 54
  bodies: in the first pass 271 cells not valid as built to 3 and 77 faces without a column to
  none; clean in one pass 13 to 51; faces off the surface in the end 12 544 on 14 of them (up
  to 99 mm) to none. Lines that do not turn are measured as before: the other 99 bodies of the
  family of turned boxes and prisms keep their meshes bit for bit.
- Final repair on walls with offset layers: a cell that passes the mesh check is not absorbed
  into the wall where its pit would show in the wall check (deeper than a twentieth of the
  width of the wall it stands on). Whole layer columns were kept already; a single layer cell
  of a column on a narrow strip of wall, a tenth of its neighbours and 2 to 4 mm high, was no
  column by that test and was taken into the wall for a face at 82 to 85 degrees where 80 is
  the target, and the cells above it after it. A turned cube with 15 layers and fans in
  blocks, a mesh with no invalid cell: 5 such cells absorbed, three of them one on another (a
  pit 7.6 mm deep, 27 faces off), the layers retreated from it and the next pass absorbed
  another (6 faces 3.7 mm off in the end); now none absorbed and no face off in one pass, with
  0 validity errors and max skewness 3.50 as before (face-tet failures 1172 to 1471). A cell
  that fails the mesh check may still go.
- Final repair: where no change improves the worst face of a region and the face in question is
  a boundary face, it is combined with a face beside it in its plane if that brings faces within
  the targets, leaves nothing invalid and the worst face no worse. The repair judged every change
  by the worst face of its region alone. A sliver along an outlet had three outlet faces at
  skewness 3.56 to 3.60 and a face of 82.4 degrees to its neighbour that nothing mends (80 is
  the target); combining two of the outlet faces brings all three under 3.5, counted for nothing
  and was not done, and the quality loop refined there for a second pass. The change is judged
  with the cell's centre as the combined face leaves it.
- Final repair: a boundary point that slides in the plane of a flat patch does not cross the
  border of the flat part (of its distance from the line of each border edge among its own
  faces a tenth stays). The plane goes on beyond the border, the surface does not: on a flat
  wall of an octahedron a point 6.1 mm from an edge of the body, free to move 0.3 of its
  longest edge, slid 8.0 mm across the edge and stood 1.3 mm off the next wall (2 faces off;
  now none). Along the border a point slides as far as before.
- Face-tet failures: a wider repair as the last step of each quality pass. The repair that turns
  a failing face into a fan of triangles passed over every face under half the largest face of
  its cells (most of what fails: 1584 of 2498 on a wing), looked for the fan point on one line
  only, and undid every split of a cell for one more face above 70 degrees. After the cut-cell
  repair it now runs once more, wider: thin faces are taken; a fan is measured before it is made
  (no triangle more non-orthogonal than the face or 70 degrees, none more skewed than the face
  or the target); where the line has no point the fan point is searched off it, and kept away
  from the face's edges; a wall face that stands off the surface stays whole; and a split is
  kept only where no cell is worse. Nothing works on the mesh after this step, so the cells, the
  quality passes, the rounds of the layer retreat, the wall check and every maximum are those of
  the mesh without it. (In place of the old step, before the cut-cell repair, it cured as much,
  but the cut-cell repair then stopped short on one stress mesh, which took its second pass
  again; the old step stays as it was.) Face-tet failures over the checks, 516 meshes: 76 624 to
  45 926. Rotor 37 2604 to 2045, the propeller 2372 to 1089, the wings 2498 to 1517, 2419 to
  1506, 4541 to 2812 and 617 to 339, the two stress propellers 2612 to 1478 and 3817 to 2315,
  the 49 regression cases 7206 to 4189 in sum, 153 boxes, prisms and rims with fans in blocks
  99 512 to 16 892. One snapped case has one face more above 70 degrees (`elbow_90degree`, 274
  to 275); no other number of the meshes' quality is worse on any mesh, and no mesh has more
  faces off the surface. A split face is more faces: the smallest face of a mesh can be smaller
  (a wing 5.6e-11 to 7.2e-12 m2), and there are up to 3 % more concave cells and 2 to 16 % more
  faces of small interpolation weight (Rotor 37 1746 to 1853, the propeller 118 to 137). The step takes 2 to 5 % of a run (Rotor 37 on 16 threads 1.3 s of 45 s,
  the propeller 2.2 s of 41 s; not in the table under Speed).
- Outside the fans in blocks, the two rules of the final repair on absorbing and sliding change
  these meshes of the checks: `propeller_offset_layers` of the 43 regression cases there were (the one cell it
  absorbed stays; 7 faces off the surface, up to 0.20 mm, to 3, up to 0.11 mm), 8 of the 74
  stress meshes, none of the 144 robustness runs, and Rotor 37, the propeller and the two
  coarser wings above. Fewer cells are absorbed in every one of them, or as many. Faces off the surface in the end: Rotor 37 159 to 142, the
  propeller 11 (up to 0.21 mm) to none, the wings 23 to 16 and 64 (up to 0.56 mm) to 23 (up to
  0.055 mm), the two stress propellers 14 to 4 and 286 to 264. No mesh fails the mesh check or
  has a validity error, before or after, and max skewness stays within 3.5; by these two
  rules face-tet failures go up by 4 to 59 on four of the meshes (of 2400 to 3800 each) and down
  on five, before the last step above takes 21 to 54 % off each. The stress variant of
  `shallow_junction_flat_wall` that took a second quality pass by the slide rule (three outlet
  faces at skewness 3.6 that a slide across the border had cured) is back to one by the combine
  rule above: no face off (3 before these rounds), 187 face-tet failures (224), max
  non-orthogonality 81.9 degrees (83.8), 40 355 cells (40 360), 587 faces above 70 degrees (580).
  The combine rule changes that mesh and Rotor 37 (one cell and one concave cell more, nothing
  else) and no other mesh of the checks. The fans in blocks change the four regression and stress
  meshes that use them and no other: the box of `box_fans_in_blocks` from seven passes with 288
  faces off the surface (up to 3.0 mm) to one pass with none, its two stress variants from 2449
  and 2235 faces off to none, and the cells left open by topology (47 on that box, 5 on the
  swept wing, 1 to 25 on the stress variants) to none on all six.

- Offset layers: a column that cannot carry its layers and is not sound as one cell either is
  built in a few cells: its first layers as one cell, its last layers as one, and single
  layers between them where needed. The sides of a cell without layers are built in pieces,
  one for each layer of the column beside it, and the test of such a cell took each side as
  one face; a cell could pass with a side piece that does not see its centre, was built
  inside out there, and the final repair took the whole column into the wall (a lump of wall
  as high as the layers, and the whole mesh made again). Now each cell of the split is tested
  with its sides in pieces and its faces in triangles as the mesh check takes them. Three
  uses: a cell without layers with an unseen side piece is split, or joined with a neighbour
  as one sound cell or as a few cells; a cell without layers whose wall face would be skewed
  is split on its own before a neighbour gives up its layers for it; and joins of failed
  columns take a partner that gives a sound cell first. A propeller with 1.19 million
  columns, first pass: 44 cells not valid as built to 4, 59 places where the layers could not
  be kept to 6. The same propeller at half the cell size (5.9 million cells): 6 meshing
  passes to 4 (places 127, 45, 24, 11, 7 to 32, 15, 7) and about a third less run time.
  Rotor 37: 5 columns absorbed in the first pass to 1. A wing: no retreat round where there
  was one. The stress set of 74 meshes: 77 retreat rounds to 70, 1029 faces off the surface
  at the end to 764, 61 cells absorbed in first passes to 44, no validity error.
- Fans in blocks: the last cells not valid as built on rims of very short edges are gone
  (a family of 153 bodies: 5 to 0; 151 clean in one pass for 148). The test of a first cell
  now follows the sharp edge between two feet as the built face does; a block's joined first
  cell takes in a layer that fails right above it; and where a failed block is taken apart, a
  face that carries no layers alone, or whose joined first cell would be inside out, stays
  with the part beside it as a smaller block.
- Face-tet repair: a second round as the last step. The first round takes back every split
  of a cell that got worse, so one bad split undid good ones in the same cells. The second
  round goes over the faces still failing and takes, for each, the first fan point whose
  split alone leaves both cells no worse; it is checked against the mesh the first round
  left, so nothing of that mesh gets worse. Face-tet failures: Rotor 37 2045 to 1481, a
  propeller 1089 to 915, a wing 2812 to 2737, the family of 153 bodies 16892 to 14609 in
  sum; no cell added or removed; 1 to 3 percent more run time.
- The same mesh on every run at any thread count, also for the four cases that varied on 8
  threads since 2.1.0 (`sBendOctree`, `singleOrifice_legacy`, `layer_rows_cube_snapped`,
  `layer_rows_airfoil_cut_cells`). The hair edges of the boundary layers were listed in the
  order in which the threads finished; the layer optimisation, the layer rows and the legacy
  layer refinement sum and number along that list. They are now listed in the order of the
  boundary faces, as on one thread: every 1-thread mesh is unchanged, and 30 runs of each of
  the four cases on 8 threads (10 each on 2 and 16) give the 1-thread mesh, where 20 runs
  gave 3 to 20 different ones. The legacy layer refinement numbered its new points in as
  many series as three times the machine's processors, so its mesh was numbered differently
  from machine to machine; it now uses 96 series everywhere, which is what the reference
  mesh has.

### GUI

- **Mesh lines on a plane cut.** A box of the plane cut on the Results page draws the edges of the cells it goes through, so that
  with adaptive mesh refinement the fine cells are seen to follow the surface. The lines are those of the mesh at each time. They
  are saved with the view: the recorded view and its video show them. A video of a view saved without them has the box too
  (`scene_frames.py --mesh-lines`), and so has a new snapshot.
- **Recorded plane cuts have no holes where the cells are split during the run.** A plane halfway through a flat mesh came to lie
  in the faces between the split cells, and OpenFOAM's cut left some out. With adaptive refinement the plane is moved a millionth
  of the mesh. It takes effect when the case files are written again.
- Videos drawn by the server: the numbers under the colour scale no longer run into each other
  (three plain numbers, as many decimals as the range needs).
- **The Monitor page: one large plot, and the solver output at the bottom.** *Single plot* fills the window with one plot and
  gives each of the others a tab; *All plots* shows them together as before. The solver output has moved into the dock the
  mesher log uses: its height is set by dragging, it no longer changes size while the run goes on, it can be filtered, and the
  other logs of the run can be read there. The Results page has it too.
- **Axes in every view.** The axes in the lower left corner were covered by an open log. They now stand above it, and are arrows
  that can be seen on a large screen.
- **Results.** The loading note stands in the lower right corner and no longer over the picture. During an animation it does
  not appear.
- **Standard terms on the Simulation and Results pages.** Labels, options, help and messages now use the usual CFD terms:
  *Compressible liquid*, *Backflow treatment*, *Non-reflecting*, *Volume fraction*, *Initial conditions*, *Torsional spring*. Three report
  sections say what they are for: *Axial turbomachinery*, *External aerodynamics*, *Propeller and rotor performance*. Only names
  changed: the settings mean the same, saved set-ups load as they are, and the files written for OpenFOAM are the same. Some column names in
  exported monitor tables follow the new names.
- **Axial turbomachinery: every plot type can be reached.** The last buttons were cut off at the edge of the panel.
- **Meshing a case again after a run.** The solver setup stays with the case, as it did; the question before it says so now,
  and how to keep the old mesh with its results. The Run dialog no longer offers *Continue* from results of the mesh before.
  With one core that run broke off at once; with as many cores as before it went on with the old mesh, still split among
  the processor folders, without a word. And no mesh is made while the solver runs on the case.
- **Heat with gravity: the pressure outside an opening falls with height.** A total-pressure inlet or a pressure outlet held the same
  pressure at every height, without the weight of the air outside. Between two openings of different height, or through one
  tall one, the air then fell through the domain, 12 Pa for each metre: warm fins open on all sides had the air running down
  over them, and a pool fire was pressed down on the floor. *Outside* now offers "Still fluid", the default, and "The same pressure at every height", with a warning where
  that lets the fluid fall. This holds for buoyant flow, for mixtures with gravity and for further fluid regions, with
  OpenFOAM 13 and 14. A heated shaft of 1 m draws 1.208 m/s, by hand 1.207. The temperature outside starts as the one at
  the start of the run, not as 288.15 K. **A setup saved before keeps its pressure and temperature, and gets the warning.**
- **Heat with gravity: a profile, a formula or a course in time for the pressure of an opening works.** It was accepted and
  written to a field the solver does not read there. What OpenFOAM has no condition for is said.
- **A profile of an inlet stays when the run starts from another result on the same mesh.** The inlet got one flat value,
  without a word; from a result on another mesh it was right.
- **Mixtures with gravity start with settings that hold**: pseudo-time and the relaxation of buoyant flow. A plain steady run
  of air in an open shaft failed within 25 iterations.
- **Free surfaces start where they were set, not at the next row of cells.** The cells that the starting level, box, sphere or cylinder
  cuts take their share of the liquid, and so do the faces of an inlet that lets it in up to a height; before, each took all or nothing
  (a level up to half a cell off, 2 mm in a channel 0.4 m deep; a drop of 4 cells over the radius 0.7 % too large, with steps; now within
  0.04 %). For every flow with several fluids or phases, on cut-cell and snapped meshes.
- **Boiling refrigerant from tables: pressure and temperature of each phase are kept inside the tables.** A boiling pipe with cut
  cells stopped after 0.93 s, when a cell with a vapour share of 1e-9 got colder than the table goes (325 K).
- **"More models and settings": a plain number is enough where OpenFOAM reads a value for every face.** `p0` given as 0 was
  written without the word `uniform`, and the run ended with "attempt to read beyond EOF".
- **Unite, subtract and intersect work on far more pairs of bodies, and no longer fold flat faces.** They use a geometry
  library that goes wrong in flat faces the other body cuts into: it leaves out a piece, puts in a piece of the wrong side,
  or lays triangles on top of each other, some upside down. The first two were refused ("no clean result"); the third was
  closed and of the right volume, so it passed, with only a yellow note. A disc with six blades had 143 mm2 of its flat
  sides upside down and its cut-cell mesh 24 wrongly oriented faces. Such a face is now taken out and filled anew from the
  rim the rest of the surface leaves, and bodies whose edges lie exactly on each other are turned together for the
  operation and turned back. Every result is now also held against the two bodies at some hundred points, besides
  being closed and of the right volume; one with a point on the wrong side is thrown away. Of 201 random pairs that
  overlap 71 were refused and 40 came out folded; now 7 and 5. Of 42 pairs with faces in the same plane 37 work, where
  most were refused. What is still folded is named by the note as before.
- **The list of patches shows the measured share of each wall with layers.** It showed the mesher's own count by points,
  which was 43 % on a wall with layers all over it, 100 % on a far field without any, and 0 % on patches that were meshed
  together with a neighbour. There is no number beside a patch that was not to get layers now.
- **Mesher tab: select parts, fit them, and turn the view about a chosen point.** A click on a part, in the view or on its
  name in the list, selects and highlights it (Ctrl+click: more than one), and *Fit selected* fits the view to it. A click
  on a name used to hide all other parts; a double click does that now. *Rotation point* in the toolbar (every tab), or
  *Rotate about this point* in the right-click menu: the view turns about the point clicked, which stays where it is on
  the screen.
- **Mesher tab, Slice: the position is readable.** The number box was 40 pixels wide with its arrows in it, and each arrow
  click moved the plane by a metre; it is wide enough for seven digits and steps by a ten-thousandth of the model.
- **Names of patches with values of their own are red** in Setup (layers, patch types), with a line above each.
- **Mesher tab, patch list: names are shown whole.** `Wall_Blade_1` to `Wall_Blade_5` all read `Wall_Bla…`.
- **Gemini and DeepSeek as assistant providers.** Assistant settings (⚙) lists "Gemini API (key)" and
  "DeepSeek API (key)" beside Claude and the OpenAI-compatible entry. Both are reached through their
  OpenAI-compatible endpoints (`https://generativelanguage.googleapis.com/v1beta/openai`,
  `https://api.deepseek.com`), so the tools, the two access levels and "List models for my key" work as for the
  others; Gemini's model names are shown without their `models/` prefix. Both think before a tool call and
  refuse the next request of the same tool loop unless what came with the call is sent back unchanged (Gemini:
  the thought signature inside the tool call; DeepSeek: `reasoning_content`), so their assistant messages are
  kept whole; OpenAI's are sent as before. Any other provider with such an endpoint (xAI, Mistral, OpenRouter)
  is used through the OpenAI-compatible entry with its address. `tests/gui/test_ai_providers.py` checks the
  addresses, the header, the tool loop and the model list against a stand-in server on the machine. Not tried
  with a real Gemini or DeepSeek key: whether Gemini takes every tool's parameter schema as it is, is open.
  No subscription entry for the Gemini command-line tool yet.
- **The wheel zooms on a page zoomed out below 100 %.** With the browser's zoom below 100 % (or a Windows
  display scale that gives a pixel ratio below 1) one step of the wheel, in either direction, sent the camera
  to the point looked at or to infinity and the view went blank: the bundled three.js r160 orbit controls
  divided the step by the pixel ratio rounded down, which is zero there. The bundled file now uses the form
  three.js has from r162, and one wheel event counts for at most three ordinary steps (a free-spinning wheel).
- **Measuring in the pre-processor.** Measure in the view's toolbar is a ruler: click two points on the surface
  for the distance between them, its parts along x, y and z, and the two points. Right-click a patch for the
  size of the box round the ticked patches (or round everything shown, on empty space), drawn in the view.
- **Units and scale, pre-processor.** "mm → m" and "in → m" are replaced by two lists (from mm, cm, m, in, ft
  to any of them) with Convert, and a plain "Scale by" field. The section shows the size of the geometry as it
  is now, so a conversion pressed twice is seen at once. The Mirror row no longer runs its tick box into the
  button.
- **Close gap (pre-processor).** A thin slit between an overhanging part and the surface under it (a propeller
  blade over its hub, 0.3 mm) needs cells far smaller than anything round it. Tick the faces of the slit that
  belong to the overhanging part (its underside and the wall at the back of the slit) and choose Close gap under
  "Chamfer, blend and heal": the faces are removed, the walls that ended at them are carried on to
  the surface below, that surface is cut along the line where they arrive and the piece of it now inside the
  solid is taken out. The surface below keeps its shape exactly (every new triangle on it is a piece of an old
  one). Several slits go in one step; the surface below has to be a patch of its own. On the PPTC VP1304
  propeller all ten blade-foot slits close in 11 s: closed surface, +110.95 mm³ (the volume of the slits).
  New file `tools/preprocess/close_gap.py`, ten checks in `tests/preprocess/test_surface.py`.
- **Fill corner (pre-processor).** Where a wall leans over another one, the flow runs out into a wedge too thin for
  cells and layers (the front of a propeller blade over its hub: 31 degrees at the narrowest). Tick the walls on both
  sides and choose Fill corner under "Chamfer, blend and heal": what a ball of the radius given cannot reach becomes
  solid, with a smooth rounding that runs out into both walls. Only where the walls stand closer than an angle (80
  degrees), fading out at the ends; the rest of the walls stays as it is. Curved walls, and several corners in one
  step. The sides of the rounding keep their walls' patches unless a result patch is named.
  New file `tools/preprocess/fill_corner.py`, checks in `tests/preprocess/test_surface.py` and `solid_features.js`.
- **"Fit ticked" fits the ticked patches again.** With the enclosure section open it framed the whole enclosure as well.
  In the Mesher tab, "Fit this patch to the view" in a patch's right-click menu does the same for one patch.
- **Right-click menu of a patch: two clearer names.** "Name this face" is now "Split off the face under the
  cursor and name it", and "Rename patch" is "Rename the whole patch".
- **The view turns all the way round.** A left drag used to stop when the view looked straight along the Y axis
  (the orbit controls keep one axis upright). The viewer now turns the camera itself, round the screen's two
  axes, with no limit; the X, Y and Z buttons set the view upright again. The same viewer serves every tab.
- **Origin axes and letters.** "Origin" in the view's toolbar shows or hides axes at 0 0 0, drawn over the
  model at a fixed size on screen. The axes in the corner of the view now carry the letters X, Y and Z.
- **Fit ticked (pre-processor).** A button in the view's toolbar, and an entry in the right-click menu, fit the
  ticked patches to the view without turning it.

- **CAD files with very thin rounded edges open in seconds.** A propeller whose blade edges have a
  radius of 0.004 mm kept the import busy without end. Such a model is now triangulated by distance
  from the exact faces (within a 50,000th of its size), closed along every shared edge. And where a
  file names only the whole body, every face is still a patch of its own.
- **No more folded triangles from CAD files.** On faces narrower than the import tolerance (a rounded
  blade edge) the triangulation laid triangles over one another, back to front: closed, yet folded.
  The import now takes these folds out, moving the surface by no more than twice the tolerance, and
  the history says how many it took out. The surface check counts folded triangles, for any file,
  next to open and non-manifold edges; a genuinely sharp edge is not counted.
- **Remove and heal joins two rims by a band** (Pre-processor, *Chamfer, blend and heal*). A feature whose
  rim lies in one plane was closed by one flat face; one that leaves two rims in different planes was
  refused. Now the two rims are joined by a band of faces: select the two side walls of a gap in a shaft
  and the thin part between them, and the shaft is solid; a groove round a body is filled the same way.
  The rims may differ in radius and in number of points. Refused, with nothing changed: a band that
  would pass through another part of the surface or through itself, fold back onto a face it meets, or
  shut another body in. Made for the 3 mm gap between hub and dynamometer housing of propeller VP1304.
- **Split off the thin part** (Pre-processor, right click on a patch): the front and rear edges of a
  blade or wing as a patch of their own, to give them smaller cells than the rest.
- **SIMPLEC for steady incompressible runs** (Solve tab, Numerics, "Pressure coupling"): no pressure
  relaxation, velocity and turbulence factors of 0.8 to 0.9. SIMPLE stays the default.

### Solver setup and runs

- **A mesh that did not pass its checks can be run.** The solver used to refuse every mesh with a REVIEW or FAIL, and one
  whose checks were missing. It is a warning now: *Run solver* says in one sentence what is wrong and offers *Run anyway*,
  and the log and record of the run keep it. The same holds for the stability test on a piece, each angle of an angle
  study, the meshes made for a moving body, and joining parts. The verdicts themselves are as strict as before.
  Setup findings the solver can start with are warnings too: a sliding interface joined to nothing (it runs as a wall
  without friction), a steady run with LES or DES, Courant numbers that contradict each other, and a view that cannot
  be recorded (the run goes on without it). Refused is only what cannot start: no mesh, a mesh still being made, a patch
  without a condition, periodic sides not joined yet, a missing or impossible value.
- **Continue from an earlier saved state.** *Run solver* lists the saved states of the case. The run goes back to the one
  chosen, deletes the later ones and carries the monitors on from there. States that exist only as the pieces of a
  parallel run count too.
- **Start from a result on another mesh.** *Starting values, Start from the result of* also lists cases with a different
  mesh of the same domain. Each cell takes the values of the nearest one there, as the first step of the run: about two
  minutes for 14 million cells. The run then needs some iterations to settle on the new mesh.
- **OpenFOAM 14: the SST transition model no longer fills the memory with a rotating frame.** Every iteration made and
  kept another set of rotating zones, about 0.2 GB on 14 million cells, until the memory was full. OpenFOAM 13 was right.
- **Two turbulence models with laminar-turbulent transition.** *Physics, Turbulence*: "k-omega SST with transition
  (gamma-Re-theta)" and "k-kL-omega (transition)". A model propeller, a small wing or a turbine blade is laminar over part
  of its surface; a plain SST model makes it turbulent everywhere and loses lift or thrust for it. Both need a resolved wall
  (first cell centre at y+ 4 or below), and the setup warns where the walls are set to wall functions. They are
  OpenFOAM's models with two corrections, `libtransitionModels.so`: the onset is right in a rotating frame, and *Hold the
  incoming turbulence* (on by default) keeps the turbulence set at the inlet up to the body, where it would die away on
  the way. OpenFOAM 13 and 14, incompressible; gamma-Re-theta also with a gas. Checked on the flat plate T3A;
  see `tools/solver/openfoam/README.md`.
- **Go on with another turbulence model.** Change the model in a case with results and press *Run solver, Continue*: the
  saved flow is taken over, what the new model needs and the old one did not have is worked out from the saved fields
  or starts from the setup's values, and the log says which.
- **"Copy this case" can take the latest result along** (a tick in its window), with the history of the monitors: the copy
  goes on from there, and the first case stays as it was. For trying another model or scheme on a run that has settled.
- **Numerics, "Pressure solve, down to"** (steady incompressible cases): how far each pressure solve goes before the next
  iteration. It was fixed at 0.01; 0.1 with a pressure relaxation of 0.2 saves much of the time per iteration.
- **A file kept by hand that lacks what the model needs is reported before the run.** An own `system/fvSolution` without
  a solver for one of the turbulence fields stopped OpenFOAM at the start. *Case files* also lists your own versions
  now when something in the setup is wrong; it showed only the message, and the file could not be given back.
- **Write files and Run solver open much faster on large meshes.** To see whether an inlet is flat, the whole mesh was read,
  several times over: more than 100 s at 14 million cells. Now 9 s, and nothing the next time.

- Periodic sides of a sector in the Simulation tab. A patch can be a "Periodic side
  (rotational)" paired with the other side; names such as `periodic_1` / `periodic_2` are
  suggested. *Periodic sides of a sector...* (Rotation section, or the button under such a
  patch) measures on the mesh which side turned by how much about the rotation axis lands on
  the other (360/N when N sectors make a turn), so the angle cannot be entered backwards, and
  joins them with OpenFOAM's rotational non-conformal couple, reporting the coverage. On a
  cut-cell mesh the sides never match face for face: the join asks for each side covered on
  average to 99.9 % (Rotor 37: 99.9986 %). Until the sides are joined the setup shows an
  error and is not written, nor is a sliding interface joined to nothing: written, either
  would have been a wall. The Rotor 37 copy joined this way gives the published
  createNonConformalCouplesDict and boundary roles, and ran 30 iterations on 16 cores.
- A staged start and a sweep (Run control, steady runs). Stages each set a rotor speed (a
  share of the Rotation section's) and/or one boundary value, and run so many iterations or
  until steady; a sweep then sets that boundary value to each of a list (the back pressures of
  a speed line). The Solver tab's own run goes through them, each from the result of the one
  before (as the validation runner's stages: files rewritten, the boundary entries of the
  latest time replaced, decomposed again for a parallel run); the setup itself is not changed.
  The monitor shows the stage running and a table of those finished. Each finished stage or
  point is recorded in `.solver/stages.json`: speed, rpm, value, iterations, result time,
  settled or not, mass flow, and the output of `tools/post/turbo.py performance` where that
  is there.
- With a rotating frame over the whole mesh switched on, walls whose motion was never chosen
  turn with the frame (the casing is then set to stationary by hand), and a warning says so
  when no wall turns with it. Several selected walls get their motion at once.
- The form keeps the field being worked in when it is redrawn after a change (focus, caret,
  what was typed), and a redraw waits while a button or list is pressed, so the first click
  after an edit is no longer lost. The Mesher setup section does the same.
- Assistant: `solver_periodic_check` (read) and `solver_periodic_join`; stages and the sweep
  through `solver_set` (`run.stageList`, `run.stageTarget`, `run.sweep`, `run.sweepValues`);
  `solver_status` gives the stage running and the recorded rows.
- Gentle start (Numerics, steady runs with the pressure-based solver; `numerics.gentleStart`,
  off by default, and off writes the same files as before). On: velocity 0.3, pressure 0.1,
  turbulence 0.4 (with a gas also the energy; the density keeps 0.05) for the whole run
  (`numerics.gentleRelaxU`, `gentleRelaxP`, `gentleRelaxTurbulence`), with SIMPLE as before
  (`consistent no`). A rotating frame of incompressible flow comes up to its speed over
  `numerics.rotationRamp` iterations (default 200, 0 = off), from a tenth of it: `omega` in
  MRFProperties is a table of the iteration; the steady stop does not judge the ramp's
  iterations. For a run that blows up in its first tens of iterations: a propeller in water at
  y+ 1 (MRF, k-omega SST) diverged at the hub within about 20 iterations with the usual
  factors, and its STAR-CCM+ reference converged only with low factors held to the end (raising
  them again blew it up). The factors are not raised again later: OpenFOAM 13 and 14 read a
  relaxation factor as a plain number. No ramp with a gas: the rotating frame's energy term
  (add-on `rotatingFrameWork`) takes a fixed speed. Expect roughly two to three times the
  iterations. Solver matrix variants `inc_gentle_kOmegaSST`, `inc_mrf_gentle_ramp`,
  `comp_gentle_kOmegaSST`, `comp_mrf_gentle`; on OpenFOAM 13 and 14 the wall speed of a frame
  wall after 3 of 10 ramp iterations is 0.37 of the full speed, as the table gives.
- Numerics and inlet choices (2026-12-11): *Non-orthogonal correction* (`numerics.nonOrthCorrection`:
  from the mesh, full, limited to a half or a third, or none; written into the Laplacian and
  surface-normal gradient schemes); *Limiter* (`numerics.limiterType`: minmod, OpenFOAM's plain
  `cellLimited`, or Venkatakrishnan, `cellLimited<Venkatakrishnan>`, for the velocity and
  turbulence gradients; the pressure gradient is never limited); a velocity inlet's turbulence
  given by intensity and *eddy viscosity ratio* (`turbulenceGiven viscosityRatio`, omega = k /
  (ratio x nu), as STAR-CCM+ and Fluent ask for it); and the *All y+* near-wall treatment
  (`wallTreatment blended`, models with k: `nutUSpaldingWallFunction`, and with omega
  `omegaWallFunction` with `blended true`; for a first cell centre anywhere from y+ 1 to 300).

### Results: turbomachinery and pictures

- **Iso-surfaces of large results are quicker and show the vortices.** *Off walls* leaves out the part of the surface
  nearer to a wall than the distance given. In the thin cells of the wall layers Q and lambda-2 are large everywhere, and
  that skin hid the vortices and took most of the time.
- Turbomachinery views of a solved sector, drawn by the server (`tools/post/turbo.py`, matplotlib;
  also a command line): blade-to-blade surfaces at span fractions unrolled to (axial position or
  meridional distance, r theta) over N blade passages, coloured by any quantity with contour lines
  and mesh edges, or the mesh alone; the meridional view (pitch averages, volume- or
  mass-weighted); spanwise profiles at an axial station (total-pressure and total-temperature
  ratio, adiabatic efficiency, flow angle) with reference points from a CSV; the performance
  numbers (mass flow of the whole wheel, mass-averaged ratios and efficiency between two
  stations); the speed line of a staged run's operating points (`.solver/stages.json`) against a
  reference CSV. Relative-frame quantities (relative Mach number, velocity, flow angle, total
  pressure and temperature) come from the case's rotation. The hub, casing, blade, inflow and
  outflow patches are guessed by their roles in the solver setup (Rotor 37's `outlet` is the
  inflow), names and shape, with the sector angle from the periodic join, and confirmed in the
  Results tab (`system/turboPost.json`). `turbo.py performance CASE --time T --json` prints the
  one JSON object the staged runs record. On the Rotor 37 result of the published pictures at
  the measuring stations (8 mm slabs): 20.9596 kg/s, pressure ratio 1.92222, efficiency 0.84455
  (the validation script: 20.9594, 1.92254, 0.84470). Pitch averages and profiles spread each
  cell over its axial and radial extent: counted at their centres the Cartesian cells drew
  stripes and dots. Mesh, fields and cuts are cached between pictures.
- Results tab, **Turbomachinery**: the patches to confirm, *Compute* for the performance, the
  four pictures with their settings, *Save PNG*, *Save CSV* and *Into the case*
  (`<case>/pictures/`), and the 3D view repeated round the axis (N copies or the whole wheel).
- 3D view in every tab: **Picture** style (lit, smoothly shaded light-grey surfaces, thin dark
  edges; coloured surfaces keep their colours) and **Views...**: a PNG drawn again at 1x to 4x or
  a given width (up to 8192 pixels, not scaled up; no axes or panels), white, dark or the
  screen's background, downloaded or saved into `<case>/pictures/`; the view along +-x, +-y,
  +-z; named camera views kept with the case (`<case>/pictures/views.json`); the sector repeated
  round the machine's axis. In the Results tab the picture keeps its colour scale.
- Mesh tab slice: the plane's position typed exactly, and any normal ("Other"). A slice of a
  mesh with non-conformal couples (a joined periodic or sliding case) no longer stops at
  `meshQualityFields`: the cells come without the quality colours.
- Assistant: `results_info`, `results_performance` (read), `results_turbo_set`,
  `results_blade_to_blade`, `results_meridional`, `results_profiles`, `results_speedline` (PNG and
  CSV into `<case>/pictures/`) and `results_view`; the `viewer` tool sets the camera exactly
  (position, target, up; a direction; a saved view) and reads it (`getCamera`).
- The Rotor 37 pictures made again from the GUI alone (a case set up, meshed, solved and drawn in
  the GUI, 1,348,580 cells), with what was missing added:
  - New server-drawn views: **Across a blade** (`section`: a plane across the blade at the tip, hub
    or mid span, coloured by the speed across the blade, any quantity or the mesh, with arrows; the
    jet through the tip gap and the wall layers), **Tip leakage** (`tipleakage`: paths of the gas
    that crosses the tip, followed in the rotating frame and seen from the casing, with the angle
    of their mean path from the blade; 18.5 degrees on the GUI run against about 18 measured) and
    **Axial planes** (`planes`: a quantity on planes across the axis, the sector repeated). New
    quantity: total-pressure loss (1 - p0 over the loss-free p0 at the local total temperature).
  - Blade to blade: a circumferential window (close-ups of the wall layers at the leading or
    trailing edge), relative-velocity arrows, the blade's outline at another span, lines that
    widen in close-ups. Profiles and speed line: reference tables read straight from a measured
    `.xlsx` workbook (`FILE.xlsx#sheet#heading`), legend labels, a shaded band, and the operating
    points recomputed at the current stations beside the recorded ones. Every picture takes a
    title, a note and a file name.
  - 3D layers: the turbomachinery quantities (relative Mach number, loss, ...) on plane cuts and
    patches; path lines seeded in the tip gap; a plain grey surface; the colour scale follows
    the first coloured layer.
  - Pictures: framed to fill the picture (what a slice's clipping cuts away is left out), the
    edge darkness set from the cells' size in the picture (dense meshes no longer turn dark,
    coarse ones read clearly), a height as well as a width, *Frame now*. The camera is reported to
    the server when the view stops moving, so the assistant's `getCamera` and saved views no
    longer wait for a chat message.
  - Assistant: `results_section`, `results_tip_leakage`, `results_planes`; the `viewer` tool's
    actions `layers` (the Results tab's layers: patches, slices, iso-surfaces, path lines,
    vectors) and `picture` (style, background, size, fill, saved view, sector repeat, the Mesh
    tab's patches to hide, save into the case); the browser carries out the viewer actions in
    order. The action `slice` places the Mesh tab's slice (axis or normal, a point or position,
    whole cells or a section, colour, clipping), so a cutaway mesh picture is reproducible by tool.
  - Mesh tab slices of meshes with periodic couples have their quality colours again (the empty
    non-conformal patches are left out of the cache case's boundary).
  - Picture style on a Mesh-tab slice: one neutral grey with thin dark edges, like the surfaces
    (the cell-type colours stay for the normal view; a chosen quality colour stays as chosen).
  - Results tab: each layer can have its own colour map (*Its colours*, reversed or not), so
    blades coloured by pressure and path lines by their own quantity are shown together; a
    saved picture draws one scale for each quantity and colour map shown.
  - Picture dialog: *flat colours* draws surfaces coloured by a quantity unlit, so their colours
    are exactly those of the scale (lit colours came out darker and greyer); *time on the
    picture* is now an option, off by default (the large "iteration N" caption is gone).
  - Fixed: in picture style, a Results surface whose colours changed after it was drawn (a new
    range or colour map) showed blocks of wrong colours, because the values went into the
    original points and not the picture style's per-corner copy.

### External aerodynamics: a wing section from the GUI alone

Walked through on a NACA 0012 section at Re 6 million in a disk far field (2026-12-10), each place
the GUI could not do it fixed:

- Pre-processor: *Or start from a NACA airfoil...* (`surface.op_add_airfoil`, `naca4_outline`):
  any 4-digit section, chord, span between two planes, angle nose-up about a pivot, sharp or
  blunt trailing edge, patches `upper`/`lower`/`base`/`tip`; with nothing open it starts a new
  geometry (also for a box, sphere or cylinder, and for the assistant's `prep_inspect` /
  `prep_apply` without a file). Enclosure shape **disk**: a flat cylinder along the span (a slab of a
  tenth of the chord suggested), the wing cut off at its ends, which are set to symmetryPlane.
- Layer preview: the thin-domain warning no longer fires on a cut-cell or offset-layer slab
  (it blocked a 0.031 m slab meshed with 1 m cells that meshes cleanly); a slab under 3.5 wall
  cells thick is warned about instead.
- Run control: the far field's **angle of attack** (and speed, only where the far field is given
  by them) can be the swept value; each point turns the velocity and, when they follow it, the
  drag and lift directions. *Saved results* of a sweep: every point, the last only, or automatic
  (the last only for an angle sweep; a back-pressure sweep keeps every point as before): earlier
  results are deleted as each point finishes. Each row of a case with a far field and monitored
  walls records `aero`: angle, Cl, Cd, its pressure and friction parts, Cm and wall y+
  statistics. The sweep names its rotor speed (that of the last stage) and warns when it is not
  100 %. A run ending between two saves is warned about.
- **Polar with the geometry turned** (`tools/solver/study.py`, Run control *Study...*, assistant
  `solver_study_start` / `_status` / `_stop`): per angle the whole surface is turned nose-up
  about the moment point (the far field must be round about it), meshed with the case's
  settings, solved with the stream along x, recorded in `.solver/study.json`, and its mesh and
  result deleted unless last.
- Results, **External aero** (`tools/post/aero.py`, assistant `results_aero_point`,
  `results_aero_surface`, `results_aero_polar`): the numbers of a result with y+ by area (largest,
  95th percentile, mean, share under 1 and 5); Cp and y+ along the chord; the polar against
  Ladson's data or a file, with differences, as PNG and CSV into `<case>/pictures/`.
- Simulation tab: a value typed into a field while the answer to the field before was on its
  way was shown but never saved (the panel was redrawn with it put back by the script, which
  raises no change event): it is now sent when the field is left, and Write and Run first wait
  for the changes on their way. The Mesher setup form does the same.

### Polar with the geometry turned that converges; steady test, stops and pictures (production NACA 0012 study)

- Study (method 2, `tools/solver/study.py`): every angle started from potential flow, and that,
  not the turned mesh, is why it failed above 4 degrees: the unturned method-1 mesh at 10 degrees
  from potential flow did not converge in 4000 iterations either (CL 0.79 to 1.04, CD 0.0025 to
  0.042 with a negative pressure drag), where the sweep continued from 8 degrees gives 1.0687 /
  0.01259. Each angle now starts from the last settled angle's result mapped onto its mesh
  (each cell from the nearest cell of the angle before, with that angle's cell centres turned
  on to the new angle so that the boundary layer moves with the wall; scipy's cKDTree: 9 s on
  300 000 cells, where `mapFields -consistent` was still running after 25 minutes; mapped in
  place, 4 degrees put the free stream into the trailing-edge wall cells and diverged within 40
  iterations; without scipy, mapFields; the first angle from potential flow; *Start each angle
  from: potential flow* keeps the old way). A study killed by hand no longer shows as running
  (its process is a zombie of the server until reaped). Each row records the mesher's layer
  placement audit and the table warns "thin layers: N columns" where wall columns got fewer
  than 10 layers (the turned NACA 0012 at 10 and 12 degrees: 63 and 61 columns at the nose,
  which the layer report's medians did not show). A mesh that fails checkMesh is not solved and its row says
  so (it was solved, "None cells"). A row is settled when the steady test ended it with finite
  coefficients and a positive friction drag; only the newest settled angle's mesh and result are
  kept, so a diverged last angle is no longer the one kept. Rows record how the angle was
  started, the change of Cl, Cd and Cm over the last 500 iterations, and Cp/y+ pictures per
  angle. The solver cores are the dialog's (*Solver cores*), not always the setup's.
- Steady test (`run.steady_state`): with force coefficients each one is judged by itself, against
  its own value or the whole force's, or by an absolute change (`run.steadyLift` 1e-4,
  `run.steadyDrag` 1e-5); the drag of a body in a far field only against its own value. Measured
  against the whole force, a lift near zero wandering by 2e-5 at 0 degrees was 0.25 % of the drag
  and the point never ended. With forces monitored and the steady stop on, the solver's own
  residual stop is left out (residuals of 1e-5 ended a point while CL still moved in the third
  digit). A flow that the boundaries set (a velocity or mass-flow inlet, a far field) is no
  longer judged: through a far field it is the net of what comes in and goes out across one
  patch, about 1e-8 of noise that never settles against its own size, and it kept every
  far-field run from its steady stop (the method-1 sweep's six points all ran to their 3000
  iterations, "0 settled"; the study's 0-degree angle to its 4000 although Cl and Cd moved by
  7e-6 and 1e-6 over the last 500).
- Stop and save: pressed again, it writes the controlDict again and moves its stamp past
  OpenFOAM's 10 s window (a second press did nothing: the text was already writeNow), and a
  background re-stamp asks again 20, 45 and 90 s later while the solver runs. A Stop between two
  stages of a sweep ends the sweep (the next stage started with a fresh controlDict). After Abort
  `.solver/STATUS` says STOPPED (it said RUNNING).
- *Pictures at the end of every point* (sweep) and *Pictures per angle* (study): Cp and y+ along
  the chord saved before a point's result can be deleted.
- y+ summary: a share under 5 that is not all of the wall is never shown as 100.0 % (">99.9 %"),
  and the faces at 5 or more are counted with the largest value ("3 of 6134 faces at 5 or more,
  largest 186"), in red.
- GUI: every browser `confirm()` is an in-page question now (the browser pane cancels
  `confirm()`, so *Abort* could not be used); the mouse wheel over a focused number field no
  longer changes it; the wheel zooms to the cursor and *Views... > Look at* takes a point and a
  width; *Suggest* picks a disk for a wing section; the export dialog keeps the place of its path
  line, so *Create case and open it* no longer moves under the cursor; check boxes in lists have a
  larger hit area.

### Propeller: rotating frame and rigid-body motion from the GUI, snapshots and videos

Walked through on the published marine propeller (D 0.72 m, 401.07 rpm, 2 m/s, water) on coarse
meshes with smoke runs (2026-12-10). Each place where the GUI could not do it was fixed:

- Results, **Propeller** (`tools/post/propeller.py`; routes `results/propeller`,
  `results/propeller_info`): J, thrust against the stream, torque about the axis, KT, 10KQ and
  eta0. A transient run is averaged over its last revolution and a steady run over its last
  tenth; a run shorter than one revolution says so. Thrust and torque are plotted against time
  with a running mean over one revolution. The open-water curve of the recorded points is drawn
  against a reference (the published case, `tests/validation/data/propeller_reference.csv`, or
  any CSV with `J, KT, 10KQ|KQ, eta`) with the differences. The settings come from the setup or
  are typed and kept in `system/propellerPost.json`; the diameter is measured from the walls
  unless given. A staged run or sweep records `propeller` for every point in
  `.solver/stages.json`, and for a propeller it no longer records the turbomachinery numbers,
  which failed there.
- Simulation, Run control: **Turn per time step** and **Revolutions** for a rotor that really
  turns (sliding mesh, a body given by its walls) set the fixed time step and the end time.
- Simulation, **Snapshots (recorded views)**: *New snapshot* sets a view up before the run
  (walls, walls and a cut, walls and a Q iso-surface, a cut; fixed or robust colour range; camera
  at an angle, along the axis, from the side or a named view). Recorded views can now be taken
  **every so many degrees** of the rotor, as whole time steps when the turn per step is fixed.
- Results, *Pictures and video*, **Video (drawn by the server)** (`tools/post/video.py`; routes
  `results/video`, `results/video_status`): the frames are drawn with VTK into
  `<case>/pictures/<name>/frame_0001.png` and so on, then made into `<name>.mp4` with ffmpeg, or
  otherwise `<name>.avi` (Motion-JPEG written directly, `stitch.write_avi`), plus `<name>.gif`;
  frames per second are chosen by the user. It works from the recorded frames or from every saved
  result (`scene_frames.py --from-results`). Cameras can be fitted presets; a side view of a cut
  through the axis is face-on with the stream from left to right.
- Starting values: values not typed follow the inflow (the inlet's velocity along its inward
  normal, intensity, temperature, and the outlet's pressure). Before this, a 2 m/s inlet started
  from rest. **Start from the result of** a case beside this one on the same mesh takes its
  internal fields and keeps this setup's boundary conditions (the rigid-body run from the
  rotating-frame result). **Copy this case...** (`solve/copy`) makes such a case.
- A wall whose near-wall treatment does not suit the estimated y+ of its first cell gets a
  warning (the estimate comes from the mesh and flat-plate friction at the speed past the wall,
  tip speed included for a wall that turns). On the propeller it gave 88 and 115 against a
  measured mean of 60 and 90.
- Simulation form: across a redraw, the field being worked in (or the first row in sight) stays
  where it was on screen. A problem appearing at the top had moved the form under the cursor, and
  the next typed values went into other fields.
- Pre-processor: a *Rotate* origin field (empty: about the geometry's centre, which was 0 0 0
  before). The refinement box suggested for a slab is no thicker than the slab. Box faces can
  repeat names. *Far from everything* sizes the enclosure from all patches.
- Layer preview: a warning where the wall cell is more than 1000 times the first layer (cut
  cells and offset layers).
- Assistant tools: `results_propeller_point` (read), `results_propeller_history`,
  `results_propeller_curve`, `solver_snapshot_add`, `results_video`.
- Production run from the GUI (same day): *Sliding mesh from two cases...* has **Set up as**
  sliding mesh (transient) or rotating frame (MRF, steady); `tools/solver/sliding.py assemble
  --method frame` does the same. Before this the joined case was always a transient sliding mesh
  and an MRF run had to switch method and time by hand. Video frames of a rotor that turns are
  labelled with the angle turned since the start, "turned 360° (1.00 rev), t = 0.149600 s",
  instead of the time alone (`scene_frames.time_text`; steady runs keep "iteration N"). The
  Monitors' patch lists leave out the coupling's own `nonConformalCyclic`/`nonConformalError`
  patches and processor patches.
- Gradient scheme **Automatic** is Gauss linear on a rotor joined to a stator from two meshed cases
  (`setup.gradient_choice`, `joined_rotor_stator`: the meshDict's `assembledFrom ... sliding.py`),
  sliding mesh or MRF alike; least squares stopped there before the first iteration with a
  floating-point exception in `leastSquaresVectors::calcLeastSquaresVectors` (cut-cell propeller
  rotor, 2.5 million cells). One incompressible mesh keeps least squares. The option reads
  "Automatic (now: Gauss linear)". A failed run's status names the cause and the remedy of the
  crashes the log's stack shows (`tools/solver/crash_hints.py`; least-squares set-up, a
  floating-point exception in a linear solve, any other one): the run monitor's line and the
  end-of-run message show it.

### Speed

- More of the mesher runs on all threads, with the same mesh bit for bit at any thread count
  (the regression cases on 1 and 8 threads, the robustness suite on 1 and 4, Rotor 37 and a
  propeller on 1, 8, 16 and 32; the written polyMesh files are byte-identical): the cut-cell
  repair (each cell's best change is worked out ahead in parallel batches and taken while
  nothing it looked at has changed), the cut stages (distance field, clipping, closing the
  cells, planes and repair, writing the cut mesh), the layer columns and fans, and the stages
  after the cut (mesh quality, face decomposition, renumbering, the new boundary, the wall
  check, and writing long lists). Wall time on a 16-core machine, 2.1.0 to now:

  | mesh | 1 thread | 8 threads | 16 threads | 32 threads |
  |---|---|---|---|---|
  | Rotor 37, offset layers, 1.26 M cells, 3 passes in 2.1.0, 2 now | 289 s to 188 s | 130 s to 50 s | 122 s to 42 s | 120 s to 40 s |
  | propeller, offset layers, 1.78 M cells, 2 passes | 174 s to 157 s | 88 s to 46 s | 85 s to 40 s | 85 s to 40 s |

  From 1 to 32 threads Rotor 37 now runs 4.7 times as fast and the propeller 3.9 times (2.1.0:
  2.4 and 2.0), most of it by 8 threads; Rotor 37 also takes one meshing pass fewer (see
  Mesher). Release 2.0.0, with one meshing pass and no wall check, takes 41 s on Rotor 37 and
  43 s on the propeller there.
- A speed and scaling sweep (one meshing pass; 0.52, 1.78 and 5.85 million cells; 1 to 32
  threads): time grows as the cells to the power 1.08 (12.8, 13.4 and 15.4 s per million cells
  on 16 threads), peak memory in proportion (1.7 GB per million cells); from 1 to 16 threads a
  pass runs 4.1 to 4.5 times as fast, with little beyond 8. Five changes that keep every mesh
  bit for bit take a pass of the 5.85 million cell propeller from 92.8 s to 84.3 s on 16
  threads and its peak memory from 9.73 GB to 8.98 GB, and whole Rotor 37 and propeller runs
  down 3 to 5 percent: a repair round's changes and the repaired part are written into the
  face lists in place, where new lists of every face were made each time; in the quality
  measure the faces of each cell, the angle of each face and the face tets of the faces that
  are not clean are worked out in parallel and put together in order. What does not scale
  yet (the final repair, the face-tet repair, the small cells outside the layers, one loop of
  the layer columns, the renumbering) is in `docs/design/layer_fallbacks.md` (nineteenth
  round). Two members of the generator that could be read before they were set (one log line
  varied from build to build for it) now start with a value.
- The same propeller at 5.85 million cells takes 4 meshing passes where it took 6 (see
  Mesher, columns in a few cells), which is worth more than the changes above: a pass costs
  about the same each time, so that is a third of the run. The whole run on 16 threads now
  takes 256 s (267 s without the five changes), with no validity error and peak memory
  9.5 GB; the six-pass run was only timed on a busy machine (613 s) and would take about
  400 s on a quiet one.

### Tests

- `tests/tools/test_propeller.py`: J, KT, 10KQ and eta0 of the published point; thrust and torque
  signs and the moment moved to the axis point; the averaging windows and running mean; the
  reference CSVs and interpolation; the open-water curve from recorded rows; turn-based run
  control and recording every so many degrees; the start from another case; the Motion-JPEG AVI
  and the video command. `tests/gui/test_case_extent.py` (refinement box and domain size);
  `tests/gui/assistant_tools.py` knows the new tools.
- `tests/tools/test_aero.py` (y+ statistics by area, chord line of a turned section, the Ladson
  reference, the polar from recorded rows, the study's angles, setups and turned surface, the
  airfoil generator); `tests/solver/stages/run.py` also sweeps a far field's angle on the duct
  (three angles, the first two results deleted); `tests/gui/assistant_tools.py` knows the new
  tools and makes a geometry from shapes alone.
- Regression: 43 cases per OpenFOAM version; new `naca0012_wing_tip_offset_layers` (the wing
  above, coarser: 86 faces off the surface at 3 places with 2.1.0, none now) and
  `cube_rotated_offset_layers` (a cube with every edge oblique to the grid and offset layers: a
  column stands on one of its edges). Goldens of `box_fans_in_blocks` updated on both versions
  (the merged feet at a fan's corner).
- Regression: 46 cases per OpenFOAM version; new `box_turned_thick_fans_in_blocks` (the turned
  box above), `hexagonal_prism_fans_in_blocks` (blunt side edges that end where the sharp rims
  turn, and a narrow column that gets its layers) and `octahedron_fans_in_blocks` (corners where
  four fans end; the slide that stops at the border): each clean in one pass, no face off the
  surface, no cell absorbed, the same mesh on 1 and 8 threads. Goldens updated on both versions:
  `box_fans_in_blocks` (92 791 cells to 90 058; one pass instead of seven; max non-orthogonality
  80.0 to 75.3), `swept_wing_fans_in_blocks` (122 872 cells to 122 894; face-tet failures 135 to
  39, max skewness 3.49 to 3.27, max non-orthogonality 74.6 to 74.7) and
  `propeller_offset_layers` (one cell more, the one no longer absorbed). Volume and patch areas
  within the tolerances on all three.
- Regression: 49 cases per OpenFOAM version; new `prism_12_sides_fans_in_blocks` (a prism whose
  rims turn 30 degrees at every vertex, where no other sharp edge ends),
  `round_rim_72_sides_fans_in_blocks` (a rim of 72 edges of one step each: a lattice plane at
  every vertex) and `round_rim_360_sides_fans_in_blocks` (edges of a third of a step: spans
  joined, a plane at every third vertex): each clean in one pass, no face off the surface, no
  cell in blocks invalid as built, the same mesh on 1 and 8 threads. Goldens updated on both
  versions for the 33 cases the last face-tet step changes: cells, max skewness and max
  non-orthogonality as before on every one (non-orthogonality lower on two: 78.7 to 78.5 and
  73.6 to 73.4), face-tet failures lower or equal, volume within 4e-12 and patch areas within
  2e-6 of before.

- Goldens updated on both versions for 20 of the 49 regression cases (the second face-tet
  round and the columns in a few cells change their meshes; no check fails, no largest
  skewness is higher, one largest non-orthogonality rises from 79.47 to 79.58 degrees); the
  other 29 are the same mesh as before. All 49 are the same mesh on 1 and 8 threads, with
  no case excepted any more. The speed changes change no golden (both versions, 1 and 8
  threads).
- `tests/solver/periodic/run.py` also takes the Solver tab's way: the pair suggested, the angle
  and order measured whichever way round sides and axis are given, the setup refused until
  joined, joined and run; walls turning with a frame switched on. New
  `tests/solver/stages/run.py`: the stage and sweep checks of the setup, and a duct run on 2
  cores through two stages and two sweep points with one row each in `.solver/stages.json`.

### Known limits

- A staged run continued (not started fresh) goes through all its stages again from the latest
  result. A stage or point is judged steady only after twice the steady stop's window (600
  iterations by default), so a shorter one always runs all its iterations. The form's focus
  and click fixes were checked by reading the code, not in a browser.
- With the fans in blocks the layer retreat does not reliably help where a face is left without
  a column: thinned layers change the lattice, and the places can grow from round to round
  (the first mesh is kept then).
- Fans in blocks: on one hexagonal prism 2 faces are left without a column in the first pass
  (ordinary columns whose outer face lies nearly along its hairs); one retreat round clears
  them.
- Columns in a few cells stand beside each other in rows along some junctions, and the side
  between two such cells is one face with every point of both hairs on it, which often fails
  the face-tet check. On 9 of the 74 stress meshes face-tet failures went up for that (a flat
  wall at a shallow junction 51 to 92, a twisted one 88 to 178 with one retreat round fewer),
  on 20 they went down, and the sum fell from 6933 to 6598. Splitting only columns among
  layered neighbours avoids the rise and loses the gain in meshing passes (a propeller: 6
  places back to 38), so it is not done.
- Face-tet failures that remain are mostly thin faces for which no fan point exists (about
  half of what is left on a wing), and faces where any split would make a face above 70
  degrees; curing them would take cells merged or points moved.
- `elbow_90degree` has 275 faces above 70 degrees where 2.1.0 had 274: the validity gate after
  the quality loop mends 3 errors with moves that may leave faces up to 89 degrees, and one
  point lands 0.011 apart on the mesh the face-tet step leaves.
- Rotor 37's first pass still loses the layers at 17 places, 1 of them a column absorbed by
  the final repair. The layer retreat clears them in one round.
- Each place where the layers cannot be kept costs a whole meshing pass, and a place thinned
  in one pass leaves a new one near it in the next about every second time: the 5.9 million
  cell propeller still takes 4 passes for 32 places.

## 2.1.0, 2026-12-08

Comparisons with "release 2.0.0" in the entries below and in `docs/design/layer_fallbacks.md`
were made, from its sixth round on, with the build installed on 2026-12-06: 2.0.0 plus the
sliver merge, the first entry below.

### Mesher

- Offset layers: the slivers the cut leaves at the layers' outer edge are merged. Where that
  edge crosses a grid cell near one of its corners, the cut leaves a tetrahedron or a wedge a
  hundredth to a thousandth of the cells beside it. checkMesh counts such faces only with
  `-allGeometry` (volume ratio under 0.01), and a flow solution can fail on them: a propeller
  at 4 million cells blew up at a blade root after 400 to 650 iterations. Once the layer
  columns stand, each cell outside the layers under `boundaryLayers/minOuterCellFraction`
  (new, default 0.05, 0 switches it off) of its largest neighbour outside the layers is
  merged with the neighbouring cell that gives the best merged cell. A cell under a fifth of
  that share merges whenever the result is valid and within the repair's targets, its face
  angles up to 85 degrees; a larger one only where the result is no worse than the two cells
  are, or within half the targets. No layer cell and no wall face is changed. Measured with
  and without: Rotor 37 (840 000 cells), faces with a volume ratio under 0.01 from 12 846 to
  901, largest non-orthogonality 82.6 to 80.0 degrees; the propeller above from 25 048 to
  385, and its flow now runs to a steady state (1 000 iterations, thrust and torque flat over the last 250); a small propeller from 1 553 to
  498, its faces over 70 degrees from 753 to 256; a sphere at 32 cells per diameter, faces
  over 70 degrees from 236 to none; a pipe along the grid, no merge at all. 31 cases with and
  without (9 regression cases, 12 variants of the propeller's layers, cell size and cut
  settings, 10 validation cases) all pass the mesh check; the wall is not moved (boundary
  audit unchanged). It adds a tenth to a fifth to the meshing time where there are thousands
  of such cells. Not mended: slivers in a crease between two walls, where no merge with a
  cell outside the layers is valid (26 cells on that propeller), and a layer stack far
  thinner than the grid (0.18 mm on 6 mm cells), which the mesher already warns about.
  The goldens of the nine offset-layer regression cases changed with it (volume and patch
  areas unchanged); with the setting at 0 they are as before.
- Final repair: a cell with one neighbour and one wall face has that face divided into
  triangles round its centre. The pyramid split off behind a small wall face is such a cell:
  all its sides border the cell it was split from, so a least-squares gradient has two
  directions there and its matrix is singular. Its determinant is rounding error, for about
  one such cell in five exactly zero, and OpenFOAM then stops with a floating-point exception
  before the first iteration (the Simulation tab uses least squares for incompressible flow).
  The propeller above had one such cell, a finer one 28, Rotor 37 with offset layers 10;
  checkMesh does not look for it. The triangles' centres give the missing directions
  (smallest over largest eigenvalue of the matrix 3e-17 before, 0.015 after); the cell and
  the wall keep their shape. The log line "Final repair: N cells with one neighbour and one
  wall face had that face divided" gives the count. Of the 29 regression cases only
  `propeller_offset_layers` has such a cell.
- Offset layers: lumps of wall as high as the layers (seen as the wall coming through the
  boundary layer) are mended, with no setting to choose. Such a lump is left where a column of
  layer cells is removed by the final repair ("absorbed into the wall"), or where a face of
  the layers' outer edge gets no column; a stack thicker than the cells, and layers that roll
  over an edge onto a wall without layers, make them. Three changes. The final repair counts
  a whole column as a large cell and removes it only when nothing else mends it; a cell
  that reaches as far from its wall faces as the layers are thick is such a column whatever
  the direction (the cell of a fan wrapped round a blade's leading edge stands on a small
  wall face at one end and is flat along that face's normal: removed, it left a lump 0.45 mm
  high across the edge). The rule
  that puts the feet of a face in one point is repeated for the faces it leaves with their
  feet in a line. And where a column still could not be built or kept, the place is noted
  and the mesh is made once more with the layers a tenth as thick there, growing back with
  the distance (`boundaryLayers/retreatFromFailedColumns`, new, up to 2 extra rounds by
  default, 0 switches it off; a round is made only while such a place is left). A place at
  a knife edge keeps half a cell of layers: thinner than that the cut cannot take the
  layers' outer edge round the knife and clips it (with a tenth there, a propeller tip came
  out 3 mm short beside a lump of 1.35 mm). The second round is for a place that appears
  where the thinned layers come back to full thickness, a millimetre along the same edge
  (Rotor 37, one place, 45 s). Measured with and without: a propeller with a stack of 4.8 mm
  on 3.1 mm cells, 8 lumps up to 4.87 mm to none (wall points more than 1 mm off the surface
  142 to 0, the largest offset 0.21 mm), 60 to 102 s. Near such a place the layers, the
  first cell included, are thinner than asked. Of the regression cases only
  `box_fans_in_blocks` changes (two columns were removed there: largest wall offset 51 to
  6.3 mm, area error +0.69 to +0.03 %).
- Offset layers: where a layered wall ends at a sharp convex edge with a wall that has no
  layers (the sides of a blade at a tip without layers), the layers thin to nothing and stop
  short of that edge (`boundaryLayers/rimClearCells`, new, default 1.75 cells; from there
  they grow by `knifeEdgeSlope` times the distance). Layers cannot end at such an edge at a
  height: their outer edge would have to turn the corner within less than a cell. Before,
  they rolled over the rim onto the bare wall and the cells beside the roll were removed by
  the final repair, about 1 100 of them along the tip rim of Rotor 37 (tip 15.8 % too
  large); thinned to a tenth at the rim instead, the last faces of the outer edge reached
  across the rim, were taken for wall where they stood, 45 micrometres off, and the sides of
  the last columns stood open: a band of steps along the whole rim. Now, where the layers
  have thinned to nothing the wall is cut like a wall without layers; a face with some
  points on the layers' outer edge and the rest on a wall is the end of the layers, and its
  column a wedge that closes on the wall; and no patch-junction points are made on cut lines
  that start or end on such a wall, so the rim is cut straight across (a bevel of up to a
  cell, as at every edge between walls without layers in a mesh with offset layers).
  Rotor 37 with a tip that has no layers, boundary faces with a point farther from the
  surface than a twentieth of their own size: 12 830 to 293 of 169 000 (coarse), 13 015 to
  274 of 205 000 (published sizes); cells removed by the cut repair 21 to none. Layers on
  the tip as well (`"blade_.*"`) remain the better recipe for the tip gap: they turn the
  rim, and the rim stays sharp.
- The mesher measures its own wall (`cutCell/wallCheck`, new, on). When the mesh is
  finished, every point of every boundary face is measured against the input surface, and
  the log says how many faces have a point farther off than a twentieth of the face's own
  size, the farthest point with its place, and the count by patch; faces that lie on the
  surface but reach across the junction of two walls are counted apart. checkMesh passes a
  mesh whose wall stands off the surface, and every cause so far was found by eye. With
  offset layers, each place where the wall stands off by more than 0.15 of the layer
  thickness is handed to the retreat, whatever put it there (`cutCell/wallCheckRetreat`,
  new, on). About a second on a mesh of 1.8 million cells.
- Offset layers at the corners of the domain (a wall, an inlet or outlet and a periodic
  side meeting): three causes of wall faces as high as the layers there are gone. Beyond a
  flat boundary that is cut exactly the layers are measured from the wall continued
  straight on, not round the edge where the wall stops, so their outer edge no longer
  slopes down to nothing in the cells astride the plane. A face of the outer edge is told
  by the wall nearest each of its points, not by a flat boundary the point happens to lie
  in. And a hair in two flat boundaries at once (inlet and periodic side over a hub) stays
  on the line where they meet; kept in the nearer one only, the corner column leaned 10 to
  20 micrometres out of the other plane and its side became wall. Rotor 37, places more
  than 0.1 mm off the walls: 21 to 2 on the coarse mesh, 8 to 1 with layers on the tip,
  4 to 1 at the published sizes (with the two entries above and the one below).
- Cut cells: where a sharp edge of the walls ends on a flat boundary that is cut exactly (a
  trailing edge that runs out through a side plane), the surface is continued past the plane
  as the two walls of that edge, each in its own plane, and the edge along its own line. It
  was continued as one plane, square to the normal at the edge's last vertex, which is a mean
  of the two walls: a flat wall across the wake. For the wall's own cut that did no harm
  as long as the normal lay between the two walls; with the layers continued past the plane
  (above) a swept wing between two side planes had the wall 20 mm off at its trailing edge
  after the first pass and 6 mm off in the final mesh, where 2.0.0 has 1.5 mm. That case
  now needs one pass and has no boundary face off the surface in the wall check (boundary
  audit: lower side 1.5 mm at most, as in 2.0.0; upper side 1.0 mm, 1.4 in 2.0.0). The log
  line "N flat boundaries are cut exactly" says how many such edge ends there are. Rotor 37
  has 12; its meshes do not change.
- Offset layers: where thinning cannot help, the retreat refines the cells instead
  (`boundaryLayers/retreatRefinement`, new, on). At a sharp convex edge the layers keep half
  a cell; a place that fails there with the layers that thin already gets its cells refined
  one level within three cells of it, in the same round. Rotor 37 with layers on every
  wall: two places on a leading edge 0.14 mm thick in 0.25 mm cells went from 0.125 mm off
  the wall to 0.063 mm, for 1.0 % more cells and no extra round. What that left on Rotor 37
  was one place (two on the coarse mesh), 0.27 mm off (0.40 mm coarse), where a blade runs
  out through a periodic side at 18 degrees a millimetre above the hub. It was taken for a
  matter of cell size (the blade is 0.27 mm thick there, in cells of 1 mm); it was not: the
  next entry.
- Offset layers: a layered wall that leaves through a flat boundary without layers at a
  shallow angle (a blade through a periodic side: Rotor 37, 18.9 degrees). Two changes, the
  second with a setting.
  The foot of a hair kept in a flat boundary now stands on the line where the wall meets
  that boundary. It was found by going to and fro between the wall and the plane, which
  closes in by the square of the cosine of the angle with each turn: at a right angle the
  first step is there, at 18 degrees twelve turns leave a third of the way, and the foot was
  then put into the plane where it stood, off the wall. Rotor 37 at the published sizes had
  247 such feet, the farthest 0.14 mm off the blade (0.3 of the layers); the wall face of
  every column at such a hair has that corner off the wall, the wall check handed the place
  to the retreat, and the thinned layers failed a cell further along in every round. The
  log says how many feet were moved ("N hairs kept in a flat boundary had their foot off
  the layered wall").
  And where the wall leans over the flow (the corner between wall and boundary is the acute
  one), a hair kept in the boundary runs 3.2 layer thicknesses to that line and leans 72
  degrees off the wall's normal, at any thickness: no layers fit in its column, and a thin
  layer cell that ends on the boundary at that angle fails the mesh check's skewness. Where
  the hair would lean more than `maxLayerSkewAngle`, it now stands square to the wall like
  every other, and one closing cell per face fills the wedge between the column's side, the
  boundary and the wall (`boundaryLayers/junctionCells`, new, on). Each closing cell is
  checked before it is built: it must be valid, its boundary faces must pass the mesh check's
  skewness, and its wall face must lie on the wall (over a curved wall that face is divided
  in up to three pieces along the wall). A hair whose closing cell fails stays in the
  boundary with the foot it had, so the worst outcome at any one hair is the mesh as it was.
  Where the wall leans away from the flow nothing changes. The price: along such a junction
  a strip of wall as wide as the layers' thickness over the tangent of the angle carries one
  cell instead of layers, and the closing cells are large faces on the flat boundary.
  Rotor 37, places more than 0.1 mm off the walls: 2 to none on the coarse mesh, 1 to none
  at the published sizes, with layers on the tip, and with a refinement sphere at the place;
  the farthest wall point is 0.065 mm off (120 to 167 hairs stand square, 122 to 170 closing
  cells, their faces at 32 to 34 degrees in the median and 79 at most; area error of the two
  blades that leave through the sides -0.45 to -0.38 % and -0.17 to -0.13 % coarse; no cell
  with a singular least-squares gradient). A flat wall leaving through an inlet at 5, 10,
  20, 30, 40, 44, 46 and 60 degrees, with fine cells, with one layer and with twelve layers
  3 mm thick, a twisted wall (14 to 51 degrees), a sphere through an inlet at 10 (two
  triangulations) and 20 degrees and a wheel cut by a floor at 20 and 35 degrees: 17 cases,
  all pass the mesh check with no wall point more than 0.1 mm off; release 2.0.0 leaves
  points 0.3 to 0.5 mm off in 13 of them and fails the mesh check with the thick layers
  (97 degrees, the wall 3 mm off). Three of the cases are new regression
  cases (`shallow_junction_flat_wall`, `shallow_junction_twisted_wall`,
  `shallow_junction_sphere`); the 30 others are identical to their goldens.
  Not covered: a body that meets, at a shallow angle, a floor without layers that shares its
  plane with a layered flat wall (a wheel on the slip floor beside a no-slip plate). Such a
  floor is not cut exactly, so the hairs there are not kept in it; the wall is 0.5 mm off in
  places (0.8 mm in 2.0.0), and the log's wall check says so.
- Offset layers: a wall face that ran straight across a sharp concave edge between two
  layered walls follows the edge now (`boundaryLayers/cornerCells`, new, on). Along most of
  such an edge - a blade on a hub without fillet, a shaft on a housing - the layers' outer
  edge is divided over it and the layer columns stand in the corner. Beside a sharp convex
  edge (the root of a blade's leading or trailing edge) and where no crossing is found it is
  not: a column there has points on both walls, and its wall face cuts the corner off, a
  skirt round the foot of each blade edge with the wall up to 0.38 mm inside the flow on
  Rotor 37 (layers 0.45 mm) and 1.7 mm on a propeller (layers 4.8 mm). Every point of such a
  face lies on the surface, so the count of wall points off the surface used in the entries
  above does not see them; they are counted here by the face's centre. Release 2.0.0 has
  them too (118 on Rotor 37 at the published sizes).
  The corner under such a face is now a cell of its own: the face becomes an inner face
  between the column's first cell and the corner cell, and the corner cell has one face on
  each wall, divided along the edge, each of the patch of its wall. Hairs and columns do not
  change. Each corner cell is measured before it is made: it must be valid, its boundary
  faces must pass the mesh check's skewness, its faces must lie on the wall, and the face
  towards the column may stand at most 75 degrees off the line between the two cell centres.
  Where it fails, the corner becomes part of the column's cell at the wall, measured the
  same way; where that fails too, the wall face stays as it was, so the worst outcome at any
  one face is the mesh as it was. One rule looks across faces: a corner whose boundary faces
  would meet another corner's along one edge of the wall, with a face that stays between the
  two, is not made either (the mesh check would call that patch multiply connected).
  Six further rules are for the ends of such a corner and for sharp ones. Where the corner
  leaves through a flat boundary (a periodic plane) the corner cell ends on the corner's
  point in that plane, with a face of that boundary; the closing cell of a shallow junction
  beside it (the entry above) follows the corner as well. A piece of the wall face without
  width (its points in one line: the feet on a blade's rim at a flat boundary, or on its
  leading edge next to the edge's foot) is no face, an edge next to it takes its points. A
  face with no room under it, in one plane with the end faces of the corners on its two
  sides, becomes a face inside the mesh. In a corner sharper than about 50 degrees the feet
  of a face stand closer to each other than to the corner: there the corner is looked for up
  to four edge lengths off, with the lines to it on the walls and the feet on its two walls.
  And a corner that is no cell alone, nor part of its column's cell, is one cell with the
  corner next to it where the two together pass.
  Wall faces with the centre more than 0.1 mm inside the flow, before and after: Rotor 37
  coarse 83 to none, at the published sizes 101 to none, with layers on the tip 83 to 4, with
  the refinement sphere 81 to 4 (86 to 124 faces follow the edge per mesh, none or one
  stays). Rotor 37 with the blades through the casing instead of a tip gap, where a blade
  meets the casing at about 40 degrees: 268 to 26 (388 follow, 24 stay). The propeller, faces
  more than 0.5 mm inside the flow: 38 to 18, and the five faces 1.6 mm off at the corner
  between shaft and housing are gone. All six meshes pass the mesh check with no open cell,
  no boundary edge in more than two boundary faces and no cell with a singular least-squares
  gradient; the largest non-orthogonality stays at the repair's ceiling of 80 degrees, there
  are 1 to 22 more faces over 70 degrees per mesh (of 558 to 2464), and the cell counts are
  within 0.5 %. In the boundary audit of Rotor 37 at the published sizes the largest distance
  of a wall face from the surface goes from 0.36 to 0.05 mm on the hub and from 0.30 to
  0.06 mm on a whole blade.
  Regression on OpenFOAM 13 and 14: 31 of 33 cases identical to their goldens. The two with
  such a junction change: `blade_on_hub_seam` (24 corner cells; faces across the junction
  more than 0.1 mm inside the flow 32 to 2, the farthest 1.01 to 0.32 mm; largest
  non-orthogonality 67.2 to 73.6 degrees; all wall faces now lie on the wall of their patch,
  10 did not, which moves the area error of the blade from -1.0 to -1.5 % and of the hub
  from -0.2 to +0.3 %) and `propeller_offset_layers` (9 faces follow the edge). Two cases
  are new: `blade_through_side_plane` (a blade on a floor through two side planes at 20
  degrees: no wall face more than 0.1 mm off, release 2.0.0 has 13, up to 0.48 mm) and
  `blade_leaning_sharp_corner` (a blade leaning over its floor at 40 degrees: 2 faces,
  release 2.0.0 has 71). Robustness: 54 of 56 runs good; the two others are the notch of 10
  degrees with layers, which this entry does not touch (see Tests below).
  What stays: on Rotor 37 with layers on the tip one place at the foot of a blade's leading
  edge, where neither cell is valid (4 faces of 0.11 to 0.15 mm); with the blades through
  the casing 26 faces in 6 places, 0.1 to 0.27 mm, 16 of them at two places where the layers
  themselves failed; on the propeller the eight ends of the blade roots, up to 1.7 mm, where
  the blade's blunt trailing edge fans out on the hub in shapes the size of a 3 mm cell
  (finer cells do not mend them: with cells of 1.6 mm round the roots there are 23 such
  faces in 16 places, up to 1.2 mm). A face that stands off the wall by under a
  tenth of the layers is left as it is. Not covered either: a sharp wedge under cells much
  coarser than the layers, where the faces bridge the corner further out than the corner
  search reaches (40 degrees, 2 mm cells, layers of 0.6 mm: 118 faces, 147 in release
  2.0.0).
- Surface search: the nearest triangle is found whatever the size of the search box. The
  search for the triangle nearest a point gathers the octree leaves in a box round the point
  and looks at the triangles in them. The gathering stops at 50 000 leaves and says nothing;
  the leaves after that number were not looked at. A grid point far from the surface in a
  coarse cell, beside a surface that is resolved with fine cells, has such a box, and was
  then given a triangle that is not the nearest and with it, at times, the wrong side. A
  propeller with cells of 3.1 mm on its blades and 1.6 mm round the blade roots has 89 such
  grid points in each pass; one of them, 0.19 m behind a blade in a 50 mm cell, was given a
  triangle on the blade's far side, 2.6 mm farther off than the nearest, and counted as
  solid. The mesh passed the mesh check with a spike of wall from the blade to that point:
  101 boundary faces with a point off the surface, the farthest 194 mm. Release 2.0.0 makes
  the same spike (a wall point 191 mm off). A search whose box reaches that number of leaves
  now goes down the octree instead, the nearest cube first, and leaves out only cubes that
  hold no triangle or lie farther off than the best triangle found so far, so it cannot
  miss one. Searches with smaller boxes run as they did, and a mesh without such a search
  does not change. That propeller now has 11 boundary faces with a point off the surface,
  the farthest 0.21 mm. With the environment variable `CFMESH_NEAREST_CHECK` set, every
  search down the tree is compared with all triangles of the surface: 178 searches, none
  gave another distance. The log line "Surface search: N searches of the surface so far held
  more than 50000 octree leaves in their box ..." gives the count. The propeller of the
  entry above (no fine cells at the roots) has 81 in each pass and the same mesh by checksum
  as before: there the short list happened to hold the nearest triangle. Rotor 37 has none.
  Regression on OpenFOAM 13 and 14: all 35 cases identical to their goldens; the six large
  meshes of the entry above are identical by checksum. New test
  `tests/regression/check_nearest_many_leaves.sh`, a compiled probe (a plate with a small
  triangle above each corner, 66 579 leaves with triangles; five kinds of search from 1.3 m
  off are compared with all triangles): it passes on both OpenFOAM versions, and a library
  of release 2.0.0 gives 5 wrong answers. Not changed: the searches for all triangles or
  all edges in a box read the same short list (the log line counts them; none in any case
  so far), and a run on several processors searches as before.
- Offset layers: a round of the retreat that makes the wall worse is taken back. The retreat
  (`retreatFromFailedColumns`, above) thins the layers where a column could not be kept and
  makes the mesh once more, which mends a place where the layers were the cause. Where the
  surface is the cause, thinner layers lay more of it bare. A sphere that sticks out
  through a flat boundary, the two surfaces left untrimmed (robustness case
  `body_through_boundary`), went from 68 faces off the layered wall with the farthest point
  19 mm off to 1 454 faces and 75 mm after the first round and 1 796 faces and 109 mm at the
  end of the second: cells inside the sphere and past the boundary, 1.1 % too much volume and 3.6
  times the body's area. Release 2.0.0, which has no retreat, is within 0.03 % there. The
  wall check of each round is now compared with the one before it. A round that leaves
  more than three times as many faces off a layered wall (and 20 more) with the farthest
  point more than twice as far off is undone: its places are dropped, the mesh is made once
  more as it was before the round, and no further round follows. The log says "Offset
  layers: thinning the layers made the wall worse: ...". That case is the release's mesh
  again, by checksum. No other case comes near the limit: in the six large meshes, the
  regression suite and the rest of the robustness suite no round leaves both more faces
  and a farther point, and the message appears in no other log (the nearest
  to it, Rotor 37 with the blades through the casing: 288 faces and 0.46 mm before, 228
  and 0.63 mm after the first round, 286 and 0.29 mm at the end). Regression identical on
  both versions, the six large meshes identical by checksum. The fault itself, the pocket
  and the shell that the cut makes at such a boundary, is mended by the next entry. Since
  then that case does not come to the retreat, and no case of the suites makes this guard
  act: the runs above are its record.
- Cut cells: a flat boundary that closed bodies stick out through is cut exactly by its
  plane. A flat boundary without layers is cut by its plane and kept out of the distance
  field when the whole surface lies on one side of it (`cutCell/exactFlatBoundaries`). A
  body that sticks out through the boundary, the two surfaces left as they are (a part
  through an outlet, a wheel through the ground, a model across its symmetry plane), puts
  the surface on both sides, and the boundary went into the distance field like a wall.
  There the side of a grid point goes by its nearest triangle, which is wrong on both
  sides of the boundary: inside the body a point nearer to the boundary than to the body's
  surface counts as flow, and so does a point past the boundary that is nearer to the
  body. A sphere of radius 0.3 with a cap 0.2 high past an outlet (robustness case
  `body_through_boundary`) came out of the cut path without layers with a pocket of cells
  inside the sphere and a shell round the cap, both joined to the flow where the surfaces
  cross: 0.53 % too much volume and three times the body's wetted area on a mesh that
  passes the mesh check, 875 boundary faces with a point off the surface, the farthest
  0.16 m. Release 2.0.0 does the same. Such a boundary is now cut by its plane too,
  where it is plain which piece of the surface is the enclosure: the boundary's patch lies
  in one closed piece, all of it on one side of the plane; every other piece that reaches
  past the plane is closed and reaches back; part of each such body's surface lies inside
  the enclosure; and the enclosure holds at least twice the share of the body's surface
  that the body holds of the enclosure's (a flat face of a body that sticks out of a
  closed domain is the other way round). The body alone then decides the sides, and the
  plane cuts off what lies past it. Such a body is also oriented by its own volume, its
  triangles facing out of it. The orientation of a piece is otherwise a vote of the grid
  points next to it whose side the octree knows, and the octree takes the inside of a
  body that crosses the boundary for flow, so the votes inside the body stand against
  those outside: 1 036 to 605 for that sphere, the right way, and 2 228 to 2 322 for a
  sphere over the edge between two boundaries, the wrong way, with walls 0.5 m from the
  sphere. Four robustness cases, cut cells without layers and then with five layers on
  the body, as error of the volume and of the body's wetted area (release 2.0.0 in
  brackets): a sphere through one boundary +0.04 %, -1.9 % (+0.53 %, +198 %) and +0.03 %,
  -1.7 % (+0.03 %, +2.5 %); over an edge +0.02 %, -1.2 % (-1.05 %, +672 %) and +0.02 %,
  -1.1 % (-0.03 %, +356 %); over a corner of the domain, the corner inside the sphere,
  +0.01 %, -1.0 % (+0.20 %, +802 %) and +0.01 %, -0.9 % (-0.01 %, +260 %); three spheres
  through two boundaries +0.10 %, -2.0 % (+0.60 %, +124 %) and +0.09 %, -1.8 % (+0.25 %,
  +73 %). The wall check finds at most 15 faces with a point off the surface without
  layers (the farthest 2.6 mm, at the rim where a body leaves) and none with layers. The
  log line "... flat boundaries are cut exactly by their plane" says how many have bodies
  through them. No case of the regression suite and none of the six large meshes has such
  a boundary: all identical (regression on OpenFOAM 13 and 14 by their goldens, the six
  meshes by checksum). Robustness suite on its six paths: 171 of 186 runs good (release
  2.0.0: 157); the 162 runs of the 27 other cases it had are identical by checksum, on the
  two paths with offset layers to the build before this entry and on the four others to
  release 2.0.0. A boundary that is not cut by its plane (a curved one, a flat wall with
  layers, `exactFlatBoundaries no`) is the subject of the next entry. Not covered: a body
  that is open past the boundary.
  New regression case `sphere_through_two_boundaries` (the sphere over an edge, five
  layers, 29 953 cells): within 0.02 % of the exact volume and 1.5 % of the wetted area, no
  boundary face with a point off the surface; release 2.0.0 gives it 4.2 times the wetted
  area and 166 faces over 70 degrees of non-orthogonality. Its mesh and those of the
  robustness cases have no open cell, no boundary edge in more than two boundary faces and
  no cell with a singular least-squares gradient.
- Cut cells: closed bodies that stick out through any boundary of a closed domain, the
  surfaces left untrimmed. The entry above needs a flat boundary that is cut by its plane.
  Through a curved boundary (a far field that is a sphere or a cylinder), a flat wall with
  layers, or any flat boundary with `exactFlatBoundaries no`, the boundary stays in the
  distance field and the same fault was left: pockets inside the body and a shell round
  its far part, joined to the flow where the surfaces cross. A sphere of radius 0.3 through
  a spherical far field of radius 1 (robustness case `body_through_curved_boundary`) came
  out of release 2.0.0 with 2.5 % too much volume without layers and 27 % too much wetted
  area with five layers, both on meshes that pass the mesh check.
  The rule is now one for every boundary: the domain is what lies inside the closed piece
  of the surface that encloses it and outside every body. The enclosing piece is a closed
  piece that holds a flat boundary cut by its plane, or that faces inwards by the votes of
  the grid points round it. A body through it is another closed piece with part of its
  surface inside that piece and part outside, where the enclosing piece holds at least
  twice the share of the body's surface that the body holds of the enclosing piece's (the
  test of the entry above, now for any two closed pieces that cross). Such a body is
  oriented by its own volume. A grid point next to its surface is in the flow only if it
  also lies inside the enclosing piece, a point next to the enclosing piece only if it
  lies outside the body; both are asked of the one piece's winding number (the solid angle
  its triangles fill, 1 inside and 0 outside whichever way they face), summed over a tree
  of the piece's triangles with far groups taken as one. Past a flat boundary that is cut
  by its plane the plane does the cutting, as before. The log says "N closed bodies stick
  out through the closed piece of the surface that encloses the domain ...".
  Inside or outside is asked on both sides of each triangle, a hundred-thousandth of the
  surface's size off it, and a triangle counts only where the two agree. Asked at the
  triangle's centre, a body that stands on a boundary with its foot in the boundary's plane
  (robustness cases `coincident_with_boundary` and `small_hole_in_plate`) passed for a body
  through it: from a point in the plane of a triangle that triangle's solid angle is plus
  or minus 2 pi by the sign of a zero. The second of those cases lost half its cells; only
  the comparison of every run of the suite by checksum showed it.
  Two rules for a body whose far part has a patch of its own (a bar through the far field
  with its end named apart). That flat end has the whole surface on one side, which made
  it a flat boundary to cut by: it is told by the body it belongs to and left alone (log:
  "... far end of a closed body that sticks out through the enclosing piece"). And a wall
  patch of such a body that lies wholly past the boundary is no missing wall: the mesher
  refuses a mesh in which an input wall has no faces, and release 2.0.0 passed here only
  because that patch got faces of the shell it meshed round the bar's far part. The log
  names such patches; a wall that lies outside the domain with its whole body is refused
  as before (`cutCell/optionalWallPatches` is for those).
  Five new robustness cases, cut cells without layers and then with five layers on the
  body, as error of the volume and of the body's wetted area (release 2.0.0 in brackets):
  a sphere through a spherical far field -0.03 %, -2.7 % (+2.51 %, -6.8 %) and -0.06 %,
  -9.1 % (-0.15 %, +26.6 %); a bar through it -0.08 %, -1.1 % (+2.28 %, -11.5 %) and
  -0.08 %, -5.3 % (-0.22 %, +37.5 %); a sphere through it with a second sphere overlapping
  the first inside the domain -0.01 %, -3.1 % (+2.35 %, +47.5 %) and -0.05 %, -7.2 %
  (-0.12 %, +8.5 %); the same two spheres at a flat outlet +0.05 %, -2.6 % (-0.84 %,
  +321 %) and +0.04 %, -2.7 % (+0.15 %, +205 %); a bar through a flat outlet +0.01 %,
  -0.6 % (+0.10 %, +25.3 %) and +0.01 %, -1.0 % (+0.01 %, -0.8 %). With
  `exactFlatBoundaries no` the sphere through the outlet of the entry above is within
  0.03 % of the volume without and with layers (release 2.0.0: +0.26 % and +0.13 %), the
  sphere over an edge within 0.02 % (release 2.0.0 without layers: 1.4 % too much, cells
  outside the box).
  What an untrimmed crossing costs where no plane cuts it: the line where the two surfaces
  cross is no edge of the surface, so the corner there is rounded at the cell size (wall
  points up to 9 mm off at the spherical far field and 15 mm at a flat boundary with
  `exactFlatBoundaries no`, in cells of 0.045 to 0.05), and layers ended there in a ramp as
  high as they are until the next entry (the body's wetted area 5 to 10 % short with five
  layers, 126 boundary faces with a point off the surface in the regression case below, the
  farthest 29 mm). The wall check in the log counts them. A flat boundary cut by its plane
  has neither; a curved one trimmed against the body had the ramp as well (the sphere above
  with its surface trimmed at the far field: 59 boundary faces up to 26 mm off).
  Not covered: a body that is larger than the domain or holds most of the enclosing piece's
  surface (a block of terrain under a box, a wing through the whole far field): which of
  two closed pieces encloses the domain cannot be told from the surface alone there, and
  the mesh is as wrong as in release 2.0.0. A body that is open past the boundary. The
  snapped path (no cut cells): at a curved far field its body area is 10 to 21 % short,
  as in the release.
  Regression on OpenFOAM 13 and 14: all 36 cases that were there are identical to their
  goldens; the new line is in the log of one of them, `sphere_through_two_boundaries`,
  whose body the entry above had found already. Robustness on six paths: 195 of 216
  runs good (release 2.0.0: 166); all 186 runs of the 31 cases the suite had are identical
  by checksum to the build before this entry. The six large meshes are identical by
  checksum. New regression case `sphere_through_curved_boundary` (that sphere with five
  layers, 20 665 cells): volume -0.06 %, wetted area -6.9 %, 4 faces over 70 degrees;
  release 2.0.0 gives it 32 % too much wetted area, 17 faces over 70 degrees and five
  boundary edges in more than two boundary faces. Its mesh and those of the new robustness
  cases have no open cell, no boundary edge in more than two boundary faces and no cell
  with a singular least-squares gradient.
- Offset layers: where a layered wall runs into a wall without layers that is not one flat
  region (a body through a curved far field, trimmed against it or not; the sides of a box
  given as one patch, round a floor with layers), the layers now end in that wall, not in a
  ramp as high as they are. A point of the layers' outer edge that lies on such a wall keeps
  its hair in it, down to the line where the two walls meet, where the hair rises within
  `boundaryLayers/maxLayerSkewAngle` of the layered wall's normal (log: "N points of the
  layers' outer edge lie on a wall without layers that the layered wall runs into (a concave
  junction): their hairs are kept in that wall"); a face of that wall that reached onto the
  outer edge becomes a face of the outer edge. In the cut, the point where the outer edge
  meets that wall goes onto the line where the two meet, also where that line passes just
  outside the grid face (within the distance grid points are pushed off the surface), else
  onto the wall; two such points of one cell are made one where the piece of the cell's cut
  face between them has no area, is turned over or lies outside the cell, and found again
  inside their faces where they have passed each other (log: "Cut cells: where the layers'
  outer edge meets a wall without layers: ..."). `CFMESH_NO_JUNCTION_HAIRS=1` gives the mesh
  of before. Details in `docs/design/layer_fallbacks.md`, twelfth round.
  Twelve variants, a sphere through a spherical far field at four depths and a bar through it
  square and leaning, each trimmed and untrimmed (cells 0.09 and 0.045, five layers 0.033
  thick): no boundary face with a point off the surface in seven of them (before 0, 0, 33,
  112, 59, 0 and 204 faces, up to 31 mm), and the faces that lie on the surface but reach
  from one patch onto the other (up to 86 per variant before) are gone in ten. The sphere at
  0.9 untrimmed has 18 faces up to 3.4 mm off (before 221 up to 31 mm), at points release
  2.0.0 has off too. Not covered: a junction where the two walls meet at 100 degrees (38 and
  16 faces up to 10 mm, before 104 and 179 up to 15 mm), layers that lean more than
  `maxLayerSkewAngle` to the wall they run into (390 and 240 faces up to 20 mm, before 555 and
  677 up to 28 mm), faults that come up where the layers are thinned and the mesh made again,
  and a corner where a layered floor meets two walls without layers, one of them a flat
  region: the corner column's hair has no length there and its layers end in one point up to
  1.6 mm up the corner line (cells of 4 mm, layers of 0.62 mm; release 2.0.0 cuts the corner
  off up to 2.3 mm).
  Regression on OpenFOAM 13 and 14: 35 of 37 cases identical; `sphere_through_curved_boundary`
  and `blade_on_hub_seam` differ, both better. The sphere's wetted area -6.9 % to -4.4 % (the
  sphere as triangulated has 1.4 % less than the true one), no face off the surface (before
  126, the farthest 29 mm), the largest distance of a boundary face from the surface 30 mm to
  6 mm; in `blade_on_hub_seam` the ramp of 52 floor faces 0.62 mm up the box's sides is gone
  and the sides have their area (-1.2 % to -0.05 %). The six large meshes are identical by
  checksum. Robustness on six paths: 195 of 216 runs good, as before, 210 of them identical by
  checksum; the 6 that differ are the three cases at the spherical far field on the two paths
  with layers, where the body's wetted area goes from -9.1 % (a sphere), -5.3 % (a bar) and
  -7.2 % (two spheres) to -2.5, -1.6 and -3.2 % (the triangle path within half a percent of
  it), and the faces off the surface from 221 (31 mm) to 18 (3.4 mm) for the two with
  spheres. Settings test as before (51 work, 27 no effect here, 19 have effect, 2 not
  covered); schema test passes. New regression case `bar_leaning_through_curved_boundary`
  (the leaning bar untrimmed, 27 014 cells, the variant that takes every part of the change):
  volume -0.07 %, wetted area -1.5 %, no face off the surface (before 112, the farthest
  31 mm; release 2.0.0 has a point 33 mm off). The three regression meshes and the six
  robustness meshes that changed have no open cell, no boundary edge in more than two
  boundary faces and no cell with a singular least-squares gradient.
- Cut cells: the refinement of thin parts (`cutCell/thinPartCells`) now acts on a surface
  read from an STL. It measured only patches of type wall; an STL carries no types, so
  nothing was refined, and a part thinner than the cells came out with holes on a mesh that
  passes every check. A patch that gets offset layers now counts as a wall, and a layered
  wall is refined where the part with its layers is under 1.5 times the asked number of
  cells (near edges, gaps and flat boundaries the layers are thinner than asked), and under
  2 times where its layers end, that is within that reach of a wall or flat boundary
  without layers. There a part of 1.6 cells still failed: a blade 0.72 mm thick in 1 mm
  cells left two pockets in the wall beside the periodic plane it passes through (the face
  of the layers' outer edge in the cell at the plane got no column), now none, for 1.4 to
  3.2 % more cells on Rotor 37. Asking 2 times everywhere made a propeller 67 % larger for
  no gain. Measured
  with and without on Rotor 37 from an STL with 2 mm cells on blades 0.7 to 1.5 mm thick:
  holes through the blades 6 to none, faces of the two periodic planes tilted at the blades
  0.14 and 0.21 % of their area to 0.003 and 0.015 %, blade faces tilted 5.0 and 2.4 % to
  0.18 and 0.14 %, 840 000 to 987 000 cells; at half those sizes (no holes before) 6 % more
  cells. A plate 0.03 thick in cells of 0.1 with three layers: area 29.6 % short to 0.45 %
  (new regression case `thin_plate_offset_layers_stl`). The robustness suite's layered paths
  go from 54 to 56 of 56 good. Not covered: walls of an STL that get no layers; the mesher
  still warns there, and the warning now says that with offset layers only smaller cells
  keep such a part (`cutCell/cutThinParts` does not act together with them).
- Final repair: a cell with one or two neighbours and no wall face is merged into the
  neighbour it has most faces with, if it is under a tenth of that neighbour and the faces
  it hands over stay within the angle limit. Like the cell with one neighbour and one wall
  face above, it gives a least-squares gradient two directions where it needs three. One
  such cell came up, a tetrahedron 0.02 mm across at the tip rim of Rotor 37 where the
  layers had been thinned (three faces on one cell, the fourth on another); no regression
  case has one. A line "cells with one or two neighbours and no wall face were merged"
  gives the count, and says so if one could not be merged.
- Offset layers: the retreat goes on until no wall face stands off the surface on or next to a
  wall with layers (`boundaryLayers/retreatClear`, new, on). It thinned the layers to a tenth
  towards the places it was told of (a face of the outer edge without a column, a column the
  final repair absorbed, a wall face off a layered wall by more than 0.15 of the layers'
  thickness) and stopped after two rounds: a face that still got no column stood a tenth of
  the layers high, and lumps under 0.15 of the layers were left whatever put them there. Now
  every absorbed column counts, and every face without a column or wall face that stands off
  the surface by a twentieth of its size (a wall face also by a twentieth of the layers'
  thickness), also on a patch without layers next to a layered wall. A place that fails next to
  one thinned in a round before, or a face without a column lower than thinning to a tenth
  reaches, gets the layers thinned to a fiftieth within three quarters of a cell; where thinning
  did not move the wall the layers are given back; where thinning made a lump higher than the
  layers themselves (the cut does not follow the layers into a dip narrower than the cells), the
  thinning that made it is given back and none is done within its reach again; the rounds stop
  when the wall check finds nothing or a round changed nothing, and the best mesh is made once
  more if the last one is worse (one with lumps higher than the layers never counts as better
  than one without).
  `boundaryLayers/retreatFromFailedColumns` now allows 6 rounds by default (2 with
  `retreatClear no`, which gives the retreat of before) and up to 12. Log: "they are thinned to
  a fiftieth there", "the layers are given back at N places", "that thinning made them", "the
  last round changed nothing on the walls", "nothing stands off the surface on or near the walls
  with layers any more". Details in `docs/design/layer_fallbacks.md`, thirteenth round.
  A user's bar leaning through a spherical far field, 12 layers 40 mm thick in cells of 20 mm:
  release 2.0.0 has 1154 boundary faces off the surface, the farthest point 39 mm (the whole
  stack); before 62 up to 4 mm; now 29 up to 0.79 mm, a fiftieth of the layers. The user's
  sphere with the same settings: 1973 faces up to 30 mm in the release, none now (none before).
  On 74 stress meshes (the twelfth round's junction variants with three layer settings, 18
  regression cases with stacks of two and three boundary cells, the user's two): 48 without a
  face off (before 36, release 2.0.0 13), 13 374 faces off in all (19 146; 95 110), the farthest
  point 14.4 mm (44.5 mm; 474 mm), the meshing time 1.5 times that before. Rotor 37 without a
  tip gap (layers 0.45 mm thick in cells of 1 mm at the blades): 280 boundary faces off, the
  farthest point 0.31 mm (before 286, 0.29 mm; without the rule for lumps the thinning made, 301
  up to 0.94 mm, a lump twice the layers high where they were thinned). Every face still off
  on a mesh with more than one patch lies within one and a half cells of a junction of two walls,
  where the cut chamfers an acute wedge of flow (the same geometries without layers have a point
  up to 37 mm off). Not covered: that chamfer; stacks many cells thick, where a fiftieth is a
  good part of a cell (fans in blocks with layers 8 and 12 cells thick: 2449 and 2235 faces off
  up to 7.9 and 8.2 mm, against 893 and 688 up to 14 and 15 mm before, and more faces over 70
  degrees non-orthogonality, the largest 87 and 88 degrees against 82 and 84); the meshing time
  where many rounds are needed (a propeller with layers two cells thick: five rounds, 5 to 18
  minutes on two threads).
  Checks of this entry and the two below: regression on OpenFOAM 13 and 14, 22 of 39 cases
  identical to their goldens; the 17 others stay within the volume and area tolerances with no
  failed check, and in the boundary audit no patch of theirs has a face farther from the surface
  than before: 15 are the same, `flat_plate_offset_layers` comes from 2.98 to 0.68 mm at most on
  the plate (its largest non-orthogonality 64.0 to 69.2 degrees) and `box_fans_in_blocks` from 5.9
  to 5.0 mm with 2 % more cells. `layer_rows_airfoil_cut_cells` gets three faces over 70 degrees
  at its sharp trailing edge, the largest 76.9 (67.8 before, 70.3 in release 2.0.0), from the cut
  point of the entry below. Robustness on six paths: the same verdicts, 195 of 216 runs good; of
  the 20 runs that change none has the wall farther off but the hole in a surface with layers (14
  faces up to 33.6 mm against 19 up to 32.6 mm), and the notch of 10 degrees with layers has 29 %
  fewer cells (the retreat refines none where it thins to a fiftieth) and 5 faces over 70 degrees
  against 89. Settings check as before (51 work, 27 no effect here, 19 have an effect, 2 not
  covered); `check_cut_wall_presence.py` passes. The six large meshes: no wall point more than
  0.1 mm off on the four Rotor 37 meshes with a tip gap and 6 at 5 places on the fine propeller,
  as before; up to 1 % fewer cells; faces over 70 degrees from 2.5 % fewer to 5.6 % more (Rotor 37
  at the published sizes, 1616 to 1706); one or two more meshing passes on three of them. Alone
  with 16 threads, Rotor 37 with tip layers takes 4:08 instead of 2:41, without a tip gap 2:12
  instead of 1:07. No open cell and no cell with a singular least-squares gradient on nine meshes
  that use the new rules; edges of the boundary in more than two faces: none on the user's two,
  none instead of 108 on the propeller with 12 layers, 188 instead of 91 on the fans in blocks with
  them. Of all these meshes, the rules for lumps the thinning made and for a round that changed
  nothing change only Rotor 37 without a tip gap and the long pipe of the robustness suite with
  layers (76 faces off instead of 84, three meshing passes instead of five).
- Cut cells: a crossing of a grid edge found nearer one of its ends than half `snapFraction` is
  taken that far from the end, as near the crossing as allowed. It went to the fallback for an
  edge whose crossing was not found, a golden section on the distance to the surface along the
  whole edge, which can end at the wrong one of two minima: a cut point 9 mm off the far field
  where the layers of a body end at it (the crossing 4 mm from the end of a grid edge of 45 mm),
  a corner of a bar's wall 3.4 mm inside the bar (the crossing 0.6 mm from the end of an edge of
  15 mm). The fallback now starts from the best of 17 points along the edge. The log line "N edge
  cuts kept away from the edge ends" counts both.
- Offset layers: the plane that stands in for the layers' outer edge near a point lies in front
  of the wall also where the point lies behind it (a step of the search for the point where the
  outer edge meets a wall without layers can go behind the wall, and the plane then lay behind
  the wall as far as the layers are thick). On 71 stress meshes 68 the same, three with 1 to 10
  percent fewer faces off the surface, the farthest point as far or nearer.
- Offset layers: where a layered wall meets a wall without layers that is not one flat region at
  an acute angle on the flow side (a body through a curved far field: 41 and 62 degrees in the
  cases below), the layers end in that wall as at a wider junction. A point of their outer edge on
  that wall keeps its hair in it, down to the line where the two walls meet, also where the walls
  face each other across the wedge of flow between them: the rule for walls that face each other
  across a gap took each such point for its own foot, the columns there had no height, and their
  wall faces stood off the surface as a ramp round the junction. Such a hair may lean up to 80
  degrees from the layered wall's normal (before up to `maxLayerSkewAngle`, 45 by default; it lies
  in the other wall, so it leans as far as the two walls are from square, 49 degrees where they
  meet at 41; `CFMESH_JUNCTION_LEAN` sets another limit, for tests). Log: "(N of them on a wall the
  layers keep clear of elsewhere, across a gap: the two walls meet below them)". A sphere through a
  spherical far field at 41 degrees, untrimmed, with five layers, 12 layers two cells thick and 15
  layers three cells thick: 241, 579 and 723 boundary faces off the surface up to 7.9 mm to none,
  24 up to 5.7 mm and none (release 2.0.0: 1308 to 1807 faces, up to 120 mm); the same trimmed 336,
  832 and 1088 up to 13 mm to 9, 61 and 155 up to 6 mm; at 62 degrees with the thickest layers 895
  and 810 faces to none; the bar leaning through the far field with them 468 up to 14 mm to 18 up
  to 0.47 mm; `sphere_through_curved_boundary` with the two thicker stacks 649 and 776 to 25 and
  20. Details in `docs/design/layer_fallbacks.md`, fourteenth round.
- Offset layers: an open edge of a layered wall counts as a sharp convex edge, before which the
  layers thin to nothing (`rimClearCells`), only if it is one with every bare wall as near as the
  nearest. Where a body and a curved far field are trimmed against each other, the far field can
  go on a little under the body's edge, in the solid, as near to it as the far field beside the
  body, and with that piece the edge looked convex. A sphere trimmed to a spherical far field that
  it meets at 101 degrees had six trim edges taken for rims and its layers thinned to nothing
  beside them: 32, 56 and 55 faces off up to 2.7 mm with the three stacks above, the layers
  covering 83 to 89 % of the sphere; now none, 95 to 98 %. Log: "N open edges of a layered wall
  look like a sharp convex edge ...: not taken for a rim".
- Offset layers: at a corner where a layered floor meets a flat boundary and a wall without layers
  that is not one plane (in `blade_on_hub_seam` the hub at the inlet and outlet, the box's sides
  and top being one patch), the corner column's hair runs along the line where that plane and that
  wall meet, down to the floor. It was its own foot: the column had no height, its layers ended in
  one point up the corner line (0.9 to 1.6 mm up in `blade_on_hub_seam`, 8.5 to 12.8 mm with
  stacks two and three cells thick) and the floor's faces rose to it. Now the mesh reaches each
  corner, also with the sides leaning in, sides and top one curved wall, or the outlet leaning back
  (variants of the case, each with three stacks). Log: "N points of the layers' outer edge lie in a
  flat boundary and on a wall without layers that is not one plane ...".
- Offset layers: fewer rounds of the retreat at junctions. Where the layers of a column fail to
  join and it is made of single faces, its side in a wall without layers that its hairs are kept
  in is now one face, as on the layered wall; as strips, one per layer, those at the top and
  bottom of a cell as high as the stack lay far to the side of its centre (skewness 15 to 20), and
  the final repair took the cell into the wall. And the final repair measures how deep a cell
  reaches from its wall faces on a layered wall only: a column at a junction, measured across its
  side as well, counted as a pit 10 to 20 mm deep for 85 mm and was taken into the wall. The 38
  junction and user meshes of the stress set take 39 rounds instead of 57 with the three entries
  above alone (66 before them); the user's bar leaning through a far field (12 layers 40 mm thick)
  2 instead of 5, with no face off instead of 29 up to 0.79 mm; the sphere at 101 degrees with 12
  layers, trimmed and untrimmed, none instead of 2 and 6. Worse: the sphere at 41 degrees trimmed
  with 15 layers, 155 faces off instead of 119 (the farthest point the same 6 mm).
  Checks of these four entries: regression on OpenFOAM 13 and 14, 35 of 39 cases identical to
  their goldens; the four others within the tolerances with no failed check, their goldens
  updated: in `blade_on_hub_seam` the floor's faces from 0.94 mm off the floor to none,
  `bar_leaning_thick_layers` one round of the retreat instead of two (92.8 % of the bar covered
  instead of 90.2), `bar_leaning_through_curved_boundary` and `sphere_through_curved_boundary` the
  same distances and areas with a few boundary faces fewer. On the 74 stress meshes 56 without a
  face off (before 48, release 2.0.0 13), 5667 faces off in all (13 374; 95 110), the farthest
  point 8.2 mm (14.4; 474), 90 rounds of the retreat (122); faces over 70 degrees
  non-orthogonality 11 355 instead of 11 135 (1641 instead of 1474 on the junction and user
  meshes, where the layers now stand at the junction), the largest over 80.5 degrees on one mesh
  more (81.0). Robustness on six paths: the same verdicts, 195 of 216 runs good, 209 of the 213
  meshes the same by checksum (the other 4: two cases at the curved far field with layers, 4 cells
  more, the same areas). Settings check as before (51 work, 27 no effect here, 19 have an effect,
  2 not covered); `check_cut_wall_presence.py` passes. The six large meshes: four the same by
  checksum, Rotor 37 coarse and without a tip gap within a few cells and with the same wall points
  off. No open cell, no cell with a singular least-squares gradient and no boundary edge in more
  than two faces on the regression meshes that changed or are new; on the stress meshes that use
  the new rules none new.

### Tests

- New regression case `bar_leaning_thick_layers`, with golden entries for both OpenFOAM
  versions: the leaning bar of `bar_leaning_through_curved_boundary` with 12 layers two cells
  thick, the variant of the stress set that the retreat of `retreatClear` takes from 82 faces
  off the surface (45 mm) to none in two rounds (its `readme.txt`).

- Robustness suite, `acute_notch`: the surface of the case was not the notch it describes.
  The ends of the extruded outline were fans of triangles from the mean of the outline's
  corners, a point that lies in the notch itself, so two triangles of each end lay folded
  over the others, facing the other way (triangle area 5.345 for a body of 5.297). With
  offset layers the mesher made spikes of wall 0.27 m long from those folds, release 2.0.0
  as well, and their area hid what the notch itself lost: the case counted as good with 6.7 %
  of the body's area missing. The ends are now fanned from a point behind the notch's tip
  (the triangles give the body's area and volume exactly). On the mended surface the notch
  with layers has 10.0 % of the body's area missing, just over the suite's limit of 10 %
  (release 2.0.0: 14.1 %); without layers 4.3 %, the same mesh as in the release. An acute
  notch that the cells do not resolve is one of the suite's known limits
  (docs/DEVELOPMENT.md). So the layered paths stand at 54 of 56 good where entries above
  that were written with the folded surface say 56; all 52 other runs are identical by
  checksum to those before the surface search and the retreat changed.
- Robustness suite, `body_through_boundary`: the case has its exact volume and wetted area
  now (the sphere without its cap past the outlet). It had none, so nothing was measured,
  and a mesh with 1.1 % too much volume and 3.6 times the body's area counted as good (the
  retreat entry above). With the numbers the cut paths without layers failed on the area
  (+198 %; release 2.0.0 the same), which the entry on bodies through a flat boundary
  above mends.
- Robustness suite, three new cases with bodies through flat boundaries, the surfaces left
  untrimmed: `body_through_edge` (a sphere over the edge between two boundaries),
  `body_through_corner` (over a corner of the domain, the corner inside the sphere) and
  `bodies_through_boundaries` (two spheres through one boundary and one through another).
  Their exact volumes and wetted areas come from `sphere_within_planes` in `cases.py`, by
  slices: it gives the closed form for one plane to ten digits and agrees with a count of
  four million random points for two and three planes. The suite now has 31 cases, 186
  runs on its six paths: 171 good, release 2.0.0 157. The 15 others are known limits
  (docs/DEVELOPMENT.md), none of them good in the release either.
- Robustness suite, five more cases with bodies through a boundary, the surfaces left
  untrimmed: `body_through_curved_boundary` (a sphere through a spherical far field),
  `bar_through_curved_boundary` and `bar_through_boundary` (a round bar with flat ends
  through the far field and through a flat outlet), `bodies_chain_through_boundary` and
  `bodies_chain_through_curved_boundary` (a sphere through the boundary and a second one
  that overlaps it inside the domain). The exact volumes and areas are closed forms (caps
  and lenses of spheres, a cylinder under a sphere), with the far field's volume taken
  from its own triangles. The suite has 36 cases, 216 runs: 195
  good, release 2.0.0 166. Of the 21 others, 15 are the known limits above and 6 are the
  snapped paths of the three cases at the curved far field (body area 10 to 21 % short,
  the same meshes as in the release).
- New regression case `sphere_through_curved_boundary`, with golden entries for both
  OpenFOAM versions (the entry on bodies through any boundary above).
- The regression test of the missing-wall refusal (`check_cut_wall_presence.py`) passes
  unchanged; that the far end of a body through the boundary is excused and a body wholly
  outside the domain is not was checked on four hand cases (a bar through a flat outlet
  and through a spherical far field with its end as a patch of its own; a sphere past the
  outlet and one outside the far field).
- New regression cases `sphere_acute_junction` and `sphere_wide_junction_trimmed`, with golden
  entries for both OpenFOAM versions: the sphere through a spherical far field at 41 degrees,
  untrimmed, and at 101 degrees, trimmed, each with five layers (the first two entries on
  junctions above; their `readme.txt`). The goldens of `bar_leaning_thick_layers`,
  `bar_leaning_through_curved_boundary`, `blade_on_hub_seam` and `sphere_through_curved_boundary`
  are updated for the entries on junctions and the corner above (volume and patch areas within
  the tolerances), and the readmes of the first and third say what changed.

## 2.0.0 (first release of Tessera), 2026-12-04

The first release of this repository. It continues cfMesh-OpenFOAM13 1.0.0 (a port of cfMesh to
OpenFOAM Foundation 13) under a new name, with a new history. What changed since that port, by
part. Items marked *experimental* are new in this release and may change; the guide
(docs/GUIDE.md) gives the measurements and the limits of everything listed.

### Last changes before the release

- Simulation tab, "Accurate" accuracy: the velocity is now solved with the LUST scheme
  (`bounded Gauss LUST limited`) in place of linearUpwind. On a cut-cell mesh linearUpwind
  made total-pressure loss outside the boundary layer where the cell size steps; on a NACA
  0012 section at 10 degrees the drag fell from 0.0183 to 0.0140 (measured 0.0117), and
  with more cells outside the layers round the leading edge to 0.0122. On a body-fitted grid
  the two schemes give the same drag. "Balanced", the default, is unchanged. The guide's
  solver section says how to set up a drag calculation and where it stops being reliable
  (near and after stall).
- Simulation tab, monitors: the force (Fx, Fy, Fz) and moment (Mx, My, Mz) on the chosen
  walls are plotted in newtons, with a moment chart; drag, lift and their coefficients are
  now optional (a setup that already monitored forces keeps them). **Add a monitor** adds
  any number of further ones: the force and moment on a part of its own with its own moment
  point, a value on patches or in a region (average, smallest, largest or integral of
  pressure, temperature or speed; in the fluid or in a solid of a conjugate heat transfer
  case), and a value at a point. Wall y+ is plotted for each wall at every saved result.
  The charts fit their axis to the settled part of the run, and **Export CSV** saves every
  history at full length. See [the GUI guide](gui/README.md).
- Cut cells: a grid point whose nearest surface point lies on an open seam (an edge
  that one triangle uses, where two patches meet without sharing their points) takes
  its side from the winding number of the whole surface. It used to go by the seam
  triangle's own normal, which does not tell the sides apart there. On Rotor 37 a
  grid point inside the blade root counted as flow: the cut left a pocket of cells
  inside the blade, sheet layers grew into it and the mesh check failed there.
  Rotor 37 with cut cells and the Constraint planner now passes in one quality pass
  (5 minutes; before: failed after two, 13 minutes), with Legacy enhanced in two.
  See [Cut cells](docs/MESHDICT.md#cut-cells-experimental).

- Cut cells with sheet layers on a flat boundary: a sharp edge of a wall that ends on
  that boundary (the corners of a blade standing on a floor) is recovered down to
  the boundary. The flat boundary is cut exactly by its plane; in the cell where the
  edge ends, the wall face had the edge's point above and none in the plane, and came
  out as one face folded round the edge, overhanging the floor. With sheet layers
  (Legacy enhanced, Constraint planner) on both wall and floor the layer sheet stood
  on that face: 28 cells stayed inside out and the mesh failed 4 checks. The edge's
  foot is now put into the wall face and the floor's face, and the wall face is
  divided along the edge; that case passes in one pass. Flat boundaries without
  layers (periodic sides, symmetry planes, inlets) are cut as before.

- Quality loop: a last resort before it gives up. When no face above the target can be
  refined at its own size, a face that checkMesh rejects (a validity error, or
  skewness above 4) and that is much smaller than the cells around it (a piece of a
  layer stack or of a cut cell) is refined at the size of the octree cell it lies in. The loop sizes a refinement by the face's own
  longest edge; where half of that was under the smallest allowed cell for every
  face, it stopped with "remaining faces are at the minimum refinement cell size" and
  kept a failing mesh at cells it could still refine (Rotor 37, cut cells with Legacy
  enhanced: 5 validity errors at the trailing edge; passes on the second pass now).
  A pass in which the loop can refine anything goes as before, and so does a mesh
  that checkMesh accepts. See [the quality loop](docs/MESHDICT.md).

- Gap fill on a snapped mesh: the log warns when the gap came out closed ("gapFill
  ...: WARNING: the mesh has ... % of the area of ... that faces the gap"). With 3 or
  4 cells asked across the Rotor 37 tip gap the snapped mesh passed `checkMesh` with
  90 % of the blade tip missing, and nothing said so; with 5 or 6 it keeps the tip.
  The layer preview warns when a snapped case asks for under 5 cells across a gap.
  See [Gap fill](docs/MESHDICT.md#gap-fill-a-set-number-of-cells-across-a-narrow-gap).

- Offset layers accept `targetLayerThickness`: the stack of `nLayers` is built that
  thick. With a first cell height the growth ratio is found; all layered patches
  share the largest such ratio. See [Offset layers](docs/MESHDICT.md#offset-layers).

- GUI, Setup, Boundary layers: a wall that takes its layers from a pattern entry
  such as `"blade_.*"` is shown as ticked, names the entry, and follows "Number of
  layers". Walls with another number of layers are listed with a button that gives
  all the same number. The layer preview warns when Legacy enhanced or Constraint
  planner is chosen on a passage with periodic sides and no patch roles.

- The gap cell count (`gap_clearance.py --cells`) selects only the faces near the
  gap lines: 0.75 GB instead of 8.7 GB on a 1.3 million cell rotor mesh, same result.

- Set `cutCell/maxWallRepairDistance` in metres to limit how far wall faces
  exposed by cut-cell repair may sit from the source wall. Zero keeps the
  existing behaviour. Large merge searches under this limit share the OpenMP
  team. A case can also require boundary connectivity and tip-clearance
  checks. The Quality tab shows the measurements behind a rejection.
  See [boundary fidelity and acceptance](docs/BOUNDARY_AUDIT.md#limit-wall-displacement-during-cut-cell-repair).

- At a change in octree resolution, cut-cell repair now considers a wall
  cell's parent cube as well as its neighbours before sacrificing the wall
  face. This prevents a fine cell from leaving a cell-sized protrusion when
  a split can repair it.

- Ordinary cut cells now recover sharp edges by default, including before
  Constraint Planner and Legacy Enhanced layers. Set `recoverSharpEdges false;`
  in `cutCell` to reproduce the previous behaviour. Offset layers retain their
  own cutting method.

- Use the process's CPU allocation for the GUI thread selector and the
  single-node scaling runner, including allocations larger than 64 cores.

- Add opt-in cut-cell refinement for a named closed wall. It can recover missing
  bodies and pinched vertices, checks the rebuilt wall against the input in
  both directions, and preserves the polygons of unrelated boundaries.
  See the [qualification notes](docs/MESHER_QUALIFICATION.md#automatic-recovery-for-a-named-closed-wall).

- Keep the thin-cut edge origin valid when adding the first intersection grows the
  point array. A cut mesh that loses every face of a declared wall now names the
  missing input wall and refuses the run, or retains a previous complete pass.
  Intentional omissions can be listed in `cutCell/optionalWallPatches`.

- Recover excessive skewness on eligible snapped meshes through interior changes while
  preserving the ordered boundary polygons. Face and point selections must survive
  remapping. The reader supports polyhedral cells with more than 255 faces.
- Restore the best relaxed layer-untangling state only after a repeatable quality
  comparison when the stored and recomputed counts differ. Untyped imported STL
  and OBJ regions start as generic patches. Native boundary types are retained.
- Reuse the boundary-point map while evaluating folded layer columns. This removes
  repeated whole-boundary scans during a read-only stage.
- Compare source and written whole-boundary component counts in the fidelity audit.
  The optional component-count check detects extra disconnected shells in a completed
  mesh. See [the boundary audit guide](docs/BOUNDARY_AUDIT.md#detached-boundary-components).
- Clear previous quality reports on a rerun, record failed check processes, and show
  total meshing time including final repair. Reused validation-archive scratch
  folders preserve previous files and an archive must contain a result to pass.

### Platform

- Builds against OpenFOAM Foundation 13 and 14 from one source tree (`OPENFOAM_VERSION=14
  ./build.sh`); each build records the OpenFOAM it was made with and the run scripts use that one.
- Nothing is built into the OpenFOAM installation or the OpenFOAM user directory; builds, cases
  and add-on libraries live in the repository folder.
- Threaded stages and coloured repair batches for large meshes (meshes are not bit-identical
  across thread counts: the regression meshes are made single-threaded).

### Mesher

- Restore explicit symmetry planes from the input surface before evaluating mesh quality, including
  intersecting and renamed patches. The opening fidelity tool measures planar inlet and outlet
  outlines, area and displacement against the input.
- Rotational periodic setup verifies coverage on each face on both sides before installing the
  OpenFOAM couple. A designed residual wall requires an explicit partial-coverage request.

- Quality loop, on by default: the mesh is measured with checkMesh's formulas, repaired locally
  (skewness smoothing, face splits at sharp edges, face-tet repair, folded-column splits) and
  refined where faces stay above the skewness target; the best pass is kept, a pass that repeats
  the same mesh ends the loop.
- Gap fill: a set number of cells across a narrow gap between two patches.
- Layers of Legacy enhanced and Constraint planner from more than one row of wall cells
  (`boundaryLayers/layerCellRows`, 1 by default): the finished layer sheet is made thicker before
  it is split, up to half of that many rows, with every touched cell checked. *experimental*
- The layer split of those two methods leaves a layer cell whole where a cell cut from it would be
  turned inside out, and is made again, in place of failing or leaving the layers unsplit.
- Layer requests that cannot be met (far too many layers, a growth ratio of 3, a stack larger than
  the domain, layers on every patch with cut cells) are cut back before meshing, with a message
  that says what was asked and what is made; `tests/whatif` measures that they cost about the time
  of a sensible request.
- Cut cells (`cutCell { enabled true; }`): the cells crossed by the surface are clipped instead of
  snapped, with a repair stage that removes the faces checkMesh would reject; tiny cut cells are
  merged; wall parts thinner than a cell are refined by themselves; flat boundaries can be cut
  exactly by their own plane (on by default); optional cutting against the triangles for thin
  parts and sharp edges (`cutThinParts`, `recoverSharpEdges`, off by default); small faces on a
  sliding interface can be united (`uniteSmallFacesOn`).
- Flat boundaries stay flat with cut cells and offset layers: the grid is shifted off flat
  boundaries, edges between patches and corners where three surfaces meet are recovered.
- Cell size per patch, with a minimum for automatic refinement.
- The mesher warns, in its log and in the GUI's run panel, about parts missing from the mesh,
  regions removed, layer faces without a column and cells too coarse for the layers.
- The 2D mesher (`cartesian2DMesh`) is a choice in the GUI (*experimental*); it continues layers
  onto a patch in the same plane.
- No diagnostic files are written into the case folder; per-item diagnostics only with
  `verboseLog true`. Research switches that no case used were removed with their code.

### Boundary layers

- Methods: `legacyEnhanced`, `constraintPlanner` (layers end properly where walls meet and at
  periodic planes, with `patchRoles` naming blade, hub, shroud, periodic and inlet/outlet patches),
  `offsetLayers` (layers of the asked first cell, ratio and number between the cut and the wall)
  and `legacy` (the layer code of the original cfMesh, unchanged).
- Optional `boundaryLayers.localLayerRepair` preserves eligible columns when the ordinary
  3D sheet split fails. Whole cells and split neighbours share conforming side faces.
  The run summary identifies the selection kept on the written mesh.
- Layer refinement that rolls back instead of aborting; a layer preview before the run and a
  layer report (share of wall with layers, first cell, ratio, jump to the cell above) after it.
- Offset layers: gap-limited columns, fans round sharp edges along the grid, layers thinned
  towards sharp convex edges, the wall follows sharp concave corners.

### GUI

- A local web app (localhost only, no requests to outside sites) with a 3D view: open or create
  cases from a geometry file, browse folders of cases, a settings editor generated from the
  settings schema with help for every setting, refinement shapes edited in 3D, runs with a live
  log, a Stop button and an out-of-memory stop, failed-check inspection.
- Pre-processor tab: name faces and patches by picking, rename and merge patches, units, far
  field, repair, plane cut, bodies (split, copies along a line or round an axis, unite, subtract,
  intersect), another geometry file.
- Solver and Results tabs (below); meshing part by part (Parts...).
- Browser self-tests of the tabs (`tests/gui/run_selftest.py`).

### Solver setup and runs

- An OpenFOAM case from the mesh in physical units: flow types incompressible, compressible,
  with energy, supersonic (density-based) and two fluids with a free surface; turbulence models;
  a boundary type per patch; numerics chosen from the mesh quality (non-orthogonal correctors,
  gradient scheme and limiter); monitors of forces, pressures, temperatures and mass flow.
- Runs with live residuals, forces and mass balance, serial or parallel; a steady run ends when
  its monitored values are steady; optional larger pseudo-time step after the start.
- Rotating frame (with the energy term OpenFOAM's frame leaves out and a wall that stands still
  in the frame); sliding mesh from two meshed cases (constant speed, rocking to and fro, or turned
  by the flow); conjugate heat transfer with a solid wall built face to face on the fluid's walls.
- Motion: prescribed motion of a body given by its walls, any distance, with meshes made anew
  along the way; a rigid body moved by the flow with up to six degrees of freedom, mass properties
  from the shape and a density, global or body-fixed axes, springs and dampers, and a new mesh made
  by itself before the stretched mesh gives out.
- *Experimental:* two fluids with a free surface (VOF) on OpenFOAM's incompressibleVoF, with fill
  level and placed regions of either fluid, contact angle, the volume of fluid 1 and the
  interface Courant number in the run monitor, and the free surface in the Results tab.
- Results: coloured surfaces, plane cuts, iso-surfaces (Q and lambda-2 vortices), streamlines,
  vector arrows, line plots, surface reports, saved times played through and recorded as a video.

### Solver add-ons (compiled OpenFOAM libraries, `tools/solver/openfoam`)

- `rotatingFrameWork` and `MRFstationaryWall` for the pressure-based solver in a rotating frame.
- `shockFluidMRF`: OpenFOAM's density-based solver with a rotating frame, a total-conditions inlet
  and a two-stage time step.
- *Experimental:* `densityFluid`, a density-based solver with upwind face fluxes (AUSM+-up, HLLC,
  Roe with an entropy fix and a cure for the carbuncle) beside the central one, and implicit steps
  with a smooth (Venkatakrishnan) reconstruction and an automatic Courant number between a lowest
  and a highest value.
- Corrected rigid-body movers for OpenFOAM 14 and 13 (`placedSixDoFRigidBodyMotion`), a
  rigid-body solver whose free directions turn with the body (`bodyFixedNewmark`) and the mesh
  velocity on the walls of a body with a prescribed motion (`prescribedBodyVelocity`).

### Assistant

- An optional chat in the GUI that works through the same tools as the GUI (also an MCP server
  for Claude Code or Codex): read-only by default; with write access, after you agree, it makes
  cases, applies pre-processor operations, changes and writes solver setups and starts or stops
  runs. Nothing about it is saved.

### Tools

- Mesh export for Fluent, STAR-CCM+ / pro-STAR, VTK, EnSight and SU2, with an SU2 checker.
- Reports on a finished mesh: layer coverage by wall area, surface fidelity, planarity of flat
  boundaries, checkMesh problems by region, wall stand-off.
- `tip_gap.py`: a tip clearance for a periodic turbomachinery passage.

### Tests and validation

- Regression suite with golden mesh hashes per OpenFOAM version (22 cases, including the eight
  cfMesh tutorials), which also guards each mesh's volume and patch areas.
- Edge-case suite: 28 generated geometries on six mesher paths, judged by checkMesh and by volume
  and wetted area.
- Settings schema check, settings measurements, solver setup matrix, and file-level and solver
  tests for sliding mesh, conjugate heat transfer, motion, parts, the density-based solver and VOF.
- Validation cases with references (`tests/validation/cases`) and a runner; results are published
  separately. The guide lists what passes and what does not.

### Known limitations

See the README's "Known limitations" and the guide. In short: snapped layers cannot be sized for
the flow; a cut-cell rotor without layers under a sliding mesh is not recommended; AUSM+-up with
first-order states has a small jump at sonic points in expansions; VOF is transient only and
leaves out the cases listed in the guide; OpenFOAM 13 and 14 have no overset meshes; Rotor 37 has
not been compared with flow data.
