# meshDict guide (additions to stock cfMesh)

Stock cfMesh keywords (`surfaceFile`, `maxCellSize`, `boundaryCellSize`, `minCellSize`,
`localRefinement`, `objectRefinements`, `boundaryLayers { nLayers thicknessRatio
maxFirstLayerThickness patchBoundaryLayers {...} }`, `renameBoundary`, ...) work as
documented by cfMesh. This page explains what this fork adds. Every addition is optional;
leaving it out gives the generic behaviour.

## Cell size per patch

```
maxCellSize   0.1;      // away from the surface
minCellSize   0.001;    // automatic refinement on: detail and close surfaces, down to this
localRefinement
{
    blade     { cellSize 0.002; refinementThickness 0.01; }   // target (and maximum) on the patch
    farfield  { minCellSize 0.05; }                           // automatic refinement stops here
}
```

`cellSize` is the stock per-patch target. `minCellSize` inside a patch entry is this fork's:
automatic refinement of octree boxes that hold only that patch's triangles stops at that
size (a box that also holds another patch follows the finer of the two). It does not limit
`cellSize` or `boundaryCellSize`, and does nothing without the global `minCellSize`.
`boundaryCellSize` applies to every patch, a far field included; to refine only a body, leave
it out and give the body's patches a `cellSize`. In the GUI these are one table under
Settings, Patches, which shows for every patch the size the mesher will use and the wall
cells that gives.

Every setting, with its type, default and help text, is listed in
[MESHDICT_REFERENCE.md](MESHDICT_REFERENCE.md), which is generated from
`schema/meshDict.schema.yaml` (the GUI's Settings tab is generated from the same file).
Settings marked experimental there are research switches: read their help before
relying on them.

## Specifying a total boundary-layer thickness

Legacy enhanced and Constraint planner first create one sheet at the wall, then
split it into layers. With the conventional one-row setting, its depth comes
from the local cells and the initial sheet can be uneven. With more rows, the
mesher can push the outside of this sheet deeper and move nearby background
points to make room. It uses the first-cell cap, growth ratio and layer count
as a nominal total if a cap is given. Otherwise its local row budget sets the
growth goal. These conventional settings grow neighbouring hairs together.

For a 3D Legacy enhanced or Constraint planner mesh, set `targetLayerThickness` to
the desired wall-normal distance from the wall to the outside of the layer stack,
in metres. This example requests a 2 mm stack on the wing, with an initial cell no
thicker than 0.1 mm and eight cells through the stack.

```
boundaryLayers
{
    boundaryLayerArchitecture constraintPlanner;
    nLayers 0;
    layerCellRows 3;
    patchBoundaryLayers
    {
        wing
        {
            nLayers 8;
            maxFirstLayerThickness 0.0001;
            targetLayerThickness 0.002;
        }
    }
}
```

With `layerCellRows` omitted, each targeted part of the wall selects its backing depth from the local mesh and its tapered stack goal. The physical band spans up to 24 local cells. Where neighbouring wall normals turn appreciably over the target depth, its upper limit tapers to 12 local cells. This reduces severe non-orthogonality that a deep stack can introduce on a strongly curved surface. The automatic band retains a backing depth of at least one local cell. The existing quality and clearance checks can shorten the stack. In the example above, the explicit three-row setting fixes the available depth instead.

A target in `boundaryLayers` applies to all layered patches. A patch entry can
override it, and an explicit zero clears that patch's own physical request. Patch
patterns follow the same matching rules as `nLayers`. At shared wall points the
smaller requested stack sets the local limit. A zero override removes that patch's own
target. Shared rim vertices and adjacent interior cells can still move to accommodate a
neighbour. At least two requested layers are required. An excluded patch participates
only if a matching patch entry explicitly requests two or more layers. A patch entry
that specifies only a target or growth ratio keeps the exclusion.

Where the background cells have room, the mesher adjusts the existing sheet in
both directions along a local wall normal. Expansion can use up to half of
`layerCellRows` rows, estimated from local background cell volumes. A fixed
boundary, an existing edge or gap taper, and local volume and shape checks can
limit the movement. The final split and mesh repairs can further reduce or
terminate layers.

With a positive first-cell cap `h`, the nominal growth ratio `r` is derived from
the target `H` and layer count `N` through `H = h (1 + r + ... + r^(N-1))`.
For `H <= N h` the nominal cells have equal heights `H/N`. The cap also applies
at the split. A locally thinned stack may have a smaller first cell, and subsequent
repair can change the first normal height on the written mesh. Without a first-cell
cap the split uses `thicknessRatio`.

Where two layered patches share a split edge and either specifies a target, the
faces need common intermediate vertices. The split fits the edge's actual length
and the local layer count after limits, using the smaller applicable first-cell
cap. This includes a conventional neighbour whose target is zero and a cap that
a patch inherits from the top-level dictionary. If every incident layered patch
is uncapped, the largest prescribed growth ratio applies on the shared edge.
A wall excluded from layer splitting contributes neither a cap nor a growth ratio.
A repair that reduces the first-cell cap still applies afterwards. The same rules
apply when the two sides reside on different processors.

Omit the target or set it to
zero on all targeted patches to restore the usual sizing. Offset layers, original Legacy and the 2D
mesher retain their respective thickness controls.

## Patch roles: how the mesher knows what a patch is

STL and OBJ surfaces identify regions by name. A region without an OpenFOAM
boundary type starts as a generic `patch`. Use `renameBoundary` to assign its
physical type, such as `wall`, `symmetryPlane` or `empty`. Native FMS and FTR
surfaces can specify the type directly. A deliberate `empty` boundary carries
OpenFOAM's reduced-dimensional constraints, including on the cut-cell path.
The 2D mesher sets the front and back faces of an extruded section to `empty`.

The mesher never looks at patch names. Geometry-specific handling is keyed on roles you
declare inside `boundaryLayers`:

```
boundaryLayers
{
    patchRoles
    {
        wall        ( blade_1 blade_2 hub shroud );   // solid walls
        blade       ( blade_1 blade_2 );              // blade surfaces
        hub         ( hub );                          // endwalls
        shroud      ( shroud );
        periodic    ( periodic_1 periodic_2 );        // periodic / neutral sides
        inletOutlet ( inlet outlet );                 // flow boundaries
    }
    terminationPatches ( inlet outlet );              // layers end on these patches
}
```

A patch may carry several roles. Roles the mesher acts on:

| Role | Used for |
|---|---|
| `blade`, `hub`, `shroud` | endwall/blade contact-line classification, cap cells at BL/BL junctions, triple-junction detection |
| `periodic` | periodic-transition protection of bad faces next to periodic patches; neutral seams |
| `inletOutlet` | classifying a layer ending on a flow boundary (`FlowBoundaryTermination`) |
| `wall` | junction classification |

With no `patchRoles`, none of this role-specific handling runs.

## Boundary-layer options

All live in the `boundaryLayers` dictionary. Defaults in brackets.

| Keyword | Meaning |
|---|---|
| `boundaryLayerArchitecture` [legacyEnhanced] | the layer method: `legacy` (the layer code of original cfMesh, unchanged: fast, no guards, simple geometry only), `legacyEnhanced` ("Legacy enhanced" in the GUI; where it leaves cells that are not valid and finer cells do not mend them, the mesh is made with `constraintPlanner` instead, and the log and the GUI say so), `constraintPlanner` (plans heights and counts before the cells are created) or `offsetLayers` (below) |
| `constraintPlanner { maxLayerStep neutralProjectionFloor heightPlanner {...} }` | planner settings |
| `layerCellRows` [1] | local background rows available to the 3D Legacy enhanced or Constraint planner stack |
| `targetLayerThickness` [0] | requested total wall-normal depth in metres for those methods and for `offsetLayers` (below). May be set globally or per patch. |
| `terminationPatches` | patches where layers end (no layers grown, neighbours tapered) |
| `excludedPatches` | skip splitting on these patches unless a matching patch entry explicitly requests two or more layers. A single sheet can remain. |
| `optimiseLayer`, `optimisationParameters {...}` | smooth layer thickness and normals after generation |
| `optimiseLayerBuffer` [false] | with `optimiseLayer`, protect a buffer layer during the optimisation. Much better coverage with all layers on Rotor37, at about 24% more cells; skipped safely where the buffer cannot be built. Not used with cut cells or offset layers |
| `postBLSnap` [false], `postBLSnapTolerance` | re-project drifted wall points onto the surface before the layers are split |
| `cfmitchV52aFrontCensus` [false] | census of layer columns that cannot reach full depth. Diagnostic, but it costs about 30% of each pass on Rotor37; the mesh differs slightly with it off |
| `detectGaps`, `gapThreshold`, `gapPatchPairs`, `gapLoserRing1MaxLayers`, `gapLoserRing1Suppress` (experimental) | reduce layers across narrow gaps; for a set cell count across a gap use `gapFill` below |
| `tripleJunction*`, `autoDetectBoundaryJunctions`, `blSharpEdgeAngleDeg`, `blblFeatureAngleDeg`, `blblCornerAcuteThreshold` (experimental) | layer handling where three or more patches meet, and the angles that classify sharp layer edges |
| `useContactLinePolicy`, `useContactLineHeightSmoother`, `contactLineSmoother*` (experimental) | height policy and smoothing along wall/wall junctions |
| `useHardBLBLCapCells`, `useHardBLBLCapVertexInsertion`, `useHardBLBLReducedCells` (experimental) | cap cells at hard layer/layer junctions |
| `preRefBLAutoRepair`, `postOptimizerReprojPasses`, `postOptimizerReprojStepFraction`, `periodicNeutralTaperFloor`, other `cfmitch*` (experimental) | repair and taper switches kept from the research branch |

## Offset layers

```
boundaryLayers
{
    boundaryLayerArchitecture offsetLayers;
    nLayers 0;
    patchBoundaryLayers
    {
        propeller { nLayers 15; thicknessRatio 1.34; maxFirstLayerThickness 2e-5; }
    }
}
```

The wall-insertion methods insert one layer of cells at the wall and split it, so the total
layer thickness is about half a wall cell. This method builds the layers from a cut-cell
mesh instead. The cells are cut where the distance to a layered wall equals the layer
thickness, and every cut face is extruded back to its nearest wall points and split.

What it gives:

* A physical target stack built from `maxFirstLayerThickness`, the growth ratio and
  `nLayers`. Edge thinning, available clearance and quality repairs can reduce the
  first cell and the total height locally.
* Or the total thickness itself: with `targetLayerThickness` (in `boundaryLayers` or on a
  patch) the stack is that thick. Given a first cell height, the mesher finds the growth
  ratio that reaches the thickness in `nLayers`; all layered patches then share the largest
  such ratio, so every first cell is at or below its height. Without a first cell height,
  `thicknessRatio` is kept and sets the first cell. A layered patch without a target keeps
  its first cell and takes the shared ratio. The log states the ratio and first cell used.
  Example: `nLayers 14; maxFirstLayerThickness 5e-5; targetLayerThickness 0.001;` gives
  ratio 1.053.
* Wall-normal extrusion on smooth walls. Columns can lean near curved surfaces and junctions.
* Layers on nearly the whole wall: 97% of the full-size propeller carries all 15 layers
  (the other methods: 36 to 56% on the same geometry, coarser).
* Speed: the full-size propeller (10.5 million cells) takes about 3.5 minutes.

What it needs (clean geometry):

* Smooth, closed walls that stand alone in the flow: a vehicle body, a propeller, a hull,
  a sphere. Sharp convex edges (trailing edges, tips) are handled with fans.
* Wall cells no larger than about the layer thickness. Where they are more than 1.5 times
  larger the log warns; thin parts and sharp edges are then not followed and the mesh can
  fail (propeller at 4x cell size).
* The same `nLayers` on every layered patch. An entry whose name is a pattern
  (`"blade_.*"`) also sets every patch it matches: a `blade_tip` is one of them.
  Without `targetLayerThickness`: `maxFirstLayerThickness` for every layered patch and
  the same `thicknessRatio` on all of them.
* Without a `cutCell` block, or without `enabled` in it, the mesh outside the layers is one of
  cut cells. With `cutCell { enabled no; }` it is snapped: the layers are cut out and built in
  the same way, and the mesh beyond them is moved onto their outer edge and onto the walls
  without layers. That form is new. Other cut-cell settings can still tune the cut on both.
  Keep the quality loop on.

Concave corners between layered walls, intersections with domain openings, and gaps narrower
than two requested stacks can limit layer coverage and clearance. On the tested Rotor 37
case, Offset passed ordinary `checkMesh` and all sampled gap lines reached the named walls.
Local blade-to-shroud contact still appeared on the written mesh. Inspect narrow passages
with the [gap walk](BOUNDARY_AUDIT.md#tip-clearance-and-fluid-connectivity). Measurements for
the tested wall settings are in the [three-geometry qualification](MESHER_QUALIFICATION.md).

## Gap fill: a set number of cells across a narrow gap

```
gapFill
{
    tipGap                       // any name
    {
        patches        ( blade_tip shroud );   // the two patches facing each other
        cellsAcrossGap 6;                      // cells from one patch to the other
        // maxGap      0.001;                  // fill only where closer than this
        // layersInGap true;                   // keep one layer sheet on the first patch
    }
}
```

The gap width is measured from the surface, so it is never entered. The octree is refined
across the gap and the layers are capped there, so the gap holds cells and not thin layer
stacks. After meshing, the cells across the gap are counted from every face of the first
patch; the run summary shows the result.

On a snapped mesh (cut cells off) keep the default of 6, or at least 5. With fewer, the
octree gets under three cells across the gap and the snapped mesh can close it: the gap's
wall faces are gone and `checkMesh` still passes. On the Rotor 37 sector (tip gap 0.36 mm)
3 and 4 lost 90 % of the blade tip, 5 and 6 kept it; a flat gap between a block and a lid
kept its faces with 3. The log warns when it happens ("gapFill ...: WARNING: the mesh has
... % of the area of ... that faces the gap"), and the layer preview warns beforehand. Cut
cells follow a gap with 3 cells.

## Narrow gaps the mesher finds itself

`gapFill` is for a pair of patches you name. All other gaps between walls are found before the grid is made, on cut-cell
and on snapped meshes. A gap that is narrower than the cells there gets finer cells if that does not add too many. If it
is still too narrow, it is sealed: the mesher fills it in its own copy of the surface, never in your geometry file.
Nothing has to be set:

```
narrowGaps
{
    narrowerThan      1;    // cells (snapped: 3); gaps narrower than this get finer cells, 0 switches that off
    cellsAcross       2;    // cells to fit across those (snapped: 4)
    maxLevels         4;    // the most times the cells there may be halved
    maxAddedCells     0.5;  // limit on the cells added, as a share of those along the walls
    // seal           yes;  // on by default; writing it yourself also says that sealed gaps are meant (see below)
    sealNarrowerThan  1;    // cells (snapped: 3); gaps still narrower than this are sealed
    sealBelow         0;    // m; also seal every gap narrower than this, whatever the cells
    neverSeal         ();   // patches whose gaps stay open, e.g. (blade_tip "flap.*")
}
```

Finer cells:

* The cells are halved until `cellsAcross` fit, down to the smallest cell of the quality loop. That is a quarter of the
  smallest size you ask for, or `meshQuality/minRefinementCellSize`.
* With cut cells, where the gap would squeeze the boundary layers to less than a quarter of their thickness, there are
  none.
* The first million cells added is always allowed, whatever `maxAddedCells` is.
* The log says how many wall triangles face such a gap and about how many cells it adds.

Sealing:

* The defaults are measured. Cut cells follow a gap of 0.9 cells or wider every time; from 0.3 to 0.7 cells it depends on
  where the grid falls. A snapped mesh follows a gap of 3 cells or wider; at 2.5 it depends on the grid, and 2 or
  narrower is always lost, with no failed check. If that happens to a gap that is not sealed, one between a body and an
  inlet or an outer boundary for example, the mesh gets `REVIEW(shape)` and the Quality tab shows the place.
* The log and the Quality tab list the sealed gaps: between which patches, how wide, and where. The run summary has them
  too (`sealedGaps`, `sealedGapArea`, `sealedPassages`, `sealedGapList`).
* A sealed gap that flow would go through (short, and open to the flow at both ends, such as a tip clearance or the slot
  of a flap) gives `REVIEW(sealed-gaps)`. Either use finer cells on those walls, or write `seal yes;` if the gap may stay
  closed, and run again.
* `sealBelow` works like the gap closure size of a surface wrapper. Use it for clearances and joints that do not matter
  to the flow.
* `neverSeal` keeps a gap open if it names one of its two walls. If the cells do not fit into it, wall can be missing
  from the mesh there. `seal no;` does that for all gaps.
* The parts have to be closed surfaces. For one with open edges the side the flow is on is not known, and its gaps are
  left as they are.

## Cut cells (experimental)

```
cutCell { enabled true; }
```

The cells crossed by the surface are clipped by it instead of snapped onto it, so the
wall faces lie on the geometry and the cells behind them keep their cartesian shape.
A repair stage then removes the faces checkMesh would reject: it combines faces, merges
cells, moves free points, splits a pyramid off behind a small wall face and, last,
absorbs a small wall cell into the wall. Every change is scored with checkMesh's own
formulas. With boundary layers the repair runs again after the layers and after each
quality pass. A cell left with one neighbour and one wall face (a pyramid split off behind
a wall face is one) has its wall face divided into triangles round the face's centre: a
least-squares gradient needs three directions in a cell, and that cell had two.

`legacyEnhanced` and `constraintPlanner` use snapped cells when `cutCell/enabled` is false
or omitted, and cut cells when it is true. `legacy` supports only snapped cells.
`offsetLayers` uses cut cells when `cutCell/enabled` is true or omitted. When it is written as
false the mesh is a snapped one: every patch with layers gets the sum of its layers as
`targetLayerThickness` (first height, growth and count, unless a thickness is given), and the
constraint planner makes the layers from there. With cut cells, once the layers
stand, a cell outside them that the cut left under `boundaryLayers/minOuterCellFraction`
(0.05) of its largest neighbour is merged with a neighbouring cell outside the layers;
0 switches that off.

Patches that were triangulated separately meet along open seams: edges that one
triangle uses, as where a blade stands on a hub. Which side of the surface a grid point
lies on goes by the nearest triangle, except where the nearest surface point lies on
such a seam: there it goes by the winding number of the whole surface, which a narrow
seam does not disturb. The log gives the count ("... grid points have their nearest
surface point on an open seam ..."). The surface needs no stitching for this.

A flat patch with the whole surface on one side of its plane (an inlet, a periodic side,
a symmetry plane, a floor) is cut exactly by that plane. Where such a boundary gets sheet
layers and a sharp edge of a wall ends on it (the corners of a blade standing on a
floor), the edge is recovered down to the plane, so that the wall's faces at its foot
are flat and the floor's outline turns the corner where the wall does. The log gives the
count ("... wall faces divided along a sharp edge of the wall down to where it ends on an
exactly cut flat boundary ...").

Run cut cells with the quality loop on (the default): two kinds of cell are not cured
by the repair alone and need the loop's local refinement. Serial and OpenMP only (no
MPI). See the [quality loop and repair stages](ARCHITECTURE.md#quality-loop-meshquality-in-meshdict).
`meshRepair` runs the same repair on an existing mesh.

## Quality targets: skewness-driven repair (on by default)

```
meshQuality
{
    enabled               true;  // default; false runs the mesher once, unrepaired
    targetMaxSkewness     3.5;   // repair wherever a face exceeds this
    maxAcceptableSkewness 3.8;   // a pass at or above this counts as failing (checkMesh: 4)
    maxRefinementPasses   4;     // remeshing passes after the first one
    faceTetPasses         0;     // of those, how many only for faces that fail the tetrahedron decomposition
    minRefinementCellSize 1e-5;  // never refine below this (default: maxCellSize/256, or a quarter of the smallest cellSize asked for if that is less)
}
```

`validityGate` (default true): when the mesh the loop keeps still has inverted pyramids,
negative cells or faces at 90 degrees, those cells are repaired locally at the end (merged
with a neighbour, or a free point moved; nothing is removed at the wall). `verboseLog true`
at the top level of meshDict writes the per-item diagnostics to the log.

The quality loop runs on every mesh, with or without this block (the block only changes
the values). On each finished mesh it measures OpenFOAM's skewness and validity, then:

1. moves the points around faces above the target (OpenFOAM-exact local smoothing; a round
   is kept only if it lowers the maximum without worsening any validity measure);
2. repairs face-tet failures (fan centre moved along the face normal), and splits folded
   layer columns into prisms;
3. **skew split**: where faces stay above the target next to layer columns (typically where
   blade and hub layers meet), splits those columns into prisms along whichever diagonal
   lowers the local skewness most (each column tried alone). Layer heights, and with them
   the first cell's wall distance, are unchanged. Accepted as a local transaction: no new
   negative cells, open cells, inverted pyramids or faces at 90 degrees; the largest
   non-orthogonality in the region may not rise above max(before, 85); face tets may not
   increase; more faces above the target may not appear. More faces above 70 degrees are
   allowed (they do not fail checkMesh);
4. adds sphere refinements at half the local cell size around faces still above the target
   **and around validity errors** (inverted pyramids, negative cells, faces at 90 degrees),
   and remeshes, up to `maxRefinementPasses` times.

The local cell size of a face is its longest edge. In a cut mesh a face that checkMesh
rejects and whose own size is too small to be halved is refined at the size of the octree
cell it lies in, in every pass; the log names the first five ("faces that checkMesh rejects
at ..."). In a snapped mesh that is the last resort only: where no face can be refined at its own
size (half of it is under `minRefinementCellSize`, or under the seam limit below), the loop
has one last resort before it stops: a face that checkMesh rejects (a validity error, or
skewness above 4) and that is under half the size of the octree cell it lies in, such as a
piece of a layer stack or of a cut cell, is refined at the size of that octree cell. The log says how many such faces there were ("... failing faces are under half the
size of the cells they lie in"). Without such a face the loop stops with "remaining faces
are at the minimum refinement cell size".

Passes are ranked by: boundary layers kept; validity errors; skewness tier (at or below the
target, below the acceptance limit, failing); above the target the lower skewness wins, at
or below it the fewer face-tet failures. The loop stops at the first pass that does not
improve once the best pass is at or below the target; otherwise it allows one more try.

Before boundary layers are grown, boundary faces along sharp convex edges of
layered walls (where two equal layer cells would exceed the target: turning angle above
`180 - 2 atan(2.5/target)` degrees, 109 for 3.5) are split into a narrow strip next to
the edge and the rest. Equal thin cells across a wedge of half-angle `a` have skewness
`2.5/tan(a)` at any cell size; unequal widths bring it down.

Each pass is checked against the first: a pass whose volume changes by more than 1% or that
loses a whole patch is rejected (refining near holes in the surface lets the outside leak in).
Near open seams of the surface, refinement stops at three times the widest seam gap.
The best pass is written as soon as it is found. Refinements are held in memory; meshDict on
disk is never changed.

## Example: propeller (single wall, single farfield)

The cavitation propeller case (`PropellerCleanDomain_singleFarfield.fms`: one wall
patch `zone0`, renamed `propeller`, and one `farfield`) needs nothing beyond its old
meshDict except a `meshQuality` block (skewness target, optional refinement passes):

    meshQuality
    {
        targetMaxSkewness     3.5;
        maxRefinementPasses   3;   // 0: one pass only (max skew 3.57); 3: kept pass 1 (3.24)
    }

Rotor-only settings (gapPatchPairs, tripleJunction*, periodic handling) are not needed.
Keys the code does not read are harmless; the GUI's "Check settings" lists them.
The single-farfield surface is used instead of a box domain: a box made the mesher
refine more and more towards its corners.
