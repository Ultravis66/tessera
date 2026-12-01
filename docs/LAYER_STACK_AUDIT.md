# Wall-normal layer thickness on a written mesh

Run the audit on a reconstructed case. It reads the final `constant/polyMesh`, the settings in `system/meshDict` and, by default, `log.cartesianMesh`. It writes JSON to standard output. A VTK surface is optional.

```bash
python3 -B tools/summary/layer_stack_audit.py "$CASE" \
    --patch upper --patch lower --vtk "$OUT/airfoil-layers.vtk" > "$OUT/airfoil-layers.json"
```

For a fixed engineering comparison, add `--target upper=0.034 --first-target upper=0.0004` in metres. Use `--target '*=0.034'` for a common comparison. These options change the reported tolerance test. Every column endpoint is identified independently of that tolerance. The report records whether each comparison came from a diagnostic override, an explicit physical dictionary target, or the nominal geometric offset stack. The existing layer coverage and layer report commands keep their previous output.

## What the measurement means

The inward normal at each wall face is the negative of its normalized polygon area vector. The first height is the displacement of the first cap centroid from the wall centroid, projected onto this fixed normal. The stack height uses the final cap centroid and the same wall centroid and normal. A column can lean tangentially without inflating these heights. Polygon centres use the area-weighted centres of their fan triangles. `wallArea` uses the OpenFOAM face-area magnitude.

The patch table includes the area-weighted minimum, 5th percentile, median, 95th percentile and maximum. The 10% and 20% tolerance entries give the percentage among measured wall area, then lower and upper bounds on the whole patch that account for the censored area. An empty measured set has a null distribution and a null measured-area percentage within tolerance. A shared-edge jump is the absolute difference between the two neighbouring measured face stacks. A second statistic divides this jump by the smaller stack. Jump quantiles use shared-edge length. Boundary edges and edges shared by more than two faces cannot supply an unambiguous pair. Different patches are evaluated separately.

For acceptance of the requested number of usable cells, read `usableRequestedStack`. Each measured stack must have exactly the requested count and advance through positive-volume cells. An explicit rollback, a known absent layer, a known partial count, or a detected invalid candidate cell contributes zero available area to the usable-stack upper bound. Geometrically ambiguous columns remain unresolved. Thus an entire requested five-layer subdivision that rolls back has 0% possible usable five-layer coverage even if the restored macro layer could have a geometric height within the tolerance. The separate `stackNormalHeight` bounds on geometric height alone can span 0–100% there.

The VTK file keeps each original wall-face label, its status ID, observed layer count, first and total normal heights, and the comparison target. Its usable-count flag is 1 for an assessed requested count, 0 for known unusable, and -1 for unresolved. A missing height or unverified count is written as `-1`. A confirmed absence is recorded as zero layers. The JSON supplies the status-ID legend and totals by area and face count. Censored faces retain their geometry in the map.

## How the stack ends

If authoritative layer membership for the **written cell numbering** is available, pass `--layer-cells /path/to/layerCells`. This accepts an ASCII or binary OpenFOAM cellSet. The walker follows contiguous tagged cells until it meets the first untagged cell or a boundary. It can then measure a genuine partial stack even when its layer count differs from the request. A set from before topology edits or rollback does not establish membership on the written mesh. A quality-checker cellSet is unsuitable.

On standard untagged outputs there is no per-cell record of which cells came from the layer generator. The audit reports `geometric` separately from `tagged`. It requires a completed kept generation, at least two requested cells, and a complete chain of conforming prism rings. Each ring has one disjoint cap, as many quadrilateral sides as base vertices, and a one-to-one correspondence of base and cap vertices along the side edges. Every measured cell must have finite, strictly positive signed volume and advance along the original wall normal. Branched, merged, wedge-ended and damaged rings are censored when the top cannot be identified.

In the untagged mode the first projected height must be below 0.7 times the square root of the base area. The second-to-first ratio must lie between 0.5 and 2.5. Subsequent ratios may differ from this observed growth by up to 30% below or 40% above. Only a chain with the requested count and an independently distinguishable end contributes a thickness. The first bulk cell must have a different topology, or its height must exceed the projected next spacing by 50%. A run of at least four cells whose ratios repeat within 2% also supports an endpoint when the following ratio departs from the measured growth by more than 5% and by over five times the observed relative variation. This recognizes a shallow cut bulk cell after a regular extrusion. Equal-spaced ordinary cells that continue beyond the proposed top are censored. Matching an absolute target is never an endpoint condition.

An ordinary mesh can contain a sequence of cells geometrically indistinguishable from an extrusion. Only external membership can resolve that ambiguity exactly. Counts for untagged, deliberately shortened columns are therefore withheld. A locally inconclusive column lowers measurement coverage even when the mesh is valid. The result describes the sampled physical object and the basis for identifying it.

The kept-pass log classifier suppresses both measurement modes when subdivision rolled back or the kept mesh has no layers. A missing or inconclusive generation log suppresses geometric inference. An independently known cellSet can establish membership in the absence of a log. Use `--log` when the matching mesher log is elsewhere.

## Physical targets

The native executable named in the matching log establishes whether the three-dimensional mesher or the two-dimensional mesher wrote the mesh. For older logs without an executable header the report records its fallback to boundary patch types. An explicitly unrecognized executable leaves dictionary target eligibility unresolved. A positive `targetLayerThickness` supplies a physical wall-normal target for three-dimensional legacy enhanced and constraint planner patches with at least two layers. A patch value of zero opts out of an inherited global value. With a positive finite first-cell cap the implied first target is the smaller of the cap and total thickness divided by layer count. Without a cap, the nominal first height follows the configured geometric growth at the requested total thickness. An offset-layer stack uses its positive requested first height and geometric sum as a nominal comparison. A first-layer cap in an ordinary legacy or constraint case supplies no total-thickness target by itself. Such cases still report measured heights and neighbour jumps.

The command `python3 -B tests/tools/check_layer_stack_audit.py` exercises tilted, leaning, variable-height columns of unequal base area, explicit partial membership, ambiguous bulk continuations, selected-pass rollback and configuration precedence. No OpenFOAM installation is needed for this fixture.
