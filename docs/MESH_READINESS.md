# Wall fidelity and solver startup

## Which results support a CFD run?

Use **Quality** to check the written mesh. A regular OpenFOAM mesh check can
pass even with faces that fail the native decomposition test. Quality counts
and shows those faces next to the PASS, and they do not block a simulation:
OpenFOAM uses the tetrahedron decomposition for particle tracking, sampling
and `cellPoint` interpolation, and no operator of the flow solvers does.
(Results below that speak of `REVIEW(face-tets)` are from builds in which
they did block it.)

Use **Simulation → Startup and stability** to evaluate the proposed starting
field. These measurements belong to a specific mesh and solver setup. A short
history can expose a bad start. It cannot certify convergence or accuracy.

## Before meshing

**Check geometry and layer fit** in Setup reads the source with the pending
settings. Run mesher also includes the findings in its existing review dialog.
Both cut cells and snapped surfaces use this check.

* The check looks for open, non-manifold and inconsistently wound edges,
  duplicate and degenerate triangles, sharp layered creases, thin features,
  uncertain fluid sides and insufficient space for the requested stacks.
* It screens narrow gaps against three nominal cells for cut cells and five
  for snapped surfaces. The smaller of the opposing patch sizes is the nominal
  spacing. A named gap refinement is considered separately. Unlayered pairs
  of symmetry or open boundaries are excluded unless explicitly targeted.
* The reported coordinates locate a sample on the source. Widths come from
  first normal hits on opposing triangles. Ray parity assumes an enclosed
  fluid region. An excluded interval can also separate disconnected domains.
* The topology scan covers the loaded surface. Width checks sample up to
  2,048 triangles with preference for layered patches and features. The
  interactive limits are 48 MiB, 600,000 triangles and 32,768 ray queries.
  Local volume refinement, anisotropy and layer retraction can change the
  actual fit. Check the walls, gaps and layer report after meshing.

## Wall decisions and repair history

Strict wall checking remains the default. The advanced cut-cell option
**Allow small offsets on flat walls** sets `cutCell/allowIsolatedWallOffsets`.
It is available with wall checking on. Use it only after reviewing the
sensitivity of the application to a small wall displacement.

All of the following must hold for the whole-mesh allowance.

* At most eight measured exceptions in total, each at most 0.75 local grid
  cells from the surface. The combined affected area must be at most 0.01%
  of each patch. Each four-cell neighbourhood may include at most four
  affected faces, counting the face itself.
* The source around each footprint must be a single, connected, nearly flat
  sheet on the same patch. The check extends three cells beyond the face.
  It rejects incomplete searches, nearby seams, marked edges, opposing
  sheets, creases and named sensitive regions such as tips and gaps.
* Every exception must be accounted for. Missing parts, unresolved distances,
  predicted invalid cells and failures of the written mesh still require
  attention. The warning lists the patch, coordinates, displacement and
  local cell fraction. Inspect every location in Quality.

The limits are conservative trial values. The volume test in
[check_wall_offsets.sh](../tests/tools/check_wall_offsets.sh) displaces a
panel vertex shared by four faces. Strict mode rejects 0.6 cells. The opt-in
mode reports it with a warning, rejects 0.8 cells and rejects the original
0.6-cell displacement when a predicted invalid cell is present. Separate
tests exercise a gap, crease, seam, marked edge, area, proximity and count.
The tests do not establish negligible flow impact for any real design.

**Quality → Repair history** shows whole builds, windows and splices.
Generation time excludes downstream quality repairs and validation. Window
counts cover the window only. A repeated site or a round without a new
minimum is evidence about work spent. Neither is an automatic stopping rule.
Older logs provide estimates from the available step timings. Missing
measurements appear as dashes.

Whole-mesh offset retries may reuse the previous surface and octree.
Previously, renaming existing refinement spheres invalidated the cache.
Only new spheres receive a new group prefix now. The comparison uses full
scalar precision and includes the active taper fraction and the position,
height and reach of each retreat that can affect thin-part refinement.
More than 4,096 such locations disable reuse for that build. A comparison
on a sharp NACA taper caught the need for these inputs. A dictionary-only
match changed the cell count even though both meshes passed.

## Checking a fresh solver start

**Check startup** reads the mesh without running CFD. For steady,
single-fluid incompressible flow it estimates uniform-start imbalance in
cells touching no-slip walls, excluding cells on open boundaries. It sums
absolute net flux per cell and divides by the total absolute incident flux.
A shared internal face contributes to both selected cells. For MRF this is
a stationary approximation. The saved VP1304 run 4 mesh measured 38.22%
over 608,650 eligible cells. No solver ran on the full mesh.

The provisional 25% advisory level comes from two overlapping VP1304 cuts.
MRF also prompts a comparison when eligible. There is no automatic change
of initialization. **Use potential-flow initialisation** selects the existing
`potentialFoam -writep` path in the saved setup. The Run solver review
shows the advice for fresh starts. Continuing a saved solution bypasses
this initialization. Check for an existing time-zero flux before interpreting
a uniform start.

## Comparing starts on a small piece

Open a case already containing the extracted piece and select **Test
stability on this piece**. The server checks the cell labels before any
OpenFOAM command and verifies the count with checkMesh. The limit is
250,000 cells on an uncompressed, single-region, connected mesh. Managed
cases must pass their usual launch checks. Imported experimental pieces
must pass the ordinary check. Extended failures remain visible in the
result. The diagnostic supports steady incompressible laminar or k–ω SST
flow and optional whole-domain MRF, with generated dictionaries and fields.

Each trial starts in a fresh temporary case. The diagnostic uses one core,
first-order convection, the saved relaxation and at most the first 60
iterations of the first stage. It first tests stationary potential flow.
It then pairs uniform and potential starts for stationary laminar flow,
stationary SST if requested, and rotation if requested. No stage inherits
fields from another trial. It records the maximum speed, kinematic pressure
range and continuity at every solver iteration. It reports incomplete
histories and retains early peaks even if the last value has fallen.

Only `.solver/stability.json` persists. It contains the effective numerical
settings, correction scheme, first stage, per-trial dictionary fingerprints
and histories. Changes to the model, mesh files, mesh-quality inputs or
OpenFOAM version make the report stale. The temporary cases and solver
outputs are removed on success or failure. There is no solver in the repair loop.

### VP1304 in water

Both GUI replays matched all 720 maximum-speed entries for the first 60
iterations of the [reference histories](vp1304-speed.csv) to within a
relative tolerance of 1e−7. The [GUI histories](vp1304-gui-stability.csv)
also include the pressure range and local and global continuity errors.
The inlet speed was 3 m/s. The saved first
stage targets 270 rpm with pressure, velocity and turbulence relaxation
of 0.2, 0.7 and 0.5. The following speeds are at iteration 52, in m/s.

| Cut | Start | Stationary laminar | Stationary SST | MRF with SST |
|---|---|---:|---:|---:|
| 19,756 cells | Uniform | 7,682 | 774 | 243.32 |
| 19,756 cells | Potential | 4.55 | 4.51 | 4.15 |
| 35,326 cells | Uniform | 4,578 | 6,913 | 931.32 |
| 35,326 cells | Potential | 5.58 | 5.58 | 4.85 |

The uniform-start spike occurs even without rotation or turbulence. These
cuts have artificial open boundaries and five extended check failures
each, including 182 and 242 face-tet failures respectively. The result
supports a startup recommendation for this setup. It does not isolate the
cause of the original full-domain failure or validate propeller performance.
See [the original experiments](VP1304_STARTUP.md) for longer runs and
details on initialization, relaxation and the ramp.

To reproduce the GUI test with OpenFOAM 14, Playwright and the retained
run 4 input, use a new output directory outside the source case.

```bash
source /opt/openfoam14/etc/bashrc
python3 tests/gui/check_vp1304_startup.py "$VP1304_RUN4" "$NEW_OUTPUT" --build build-of14
```

The test reads the full grid to extract whole cells. Only the two cuts are
passed to solvers. The source control files and mesh are never overwritten.
The standard check log must be present under its expected name, since
automatic non-orthogonal corrections depend on it. Both cuts reproduced
the original limited correction of 0.33 and two correctors.

## What the repair history reveals

The [archived wing histories](wing-repair-history.csv) come from the 19
December runs. Times sum recorded generation steps and omit untimed work.
To inspect a saved case with no mesh present, run
`python3 tools/summary/repair_progress.py /path/to/case`.

* At 48 wall offsets CRM-HL still had one predicted invalid face or cell.
  After a further two windows it had four offsets, the worst 1.14 mm from
  the nacelle. The next window repeated the count and worst location.
  Later windows reported 7, 8, 9, 17 and 12 offsets before reaching zero.
  Six windows failed to improve the previous minimum, accounting for about
  114 seconds. The older log cannot identify every repeated face.
* TC1 held at seven offsets on the wing for two consecutive windows, with
  a maximum of 0.214 mm or 0.685 cells. The next window cleared them.
  The last two windows after the first seven cost about 11 seconds.
* Both final splices reported zero displaced faces. The old quality loop
  still logged 27,326 face-tet failures for CRM-HL and 11,855 for TC1.
  Those historical counts predate the current written-mesh check. Neither
  wing was remeshed for this comparison. A wall allowance alone would
  leave the decomposition question open.

## GUI regression on 21 December 2026

Each OpenFOAM release ran the 62 saved geometries via the GUI with the
reference single-thread settings. The [case results](mesh-readiness.csv)
show the common cell counts and verdicts. Both releases passed every
ordinary checkMesh test. The stricter test found the same 756 failed
face decompositions per release across 16 cases. The 50 cut-cell cases
logged wall measurements with no reported missing patches, unmeasured
wall points, unresolved offsets or predicted invalid cells. The 12 snapped
cases do not run this cut-cell distance check. Their `measuredWallRound`
column is false and gives no evidence about wall displacement.

| OpenFOAM | Cut cell passes | Snapped passes | Total passes | Held for face decomposition |
|---|---:|---:|---:|---:|
| 13 | 36 / 50 | 10 / 12 | 46 / 62 | 16 |
| 14 | 36 / 50 | 10 / 12 | 46 / 62 | 16 |

The largest counts were 279 on `rotor37_coarse`, 152 on
`propeller_cut_cells`, 72 on `naca0012_wing_tip_offset_layers` and 68
on `propeller_offset_layers`. These regression propellers are separate
from the VP1304 startup experiment.

On each release ten mesh hashes matched the older reference files and all
52 differences received a boundary audit. The geometric comparison flagged
two patch areas above 1% change, the blade in
`blade_on_floor_sheet_layers_cut_cells` at +1.53% and the body in
`thin_plate_vanishing` at +1.96%. Both differences also occurred on the
preceding build. The audit records discrepancies and does not certify
boundary accuracy.

After correcting the cache key, all 12 cases that had reused the octree
were rerun on both releases. Only the NACA sharp taper changed, restoring
123,327 cells. The final builds reused the octree 35 times across 11 cases
per release. All 15 targeted comparisons to the preceding OpenFOAM 14
build matched the hash of the five mesh files after header filtering.
A blank in that column means there was no direct comparison. Enabling the wall allowance through the
GUI on the sharp taper, acute notch and knife wedge produced the same
hashes and verdicts as strict mode. None qualified for an exception.

### Timing with 32 threads

On OpenFOAM 14 the GUI alternated the previous and updated builds. Each
entry is the median of three mesher times. The first series preceded the
taper correction. The second used the final executable and reversed the
order of each pair. The system spent substantially more CPU time in the
kernel during both builds in the second series. Compare within each series.

| Case | Series | Previous | Updated | Reduction |
|---|---|---:|---:|---:|
| Leaning blade | Initial | 10.40 s | 9.40 s | 9.6% |
| Leaning blade | Final | 17.07 s | 16.31 s | 4.5% |
| Flat plate | Initial | 8.53 s | 8.03 s | 5.9% |
| Flat plate | Final | 10.87 s | 10.02 s | 7.8% |

[All 24 timings](mesh-readiness-timing.csv) include elapsed GUI time,
mesh hash and thread observations. Each case kept the same hash throughout.
The blade remained held for face decomposition. The plate passed.

The GUI requested and limited OpenMP to 32 threads on CPUs 0–31. Every
run had a sampling interval in which 32 threads accumulated CPU time.
Two plate runs briefly listed 51 or 63 Linux tasks, with at most 32
accumulating CPU time per sample. The monitor sampled at roughly 0.2 s
intervals. Mean CPU equivalents divide user and system time by elapsed
time and include overhead. The measurements show intermittent use of
all threads and give no general speedup estimate for other geometries.
