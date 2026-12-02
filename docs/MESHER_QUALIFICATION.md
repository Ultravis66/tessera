# Mesher qualification on three fluid volumes

December 2026. This private working build was reviewed on the NACA 0012 wing in a spherical fluid volume, Rotor 37, and the propeller. Ordinary OpenFOAM mesh quality, fidelity to the supplied surface, and runtime were judged separately.

## Scaling

The host was an AMD Ryzen 9 7950X3D with 16 physical cores. Each mesh ran alone with OpenMP pinned to one hardware thread on each selected physical core. The table gives mesher-process wall seconds from the external timer on OpenFOAM Foundation 13. The time includes local repairs and mesh writing. Post-run geometry audits and OpenFOAM checks are timed separately from the mesher. Each thread count has one observation per row, with an additional 16-core before/after pair on Rotor 37.

| Geometry and setting | Cells | 1 core | 4 cores | 8 cores | 16 cores | 1 to 16 speedup |
|---|---:|---:|---:|---:|---:|---:|
| NACA wing in sphere, Offset / on | 768,736 | 63.39 | 27.94 | 22.20 | 20.22 | 3.14× |
| Rotor 37, Offset / on | 844,115 | 89.22 | 46.18 | 37.23 | 38.32 | 2.33× |
| Propeller, Constraint Planner / off | 545,095 | 31.90 | 15.24 | 12.28 | 12.87 | 2.48× |

On these three benchmarks, all five native mesh files (points, faces, boundary, owner and neighbour) were byte-identical across the four thread counts. Eight cores edged out 16 on the propeller and Rotor 37. The extra cores still helped the wing. These single observations describe the tested machine and case settings.

Rotor’s folded-column search used to construct a smoother for each candidate cell. Each construction classified every boundary point. The search now shares one read-only geometry object across all candidates. The quality criteria and iteration order are unchanged.

| Rotor 37 offset, 16 physical cores | Before (s) | After (s) | Fold repair before (s) | Fold repair after (s) |
|---|---:|---:|---:|---:|
| Sweep | 46.44 | 38.32 | 12.15 | 3.77 |
| Reverse-order repeat | 38.87 | 35.35 | 7.40 | 3.61 |

## Geometry and acceptance

The 18 final runs include nine version/geometry/setting combinations at 16 cores and nine lower-core repeats. All passed ordinary `checkMesh -constant`. The cut switch is the requested setting. Offset builds the layer front on cut topology under either switch setting. All 18 runs completed within the watchdog limits. No flow solver was run during this qualification.

| Version | Geometry | Layers / cut switch | Cells | Max skew | Max non-orthogonality (°) | Mesher (s) |
|---|---|---|---:|---:|---:|---:|
| 13 | Propeller | Constraint Planner / off | 545,095 | 2.995 | 69.76 | 12.87 |
| 13 | Rotor 37 | Offset / on | 844,115 | 3.521 | 82.55 | 38.32 |
| 13 | NACA wing in sphere | Legacy Enhanced / off | 2,297,534 | 3.497 | 79.50 | 102.06 |
| 13 | NACA wing in sphere | Offset / on | 768,736 | 3.530 | 81.08 | 20.22 |
| 14 | Propeller | Legacy Enhanced / on | 1,129,956 | 3.914 | 84.14 | 104.84 |
| 14 | Propeller | Offset / off | 578,321 | 3.498 | 79.99 | 10.08 |
| 14 | Rotor 37 | Constraint Planner / off | 415,139 | 3.797 | 84.72 | 122.29 |
| 14 | Rotor 37 | Offset / off | 844,115 | 3.521 | 82.55 | 36.00 |
| 14 | NACA wing in sphere | Constraint Planner / on | 2,722,065 | 3.498 | 79.88 | 79.62 |

Sixteen final meshes were byte-identical to the comparison build on all five native mesh files. The other two were wing cases with the same faces, patch definitions and cell addressing. The cut wing had identical boundary coordinates. Ten snapped-wing boundary vertices differed by at most 19.3 picometres between runs. Repeating the surface audits returned the same wall peak, 99th percentile and area above the distance thresholds.

### NACA wing in sphere

The wing formed one connected closed wall under all three tested layer methods. The largest sampled interior distance to the input surface was 0.89 mm on snapped Legacy Enhanced, 6.77 mm on cut Constraint Planner and 8.14 mm on Offset. The largest Offset vertex deviation was 8.33 mm. The old failing control contained a detached 20-triangle wall approximately 1.38 m from the wing. Ordinary mesh checks had accepted that older mesh. The component and distance audits detected it.

### Propeller

The reference contains a connected rotor wall and a separate enclosure. Snapped Constraint Planner and Offset reproduced those two components. Sampled peak wall-interior errors were 1.84 mm and 4.12 mm respectively.

With standard cuts, Legacy Enhanced reproduced 47 extra closed shells around the propeller, despite passing ordinary checks. Their combined area was about 1.17 cm², and their total excluded volume about 13 mm³. The largest sampled distance on the full propeller wall was 6.35 mm. The worst shell-interior distance was 0.63 mm. A checkpoint after template generation already contained all 47 shells before layers were generated. The same defect was present in earlier cut Constraint Planner results.

For this four-layer propeller, enabling both existing options below on copies of the same input produced one connected rotor wall with Legacy Enhanced and Constraint Planner on OpenFOAM 13 and 14. The whole boundary then had the expected two components.

```foam
cutCell
{
    enabled true;
    cutThinParts true;
    recoverSharpEdges true;
}
```

The test used a nominal 6.25 mm rotor surface cell size, a first-layer cap of 0.60 mm, growth ratio 1.3 and local layer repair enabled. In the complete Legacy Enhanced mesh, the sampled peak wall-interior error fell from 6.35 to 3.42 mm and the vertex peak from 6.66 to 3.65 mm. The two methods retained all four layers on about 97.3% of the sampled wall area. The settings took roughly 173–176 s on 16 cores. The standard cut Legacy Enhanced case was faster. Five categories still failed the extended checks in both Legacy meshes. Thin-part recovery decreased face-tet flags but increased low-weight and low-volume-ratio faces. These results qualify this resolution and geometry.

A separate trial with only `finalRepairKeepWallClosed true` still had the 47 shells in its saved pass and seven validity errors in a subsequent pass. It was stopped at 4 min 57 s. A closed shell can enclose an unintended pocket.

### Rotor 37

The snapped Constraint Planner mesh retained only 11.72% of the input blade-tip patch area. The cell walk verified a fluid passage across 9.54% of the sampled tip area. Some blade and shroud polygons shared edges where the input surfaces are separate. Offset retained the named tip and all 144 clearance probes hit both walls, but the minimum measured gap was 94.3% of the input gap and the cell walk verified a connected passage on 98.5% of the sampled tip area. Direct edge checks still found local blade-to-shroud contact. These meshes need a separate clearance assessment before a tip-leakage study.

On the snapped repair path, snapshots taken either side of the repair in the same run showed exactly the same ordered boundary coordinates, polygons and patch metadata on all 73,324 Rotor faces and 99,171 wing faces. Preserving the existing boundary during repair cannot recover a tip patch that was already under-resolved.

## Reproducing the checks

Use separate case copies and version-specific builds. Retain the original geometry, dictionary and OpenFOAM version for each comparison. Use the same physical CPU list for each repeated timing. The example below uses 16 physical cores on a host with adjacent sibling CPU IDs. Verify this mapping with `lscpu -p=CPU,CORE` before choosing an affinity mask.

```sh
OPENFOAM_VERSION=14 ./build.sh
OMP_DYNAMIC=FALSE OMP_PROC_BIND=spread OMP_PLACES=cores taskset -c 0-30:2 tests/tools/run_mesher.sh "$CASE" "$PWD/build-of14" 16 30 8
python3 tools/summary/boundary_audit.py "$CASE" --out "$AUDIT" --require-component-count
```

Compare both directions of distance in the [boundary audit](BOUNDARY_AUDIT.md), inspect the patch-specific junctions, and use the named tip/shroud gap walk for tip-clearance work. Component counts alone cannot rule out a spike attached to a wall or a mislabeled patch. The extended OpenFOAM checks and solver accuracy have separate acceptance criteria.

## Required cut walls and thin passages

A positive-area input region assigned to an OpenFOAM `wall` must have faces in its
written destination. A rename or explicit merge uses the actual patch mapping.
A cut mesh with a missing required wall is refused before it can be selected.
If a later quality pass loses a required wall, the earlier complete mesh is kept.
The check also applies when the quality loop is disabled. Untyped STL regions
start as generic patches. Assign their physical boundary types when preparing a case.
For a wall intentionally outside the fluid domain, `cutCell/optionalWallPatches`
accepts exact original region names. Existing meshes on disk can be from an
earlier run. Use the current runner status to identify a refusal.

One named patch can contain multiple bodies. A wall with faces on one surviving
body satisfies the presence check. Compare the number of connected shells with
the input, measure the distance in both directions and inspect functional gaps
when individual bodies are important.

A test with two parallel fins translated together through nine grid positions
showed why ambiguous edge intersections alone are insufficient for automatic
refinement. At three positions one fin remained and the crossing detector did
not request refinement. An experimental second check compared component counts
and sampled surface distances, and kept the best ordinary-check-passing mesh
with the requested topology. It recovered both fins and their gap at all nine
positions. On a rotated plate the closest mesh by distance gained a detached
shell. Distance-only retries remain unsuitable for this case.

### Automatic recovery for a named closed wall

Use this when an entire source region encloses one or more bodies that must be
present in the fluid mesh. For example, this input uses metres and allows a
maximum sampled deviation of 5 mm on the recovered blade.

```foam
cutCell
{
    enabled             true;
    cutThinParts        true;
    recoverSharpEdges   true;
    recoverClosedWall   rotor;
    recoveryMaxDistance 0.005;
}
```

`recoverClosedWall` takes the original region name. The checker follows its
triangles across internal feature-edge splits and boundary renaming. The region
must form closed manifold shells and have a wall destination separate from
unrelated regions. A wing split into upper, lower and tip regions does not meet
the single-region prerequisite. A blade that terminates at an open boundary
also needs a different check.

The native checker compares connected shells along the polygon edges, checks
that faces form one fan around each vertex, and compares the Euler
characteristic of corresponding shells. The last check distinguishes a ring from
a solid plug. With multiple shells, nearest-surface assignments must agree in
both directions. The reference is the triangulated surface after any requested
geometry preprocessing. An intact wall proceeds through the usual quality loop.
Geometric error alone cannot trigger this recovery.

A topology mismatch can trigger three rebuilds with progressively finer local
cells. A pinched vertex identifies a small local box. A missing body provides
only the CAD location, so recovery uses padded source-body boxes. A retry obeys
the configured minimum size, the open-seam floor and a per-attempt budget of
250,000 estimated box cells. This estimate covers the requested boxes. The
entire mesh is regenerated, including any requested layers.

To qualify a recovered wall, the checker measures both directions at vertices,
face centres and the midpoints between them. The run must retain layers, stay
within the quality loop's volume and boundary checks, have zero native validity
errors, and meet the skewness acceptance limit. Every other named boundary
must retain its type and oriented polygons, including their vertex coordinates.
Changes to numbering, face order and the starting vertex of a face are allowed.
A failure keeps a previously qualified pass if available. Otherwise the runner
reports a refusal. An existing mesh in the case directory may be from an older
run.

The tolerance is in case length units and applies to a rebuilt wall. The
sampling does not establish a continuous surface-error bound or a minimum
number of cells through a passage. For CFD-sensitive gaps, inspect width and
connected fluid cells on the finished mesh. Multi-node meshing has not been
qualified.

On OpenFOAM 13 and 14, the recovery preserved the 0.035-wide fluid gap at
nine grid translations and eight additional compound rotations (7 to 87 degrees
about the second axis). At every tested rotation, 81 independent lines crossed
the written gap through connected owner/neighbour cells. Two additional
inclined ring geometries retained connected fluid through their bores.
Overlapping refinement boxes on nearby bodies share cells; the budget credits
at most one intersection per box, at the coarser requested density.

On a roughly 1.17-million-cell propeller, independent polygon checks found a
pinched vertex on each previous final mesh. Recovery removed the pinch on
both versions. Inlet, outlet and side polygons matched the previous meshes
exactly. With the constraint planner on version 14 one wall retry was enough.
Legacy enhanced on version 13 took three. The worst sampled wall-to-input
distance remained 3.64 mm on version 14 and improved from 3.64 to 2.81 mm on
version 13. A thin disk with persistent pinches and a much smaller pair of fins
were refused on both versions. On a coarser version-14 propeller with
`cutThinParts` and `recoverSharpEdges` disabled, the original mesh had 48
wall shells for one input body. Three local retries left non-manifold wall
vertices, so the run was refused. Both switches were enabled on the qualified
propeller meshes above. Passing ordinary `checkMesh` alone does not distinguish
these outcomes.

A 540,635-cell fin case with one recovery rebuild took 35.1, 20.0, 18.2 and
15.9 seconds at 1, 4, 8 and 16 physical cores on a Ryzen 9 7950X3D. The five
native mesh files were byte-identical across the sweep. The two template
generation stages together took 13.1 seconds at one core and 7.5 seconds at
16. These timings cover one workstation. Use the single-node sweep in
[Development](DEVELOPMENT.md#scaling-an-openmp-mesh-on-one-workstation-or-hpc-node)
to measure a larger machine.

Run `python3 tests/regression/check_closed_wall_recovery.py build` and repeat with
`build-of14` to check restored fins, renaming, unrelated boundaries, invalid
input and the refinement floor.

Run `python3 tests/regression/check_cut_wall_presence.py build` and repeat with
`build-of14` to exercise the native refusal, disabled quality loop, renamed and
merged walls, and an explicitly optional surface.

## Sharp-edge recovery as the ordinary cut-cell default

With a 10 mm requested wall size, two Constraint Planner layers and a 2 mm
stack on the NACA 0012 wing, the original wall extended 7.172 mm beyond a
tip plane. On OpenFOAM 13 and 14, omitting `recoverSharpEdges` produced
1,110,066 cells, passed regular `checkMesh` and removed the measurable spanwise
protrusion. Setting it to `false` on version 14 reproduced the 7.172 mm
protrusion. The corrected version-14 mesh still failed four extended checks.

On the version-14 Rotor 37 Constraint Planner case, sharp-edge recovery
passed regular `checkMesh` in one quality pass and produced 362 faces above
70 degrees, compared with 501 in the earlier two-pass reference. On the
four-layer Legacy Enhanced propeller, maximum sampled rotor wall-interior
distance to the CAD fell from 6.35 to 2.63 mm. Both propeller runs had 47
detached rotor wall components. Their combined area rose from 1.17 to
1.71 cm² and faces above 70 degrees increased from 419 to 766. For that
propeller, the separate test using both sharp-edge and thin-part recovery
gave one connected rotor wall. Thin-part recovery remains opt-in.

The version-13 runs reproduced the version-14 cell counts for these two
layered turbomachinery cases. Of the nine cut-cell regression fixtures on
each version, only the unlayered propeller changed its saved mesh. Its cell
count rose from 457,975 to 458,305, its rotor area rose from 1.07033 to
1.07059 m², and regular `checkMesh` passed. The single-patch rotated box
now exercises the implicit default against its previous explicit-on reference.

## Leading-edge wall at a refinement transition

The 14-layer NACA 0012 case had a 2.5 mm leading-edge refinement box,
a 10 mm target stack and a 0.1 mm first-cell cap. Sharp-edge recovery was
already enabled. A cut-stage checkpoint showed a protrusion on the lower
surface at the negative-span tip. The largest wall-vertex error was
2.763 mm. The mesh passed regular `checkMesh`.

The cut-stage repair found one invalid face on a cell with a volume of
7.994e-9 m³, about 13.4% of its largest neighbour. Absorbing this cell
turned its internal grid faces into part of the wing. Considering the
volume of the parent octree cube when ranking repairs let the mesher split
the cell behind its wall face. Both the original and corrected cut stages
met the same validity targets. Neither needed to drop an inverted cell.

With the original case settings, the complete OpenFOAM 13 and 14 meshes
passed regular `checkMesh`. The largest sampled lower-wall triangle-centre
error in the leading 35 mm of chord fell from 2.322 mm to 0.154 mm.
On OpenFOAM 14 the run took 176 s on 16 threads, compared with 143 s
previously. Reported median stack heights remained 9.84 mm on the lower
wall, 6.69 mm on the upper wall, and 5.68 mm on the tip. This change is
confined to repairs that have an octree parent volume available.

A separate case experiment set `absorbFraction`, `absorbInvalidFraction`
and `finalAbsorbFraction` to zero. Its measured leading-edge error fell to
0.058 mm and regular checks passed. The extended checks still flagged five
categories. These settings may leave cells unrepaired on another geometry.

All 14 cut-cell and offset-layer regression fixtures retained their
version-specific mesh hashes on both OpenFOAM releases. On version 14 the
layered Rotor 37 and propeller runs also retained byte-identical points,
faces and patch definitions. A separately generated wing reproduced four
leading-edge polygon centres more than 1 mm from the input geometry on the
previous release and zero with the repair. Eight such samples farther aft,
with a peak of 1.215 mm, stayed at the same coordinates and distances.
