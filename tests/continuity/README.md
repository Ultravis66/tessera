# Independent solid continuity test

This test requires Python 3, NumPy and VTK. It reads a closed fluid-domain reference (ASCII FMS or multi-solid ASCII STL) and the exported OpenFOAM points, faces and boundary. It does not load the mesher, use its cell classification or require a solver. No case files are modified.

## Run

Use an existing pair of cases with identical reference geometry. Set `RESULTS` to a new output directory. From this directory, an example for a sharp section turned clockwise by four degrees is

```sh
python3 -B test_solid.py
python3 -B suite.py /path/to/off $RESULTS/off-scan turn4
python3 -B suite.py /path/to/on  $RESULTS/on-scan  turn4
python3 -B compare.py $RESULTS/off-scan/turn4 $RESULTS/on-scan/turn4 --out $RESULTS/delta.csv
```

The mesh inputs are `/path/to/off/turn4` and `/path/to/on/turn4`. Use a fresh off run when the reference or sampling settings change. The runner takes a list of names, for example `$(cat sweep.txt)`. In the stored controls `wing` denotes naca0012_wing_tip_offset_layers, `prop` the large propeller rotor, and `rotor` Rotor 37. The sweep and rotors used gradualRetraction 3. The off controls used knifeEdgePartFraction 0. The disk witness at 99.53% chord lies 4.70 mm from the edge of a one metre section.

For other inputs, supply patch names and a scan frame directly. The first axis gives the station, the second the ray direction and the last the slice coordinate. Mesh patch names can be supplied separately with `--mesh-walls`. Use `--surface` to override the surfaceFile path in system/meshDict. To compare two arbitrary cases use identical arguments for both scans.

```sh
python3 -B solid_continuity.py /path/to/case --walls upper lower \
    --frame xyz --origin .5 0 0 --turn 4 --airfoil \
    --sections 2000 --rays 500 --out $RESULTS/section
```

The scanner exits with 0 for no mismatches, 1 for raw discrepancies and 2 for no coverage or degenerate triangles. The suite runner retains all baseline discrepancies. The comparison command exits nonzero for a new discrepancy, an increase at a matching location or incompatible sampling. It compares the frame, slice, station, reference depth rank, kind and dimensions. The absolute tolerance is 1e-12 in input units. Degenerate triangles are compared by patch, location and diameter. A missing result or incompatible reference must be investigated.

## Stored controls

The checkout keeps five controls. `naca` covers a sharp disk, `wing` a physical tip, `wedge_knife_thinning` a thin wedge, `rotor` a blade-tip rim and `flat_plate_offset_layers` a one-sided sheet. For a matching scan, pass the corresponding directory, such as `baseline/naca`, as the first argument to `compare.py`.

`summary.csv` records the original 35 control counts. For the remaining cases, including the turned disks, scan the two meshes as above. The original compressed limits are also available in commit `3fea2e8`. To retrieve a particular control into an empty results directory, use, for example,

```sh
git archive 3fea2e8 tests/continuity/baseline/turn4 | tar -x -C "$RESULTS"
```

## Reading a baseline

Rays are ordered by intersection depth across **all** patches. An exit from fluid and the following entry on the chosen walls bound the reference solid. A corresponding interval must have positive thickness, overlap the reference and have opposed outward normals. The test also records whether its midpoint is still inside. For a single external wall use `--sheet` to check the expected single crossing. Such a wall has no enclosed thickness to measure.

Each run writes report.json, mismatches.csv and degenerate.csv. CSV distances are in input units. Every mismatched interval has a world-coordinate midpoint, reference limits, triangle IDs, written face IDs, crossing depths and the measured uncovered length, internal split gap and length with reversed normals. A split can coexist with a missed midpoint. Interior and silhouette distinguish a missing interval bracketed by retained solid in the same run from a loss reaching the projected outline.

Stored limits use the same indexing and dimensions, compressed as CSV, with the input SHA-256 and sampling settings in sampling.json. The scanner does not update them. Counts in summary.csv are sampled intervals or sheet rays. The maximum uncovered length is along a ray and can be large on a grazing section. It is not a normal wall offset or a passage width.

A flag alone cannot prove a through-passage. Clipped surfaces, changing depth rank at a hub and triangulation of warped polygons warrant local review. Recheck with `--triangulation centres` and inspect the full boundary. For example, the Rotor 37 control at x = 241.467356 mm and z = 32.041697 mm has a local tip chamfer. The entire missed interval lies within 0.04646 mm of the input rim, inside the 1.75-cell distance at a local pitch of 0.125 mm. The blade tip itself carries 14 layers. That control is within the geometric allowance even though the bare-rim cut is inactive. Its discrepancy remains in the comparison. Sampling cannot prove global continuity.

## Three-wall corner on a finite wing

Use a new output directory for the 1 m chord, 50 mm span NACA 0012 with a physical wall at **each** end. The edge at the back meets the upper skin, lower skin and end wall. All three get 30 layers, a 5 µm first layer and a growth ratio of 1.2. The generator rejects zero-area triangles and edges with an incidence other than two. The enabled and disabled cases differ only in `knifeEdgePartFraction`.

Run from this directory with OpenFOAM and the matching local mesher build on the path. Set `RESULTS` to an absolute path. For example, for OpenFOAM 14 use `PATH="$PWD/../../build-of14/bin:$PATH"` and `LD_LIBRARY_PATH="$PWD/../../build-of14/lib:$LD_LIBRARY_PATH"` after sourcing OpenFOAM.

```sh
python3 -B physical_tip.py generate "$RESULTS/off/finite" --off
python3 -B physical_tip.py generate "$RESULTS/on/finite"
for setting in off on
do
    caseDir="$RESULTS/$setting/finite"
    ( cd "$caseDir" && cartesianMesh >log.cartesianMesh 2>&1 &&
      checkMesh -constant -allGeometry -allTopology >log.topology 2>&1 ) || exit 1
    python3 -B suite.py "$RESULTS/$setting" "$RESULTS/$setting-scan" finite
done
python3 -B physical_tip.py check "$RESULTS/on/finite"
python3 -B compare.py "$RESULTS/off-scan/finite" "$RESULTS/on-scan/finite" --out "$RESULTS/changes.csv"
```

Check the final `Wall check` line for off-surface vertices, open cells in the extended topology check and the scan differences. A section can miss an outward protrusion. The direct test checks for protrusions past both end planes. It requires distinct trailing-edge stations, both endpoints shared by all three patches and the same uninterrupted chain of edges on both skins. It is deliberately specific to the generated wing. The disabled control has a known protrusion at the negative span end, a short edge at the other end and repeated edge points. The enabled case should have neither. A face with vertices on two adjacent patches can still bridge their rim.
