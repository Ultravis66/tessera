# Production layer matrix

Run the wing in a sphere, Rotor 37 and the three-dimensional propeller on each build.
Give the driver cases that have the geometry and meshDict for the operating point you
want to test. It copies their inputs and varies the layer method and cut switch.
Rotor uses wall type for the hub, shroud, tip and four blade patches at generation time.
The supplied production Rotor case ordinarily makes these changes during solver setup.

~~~sh
for build in build build-of14; do
    EXTENDED=1 python3 -B tests/layers_matrix/production.py \
        --build "$PWD/$build" --out "$TEST_BOX/production/$build" \
        --lock "$TEST_BOX/cpu.lock" --cpus 0-30:2 --threads 16 \
        --wing "$WING_CASE" --rotor "$ROTOR_CASE" --propeller "$PROPELLER_CASE"
done
~~~

Use an empty output location and choose the CPU list for your host. Each of the 18 runs
in a build holds the same advisory file lock, including its checks. The runner watches
the mesher for lack of log progress and records timeout, memory and regular quality
failures. The switches for the two limits are in minutes. Summaries record the actual
build library digest, observed route, quality results, and measured layer coverage.
A run returns a failure if the runner fails, the route is unverified, or a requested
production wall has no measurable layers. The extended checks are tracked separately.

For constraint planner and legacy enhanced, each cut setting exercises a distinct core.
Offset layers extrude from a cut front. The off row verifies the current forced-cut
behavior and appears as such in the evidence. The six offset off selections across
two builds and three geometries provide no test of a snapped offset implementation.

Compare the achieved count, coverage, first height and total height per patch in
run_summary.json. A nonempty layer is a minimal test. Inspect local surface fidelity
and clearance with the boundary audit and the physical gap probes as separate checks.

## Reproduce local repair on the cut Rotor 37

The focused case uses the archived tip-clearance surface and regenerates the blade feature edges. It requests five layers on the hub, shroud and four blade patches, with a 0.05 mm first-cell cap and 0.452155 mm total depth. The tip clearance uses the existing three-cell gap fill.

~~~sh
case_dir="$TEST_BOX/local-repair-of14-planner"
python3 -B tests/layers_matrix/local_repair.py stage "$case_dir" --method constraintPlanner
OMP_PLACES=cores OMP_PROC_BIND=spread OPENBLAS_NUM_THREADS=1 EXTENDED=1 \
    flock "$TEST_BOX/cpu.lock" taskset -c 0-30:2 \
    tests/tools/run_mesher.sh "$case_dir" "$PWD/build-of14" 16 25 3
OPENBLAS_NUM_THREADS=1 python3 -B tests/layers_matrix/local_repair.py check "$case_dir"
~~~

Use a fresh scratch directory for each version and method. Repeat with `build` for OpenFOAM 13 and `--method legacyEnhanced` for the other sheet planner. Adjust the CPU mask for the host. The check requires a retained local split, an ordinary quality pass and five cells within 10% of the specified depth on at least 5% of **each whole target wall**. This floor detects a return to the global rollback. The audit also reports the actual verified percentages. Compare the extended checks separately.
