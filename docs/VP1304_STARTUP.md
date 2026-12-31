# VP1304 blade-foot startup

OpenFOAM 14, 21 December 2026. This diagnostic uses the original GUI run 4 grid
(14,061,368 cells, build bd012f8). All flow experiments used small pieces. The newer
14,096,766-cell grid has [separate mesh results](VARIABLE_LAYER_REPAIR.md).

The [Simulation tab guide](MESH_READINESS.md#comparing-starts-on-a-small-piece)
covers the automated comparison and the 60-iteration GUI replay of these cuts.

## What changed the result

On both pieces, a uniform start caused runaway speed even in stationary laminar flow.
The GUI option **Start from a potential-flow solution** kept all six serial comparisons
bounded through 150 iterations. Both seeded rotating runs went on to 550 iterations.
The measured wall speed reached 900 rpm. This supports trying that startup on a
qualified full case. It does not establish convergence, accuracy, or the cause of
every full-propeller failure.

![Peak speed over 150 rotating iterations with uniform and potential-flow starts on the larger cut, serial and parallel](vp1304-startup.png)

The table gives maximum cell speed in m/s at iteration 52, when the original full-grid
run was stopped. Each row compares the same cells and physics. Each run began from
its own initial fields. The standalone potential-flow calculation was a preliminary
check and never carried a solution from one physics level to the next.

| Physics | Small, uniform | Small, potential | Large, uniform | Large, potential |
|---|---:|---:|---:|---:|
| Stationary laminar | 7,682 | 4.55 | 4,578 | 5.58 |
| Stationary SST | 774 | 4.51 | 6,913 | 5.58 |
| Whole-piece MRF and SST | 243 | 4.15 | 931 | 4.85 |

[Run summaries](vp1304-startup.csv) give the maximum over each interval, its iteration,
the last value, and the final local continuity error. [Speed histories](vp1304-speed.csv)
give each iteration. Speeds are absolute. The spike cell column tracks one fixed
location, and is blank for MPI because the spatial field was saved only at the end.

## What the first two iterations show

The original peak was at (−18.910512, −28.465706, −24.132005) mm. Its seven-face
cell touches the hub. Its volume divided by largest face area is 5.14 µm, its worst
internal non-orthogonality is 25.7°, and its smallest interpolation weight is 0.204.
Two incident faces appear in the extended decomposition set.

At iteration 2, stationary SST and rotating SST with uniform starts reached their
highest speeds at the same physical cell on both cuts, 6.07 mm away from the
historical peak. This early cell had no incident face in the decomposition set.
On the larger piece, 3,062 cells in stationary SST were already above 10 m/s.
At iteration 52 the stationary maximum had moved to within 5.19 µm of the full-run
peak. Its proximity identifies a sensitive stack. Neither the first nor the last
maximum identifies a cell that should be deleted.

The original setup initialized the internal velocity to (−3, 0, 0) m/s throughout
the domain. For stationary startup, estimate the flux balance of each wall-adjacent
cell that touches no open patch. Use the uniform velocity dotted with each internal
face area vector, or the initialized flux from potentialFoam. Wall flux is zero.
Sum the absolute net flux of each selected cell and divide by the sum of absolute
face fluxes over the same cells. A shared face contributes once for each incident
selected cell. This measures the starting field before any SIMPLE correction.

| Piece | Eligible cells | Uniform | Potential flow |
|---|---:|---:|---:|
| Small | 2,154 | 27.21% | 0.00230% |
| Large | 3,235 | 29.34% | 0.00172% |

This is a candidate setup warning. Two overlapping pieces of one propeller cannot
calibrate a general cutoff. Check known-good uniform starts and independent failing
geometries before using it to trigger an action.

## Which fields matter

For the rotating case, reset all initial fields and substitute selected time-zero
files from the GUI potential-flow start. These short runs isolate sensitivity to
the starting fields. They are diagnostic controls only.

| Files substituted | Small, peak speed at 60 | Large, peak speed at 60 |
|---|---:|---:|
| Velocity | 4.10 | 4.78 |
| Face flux | 4.14 | 4.81 |
| Velocity and face flux | 4.09 | 4.78 |
| Pressure | 10,680 | 46,910 |

Velocity alone and face flux alone each prevented sustained growth during this
interval. Initializing pressure alone did not. Keep the existing GUI initialization
together for normal use. These tests do not isolate a unique initiating mechanism.

## Rotation, restarts and parallel sensitivity

The saved first stage multiplies 900 rpm by 30%. Its 200-iteration ramp is still
rising when stage 1 ends at iteration 150. The next stage writes a new table against
the same absolute iteration counter. The written hub velocities verify 209.25 rpm at
150, 701.55 rpm at 151 and 900 rpm at 200. This jump comes too late to explain the
original failure at 52.

Both serial runs continued from the potential-flow start through the 400 additional
iterations. The table uses the actual hub velocity for rpm and the absolute difference
between incoming and outgoing volume flux divided by total incoming flux for imbalance.
The last column is the population standard deviation of local axial blade force divided
by the absolute mean over iterations 451–550. Forces from a cut depend on the imposed
open boundaries. Their absolute magnitude and direction cannot be extrapolated to the
complete propeller.

| Cut and stage 2 | Final rpm | Maximum speed in stage 2 | Original cell speed at 550 | Final flux imbalance | Force variation |
|---|---:|---:|---:|---:|---:|
| Small, saved ramp | 900 | 17.57 m/s | 2.48 m/s | 1.92e-8 | 0.23% |
| Large, saved ramp | 900 | 19.90 m/s | 2.46 m/s | 1.85e-7 | 12.42% |
| Large, continuous ramp | 900 | 17.33 m/s | 2.46 m/s | 1.76e-8 | 15.19% |

The [second-stage histories](vp1304-stage2.csv) include absolute speed in m/s, local
continuity, axial force in N and axial torque in N m. The continuous control used the same iteration-150 fields and rose from 209.25 rpm
to 900 rpm by 350. It reduced the maximum speed during the second stage. It did
not reduce the final force variation. The two programs also differ in time at full
speed. Neither establishes steady loading on the larger cut.

On the large cut the first-stage MRF comparison was repeated on 32 MPI ranks with
matching cell partitions. The uniform start reached 2,395.64 m/s at iteration 75
and returned to 5.24 m/s by 150. The initialized run peaked at 11.17 m/s at iteration
1 and ended at 4.25 m/s. Serial and parallel numerical trajectories differed strongly
for the uniform start. Inspect the entire history, including the worst excursion.
The parallel test checks sensitivity to decomposition. These pieces are too small
to measure production scaling.

## Method and limitations

* The saved mesh was read through links to the five grid files, using OpenFOAM
  subsetMesh to make a 53,988-cell intermediate selection. No solver used this
  selection or the full mesh. An initial rectangular cut exposed skewed faces and
  a trial cut had a shared boundary edge. Both were discarded before flow testing.
  The final cuts contain 19,756 and 35,326 cells. Their nearest artificial face
  centres are 10.09 and 12.79 mm from the peak. Whole cells and wall patches are
  retained, and cell centres match the source within 3e-17 m.
* Both cuts have a single fluid region, pass ordinary checkMesh and have no cells
  flagged by the standalone least-squares check. The extended check reports 182
  and 242 decomposition errors, with 98 and 129 unique faces in lowQualityTetFaces.
  Other extended warnings remain, including low weights and volume ratios. The
  large cut also has two faces in edgeFaces. The diagnostic does not change the
  production solver gate.
* The original wall conditions, water properties, 3 m/s inlet along negative x,
  pressure outlet and freestream side conditions were reused. Exposed axial faces at
  the ends form the inlet and outlet. Other exposed faces use the freestream pair.
  These open surfaces are artificial. Neither cut includes the full induced flow.
* The runs use the saved first-order, steady SIMPLE setup, Gauss gradients,
  pressure/velocity/turbulence relaxation 0.2/0.7/0.5, and k-omega SST where
  enabled. Stationary controls remove the rotating frame and use no-slip walls.
  The results belong to these settings, mesh hashes and process counts. No production
  setting was changed.
* Standalone stationary potentialFoam with -initialiseUBCs produced maxima of
  5.50 and 9.04 m/s at the open boundaries. In an additional rotating control this
  flag caused an MRFZones lookup failure before the solve. The GUI uses
  `potentialFoam -writep` without that flag, which worked with the saved MRF walls.
  The original saved setup had the potential-flow option off.

## Reproduction

Use the retained run 4 case and OpenFOAM 14 in the Linux workspace. NumPy and SciPy
are required. The [probe](../tests/solver/vp1304_piece/probe.py) uses the
[stored grid checksums](../tests/solver/vp1304_piece/extract.py) and fresh
output directories. Each command below runs independently. Run them sequentially.
The optional smooth control was measured on the large cut only.

```bash
source /opt/openfoam14/etc/bashrc
# in the root folder of this repository
vp=<the run 4 case, vp1304_mrf>
work=$(mktemp -d)
probe=tests/solver/vp1304_piece/probe.py
python3 "$probe" "$vp" "$work/serial" --isolate --stage2
python3 "$probe" "$vp" "$work/parallel" --pieces outer --mpi32
python3 "$probe" "$vp" "$work/continuous" --pieces outer --stage2 --smooth
```

Use `--steps 4` without a second stage for a short replay. Success of a command
means that it captured measurements. Even a divergent run can exit normally.
Temporary meshes and fields are removed after the histories are saved.
