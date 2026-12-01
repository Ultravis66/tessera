# Wing in a sphere

This regression exercises a NACA 0012 wing with a 1 m chord, a 1.2 m span and
square tips inside a sphere. It covers cut cells and snapped meshes, each with
and without constraint-planner layers, plus a cut mesh with a 34 mm offset stack.
The fixture generates the same tessellated wing, sphere and feature edges for
every case.

From the repository root, with NumPy and VTK available to Python, stage and run
the five variants against an existing build.

~~~sh
root="$PWD/work/wing_fidelity"
python3 -B tests/wing_sphere/fixture.py "$root"
for case in "$root"/*; do
    tests/tools/run_mesher.sh "$case" "$PWD/build-of14" 16 10 5
done
python3 -B tests/wing_sphere/check.py "$root"
~~~

Repeat with a fresh case root and the OpenFOAM 13 build to check both versions.
The checker reads the written mesh, the triangulated wing in the case's input
surface and the runner's checkMesh and layer reports. It emits one JSON record per
variant and exits with status 1 if any check fails. To check one existing case
under a named variant, use `check.py --variant A0_cut_nolayers /path/to/case`.

The checks cover the observed failure modes:

- The wing wall forms one connected component, agrees with the input wetted
  area within 2%, and has no faces or vertices more than 20 mm from the wing.
- Cut walls have limited pit depth and affected area. A face counts towards
  that area when its centre stands more than 60% of its characteristic size
  from the wing and the distance exceeds 0.5 mm. The size is the square root
  of the face area.
- Snapped walls have limited vertex distances from the wing, with a tighter
  check at the tip rim forward of the knife trailing edge.
- Layered walls meet per-patch limits on area coverage and layer count. The
  thick offset variant also keeps the wall within 10 mm of the wing and
  checks median stack heights on the wing sides and tips.


Run the query-level check against either existing build with
`tests/regression/check_octree_proximity.sh build-of14` or
`tests/regression/check_octree_proximity.sh build`. This compiled probe uses two
triangles in a small octree. It checks that bounded queries find a supporting
patch outside the first widening box and report a miss at a shorter radius.
