# Check airfoil drag against momentum flux

Use this check for a **steady incompressible, stationary, source-free NACA section**. It evaluates a reconstructed saved field at one iteration. Supply every wall patch on the airfoil, the projected reference area (chord times modelled span), the free-stream speed, and the direction of flow in the global x–y plane. In the rotated-airfoil slab the flow angle is zero even at nonzero aerodynamic incidence. In the stationary disk it equals the inlet angle.

Source the Foundation 13 or 14 environment used by your case. For the 0.4 m span, 1 m chord slab at Reynolds number six million, run

```bash
python3 -B tools/validation/naca0012_balance.py "$CASE" \
    --time 938 --body upper lower --rho 1.225 --speed 88.65306122449 \
    --area 0.4 --angle 0 --work-root "$TEST_BOX" > "$TEST_BOX/drag-balance.json"
```

The analysis copies the saved time, constant and system dictionaries into a temporary folder, runs the native solver post-processor there, and removes the temporary folder. Reconstruct decomposed fields first. Keep the solver's saved face flux `phi`. Substituting an interpolated flux can change the result.

## Interpreting the coefficients

- `wallPressure` and `wallViscous` are the pressure and effective shear tractions exerted by the fluid on the selected body. They sum to `wall`.
- `outerInferred` is the reaction inferred from all remaining populated non-empty boundary patches. It is the negative of their pressure traction, effective viscous traction, and advective momentum flux. The advective term uses the saved oriented face flux and the native boundary velocity on each face.
- `outerMinusWall` compares the two estimates, using the same drag and lift axes. A difference of 0.0001 in `Cd` is one drag count. Also inspect the summed volume flux and the force history over a settled interval.
- `gradientVolumeMinusSurface` compares the native volume integral of the configured pressure gradient (times density) with the pressure surface traction over all boundaries. For a Gauss gradient using a shared face pressure, the internal face contributions cancel. Cell-based gradients and limiters can yield a measurable difference. `residualAfterGradient` gives what remains of the momentum discrepancy after subtracting the measured gradient defect.

The audit omits time-dependent momentum storage, rotating-frame forces, fluid body-force sources and porous resistance. Use a model-specific balance when those terms are present. Empty planes must be perpendicular to the unused span axis. A mesh can close this global balance while giving an inaccurate pressure distribution. Compare the separate force estimates against experiment and check the pressure profile, wall resolution and force history.

Run the sign, direction and normalization tests with `python3 -B tests/validation/airfoil_balance.py`.
