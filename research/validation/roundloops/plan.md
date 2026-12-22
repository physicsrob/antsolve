# Two separate square loops

This comparison uses the measurements already transcribed for pages 6 and
16 of the December 2026 antenna report. We know the observations and older
calculations. Freeze the following choices before solving for the closed
round wire.

* [Stearns, Table E and Figs. 6–7](../../../experiments/lab/independent/README.md)
  gives the 8 inch perimeter, copper radius 0.0125 inch, outer radius
  0.073 inch and dielectric constant 2.3. Use a lossless coating around
  the entire loop, including the assumed 2 mm driven interval at mid-side.
  Keep the five OSU symbols at their own positions, one G and four B.
  Use the near-zero B dot for the report's observed resonance. The reading
  allowances follow the [digitization](../../../experiments/lab/independent/landmarks.csv).
  Find the modeled falling B zero separately. Remove the coating alone
  to estimate the predicted shift against the same uncoated loop.
* [Tulyathan, Section III](../loop/README.md) gives a 12.09 inch perimeter
  with wire radius 0.016 inch. Use the complete loop from reflection in
  an infinite perfect plane. The published Y is already for this loop.
  Place the block at the origin with full sizes (x, y, z) of (2.36, 1.02,
  2.60) inches. Solve empty, PTFE and Eccoflo-HiK with real relative
  permittivities 2.1 and 10 for the two loads. Drive up the right leg over
  1/8 inch, the diameter of the coax pin. Evaluate all eight digitized G and
  B markers and the two shifts. Keep the four extra HiK flank markers
  separate. Read the [existing scan coordinates](../loop/markers.csv)
  with the original [bilinear mapping and zero rules](../loop/read.py).
* Use perfect metal as in the original comparisons. A separate conductivity
  control may use 58 MS/m as a uniform copper approximation. The primary
  model has no exposed ends, metal strip, tuned length, diameter or material,
  feed aperture, cable, solder joint, sheet edges or fitted frequency offset.
  Quote departures from measurement and changes with refinement separately.
* Both models are in the xz plane with a one-volt distributed source over
  continuous metal. Use smooth quarter turns of radius twice the outside
  radius of the wire, including insulation where present. Preserve the
  centerline perimeter. Change the radius to 1.5 and 3 times that outer
  radius and, separately, halve and double the source span. These are
  sensitivity checks because corner shapes and source fields are unknown.
* Start with 12 equal panels per undriven straight, 6 on each side of a
  two-panel drive, 3 per turn, angular orders 0 and 1, quadrature orders
  10 and 8 for self and mutual terms, and a 6 × 3 × 6 solid. Check axial,
  angular and integration refinement individually near resonance, and
  compare the solid to an 8 × 4 × 8 mesh. Keep one common geometry across
  the measured markers. Report limited convergence if a refinement
  matters at the scale of the measurement discrepancies.
* Use x = L/λ and f = x c/L. Use the historical Antsolve speed 299.8 Mm/s for
  solver inputs and 299.792458 Mm/s for physical frequencies. Locate each
  modeled descending zero with a bracket and direct solutions at interpolated
  points. Interpolate reactance for smoothness near resonance. Use
  100 (x_loaded / x_bare − 1) as the signed shift. A positive decrease
  on the report's second loop is the negative of that change.
* Check passive input, linear residuals, radiated power integrated over
  the sphere on two grids and heat against accepted work. A power check
  can expose an inconsistency but cannot establish the accuracy of an
  idealized feed or the coating approximation. Record failed brackets and
  any points excluded by the model's electrical size limit.

Secondary cases are conditional. The water in Tulyathan's Fig. 3-6 has
dimensions (1.54, 0.75, 1.97) inches. Its εᵣ = 78.05 − j3.74 applies at
resonance. Restrict any test to that neighborhood and disclose the
unmodeled vessel. In Fig. 3-5 the two materials touch with HiK on the feed
side. Separate solids with an air slit would be a modified experiment.

## Additional check after the nominal solves

The nominal jacket zero came within 0.00064 in x of the lower end of
the graph's horizontal reading allowance. To see how much that result
depends on the unreported geometry, repeat the direct crossing search
on **all four** bend and drive variants defined above. Keep the same
bracket, zero tolerances and nominal model for scoring. Compare the new
zeros to the nominal jacket zero. Each changes the metal path or source,
so the nominal bare-wire shift applies only to the nominal model.
