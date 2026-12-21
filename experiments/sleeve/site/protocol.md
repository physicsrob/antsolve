# A coated doublet beside a wall over soil

Keep [the uncoated installation](../../../examples/feeder_wall.py) fixed.
Add 0.5 mm of uniform dielectric outside the 1 mm radius tube from tip
to tip, including all four turns and the 40 mm drive. Use
$ε_r=2.3-0.01j$ with $e^{jωt}$. In both wall positions the ground is
$ε_r=13$, $σ=5$ mS/m. At the nominal wall position the air clearance
decreases from 200 mm to 199.5 mm. Use 1 V peak at 7.1 MHz.

Record the differences at each mesh before comparing solutions across
meshes. Both the line and the site have other controls in this study.

* Keep the coating and soil when removing the wall. Measure complex
  $ΔZ=Z_{\rm wall}-Z_0$, its complex derivative per metre of wall
  motion along +y, wall heat at the same voltage and the two complex
  line currents at 8 m. Count both leg currents upwards. Their half
  sum is the common mode and half difference is the differential
  current, taking the leg nearer the wall first.
* The comparison with the [volume method](../volume/README.md) uses
  perfect metal. Require <1% disagreement in the complex shift and
  wall heat, <3% in its slope, <2% in the common current and <0.1%
  in differential current. Use the same floors as the wall volume
  protocol and 0.1 µA for currents. The two models share the jacket.
* Compare the 98-panel and 196-panel tube meshes. Compare the centered
  8 × 1 × 16 and 10 × 1 × 20 wall meshes. Check angular order and
  ground integration separately. Target <0.5% movement of $ΔZ$,
  wall and jacket heat and <1.5% of the slope. Require <1% change
  of the common current, <0.1% change in total impedance and differential
  current. Check the magnitude of the spurious wall effect with the wall
  filled with air against 1% of the actual effect.
* Require positive power in each dissipative channel and outgoing
  component, total error below 0.1% of accepted work and no-wall common
  current below 0.1 nA. Confirm that replacing the jacket by air gives
  the uncoated solution. Check each changed quantity directly, even
  when the total impedance or power appears stable.
* Compare insulated and bare wall shifts using the same metal model and
  face coordinates. Finally include copper at 58 MS/m. Keep copper results
  separate from the independent wall comparison.

For the [bench contrasts](../bench/README.md) take all four differences
on matched meshes, including the difference of the two wall shifts.
Check the latter to 1% between wall methods (PEC) and between guide
and fine meshes for each conductor material. Compare complex differences
directly, before taking magnitudes.

For a local design check, differentiate loaded copper reactance with
respect to insulation thickness and wall position in millimetres. Check
the wall slope against the forward calculation in metres. Test the two
linear predictions in separate solves, adding 0.05 mm of insulation or
moving the wall 10 mm away. Use 5% and 10% of the respective *predicted*
changes as practical linearization screens. Compare both slopes and both
finite changes to 1% across the two discretizations. These are checks of
the example's operating point, not general limits on finite steps.

These numerical criteria apply at this test site. A thin dielectric
correction does not represent all radiation or field feedback by the
jacket. The air and mesh controls cannot detect that model error.
