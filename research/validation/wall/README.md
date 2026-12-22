# Dipoles above a tank wall and a liquid

[Experiment 13](../liquid/README.md) used each dipole twice, over liquids
with different measured permittivity and conductivity. The original
comparison used an infinite volume of liquid under the wire. Here we
also solve for the reflection from a 2 mm wall touching the liquid.

## Protocol

Use all six [2013 calibration entries](../liquid/measurements.csv).
Keep the nominal lengths, horizontal 3.6 mm diameter tubes, perfect
metal, open ends and the uniform 2 mm drive. Hold the distance from the
tube axis to the **liquid** at 15, 15 and 10 mm for 835, 900 and 2450 MHz
respectively. The outside of the wall is 2 mm nearer the antenna.
The lossless wall has assumed relative permittivity 3.7, as in the
[separate cylindrical calculation](../liquid/tank.py). Both media are
infinite in the two horizontal directions. The feed hardware, end tuning,
tank edges and exact as-built lengths remain unknown.

* Use Modern's round tube above one half-space as a control. Insert the
  wall without moving the liquid or changing the drive. Score both
  absolute complex impedance and the body-minus-head change in impedance.
* Compare uniform circumferential current (order 0) against the independent
  global expansion on the same tube, with the wall absent and present.
  Then allow current to vary around each cross section. All reported
  predictions use order 2 on the fine mesh. A preliminary bare-liquid
  run with 12 panels per arm at 835 and 2450 MHz informed this choice.
* Use 12 and 24 panels per arm, graded toward the tips, and two and four
  panels across the drive. Raise the self interaction order from 10 to
  12 and angular spectrum order from 9 to 12. Also compare order 1 and 2
  on the fine wall mesh. Report discrepancies over all six cases.
* Check real power leaving through the air and through the liquid surface
  against work by the source. Include the evanescent contribution separately.
  Flag a relative imbalance above 0.00001, a negative component, or a change
  of more than 0.2 Ω on the last refinement for further investigation.

We already knew the measured impedances and the earlier global-mode
predictions. No dimensions, material values or reference planes are
adjusted to improve agreement.
