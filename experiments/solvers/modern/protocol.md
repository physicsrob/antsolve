# Decision record for the default wire solver

Baseline `609ee2c`. The [earlier validation](../validation/README.md) found
failures on stepped tubing, close wires, a passive bend, a box attachment and
electrically small loops. Those cases are development controls. We used the
299.792458 MHz dipole and its parallel pair to choose an open-end treatment.
The independent [spectral calculation](../../galerkin/reference.md) models
perfectly conducting open cylinders with axially directed currents uniform
around each cross section. It specifies the electrical length and the drive.

## Predictions to check after choosing the equations

Keep the 0.5 m length, 1 mm radius and uniform 1 V excitation across the
central 0.5/21 m. The other conductor, when present, is parallel, centered
and passive. Use these additional cases before making a recommendation.

* Single cylinders at 250, 320, 450 and 560 MHz.
* Pairs at 270 and 315 MHz with axes 8 and 16 mm apart, all four combinations.

Compare 24/3, 48/6 and 96/12 passive cuts per arm / cuts across the drive.
Compare the reported impedance, the complex field at the two directions of
the spectral study and total radiated power. Check reference resolution
independently at 512 and 1024 modes per cylinder. Keep the geometry and
source identical across cuts. Include the historical center-current port
and give it the same drive distribution. Count failures as well as wins.

The target at 48/6 is 1% relative complex impedance error, 1% relative
error in the two-component complex field vector and 2% relative error in
sphere power. Require the change on doubling resolution to stay below
half these budgets. Report reference movement separately. For a material
historical error above those budgets look for at least a factor of two
improvement with refinement movement below a quarter of the improvement.
Report the headline comparison with the existing controls too.

## Other evidence required

* Compare stepped and uniform radii at several locations and source widths.
  Check mutual admittance with the drives exchanged, angular convergence
  below 0.01% and radiated power within 0.1% of input on lossless examples.
  A symmetric matrix alone cannot validate the impedance.
* Check exterior power at **both** ends of the physically represented feed
  line. Include the asymmetric example and more than one frequency. Identify
  where refinement is necessary and give the caller an actionable check.
* Check complete loops under translation, wire/patch contacts under
  refinement and the six public gain measurements. Make any remaining
  unsupported accuracy regimes recognizable in a real calculation.
* Preserve common API coverage, restart identity, gradients against
  independent numerical evaluations, the historical release checks and
  the original comparison thresholds. Recheck the array example on fresh
  frequencies and cuts. Measure elapsed time and memory separately from
  the large concurrent runs.

## Passive scattering

Check the other direction of energy transfer independently of the
transmitting programs. Use free space at 287 MHz. Illuminate each of
these geometries with one linear wave and two elliptical waves of
opposite handedness. Use distinct incidence and polarization angles
away from the coordinate axes.

* A tilted wire displaced from the origin.
* Two skew wires with a lumped 47 Ω load on one.
* A rectangular loop made of finite-conductivity wire.
* A noncoplanar three-way junction with one distributed resistance.

Use the original cuts and bisect each requested interval. Without a
voltage source, use the [optical theorem](https://www.institut-langevin.espci.fr/IMG/pdf/waves_in_complex_media_carminati_2024.pdf)
to obtain extinction from the forward **complex** scattered field.
Compare with integrated scattered power plus losses on each of the
24 cases. Require positive extinction, positive loss in the three
dissipative systems, a relative power discrepancy below 0.1% and a
change of less than 0.0001% of extinguished power when doubling both
angular orders. Compare with NEC-2 on the original cuts. The test
concerns conservation, independently of the accuracy of a particular
scattering pattern.
