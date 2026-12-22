# Can Antsolve place a dielectric using its gradient?

Use the [fixed inputs, tolerances and reserved placement](reference/protocol.md).
The dipole is a conducting surface, initially with all edge currents free.
The sheet behind it has an open rim. One homogeneous dielectric has both
electric and magnetic equivalent currents. Compute the interactions among
all three bodies. Keep the reference implementation independent from the
package.

## Before combining the bodies

* Test the metal against the [disk series](../physics/disk/README.md)
  and repeat the [tilted dipole](../physics/offset/protocol.md) on the
  assembled solver. Keep the 1%, 2%, 3% and 3% targets and refinement
  rule. Revisit the [public reflector](../physics/reflector/README.md)
  using the existing wire part of the experiment and the new sheet.
* Test the dielectric against the [sphere](../physics/boundary/README.md).
  Make the interface transparent and keep the measured residual.
* Check the [first variations in air](../../research/physics/first-experiment.md#how-to-disprove-a-candidate)
  with and without a reflector. Preserve the original difference and
  spread criteria. Suppress direct plate–dielectric exchange in a
  separate negative control.
* On the very same tube, project the drive and all interactions, lift
  the solution back to the physical current, and compare with the
  unrestricted calculation. Include a close pair.

## Predict first

Solve the [three-body case](../physics/joint/README.md) at zero
displacement and with a fixed lossless block of relative permittivity 2.
Use the gradient of the change in input reactance to choose the next
position between 0 and 10 mm toward the wire. Seek +4.50 Ω to within
0.001 Ω on the design mesh. Check the final position on a different
mesh and with an independent volume calculation. Neither the known
sweep nor the reference answer may participate in the search.

For the two lossy cases, record both complex field polarizations at
the global phase origin and the change from air with the feed fixed.
Check the slopes of each change for rigid translation along x and
real permittivity. Use the full complex vector, including the change
in the feed current. Compare transmission and reception, close the
power budget, and check heat against inward flux on a separate surface.
Keep the numerical predictions separate until both groups have
committed their results. Report any targets missed on first comparison.

### Additional control before opening the reference

Both calculations on the two lossy cases use the same 52 intervals
along the driven tube. The tilted tube showed a measurable effect when
increasing that count. Repeat the fine surface prediction with 78
intervals, keeping every other mesh choice and the source span fixed.
Include that step in the same half-limit test. Keep the 52-interval
predictions as the primary comparison.

A positive result here concerns separated objects in free space and
the stated voltage source. It does not resolve the [published
one-metre example](../physics/figure6/README.md), self-contact,
ground, bonds or the accuracy of an automatic refinement policy.
