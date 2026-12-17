# Follow-up experiment on source representation

This exploratory control was specified **after** the [primary trial](protocol.md). When the driven segment stayed intact, dividing the surrounding wire into progressively shorter pieces left large deficits even on the straight dipole. Does that reflect a change in the relative length of the source segment? Can it be explained just by sampling its current at one point?

Use the original meshes and factors 2, 3 and 4 on the five fixtures. Compare the following numerical representations. All use ordinary NEC-2 voltages with the same polarity. Retain the original physics and 1 V normalization.

* **Single span.** Repeat the fixed source sequence from the primary trial.
* **Distributed.** Split the original driven region as well. Apply 1/k volts on each of its k children. This preserves the total integrated impressed voltage and the field per unit length used in the right-hand side. There are k tests over that region. This is a different discrete source representation. Keep the parallel neighbor aligned, including across the center.
* **Narrow.** At factor 3 only, use the distributed mesh but place the entire voltage on the middle child. This changes the drive width. The same centers and matrix separate the effect of changing the excitation from a change of geometry.

Report the sum of terminal powers, the far-field integral and real flux from the same source box as before. For the real in-phase voltages the effective current referred to 1 V is the voltage-weighted mean of the source currents. Separately integrate the continuous axial current over each excited segment with constant impressed field there. The mean current of a segment of electrical length L in wavelengths is a + c sin(πL)/(πL). Compare this hypothetical work integral with the center-sampled port convention. Do not substitute it for the historical power. No claim about a physical gap, tuner, optimal subdivision or absolute impedance accuracy follows from these comparisons.
