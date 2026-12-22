# Compare the same measurement twice

Use the published measurements already in this checkout. We know the
Antsolve results, both nominal Yagi gains and short-array front-to-back
ratios, and the earlier wire-on-box comparison. This is a retrospective
comparison. No new acceptance tolerances and no tuning to a target.

* Use native [Fortran NEC2DX](../../../compatibility/fortran/README.md)
  for the new wire calculations. Reuse the existing Antsolve solutions
  with their original geometry, sampling, drive and reference. Preserve
  the requested wire cuts. Additional internal resolution near wire
  ends is part of Antsolve. Match the electromagnetic quantity at the
  same frequency. Where a fixed physical source extends over several
  intervals distribute the voltage and average the resulting currents
  with the same weights.
* Reconstruct every [NBS dipole scan](../nbs/README.md) in the previous
  36 cases. Reoptimize the receive height separately on the same 1 cm
  grid. Score the absolute error in minimum loss by polarization and
  the worst departure, in dB. Fortran can terminate both ports in
  100 Ω and report received current directly. Check the normalization
  against an independently obtained two-port admittance.
* Use all [six NBS Yagis](../yagi/README.md). Compare gain relative to
  the matched folded dipole, the strongest rear lobe in each plane
  on the same 1° grid and the two published front-to-back ratios.
  Use exactly the same manual readings as in the Antsolve study.
* Compare the [Georgia Tech dipole](../dipole/README.md) with pins on
  the nominal mesh. Keep both rising reactance zeros, interpolated on
  the same 50 MHz grid. Score all 66 complex impedances and the error in
  the measured broadside gain in its original linear units. Treat these
  as samples of one trace.
* Keep all three [N6LF ground heights](../radials/README.md) with the
  reported soil and all six [calibration dipoles](../liquid/README.md)
  with their measured medium modeled as a half-space. Compare complex
  impedance, the 6 to 48 inch change and the three changes of liquid.
  Use the same nominal counts and Sommerfeld ground in each case.
* Retain the [wire-on-box comparison](../../../experiments/solvers/default/README.md#wire-on-a-box).
  Compare all 16 approximate complex admittances, grouped by placement,
  with the same 7.5 mm drive. Show the 11 and 21 cell top grids and
  both wire counts. Check the sensitivity to the alternative source.
  The existing Antsolve NEC2 results on those large systems are distinct
  from the native wire runs. Check them against Fortran where possible.

For complex quantities use the arithmetic mean of |prediction −
measurement|. Preserve signs and units on individual changes. Avoid
a combined score across different units, correlated points on a graph
or variants of the same experiment. Give the new material models their
own comparisons where NEC-2 has no native representation. Keep separate
the evidence from measurements, comparisons to other calculations and
tests of conservation laws.
