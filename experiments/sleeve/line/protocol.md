# A line check independent of antenna resonance

Freeze this comparison before running the finite U or the transverse
prediction. Work in free space at 7.1 MHz. Both PEC wires have radius
1 mm with centres 50 mm apart. Compare bare metal and the same mesh
covered to radius 1.5 mm by material with relative permittivity
$2.3-j0.01$. Use positive time phasors. The thin annulus estimate
$(1-1/2.3)\log(1.5)/\log(50)$ suggests roughly a 6% change in inverse
capacitance, hence a 3% drop in both speed and differential impedance.

Use the [routed feeder](../../../examples/feeder_clearance.py) launch,
a 1 V peak drive on the 40 mm straight joining two 5 mm quarter bends.
Run the legs up to open rims at 20, 26 and 35 m above the drive.
Omit the top bends and antenna arms. The launch and straight pair are
mirror symmetric. Compare axial ring currents on the two legs with
one path traversing the wire from one tip to the other.

Fit a forward and a reflected wave to the differential current in the
straight interior. Allow both amplitudes and complex propagation constant
to vary. Start near free-space phase velocity. Use two lengths with a
common propagation constant and one reciprocal launch. Eliminate the
launch through the bilinear voltage-current determinant at the feed,
which equals $2 Z_c(A_1 B_2-A_2 B_1)$ for forward and reflected **current**
coefficients $A,B$ referred to the same height. This avoids imposing a
perfect open condition at either rim or using a line parameter to infer
the other. The transverse prediction is reserved for comparison.

Use the 20/26 m pair, 2 m inset from each end, at angular order 1,
integration order 8 and at most 1 m axial spacing. Check each alternate
pair with the 35 m length and repeat the fit at 4 m inset. Separately
halve axial steps, raise angular order to 2, and raise integration order
to 10 for the primary pair. Keep the geometry and source fixed. Use the
same cases and controls for both materials.

* Require each speed $2\pi f/\operatorname{Im}\gamma$ and complex $Z_c$
  within 0.2% of [DefaultSolver.line_parameters](../../../docs/line-parameters.md).
  In the primary comparison require errors in the coated minus bare
  changes below 5% of those changes.
* Require all control movements below 0.1% of the primary speed and
  impedance respectively. Report the largest movement as an empirical
  sensitivity. It does not bound modelling error.
* Require relative RMS current fit residual below 0.05% and relative
  RMS common current below $10^{-6}$. Keep the first results, including
  misses. Report attenuation separately as an exploratory diagnostic,
  since very small real terms are sensitive to radiation from the ends.

This checks the straight section at one cross section and frequency.
It cannot establish accuracy at the bends or tips or validate the whole
doublet against measurement.
