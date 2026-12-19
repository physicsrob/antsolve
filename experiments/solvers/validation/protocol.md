# What would justify calling Galerkin stable?

This is a development check on the installed wire equations. It uses the existing
[antenna controls](../../galerkin/protocol.md), with no private designs. It
doesn't earn a new historical acceptance score. It addresses two questions.

1. What does a change in the cuts tell us about the **error** on a simple dipole
   or two aligned wires?
2. Does the large apparent power source at the end of the feed line come from
   integrating the exterior fields, or is it already present in the computed
   currents and the wire equation?

## What we already know

The earlier [field study](../../galerkin/README.md) found that integrated testing
reduced sensitivity on coarse dipoles while the comparison with an idealized
open tube could reverse on fine meshes. The [exterior integral](../../galerkin/flux.md)
found about 61 µW leaving a passive box on a doublet accepting 179 µW at 7.1 MHz.
The current solver reproduced that value. An exploratory line integral on the
50 mm doublet came within 0.016 µW at 0.5 m and sometimes changed sign with
mesh density. Those uniform-cut observations motivated the comparisons below.

## Keep the physical drive fixed

Run both public solvers with double precision on the same wire segments.
Distribute a total of one volt over the original physical drive. Use the mean
current across that interval for comparisons with distributed work on the open
cylinder. Also keep the reported port current so the historical convention is
visible. Reuse the independent [single-cylinder](../../galerkin/reference.md)
and [two-cylinder](../../galerkin/pair_reference.md) references. They idealize
straight, open, azimuthally uniform conducting sheets in free space.

* Use the seven dipole frequencies in the original protocol, with 24 and 37
  passive pieces per arm and three across the drive. Move a cut near the drive
  and near the tip independently at count 24. Include 64/6 and 128/12.
* For the 10 mm pair keep the two identical aligned meshes, driving only the
  lower wire. Use uniform cuts from 10/1 through 128/12. Retain signed
  resistance, reactance and complex field errors as well as total power.
* Compare changes in complex impedance on the last two meshes with the error
  against the corresponding cylinder reference. A 1% relative change is a
  useful illustration from the [mesh guide](../../../docs/meshing.md). It is
  neither a bound on error nor a universal release threshold.

## Separate the current from the field measurement

Hold the 14 m line, 10 m arms, 1 mm radii and the actual bridge width fixed.
Repeat at 50 and 100 mm spacing as separate antennas. Use 25, 49, 97 and 193
segments. At equal count compare uniform spacing against quadratic spacing
toward the upper bends on all four wires. As a control, reverse the grading
toward the arm tips and the lower ends of the line. Keep the bridge intact.

* Measure the signed work of the reduced axial field on each part of the
  enclosed wire. Subtract source work at the lower end. Compare the worst
  absolute residual among half-sides 0.08, 0.15, 0.30, 0.50, 0.70, 1.00 and
  1.50 m and retain the signs, arms, feeder, source and each position.
  Repeat the integral at higher quadrature order. Check total work separately.
* Cross-check against direct exterior Poynting integrals with the nominal
  metal excluded. Check the original 25-segment result at 0.30, 0.50 and 0.70 m.
  At 97 segments measure the uniform and upper-graded solutions at both
  spacings. Use 0.17 and 0.47 m as displaced boundaries, at **both** ends.
  Check a change of integration order.
* A local explanation has to account for the sign and magnitude of the large
  residual. If the line and exterior numbers differ near zero, report the
  absolute difference. The two observables use different fields. Improvement
  on one surface or at the expense of the opposite end is insufficient
  evidence to choose a mesh for production.

No physical correction, new stopping criterion or automatic refinement enters
either solver. Evidence on these familiar geometries informs the next test.
It cannot settle the accuracy of a physical connection, balun or drive fixture.

## Follow-up on the two ends of the line

The first three layouts in snapshot `ef5faeb` gave a consistent reduction
in the largest sampled upper residual with upper grading. In four of the
eight comparisons the maximum near the source grew. Add one layout, keeping
the upper-graded arms. On each feeder use the fraction `2 t²` for `t ≤ 1/2`
and `1 − 2 (1 − t)²` otherwise, where `t` is the uniform fraction of the
length. Use the same budgets and all the same observations. This is an
exploratory comparison on disclosed cases. Compare the larger residual from
either end, and keep the end-by-end results.

## Comparison with the existing manual probes

Use the [existing controls](../../../compatibility/validation/README.md) and
their original scorer. Run the identical 235 decks and the 33 translated
loops. Keep the original printed Fortran table separate. The tests concern
the feed, an open parallel line, small loops and a stepped element. They
supply physical limits and counterexamples. They do not supply a count of
models with accurate impedances.

## An independent observable on a mixed structure

Use all [16 previously digitized values](../../../compatibility/validation/evidence/box.csv)
from figures 3.1.3–4 of the supplied 2019 NEC-5 Validation Manual. These
approximate conductances and susceptances are known before running either
solver. Compare both components in mS and look for the observed downward zero
crossing of susceptance near 1140 MHz at the center and between 1180 and
1200 MHz at the corner. Report all mesh combinations without selecting a
best fit. Use linear interpolation for a bracketed crossing. The sample
spacing and secondary transcription preclude a precision resonance claim.

* As in the [junction plan](../../../compatibility/validation/log.md#wire-and-surface-junctions),
  use a 100 mm PEC cube, 60 mm vertical wire of radius 0.8 mm, infinite
  perfect ground. Leave the bottom open to the image. The experiment used
  a 780 mm square ground plane. The drive fixture and first transcription
  uncertainty are unknown.
* Use the top center or offset the wire by 51.5 mm along the diagonal.
  Keep all four sides at 11 by 11 and try 11 and 21 cells per top edge.
  Preserve an exactly centered, square contact patch on each grid. At
  the corner split the rest of the top into rectangular grids, with one
  and two cells respectively between the contact patch and each near edge.
* Use eight and sixteen wire segments. Supply one volt on the lowest
  7.5 mm. At sixteen segments apply half to each of the first two. Take
  the voltage-weighted current for the combined admittance. Also report
  one volt on only the lowest 3.75 mm as a **changed drive**.
* Compare the two methods through their deck interface, with their normal
  source and port conventions. No parameter fitting or adjustment of the
  measurement anchors. The methods share the magnetic tests on the box.

## Check for cancellation between arms and line

The first boxes used the same half-width across the arms and along the line.
That can hide equal, opposite contributions. On the same seven lengths,
take the largest absolute value of the sum over **all 49** combinations of
arm and feeder cuts at the upper end. Keep the two arms symmetric. Compute
the extreme separately for each layout. Compare the uniform and both-end
layouts at 97 segments and both spacings against the independent exterior
flux. Set the transverse half-width to the geometric mean of the two cut
distances. These locations are selected by the line calculation. They test
the cancellation hypothesis on familiar solutions. They cannot certify an
unsampled maximum.

## Separate integration from reciprocity on the stepped dipoles

The high-step PEC example with `EK` radiated 2.14 times its accepted power.
On the original meshes, doubling the integration order left this and the
low-step result unchanged. Evaluating the work of the transpose-symmetric
part of each matrix on the **original currents** nearly reproduced the
radiation. Check this exploratory diagnosis as follows.

* Use the two original PEC tapers at 14.175 MHz. Compare the ordinary and
  extended kernels and repeat `EK` with every radius set to the tip radius.
  Include both the original 1× and 3× decks. At 3× the feed is narrower.
  Also excite the full original interval at 3×.
* Compare the analytic `EK` integral against a separate projection of the
  historical point field on the two original coarse meshes. Keep every
  source and endpoint flag, raise the field accuracy and integrate receivers
  up to their ends. Check the projected matrix and port response.
* On the original solved currents split real input work into contributions
  from `(Z + Zᵀ)/2` and `(Z − Zᵀ)/2`. Use an independent spherical integral
  for radiation. Measure reciprocity by swapping voltage and current ports.
  Put the second port on the first original interval of the thinner section
  immediately to the right of the central tube. Preserve that width at 3×.
  Use the same mean current and voltage weights at each port.

This diagnosis changes no solved matrix. Passing an energy check alone
would give no evidence of correct input reactance on a stepped element.

## Global power at a wire attachment

The cube impedances were much more sensitive to the top mesh than to the
wire mesh. The measurement geometry differs from the simulation. Check an
identity for the simulated object alone. A PEC cube with a PEC wire on an
infinite PEC plane has no material absorption. Integrate both complex
polarizations over the upper hemisphere. Compare the radiation with the
measured voltage work at the 7.5 mm feed. Repeat with half the angular step.

* Use 1140 MHz at the center and 1180 and 1200 MHz at the corner. Keep both
  top and wire resolutions and both solvers. Include a 60 mm grounded wire
  of the same radius without a box at each frequency.
* Keep bare and attached monopoles as separate runs. A bare monopole tests
  the hemisphere, plane and drive conventions. It supplies no reference
  impedance for the attached wire.

## Check the mesh observation on an asymmetric doublet

The equal-count experiment used two balanced doublets at one frequency.
To check whether the result depended on their symmetry, freeze the following
test before calculating any currents for it. It uses only the exterior field
integral. Keep all outcomes including any deterioration at the drive.

* Move the feed off center along a 20 m span of wire. Make the left arm
  11.5 m and the right arm 8.5 m. Use 75 mm feeder spacing and the same
  bridge for the full 1 V drive. Retain the 14 m vertical run and 1 mm radii
  in free space. Use 7.2 and 14.15 MHz, 97 and 193 segments. Compare the
  original uniform layout with the previously defined both-end grading.
* At **each end**, use cubes of half-side 0.17 and 0.47 m and a rectangular
  box of half-lengths 0.15, √(0.15 × 0.08) and 0.08 m. Use the original
  surface and field orders 16/12 and 24/18. Report signed outward power
  minus enclosed source work in µW, and normalize by that solution's
  accepted power. Compare the largest absolute fraction in each group.
* Predict that the worst of all six fractions with both-end grading will
  be less than half that with uniform cuts, for each count and frequency.
  Compare ends separately and report any tradeoff. Check whether the
  change under surface and field integration refinement is less than one
  quarter of the measured improvement. Check the additional change between
  97 and 193 graded segments against that fraction of the 97-segment
  improvement. Use the [proposed screens](../../../compatibility/validation/log.md#how-to-evaluate-a-change-later)
  for this narrow question only. Report the impedance changes separately.
  Local conservation at these six surfaces cannot certify impedance
  accuracy, or select a mesh for another geometry.

## Reduce the taper to a single step

The [earlier plan](../../../compatibility/validation/log.md#radius-steps-and-close-conductors)
asks for one diameter change away from the drive and then near it. Test
whether `EK` reciprocity fails without a very short thick section. Use a
0.5 m straight PEC dipole in free space at 300 MHz with 21 equal intervals.
Drive interval 11. Read the transfer to interval 16 and swap ports. Place
a single step after interval 19, 14 or 11. Give the left side radius 1,
1.25 or 2 mm and keep the right side at 1 mm. Even at 2 mm every original
interval is over 11 radii long.

Compare `EK` and the ordinary kernel. Split every interval into thirds while
preserving both physical port widths. Measure the same work decomposition,
sphere radiation and transfer discrepancy as for the W4RNL tapers. Check
whether the discrepancy survives with an unequal radius away from the
source. Retain the 1 mm uniform controls at every split position. No
independent step impedance is assumed.

### Which terms contribute to the transfer error?

The single step shows a transfer discrepancy even away from the drive. Decompose
it on the **unchanged pair of `EK` current solutions**, with the two 1 V
excitations. For each contribution M to the tested matrix, record the signed
complex value x₁ᵀ M x₂ − x₂ᵀ M x₁ and the signed fraction of real input work
from its transpose-skew part. Verify the sum against Y₂₁ − Y₁₂.

Separate the ordinary reduced-kernel term evaluated with different receiver
radii on the two sides of the junction from the other `EK` terms. At the
junction isolate the signed end current times the difference between the two
charge potentials. Check the remaining reduced term against the ordinary
reciprocal projection after averaging. Report all three step positions, both
resolutions and the uniform control. A term that happens to cancel at one
drive need not be negligible under another excitation.
