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
