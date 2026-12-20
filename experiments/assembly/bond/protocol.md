# Will a shared edge carry current across a right-angle bond?

Rebuild [the passive rod with a separate receiving dipole](../../physics/bond/README.md#exchange-with-a-separate-dipole)
at 1,140 MHz. Keep both 7.5 mm drive spans on the rod away from the roof
and use the centered 7.5 mm span on the receiving dipole. Match the
`bonded12` row in [the earlier study](../../physics/bond/exchange.csv).
Use the same triangles with the entire PEC image antenna present in the
free-space matrix. Solve for the currents on **all** edges. The earlier
study eliminates image and symmetry variables and tests each ordered
pair of triangles separately.

## Tests fixed before the new solve

* Require the raised-port admittance, the complex current through the
  rim and the raised-to-receiver transfer impedance all within 1% of the
  earlier results. Use the original two-port termination for the transfer.
  Require reverse transfer to agree within 0.01%. Reciprocal blocks in
  the installed solver enforce symmetry, so also compare the absolute
  result with both independent ordered-pair values.
* Integrate radiation over the upper hemisphere. Require positive
  conductance and a power discrepancy below 0.1% for **all complex
  mixtures** of the three drive voltages. Resolve the weakest mode
  directly and deliberately drop interference in a control. Repeat
  the radiation integral at higher angular and triangle order on the
  starting mesh.
* At the joint, compare current entering each roof edge with axial
  current in its matching tube facet. At a horizontal cut 2.652 mm
  above the roof (the first original axial cut), account for the
  entire integrated surface divergence between the rim and that cut.
  Require agreement to within one part in a million of the largest
  terminal current under the first raised drive.
* On that same plane compare magnetic circulation around a polygon
  of circumradius 2.4 mm with the cut current plus electric displacement
  through the polygon. Require agreement within 0.1% of the largest
  terminal current under that drive. Increase both line and area
  quadrature on the starting mesh. Keep the points off the metal.
* Lift the tube by 10 mm and leave the hole open. Require zero current
  through both free rims and through the cut, with displacement still
  included. Check that the transfer changes by more than 1% and more
  than either mesh change. The earlier lifted calculation filled the hole.
* Independently double the roof ring count and the number of axial
  intervals in the bottom 7.5 mm of the attached rod. Hold its physical
  boundary and the drive spans fixed. Flag shifts over 0.5% in the
  three complex comparisons or over 1% in magnetic circulation. The
  fixed octagonal contour and mesh away from the joint remain potential
  sources of bias.

All comparisons use peak phasors. A power or circulation identity checks
consistency of the calculation. Mesh and reference comparisons separately
test its numerical accuracy. This study leaves the feed fixture, any
contact impedance and the absolute measured susceptance outside its scope.

## Follow-up after the first four runs

The first roof refinement missed the original budget. Going from 3 to
6 rings moved raised-port admittance by 2.04%, rim current by 2.08% and
circulation by 2.08%. Keep that failure in the evidence. Hold every
other input fixed and double the rings from 6 to 12, then to 24 if
necessary. Apply the same 0.5% and 1% limits to each change. Test the
axial refinement separately on the finer roof if resources allow. These
checks only address resolution around the joint.

## Follow-up on displacement current

The original 3-ring roof gave a 53% change in displacement through
the fixed cut on doubling the rod's first two intervals. Compare
the complex difference in microamperes and as fractions of both
displacement and the largest terminal current under the first drive.
Retain the previous limits. To claim resolution of displacement itself
ask for less than 1% of its magnitude on the last axial and roof
refinements separately, and agreement of two estimates to 0.5% of that
magnitude. A small error relative to terminal current alone cannot pass
this extra check.

Start with the original 24-ring case. Refine only the lower 7.5 mm
of the rod, keeping the same grading, observation plane and aperture.
Test a 12-ring roof at matched axial resolution. Compare electric
flux through the cut with a higher-order magnetic circulation minus
the independently integrated metal current. If feasible, shift the
axial grid around the observation plane without moving the plane.
This tests dependence on aligning a charge discontinuity with the cut.

Use the earlier mirror-sector integral equation to reduce cost. Keep
the receiving dipole and all three passive-joint drives. Check the
sector calculation against the original full 24-ring calculation
before relying on smaller refinements. No change to the full solver,
its saved observations or the recorded coarse failures.

### Local axial controls after 32 intervals

On the 24-ring roof the change from 16 to 32 axial intervals was
0.253 µA or 5.95% of displacement. Most of the change came from the
metal current at the observation plane. Keep the 32-interval profile
and bisect just the four intervals around the cut once and twice.
This region extends from 7/16 to 9/16 of the grading coordinate.
Compare successive bisections. With the same local resolution compare
12 and 24 roof rings and shift the interior rows in the local region
by half a local step. Check the remaining axial intervals separately
by doubling them outside the local region if resources permit.
Retain the same 1% test on each change and the same 0.5% test on
the two displacement estimates. This targets the observed sensitivity
without asserting convergence of other field components.
