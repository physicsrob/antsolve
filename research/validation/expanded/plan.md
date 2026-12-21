# Which physical inputs can we give each program?

This is a retrospective comparison. We know the measured curves, some
published calculations and the [first comparison](../paired/README.md).
We also checked that the software can execute representative geometries.
These rules precede the new sweeps. We will keep the failures.

* Give each program the physical metal dimensions, dielectric dimensions
  and material constants it accepts. **OpenNEC's LD 7 counts as insulation.**
  The choice of equations behind a physical input belongs to the solver.
  Never supply an adjusted radius, hand-computed loading, fitted length or
  fictitious metal cage to earn a solver credit for a missing material.
* Leave unsupported objects out and show the resulting control separately.
  A bare control has zero physical response to changing a jacket or a
  block. Scoring the value at each measured frequency can still teach us
  how much this omission matters. A change inferred by interpolating one
  control on two different grids is a sampling artifact.
* Distinguish the original NEC-2 double precision Fortran executable,
  its built-in EK switch, the OpenNEC executable, published calculations
  by others and the public Modern solver. Run standard and extended NEC-2
  on the same segments. Identify the extension in each comparison.
* Use the measured quantity at the printed coordinates. Keep conductance
  and susceptance separate when the dots have different frequencies.
  Compare resonance shifts as well as absolute values where possible.
  Retain the same feed and image conventions across runs to the extent
  allowed by each formulation. Disclose changes in the problem or feed.
* Keep results per experiment. No pooled leaderboard, no picking a
  solver, mesh or ground model by its agreement with the measurements.

## Samples

1. Ohio State eight-inch dipole, all 40 existing measured ordinates,
   and the first falling zero of susceptance. Use the 2 mm span and
   a perfect conductor. Include the published NEC-4.2 trace as a check.
2. Belgrade monopole, all unambiguous symbols in the existing
   transcription, bare and partially sleeved. Use an ideal image and
   a 10.44 mm source span on the full dipole. Distinguish this model
   from the earlier coaxial aperture study.
3. Ohio State loop with no block and with each of two solid dielectrics.
   Use all eight pre-existing readings and compare the shifts relative
   to the empty loop. Check the separate Ohio State jacketed loop if
   the dimensions and source of the predictions are identifiable.
4. York, all twelve lengths. Compare equivalent dipole resistance and
   residual reactance at each measured resonance. Use an infinite
   plane in the four runs. Keep the separate disk study as a control.
5. Brown and Woodward, 60 MHz. Read the measured upper zero vs diameter
   (Fig. 5) from 0.5° and 1°, then at whole degrees while visible.
   Read resistance and reactance on the thickest cylinder, curve A
   in Figs. 13 and 14, every 20° where legible. Use the text value
   at 100°. Exclude calculated corrections and other feed configurations.
   Keep the 1° feed clearance. Assess segmentation sensitivity.
6. Reuse the measured programs in the first comparison where we have
   an identifiable additional solver or option. Use the same samples,
   geometry and error definitions. For the wire on a metal box look
   for published NEC-5 curves sampled at the same frequencies.
