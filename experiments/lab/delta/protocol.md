# Which physical change would move the coated dipole?

The gap between roughly 623 and 643 MHz and the
[previously read plot](../../physics/jacket/jiao.csv) are already known.
This is a forward sensitivity study. Fix the cases, uncertainty handling
and tests below before making new calculations. No parameter search.
Use the independent [figure readings](../fixture/) when available,
keeping the older extraction separate.

[Jiao, Jin and Shang, figure 7 and p. 7](https://engineering.purdue.edu/~djiao/publications/RadioSci_characteristics.pdf#page=6)
give the dimensions. Set the frequency using the *labelled* length
203.2 mm and the solver convention 299.8 Mm/s for every case, even when
perturbing the metal. Record the full complex admittance in mS, with
positive susceptance on the low-frequency side of the first resonance.
Use the public `DefaultSolver().solve_dipole` at 1 V peak in air. All metal is
perfectly conducting. Use the first local downward crossing of
susceptance, distinct from peak conductance.

## Cases fixed before solving

Dimensions below are in mm. The baseline is a hollow sheet with an
impressed voltage over 2, outer metal radius 0.315, jacket flush at
the tips and continuous over the feed, outer radius 1.85 and real
relative permittivity 2.3. Use these screening changes **one at a time**
except for the explicit pairs. The paper gives no fixture tolerances.
The ranges below are sensitivity probes, without statistical weights.

| Change | Hypothesis being tested |
| --- | --- |
| Replace the sheet drive with capped rods, 2 air gap with full-radius current disk, jacket starting at the gap faces | Source work, exposed feed and endcaps together |
| On the capped rods halve the source radius, or add 2 to tip-to-tip length | Source self-work or quoted length excluding the gap |
| Leave 2 bare across the feed on continuous metal, or set the voltage span to 10.16 with no stripping | Separate missing plastic at the source from a wide excitation. The latter is L/20, specified for another dipole on p. 5 |
| Leave 4 or 8 bare at *each* end with unchanged metal, or repeat 8 on the capped rods | Previously studied end exposures should matter much more than feed stripping. No evidence the specimen had exposed tips |
| Total length 201.2 or 205.2 on the sheet | A generous ±2 allowance, far wider than last-place rounding |
| Metal and jacket radii 0.3175 and 1.8542 together | Check the alternate inch-based ratios L/a = 640, b/a = 5.84 reported for an 8 inch example. Treat as a second description with unknown specimen tolerances |
| Real permittivity 2.2 or 2.4, with 2.0 as an additional large change. Separately use 2.3 with loss tangent 0.01 | Check material sensitivity beyond simple rounding. Loss should suppress the peak |
| Insert a 0.050 radial air layer under the jacket, holding both outside radii | Stress the perfect-contact assumption near the strongly weighted metal surface |
| Remove the jacket | Isolate the dielectric shift against the air reference |

No exposed lengths, air films or loss tangents are inferred from the
measurement. Any different dimensions recovered later from the historical
record will be reported separately. A pure uniform change of scale
preserving all aspect ratios must leave the response at fixed *actual*
length in wavelengths invariant. Use this identity to express the size
of a possible length error without refitting the admittance curve.

## Discrimination and numerical checks

* Sweep the baseline and the strong discriminators (capped rods,
  4 and 8 exposed tips, permittivity 2.0, radial air film) at steps
  of 0.01 in labelled length over wavelength from 0.36 to 0.51.
  Obtain baseline points across the wider 0.1–0.8 plot. Use coarser
  spacing on the outer wings. Additional screening cases need only
  a local crossing, a measurement-side sample at 0.44 and paired
  controls. Preserve all points, including misses.
* Interpolate the less sharply varying complex **impedance** locally
  with four nearest ordered points enclosing the target, then invert.
  Check baseline interior midpoints and direct crossing residuals,
  and check level 1 against 2 on the peak and flanks and significant
  perturbations. Report the discrepancy in mS and the local crossing
  uncertainty from the measured slope. If the central interpolation
  or mesh check exceeds 0.05 mS or 0.0002 in crossing, add points
  or refine before interpreting small effects. Use real-power closure
  from independent far-field and absorption integrals on these controls.
  Keep numerical precision distinct from fixture uncertainty.
* Evaluate at the x coordinate of each G or B reading separately.
  Compare each ordinate with its plot-reading box, allowing variation
  over the *whole* horizontal interval and numerical resolution.
  Retain signed residuals and RMS errors by component and side of
  x = 0.435. Report the published simulation separately. Compare
  crossing, peak and both shoulders. A shift of the zero alone cannot
  establish agreement. Reading uncertainties do not cover unknown
  systematic errors in the experiment.
* A lossless reference-plane shift along a real-impedance line preserves
  the magnitude of the reflection coefficient. Try 50 and 75 ohms
  and their doubled values for a putative image-plane experiment.
  Use same-frequency G/B pairs only, or conservative single-ordinate
  bounds where one component is missing. A pure shunt reactance must
  preserve G. Avoid introducing a tunable delay or a matching circuit.

This tests defined geometries and calibration hypotheses. Identifying
a historical cause would require independent fixture information.

## Additional cross-checks after the screen

[Miller and Burke, figure 10](https://www.osti.gov/servlets/purl/6257171#page=62)
give the alternate inch ratios and show a second plot of OSU data.
Extend that case to the same central grid before scoring the figure.
At the level-1 interpolated crossings for all full curves, the alternate
radii and the lossy example, check the direct response on levels 1 and
2. Also check ten baseline midpoints from 0.125 to 0.725 and refine
the two flanks at 0.385 and 0.465. These checks follow the screening
runs. Leave the original plots separate even if their origins overlap.
