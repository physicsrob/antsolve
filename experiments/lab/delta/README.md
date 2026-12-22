# Why does the insulated dipole miss resonance?

**Antsolve predicts 623.5 MHz. The two published plots suggest about
634 and 645 MHz. Moving the model's resonance cannot fix the shape of
the measured admittance curve.** The clearest remaining error is on
the high-frequency side, where the model predicts too much negative
susceptance.

This is a failed physical validation. It gives us a useful test for a
new measurement. A change that explains the antenna must explain both
sides of the resonance.

![Conductance and susceptance for three possible tip geometries against both sets of published markers](curves.svg)

## What was measured?

The [figure audit](../fixture/) traces the markers in
[Miller and Burke, figure 10](https://www.osti.gov/servlets/purl/6257171#page=62)
and [Jiao, Jin and Shang, figure 7](https://engineering.purdue.edu/~djiao/publications/RadioSci_characteristics.pdf#page=6).
Keep these renderings of earlier measurements separate. Their marker
positions differ. They do not establish two independent experiments.

Use the first downward zero of susceptance, with frequency calculated
from the labelled tip-to-tip length of 203.2 mm. The columns below
come from [linear interpolation between plot readings](landmarks.csv).
The largest sampled conductance can fall short of the actual peak.

| Source | Length / wavelength at zero | MHz | Largest sampled G (mS) |
| --- | ---: | ---: | ---: |
| Miller and Burke measurement markers | 0.4297 | 634 | 15.64 |
| Jiao measurement markers | 0.4371 | 645 | 15.79 |
| Jiao time-domain calculation | 0.4322 | 638 | 15.48 |

The [earlier reading](../../physics/jacket/jiao.csv) near 0.436 gave
roughly 643–644 MHz. The new Jiao reading moves that estimate by
1.1 MHz. Reading a plotted horizontal position alone carries about
±3.6 MHz for Jiao and ±9.6 MHz for Miller and Burke's susceptance.
The near-zero markers also have vertical uncertainty. No instrument
uncertainty is available.

## Which changes can move the zero?

Use an open PEC tube with a 2 mm voltage span and a jacket flush with
the metal ends. The radii are 0.315 and 1.850 mm and relative permittivity
is 2.3. This drive is an assumption. The [protocol](protocol.md) fixed
the variations before simulation. They probe missing fixture information.
There is no evidence for the proposed tip exposure or air film.

| Change from that baseline | MHz | Shift (MHz) | G at zero (mS) |
| --- | ---: | ---: | ---: |
| None | 623.47 | 0 | 17.01 |
| Use Miller and Burke's radius ratios | 623.55 | +0.08 | 17.00 |
| Strip 2 mm across the feed | 623.32 | −0.15 | 17.02 |
| Use capped rods and a 2 mm physical gap | 622.97 | −0.50 | 17.05 |
| Same rods with 203.2 mm of metal plus the gap | 617.12 | −6.35 | 17.04 |
| Shorten the original tube by 2 mm | 629.44 | +5.97 | 17.02 |
| Reduce permittivity to 2.2 | 626.40 | +2.93 | 16.88 |
| Reduce permittivity to 2.0 | 633.08 | +9.61 | 16.58 |
| Introduce a 50 µm air film under the jacket | 630.57 | +7.10 | 16.70 |
| Expose the last 4 mm of metal at each end | 632.83 | +9.37 | 17.01 |
| Expose the last 8 mm at each end | 639.54 | +16.07 | 16.98 |
| Remove the jacket entirely | 702.13 | +78.66 | 13.90 |

[All 18 cases](crossings.csv) include a wide drive, half-radius gap
current and dielectric loss. The electric field is particularly
sensitive to insulation around charged metal ends. Exposing 8 mm per
tip shifts the zero by 16.07 MHz on the sheet and 15.96 MHz on the
capped rods. The two source models agree on that effect to 0.11 MHz.

**A zero near 633 MHz is ambiguous.** Exposing 4 mm per tip and lowering
permittivity to 2.0 give resonances only 0.25 MHz apart. Their
conductances at resonance differ by about 0.43 mS.

## Compare the full curve

At each measured frequency, compare only the ordinate actually read.
The two components were often plotted at different frequencies.
The [scores](scores.csv) below use the central region from 0.36 to
0.51 wavelengths. RMS errors are in mS. A miss means the model still
disagrees after allowing for uncertainty in both coordinates and
another 0.05 mS of numerical error.

| Plot and model | RMS G | RMS B | Misses |
| --- | ---: | ---: | ---: |
| Jiao, nominal | 2.60 | 4.08 | 11/14 |
| Jiao, physical gap | 2.65 | 4.16 | 12/14 |
| Jiao, 8 mm exposed | 0.74 | 1.64 | 11/14 |
| Miller and Burke, nominal ratios | 1.76 | 2.67 | 13/16 |
| Miller and Burke, 4 mm exposed | 0.85 | 1.11 | 2/16 |
| Miller and Burke, permittivity 2.0 | 0.63 | 1.02 | 2/16 |
| Miller and Burke, air film | 0.78 | 1.39 | 2/16 |

On the Jiao plot, nominal conductance is **3.67 mS too high** at
0.39385 wavelengths and **3.94 mS too low** at 0.44825. Near 0.42923
the observed susceptance is +5.15 mS and Antsolve gives −3.37 mS.
On the Miller and Burke plot the three changes that miss only two
points all miss the **same two upper-side susceptances**.
The [signed residuals](ordinates.csv) also cover the outer wings and
the separately published numerical trace.

### Could the length or frequency scale be wrong?

We checked this after seeing the residuals. Allow any common horizontal
scale change up to ±10%. Keep every factor that might reproduce the
near-zero marker, then check the upper shoulder. For Jiao, the remaining
factors correspond to uniformly scaled lengths of 194.86–198.01 mm.
At 0.46566 wavelengths every one predicts B at or below −6.24 mS.
The plot reads −4.87 ± 0.10 mS. The gap still exceeds 1.27 mS.

The [same test](scale.csv) on the Miller and Burke model leaves a
gap of at least 0.85 mS at 0.45974 wavelengths. All seven shapes miss
both upper-side points on each plot under this test. A simple shunt
reactance would also leave the conductance errors untouched.
The [reference-plane checks](method.md#reference-plane) constrain
some ideal feed-line explanations. The actual fixture remains unknown.

## What to measure next

Sweep **complex admittance at the same frequencies** on the same
metal with bare, flush and deliberately exposed tips. Measure the
jacket dimensions and complex permittivity on that specimen. Photograph
the feed and ends, document the reference plane, and retain raw and
de-embedded data. Use the bare dipole to check the fixture first. Include
points around 0.40, 0.43, 0.46 and 0.48 wavelengths as well as the
crossing. The two upper-side points are especially discriminating.

The [method and reproduction commands](method.md) separate numerical
checks from the physical comparison. The largest observed mesh change
in complex admittance was 0.00041 mS across ten paired controls.
