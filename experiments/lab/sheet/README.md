# Could the dipole discrepancy be a numerical error?

**Two independent Maxwell solutions predict the same resonance and the
same errors on both sides of it.** For the 203.2 mm jacketed dipole, the
public solver and a surface integral equation agree within **0.00021 mS**
at eight frequencies. At the near-zero susceptance marker in Jiao's
plot, both predictions miss by **5.57 mS**.

The two solvers use different unknowns, meshes and treatments of open
space. They share one idealized antenna and drive. This comparison
isolates the numerical question. It leaves the [measurement and feed
questions](../fixture/) open.

## Same antenna, two field calculations

Take a hollow, open-ended, perfectly conducting sheet of radius 0.315 mm.
Air fills the bore. The lossless dielectric, relative permittivity 2.3,
touches the metal, extends to radius 1.85 mm and ends flush with both
rims. The conductor and insulation are continuous across the centre.
A 1 V peak drive imposes a uniform axial electric field over 2 mm on both
faces of the sheet. A pair of capped rods with an air gap would be a
[different physical model](../delta/).

The table shows conductance and susceptance at $x=L/\lambda_0$ from
the [surface sweep](fine.csv) and [three additional frequencies](markers.csv).
The last column compares the complex admittance with the [public
level-2 sweep](public.csv) and [marker solutions](public_markers.csv).
The measured column uses individual [Jiao stars](../fixture/jiao.csv)
at the same abscissa.

| $x$ | $G$ (mS) | $B$ (mS) | Plotted component (mS) | Difference between solvers (mS) |
|---:|---:|---:|---:|---:|
| 0.393850 | 8.30552 | +10.57320 | G 4.639 | 0.000120 |
| 0.400000 | 10.85250 | +10.31208 | — | 0.000150 |
| 0.401610 | 11.58598 | +10.08736 | B +9.494 | 0.000159 |
| 0.422578 | 17.00944 | −0.00056 | — | 0.000206 |
| 0.429230 | 15.31645 | −3.36819 | B +5.146 | 0.000180 |
| 0.437160 | 12.44573 | −5.62256 | B −0.057 | 0.000138 |
| 0.465660 | 5.49217 | −5.81191 | B −4.871 | 0.000056 |
| 0.485390 | 3.56968 | −4.68754 | B −4.442 | 0.000034 |

The [finest mesh](close.csv) brackets the descending zero of $B$ between
0.422576 and 0.422578. Linear interpolation gives $x=0.4225770$ and
$G=17.0096$ mS, about **623.47 MHz** using the project's 299.8 Mm/s.
The [published graphs](../fixture/) suggest about 634 and 645 MHz for
the same nominal length. Those readings have much larger uncertainties.
The table compares the marker centres. The [full comparison](../delta/)
accounts for reading uncertainty in both coordinates.

## What the metal tips carry

The last 4 mm make up **3.94% of one arm's length**. At the coated
resonance they carry **10.36%** of its net free charge by magnitude.
The tangential current has to fall to zero at the rim. A rapid change
in current implies a large local charge density.

| Distance back from one rim | Coated | Bare at the same frequency |
|---:|---:|---:|
| 0.1 mm | 0.74% | 0.86% |
| 1 mm | 3.62% | 3.10% |
| 4 mm | 10.36% | 8.40% |
| 8 mm | 17.68% | 14.59% |

Each entry is the magnitude of the complex charge on that strip divided
by the magnitude on the entire arm at $x=0.422578$. These ratios describe
where the metal charges. A frequency shift also depends on the dielectric
field around the metal. The ratios alone cannot predict it.

By charge conservation the strip contains $I(L/2-d)/(j\omega)$ for
strip depth $d$. This uses the net current through one cut across the
sheet and avoids differentiating a rapidly changing current at its edge.
The [complex charges](close_charge.csv) on the whole upper arm have
magnitudes 4.342 pC coated and 2.164 pC bare at the same applied voltage.
The [preceding mesh](fine_charge.csv) changes the ratios by less than
0.00074 percentage points.

There is a reversal in the smallest strip. The **bare** mathematical
rim concentrates charge more sharply at the very edge. At submicron
distances the local electrostatic solution predicts charge increasing
with strip depth as $d^{0.500}$ bare and $d^{0.563}$ coated. The
[edge test](method.md#an-independent-local-field-check) recovers both
powers to within 0.0004 after removing the regular field contribution.

## What was checked

The [surface equations](method.md) use outgoing waves in air and a
separate field in the jacket. The two magnetic fields at the metal give
the physical current by their difference. No public field samples, mesh
or boundary operators enter this calculation.

* Increasing the mesh from [218](coarse.csv) to [428 panels](fine.csv)
  changes complex admittance at the five common frequencies by at most
  0.000206 mS coated and 0.000415 mS bare. On the 600-panel mesh
  $Y$ moves another 0.000011 mS at $x=0.422578$.
* The bare sheet agrees with the public solver within 0.000153 mS.
  Keeping the dielectric boundary and making the material air recovers
  the direct bare equation within $4\times10^{-12}$ mS. That identity
  checks the coupling algebra.
* Integrating the far field of the coated antenna on the 428-panel grid
  recovers the real input power within 0.46 parts per million. The net
  real flux across the entire lossless jacket boundary, including the
  driven strip, is below 1.9 parts per million of accepted power.

The [method and replay instructions](method.md) include checks at the
sharp rim, where a locally singular electric field makes point values a
poor convergence test.
