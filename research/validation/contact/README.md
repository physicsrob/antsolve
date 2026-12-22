# Insulated radials resting on soil

The previously [omitted four-wire measurement](../radials/README.md)
was **137 + j14.9 Ω**. A smooth, solid jacket just touching flat soil
gives **79.21 + j5.62 Ω** at 7.2 MHz for the assumed cross section.
The large miss survives the numerical controls. The wire stock, ground
profile, base and contact geometry were insufficiently specified for
an absolute accuracy claim.

The [prototype](model.py) solves currents on a vertical and a symmetric
fan of horizontal wires. The [transverse calculation](section.py)
lets charge crowd around the underside of the core and resolves the
dielectric thickness. The [finite solve](axial.py) retains the change
with axial wavelength and the dynamic reflected field of the lossy soil.
Only the jacket can touch the ground. The core stays above the interface
behind intact insulation. The design clearance checks, solver defaults and
NEC-2 behaviour are unchanged.

## Which dimensions are known?

* [Severns, QEX March/April 2009, Part 3, segment one, Table 1](https://www.antennasbyn6lf.com/ARRL_articles/QEX%20Mar-Apr%202009%20Ground%20systems%20part-3.pdf#page=2)
  specifies a 33.5 ft tubular aluminium vertical and 33 ft insulated
  18 AWG radial wires. The base and radials rise together. Use the
  [earlier reconstruction](../radials/replay.py) for the 0.512 mm core
  radius, 100 mm source span and 1 inch nominal tube diameter. Heights
  for elevated cases refer to the wire axes. With the jacket resting
  on the surface, put the axes a full jacket radius above it.
* [Part 1, Figs. 4–6](https://www.antennasbyn6lf.com/ARRL_articles/QEX%20Jan-Feb%202009%20ground%20systems%20part%201.pdf#page=3)
  shows an insulated base plate and feed choke. Use a 50 mm ideal
  conducting connection at the centre of the radial fan. It is
  included in the quoted radial length. The drive and arm together
  have the specified vertical length. We omit the physical plate,
  the stripped ends, the choke and the cable.
* [Part 2, pp. 48–49](https://antennasbyn6lf.com/ARRL_articles/QEX%20Jan-Feb%202009%20Ground%20systems%20part-2.pdf#page=2)
  gives the site's probe estimates of relative permittivity 30 and
  conductivity 0.015 S/m. Use a uniform half-space with those values
  throughout. Assume 0.50 mm of lossless plastic with relative
  permittivity 2.3, giving 1.012 mm centre height at tangency. These
  illustrative jacket parameters are unmeasured. We used perfect
  conductors except for a separate copper control.

## What the replay compares

[The feed comparison](study.py) keeps the same jacket and soil assumptions
for all of the following measurements. It reads no prediction files.

* Part 3 varies the number of wires on the ground through 4, 8, 16,
  32 and 64. Its other three cases have four radials and heights of
  6, 12 and 48 inches. The ideal model enforces equal current division.
  This excludes the spread in the four currents in Table 2.
* [Part 2, Table 2](https://antennasbyn6lf.com/ARRL_articles/QEX%20Jan-Feb%202009%20Ground%20systems%20part-2.pdf#page=2)
  holds a **34 ft** vertical fixed and trims the four radial wires
  from 33 to 18 ft. The table belongs to a different run. This tests
  how strongly the model loads individual wires near the soil.
* [The current comparison](readout.py) uses the 12 square markers in
  Part 2, Figure 2. That plot dates to September 2007. The author
  reports a similar profile during the later test. Use the 34 ft
  geometry as a proxy because the figure gives only a quarter-wave
  vertical. Use integer distances in feet, within 0.09 ft of the plotted
  centres. The last point is at the nominal end of the 33 ft wire.
  Divide measured and predicted amplitudes each by their own first
  sample at 1 ft. The graph has no instrument uncertainty or phase.
  The plotted sine trendline supplies no data. The PDF hash and URL
  are in [the source list](../documents.csv).

## What failed

![Measured and computed resistance versus radial count and relative current along a 33 foot radial](comparison.svg)

The [14 feed comparisons](predictions.csv) include these five readings
from Part 3 with every jacket touching the ground in the model.

| Radials | Measured Z (Ω) | Predicted Z (Ω) |
|---:|---:|---:|
| 4 | 137 + j14.9 | 79.21 + j5.62 |
| 8 | 85.5 + j8 | 63.49 + j13.16 |
| 16 | 56.1 + j6.2 | 51.28 + j16.79 |
| 32 | 42.9 + j2.1 | 42.73 + j14.85 |
| 64 | 39.7 − j1.2 | 39.00 + j11.90 |

The model predicts the drop in resistance with more wires. Even
at 64 wires where the resistance error is only 0.7 Ω, the reactance
error is +13.1 Ω. With four elevated wires, reactance runs from
+14.0 Ω at 6 inches to −6.3 Ω at 48 inches. The measurements were
+6.4 and −9.7 Ω. Replacing the jacket by air at the three elevated
heights gives impedances within 0.18 Ω of the earlier
[bare-wire calculation](../radials/results.csv).

Two checks from Part 2 suggest a problem with the electrical length
of the radials in this reconstruction.

* Shortening four wires from 33 to 27 ft **reduced** the measured
  resistance from 135 to 83 Ω. It **increased** the prediction from
  81.53 to 105.90 Ω. This test uses the 34 ft vertical.
* The [current profile](current.csv) has its highest measured sample
  at 9 ft, at 1.335 times the amplitude at 1 ft. The prediction falls
  to 0.597 there and then rises again. The root mean square difference
  across the 12 samples is 0.391. Mesh refinement changes every
  sample by less than 0.0004.

### How much does a small gap matter?

The [gap controls](controls.csv) keep the wires straight and raise
the entire assembly. In the Part 2 trim test, just 0.5 mm of air
changes the sign of the predicted resistance change. The same gap
puts the largest current sample at twice the measured distance
from the hub.

| Uniform gap | Part 3 Z (Ω) | Part 2 ΔR (Ω) | Peak current sample |
|---:|---:|---:|---:|
| Reported on ground | 137 + j14.9 | −52 | 1.33 at 9 ft |
| Touching | 79.21 + j5.62 | +24.37 | 1.00 at 1 ft |
| 0.5 mm | 128.43 − j6.45 | −34.82 | 1.76 at 18 ft |
| 2 mm | 117.99 + j109.71 | −67.16 | 2.08 at 15 ft |
| 10 mm | 48.41 + j59.93 | −4.23 | 1.21 at 9 ft |

Each column uses a different run with four radials. ΔR is resistance
at 27 ft minus resistance at 33 ft. The Part 3 impedance and the
current samples use 33 ft wires. No single gap shown reproduces
all three observations. We did no fitting.

At tangency, changing jacket thickness from 0.25 to 0.75 mm changes
predicted resistance from about 74 to 85 Ω. Replacing the soil with
a half-space of relative permittivity 13 and conductivity 0.005 S/m
raises the nominal prediction to 109 Ω. Substituting copper for the
ideal radial cores, halving the source span and varying the ideal
connection from 25 to 100 mm each move the complex impedance by
less than 0.5 Ω from nominal. These choices cannot identify the
actual contact geometry. A measurement of jacket dimensions, material,
surface profile and soil moisture along each wire would help separate
the effects.

## Numerical controls

The [method and checks](method.md) separate the transverse physics,
projection onto finite wires, and dynamic reflection. A second system
of equivalent charges on two circles agrees with the angular solution
within 1 part in 100 million in complex potential at three axial
wavenumbers. Independent transmitted field and jacket energy integrals
verify the loss for touching and elevated jackets. A short prescribed
wire exercises the reflected line reaction at the actual centre height.
The complete elevated four-wire antenna also passes an independent
power check with the jacket replaced by air.

The [refinement runs](numerical.csv) vary one quantity at a time.
For four tangent wires the change from 64 to 128 nominal panels
moves Z by 0.057 Ω. Suppressing the angular variation of charge
moves Z by 14.65 Ω. Increasing the highest angular order from
32 to 64 moves it by less than a millionth of an ohm. For 64 wires,
increasing the axial integration order from 6 to 9 moves Z by 0.018 Ω
and raising the panel count from 64 to 96 moves Z by 0.040 Ω.
Panel counts set the target uniform spacing. There are extra cells
at the feed and tips.

At 1 V peak the 64-panel tangent case accepts 6.281 mW. The predicted
sky radiation is 1.382 mW. Computing the transmitted field separately,
the [power deficit](power.csv) falls from 0.0134% to 0.0008% of
accepted as the evanescent integration cutoff rises from 64 to 256.
Balance checks the bookkeeping within the model. Even a closed power
budget leaves the real antenna's geometry uncertain.

### Limit on passivity

The two work columns give the extreme eigenvalues of the symmetric
real part of the reduced impedance matrix. We have left the matrix
unchanged. For every touching case the smallest is above −5 × 10⁻¹¹
times the largest. The charge energy is positive in all runs.

**The elevated approximation permits small negative losses for some
undriven current patterns.** The minimum at 6 inches is −0.000109 Ω
on the nominal grid. This exceeds numerical roundoff. The model
resolves each jacket in its own reflected field and omits the
polarization by the other wires. At 6 inches, treating the jacket
as isolated while retaining the line image reduces the negative
eigenvalue to −3.6 × 10⁻⁹ Ω. The largest corresponding change in Z
at any of the three heights is under 0.00005 Ω. Even the isolated
control leaves −3.4 × 10⁻⁷ Ω at 48 inches. Use the elevated cases
as sensitivity checks. This approximation lacks a general passivity
guarantee.

## Reproduce

Run from the checkout with NumPy and SciPy. The focused tests solve
live cases without reading the stored results. The replay writes only
to the supplied output directory.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest discover -v -s research/validation/contact -t .
python -m research.validation.contact.study --smoke
python -m research.validation.contact.study --output .build/contact
python -m research.validation.contact.readout --output .build/contact
python -m research.validation.contact.review --folder .build/contact --plot
~~~

The study accepts an optional `--group` of `predictions`, `controls`
or `numerical`. All three include model dimensions, quadrature and mesh
choices. The charge column gives the minimum eigenvalue of the real
scalar potential matrix on the active cells. The numerical checks
place no pass threshold on agreement with the experiment.
