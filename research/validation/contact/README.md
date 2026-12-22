# Insulated radials resting on soil

The previously [omitted four-wire measurement](../radials/README.md)
was **137 + j14.9 Ω**. A smooth, solid jacket just touching flat soil
gives **about 79 + j6 Ω** at 7.2 MHz for the assumed cross section.
The large miss survives the numerical controls. The wire stock, ground
profile, base and contact geometry were insufficiently specified for
an absolute accuracy claim.

The [prototype](model.py) solves currents on a vertical and a symmetric
fan of horizontal wires. The [transverse calculation](section.py)
lets charge crowd around the underside of the core and resolves the
dielectric thickness. The [finite solve](axial.py) retains the change
with axial wavelength and the dynamic reflected field of the lossy soil.
Only the jacket can touch the ground. The core stays above the interface behind
intact insulation. The design clearance checks, solver defaults and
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

At 1 V peak the 32-panel tangent case accepts 6.28208 mW. The predicted
sky radiation is 1.38163 mW. Computing the transmitted field separately,
the power deficit falls from 0.0135% to 0.0033% of accepted as the
evanescent integration cutoff doubles from 64 to 128. The nominal
feed result on that grid is 79.209 + j5.504 Ω. Balance verifies the
bookkeeping within the model. Even a closed power budget leaves the
real antenna's geometry uncertain.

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
~~~

The study accepts an optional `--group` of `predictions`, `controls`
or `numerical`. All three include the actual dimensions, quadrature
and mesh choices. The real work extrema describe the symmetric real
part of the unmodified reduced matrix. Highly oscillatory test currents
can have real work near floating point resolution. The charge column
monitors the minimum eigenvalue of the real scalar potential matrix on
the active cells. Both are numerical diagnostics. Current and impedance
readings are open comparisons, with no fitted inputs or experimental
pass threshold.
