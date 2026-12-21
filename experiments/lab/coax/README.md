# Could the coaxial feed explain the insulated dipole?

**A quarter inch of excess de-embedding almost perfectly reproduces one
published zero. A half inch reproduces the other. Both make the
high-frequency side of the curve worse.** Changing the physical launch
itself moves the calculated zero by less than 1 MHz in every trial.

![Susceptance of the 203.2 mm dipole equivalent at three reporting planes and the two sets of published markers](curves.svg)

The [measurement audit](../fixture/) traces the dots in
[Burke's Fig. 14](https://archive.org/download/DTIC_ADA215345/DTIC_ADA215345.pdf#page=53)
and the stars in [Jiao's Fig. 7](https://engineering.purdue.edu/~djiao/publications/RadioSci_characteristics.pdf#page=6)
to the same earlier experiment. They suggest roughly 634 and 645 MHz
respectively, with overlapping graph-reading ranges. **The original feed
and calibration plane remain unknown.** We test a particular fixture
that could be built and measured. The [protocol](protocol.md) fixes
dimensions and delays before the first solve.

## What actually changed at the feed?

A 101.6 mm capped PEC monopole rises from a hole in an infinite PEC
plane. A semi-infinite coaxial line underneath launches a TEM wave.
Its 0.315 mm radius pin continues as the rod. The homogeneous line
dielectric continues as the jacket, relative permittivity 2.3, outer
radius 1.850 mm, flush to the tip. The wall ends at the plane.
We solve the fringing field on both sides of the aperture. The resulting
line impedance is 69.99 Ω. Report half the TEM admittance at the mouth
as the equivalent dipole input, with full length 203.2 mm.

| Change at fixed metal height | First descending B zero (MHz) |
| --- | ---: |
| Baseline | 623.38 |
| Burke radii of 0.3175 and 1.8542 mm | 623.46 |
| Narrow wall to give 50 Ω | 623.53 |
| Double wall radius | 623.18 |
| Air in the line | 623.37 |
| First 1 or 4 mm of rod bare | 623.23 or 623.07 |
| First 1 mm bare, double-radius pin ends at plane | 623.23 |
| Same, pin projects 1 mm above plane | 624.07 |
| Last 4 mm of rod bare | 632.68 |
| Entire rod bare, line unchanged | 701.93 |

The explicit launch changes the [2 mm voltage-span result](../delta/)
by −0.09 MHz. The 4 mm bare tip still moves the zero by +9.30 MHz,
compared with +9.37 MHz in that earlier model. The
[finite disk study](../screen/) tests a different change to the fixture.

## What if the measurement plane was misplaced?

Reporting the reflected wave at a different position rotates its phase.
Positive distances here go into the cable. Negative distances remove
more line than exists. These are [fixed translations](crossings.csv)
of the baseline solution, all on the same 69.99 Ω line.

| Plane offset (mm) | B zero (MHz) | G at zero (mS) | B at 0.46 wavelengths (mS) |
| ---: | ---: | ---: | ---: |
| −12.70 | 644.29 | 15.88 | −7.19 |
| −6.35 | 633.74 | 16.22 | −6.93 |
| 0 | 623.38 | 17.01 | −6.13 |
| +6.35 | 612.78 | 18.33 | −5.16 |
| +12.70 | 601.60 | 20.34 | −4.18 |

Burke reads −4.77 mS near 0.46 wavelengths. Moving into the cable
brings this reading closer, at the expense of moving the zero even
further down in frequency. The conflict persists across the whole
interval of possible translations.

After seeing the fixed cases, we [bounded both signs of the delay](planes.csv)
with two markers per rendering. For each graph we used its own radii.
Each entry below is the **minimum remaining separation in mS** between
the marker and the entire predicted range for that half-interval,
including graph-reading and numerical allowances. No delay was fitted.

| Graph | Near-zero B excludes 0 to +12.7 mm | Upper B excludes −12.7 to 0 mm |
| --- | ---: | ---: |
| Burke | 0.382 | 0.859 |
| [Miller and Burke reprint](https://www.osti.gov/servlets/purl/6257171#page=62) | 0.140 | 0.876 |
| Jiao | 4.846 | 0.640 |

The exclusion concerns delay alone on the specified uniform line.
Other impedances, connectors, finite conductors, loss, asymmetric
feed currents or combinations of changes remain open.

## Compare both components

[Signed residuals](ordinates.csv) use each marker's individual coordinate
between 0.36 and 0.51 wavelengths. [Scores](scores.csv) separate the
wings at 0.435. RMS errors in mS use centre readings. Miss counts allow
the full reading box plus 0.05 mS of numerical error. The reading boxes
describe the scanned graphs. Instrument uncertainties are unknown.

| Graph and case | RMS G | RMS B | Misses |
| --- | ---: | ---: | ---: |
| Burke, Burke radii | 1.94 | 2.59 | 14/16 |
| Burke, baseline −6.35 mm | 0.68 | 1.38 | 5/16 |
| Burke, baseline with 4 mm bare tip | 0.90 | 1.14 | 5/16 |
| Miller and Burke, Burke radii | 1.77 | 2.69 | 13/16 |
| Miller and Burke, baseline −6.35 mm | 0.66 | 1.38 | 3/16 |
| Jiao, baseline | 2.61 | 4.09 | 11/14 |
| Jiao, baseline −12.7 mm | 1.06 | 1.84 | 11/14 |

The Jiao time-domain calculation is stored separately from the
measurements. The baseline misses 9 of its 11 plotted ordinates.

## How trustworthy is the calculation?

The [field equations and controls](method.md) include an independent
boundary integral calculation. At three frequencies across the coated
curve the two methods agree within **0.00131 mS**. Across 230 finite
element solves the largest relative discrepancy between radiated
and accepted power was 18.3 parts per million.

One external numerical check **failed**. The
[Ansys vacuum monopole example](https://optics.synopsys.com/hc/en-us/articles/360042050134-Coaxial-fed-quarter-wavelength-monopole-antenna)
puts the reflection minimum at 2.133 GHz. We get 2.18747 GHz, 2.55%
higher than published, outside the preset 2% tolerance. The two field
methods agree closely on our idealized geometry. A [follow-up on the published axial grid](../grid/README.md)
found that refining only four cells near the tip of the bare pin
moved the minimum by 45 MHz. This explains much of the difference
in a controlled calculation. Neither study establishes how the historical coated
dipole was built. Recovering a paired complex sweep and its calibration
record, or repeating a measurement with a characterized launch and tip
geometry, would provide a stronger test.

## Replay

From the repository root the Python standard library suffices to
verify the saved evidence and graphic.

```sh
python -m experiments.lab.coax.check
python -m experiments.lab.coax.plot
```

The checker prints the external failure separately. Add
`--require-external` to require it to pass and return a nonzero status
on this dataset. Recomputing the fields needs CPU PyTorch, NumPy and
SciPy for this research code only.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp -d)
python -m experiments.lab.coax.study "$out" all
python -m experiments.lab.coax.independent "$out"
python -m experiments.lab.coax.report "$out"
python -m experiments.lab.coax.check "$out"
```
