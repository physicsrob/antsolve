# A blind prediction for a second laboratory

**How far does resonance move when you slide a sleeve over a rod?**
On this monopole we predicted a 27.17 MHz drop. The 1981 measurements
appear to give only 18.45 MHz. A simple control almost erases that
difference. Take the predicted curve, sample it as sparsely as the
experiment did, and apply exactly the same straight-line interpolation.
The prediction becomes **19.30 MHz**.

The printed symbols are too widely spaced to establish the true shift
to that precision. They do tell us something else. The largest measured
conductance on the **bare rod** exceeds the highest predicted conductance
anywhere in the band. A change to the insulation model alone cannot
account for that discrepancy.

![Two samples move the inferred zero 8 MHz higher on the sleeved monopole. The largest conductance measurement on the bare monopole is above the predicted peak.](sampling.svg)

## Before looking at the measurements

[Popović, Djordjević and Kirćanski, Figures 4(a) and 5](https://archive.org/download/radioelectronice00unse_6/radioelectronice00unse_6.pdf#page=46)
describe a 126.2 mm vertical rod of radius 3 mm, the continuation of
the inner conductor of a 50 Ω coaxial line. The 2 mm thick sleeve
covers the upper 100.1 mm. Its relative permittivity is 2.1. The lower
26.1 mm is bare. The authors measured this configuration and the bare
rod. The apparatus, laboratory and measurements are independent of
[the Ohio State experiment](../paper/README.md).

We fixed the [protocol](protocol.md) at `da82923`, the solver calls
at `4ac16e0` and the [110 predictions and controls](predictions.csv)
at `65d4da1` before seeing the experimental symbols. A separate reader
digitized the symbols without seeing our results. We knew the dimensions
and the authors' qualitative conclusions in advance. We used no
points from their computed curves.

The [model](../coax/method.md) includes a flat-ended conducting rod,
an infinite conducting flange, a 6.9 mm outer wall radius, air in the
line and a lossless sleeve. It reports monopole admittance at the
aperture. The authors specify the pin and coax dimensions. The ground
extent, reference plane, material losses and contact quality are model
assumptions.

## The sparse sampling test

Resonance here means the falling zero of susceptance. The two closest
markers of opposite sign are about 50 MHz apart. Between the markers
the response curves strongly. In the left panel, joining the two
open circles with a straight line moves the apparent zero to the right.

| MHz | Dense field solution | Same solution at the marker positions | Measured markers | Reading interval for the interpolated zero |
| --- | ---: | ---: | ---: | ---: |
| Bare | 546.11 | 546.24 | 546.80 | 533.63 to 559.94 |
| Sleeved | 518.94 | 526.94 | 528.35 | 516.90 to 539.80 |
| Drop | 27.17 | 19.30 | 18.45 | −6.16 to 43.03 |

At the printed centres the errors on matching samples are 0.10% and
0.27%, and 0.85 MHz on the difference. All are inside the planned
2% and 5 MHz targets. **The graph cannot certify those targets.** Each
interval allows both coordinates of each measured symbol to move
within its [reading bounds](reading.md). It excludes instrument errors
and uncertainty about the shape between samples. With continuity
alone the two sign-change brackets overlap.

## Four misses among sixteen symbols

We tested every clear symbol whose entire reading interval lies
between 405 and 625 MHz. Four more straddle the lower boundary.
The other 29 lie outside the band, including four ambiguous overlaps.
The [trace](readings.csv) keeps the components at their own coordinates.

| Rod and component | MHz | Read, mS | Predicted at centre, mS | Remaining gap, mS |
| --- | ---: | ---: | ---: | ---: |
| Bare G | 556.2 | 31.52 | 25.34 | 3.628 |
| Bare B | 597.9 | −8.45 | −7.94 | 0.023 |
| Sleeved G | 500.3 | 32.41 | 30.38 | 1.063 |
| Sleeved B | 547.7 | −9.77 | −7.94 | 0.579 |

For the last column we allow the full reading rectangle and 0.05 mS
of numerical error. Even the smaller two misses count. The maxima of
the interpolated conductance are 28.80 mS at 532.75 MHz bare and
30.96 mS at 507.62 MHz sleeved. Every one of the 110 solutions
balances power to within 0.0022%. In the 20 checks against a finer
mesh the largest complex change, including interpolation, is
0.0044 mS. These are sampled numerical checks.

## Can a different reference plane account for the peak?

Two **follow-up** checks narrow the possibilities.

1. Take only the bare conductance symbol at 556.2 MHz. A length of
   lossless 50 Ω line changes the phase of reflection and preserves
   its magnitude $r$. At any phase the conductance is at most
   $20(1+r)/(1-r)$ mS. Over the entire horizontal reading interval
   and with the numerical allowance, this gives **27.57 mS**. The
   symbol starts at **31.17 mS**. This check requires no pairing
   with a susceptance marker.
2. Suppose each group of four nearby markers actually represents
   both complex admittances at a **common frequency**. A fixed passive
   two-port cannot increase their [separation](../bench/passive.md).
   Over 490.3–508.8 MHz the smallest allowed separation on the chart
   is 0.286, while the model permits at most 0.256. Over 546.2–558.4 MHz
   the corresponding numbers are 0.204 and 0.193. The other two groups
   give no exclusion. This second conclusion depends on a common
   frequency and a network fixed between measurements. The graph
   provides neither guarantee.

We interpolate complex impedance linearly, then invert. The
[interval calculation](model.py) finds all extrema of G and B on
each piece. The feed checks split each frequency interval into 100
closed subintervals. For each pair of resulting admittance rectangles,
the ratio $|u-v|/|u+\bar v|$ grows with the absolute imaginary
difference. Use its maximum, the largest real difference and smallest
real sum for an upper bound. The chart lower bound uses the
[rectangle minimum](../bench/passive.py).

The evidence leaves open a different physical boundary, a calibration
error or another feature missing from the model. It reinforces the
need for [a controlled change on one wire](../cut/README.md), with
closely spaced samples and a documented reference plane.

## Reproduce

From the checkout root the saved data and plots need only Python.

```sh
python -B -S -m experiments.lab.belgrade.check
python -B -S -m unittest experiments.lab.belgrade.test_compare
```

The [reading note](reading.md) includes the original scan check. To
compute new fields, use a Python environment with PyTorch, NumPy
and SciPy. The writer refuses to overwrite an existing file.

```sh
python -m experiments.lab.belgrade.predict fresh.csv
```
