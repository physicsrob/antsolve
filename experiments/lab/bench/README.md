# A measured dipole on a two-wire line

How well can we predict the reflection from a dipole at the top of
its feeder? **Four of five predictions missed the preset target.**
In all five cases the predicted conductance was higher than the
conductance we read from the original graph. The discrepancies exceed
the changes we saw on refining the mesh.

[Iizuka and King, *Terminal-Zone Corrections for a Dipole Driven by
a Two-Wire Line* (1962), table 1 and figure 1](https://nvlpubs.nist.gov/nistpubs/jres/66D/jresv66Dn6p775_A1b.pdf#page=2)
give the dimensions and plot the uncorrected terminal admittance for
case II. The brass tubing has radius 3.18 mm and the feeder wires are
12.70 mm apart on center. The authors varied the antenna length at
833.33 MHz. The tips are each $h$ from the center, and the reported
360 mm wavelength sets $\beta h=2\pi h/(360\,\mathrm{mm})$.

The [protocol](protocol.md) and [model](model.py) were fixed at
`3f50f38`. All [45 predictions](predictions.csv) were recorded by
`2163b6b` before reading either plot. The written description had
already indicated differences between the experiment and the theories
considered in the paper. We kept the first comparison and made no
adjustments for agreement.

## Results

We used the line's published characteristic admittance $Y_c=6.33$ mS to
compute $\Gamma=(Y_c-Y)/(Y_c+Y)$ for each complex terminal admittance
$Y$. The engineering target was an absolute error in complex reflection
of at most 0.05. The reading range shows how much that error could
move from digitizing the scan. Extra digits make the arithmetic
reproducible and convey no additional measurement precision.

| $\beta h$ (rad) | Read from figure 1 (mS) | Predicted (mS) | Reflection error | Reading range |
| ---: | ---: | ---: | ---: | ---: |
| 1.0 | 0.14 + j3.71 | 0.51 + j4.13 | 0.1191 | 0.0257–0.2125 |
| 1.5 | 9.47 + j4.71 | 10.39 + j4.66 | 0.0409 | 0–0.1215 |
| 2.0 | 2.75 − j1.70 | 3.31 − j2.24 | 0.1074 | 0.0528–0.1620 |
| 2.5 | 1.26 − j0.40 | 1.59 − j0.66 | 0.0892 | 0.0507–0.1277 |
| 3.0 | 0.88 + j0.51 | 1.12 + j0.37 | 0.0649 | 0.0315–0.0983 |

The RMS and peak errors were **0.0890 and 0.1191** in reflection and
**0.637 and 0.924 mS** in admittance. At 2 and 2.5 rad the whole
reading range lies above the target, by small margins. None of the
five reading ranges lies wholly inside it. The laboratory uncertainty
and the precise junction geometry remain unknown.

## Measure the model at the same end of the line

The public `DefaultSolver().prepare_surfaces` interface solves one continuous
open-ended tube. Each arm ends in a quarter turn of centerline radius
4.77 mm leading into the vertical feeder. Its horizontal straight
length is $h-11.12$ mm, preserving the specified tip reach. A 1 V
drive spans 3.50 mm on the bridge 450 mm below the arms. Perfect metal
and air replace the brass and the foam spacers in the nominal model.

We use `ring_current` on both legs and fit incident and reflected
currents over the middle of the line. The complex amplitudes give
the reflection at the plane through the arms. In this way the
impedance at the remote bridge stays separate from the measurement.
The largest relative current fit residual was 0.59%. Every solution
balanced accepted power against radiation plus conductor loss to
within $10^{-10}$ relative. These checks test the calculation itself.

| Variation made in isolation | Largest movement in complex reflection |
| --- | ---: |
| 74 vs 98 axial panels | 0.00172 |
| Angular cutoff 2 vs 3 | 0.000079 |
| Integration order 8 vs 10 | below 0.000001 |
| Estimate the waves over shorter sections of line | 0.00406 |
| Extend the line by 90 mm | 0.00705 |
| Drive the middle half of the bridge | 0.0000073 |
| Assume conductivity of 15 MS/m | 0.00364 |
| Use upper bends of radius 1.1 or 2.5 times the wire radius | 0.0345 |
| Report the waves one wire radius above or below the arm axes | 0.0992 |

The reporting plane matters most among these changes. A shift along a
lossless line rotates the reflection without changing its magnitude.
Even with an arbitrary rotation the magnitude differences at 1, 2.5
and 3 rad alone exceed 0.05 on the central readings. A better test
would document the exact plane, tubing joints, spacers and launch
and supply the complex observations with calibration uncertainties.
A [fixed passive network check](passive.md) extends that test beyond
a rotation. Even allowing an arbitrary passive matching circuit between
the model and the observer, two pairs of lengths cannot both be
brought into their reading intervals on either plot. The margins are
small and both pairs involve the shortest antenna. These results
concern one bare antenna and its feeder.

## Reading the graphs

[Figure 1 on p. 777](https://nvlpubs.nist.gov/nistpubs/jres/66D/jresv66Dn6p775_A1b.pdf#page=3)
draws the experiment with filled dots and dashes. We followed those
curves through and between the dots. To inspect the same page from a
local copy of the linked paper, run

~~~sh
pdftoppm -f 3 -l 3 -singlefile -gray -r 600 iizuka.pdf graph
~~~

[Trace picks](trace.json) are column and row from the upper left of
the 4443 × 6021 pixel page. The file also identifies the PDF by hash.
[The reader](trace.py) uses the origin, the 3 rad tick and the 10 mS
tick for an affine calibration. We interpolate between adjacent picks,
taking the full vertical range over ±10 pixels horizontally and
extending it by ±10 pixels vertically. This is 1.2 PDF points on each
axis. The resulting rectangle of possible admittances gives a
conservative bound on reflection movement, using

$$
|\Gamma(Y')-\Gamma(Y)| =
\frac{2Y_c|Y'-Y|}{|Y_c+Y'||Y_c+Y|}.
$$

Use the farthest corner for the numerator and minimum distance from
$-Y_c$ to the rectangle for the variable denominator. This is a
sensitivity to tracing choices. A different assignment of overlapping
curves or systematic errors in the old plot could fall outside it.

As a check after scoring, we also read [figure 2](figure2.json), the
authors' conversion of the same data to impedance. Its inferred
reflection differs from figure 1 by 0.006–0.034. All four misses persist.
At 1.5 rad the apparent error rises from 0.041 to 0.071. That station
is particularly sensitive to how the steep susceptance trace is read.
The original figure 1 scores stand. The second plot adds no independent
observations.

## Reproduce the comparison

From the repository root, recompute admittances from the wave
coefficients, the control changes and the comparison with the chart
using Python alone.

~~~sh
python -m experiments.lab.bench.check
python -m unittest experiments.lab.bench.test_trace experiments.lab.bench.test_records
~~~

The numerical replay uses the public Python backend and the
[surface prerequisites](../../../docs/assemblies.md). It resumes any
completed rows at the supplied path. Start with an empty scratch
directory to avoid mixing calculations.

~~~sh
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
out=$(mktemp -d)
python -m unittest experiments.lab.bench.test_model
python -m experiments.lab.bench.predict "$out/predictions.csv"
python -m experiments.lab.bench.check --predictions "$out/predictions.csv"
~~~

Use `--trial nominal` with the predictor for just the original five
geometries. Run the full list before asking the checker to reproduce
the spread across the controls.
