# What reaches the other end of a two-wire line?

A [metal-current measurement](../../../docs/feeder-site.md#read-the-currents-on-both-wires)
asks how much current flows in the same direction on each wire at a
specified height. A network analyzer measures waves at its cable
connectors. Launchers at the wire ends can change both the amplitude
and phase between those locations.

## Conversion at the Cambridge receivers

[The apparatus](../modes/README.md#the-experiment) has 500 mm wires
with a separate tapered board at each end of each wire. Drive the
first two inputs oppositely with equal incident power. Keep the other
ports matched in 50 Ω. Add a third wire on one side, again with both
its ports terminated. This gives a controlled asymmetry. No wire
in this experiment is a floating parasitic element.

We used Antsolve to calculate the full four- and six-port admittance
matrices of the [metal assembly](launch.py) in air. With currents
into the assembly, $S=(I+50Y)^{-1}(I-50Y)$. Take its transmission
block $H$ from source to receiver. Our [protocol](protocol.md)
fixes the board dimensions, taper approximation, assumed slot
bridges, wire representation and 11 frequencies. This is an open
test. We knew the published measurements and the earlier replay.

For received waves $y_1,y_2$ form $c=(y_1+y_2)/\sqrt2$ and
$d=(y_1-y_2)/\sqrt2$. Compare their complex ratio $c/d$ and the
fraction of **received pair power** in common mode,
$|c|^2/(|c|^2+|d|^2)$. Both cancel an overall complex gain or delay.
Power at any third output is excluded.

We synthesize $c/d$ and the power fraction from **separate analyzer
connections**. Even the [reflection at the same driven port](../reconstruction/launch.md#does-the-same-port-reflect-the-same-wave)
can differ when the receiver is reconnected. A changing fixture can
affect the small difference between nominally cancelling signals.
The levels below use a sparse subset of the [102-point replay](../modes/README.md),
so their medians differ.

| Wires | Source phase error | Predicted median | Measured forward | Reciprocal estimate |
|---|---:|---:|---:|---:|
| Two | 0° | zero common power | −46.13 dB | −46.98 dB |
| Two | −2° | −40.80 dB | −38.58 dB | −39.10 dB |
| Two | +2° | −40.80 dB | −38.72 dB | −37.11 dB |
| Three | 0° | −38.24 dB | −33.19 dB | −34.41 dB |
| Three | −2° | −33.69 dB | −30.96 dB | −31.15 dB |
| Three | +2° | −35.76 dB | −35.80 dB | −36.92 dB |

![Common power fraction with the third wire connected. The air model misses the measured 984 MHz result by almost 24 dB.](fraction.svg)

The source offsets are synthetic sensitivity tests. With the nominal
balanced drive, symmetry forces zero conversion in the two-wire model.
With a third wire the prediction misses the forward estimate by
**10.31 dB mean absolute difference** at matched frequencies (maximum
23.78 dB). For the reciprocal estimate those numbers are 9.54 and
22.87 dB. Even the direction of the difference changes. At 330.31 MHz
we predict −48.24 dB against −30.39 dB forward. At 984.38 MHz we
predict −23.24 dB against −47.02 dB.

Refining the three-wire mesh at 50, 517.19 and 984.38 MHz moves
individual $H$ entries by up to 0.0641, $c/d$ by 0.00542 and the
common fraction by 0.77 dB. Keeping the original mesh and increasing
the integration orders from 10 and 6 to 14 and 7 moves these same
quantities by less than $4.4\times10^{-7}$, $10^{-7}$ and 0.000012 dB.
Across all three sets of runs the S matrices are reciprocal to within
$10^{-12}$ and mirror symmetric between ends to within $4\times10^{-10}$.
No singular value exceeds unity by more than $10^{-8}$. At these three
frequencies the gap between measured and predicted common fraction
exceeds either numerical change.

### Does accounting for the board material help?

After the air calculation we tested an [isolated coplanar waveguide
approximation](protocol.md#a-separate-check-after-seeing-the-air-model)
to the FR4 loading. At each port [board.py](board.py) replaces
the first half, or all, of the air taper by the equivalent loaded
taper and solves again for the waves incident on all the matched
ports. No measured response sets the phase or impedance. Here are
mean absolute errors against the forward measurements, averaging
each complex difference **after** taking its magnitude.

| Board treatment | $H$, two wires | $H$, three wires | $d$, three wires | $c/d$, three wires | Common fraction, three wires |
|---|---:|---:|---:|---:|---:|
| Air | 0.492 | 0.367 | 0.938 | 0.0295 | 10.31 dB |
| Half taper | 0.304 | 0.220 | 0.564 | 0.0276 | 10.18 dB |
| Full taper | 0.175 | 0.133 | 0.309 | 0.0285 | 11.12 dB |

Predicting **zero** conversion gives a smaller mean absolute error
in $c/d$ than any of these three calculations (0.0234 forward,
0.0240 reciprocal). Including the substrate improves transmission
under both estimates. It does little for imbalance. Doubling the
number of transmission-line slices from 128 to 256 changes an S
entry by at most 0.000046. That checks the approximation's
discretization. It cannot check the assumption that each board
can be replaced in isolation. Treat the outer part of the taper
with particular caution as the returns narrow and the slot widens.

The experiment leaves the precise taper, drive connections, alignment,
support and cable coupling uncertain. A useful repeat would record
the full multiport response and the complex currents on **each**
wire at known cuts. This comparison supplies no accuracy estimate
for the common current on an antenna's ladder line.

## Voltage and current at the same plane

The [1962 dipole comparison](../../../experiments/lab/bench/README.md)
missed four of five reflection targets using currents on the two
vertical legs. Keep all dimensions, the original reading convention
and the original measurements. Test the choice of observable by
solving those same tubes with Antsolve and [reading the fields](terminal.py).

* At 61 heights from 90 to 360 mm below the arms, orient both
  ring-integrated currents upward. Fit their half difference to
  $I=A e^{-jkz}+B e^{+jkz}$, with $z=0$ through the arm axes.
  The voltage reflection there is $-B/A$.
* At every fifth height, integrate $-E_x$ from the inner surface
  of the left conductor to the inner surface of the right across
  the 6.34 mm air gap. Fit the same two exponentials to that path
  voltage. Take the reflected coefficient divided by the incident
  coefficient directly. This needs no assumed line impedance.
* At those 13 cuts also separate forward and backward waves as
  $V+Z_c I$ and $V-Z_c I$ using the published $Z_c=1/(6.33\,\mathrm{mS})$.
  Remove their propagation phases and take the ratio of the summed
  backward waves to the summed forward waves.

**All three readings miss four of five chart centers** at the original
0.05 threshold in complex reflection. The table shows absolute
differences. The [reading intervals](../../../experiments/lab/bench/README.md#results)
matter near that threshold.

| $\beta h$ | Current | Voltage | Joint |
|---:|---:|---:|---:|
| 1.0 | 0.1191 | 0.1314 | 0.1237 |
| 1.5 | 0.0409 | 0.0583 | 0.0489 |
| 2.0 | 0.1074 | 0.0958 | 0.1003 |
| 2.5 | 0.0892 | 0.0739 | 0.0802 |
| 3.0 | 0.0649 | 0.0496 | 0.0565 |
| RMS | 0.0890 | 0.0869 | 0.0865 |

The [results](terminal.csv) use three readings of the same solution.
The path voltage is meaningful for a near-TEM line. In a radiating
field a different path can change this integral. In the nominal
models, changing from 61 to 13 current samples moves reflection
by at most 0.00056. Changing from 8 to 16 Gauss points across the
gap moves the field estimate by under 0.00005. The voltage estimate
moves by up to 0.028 from the current estimate. The ratio of incident
voltage and current has real part 157.16–157.63 Ω, close to the
published 157.98 Ω. This checks the scale and orientation of both
measurements. The error persists. [A wider-spaced image line](image-line.md)
gave six misses on seven reserved rows of tabulated impedances.
There a small change in the reporting plane could account for the
phase errors. The [relative current peaks](image-line.md#relative-current-peaks)
are a separate test independent of that plane.

## What a probe actually measured on an unbalanced line

In a [1965 receiving experiment](https://ntrs.nasa.gov/citations/19650017797),
Iizuka placed a short electric dipole probe in the symmetry plane of
a two-wire feeder, approximately half a wavelength from its end.
The orientation suppresses pickup of the balanced mode and incident
field. The probe responds to the electric field from charge in the
unbalanced mode. The report gives its output on an arbitrary **power**
scale.

At 600 MHz the [V-antenna in Fig. 4](https://ntrs.nasa.gov/api/citations/19650017797/downloads/19650017797.pdf#page=11)
had a 10° apex, 500 mm arms with 250 Ω loading 125 mm from the tips
and incident angle 152°. Extending a sliding section changed the
total length $\ell$ of antenna and feeder.

| $\ell$ in cm from the text | 113 | 115 | 117 | 119 | 121 | 123 | 125 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Probe power, approximate | 0.71 | 0.60 | 0.73 | 0.80 | 0.91 | 0.98 | 1.00 |

The seven circles in Fig. 4 lie about 0.5 cm left of the tick marks.
Use the [lengths and steps given on p. 5](https://ntrs.nasa.gov/api/citations/19650017797/downloads/19650017797.pdf#page=8).
To check the readings, render PDF page 11 at 155 dpi. The rows of
the marker centers from the top are approximately 625, 768, 603,
509, 359, 273 and 242. The 1.0 and 0.6 ticks are near rows 241 and
766. One marker radius is about 0.006 on this scale.

A 10 cm extension from 115 cm to 125 cm raised this reading by roughly
two thirds. This is evidence for the importance of the **rest of the
feed system**. Reconstructing it would require the spacing and positions
of the shorts, balun, probe, supports and their coupling. The data give
neither a calibrated current on the metal nor the ratio of common to
differential current.

## Reproduce

From a checkout, replay the recorded numbers offline and check the
conventions with

~~~sh
python -m research.validation.transitions.compare
python -m research.validation.transitions.board
python -m unittest research.validation.transitions.test_controls tests.joint.test_feeder
~~~

To redraw the [three-wire figure](fraction.svg), run
`python -m research.validation.transitions.figure`.
To verify against the original files use the [Cambridge download
instructions](../modes/README.md#reproduce), then run
`python -m research.validation.transitions.compare --originals .build/cambridge-modes`.
To solve again, write to a fresh directory. The [nominal](nominal.csv),
[mesh](mesh.csv) and [higher order](order.csv) files contain whole
S matrices in linear units.

~~~sh
out=$(mktemp -d)
for control in nominal mesh order
do
    python -m research.validation.transitions.launch "$out/$control.csv" --control "$control"
done
python -m research.validation.transitions.terminal "$out/terminal.csv"
python -m research.validation.transitions.compare --predictions "$out"
~~~

## Data credit

[Measurements](measurements.csv) adapted from Tobias Schaich,
Daniel Molnar, Anas Al Rawi and Mike Payne,
[Cambridge CAM.65674](https://doi.org/10.17863/CAM.65674),
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
We selected indices 0, 10, …, 100, converted the S₂₁ and S₁₂ paths
from dB and degrees to complex linear values and put receivers in
rows. Each reverse measurement estimates the same transmission
path by reciprocity. The combinations of drives, model and scores
are ours.
