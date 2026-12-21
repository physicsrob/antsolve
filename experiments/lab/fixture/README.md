# What did Ohio State measure on the insulated dipole?

**Treat the plots as different readings of one experiment.** The apparent
resonance differs by about 11 MHz between two published graphs.
The original instrument readings and reference plane remain unverified.
Use these curves to challenge a prediction across resonance. They cannot
establish one-percent accuracy for a specified physical feed.

A [subsequent search](../paper/README.md) found the 1982 paper by
Peters and Richmond. Its Figures 8 and 9 print the dimensions in inches
alongside 40 measurement symbols. Use that earlier account as the
primary geometric reference and keep the later readings below separate.

## The crossing depends on the plot

Each row below uses its own axis calibration. We read input admittance
$Y=G+jB$ in millisiemens (Jiao's mmhos) and $x=L/\lambda_0$, with $L$ the
full length. For the 203.2 mm reconstruction, $f=x c_0/L$. Positive $B$
is on the low-frequency side. Resonance here means the first descending
zero of $B$, which need not coincide with peak $G$.

| Source and data | $x$ at zero | Graph reading range | MHz for 203.2 mm |
|---|---:|---:|---:|
| [Burke 1989, OSU dots](burke.csv) | 0.42975 | 0.42333–0.43635 | 634.0 |
| [Miller and Burke 1991, reprint](miller_burke.csv) | 0.42969 | 0.42292–0.43657 | 633.9 |
| [Jiao et al. 2001, measured stars](jiao.csv) | 0.43707 | 0.43446–0.43975 | 644.8 |
| [Jiao et al., numerical time-domain curve](trace.csv) | 0.43217 | 0.42945–0.43490 | 637.6 |

The digits support replay of the interpolation. The ranges describe graph
reading alone. Burke's and Jiao's ranges overlap. They omit
lab uncertainty, transcription before publication and curvature between
samples. No error distribution is known.

The difference is visible *before* interpolation. In Burke the three dots
near +5, 0 and −3.6 mS occur at 0.4221, 0.4297 and 0.4431. In Jiao the
corresponding stars occur at 0.4292, 0.4372 and 0.4482. Thus at 0.429
one plot suggests a nearly resonant antenna and the other still shows
about +5 mS. The graph alone cannot say which abscissas were in the log.
The [previous reading of Jiao](../../physics/jacket/jiao.csv) is repeatable.
All 12 measured markers agree within 0.00136 in $x$ and 0.053 mS.

## What belongs in a model

| Description | Full length | Metal radius $a$ | Jacket radius $b$ | Relative permittivity |
|---|---:|---:|---:|---:|
| [Jiao, Jin and Shang, Fig. 7 and p. 7](https://engineering.purdue.edu/~djiao/publications/RadioSci_characteristics.pdf#page=6) | 203.2 mm | 0.315 mm | 1.850 mm | 2.3 |
| [Burke, Fig. 14](https://archive.org/download/DTIC_ADA215345/DTIC_ADA215345.pdf#page=53) scaled to 8 inches | 203.2 mm | 0.3175 mm | 1.8542 mm | 2.3 |

Jiao gives **diameters** of 0.063 and 0.370 cm. Burke specifies an antenna
in air with $L/a=640$, $b/a=5.84$ and zero sheath conductivity. The
absolute length in the second row comes from the 8-inch description in
[Stearns, Table D and Example 2](https://www.fars.k6ya.org/docs/Stearns_K6OIK-Insulated_Wire_Models_Part_1_Lossless_Insulations-QEX-Nov_Dec_2024.pdf#page=8).
Keep the two dimension sets separate. Neither gives measured tolerances
or the complex permittivity of a sample of the actual insulation.

The distinction between **radiator stock and feed** matters. Stearns
describes copper covered by the dielectric left on RG-59 after the braid
and outer jacket were removed. He assumes zero loss tangent. This gives
no cable impedance or calibration plane for the instrument. His roughly
600 MHz entry is a coarse description. The blue data in Fig. 5 approach
zero near $x=0.43$.

[Jiao, p. 5](https://engineering.purdue.edu/~djiao/publications/RadioSci_characteristics.pdf#page=5)
gives a magnetic-current drive over a span $L/20$ on a continuous conductor
for the first, **bare** numerical dipole. Page 7 reuses the Gaussian pulse
form in equation (18) for the coated dipole. It does not specify the same
span. The flanking coax-fed monopole cases describe other antennas.
A balanced source, physical gap, contact geometry, exposed end lengths,
fixture, de-embedding and uncertainty of the OSU measurements remain
unverified. Label any choices for these as model assumptions.

## Evidence chain

* [Richmond and Newman, 1976](https://doi.org/10.1029/RS011i001p00013)
  is the source cited for the measured data. The [NASA record](https://ntrs.nasa.gov/citations/19760038321)
  and [1974 OSU conference abstract](https://usncursi.org/archive/PDFs/1974-06-10.pdf#page=57)
  establish the authors, method and measurement context. We could not
  inspect the full 1976 article. [Richmond's earlier NASA CR-2396](https://ntrs.nasa.gov/citations/19740013743)
  describes its own Figs. 10–11 as numerical examples without experimental
  confirmation. Those curves have a different coating ratio.
* [Burke, AGARD LS-165 §4.4, pp. 3-14–3-15](https://archive.org/download/DTIC_ADA215345/DTIC_ADA215345.pdf#page=52)
  was the earliest plot found in this first search. His reference 19 on p. 3-24 is
  Richmond and Newman. Solid dots denote OSU measurements, crosses the NEC
  calculation, and a line the earlier calculation. His stated shift from
  about 0.47 to 0.42 concerns computed resonant length. The [1988 report
  UCID-21301](https://www.osti.gov/biblio/5127641) was available to us
  as a catalogue record only.
* [Miller and Burke, Fig. 10](https://www.osti.gov/servlets/purl/6257171#page=62)
  reproduces Fig. 14 including its original reference number. Follow
  citation 8 in the caption back to Burke's 1989 lecture to resolve it.
  Across 24 common dots, independent readings differ by at most 0.00209
  in $x$ and 0.076 mS.
* [Haviland, Communications Quarterly, Winter 1993, p. 79](https://electronicsandbooks.com/edt/manual/Magazine/C/Communications%20Quarterly/1993/Winter%201993.pdf#page=81)
  assumes stripped RG-59/U with 0.025 and 0.146 inch diameters in a
  worked example. He reports 0.425 for both calculated and measured
  resonance, citing Richmond and Newman. Treat that as a secondary
  reading. Jiao and Stearns also reuse older measurements.

## How to test a prediction

Specify geometry and feed before comparison. Evaluate $G$ and $B$ at their
own plotted abscissas. The plots supply no table of paired
frequencies. Combining the nearest dots into a complex impedance would
silently impose one. Compare the predicted range over each $x\pm dx$
with the observed ordinate $y\pm dy$. On the steep side of Jiao's zero,
a shift of 0.00247 in $x$ corresponds to about 1.6 mS on the local secant,
much larger than the 0.096 mS vertical allowance. Check the shoulders as
well as resonance. Keep the earlier and later plots as separate readings
of the same evidence.

For a decisive physical test, obtain the original paired sweep and
fixture record or measure a bare and a coated pair with the same
calibrated feed. Record the reference plane, gaps, jacket terminations,
material properties and repeatability after remounting.

## Replay

[read_plots.py](read_plots.py) records manual marker centres in native scan
pixels and fits linear scales to visible ticks after removing scan tilt.
Near the peak we omit an unresolved pair of stars and a possible dot on a
cross. A template check against each scan finds the best local match within
1 pixel of the Jiao centres, 2 for Burke and 3 for Miller and Burke.
The CSV allowances include the largest tick residual, 2 pixels per
coordinate (4 on the skewed 1991 scan) and rounding. [check.py](check.py)
linearly interpolates the local descending branch at $B=0$ and at
$B=\pm dy$, extending the outer bounds by $dx$.

From the project root, the committed tables and comparisons need only Python.

```sh
python3 -m experiments.lab.fixture.read_plots
python3 -m experiments.lab.fixture.check
```

To check the original ink, save the three linked PDFs under the names below.
Use the scans without resampling. Add `--write` to regenerate the CSVs.

```sh
mkdir -p .build/fixture
pdfimages -f 53 -l 53 agard.pdf .build/fixture/agard
pdfimages -f 62 -l 62 6257171.pdf .build/fixture/6257171
pdfimages -f 6 -l 6 jiao.pdf .build/fixture/jiao
python3 -m experiments.lab.fixture.read_plots --scans .build/fixture
```

| Input | Native pixels | SHA-256 of PDF |
|---|---:|---|
| agard.pdf | 2560×3328 | `835c03112ac66aa5a27090878d16d2fd63a69929e204f00429f143f608b679b5` |
| 6257171.pdf | 3520×4488 | `67127f96fc9dac8e9ba0e36de203688b8ffc0a4d9c3345772a2068f2f2b785f5` |
| jiao.pdf | 2305×3079 | `50bab1138f2d1f443ab08fad0620bb1a382052e42fbdad343f5a5ccd71788aae` |
