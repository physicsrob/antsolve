# Did another solver miss the coated dipole in the same way?

**Yes. The published NEC-4.2 curves also put resonance low and predict
too much negative susceptance above it.** The second effect is easier to
see in the data. In [Stearns, QEX Nov/Dec 2024, Figs. 4–5](https://www.fars.k6ya.org/docs/Stearns_K6OIK-Insulated_Wire_Models_Part_1_Lossless_Insulations-QEX-Nov_Dec_2024.pdf#page=9),
the black dashes are NEC-4.2 IS and the green line is K6OIK's equivalent
wire in the same engine. They overlap at this resolution. Blue dots show
the Ohio State measurements. Stearns describes good overall agreement.
The local discrepancies survive a closer reading.

| Near $L/\lambda_0$ | [QEX calculated B](landmarks.csv) | QEX blue B | [Nominal sheet B](../delta/base.csv) |
|---:|---:|---:|---:|
| 0.44 | −6.4 mS | −3.5 mS | −6.0 mS |
| 0.46 | −6.0 mS | −4.8 mS | −6.1 mS |

The sheet values are saved samples at 0.44 and 0.46. The QEX readings
are within 0.002 of those abscissas. The plot allowances are about
±0.005 horizontally and ±0.2 mS vertically. To check the sign even
where the curve is steep, we looked three native pixels either side of
each blue point, combining both horizontal allowances. The closest
visible calculated stroke below either marker was still nearly eight
pixels away vertically, against a combined allowance of three.

The sheet peak conductance is 17.3 mS. Fig. 4 shows about 16.9 mS
calculated and 15.6 mS at the highest clearly visible blue sample.
Sampling and overlapping symbols limit the comparison of peaks.

## How far apart are the zeros?

Take the first descending zero of $B$ in $Y=G+jB$. The ranges cover
reading the graphs only. The sheet result comes from the saved sweep.

| Source | Calculation | OSU points |
|---|---:|---:|
| [Nominal sheet](../delta/crossings.csv) | 0.4226 | |
| [Stearns Fig. 5](landmarks.csv) | ≈0.420 (0.415–0.425) | ≈0.431 (0.426–0.436) |
| [Burke Fig. 14](../fixture/burke.csv) | NEC ≈0.42 in text | ≈0.430 (0.423–0.436) |
| [Jiao et al. Fig. 7](../fixture/jiao.csv) | [Time domain ≈0.432 (0.429–0.435)](../fixture/trace.csv) | ≈0.437 (0.434–0.440) |

The QEX calculated zero and the near-zero dot are only four pixels
apart. Allowing two pixels per feature could erase that distinction.
The sharp drop also explains how a seemingly small horizontal offset
can produce a large vertical error. Near 0.421 in Fig. 5, a blue dot
sits at about +5 mS while the calculated curves pass through zero.
The QEX measurement positions more closely resemble Burke's rendering.
The [earlier plot audit](../fixture/) traces the evidence to the same
experiment. Three renderings cannot establish repeatability.

[Stearns Table D](https://www.fars.k6ya.org/docs/Stearns_K6OIK-Insulated_Wire_Models_Part_1_Lossless_Insulations-QEX-Nov_Dec_2024.pdf#page=8)
specifies 8 inches, copper, $L/a=640$, $b/a=5.84$, and dielectric constant
2.3. The [nominal sheet](../delta/) uses the slightly different dimensions
in [Jiao, Jin and Shang](https://engineering.purdue.edu/~djiao/publications/RadioSci_characteristics.pdf#page=6),
PEC and a 2 mm impressed span. Substituting Burke's radius ratios moves
the computed zero by only 0.00005. Feed geometry, jacket ends and the
measurement reference plane remain uncertain.

## What else can we infer?

* [Burke 1989, §4.4 and Fig. 14](https://archive.org/download/DTIC_ADA215345/DTIC_ADA215345.pdf#page=52)
  marks **NEC with crosses**. The solid line is Richmond and Newman's
  calculation. It crosses zero around 0.424 and reaches about −6.7 mS.
  The sparse NEC crosses do not pin down a precise zero. One is at
  (0.427, −1.3 mS), another at (0.476, −5.6 mS). The latter is close in
  horizontal position to a measured dot at (0.478, −4.4 mS). The NEC
  reading allowances are about ±0.008 and ±0.13 mS. The two marks
  support the high-side trend at nearby frequencies.
* The [2001 time-domain curve](../fixture/trace.csv) crosses closer to
  the measured zero. At 0.4666 it gives −5.88 mS, while the nearby
  [measured star](../fixture/jiao.csv) at 0.4657 gives −4.87 mS.
  Each reading carries about ±0.0025 horizontally and ±0.10 mS
  vertically. The high-side discrepancy appears here too.
* The QEX square loop in Figs. 6–7 also shows a pronounced trough, about
  −2.9 mS calculated and −1.3 mS at a low blue point. Its calculated
  conductance peaks near perimeter/wavelength 0.97 at 9 mS. A high
  blue point is near 0.93 at 7.9 mS. The central $B$ zero estimates
  are 0.980 calculated and 0.972 measured, with overlapping reading
  ranges. This gives no support for applying one frequency correction
  across both antennas.

The high-side readings give a second test for any proposed explanation
of the dipole. Check both sides after matching the zero. Agreement on
the direction of the miss leaves its cause open. These figures cannot
distinguish a shared modeling assumption from a fixture or data problem.

## Reproduce the readings

[The table](landmarks.csv) records selected coordinates, including extra
digits for replay. Pixel centers count from zero at top left. Each QEX
panel is a 336 × 252 JPEG embedded on PDF page 9. Fit each axis to its
visible grid. Add the maximum tick residual to 1.5 pixels per coordinate,
an allowance based on the stroke and symbol widths. Use the
[existing interpolation](../fixture/check.py) for the blue zero and its
range. For AGARD we use the [scan calibration](../fixture/read_plots.py)
with local origins (490,440) for G and (1280,440) for B and allow three
pixels on the calculated marks. These are reading allowances, with no
statistical or laboratory uncertainty attached.

[The optional pixel check](pixels.py) varies aperture and blue threshold
for markers. It fits a line through column centroids on the steep
descending branch with three row windows and four intensity and colour
masks. QEX Fig. 5 gives columns 185.0–185.5 against a blue center around
189.3. The code also checks AGARD crosses against the isolated legend
symbol. No original image or solver run is required for the first command.

```sh
python -m experiments.lab.independent.study
mkdir -p .build/graphs
pdfimages -f 9 -l 9 stearns.pdf .build/graphs/q
pdfimages -f 53 -l 53 agard.pdf .build/graphs/agard
python -m experiments.lab.independent.study --scans .build/graphs
```

The optional files are the PDFs linked above. SHA-256 for stearns.pdf is
`caabef9b4ca306f431dc5c5ffa56f2e70f0ac80d06f1279f2bd948d4b3dba3aa`
and for agard.pdf is
`835c03112ac66aa5a27090878d16d2fd63a69929e204f00429f143f608b679b5`.
