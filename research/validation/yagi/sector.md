# How well do we predict the strongest rear lobe?

For the three-element Yagi, Antsolve predicts about **7 dB more
rejection** than the plot shows. For the five-element one it predicts
about **2 dB less** in the H plane. Looking at the whole rear half
of the pattern leaves the ranking of those two antennas reversed.
On the four longer booms the largest difference in this cut is about
**1.4 dB**.

![The largest gaps between the H-plane measurements and predictions occur on the two shortest booms.](../../../docs/figures/yagi-sector.svg)

Each entry below is the forward level minus the **strongest** level
in that plane's rear half, in dB. We show a decimal place to make it
easy to check the arithmetic. We can only read the plots to about
half a dB. The last column gives the modeled H-plane peak's angular
distance from directly behind. A peak at 90° is on the sector boundary.

| Elements | NBS E | Antsolve E | NBS H | Antsolve H | H peak offset |
|---:|---:|---:|---:|---:|---:|
| 3  | 8.2  | 14.9 | 8.2  | 14.9 | 2° |
| 5  | 14.8 | 14.2 | 13.6 | 11.5 | 90° |
| 6  | 18.3 | 17.9 | 14.1 | 14.6 | 48° |
| 12 | 19.9 | 21.1 | 16.8 | 17.8 | 39° |
| 17 | 21.1 | 21.6 | 18.9 | 18.3 | 82° |
| 15 | 20.1 | 19.4 | 18.9 | 17.5 | 28° |

On the 12-element Yagi in Fig. 17, one side of the dashed trace is
about 21 dB down, the other about 17 dB down. Averaging the two or
assuming symmetry would answer a different question. The model
predicts a strong lobe 39° off the back. Looking only at 180° would
give about 21.1 dB of rejection instead of 17.8 dB.

The apparent distinction between the shorter and longer antennas
emerged after comparison. These are six arrays from one report,
measured at one frequency. All six models share the folded driver
assumption and the [wire spacing warning](README.md#is-the-reversal-sensitive-to-the-mesh-or-driver).
They cannot give an accuracy bound for another design or a band sweep.

## Measurement and comparison plan

The [14-element example](../../../examples/yagi_rejection.py) uses the
strongest lobe anywhere from 90° to 270° relative to gain along the
boom. The rods stand vertically, so its horizontal cut is the **H
plane**, perpendicular to the rods. NBS ran the rods horizontally.
Its [Section 3.6](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=16)
identifies the H plane as the dashed, vertical cut and the E plane as
the solid, horizontal cut. The measurement site and ground retain their
physical orientation. Rotating a free-space model to match a pattern
cut cannot reproduce the effect of the site.

For all six nominal NBS reconstructions at 400 MHz, retain **both**
planes, both sides of each cut and both sector boundaries. Read the
highest point on each rear side of each published trace. Compare the
stronger of the two with the model's strongest total power response
relative to straight ahead on a 1° grid. Check 0.25° spacing and
co-polar gain separately. The reported quantity is positive rejection
in dB. Use the same array geometries, with no tuning or corrections.
This cross-check follows the [two short arrays](README.md). We knew
the forward gains, the short-array front-to-back results and the
appearance of the curves before choosing it.

## How to check the readings

[Figures 14](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=22),
[15 and 16](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=23),
[17 and 18](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=24)
and [19](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=25)
come from the [NIST scan](../documents.csv). Use Poppler's `pdftoppm`
(we used 24.02.0).

~~~sh
pdftoppm -gray -r 180 -png -f 22 -l 25 nbstechnicalnote688.pdf tn
~~~

[peaks.csv](peaks.csv) records column and row in pixels from the
top left. `left` and `right` are the ±180° grid lines. Interpolate the
0 and −20 dB grid rows linearly from the left and right edges at the
selected column. `H_lx,H_ly` give the highest dashed point on the left
rear quarter, and likewise for the other three picks. In Fig. 15 check
the ±90° endpoints where the curve is sloping. Where the two curves
meet, the last fraction of a dB is hard to distinguish.

Allow roughly 0.5 dB either way in reading a peak, about five pixels,
and round the comparison accordingly. This is a visual allowance.
NBS does not give an uncertainty for the pattern levels. Near ties,
differences between the two sides and the effects of the test setup
limit what the plots can tell us.

## How to check the calculation

In the [NBS decks](../../../benchmarks/nbs/free/), +x is forward and
the elements run along y. [sector.py](sector.py) changes only the
pattern requests. The E cut holds θ at 90° and varies φ from 90° to
270°. The H cut holds φ at 180° and varies θ from 0° to 180°. The
cuts meet at −x. Both use the gain at +x for the forward level. We
check that against the [original gain comparison](../../../compatibility/validation/evidence/nbs.csv)
on all six arrays and check that the two cuts agree at −x.

The [stored results](sector.csv) include two controls. Going from 1°
to 0.25° changed the largest lobe's level by at most 0.012 dB across
the twelve cuts. Using just the φ component in place of total gain
on the 1° grid changed the ratio by at most 0.13 dB. This component
is parallel to the elements at boresight and follows the co-polar
direction on each principal cut.

From the full checkout, the first command prints the predicted CSV.
The second checks the saved comparison and the figure offline.
Use `--write` on the second command to regenerate the figure.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m research.validation.yagi.sector --solve
python -S -m research.validation.yagi.sector
~~~
