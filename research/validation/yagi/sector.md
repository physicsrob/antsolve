# How well do we predict the strongest rear lobe?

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
