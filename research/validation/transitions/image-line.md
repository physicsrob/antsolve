# A balanced feed with a wider spacing

**Six of seven reserved predictions missed** the target of 0.05 in
complex reflection. The errors were mostly in phase. Even the arm
and feeder current peaks, which need no choice of reporting plane,
differ appreciably from the measured curves at some lengths.

The [model](angelakos.py) and protocol were fixed at `bab8320`.
We recorded [all 17 predictions](angelakos.csv) at `3d17710` before
opening the seven reserved rows of [Table 34.4](https://chchhamradio.org.nz/wp-content/uploads/2021/11/the-theory-of-linear-anntenna-ronold-w-p-king-harvard-university-press-1956.pdf#page=232)
and reading the four current plots. The first row was visible
when reading the headings, so we exclude it from the score.

## Reflection at the arm axes

Use the [measured full-line impedance](impedances.csv) in ohms.
The open circles on the [Smith chart in Fig. 34.7b](https://chchhamradio.org.nz/wp-content/uploads/2021/11/the-theory-of-linear-anntenna-ronold-w-p-king-harvard-university-press-1956.pdf#page=229)
help confirm the signs of the reactances, particularly the faint
minus at 4 rad.

| $kh$ (rad) | Measured | Antsolve | Absolute error in $\\Gamma$ |
|---:|---:|---:|---:|
| 2.2 (open) | 293 + j181 | 269 + j189 | 0.0382 |
| 2.6 | 625 + j172 | 574 + j241 | 0.0520 |
| 3.0 | 754 − j327 | 886 − j151 | 0.0834 |
| $\\pi$ | 646 − j452 | 823 − j362 | 0.0800 |
| 3.3 | 517 − j517 | 653 − j508 | 0.0649 |
| 3.5 | 334 − j504 | 427 − j537 | 0.0682 |
| 3.8 | 183 − j396 | 216 − j427 | 0.0571 |
| 4.0 | 134 − j310 | 148 − j332 | 0.0489 |

On the seven reserved rows RMS error was **0.0661** and the maximum
was **0.0834**. Coarsening the axial mesh or increasing the angular
cutoff moved the complex reflection by at most 0.00226 and 0.000012,
respectively, at the three control lengths. At $\\pi$ the longer line
moved it by 0.0091, the tighter bend by 0.0087 and the wider bend
by 0.0241. Changing the sampling window moved it by at most 0.0051
over all runs. The current fit residual never exceeded 0.62%.
Both the common-to-differential current norm ratio and relative
power imbalance remained below $10^{-12}$.

### Could a displaced reporting plane account for this?

After scoring we checked all possible reference planes on a lossless
line. The largest difference in **magnitude** on the seven reserved
rows is only 0.0056. To test phase too, let $a$ be the predicted
reflection and $b$ the measured one. Moving the plane a distance $s$
toward the source gives $a e^{-2jks}$. The condition for a difference
of at most 0.05 is

$$
\\cos(\\arg(a/b)-2ks) \\ge
\\frac{|a|^2+|b|^2-0.05^2}{2|a||b|}.
$$

Intersecting the allowed intervals over all seven lengths gives
**1.73 to 4.57 mm toward the source**, modulo half a wavelength.
The open row also admits this interval. Moving one wire radius
toward the source would reduce the peak error on the seven reserved
rows to 0.0221. The same shift in the other direction would increase
it to 0.1447.
[King, p. 142](https://chchhamradio.org.nz/wp-content/uploads/2021/11/the-theory-of-linear-anntenna-ronold-w-p-king-harvard-university-press-1956.pdf#page=160)
describes measuring the line to the arm axis, supporting the original
plane. The interval describes phase sensitivity. It gives no evidence
that a particular plane shift occurred. The original errors stand.
For the [narrower Iizuka–King line](../../../experiments/lab/bench/README.md#measure-the-model-at-the-same-end-of-the-line)
even the reflection magnitudes differ by more than 0.05 on several
central readings.

## Relative current peaks

Read the solid traces labeled $I$ on the arm and the line. Divide
the arm peak by the largest line peak. The measured quantity comes
from a loop probe on the slotted conductors. The model uses the
ring integral of metal current on smooth tubes. This secondary
comparison is independent of the impedance reporting plane.

| $kh$ (rad) | Figure | Read ratio | Reading range | Predicted |
|---:|---|---:|---:|---:|
| 2.2 | 26.19 | 0.812 | 0.776–0.885 | 0.776 |
| $\\pi$ | 26.20 | 0.546 | 0.515–0.585 | 0.492 |
| 3.5 | 26.21a | 0.448 | 0.420–0.503 | 0.499 |
| 4.0 | 26.22 | 0.655 | 0.630–0.702 | 0.608 |

For the [plot readings](peaks.csv), render PDF pages 155–157 at 296
dpi. Positions are pixels from the top left. Subtract the row of
each peak from the row for zero amplitude. The two successive line
peaks differ. Allow either height, and vary each height by five
pixels (one PDF point at the trace and about one pixel at zero).
These choices describe reading sensitivity only. The first case
is at the edge of that range. At $\\pi$ and 4 rad the predicted
ratio falls clearly below it. Doubling the sampling density on
the simulated arm changed the ratio by less than 0.00001.

## Reproduce

The [offline replay](image_score.py) uses Python alone. To run
the Antsolve predictions again supply a fresh CSV path.

~~~sh
python -m research.validation.transitions.image_score
python -m research.validation.transitions.angelakos run.csv
python -m research.validation.transitions.image_score --predictions run.csv
~~~

## Protocol before solving

D. Angelakos used a single wire above a conducting image plane to
study a balanced two-wire feed. The plane separates instruments and
operator from the antenna. It enforces symmetry in the ideal image
problem. This tests the **differential** response and the turn between
feeder and arm. An actual unequal pair and its common mode require
a different experiment.

Use R. W. P. King, [*The Theory of Linear Antennas* (1956)](https://doi.org/10.4159/harvard.9780674182189),
pp. 131, 135–139, 209, 214 and 219. Page numbers in the
[scan](https://chchhamradio.org.nz/wp-content/uploads/2021/11/the-theory-of-linear-anntenna-ronold-w-p-king-harvard-university-press-1956.pdf#page=153)
are higher by 18. SHA-256 for that file is
`3abead1db196c08c1f8c6dafed2a7fd7e480912647302f61c9da17d49dfef055`.
Use the straightened line with **foam supports** and the measured
apparent impedance of the antenna as an end load in Table 34.4.
Exclude the separate stub-supported antenna, the theoretical columns
and the related center-loaded line.

Prior information includes the dimensions, plots described in text,
a [later comparison by Surutka and Veličković (1976), Fig. 3](https://www.worldradiohistory.com/UK/British-Institution-of-Radio-Engineers/1976/TREE-1976-03.pdf#page=27)
describing good agreement with a two-wire calculation and the range
of the admittance curves. Reading the table headings exposed OCR of
the first row, $kh=2.2$. Report that row separately, then score all
seven remaining rows together. Record predictions and variations
before opening the full table or reading the current plots.

### Geometry and observation

* Use 750 MHz and the stated 400 mm wavelength to set the tip reach
  $h$ from the image plane. Use all eight $kh$ in Table 34.4, from 2.2
  to 4 rad. The radius is 3.17 mm. Use the 9.8 mm center height above
  the plane on p. 136, giving 19.6 mm wire spacing in the full model.
  Treat the image as exact. Omit probe slots, supports, conductor loss,
  the finite plane and laboratory.
* Use the [same bend and tip conventions](../../../experiments/lab/bench/protocol.md#apparatus-and-idealizations)
  as for the narrower Iizuka–King pair. Fix the 1 V bridge at 1.25
  wavelengths below the arm axes. This approximates the source end.
  Fit two current waves to 61 cuts over 0.25–1.00 wavelength from the
  arms. Use the solver wavenumber and refer the voltage reflection
  $\Gamma$ to the arm axes. Compare with $(Z-Z_c)/(Z+Z_c)$ using
  the published full-line $Z_c=215.4$ Ω. Report each absolute complex
  difference, RMS, maximum and count above 0.05 as in the earlier study.
* Change axial resolution and angular cutoff separately at $kh=2.2$,
  $\pi$, 4. At $\pi$ change the upper turn radius from $1.5a$ to $1.1a$
  and $2.5a$, and separately extend the line by 100 mm. Check power
  balance, common current, wave residual and fits over the first
  and last 41 cuts.
* As a secondary check, compare the largest arm current to the
  largest feeder current where the **solid** curves in Figs. 26.19,
  26.20, 26.21a and 26.22 can be identified. Use the maximum over
  the straight part of the arm divided by the sum of fitted wave
  magnitudes on the line. This removes the unknown overall scale.
  Keep the plot-reading limits separate from the impedance test.
