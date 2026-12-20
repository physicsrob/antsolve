# What can we read from the published cube plot?

**The resistance discrepancy near the peak survives a generous allowance
for reading the graph.** At about 266 MHz the numerical study here gives
$2173-j537$ Ω. The center of the published symbol gives about
$2410-j472$ Ω. The plotted bare dipole is much closer. We can compare the
effect of the block while keeping feed assumptions visible.

The points come from the filled circles for the hybrid method in
[Ilić et al., *IEEE Transactions on Antennas and Propagation*, May 2009, p. 1457, Fig. 6](https://www.engr.colostate.edu/~notaros/Papers/2009_Higher%20order%20hybrid%20FEM-MoM.pdf#page=6)
([DOI](https://doi.org/10.1109/TAP.2009.2016725)). These are calculations.
The dashed line is the dipole in air. The separate continuous curve shows
the authors' pure MoM comparison. No experimental uncertainty was supplied.

## Comparing complex impedances

We use the [sixth-degree wire model](../ilic/README.md) on the finest
available dielectric mesh at each frequency. Each percentage divides the
magnitude of the complex difference by the magnitude of the plotted
impedance. All 11 visible components of the **bare** calculation lie
within the estimated ranges of the dashed trace. Its first resistance
is obscured.

| MHz | Loaded dot (Ω) | Calculated minus dot (Ω) | Relative difference | Last mesh change (Ω) |
| ---: | ---: | ---: | ---: | ---: |
| 147.67 | 98 + j93 | −1 + j4 | 2.91% | 0.24 |
| 196.83 | 301 + j611 | −1 − j20 | 3.01% | 0.85 |
| 255.83 | 2291 + j338 | −143 − j142 | 8.69% | 1.12 |
| 265.67 | 2410 − j472 | −237 − j65 | 10.02% | 2.23 |
| 275.50 | 1973 − j1157 | −229 + j54 | 10.28% | 2.69 |
| 403.33 | 130 − j133 | −2 + j31 | 16.60% | 0.83 |

[Comparison table](comparison.csv) · [Numerical solutions](../ilic/loaded.csv)
· [Graph readings](plot.csv)

## How much can the feed and graph explain?

Compute $\Delta Y=1/Z_{\rm loaded}-1/Z_{\rm bare}$. A fixed parallel
admittance cancels in this difference. Near 265.67 MHz the numerical
conductance change $\Delta G$ is nearly unchanged under the
[five modeled drives](../ilic/README.md#separating-the-drive-and-the-dielectric).
This is an observed property of those models. A [different physical
source](../feed/README.md) can change $\Delta Y$.

The plotted bare line at that frequency gives approximately 2316 to
2439 Ω resistance and 284 to 477 Ω reactance. The intervals include
the line width and an allowance for horizontal position. For the loaded
dot we vary each ordinate by ±9 Ω. A second calculation adds ±0.6 MHz
times the larger absolute secant slope to either adjacent symbol,
separately in each panel. For these rectangles $R>|X|$ and each $X$
has fixed sign. Taking extrema of $1/(R+jX)$ at the corners then
bounds both components over the chosen rectangles. Combine separate
extremes for the loaded and bare cases.

| At 265.67 MHz | ΔG (µS) | ΔB (µS) |
| --- | ---: | ---: |
| Plot, loaded center ±9 Ω | −27.71 to 6.66 | 123.43 to 165.53 |
| Plot, also widen for frequency | −34.86 to 13.87 | 114.33 to 174.93 |
| Finest sixth-degree model | 28.22 | 160.23 |

The calculated susceptance change lies inside both estimates.
The conductance change exceeds even the wider range by about 14 µS.
The slope allowance is an estimate and may miss finer structure. Neither
the rectangles nor the last mesh changes bound the errors of either
method. This leaves a **disagreement between models**. A [locally refined
boundary calculation](../peak/README.md) with the same wire and drive
gives 27.94 µS. A coarse approximation can give a result inside the
wider range even while the corresponding air calculation fails.
A raw complex sweep with the original generator and wire definition
would remove much of the ambiguity.

## Recover the points

[The reader](digitize.py) checks the PDF hash and extracts the 1024 × 1776
embedded bitmap with Poppler. Pixel coordinates refer to the centers
of pixels, starting at zero. The panel frames span 500 MHz horizontally
and 3000 Ω vertically. The algorithm identifies thick dark cores, removes
the insets and legend, then finds the distance-weighted center of each
circle. Thresholds of 35, 95 and 155 on 8-bit luminance move the selected
coordinates by at most 0.38 pixels. One vertical pixel is about 4.35 Ω.

The paper gives 61 frequencies. From marker spacing we infer
$f_n=10+n(590/60)$ MHz. Fitting the detected centers against their
indices gives slopes 9.831 and 9.828 MHz and intercepts 10.120 and
10.120 MHz in the resistance and reactance panels. Respectively 50
and 49 visible markers support the grid, all within 0.45 MHz. We selected
six frequencies spanning the first high-impedance peak and two lower
impedance regions. The dashed-line ranges are **manual readings**
recorded as pixel rows in `AIR_ROWS`, allowing around 1.5 horizontal
pixels and extra width near corners. Reproducing them from those rows
does not independently check their interpretation.

From the checkout root the first command uses only the Python standard
library and verifies the [comparison](compare.py). The second requires
the linked PDF, Poppler's `pdfimages`, NumPy, SciPy and Pillow.
Use `--write` only when intentionally replacing the corresponding table.

~~~sh
python -m experiments.physics.figure6.compare
python -m experiments.physics.figure6.digitize /path/to/paper.pdf
~~~
