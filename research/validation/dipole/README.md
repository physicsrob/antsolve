# A dipole measured two ways

Thorsten W. Hertel, [Georgia Tech, 2001, Section 7.2.6](https://www.hertel.us/publications/thesis.pdf#page=188),
measured a dipole's input impedance and used two nominally identical
dipoles to infer gain from transmission. This lets us ask two different
questions. Where does the radiated power go? How much power gets into
the antenna in the first place?

![Measured and modeled broadside gain peak near 2.4 GHz. Adding mismatch produces two peaks and larger disagreements.](gain.png)

Antsolve tracks the broadside gain shape, including the falling response
above 2.5 GHz. The **first measured rising reactance zero is about
948 MHz. Antsolve gives about 930 MHz**. That 1.9% difference survives
refinement. In the second band the corresponding figures are about
2,949 and 2,869 MHz. At either resonance a good gain prediction alone
would miss a tuning error.

## Reconstruct the antenna

* [Figs. 7.28–30, printed pp. 169–171](https://www.hertel.us/publications/thesis.pdf#page=188)
  show horizontal round arms of length 71.4 mm and radius 0.5 mm,
  3.2 mm vertical pins and an 8 mm gap between pin centers.
  Tip to tip is 150.8 mm under this reading. The pair is parallel
  and 1.19 m apart. [The calibration discussion](https://www.hertel.us/publications/thesis.pdf#page=168)
  places the reference at the connectors. The [feed](https://www.hertel.us/publications/thesis.pdf#page=172)
  uses two 50 Ω cables and a balun. We assume 100 Ω differential.
* [predict.py](predict.py) uses the Antsolve wire solver in free space,
  with ideal conductors, square bends, uniform pin radius equal to the
  arm radius and a uniform drive over the gap at the bottoms of the pins.
  The connectors, coax exterior, balun, absorbers and room are omitted.
  Arms point along x, pins along z and the second antenna is displaced
  along y. We also record gain along z to expose sensitivity to the
  broadside direction. There are 18 intervals per arm, one per pin and
  two for the driven span. Double these counts for the numerical control.
  For a geometry control remove the pins while preserving arm length,
  lateral gap and tip separation.
* [Fig. 7.31](https://www.hertel.us/publications/thesis.pdf#page=191)
  plots R, X, realized gain and gain. The dashed lines are measurements.
  [Fig. 7.32](https://www.hertel.us/publications/thesis.pdf#page=193)
  repeats them against a different simulation. [extract.py](extract.py)
  reads only the four dashed paths from a chosen page. We interpolate
  the drawn paths at 66 points, 500–3,750 MHz in 50 MHz steps, within
  the common plotted range. These are samples of one published set of
  traces. They are neither raw analyzer data nor independent experiments.
  We saw the plots and example readings before prediction.
* Both gains are linear ratios. For the isolated dipole compute $G$
  relative to accepted power and $G_r=G(1-|\Gamma|^2)$ relative to
  available power. Separately solve the coupled two-port problem with
  the same 100 Ω references as in the [site calculation](../nbs/README.md).
  Apply the [two-antenna reduction, Eq. 7.4](https://www.hertel.us/publications/thesis.pdf#page=185),
  $G_{r,\mathrm{pair}}=(4\pi d/\lambda)|S_{21}|$. This reproduces the
  inference made from the pair, including the effects of finite distance
  on transmission. Use fixed $d=1.19$ m for the dipoles. The frequency
  correction for the conical spirals elsewhere in the thesis has a
  different geometry.

## Compare like with like

[Measurements](measured.csv) and [predictions](predicted.csv) are
separate. Columns G and Gr refer to linear gain and realized gain.
The last column uses the pair simulation.

| MHz | Read G | Model G | Read Gr | Isolated Gr | Pair Gr |
|---:|---:|---:|---:|---:|---:|
| 950 | 1.532 | 1.640 | 1.504 | 1.591 | 1.585 |
| 1,050 | 1.606 | 1.677 | 1.032 | 1.333 | 1.328 |
| 1,750 | 2.208 | 2.188 | 0.578 | 0.587 | 0.580 |
| 2,400 | 3.192 | 3.083 | 0.816 | 0.936 | 0.899 |
| 2,750 | 1.919 | 1.765 | 1.277 | 1.473 | 1.348 |
| 2,950 | 0.779 | 0.697 | 0.684 | 0.656 | 0.558 |

Across the grid, median absolute differences are 0.033 for G and
0.030 for pair Gr. The largest absolute change between the isolated
and pair estimates of Gr is 0.131 at 2,800 MHz. Near 1,050 MHz that
effect is only about 0.005. The discrepancy there is much larger.

The impedance errors also matter. At 950 MHz the measured curve gives
about 76 + j2 Ω against 75 + j18 Ω. Across all 66 samples the median
absolute errors in R and X are 12 and 44 Ω, with the largest errors
near steep excursions. Doubling the mesh moves R and X by at most
0.18 and 0.22 Ω respectively, and the first estimated crossing by
about 0.006 MHz. Omitting the pins moves the crossing to 936 MHz.
These estimates use the same linear interpolation on the same 50 MHz
grid. Keep the as-drawn pin geometry even though omitting it happens
to move the first crossing closer.

### A reference-impedance check on the source

If R, X, G and Gr came from exactly the same feed response and
reference impedance, the following difference would be small.

$$
 \left|G_r-G\frac{4 Z_0 R}{(R+Z_0)^2+X^2}\right|
$$

[audit.py](audit.py) uses the **solid** numerical traces only as a
separate control for that relationship. On Fig. 7.31 we find

| Plotted curves | Median at 50 Ω | Median at 100 Ω |
|---|---:|---:|
| Dashed measurements | 0.2193 | 0.0397 |
| Solid FDTD | 0.0007 | 0.2640 |

At 1,050 MHz the dashed R, X and G imply Gr ≈ 1.36 at 100 Ω but the
dashed Gr is about 1.03. Reading the same measurements from Fig. 7.32
changes R and X by less than 0.37 Ω and both gains by less than 0.001
across the grid. This checks the drawing and extraction. It cannot
resolve independent calibration, sample grids, processing or differences
between the two antennas. We have no raw joint measurement to determine
the cause. Keep all the ordinates. Use broadside shape and the impedance
crossings as the primary checks and treat exact realized gain as a weaker
constraint.

## Replay

Download the [thesis](https://www.hertel.us/publications/thesis.pdf)
outside the repository. The first two commands need Poppler
(`pdftocairo` 24.02.0 tested). The solver commands use the project
Python environment and do not need the PDF.

~~~sh
python -S -m research.validation.dipole.extract path/to/thesis.pdf
python -S -m research.validation.dipole.audit path/to/thesis.pdf
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m research.validation.dipole.predict --smoke
python -m research.validation.dipole.predict
~~~
